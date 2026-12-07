"""Independent, explicit cohort sums for age-conditioned response arrays.

These routines validate population assembly rather than the physical response
model.  A response has shape ``(age, initial_cell, ...)`` and stores an
*unconditional* response per injected object.  Counts, mass ledgers, and
weighted structural observables can therefore use the same cohort weights.

The interpolation convention is piecewise linear between distinct ages.
Duplicate ages encode left/right event frames: the final frame at an exact age
is selected, so the response is right-continuous.  This preserves a sharp
known event time while allowing smooth evolution on either side.

The code deliberately uses explicit loops and shares no implementation with a
sparse population bank.  Response reuse by age presumes a stationary prescribed
environment, or sufficient infall-epoch/host-history conditioning in the cell.
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np


def _response_arrays(age_grid, responses, out_of_range):
    ages = np.asarray(age_grid, dtype=float)
    if ages.ndim != 1 or ages.size == 0 or not np.all(np.isfinite(ages)):
        raise ValueError("age_grid must be a nonempty finite one-dimensional array")
    if ages[0] != 0.0 or np.any(np.diff(ages) < 0):
        raise ValueError("age_grid must start at zero and be nondecreasing")
    if out_of_range not in ("raise", "hold_last"):
        raise ValueError("out_of_range must be 'raise' or 'hold_last'")
    if not isinstance(responses, Mapping) or not responses:
        raise ValueError("responses must be a nonempty mapping")
    arrays = {}
    number_cells = None
    for name, supplied in responses.items():
        array = np.asarray(supplied, dtype=float)
        if array.ndim < 2 or array.shape[0] != ages.size or array.shape[1] == 0:
            raise ValueError(f"response {name!r} must have shape (age, initial_cell, ...)")
        if not np.all(np.isfinite(array)):
            raise ValueError(f"response {name!r} must be finite")
        if number_cells is None:
            number_cells = array.shape[1]
        elif array.shape[1] != number_cells:
            raise ValueError("all responses must use the same initial cells")
        arrays[name] = array
    return ages, arrays, number_cells


def _times(output_times):
    times = np.asarray(output_times, dtype=float)
    if times.ndim != 1 or not np.all(np.isfinite(times)):
        raise ValueError("output_times must be finite and one-dimensional")
    return times


def _at_age(array, ages, cell, age, out_of_range):
    if age < 0:
        raise ValueError("response age must be nonnegative")
    if age > ages[-1]:
        if out_of_range == "raise":
            raise ValueError(f"age {age} exceeds the calibrated horizon {ages[-1]}")
        return array[-1, cell]
    lower = int(np.searchsorted(ages, age, side="right"))-1
    if lower == ages.size-1:
        return array[-1, cell]
    fraction = (age-ages[lower])/(ages[lower+1]-ages[lower])
    return (1-fraction)*array[lower, cell]+fraction*array[lower+1, cell]


def direct_cohort_sum(output_times, birth_times, cohort_weights, age_grid,
                      responses, out_of_range="raise"):
    """Combine arbitrary discrete injection cohorts by explicit loops.

    ``cohort_weights[c,a]`` is the expected number born at ``birth_times[c]``
    in initial cell ``a``.  An initial population is simply a cohort at the
    initial time.  A cohort born after an output contributes zero, and a cohort
    born exactly at the output contributes its age-zero response.

    The returned mapping has arrays of shape ``(output_time, ...)``.  Beyond
    the calibrated age horizon the default raises a clear error.  Explicit
    ``hold_last`` freezes the last response; it is an additional extrapolation
    assumption, useful for a genuinely absorbing terminal plateau.
    """
    ages, arrays, cells = _response_arrays(age_grid, responses, out_of_range)
    times = _times(output_times)
    births = np.asarray(birth_times, dtype=float)
    weights = np.asarray(cohort_weights, dtype=float)
    if births.ndim != 1 or not np.all(np.isfinite(births)):
        raise ValueError("birth_times must be finite and one-dimensional")
    if weights.shape != (births.size, cells) or not np.all(np.isfinite(weights)):
        raise ValueError("cohort_weights must be finite with shape (cohort, initial_cell)")
    if np.any(weights < 0):
        raise ValueError("cohort weights must be nonnegative")
    result = {name: np.zeros((times.size,)+array.shape[2:]) for name, array in arrays.items()}
    for output_index, time in enumerate(times):
        for cohort_index, birth in enumerate(births):
            if birth > time:
                continue
            for cell in range(cells):
                weight = weights[cohort_index, cell]
                if weight == 0:
                    continue
                for name, array in arrays.items():
                    result[name][output_index] += weight*_at_age(array, ages, cell, time-birth, out_of_range)
    return result


def direct_uniform_source_sum(output_times, source_time_edges, source_rates,
                              age_grid, responses, out_of_range="raise"):
    """Integrate a piecewise-constant accretion rate against the response bank.

    ``source_rates[j,a]`` gives objects per unit time in initial cell ``a``
    during ``[source_time_edges[j], source_time_edges[j+1])``.  The source is
    integrated only up to each requested output time.

    For each source interval, birth time is split at every transformed age
    knot ``time-age_grid[k]``.  The midpoint rule is then *exact* for the
    declared piecewise-linear response, including zero-width jumps at repeated
    ages, up to floating-point arithmetic.
    Thus the reference introduces no extra source quadrature resolution.
    """
    ages, arrays, cells = _response_arrays(age_grid, responses, out_of_range)
    times = _times(output_times)
    edges = np.asarray(source_time_edges, dtype=float)
    rates = np.asarray(source_rates, dtype=float)
    if edges.ndim != 1 or edges.size < 2 or not np.all(np.isfinite(edges)) or np.any(np.diff(edges) <= 0):
        raise ValueError("source_time_edges must be finite and strictly increasing")
    if rates.shape != (edges.size-1, cells) or not np.all(np.isfinite(rates)):
        raise ValueError("source_rates must be finite with shape (source_interval, initial_cell)")
    if np.any(rates < 0):
        raise ValueError("source rates must be nonnegative")
    result = {name: np.zeros((times.size,)+array.shape[2:]) for name, array in arrays.items()}
    for output_index, time in enumerate(times):
        for source_index in range(edges.size-1):
            lower, upper = float(edges[source_index]), min(float(edges[source_index+1]), float(time))
            if upper <= lower or not np.any(rates[source_index]):
                continue
            transformed_knots = time-ages
            interior = transformed_knots[(transformed_knots > lower) & (transformed_knots < upper)]
            cuts = np.unique(np.r_[lower, interior, upper])
            for left, right in zip(cuts[:-1], cuts[1:]):
                age = time-0.5*(left+right)
                for cell in range(cells):
                    weight = rates[source_index, cell]*(right-left)
                    if weight == 0:
                        continue
                    for name, array in arrays.items():
                        result[name][output_index] += weight*_at_age(array, ages, cell, age, out_of_range)
    return result
