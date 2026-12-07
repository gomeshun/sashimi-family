"""Backend-independent, number-weighted subhalo observables in explicit units.

The number measure is ``weight * survival``. A catalogue row can represent an
expected, noninteger number of objects; row counts therefore carry no physical
normalization. Zero-valued live properties remain in the underflow bins of a
positive logarithmic grid. Absorbed or zero-weight rows may have missing
properties and retain their represented-number bookkeeping.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

import numpy as np


UNITS = {"mass_msun": "Msun", "rmax_kpc": "kpc", "vmax_km_s": "km/s"}


@dataclass(frozen=True)
class WeightedHistogram:
    axis_names: tuple[str, ...]
    axis_units: tuple[str, ...]
    edges: tuple[np.ndarray, ...]
    counts: np.ndarray
    bound_mass_msun: np.ndarray
    zero_counts: tuple[float, ...]

    @property
    def interior_counts(self):
        return self.counts[(slice(1, -1),)*self.counts.ndim]

    def density(self, logarithm="ln"):
        """Interior dN/dln(x), dN/dlog10(x), or dN/dx (``logarithm=None``).

        Tail counts remain available separately in ``counts``. For joint
        distributions the denominator is the product of the axis bin widths.
        """
        if logarithm not in (None, "ln", "log10"):
            raise ValueError("logarithm must be None, 'ln', or 'log10'")
        result = np.asarray(self.interior_counts, dtype=float).copy()
        for dimension, edges in enumerate(self.edges):
            if logarithm is not None and np.any(edges <= 0):
                raise ValueError("Logarithmic densities require positive finite bin edges")
            coordinates = edges if logarithm is None else (np.log(edges) if logarithm == "ln" else np.log10(edges))
            shape = [1]*result.ndim
            shape[dimension] = len(edges)-1
            result /= np.diff(coordinates).reshape(shape)
        return result

    def cumulative_below(self):
        """N(x < edge) for a one-dimensional histogram, including underflow."""
        if self.counts.ndim != 1:
            raise ValueError("A cumulative function requires a one-dimensional histogram")
        return np.cumsum(self.counts)[:-1]

    def cumulative_above(self):
        """N(x >= edge), including overflow and exact upper-edge objects."""
        if self.counts.ndim != 1:
            raise ValueError("A cumulative function requires a one-dimensional histogram")
        # Sum from the rare tail, preserving tiny positive populations and
        # exact empty tails without subtracting two large nearby totals.
        return np.cumsum(self.counts[::-1])[::-1][1:]


@dataclass(frozen=True)
class WeightedPopulation:
    mass_msun: np.ndarray
    rmax_kpc: np.ndarray
    vmax_km_s: np.ndarray
    weight: np.ndarray
    survival: np.ndarray | float = 1.0
    marks: Mapping[str, np.ndarray] | None = None
    mark_units: Mapping[str, str] | None = None
    metadata: Mapping | None = None

    def __post_init__(self):
        arrays = np.broadcast_arrays(*(np.asarray(value, dtype=float) for value in
                                       (self.mass_msun, self.rmax_kpc, self.vmax_km_s,
                                        self.weight, self.survival)))
        shape = arrays[0].shape
        values = [np.array(array, dtype=float, copy=True).ravel() for array in arrays]
        mass, radius, velocity, weight, survival = values
        if np.any(~np.isfinite(weight)) or np.any(weight < 0):
            raise ValueError("Number weights must be finite and nonnegative")
        if np.any(~np.isfinite(survival)) or np.any((survival < 0) | (survival > 1)):
            raise ValueError("Survival probabilities must lie in [0, 1]")
        active = weight*survival > 0
        for name, array in zip(UNITS, (mass, radius, velocity)):
            if np.any(~np.isfinite(array[active])) or np.any(array[active] < 0):
                raise ValueError(f"Active {name} values must be finite and nonnegative")
        for name, array in zip((*UNITS, "weight", "survival"), values):
            array.setflags(write=False)
            object.__setattr__(self, name, array)
        marks = {}
        for name, supplied in dict(self.marks or {}).items():
            if not isinstance(name, str) or not name or name in (*UNITS, "weight", "survival"):
                raise ValueError("Mark names must be distinct from the primary fields")
            value = np.array(np.broadcast_to(np.asarray(supplied), shape), copy=True).ravel()
            value.setflags(write=False)
            marks[name] = value
        units = dict(self.mark_units or {})
        if set(units)-set(marks):
            raise ValueError("mark_units refers to an unknown mark")
        units = {name: str(units.get(name, "unspecified")) for name in marks}
        metadata = dict(self.metadata or {})
        metadata.setdefault("weight_unit", "expected_number_per_host")
        object.__setattr__(self, "marks", marks)
        object.__setattr__(self, "mark_units", units)
        object.__setattr__(self, "metadata", metadata)

    @property
    def size(self):
        return len(self.weight)

    @property
    def effective_weight(self):
        return self.weight*self.survival

    def values(self, observable):
        if observable in UNITS:
            return getattr(self, observable)
        if observable in self.marks:
            return self.marks[observable]
        raise KeyError(observable)

    def totals(self):
        return {"represented_number": float(self.weight.sum()),
                "surviving_number": float(self.effective_weight.sum()),
                "removed_number": float(np.sum(self.weight*(1-self.survival))),
                "bound_mass_msun": self.moment("mass_msun")}

    def moment(self, observable, power=1, mass_weighted=False):
        """Unconditional sum of w*s*x**power, optionally multiplied by mass."""
        power = float(power)
        if not np.isfinite(power):
            raise ValueError("Moment power must be finite")
        active = self.effective_weight > 0
        values = np.asarray(self.values(observable)[active], dtype=float)
        if np.any(~np.isfinite(values)) or np.any(values < 0):
            raise ValueError("Moment observables must be finite and nonnegative on active rows")
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            factors = values**power
            if mass_weighted:
                factors = factors*self.mass_msun[active]
            result = np.sum(self.effective_weight[active]*factors)
        if not np.isfinite(result):
            raise ValueError("The weighted moment must remain finite")
        return float(result)

    def histogram(self, axis_names, edges):
        """Histogram with explicit underflow/interior/overflow bins on every axis.

        Each bin is left-closed, right-open. Values equal to the final edge
        enter overflow. All positive live number weight is retained.
        """
        if isinstance(axis_names, str):
            axis_names, edges = (axis_names,), (edges,)
        else:
            axis_names, edges = tuple(axis_names), tuple(edges)
        if not axis_names or len(axis_names) != len(edges) or len(set(axis_names)) != len(axis_names):
            raise ValueError("Histogram axes must be distinct and have matching edges")
        active = self.effective_weight > 0
        weights = self.effective_weight[active]
        indices, valid_edges, zero_counts, units = [], [], [], []
        for name, supplied in zip(axis_names, edges):
            e = np.asarray(supplied, dtype=float).copy()
            if e.ndim != 1 or len(e) < 2 or np.any(~np.isfinite(e)) or np.any(np.diff(e) <= 0):
                raise ValueError("Bin edges must be finite and strictly increasing")
            values = np.asarray(self.values(name)[active], dtype=float)
            if np.any(~np.isfinite(values)):
                raise ValueError("Active histogram observables must be finite")
            indices.append(np.searchsorted(e, values, side="right"))
            zero_counts.append(float(weights[values == 0].sum()))
            units.append(UNITS.get(name, self.mark_units.get(name, "unspecified")))
            e.setflags(write=False)
            valid_edges.append(e)
        shape = tuple(len(e)+1 for e in valid_edges)
        flat = np.ravel_multi_index(tuple(indices), shape)
        counts = np.bincount(flat, weights=weights, minlength=int(np.prod(shape))).reshape(shape)
        mass = np.bincount(flat, weights=weights*self.mass_msun[active],
                           minlength=int(np.prod(shape))).reshape(shape)
        return WeightedHistogram(axis_names, tuple(units), tuple(valid_edges), counts, mass, tuple(zero_counts))

    def mass_function(self, mass_edges_msun):
        return self.histogram("mass_msun", mass_edges_msun)

    def vmax_rmax(self, vmax_edges_km_s, rmax_edges_kpc):
        return self.histogram(("vmax_km_s", "rmax_kpc"), (vmax_edges_km_s, rmax_edges_kpc))


def aggregate_populations(populations, coefficients=None):
    """Combine catalogue measures with explicit nonnegative multipliers.

    For source cohorts, multipliers may be integrated source counts when each
    input is a per-injected-object response. No extra survival factor or
    normalization to the number of rows is introduced.
    """
    populations = tuple(populations)
    if not populations:
        raise ValueError("At least one population is required")
    factors = np.ones(len(populations)) if coefficients is None else np.asarray(coefficients, dtype=float)
    if factors.shape != (len(populations),) or np.any(~np.isfinite(factors)) or np.any(factors < 0):
        raise ValueError("One finite nonnegative coefficient is required per population")
    first = populations[0]
    for population in populations[1:]:
        if set(population.marks) != set(first.marks) or population.mark_units != first.mark_units:
            raise ValueError("Aggregated populations must declare matching mark fields and units")
        if population.metadata["weight_unit"] != first.metadata["weight_unit"]:
            raise ValueError("Aggregated populations must use the same number-weight unit")
    fields = {name: np.concatenate([getattr(p, name) for p in populations])
              for name in (*UNITS, "survival")}
    fields["weight"] = np.concatenate([factor*p.weight for factor, p in zip(factors, populations)])
    marks = {name: np.concatenate([p.marks[name] for p in populations]) for name in first.marks}
    return WeightedPopulation(**fields, marks=marks, mark_units=first.mark_units,
                              metadata={"weight_unit": first.metadata["weight_unit"],
                                        "aggregation_coefficients": factors.tolist()})
