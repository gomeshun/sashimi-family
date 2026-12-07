"""Exact error integrals for tabulated conditional response functions.

The comparison concerns the declared piecewise-linear responses. Its numerical
precision is separate from the accuracy of their native calibration or grids.
Repeated ages carry a left frame and a right frame at an instantaneous event.
"""
from __future__ import annotations

import numpy as np
from scipy import sparse


def _left_limit(kernel, age):
    """Select the first frame at a knot, or interpolate inside an interval."""
    index = int(np.searchsorted(kernel.ages, age, side="left"))
    if index < len(kernel.ages) and kernel.ages[index] == age:
        return kernel.matrices[index]
    return kernel.at(age)


def _accumulate(summary, left, right, width):
    a, b = np.abs(left), np.abs(right)
    absolute_area = .5 * width * (a + b)
    crosses = ((left < 0) & (right > 0)) | ((left > 0) & (right < 0))
    if np.any(crosses):
        # The zero is a/(a+b) of the way across the interval. Integrate
        # the two triangles, rather than interpolating the endpoint magnitudes.
        fraction = a[crosses] / (a[crosses] + b[crosses])
        absolute_area[crosses] = .5 * width * (
            a[crosses] * fraction + b[crosses] * (1 - fraction))
    summary["integral_abs"] += absolute_area
    summary["signed_integral"] += .5 * width * (left + right)
    np.maximum(summary["max_abs"], np.maximum(a, b), out=summary["max_abs"])


def exact_piecewise_response_errors(candidate, reference, projection, *, channel_groups=None):
    """Compare a projected candidate bank with an independent reference bank.

    ``projection`` has shape ``(candidate.n_initial, reference.n_initial)``.
    The returned ``integral_abs``, ``signed_integral`` and ``max_abs`` arrays
    have shape ``(output_channel, reference_cell)``. The signed difference is
    candidate minus reference. Integrals use the kernels' age units; maxima
    include both event limits and the final right-continuous endpoint.

    Both kernels must have the same output layout and age coverage. Every
    distinct age of either bank splits the integration. On an open interval
    the difference is linear, so its absolute integral follows analytically
    from the two endpoint limits, including an interior zero when necessary.
    This calculation introduces no regular sampling interval or event blur.

    Optional ``channel_groups`` maps names to sequences of channel indices.
    Each group sums the signed responses *before* taking the absolute error;
    its results appear under ``groups``. This supports unconditional moments
    summed over hierarchy depth without replacing them by an upper bound.
    """
    if candidate.layout.to_dict() != reference.layout.to_dict():
        raise ValueError("Response comparisons require the same output layout")
    if candidate.ages[0] != reference.ages[0] or candidate.ages[-1] != reference.ages[-1]:
        raise ValueError("Response comparisons require identical age coverage")
    projection = sparse.csr_matrix(projection, dtype=float)
    if projection.shape != (candidate.n_initial, reference.n_initial):
        raise ValueError("Projection must map reference cells into candidate cells")
    if np.any(~np.isfinite(projection.data)) or np.any(projection.data < 0):
        raise ValueError("Projection coefficients must be finite and nonnegative")

    def empty(shape):
        return {name: np.zeros(shape) for name in ("integral_abs", "signed_integral", "max_abs")}

    shape = (reference.layout.size, reference.n_initial)
    result = empty(shape)
    groups = {}
    for name, indices in (channel_groups or {}).items():
        indices = np.asarray(indices)
        if indices.ndim != 1 or not indices.size or not np.issubdtype(indices.dtype, np.integer):
            raise ValueError("A channel group must contain integer channel indices")
        if np.any(indices < 0) or np.any(indices >= shape[0]) or len(np.unique(indices)) != len(indices):
            raise ValueError("Channel group indices must be distinct and within the output layout")
        groups[name] = (indices, empty((reference.n_initial,)))

    knots = np.union1d(candidate.ages, reference.ages)

    def difference(age, left_limit=False):
        c = _left_limit(candidate, age) if left_limit else candidate.at(age)
        r = _left_limit(reference, age) if left_limit else reference.at(age)
        return (c @ projection - r).toarray()

    for left_age, right_age in zip(knots[:-1], knots[1:]):
        left = difference(float(left_age))
        right = difference(float(right_age), left_limit=True)
        width = float(right_age-left_age)
        _accumulate(result, left, right, width)
        for indices, summary in groups.values():
            _accumulate(summary, left[indices].sum(axis=0), right[indices].sum(axis=0), width)

    # Every interior left/right limit is covered above. Include the outer
    # endpoint frames as well, including a terminal jump at the final age.
    for endpoint in (difference(float(knots[0]), left_limit=True), difference(float(knots[-1]))):
        np.maximum(result["max_abs"], np.abs(endpoint), out=result["max_abs"])
        for indices, summary in groups.values():
            np.maximum(summary["max_abs"], np.abs(endpoint[indices].sum(axis=0)), out=summary["max_abs"])
    result.update(horizon=float(knots[-1]-knots[0]), interval_count=len(knots)-1,
                  groups={name: summary for name, (_, summary) in groups.items()})
    return result
