"""Optional transport interpolation of an already computed response measure.

The default cosmological projector mixes positive corner measures. This
diagnostic instead uses the Wasserstein barycenter of their point responses
in log observable coordinates, separately for every source, circularity and
terminal status. It reduces interpolation-induced width while retaining the
same source counts and outcome probabilities.

This operation assumes the same-status response is locally smooth between
bank nodes. Orbital phase wraps and sharp event surfaces can violate that
assumption. Geometric means also change linear first moments, including the
bound-mass sum; number conservation is not mass-moment conservation. Choose
between interpolants using held-out independent responses, including moment
errors, rather than agreement with a different physical model. A separate
moment-coordinate variant preserves the mixture's mass, rmax and enclosed
peak-mass first moments while also collapsing its corner width.
"""
from __future__ import annotations

import numpy as np

from .orbital_profiles import G_ORBIT, KM_S_TO_KPC_GYR


def _response_barycenter(expanded, *, coordinates):
    """Collapse corner mixing, preserving each source/eta/status measure.

    ``expanded`` is the mapping returned by ``project_source``. Fractions of
    the source response, rather than population counts, weight the barycenter
    so a zero-count source remains usable by a later compiled operator.

    Mass fraction, Vmax ratio and rmax ratio use their source initial values
    as reference scales; orbital radius also uses a geometric mean. Radial
    velocity, heating Q and additional numeric marks use linear means. A
    categorical mark must be constant in each group. Initial source fields
    are preserved. ``bank_index=-1`` identifies the interpolated response.

    Absorbing outcomes retain separate groups: their weights never become
    surviving weight. Each strictly positive input response contributes to
    exactly one output group. Zero-fraction rows may carry only zero counts.
    """
    values = {key: np.asarray(value) for key, value in expanded.items()}
    required = {"source_index", "bank_index", "response_fraction", "weight",
                "status_code", "survival", "eta", "mass_msun", "vmax_km_s",
                "rmax_kpc", "radius_kpc", "mvir_acc_msun", "vmax_acc_km_s",
                "rmax_acc_kpc", "radial_velocity_km_s", "q_gyr2"}
    if required-set(values):
        raise ValueError(f"Expanded response is missing fields: {sorted(required-set(values))}")
    if values["response_fraction"].ndim != 1:
        raise ValueError("Response fields must be aligned one-dimensional arrays")
    n = len(values["response_fraction"])
    if any(value.ndim != 1 or len(value) != n for value in values.values()):
        raise ValueError("Response fields must be aligned one-dimensional arrays")
    fraction = np.asarray(values["response_fraction"], dtype=float)
    weight = np.asarray(values["weight"], dtype=float)
    if np.any(~np.isfinite(fraction)) or np.any(fraction < 0) or np.any(~np.isfinite(weight)) or np.any(weight < 0):
        raise ValueError("Response fractions and counts must be finite and nonnegative")
    if np.any((fraction == 0) & (weight != 0)):
        raise ValueError("A zero-fraction response must have zero population count")
    active = np.flatnonzero(fraction > 0)
    if len(active) == 0:
        result = {key: value[:0].copy() for key, value in values.items()}
        result["bank_index"] = np.empty(0, dtype=int)
        return result
    source, eta, status = [values[key][active] for key in ("source_index", "eta", "status_code")]
    if (np.any(~np.isfinite(source)) or np.any(source < 0) or np.any(source != np.floor(source))
            or np.any(~np.isfinite(eta)) or np.any((eta < 0) | (eta > 1))
            or np.any(~np.isin(status, [0, 1, 2, 3]))):
        raise ValueError("Use nonnegative source indices, physical eta and recognized terminal states")
    order = active[np.lexsort((status, eta, source))]
    sorted_source, sorted_eta, sorted_status = [values[key][order] for key in ("source_index", "eta", "status_code")]
    starts = np.r_[0, np.flatnonzero((np.diff(sorted_source) != 0) | (np.diff(sorted_eta) != 0)
                                     | (np.diff(sorted_status) != 0))+1]
    group_size = np.diff(np.r_[starts, len(order)])
    singleton = group_size == 1
    coefficients = fraction[order]
    fraction_sum = np.add.reduceat(coefficients, starts)

    def linear_mean(array):
        data = np.asarray(array, dtype=float)[order]
        if np.any(~np.isfinite(data)):
            raise ValueError("Numeric response marks must be finite")
        result = np.add.reduceat(coefficients*data, starts)/fraction_sum
        result[singleton] = data[starts[singleton]]
        return result

    def constant(array, name):
        data = np.asarray(array)[order]
        first = data[starts]
        repeated = np.repeat(first, group_size)
        if np.issubdtype(data.dtype, np.number):
            agrees = np.isclose(data, repeated, rtol=2e-13, atol=0)
        else:
            agrees = data == repeated
        if not np.all(agrees):
            raise ValueError(f"Source or categorical mark {name} varies within a response group")
        return first.copy()

    def positive_log_mean(array):
        data = np.asarray(array, dtype=float)
        if np.any(~np.isfinite(data[order])) or np.any(data[order] <= 0):
            raise ValueError("Log-transport observables must be finite and strictly positive")
        logarithms = np.zeros_like(data, dtype=float)
        logarithms[order] = np.log(data[order])
        result = np.exp(linear_mean(logarithms))
        result[singleton] = data[order[starts[singleton]]]
        return result

    initial_fields = {"mvir_acc_msun", "vmax_acc_km_s", "rmax_acc_kpc", "z_acc",
                      "concentration_acc", "mass_ratio_acc"}
    result = {}
    for key, value in values.items():
        if key in {"source_index", "eta", "status_code"} | initial_fields:
            result[key] = constant(value, key)
        elif key in {"bank_index", "response_fraction", "weight", "survival",
                     "mass_msun", "vmax_km_s", "rmax_kpc", "radius_kpc"}:
            continue
        elif np.issubdtype(value.dtype, np.number):
            result[key] = linear_mean(value)
        else:
            result[key] = constant(value, key)
    if coordinates == "log":
        for field, scale in (("mass_msun", "mvir_acc_msun"),
                             ("vmax_km_s", "vmax_acc_km_s"), ("rmax_kpc", "rmax_acc_kpc")):
            if np.any(values[scale][order] <= 0):
                raise ValueError("Initial reference scales must be positive")
            result[field] = result[scale]*positive_log_mean(values[field]/values[scale])
            result[field][singleton] = values[field][order[starts[singleton]]]
        result["radius_kpc"] = positive_log_mean(values["radius_kpc"])
    else:
        for key in ("mass_msun", "rmax_kpc", "vmax_km_s", "radius_kpc"):
            if np.any(values[key][order] <= 0):
                raise ValueError("Moment-transport observables must be strictly positive")
        G = G_ORBIT/KM_S_TO_KPC_GYR**2
        peak_mass = values["vmax_km_s"]**2*values["rmax_kpc"]/G
        for field in ("mass_msun", "rmax_kpc", "radius_kpc"):
            result[field] = linear_mean(values[field])
        result["vmax_km_s"] = np.sqrt(G*linear_mean(peak_mass)/result["rmax_kpc"])
        result["vmax_km_s"][singleton] = values["vmax_km_s"][order[starts[singleton]]]
    result["bank_index"] = np.full(len(starts), -1, dtype=int)
    result["response_fraction"] = fraction_sum
    result["weight"] = np.add.reduceat(weight[order], starts)
    result["survival"] = (result["status_code"] == 0).astype(float)
    return {key: result[key] for key in expanded}


def transport_barycenter(expanded):
    """Log-coordinate Wasserstein point barycenter per source/eta/status.

    Mass fraction, Vmax ratio, rmax ratio and orbital radius use geometric
    means of corner responses. Radial velocity and heating Q use arithmetic
    means. Counts, terminal probabilities and exact node responses survive
    unchanged. Linear first moments generally change, including bound mass.

    This diagnostic assumes locally smooth same-status responses. Its reduced
    artificial width and changed moments require held-out validation.
    """
    return _response_barycenter(expanded, coordinates="log")


def moment_barycenter(expanded):
    """Point response in mass/rmax/enclosed-peak-mass moment coordinates.

    Within each source/eta/status group, average m, rmax, orbital radius and
    Mpeak=Vmax**2*rmax/G arithmetically, then recover
    Vmax=sqrt(G*mean(Mpeak)/mean(rmax)). The same source-response fractions
    weight every coordinate. For physically valid input profiles,
    Mpeak<=m remains true after averaging.

    Source counts and terminal probabilities are unchanged. Mass, rmax,
    orbital-radius and Mpeak first moments are preserved, including their
    population-weighted moments when input weights have the usual form
    source_count*response_fraction within each group. The mean of Vmax and
    the original distribution width generally change. This is a diagnostic
    of smooth response interpolation, distinct from the log barycenter.
    """
    return _response_barycenter(expanded, coordinates="moments")
