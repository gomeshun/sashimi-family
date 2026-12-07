"""Weighted, spatially marginalized subhalo-distribution comparisons.

Absolute abundance and conditional shape are reported separately.  All
histograms include underflow and overflow, and exact empirical CDF distances
avoid mistaking a sparse quadrature grid's bin occupancy for a physical
discrepancy.  These are deterministic quadrature comparisons, not estimates
of sampling uncertainty.
"""
from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Mapping

import numpy as np

from .observables import WeightedPopulation


def as_population(value):
    """Accept a WeightedPopulation or a mapping in explicit physical units."""
    if isinstance(value, WeightedPopulation):
        return value
    if not isinstance(value, Mapping):
        raise TypeError("A population must be WeightedPopulation or a mapping")
    fields = ("mass_msun", "rmax_kpc", "vmax_km_s", "weight")
    missing = set(fields)-set(value)
    if missing:
        raise ValueError(f"Population mapping lacks {sorted(missing)}")
    return WeightedPopulation(**{key: value[key] for key in fields},
                              survival=value.get("survival", 1.),
                              metadata=value.get("metadata", {}))


def truncated_nfw_peaks(rs_kpc, rhos_msun_kpc3, ct, *,
                        G_kpc_kms2_msun=4.3010473293148015e-6):
    """Actual circular-velocity maxima of sharply truncated NFW profiles.

    SASHIMI's published Vmax/rmax output commonly denotes the extrapolated
    NFW scale-parameter peak even for ct < 2.163. This function provides the
    corresponding physical peak at min(2.162581587*rs, ct*rs). It does not
    change weights, survival or mass. Supply the reference program's G for a
    pure convention conversion; the default is the independent orbit G.
    """
    rs, rho, cutoff = np.broadcast_arrays(np.asarray(rs_kpc, dtype=float),
                                          np.asarray(rhos_msun_kpc3, dtype=float),
                                          np.asarray(ct, dtype=float))
    if np.any(~np.isfinite(rs)) or np.any(rs <= 0) or np.any(~np.isfinite(rho)) or np.any(rho < 0):
        raise ValueError("NFW rs must be positive; rho must be finite and nonnegative")
    if np.any(np.isnan(cutoff)) or np.any(cutoff < 0):
        raise ValueError("NFW truncation ratios must be nonnegative")
    if not np.isfinite(G_kpc_kms2_msun) or G_kpc_kms2_msun <= 0:
        raise ValueError("G must be finite and positive")
    x = np.minimum(2.1625815870646098, cutoff)
    f = np.log1p(x)-x/(1+x)
    series = x*x*(.5+x*(-2/3+x*(.75+x*(-.8+x*5/6))))
    f = np.where(x < 1e-4, series, f)
    ratio = np.zeros_like(x)
    np.divide(f, x, out=ratio, where=x > 0)
    velocity = np.sqrt(4*np.pi*G_kpc_kms2_msun*rho*rs*rs*ratio)
    return {"rmax_kpc": rs*x, "vmax_km_s": velocity}


def select_mass(population, minimum_mass_msun):
    """Apply a final bound-mass cut while retaining the input-weight ledger."""
    pop = as_population(population)
    minimum = float(minimum_mass_msun)
    if not np.isfinite(minimum) or minimum < 0:
        raise ValueError("The final mass cut must be finite and nonnegative")
    return WeightedPopulation(pop.mass_msun, pop.rmax_kpc, pop.vmax_km_s,
                              pop.weight, pop.survival*(pop.mass_msun >= minimum),
                              metadata={**pop.metadata, "minimum_final_mass_msun": minimum})


def weighted_quantile(values, weights, probabilities=(.16, .5, .84)):
    """Generalized inverse of a deterministic weighted CDF (no interpolation)."""
    values, weights = np.broadcast_arrays(np.asarray(values, dtype=float),
                                          np.asarray(weights, dtype=float))
    probabilities = np.asarray(probabilities, dtype=float)
    if np.any(~np.isfinite(weights)) or np.any(weights < 0):
        raise ValueError("Quantile weights must be finite and nonnegative")
    if np.any(~np.isfinite(probabilities)) or np.any((probabilities < 0) | (probabilities > 1)):
        raise ValueError("Quantile probabilities must lie in [0, 1]")
    live = weights > 0
    if np.any(~np.isfinite(values[live])):
        raise ValueError("Positive-weight quantile values must be finite")
    if not np.any(live):
        return np.full(probabilities.shape, np.nan)
    v, w = values[live].ravel(), weights[live].ravel()
    order = np.argsort(v, kind="stable")
    v, w = v[order], w[order]
    cumulative = np.cumsum(w)
    indices = np.searchsorted(cumulative, probabilities*cumulative[-1], side="left")
    return v[np.minimum(indices, len(v)-1)]


def _ratio(numerator, denominator):
    return float(numerator/denominator) if denominator > 0 else None


def _joint_tail_number(counts):
    """Sum disjoint overflow strips, avoiding cancellation against the total."""
    return float(counts[0].sum()+counts[-1].sum()
                 +counts[1:-1,0].sum()+counts[1:-1,-1].sum())


def _histogram_metrics(reference, model, injected_reference):
    reference, model = np.asarray(reference, dtype=float), np.asarray(model, dtype=float)
    nr, nm = float(reference.sum()), float(model.sum())
    delta = model-reference
    l1 = float(np.abs(delta).sum())
    result = {"reference_number": nr, "model_number": nm,
              "number_ratio": _ratio(nm, nr), "absolute_l1_counts": l1,
              "l1_per_reference_surviving_number": _ratio(l1, nr),
              "l1_per_reference_injected_number": _ratio(l1, injected_reference),
              "model_number_in_reference_empty_bins_fraction": _ratio(float(model[reference == 0].sum()), nm),
              "reference_number_in_model_empty_bins_fraction": _ratio(float(reference[model == 0].sum()), nr)}
    if nr > 0 and nm > 0:
        p, q = reference/nr, model/nm
        mix = .5*(p+q)
        pm, qm = p > 0, q > 0
        result.update(shape_total_variation=float(.5*np.abs(p-q).sum()),
                      shape_hellinger=float(np.sqrt(.5*np.square(np.sqrt(p)-np.sqrt(q)).sum())),
                      shape_jensen_shannon_nats=float(.5*(np.sum(p[pm]*np.log(p[pm]/mix[pm]))
                                                         +np.sum(q[qm]*np.log(q[qm]/mix[qm])))))
    else:
        result.update(shape_total_variation=None, shape_hellinger=None, shape_jensen_shannon_nats=None)
    return result


def _cdf_at_sorted(values, weights, query):
    order = np.argsort(values, kind="stable")
    values, weights = values[order], weights[order]
    cumulative = np.r_[0., np.cumsum(weights)]
    return cumulative[np.searchsorted(values, query, side="right")]


def weighted_cdf_distance(reference, model, observable="mass_msun"):
    """Exact CDF supremum over all quadrature support points, with all tails."""
    ref, mod = as_population(reference), as_population(model)
    ra, ma = ref.effective_weight > 0, mod.effective_weight > 0
    rv, mv = np.asarray(ref.values(observable))[ra], np.asarray(mod.values(observable))[ma]
    rw, mw = ref.effective_weight[ra], mod.effective_weight[ma]
    nr, nm = float(rw.sum()), float(mw.sum())
    query = np.union1d(rv, mv)
    if len(query):
        rcdf, mcdf = _cdf_at_sorted(rv, rw, query), _cdf_at_sorted(mv, mw, query)
        absolute = float(np.max(np.abs(mcdf-rcdf)))
        normalized = float(np.max(np.abs(mcdf/nm-rcdf/nr))) if nr > 0 and nm > 0 else None
    else:
        absolute, normalized = 0., None
    return {"absolute_cdf_supremum_counts": absolute,
            "cdf_supremum_per_reference_surviving_number": _ratio(absolute, nr),
            "cdf_supremum_per_reference_injected_number": _ratio(absolute, float(ref.weight.sum())),
            "conditional_shape_ks": normalized,
            "convention": "right-continuous weighted CDF over exact support points; no histogram binning"}


def conditional_structure(population, mass_edges_msun, probabilities=(.16, .5, .84)):
    """Number-weighted structural quantiles within final-mass bins.

    Quantiles describe a distribution's spread. They are not confidence
    intervals. Cell counts and Kish weight concentration are diagnostics of
    deterministic quadrature support, not Poisson sample sizes.
    """
    pop = as_population(population)
    edges = np.asarray(mass_edges_msun, dtype=float)
    if edges.ndim != 1 or len(edges) < 2 or np.any(~np.isfinite(edges)) or np.any(np.diff(edges) <= 0):
        raise ValueError("Conditional mass edges must be finite and increasing")
    result = {"mass_edges_msun": edges, "probabilities": np.asarray(probabilities, dtype=float),
              "number": np.zeros(len(edges)-1), "positive_weight_rows": np.zeros(len(edges)-1, dtype=int),
              "kish_weight_concentration": np.zeros(len(edges)-1),
              "vmax_quantiles_km_s": np.full((len(edges)-1, len(probabilities)), np.nan),
              "rmax_quantiles_kpc": np.full((len(edges)-1, len(probabilities)), np.nan)}
    index = np.searchsorted(edges, pop.mass_msun, side="right")-1
    active = pop.effective_weight > 0
    for i in range(len(edges)-1):
        mask = active & (index == i)
        weight = pop.effective_weight[mask]
        if not len(weight): continue
        result["number"][i] = weight.sum()
        result["positive_weight_rows"][i] = len(weight)
        result["kish_weight_concentration"][i] = weight.sum()**2/np.dot(weight, weight)
        result["vmax_quantiles_km_s"][i] = weighted_quantile(pop.vmax_km_s[mask], weight, probabilities)
        result["rmax_quantiles_kpc"][i] = weighted_quantile(pop.rmax_kpc[mask], weight, probabilities)
    return result


@dataclass
class PopulationComparison:
    summary: dict
    arrays: dict[str, np.ndarray]

    def save(self, directory):
        output = Path(directory)
        output.mkdir(parents=True, exist_ok=True)
        (output/"comparison.json").write_text(json.dumps(self.summary, indent=2, allow_nan=False)+"\n")
        np.savez_compressed(output/"comparison.npz", **self.arrays)
        return output


def compare_populations(reference, model, mass_edges_msun, vmax_edges_km_s,
                        rmax_edges_kpc, *, resolved_mass_cuts=(0., 1e6),
                        conditional_mass_edges=None):
    """Compare spatial marginals at common definitions, bins and mass cuts.

    No count normalization is applied before absolute distributions are
    compared. The separately labelled shape metrics normalize each surviving
    selection. Every mass cut is applied to each model's own final bound mass.
    """
    ref, mod = as_population(reference), as_population(model)
    mass_edges = np.asarray(mass_edges_msun, dtype=float)
    velocity_edges = np.asarray(vmax_edges_km_s, dtype=float)
    radius_edges = np.asarray(rmax_edges_kpc, dtype=float)
    for edges in (mass_edges, velocity_edges, radius_edges):
        if edges.ndim != 1 or len(edges) < 2 or np.any(~np.isfinite(edges)) or np.any(edges <= 0) or np.any(np.diff(edges) <= 0):
            raise ValueError("Logarithmic histogram edges must be finite, positive and increasing")
    conditional_edges = mass_edges if conditional_mass_edges is None else np.asarray(conditional_mass_edges, dtype=float)
    cuts = np.asarray(resolved_mass_cuts, dtype=float)
    if cuts.ndim != 1 or not len(cuts) or np.any(~np.isfinite(cuts)) or np.any(cuts < 0) or len(np.unique(cuts)) != len(cuts):
        raise ValueError("Provide distinct finite nonnegative final-mass cuts")
    injected = float(ref.weight.sum())
    arrays = {"mass_edges_msun": mass_edges, "vmax_edges_km_s": velocity_edges,
              "rmax_edges_kpc": radius_edges, "resolved_mass_cuts_msun": cuts,
              "conditional_mass_edges_msun": conditional_edges,
              "conditional_probabilities": np.array([.16, .5, .84])}
    summary = {"schema_version": 1, "reference_totals": ref.totals(), "model_totals": mod.totals(),
               "reference_positive_weight_rows": int(np.count_nonzero(ref.effective_weight)),
               "model_positive_weight_rows": int(np.count_nonzero(mod.effective_weight)),
               "injected_number_relative_difference": _ratio(float(mod.weight.sum()-ref.weight.sum()), injected),
               "normalization": "absolute expected number per host; conditional-shape statistics separately normalize surviving selections",
               "histogram_convention": "left-closed right-open; last edge belongs to overflow; both tails retained on every axis",
               "marginalization": "positions, velocities and host-centric radii are integrated out by summing expected number weights",
               "selection": "each final bound-mass threshold is applied separately to each model's final mass",
               "quantile_interpretation": "weighted 16/50/84 percentiles of the predicted population, not statistical error bars",
               "empty_support_warning": "empty-bin fractions and fine-bin shape distances are sensitive to deterministic quadrature resolution",
               "selections": []}
    for k, cut in enumerate(cuts):
        prefix = f"cut_{k:02d}_"
        selected = (select_mass(ref, cut), select_mass(mod, cut))
        histograms = []
        for label, pop in zip(("ref", "model"), selected):
            mass = pop.mass_function(mass_edges)
            joint = pop.vmax_rmax(velocity_edges, radius_edges)
            histograms.append((mass, joint))
            values = {"mass_counts": mass.counts, "mass_density": mass.density("log10"),
                      "cumulative_above": mass.cumulative_above(), "cumulative_below": mass.cumulative_below(),
                      "joint_counts": joint.counts, "joint_density": joint.density("log10"),
                      "surviving_number": np.array(pop.effective_weight.sum()),
                      "bound_mass_msun": np.array(pop.moment("mass_msun"))}
            structure = conditional_structure(pop, conditional_edges)
            values.update({"conditional_"+name: value for name, value in structure.items()
                           if name not in ("mass_edges_msun", "probabilities")})
            arrays.update({prefix+label+"_"+name: value for name, value in values.items()})
            if k == 0:
                # Convenient aliases always refer to the first declared cut.
                arrays.update({label+"_"+name: value for name, value in values.items()})
        rm, rj = histograms[0]
        mm, mj = histograms[1]
        row = {"index": k, "minimum_final_mass_msun": float(cut),
               "reference": selected[0].totals(), "model": selected[1].totals(),
               "mass_histogram": _histogram_metrics(rm.counts, mm.counts, injected),
               "joint_histogram": _histogram_metrics(rj.counts, mj.counts, injected),
               "mass_exact_cdf": weighted_cdf_distance(*selected, "mass_msun"),
               "vmax_exact_cdf": weighted_cdf_distance(*selected, "vmax_km_s"),
               "rmax_exact_cdf": weighted_cdf_distance(*selected, "rmax_kpc"),
               "mass_histogram_tail_counts": {"reference": [float(rm.counts[0]), float(rm.counts[-1])],
                                               "model": [float(mm.counts[0]), float(mm.counts[-1])]},
               "joint_number_outside_interior_bins": {"reference": _joint_tail_number(rj.counts),
                                                        "model": _joint_tail_number(mj.counts)},
               "binned_mass_shape_cdf_supremum": None}
        nr, nm = float(rm.counts.sum()), float(mm.counts.sum())
        if nr > 0 and nm > 0:
            row["binned_mass_shape_cdf_supremum"] = float(np.max(np.abs(np.cumsum(mm.counts)/nm-np.cumsum(rm.counts)/nr)))
        summary["selections"].append(row)
    return PopulationComparison(summary, arrays)
