#!/usr/bin/env python3
"""Pinned SASHIMI-C catalogue and convention bridge for orbital comparisons.

This is a comparison utility, not an orbital solver dependency. It calls the
unchanged native SASHIMI-C public catalogue API, retains every pre-selection
quadrature cell, and exports both stock NFW-parameter peaks and physical peaks
of the finite retained-mass NFW sphere. No prompt-cusp spectrum is required.
"""
from __future__ import annotations

from contextlib import contextmanager
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT/"external/sashimi-c-reference"
COMMIT = "7a42a167fdbb91ad92a32285ce6de97280f34fc5"
SOURCE_SHA256 = {
    "sashimi_c.py": "5bb81da8f92454b0c3436231b599562cd789ac9594da8e82ad4b45c5edad1cd6",
    "picard_tidal_stripping.py": "fd184384e324723edd8ddefbe45174c755f307f647c26c36fd2cd4c70fc7cf70",
}
DEFAULT_CONFIG = {
    "M0_msun": 1e12, "redshift": 0., "dz": .5, "zmax": 4.,
    "N_ma": 16, "N_herm": 3, "N_hermNa": 40, "sigmalogc": .128,
    "logmamin": 6., "logmamax": 11., "Na_model": 3,
    "ct_th": 0., "profile_change": True, "M0_at_redshift": False,
    "method": "picard_table",
}


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


@contextmanager
def _reference_import(reference_dir=REFERENCE):
    """Load the pinned files while restoring pre-existing module registrations."""
    directory = Path(reference_dir).resolve()
    before = {name: _sha(directory/name) for name in SOURCE_SHA256}
    if before != SOURCE_SHA256:
        raise ValueError("SASHIMI reference sources differ from the pinned comparison revision")
    module_names = ("picard_tidal_stripping", "_orbital_comparison_native_sashimi")
    saved = {name: sys.modules.get(name) for name in module_names}
    try:
        loaded = None
        for name, filename in zip(module_names, ("picard_tidal_stripping.py", "sashimi_c.py")):
            spec = importlib.util.spec_from_file_location(name, directory/filename)
            module = importlib.util.module_from_spec(spec)
            sys.modules[name] = module
            spec.loader.exec_module(module)
            loaded = module
        yield loaded, before
    finally:
        for name, original in saved.items():
            if original is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = original
        after = {name: _sha(directory/name) for name in SOURCE_SHA256}
        if before != after:
            raise RuntimeError("Reference source changed during execution")


def _nfw_f(x):
    x = np.asarray(x, dtype=float)
    regular = np.log1p(x)-x/(1+x)
    small = x*x*(.5+x*(-2/3+x*(.75+x*(-.8+x*(5/6-x*6/7)))))
    return np.where(x < 1e-4, small, regular)


def exact_nfw_truncation(target):
    """Invert f(c) using vectorized bisection; postprocessing only."""
    target = np.asarray(target, dtype=float)
    if np.any(~np.isfinite(target)) or np.any(target <= 0):
        raise ValueError("NFW enclosed-mass targets must be finite and positive")
    lower = np.zeros_like(target)
    upper = np.maximum(1., np.exp(np.minimum(target+1., 700.)))
    for _ in range(72):
        middle = (lower+upper)/2
        below = _nfw_f(middle) < target
        lower = np.where(below, middle, lower)
        upper = np.where(below, upper, middle)
    return (lower+upper)/2


def finite_nfw_peaks(mass, rs, rhos, gravitational_constant):
    """Actual Vmax and rmax of an NFW sphere enclosing exactly ``mass``.

    Input units: Msun, kpc, Msun/kpc^3 and kpc*(km/s)^2/Msun.
    The native public ct is retained separately, since its linear inverse
    table does not close mass exactly for very small truncation radii.
    """
    mass, rs, rhos = np.broadcast_arrays(mass, rs, rhos)
    mass_scale = 4*np.pi*rhos*rs**3
    ct = exact_nfw_truncation(mass/mass_scale)
    x_peak = np.minimum(2.1625815870646098, ct)
    radius = rs*x_peak
    vmax = np.sqrt(gravitational_constant*mass_scale*_nfw_f(x_peak)/radius)
    return vmax, radius, ct


def common_domain_source(arrays, z_min=.2, z_max=None):
    """Reweight a native source on explicitly shared accretion-redshift support.

    Return ``(weight, mask, metadata)`` in the original flattened cell order.
    Native weights and evolved properties remain unchanged. The selected source
    uses the native node-weight rule Na/(1+z), normalized to its double Simpson
    integral over log(m200) and log(1+z), followed by concentration quadrature.
    This is a source quadrature convention, with each physical evolution model
    retaining its own response to the shared inputs.
    """
    from scipy.integrate import simpson
    zgrid = np.asarray(arrays["source_z_acc"], dtype=float)
    mgrid = np.asarray(arrays["source_m200_grid_msun"], dtype=float)
    source = np.asarray(arrays["source_Na"], dtype=float)
    if source.shape != (len(zgrid), len(mgrid)):
        raise ValueError("Source array must have (z_acc,m200) axes")
    if not np.isfinite(z_min) or (z_max is not None and not np.isfinite(z_max)):
        raise ValueError("Common redshift limits must be finite")
    upper = float(zgrid[-1]) if z_max is None else float(z_max)
    if upper <= z_min:
        raise ValueError("Common redshift limits must be ordered")
    chosen = (zgrid >= z_min-1e-12) & (zgrid <= upper+1e-12)
    if np.count_nonzero(chosen) < 2:
        raise ValueError("At least two redshift nodes are required for a shared source integral")
    zs, src = zgrid[chosen], source[chosen]
    number = float(simpson(simpson(src, x=np.log(mgrid), axis=-1), x=np.log1p(zs)))
    node_weight = np.zeros_like(source)
    selected_weight = src/(1+zs[:, None])
    if not np.isfinite(number) or number < 0 or np.any(selected_weight < 0):
        raise ValueError("Common source quadrature must be finite and nonnegative")
    if number > 0:
        selected_weight *= number/selected_weight.sum()
    else:
        selected_weight.fill(0.)
    node_weight[chosen] = selected_weight
    iz, im, ic = (np.asarray(arrays[key], dtype=int) for key in
                  ("z_index", "mass_index", "concentration_index"))
    weights = node_weight[iz, im]*np.asarray(arrays["source_concentration_weight"])[ic]
    mask = chosen[iz]
    alive = np.asarray(arrays["survival"], dtype=bool)
    meta = {
        "requested_z_min": float(z_min), "requested_z_max": upper,
        "actual_z_min": float(zs[0]), "actual_z_max": float(zs[-1]),
        "redshift_nodes": len(zs), "mass_nodes": len(mgrid),
        "selected_cells": int(mask.sum()),
        "m200_min_msun": float(mgrid[0]), "m200_max_msun": float(mgrid[-1]),
        "number": float(weights.sum()),
        "accreted_mvir_mass_msun": float(np.sum(weights*arrays["mvir_acc_msun"])),
        "surviving_number": float(np.sum(weights*alive)),
        "surviving_bound_mass_msun": float(np.sum(weights*alive*arrays["mass_msun"])),
        "weight_rule": "Na/(1+z), normalized to double-Simpson integral on selected z nodes in log(m200),log(1+z); unchanged concentration Hermite weights",
        "native_arrays": "all native cells, physical outputs, and original weight are retained",
    }
    return weights, mask, meta


def run_reference(config=None, *, repeats=3, output_dir=None, reference_dir=REFERENCE,
                  common_z_min=None):
    """Execute a fresh native catalogue for each timed repeat.

    Returns ``(arrays, metadata)``. Arrays retain flattened (z,c,m200) ordering
    including cells that fail ct selection. Timing includes a new native model
    and its complete source, stripping, concentration and structure calculation;
    loading source, diagnostics, common-bin histograms and file IO are separate.
    """
    cfg = {**DEFAULT_CONFIG, **(config or {})}
    unknown = set(cfg)-set(DEFAULT_CONFIG)
    if unknown:
        raise ValueError(f"Unknown native comparison settings: {sorted(unknown)}")
    if not isinstance(repeats, int) or repeats < 1:
        raise ValueError("repeats must be a positive integer")
    samples = []
    import_started = time.perf_counter()
    with _reference_import(reference_dir) as (native, hashes):
        import_seconds = time.perf_counter()-import_started
        options = dict(cfg)
        M0 = options.pop("M0_msun")
        for _ in range(repeats):
            started = time.perf_counter()
            model = native.subhalo_properties(prompt_cusps=False)
            raw = model.subhalo_properties_calc(M0*model.Msun, **options)
            samples.append(time.perf_counter()-started)
        keys = ("m200_acc_msun", "z_acc", "rs_acc_kpc", "rhos_acc_msun_kpc3",
                "mass_msun", "rs_kpc", "rhos_msun_kpc3", "ct", "weight", "survival")
        arrays = {key: np.asarray(value).copy() for key, value in zip(keys, raw)}
        arrays["rs_acc_kpc"] /= model.kpc
        arrays["rs_kpc"] /= model.kpc
        arrays["rhos_acc_msun_kpc3"] /= model.Msun/model.kpc**3
        arrays["rhos_msun_kpc3"] /= model.Msun/model.kpc**3
        arrays["mass_msun"] /= model.Msun
        arrays["m200_acc_msun"] /= model.Msun
        mvir = model.Mvir_from_M200_fit(arrays["m200_acc_msun"]*model.Msun, arrays["z_acc"])/model.Msun
        virial_overdensity = model.Delc(model.OmegaM*(1+arrays["z_acc"])**3/model.g(arrays["z_acc"])-1)
        rvir = (3*mvir*model.Msun/(4*np.pi*model.rhocrit0*model.g(arrays["z_acc"])*virial_overdensity))**(1/3)/model.kpc
        arrays.update(mvir_acc_msun=mvir, virial_radius_acc_kpc=rvir,
                      concentration_acc=rvir/arrays["rs_acc_kpc"])
        G = float(model.G/(model.kpc*(model.km/model.s)**2/model.Msun))
        for suffix, rs_key, rhos_key in (("", "rs_kpc", "rhos_msun_kpc3"), ("_acc", "rs_acc_kpc", "rhos_acc_msun_kpc3")):
            rs, rho = arrays[rs_key], arrays[rhos_key]
            arrays[f"rmax_parameter{suffix}_kpc"] = 2.163*rs
            arrays[f"vmax_parameter{suffix}_km_s"] = np.sqrt(4*np.pi*G*rho/4.625)*rs
        vp, rp, ct = finite_nfw_peaks(arrays["mass_msun"], arrays["rs_kpc"], arrays["rhos_msun_kpc3"], G)
        arrays.update(vmax_physical_km_s=vp, rmax_physical_kpc=rp, ct_exact=ct)
        arrays["survival_ct077"] = arrays["ct"] > .77
        # EPS diagnostics are outside timed reference solves.
        zgrid = np.unique(arrays["z_acc"])
        mgrid = np.unique(arrays["m200_acc_msun"])
        source = model.Na_calc(mgrid*model.Msun, zgrid, model.M0,
                               z0=0., N_herm=cfg["N_hermNa"], Nrand=1000, Na_model=cfg["Na_model"])
        arrays.update(source_Na=source, source_z_acc=zgrid, source_m200_grid_msun=mgrid,
                      z_index=np.repeat(np.arange(len(zgrid)), cfg["N_herm"]*cfg["N_ma"]),
                      concentration_index=np.tile(np.repeat(np.arange(cfg["N_herm"]), cfg["N_ma"]), len(zgrid)),
                      mass_index=np.tile(np.arange(cfg["N_ma"]), len(zgrid)*cfg["N_herm"]))
        xherm, wherm = np.polynomial.hermite.hermgauss(cfg["N_herm"])
        arrays["concentration_normal_score"] = np.sqrt(2)*xherm[arrays["concentration_index"]]
        arrays["source_concentration_weight"] = wherm/np.sqrt(np.pi)
        host_z = np.unique(np.r_[cfg["redshift"], zgrid])
        host200 = model.Mzzi(model.M0, host_z, 0.)
        hostvir = model.Mvir_from_M200_fit(host200, host_z)
        hostrvir = (3*hostvir/(4*np.pi*model.rhocrit(host_z)*model.Delc(model.OmegaM*(1+host_z)**3/model.g(host_z)-1)))**(1/3)
        hostr200 = (3*host200/(4*np.pi*model.rhocrit(host_z)*200))**(1/3)
        hostc200 = model.conc200(host200, host_z)
        arrays.update(host_z=host_z, host_m200_msun=host200/model.Msun,
                      host_mvir_msun=hostvir/model.Msun, host_rvir_kpc=hostrvir/model.kpc,
                      host_c200=hostc200, host_cvir=hostc200*hostrvir/hostr200)
        total_weight = float(arrays["weight"].sum())
        alive = arrays["survival"].astype(bool)
        profile_mass_legacy = 4*np.pi*arrays["rhos_msun_kpc3"]*arrays["rs_kpc"]**3*_nfw_f(arrays["ct"])
        metadata = {
            "reference": "SASHIMI-C native public subhalo_properties_calc",
            "repository": "https://github.com/shinichiroando/sashimi-c", "commit": COMMIT,
            "source_sha256": hashes, "config": cfg,
            "cosmology": {"omega_m": model.OmegaM, "omega_b": model.OmegaB, "h": model.h,
                          "variance": "Ludlow analytic fit; prompt_cusps=False"},
            "G_kpc_kms2_msun": G, "seconds_per_gyr": model.yr/model.s*1e9,
            "grid_shape_z_concentration_mass": [len(zgrid), cfg["N_herm"], cfg["N_ma"]],
            "timing": {"samples_s": samples, "median_s": float(np.median(samples)), "min_s": min(samples),
                       "reference_module_import_s": import_seconds,
                       "first_fresh_model_s": samples[0],
                       "subsequent_fresh_model_median_s": float(np.median(samples[1:])) if len(samples)>1 else None,
                       "reference_import_plus_first_s": import_seconds+samples[0],
                       "scope": "each sample: fresh native model + EPS source + stripping + concentration + structure; excludes module import, diagnostic export and IO",
                       "initialization_scope": "reference import plus first excludes Python startup and this bridge's NumPy import; dependency modules already imported by the caller can shorten import time"},
            "population": {"quadrature_cells": len(alive), "injected_number": total_weight,
                           "surviving_number": float(arrays["weight"][alive].sum()),
                           "bound_mass_msun": float(np.sum(arrays["weight"][alive]*arrays["mass_msun"][alive]))},
            "conventions": {
                "source": "m200 at accretion; weights are expected counts per host, not realized objects",
                "initial_bound_mass": "Mvir converted from m200 before stripping",
                "host_anchor": "M200 at z=0; Mzzi(M0,z,0) history, converted to Mvir for stripping",
                "flatten_order": "z_acc, concentration Hermite node, m200",
                "native_peak": "rmax=2.163rs and vmax=sqrt(4piG rho_s/4.625)rs; ignores whether rt lies below that peak",
                "physical_peak": "true peak of the sharp truncated NFW profile with exact mass closure; this is an explicit derived convention",
                "survival": "native ct > requested threshold; default0 and legacy0.77 both exported",
                "spatial_scope": "The native catalogue has no radius coordinate; comparisons must declare all-orbit versus inside-current-Rvir selection",
            },
            "definition_diagnostics": {
                "weight_fraction_with_ct_exact_below_nfw_peak": float(np.sum(arrays["weight"]*(ct < 2.1625815870646098))/total_weight) if total_weight else 0.,
                "weight_fraction_removed_by_ct077": float(np.sum(arrays["weight"]*~arrays["survival_ct077"])/total_weight) if total_weight else 0.,
                "max_native_ct_mass_closure_relative_error": float(np.max(np.abs(profile_mass_legacy/arrays["mass_msun"]-1))),
            },
            "python": platform.python_version(), "numpy": np.__version__,
        }
    if common_z_min is not None:
        cw, cm, common_meta = common_domain_source(arrays, common_z_min)
        arrays["comparison_source_weight"] = cw
        arrays["comparison_source_mask"] = cm
        metadata["common_support"] = common_meta
    for key, value in arrays.items():
        if np.any(~np.isfinite(value)):
            raise ArithmeticError(f"Nonfinite native comparison output {key}")
    if np.any(arrays["weight"] < 0):
        raise ArithmeticError("Native source weights are negative")
    if output_dir is not None:
        output = Path(output_dir)
        output.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(output/"reference_catalogue.npz", **arrays)
        (output/"reference_metadata.json").write_text(json.dumps(metadata, indent=2, allow_nan=False)+"\n")
    return arrays, metadata


def assess_saved_convergence(directory=ROOT/"results/orbit_sashimi/reference"):
    """Compare four existing native grids without additional integrations.

    Ratios and distances use the more resolved member as the reference.
    The full conditional quantiles and cumulative counts are retained in JSON.
    """
    from subhalo_transport.distribution_comparison import compare_populations, conditional_structure
    from subhalo_transport.observables import WeightedPopulation
    directory = Path(directory)
    paths = {"production": directory, "refined": directory/"refined",
             "mass_refined": directory/"mass_refined", "twice_refined": directory/"twice_refined"}
    mass_edges = 10**np.arange(3., 11.0001, .2)
    velocity_edges = 10**np.arange(-1., 2.36001, .12)
    radius_edges = 10**np.arange(-3., 2.10001, .15)
    conditional_edges = 10**np.arange(4., 10.5001, .5)
    thresholds = np.array([1e4, 1e5, 1e6, 1e7, 1e8, 1e9])
    populations, conditions, levels = {}, {}, {}
    for name, path in paths.items():
        with np.load(path/"reference_catalogue.npz") as arrays:
            pop = WeightedPopulation(arrays["mass_msun"], arrays["rmax_physical_kpc"],
                                     arrays["vmax_physical_km_s"],
                                     arrays["comparison_source_weight"], arrays["survival"])
        populations[name] = pop
        conditions[name] = conditional_structure(pop, conditional_edges)
        native_metadata = json.loads((path/"reference_metadata.json").read_text())
        levels[name] = {"config": native_metadata["config"], "common_support": native_metadata["common_support"],
                        "cumulative_number_ge_threshold": [float(np.sum(pop.effective_weight*(pop.mass_msun >= cut))) for cut in thresholds],
                        "conditional_structure": conditions[name]}
    pairs = [("production", "refined"), ("refined", "mass_refined"),
             ("mass_refined", "twice_refined"), ("production", "twice_refined"),
             ("refined", "twice_refined")]
    comparisons = {}
    for coarse, fine in pairs:
        comparison = compare_populations(populations[fine], populations[coarse], mass_edges,
                                         velocity_edges, radius_edges, resolved_mass_cuts=(0.,1e6),
                                         conditional_mass_edges=conditional_edges)
        numerator = np.asarray(levels[coarse]["cumulative_number_ge_threshold"])
        denominator = np.asarray(levels[fine]["cumulative_number_ge_threshold"])
        ratios = np.full_like(numerator, np.nan)
        np.divide(numerator, denominator, out=ratios, where=denominator > 0)
        differences = {}
        support = (conditional_edges[:-1] >= 1e6) & (conditions[coarse]["number"] > 0) & (conditions[fine]["number"] > 0)
        for field in ("vmax_quantiles_km_s", "rmax_quantiles_kpc"):
            c = conditions[coarse][field]
            f = conditions[fine][field]
            delta = np.log10(c/f)
            median_shift = np.abs(delta[support, 1])
            differences[field] = {"coarse_over_fine": c/f, "log10_coarse_over_fine": delta,
                                  "resolved_median_shift_max_abs_dex": float(np.max(median_shift)) if len(median_shift) else None,
                                  "resolved_median_shift_median_abs_dex": float(np.median(median_shift)) if len(median_shift) else None}
        comparisons[f"{coarse}_versus_{fine}"] = {
            "coarse": coarse, "fine_reference": fine,
            "cumulative_number_ratio_coarse_over_fine": ratios,
            "conditional_quantile_differences": differences,
            "metrics": comparison.summary,
        }
    summary = {
        "scope": "Existing native SASHIMI-C outputs, shared infall support z=[0.2,4], m200=[1e6,1e10] Msun, three fixed concentration Hermite nodes; no new physical integrations",
        "peak_convention": "true circular-speed peak of the retained finite NFW profile with exact mass closure",
        "ratio_convention": "coarser source grid divided by the more resolved source grid",
        "bin_convention": "explicit underflow and overflow; 2D TV is conditional number-normalized shape distance",
        "interpretation": "resolution differences of deterministic quadrature; concentration-order, physical-model, and orbital-response errors are separate",
        "mass_edges_msun": mass_edges, "vmax_edges_km_s": velocity_edges, "rmax_edges_kpc": radius_edges,
        "log10_vmax_bin_width": .12, "log10_rmax_bin_width": .15,
        "cumulative_thresholds_msun": thresholds, "conditional_mass_edges_msun": conditional_edges,
        "conditional_quantile_probabilities": [.16,.5,.84], "levels": levels, "comparisons": comparisons,
    }
    def serializable(value):
        if isinstance(value, np.ndarray): return serializable(value.tolist())
        if isinstance(value, dict): return {key: serializable(item) for key,item in value.items()}
        if isinstance(value, (list,tuple)): return [serializable(item) for item in value]
        if isinstance(value, (float,np.floating)) and not np.isfinite(value): return None
        return value
    summary = serializable(summary)
    (directory/"convergence_summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    return summary


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--output", type=Path, default=ROOT/"results/orbit_sashimi/reference")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--common-z-min", type=float,
                        help="Optional shared accretion-redshift lower bound; native outputs remain intact")
    parser.add_argument("--convergence-only", action="store_true",
                        help="Compare existing four native grids under --output; performs no integrations")
    args = parser.parse_args()
    if args.convergence_only:
        summary = assess_saved_convergence(args.output)
        print(json.dumps({"output": str(args.output/"convergence_summary.json"),
                          "pairs": list(summary["comparisons"])}, indent=2))
        return
    config = json.loads(args.config.read_text()) if args.config else None
    _, metadata = run_reference(config, repeats=args.repeats, output_dir=args.output,
                                common_z_min=args.common_z_min)
    print(json.dumps({"output": str(args.output), "population": metadata["population"],
                      "timing": metadata["timing"], "definition_diagnostics": metadata["definition_diagnostics"],
                      "common_support": metadata.get("common_support")}, indent=2))


if __name__ == "__main__": main()
