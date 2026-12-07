#!/usr/bin/env python3
"""Validate a response bank at deterministic interior, held-out points.

Direct orbits use the bank's physical parameters and circularity quadrature.
Positive interpolation is checked independently of ODE refinement. The
held-out design covers parameter cells with equal source weight: its pooled
errors are not claims about cosmological source-weighted errors.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from copy import deepcopy
import hashlib
import inspect
import itertools
import json
from pathlib import Path
import time

import numpy as np
from scipy.stats import wasserstein_distance

from subhalo_transport.cosmological import CosmologicalModel, CosmologyParameters
from subhalo_transport.distribution_comparison import compare_populations, weighted_quantile
from subhalo_transport.observables import WeightedPopulation
from subhalo_transport.orbital_cosmological_response import _one_response, project_source
from subhalo_transport.orbital_profiles import G_ORBIT, KM_S_TO_KPC_GYR, NFW_VMAX_X, nfw_mass_function


STATUSES = ("surviving", "merged", "disrupted", "unresolved")
FIELDS = ("mass_fraction", "vmax_ratio", "rmax_ratio", "radius_over_host_virial_radius")


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False)+"\n")


def interior_points(configuration, count=24, seed=20261203):
    """Balanced mass-ratio cells; permuted z/c cells and interior offsets."""
    if count < 1:
        raise ValueError("Provide at least one held-out point")
    axes = configuration["axes"]
    transformed = (np.log1p(axes["z_acc"]), np.log(axes["concentration"]),
                   np.log1p(np.asarray(axes["mass_ratio"])/.001))
    zc_cells = list(itertools.product(range(len(transformed[0])-1), range(len(transformed[1])-1)))
    nmu = len(transformed[2])-1
    rng = np.random.default_rng(seed)
    groups = [rng.permutation(len(zc_cells)) for _ in range(nmu)]
    points, cells = [], []
    for i in range(count):
        mu_cell = i % nmu
        ordinal = i//nmu
        iz, ic = zc_cells[groups[mu_cell][ordinal % len(zc_cells)]]
        cell = (iz, ic, mu_cell)
        fraction = rng.uniform(.2, .8, 3)
        values = [axis[j]+f*(axis[j+1]-axis[j])
                  for axis, j, f in zip(transformed, cell, fraction)]
        points.append((np.expm1(values[0]), np.exp(values[1]), .001*np.expm1(values[2])))
        cells.append(cell)
    return np.asarray(points), np.asarray(cells, dtype=int)


def source_at_points(configuration, points):
    """Exact NFW initial states in the same independent cosmological model."""
    model = CosmologicalModel(cosmology=CosmologyParameters(**configuration["cosmology"]))
    za, concentration, mu = points.T
    host_mass = model.mvir_from_m200(model.host_mass_m200(configuration["host_m200_msun"], za), za)
    ma = mu*host_mass
    rho_vir = model.rhocrit0*model.expansion_squared(za)*model.virial_overdensity(za)
    rvir = (3*ma/(4*np.pi*rho_vir))**(1/3)
    rs = rvir/concentration
    rho = ma/(4*np.pi*rs**3*nfw_mass_function(concentration))
    x = np.minimum(NFW_VMAX_X, concentration)
    racc = rs*x
    vacc = np.sqrt(4*np.pi*(G_ORBIT/KM_S_TO_KPC_GYR**2)*rho*rs**2*nfw_mass_function(x)/x)
    z0 = configuration["z_obs"]
    m0 = model.mvir_from_m200(model.host_mass_m200(configuration["host_m200_msun"], z0), z0)
    rho0 = model.rhocrit0*model.expansion_squared(z0)*model.virial_overdensity(z0)
    host_rvir = float((3*m0/(4*np.pi*rho0))**(1/3))
    return {"z_acc": za, "mvir_acc_msun": ma, "rs_acc_kpc": rs,
            "rhos_acc_msun_kpc3": rho, "weight": np.ones(len(points))}, racc, vacc, host_rvir


def source_quantile_points(configuration, path, count=24, mass_strata=8):
    """A reduced positive source, preserving total weight in infall-mass strata."""
    if count < mass_strata or mass_strata < 1:
        raise ValueError("Use at least one representative state per mass stratum")
    with np.load(path) as raw:
        source = {key: raw[key] for key in raw.files}
    weight = source.get("comparison_source_weight", source["weight"])
    model = CosmologicalModel(cosmology=CosmologyParameters(**configuration["cosmology"]))
    za, mass = source["z_acc"], source["mvir_acc_msun"]
    rho_vir = model.rhocrit0*model.expansion_squared(za)*model.virial_overdensity(za)
    concentration = (3*mass/(4*np.pi*rho_vir))**(1/3)/source["rs_acc_kpc"]
    host_mass = model.mvir_from_m200(model.host_mass_m200(configuration["host_m200_msun"], za), za)
    mu = mass/host_mass
    active = weight > 0
    logmass = np.log10(mass)
    edges = np.linspace(logmass[active].min(), np.nextafter(logmass[active].max(), np.inf), mass_strata+1)
    indices, represented, strata = [], [], []
    for k in range(mass_strata):
        mask = active & (logmass >= edges[k]) & (logmass < edges[k+1])
        candidates = np.flatnonzero(mask)
        if not len(candidates): continue
        order = np.lexsort((concentration[candidates], za[candidates]))
        candidates = candidates[order]
        local_weight = weight[candidates]
        total = float(local_weight.sum())
        n = count//mass_strata+(k < count % mass_strata)
        query = (np.arange(n)+.5)*total/n
        picked = candidates[np.searchsorted(np.cumsum(local_weight), query, side="left")]
        indices.extend(picked.tolist())
        represented.extend([total/n]*n)
        strata.append({"log10_mvir_acc_lower": float(edges[k]), "log10_mvir_acc_upper": float(edges[k+1]),
                       "represented_number": total, "representative_points": int(n)})
    indices = np.asarray(indices, dtype=int)
    points = np.column_stack((za[indices], concentration[indices], mu[indices]))
    return points, np.asarray(represented), {
        "source_catalogue": str(path), "source_sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest(),
        "source_row_indices": indices.tolist(), "weight_field": "comparison_source_weight" if "comparison_source_weight" in source else "weight",
        "strata": strata, "full_source_number": float(weight[active].sum()),
        "description": "Weighted midpoint quantiles sorted by z then concentration within log infall-mass strata; each stratum retains its exact source number",
        "limitation": "Reduced deterministic source audit; its own finite source quadrature limits population-level accuracy claims",
    }


def load_bank(path):
    path = Path(path)
    if path.is_file():
        return json.loads(path.read_text())
    if (path/"bank.json").exists():
        return json.loads((path/"bank.json").read_text())
    configuration = json.loads((path/"configuration.json").read_text())
    dimensions = [len(configuration["axes"][key]) for key in ("z_acc", "concentration", "mass_ratio", "eta")]
    files = [path/"nodes"/f"{i:05d}.json" for i in range(int(np.prod(dimensions)))]
    missing = [str(p) for p in files if not p.exists()]
    if missing:
        raise FileNotFoundError(f"Response bank is still incomplete: {len(missing)} missing nodes; rerun after construction completes")
    return {"configuration": configuration, "nodes": [json.loads(p.read_text()) for p in files]}


def verify_physical_sources(configuration):
    import subhalo_transport.orbital_cosmological_response as response_module
    source_root = Path(response_module.__file__).parent
    mismatches = []
    for name, expected in configuration.get("source_sha256", {}).items():
        actual = hashlib.sha256((source_root/name).read_bytes()).hexdigest()
        if actual != expected: mismatches.append(name)
    if mismatches:
        raise ValueError(f"Bank physics and current direct solver differ: {mismatches}; rebuild a matching bank")


def same_physics_and_numerics(first, second):
    keys = ("cosmology", "host_m200_msun", "z_obs", "host_mode", "physics", "integration")
    if any(first.get(key) != second.get(key) for key in keys):
        return False
    ah, bh = first.get("source_sha256", {}), second.get("source_sha256", {})
    return all(ah[name] == bh[name] for name in ah.keys() & bh.keys())


def run_direct(configuration, points, ids, directory, workers):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    eta = configuration["axes"]["eta"]
    tasks, rows = [], {}
    for source_id in ids:
        for e, value in enumerate(eta):
            index = int(source_id)*len(eta)+e
            output = directory/f"{index:05d}.json"
            if output.exists():
                rows[index] = json.loads(output.read_text())
            else:
                tasks.append((configuration, index, tuple(points[source_id])+(value,)))
    started = time.perf_counter()
    if workers <= 1:
        for task in tasks:
            row = _one_response(task)
            rows[row["index"]] = row
            write_json(directory/f"{row['index']:05d}.json", row)
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(_one_response, task) for task in tasks]
            for n, future in enumerate(as_completed(futures), 1):
                row = future.result()
                rows[row["index"]] = row
                write_json(directory/f"{row['index']:05d}.json", row)
                if n % 12 == 0:
                    print(f"{directory.name}: {n}/{len(tasks)} fresh held-out responses", flush=True)
    return [rows[k] for k in sorted(rows)], {
        "fresh_responses": len(tasks), "cached_responses": len(rows)-len(tasks),
        "wall_s": time.perf_counter()-started,
        "fresh_worker_s": float(sum(rows[task[1]]["wall_s"] for task in tasks)),
        "all_response_nfev": int(sum(row["nfev"] for row in rows.values())),
        "all_response_original_worker_s": float(sum(row["wall_s"] for row in rows.values())),
        "workers": workers,
    }


def reuse_matching_responses(baseline, configuration, points, output):
    """Reuse a direct response only at identical physics, numerics and point."""
    baseline = Path(baseline)
    previous = json.loads((baseline/"configuration.json").read_text())["bank_configuration"]
    if not same_physics_and_numerics(previous, configuration):
        return 0
    old_rows = [json.loads(path.read_text()) for path in (baseline/"direct_nodes").glob("*.json")]
    lookup = {tuple(row["coordinates"]): row for row in old_rows}
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    count = 0
    eta = configuration["axes"]["eta"]
    for source_id, point in enumerate(points):
        for ie, value in enumerate(eta):
            key = tuple(point)+(value,)
            index = source_id*len(eta)+ie
            path = output/f"{index:05d}.json"
            if key in lookup and not path.exists():
                row = dict(lookup[key])
                row["reused_original_index"] = row["index"]
                row["index"] = index
                row["reused_from_validation"] = str(baseline)
                write_json(path, row)
                count += 1
    return count


def direct_distribution(rows, configuration, host_radius, point_weights=None):
    eta_weights = np.asarray(configuration["eta_weights"])
    index = np.array([row["index"] for row in rows], dtype=int)
    result = {"source_index": index//len(eta_weights), "weight": eta_weights[index % len(eta_weights)],
              "status": np.array([STATUSES.index(row["status"]) for row in rows], dtype=int)}
    if point_weights is not None:
        result["weight"] *= np.asarray(point_weights)[result["source_index"]]
    result.update({key: np.array([row[key] for row in rows]) for key in FIELDS[:3]})
    result[FIELDS[3]] = np.array([row["radius_kpc"] for row in rows])/host_radius
    return result


def interpolated_distribution(bank, source, host_radius, transform=None):
    started = time.perf_counter()
    projected = project_source(bank, source, structural_coordinates="profile_homology")
    if transform is not None:
        projected = transform(projected)
    elapsed = time.perf_counter()-started
    return {"source_index": projected["source_index"], "weight": projected["weight"],
            "status": projected["status_code"],
            "mass_fraction": projected["mass_msun"]/projected["mvir_acc_msun"],
            "vmax_ratio": projected["vmax_km_s"]/projected["vmax_acc_km_s"],
            "rmax_ratio": projected["rmax_kpc"]/projected["rmax_acc_kpc"],
            "radius_over_host_virial_radius": projected["radius_kpc"]/host_radius}, elapsed


def select(distribution, source_ids):
    mask = np.isin(distribution["source_index"], source_ids)
    return {key: value[mask] for key, value in distribution.items()}


def physical_population(distribution, source, rmax_acc, vmax_acc):
    origin = distribution["source_index"]
    return WeightedPopulation(source["mvir_acc_msun"][origin]*distribution["mass_fraction"],
                              rmax_acc[origin]*distribution["rmax_ratio"],
                              vmax_acc[origin]*distribution["vmax_ratio"],
                              distribution["weight"], (distribution["status"] == 0).astype(float),
                              metadata={"scope": "Reduced positive source for paired interpolation accuracy; not the full cosmological population"})


def conditional_cdf_metrics(rv, rw, mv, mw, injected_reference):
    ra, ma = rw > 0, mw > 0
    rv, rw, mv, mw = rv[ra], rw[ra], mv[ma], mw[ma]
    nr, nm = float(rw.sum()), float(mw.sum())
    query = np.union1d(rv, mv)
    def cdf(values, weights):
        order = np.argsort(values, kind="stable")
        return np.r_[0., np.cumsum(weights[order])][np.searchsorted(values[order], query, side="right")]
    rcdf, mcdf = cdf(rv, rw), cdf(mv, mw)
    absolute = float(np.max(np.abs(rcdf-mcdf))) if len(query) else 0.
    metrics = {"absolute_cdf_supremum_per_input": absolute/injected_reference,
               "conditional_shape_ks": None, "conditional_log10_wasserstein_dex": None}
    if nr > 0 and nm > 0:
        metrics["conditional_shape_ks"] = float(np.max(np.abs(rcdf/nr-mcdf/nm)))
        if np.all(rv > 0) and np.all(mv > 0):
            metrics["conditional_log10_wasserstein_dex"] = float(wasserstein_distance(np.log10(rv), np.log10(mv), rw, mw))
    return metrics


def compare_distributions(reference, model):
    nr, nm = float(reference["weight"].sum()), float(model["weight"].sum())
    if nr <= 0 or nm <= 0:
        raise ValueError("Validation distributions need positive input weight")
    rp = np.bincount(reference["status"], weights=reference["weight"], minlength=4)/nr
    mp = np.bincount(model["status"], weights=model["weight"], minlength=4)/nm
    rw = reference["weight"]*(reference["status"] == 0)
    mw = model["weight"]*(model["status"] == 0)
    result = {"reference_input_weight": nr, "model_input_weight": nm,
              "probabilities_reference": dict(zip(STATUSES, map(float, rp))),
              "probabilities_model": dict(zip(STATUSES, map(float, mp))),
              "outcome_probability_total_variation": float(.5*np.abs(rp-mp).sum()),
              "survival_probability_error": float(mp[0]-rp[0]), "observables": {}}
    for field in FIELDS:
        rv, mv = reference[field], model[field]
        ru, mu = float(np.dot(rv, rw)/nr), float(np.dot(mv, mw)/nm)
        rmean = float(np.dot(rv, rw)/rw.sum()) if rw.sum() > 0 else None
        mmean = float(np.dot(mv, mw)/mw.sum()) if mw.sum() > 0 else None
        metric = {"reference_survivor_moment_per_input": ru, "model_survivor_moment_per_input": mu,
                  "survivor_moment_relative_error": mu/ru-1 if ru > 0 else None,
                  "reference_conditional_survivor_mean": rmean, "model_conditional_survivor_mean": mmean,
                  "conditional_mean_relative_error": mmean/rmean-1 if rmean is not None and rmean > 0 and mmean is not None else None}
        metric.update(conditional_cdf_metrics(rv, rw, mv, mw, nr))
        result["observables"][field] = metric
    thresholds = np.array([1e-3, 1e-2, .1, .3, .5])
    result["retained_mass_tail_probabilities"] = {
        "thresholds": thresholds.tolist(),
        "reference": [float(rw[reference["mass_fraction"] >= x].sum()/nr) for x in thresholds],
        "model": [float(mw[model["mass_fraction"] >= x].sum()/nm) for x in thresholds],
    }
    return result


def summarize_point_errors(rows, key):
    report = {}
    for field in FIELDS:
        block = {}
        for metric in ("conditional_mean_relative_error", "survivor_moment_relative_error",
                       "conditional_shape_ks", "absolute_cdf_supremum_per_input",
                       "conditional_log10_wasserstein_dex"):
            valid = [(row[key]["observables"][field][metric], row[key]["reference_input_weight"]) for row in rows
                     if row[key]["observables"][field][metric] is not None]
            values = np.abs([value for value, weight in valid])
            weights = np.array([weight for value, weight in valid])
            block[metric] = {"valid_points": len(values), "absolute_p50": float(np.median(values)) if len(values) else None,
                             "absolute_p90": float(np.quantile(values, .9)) if len(values) else None,
                             "absolute_max": float(np.max(values)) if len(values) else None,
                             "source_weighted_absolute_p50": float(weighted_quantile(values, weights, [.5])[0]) if len(values) else None,
                             "source_weighted_absolute_p90": float(weighted_quantile(values, weights, [.9])[0]) if len(values) else None}
        report[field] = block
    return report


def validation_figure(rows, destination, key="interpolation_vs_direct", method="Positive corner mixture", source_weighted=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import LogFormatterSciNotation, LogLocator, NullFormatter
    fig, axes = plt.subplots(2, 2, figsize=(10, 8.5), layout="constrained")
    zs = np.array([r["coordinates"][0] for r in rows])
    scatter = None
    for ax, field, label in zip(axes.ravel()[:3], FIELDS[:3], ("Retained mass fraction", r"$V_{\max}/V_{\max,a}$", r"$r_{\max}/r_{\max,a}$")):
        pairs = [row[key]["observables"][field] for row in rows]
        rv = np.array([p["reference_conditional_survivor_mean"] or np.nan for p in pairs])
        mv = np.array([p["model_conditional_survivor_mean"] or np.nan for p in pairs])
        positive = np.r_[rv[np.isfinite(rv) & (rv > 0)], mv[np.isfinite(mv) & (mv > 0)]]
        scatter = ax.scatter(rv, mv, c=zs, cmap="viridis", edgecolors=".3", lw=.4, vmin=zs.min(), vmax=zs.max())
        if len(positive):
            limits = [float(positive.min()*.8), float(positive.max()*1.25)]
            ax.plot(limits, limits, "--", color=".5", lw=.9)
            ax.set(xlim=limits, ylim=limits)
        ax.set(xscale="log", yscale="log", xlabel="Direct conditional survivor mean", ylabel="Interpolated conditional survivor mean", title=label)
        if len(positive) and positive.max()/positive.min() < 20:
            for axis in (ax.xaxis, ax.yaxis):
                axis.set_major_locator(LogLocator(base=10, subs=(1., 2., 5.), numticks=6))
                axis.set_major_formatter(LogFormatterSciNotation(labelOnlyBase=False, minor_thresholds=(np.inf, np.inf)))
                axis.set_minor_formatter(NullFormatter())
        ax.grid(alpha=.15)
    ax = axes.ravel()[3]
    rp = [r[key]["probabilities_reference"]["surviving"] for r in rows]
    mp = [r[key]["probabilities_model"]["surviving"] for r in rows]
    ax.scatter(rp, mp, c=zs, cmap="viridis", edgecolors=".3", lw=.4, vmin=zs.min(), vmax=zs.max())
    ax.plot([0,1], [0,1], "--", color=".5", lw=.9)
    ax.set(xlim=(-.04,1.04), ylim=(-.04,1.04), xlabel="Direct survival probability", ylabel="Interpolated survival probability", title="Terminal outcome")
    ax.grid(alpha=.15)
    fig.colorbar(scatter, ax=axes, label="Accretion redshift", shrink=.72)
    fig.suptitle(f"{method}: {len(rows)} held-out source states", fontsize=13)
    fig.supxlabel("Reduced source by weighted quantiles within infall-mass strata; aggregate metrics retain source weights. Each marker is one initial state."
                  if source_weighted else "Equal-weight coverage of parameter cells; circularity weights from the bank. This is separate from source-weighted population validation.", fontsize=8)
    fig.savefig(destination, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bank", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--points", type=int, default=24)
    parser.add_argument("--seed", type=int, default=20261203)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--tight-subset", type=int, default=6)
    parser.add_argument("--ode-reduction", type=float, default=10.)
    parser.add_argument("--max-step-factor", type=float, default=.5)
    parser.add_argument("--baseline-validation", type=Path,
                        help="Reuse exactly the same source points and compare changed circularity quadrature separately")
    parser.add_argument("--barycenter", action="store_true", help="Also validate the optional grouped log-barycentric response")
    parser.add_argument("--moment-barycenter", action="store_true", help="Also validate the optional moment-preserving grouped response")
    parser.add_argument("--source-catalogue", type=Path, help="Use a reduced, mass-stratified source-weighted design instead of cell-interior points")
    parser.add_argument("--mass-strata", type=int, default=8)
    parser.add_argument("--direct-only", action="store_true", help="Fill the direct-response cache while projection code is being updated")
    args = parser.parse_args()
    if args.tight_subset < 0 or args.ode_reduction < 1 or not 0 < args.max_step_factor <= 1:
        raise ValueError("Use a nonnegative subset and tighter integration settings")
    bank = load_bank(args.bank)
    projection_source = Path(inspect.getfile(project_source))
    projection_digest = hashlib.sha256(projection_source.read_bytes()).hexdigest()
    configuration = bank["configuration"]
    verify_physical_sources(configuration)
    baseline = None
    source_design = None
    if args.baseline_validation is None:
        if args.source_catalogue is None:
            points, cells = interior_points(configuration, args.points, args.seed)
            point_weights = np.ones(len(points))
        else:
            points, point_weights, source_design = source_quantile_points(configuration, args.source_catalogue, args.points, args.mass_strata)
            axes = configuration["axes"]
            cells = np.column_stack([np.clip(np.searchsorted(axes[name], points[:,i], side="right")-1, 0, len(axes[name])-2)
                                     for i, name in enumerate(("z_acc", "concentration", "mass_ratio"))])
    else:
        if args.source_catalogue is not None:
            raise ValueError("Choose a new source design or reuse a baseline design")
        baseline_manifest = json.loads((args.baseline_validation/"configuration.json").read_text())
        previous_configuration = baseline_manifest["bank_configuration"]
        if not same_physics_and_numerics(previous_configuration, configuration):
            raise ValueError("A quadrature baseline must have identical physics and ODE settings")
        points = np.asarray(baseline_manifest["point_coordinates"])
        point_weights = np.asarray(baseline_manifest.get("point_weights", np.ones(len(points))))
        source_design = baseline_manifest.get("source_design")
        axes = configuration["axes"]
        cells = np.column_stack([np.clip(np.searchsorted(axes[name], points[:,i], side="right")-1, 0, len(axes[name])-2)
                                 for i, name in enumerate(("z_acc", "concentration", "mass_ratio"))])
        with np.load(args.baseline_validation/"validation.npz") as previous:
            baseline = {key.removeprefix("direct_"): previous[key] for key in previous.files if key.startswith("direct_")}
    tight_count = min(args.tight_subset, len(points))
    tight_ids = np.floor((np.arange(tight_count)+.5)*len(points)/tight_count).astype(int) if tight_count else np.array([], dtype=int)
    tight = deepcopy(configuration)
    for key in ("rtol", "atol"):
        tight["integration"][key] /= args.ode_reduction
    tight["integration"]["max_step"] *= args.max_step_factor
    manifest = {"bank_fingerprint": configuration["fingerprint"], "bank_configuration": configuration,
                "point_coordinates": points.tolist(), "point_cell_indices": cells.tolist(), "seed": args.seed,
                "tight_point_indices": tight_ids.tolist(), "tight_integration": tight["integration"],
                "design": "Equal source weight; balanced mass-ratio cells, deterministically permuted z/concentration cells, offsets in [0.2,0.8] of each transformed cell",
                "interpolation_coordinates": "log(1+z), log(c), log(1+mu/0.001); same eta quadrature as bank"}
    if args.baseline_validation is not None:
        manifest["baseline_validation"] = str(args.baseline_validation)
        manifest["design"] = "Identical held-out source coordinates to baseline validation; current bank-cell indices are recomputed"
    if source_design is not None:
        manifest["source_design"] = source_design
        manifest["point_weights"] = point_weights.tolist()
        manifest["design"] = "Reduced source by weighted quantiles within infall-mass strata, preserving source number per stratum"
    args.output.mkdir(parents=True, exist_ok=True)
    manifest_path = args.output/"configuration.json"
    if manifest_path.exists() and json.loads(manifest_path.read_text()) != manifest:
        raise ValueError("Validation output directory contains a different configuration; choose a new directory")
    write_json(manifest_path, manifest)
    source, rmax_acc, vmax_acc, host_radius = source_at_points(configuration, points)
    source["weight"] = point_weights
    if args.baseline_validation is not None:
        reuse_matching_responses(args.baseline_validation, configuration, points, args.output/"direct_nodes")
    rows, direct_timing = run_direct(configuration, points, range(len(points)), args.output/"direct_nodes", args.workers)
    if args.direct_only:
        write_json(args.output/"direct_cache_timing.json", direct_timing)
        print(json.dumps({"output": str(args.output), "direct_cache": direct_timing}, indent=2))
        return
    direct = direct_distribution(rows, configuration, host_radius, point_weights)
    interpolated, projection_wall = interpolated_distribution(bank, source, host_radius)
    point_results = [{"point_index": i, "coordinates": points[i].tolist(), "cell_indices": cells[i].tolist(),
                      "interpolation_vs_direct": compare_distributions(select(direct, [i]), select(interpolated, [i]))}
                     for i in range(len(points))]
    refined_results, tight_timing, refined = [], None, None
    if len(tight_ids):
        refined_rows, tight_timing = run_direct(tight, points, tight_ids, args.output/"tight_nodes", args.workers)
        refined = direct_distribution(refined_rows, configuration, host_radius, point_weights)
        refined_results = [{"point_index": int(i), "coordinates": points[i].tolist(),
                            "base_vs_tighter_ode": compare_distributions(select(refined, [i]), select(direct, [i]))}
                           for i in tight_ids]
    summary = {"schema_version": 1, "configuration": manifest,
               "projection_source_sha256": projection_digest,
               "projection_structural_coordinates": "profile_homology",
               "scope": "Held-out interpolation accuracy under equal-weight parameter-cell design; errors are not cosmological source-weighted population errors",
               "cdf_warning": "With three deterministic eta atoms, KS can stay large for small state shifts; log-space Wasserstein distances measure shift magnitudes",
               "aggregation_warning": "Pooled errors can cancel local biases; inspect per-point distributions and error quantiles",
               "interpolation_pooled": compare_distributions(direct, interpolated),
               "interpolation_point_error_summary": summarize_point_errors(point_results, "interpolation_vs_direct"),
               "points": point_results, "ode_refinement_points": refined_results,
               "ode_point_error_summary": summarize_point_errors(refined_results, "base_vs_tighter_ode") if refined_results else None,
               "timing": {"direct": direct_timing, "interpolation_wall_s": projection_wall, "tighter_ode": tight_timing,
                          "bank_build_included": False}}
    if source_design is not None:
        summary["scope"] = "Paired interpolation audit on a reduced positive source; full infall-mass stratum weights are preserved, with finite representative-point resolution"
    barycenter = None
    if args.barycenter:
        from subhalo_transport.response_interpolation import transport_barycenter
        barycenter, barycenter_wall = interpolated_distribution(bank, source, host_radius, transport_barycenter)
        barycenter_points = [{"point_index": i, "coordinates": points[i].tolist(), "cell_indices": cells[i].tolist(),
                              "barycenter_vs_direct": compare_distributions(select(direct, [i]), select(barycenter, [i]))}
                             for i in range(len(points))]
        summary["barycenter"] = {"pooled": compare_distributions(direct, barycenter), "points": barycenter_points,
                                 "point_error_summary": summarize_point_errors(barycenter_points, "barycenter_vs_direct"),
                                 "projection_and_transport_wall_s": barycenter_wall,
                                 "interpretation": "Alternative interpolation of the same original orbital responses; no SASHIMI calibration"}
        validation_figure(barycenter_points, args.output/"heldout_barycenter_means.png", "barycenter_vs_direct", "Conditional log-barycentric transport", source_design is not None)
    moment_barycenter = None
    if args.moment_barycenter:
        from subhalo_transport.response_interpolation import moment_barycenter as transport_moments
        moment_barycenter, moment_wall = interpolated_distribution(bank, source, host_radius, transport_moments)
        moment_points = [{"point_index": i, "coordinates": points[i].tolist(), "cell_indices": cells[i].tolist(),
                          "moment_barycenter_vs_direct": compare_distributions(select(direct, [i]), select(moment_barycenter, [i]))}
                         for i in range(len(points))]
        summary["moment_barycenter"] = {"pooled": compare_distributions(direct, moment_barycenter), "points": moment_points,
                                        "point_error_summary": summarize_point_errors(moment_points, "moment_barycenter_vs_direct"),
                                        "projection_and_transport_wall_s": moment_wall,
                                        "interpretation": "Alternative response grouping preserving mass, rmax, enclosed peak-mass and orbital-radius moments; no SASHIMI calibration"}
        validation_figure(moment_points, args.output/"heldout_moment_barycenter_means.png", "moment_barycenter_vs_direct", "Conditional transport preserving moments", source_design is not None)
    if baseline is not None:
        quadrature_points = [{"point_index": i, "coordinates": points[i].tolist(),
                              "old_vs_current_quadrature": compare_distributions(select(direct, [i]), select(baseline, [i]))}
                             for i in range(len(points))]
        summary["circularity_quadrature_comparison"] = {
            "reference_eta": configuration["axes"]["eta"],
            "model_eta": baseline_manifest["bank_configuration"]["axes"]["eta"],
            "reference_weights": configuration["eta_weights"],
            "model_weights": baseline_manifest["bank_configuration"]["eta_weights"],
            "pooled": compare_distributions(direct, baseline), "points": quadrature_points,
            "point_error_summary": summarize_point_errors(quadrature_points, "old_vs_current_quadrature"),
            "interpretation": "Direct trajectories at identical source states; compares orbit quadrature without response interpolation"}
    if source_design is not None:
        reference_population = physical_population(direct, source, rmax_acc, vmax_acc)
        population_comparisons = {}
        for label, distribution in (("mixture", interpolated), ("barycenter", barycenter), ("moment_barycenter", moment_barycenter)):
            if distribution is None: continue
            comparison = compare_populations(reference_population, physical_population(distribution, source, rmax_acc, vmax_acc),
                                             10.**np.arange(2., 10.125, .25), 10.**np.arange(-1., 2.06, .12),
                                             np.geomspace(.001, 30., 31), resolved_mass_cuts=(0., 1e6, 1e7, 1e8),
                                             conditional_mass_edges=10.**np.arange(2., 10.25, .5))
            comparison.summary["scope"] = "Both sides use the same reduced source; direct orbits provide the interpolation reference"
            comparison.save(args.output/f"{label}_reduced_population")
            population_comparisons[label] = comparison.summary
        summary["reduced_source_population_comparison"] = population_comparisons
    verify_physical_sources(configuration)
    if hashlib.sha256(projection_source.read_bytes()).hexdigest() != projection_digest:
        raise RuntimeError("Projection code changed during validation; direct orbits are cached, so rerun to refresh the comparisons")
    write_json(args.output/"validation.json", summary)
    arrays = {"point_coordinates": points, "point_cell_indices": cells, "tight_point_indices": tight_ids}
    for name, data in (("direct", direct), ("interpolated", interpolated), ("tighter", refined),
                       ("barycenter", barycenter), ("moment_barycenter", moment_barycenter), ("baseline", baseline)):
        if data is not None: arrays.update({name+"_"+key: value for key, value in data.items()})
    np.savez_compressed(args.output/"validation.npz", **arrays)
    validation_figure(point_results, args.output/"heldout_response_means.png", source_weighted=source_design is not None)
    def compact_errors(data):
        return {field: {"mean_absolute_p50": value["conditional_mean_relative_error"]["absolute_p50"],
                        "mean_absolute_p90": value["conditional_mean_relative_error"]["absolute_p90"],
                        "log10_wasserstein_dex_p50": value["conditional_log10_wasserstein_dex"]["absolute_p50"]}
                for field, value in data.items()} if data is not None else None
    print(json.dumps({"output": str(args.output), "interpolation_errors": compact_errors(summary["interpolation_point_error_summary"]),
                      "ode_errors": compact_errors(summary["ode_point_error_summary"]), "timing": summary["timing"]}, indent=2))


if __name__ == "__main__":
    main()
