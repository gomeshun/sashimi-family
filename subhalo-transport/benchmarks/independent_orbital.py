#!/usr/bin/env python3
"""Fresh independent orbit bank, distribution convergence and online timing.

No reference outputs are read. Cost is split into orbital physics, response
construction, source compilation, and fixed-physics repeated applications.
"""
from __future__ import annotations
import argparse
from copy import deepcopy
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))
from subhalo_transport.orbital_run import generate_orbital_tracks
from subhalo_transport.orbital_population import build_orbital_kernel
from subhalo_transport.cli import _weights, save_result


def write(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


def refine_cells(config, n):
    """Refine each explicitly homology-scaled family in initial log mass."""
    cfg = deepcopy(config)
    groups = {}
    for cell in cfg["cells"]:
        groups.setdefault(cell["family"], []).append(cell)
    cells = []
    for family, old in groups.items():
        old.sort(key=lambda row: row["mass_msun"])
        anchor = old[0]
        for j, mass in enumerate(np.geomspace(anchor["mass_msun"], old[-1]["mass_msun"], n)):
            cell = deepcopy(anchor)
            scale = (mass/anchor["mass_msun"])**(1/3)
            cell.update(name=f"{family}_{j:03d}", mass_msun=float(mass),
                        scale_radius_kpc=anchor["scale_radius_kpc"]*scale,
                        virial_radius_kpc=anchor["virial_radius_kpc"]*scale)
            cells.append(cell)
    cfg["cells"] = cells
    return cfg


def inputs(config, kernel):
    initial = _weights(config["initial"], kernel, "number")
    source = config["accretion"]
    edges = source["time_edges_gyr"]
    rates = np.stack([_weights(part, kernel, "rate_per_gyr") for part in source["intervals"]])
    return initial, edges, rates


def application_timing(operator, initial, rates):
    for _ in range(3): operator.apply(initial, rates)
    samples = []
    for _ in range(9):
        t0 = time.perf_counter()
        for _ in range(50): operator.apply(initial, rates)
        samples.append((time.perf_counter()-t0)/50)
    return {"median_s": float(np.median(samples)), "min_s": min(samples),
            "max_s": max(samples), "repeats": 9, "applications_per_repeat": 50}


def errors(coarse, fine):
    out = {"number_absolute_per_injected": {}, "mass_absolute_per_injected": {}}
    for name in fine.layout.outcome_names:
        out["number_absolute_per_injected"][name] = float(np.max(np.abs(coarse.outcome(name)-fine.outcome(name))/fine.expected_number))
    for name in fine.layout.mass_names:
        out["mass_absolute_per_injected"][name] = float(np.max(np.abs(coarse.mass(name)-fine.mass(name))/fine.expected_mass))
    out["histogram_l1_per_injected"] = {}
    for hist in fine.layout.histograms:
        delta = np.abs(coarse.histogram(hist.name)-fine.histogram(hist.name))
        out["histogram_l1_per_injected"][hist.name] = float(np.max(delta.sum(axis=tuple(range(1, delta.ndim)))/fine.expected_number))
    out["moments_max_relative_to_fine_peak"] = {
        moment.name: float(np.max(np.abs(coarse.moment(moment.name)-fine.moment(moment.name)))
                           /max(np.max(np.abs(fine.moment(moment.name))), 1e-300))
        for moment in fine.layout.moments}
    return out


def plot(result, destination):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    fig, axs = plt.subplots(2, 2, figsize=(12.5, 9), constrained_layout=True)
    ax = axs[0,0]
    for name in result.layout.outcome_names:
        ax.plot(result.output_times, result.outcome(name), label=name)
    ax.plot(result.output_times, result.expected_number, color="black", ls="--", label="injected")
    ax.set(xlabel="Time [Gyr]", ylabel="Expected number", title="Independent orbit responses + continuous infall")
    ax.legend(fontsize=8)
    ax = axs[0,1]
    for name in result.layout.mass_names:
        ax.plot(result.output_times, result.mass(name)/result.expected_mass, label=name)
    ax.set(xlabel="Time [Gyr]", ylabel="Fraction of injected lineage mass", title="Conservative tidal and terminal mass ledgers")
    ax.legend(fontsize=8)
    spec = next(h for h in result.layout.histograms if h.name == "mass")
    edges = spec.axes[0].edges
    ax = axs[1,0]
    count = result.histogram("mass")[-1].sum(axis=0)[1:-1]
    ax.stairs(count/np.diff(np.log10(edges)), edges)
    ax.set(xscale="log", yscale="log", xlabel="Bound subhalo mass [Msun]", ylabel="dN / d log10(m)", title="Surviving mass function at 11 Gyr")
    spec = next(h for h in result.layout.histograms if h.name == "vmax_rmax")
    ve, re = spec.axes[0].edges, spec.axes[1].edges
    counts = result.histogram("vmax_rmax")[-1].sum(axis=0)[1:-1,1:-1]
    density = counts/np.diff(np.log10(ve))[:,None]/np.diff(np.log10(re))[None,:]
    ax = axs[1,1]
    positive = density[density > 0]
    if len(positive):
        mesh = ax.pcolormesh(ve, re, np.ma.masked_less_equal(density.T,0),
                             norm=LogNorm(vmin=max(positive.min(), positive.max()*1e-5), vmax=positive.max()), shading="flat")
        fig.colorbar(mesh, ax=ax, label="d²N / d log10(Vmax) d log10(rmax)")
    ax.set(xscale="log", yscale="log", xlabel="Vmax [km/s]", ylabel="rmax [kpc]", title="Independent internal-profile response")
    fig.savefig(destination, dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, default=ROOT/"examples/independent_orbital.json")
    parser.add_argument("--output", type=Path, default=ROOT/"results/independent_orbits/population")
    parser.add_argument("--coarse-knots", type=int, default=4)
    parser.add_argument("--fine-knots", type=int, default=8)
    parser.add_argument("--plot-only", action="store_true", help="Render previously saved benchmark results")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.plot_only:
        from subhalo_transport import ResponseKernel
        cfg = json.loads((args.output/"fine/configuration.json").read_text())
        kernel = ResponseKernel.load(args.output/"fine/kernel.npz")
        initial, edges, rates = inputs(cfg, kernel)
        result = kernel.compile(cfg["output_times_gyr"], source_edges=edges).apply(initial, rates)
        figdir = ROOT/"figures/independent_orbits"
        figdir.mkdir(parents=True, exist_ok=True)
        plot(result, figdir/"independent_population.png")
        print(json.dumps({"plot": str(figdir/"independent_population.png")}))
        return
    base = json.loads(args.config.read_text())
    runs, products = {}, {}
    layout = None
    with threadpool_limits(limits=1):
        for label, n in (("coarse", args.coarse_knots), ("fine", args.fine_knots)):
            cfg = refine_cells(base, n)
            t0 = time.perf_counter()
            tracks = generate_orbital_tracks(cfg)
            physics_s = time.perf_counter()-t0
            t0 = time.perf_counter()
            kernel = build_orbital_kernel(tracks, layout=layout, age_step=base["response_age_step_gyr"])
            build_s = time.perf_counter()-t0
            layout = kernel.layout
            initial, source_edges, rates = inputs(cfg, kernel)
            t0 = time.perf_counter()
            operator = kernel.compile(base["output_times_gyr"], source_edges=source_edges)
            compile_s = time.perf_counter()-t0
            result = operator.apply(initial, rates)
            timings = application_timing(operator, initial, rates)
            folder = args.output/label
            folder.mkdir(exist_ok=True)
            kernel.save(folder/"kernel.npz")
            summary = save_result(result, folder, metadata={"config": cfg, "physics_provider": "independent"})
            write(folder/"configuration.json", cfg)
            runs[label] = {"cells": len(tracks), "physics_s": physics_s, "kernel_build_s": build_s,
                           "source_compile_s": compile_s, "online_apply": timings,
                           "conditional_outcomes": {kind: sum(t.terminal_kind == kind for t in tracks) for kind in layout.outcome_names},
                           "diagnostics": result.diagnostics(), "final": summary["epochs"][-1],
                           "maximum_cap_coordinate": max(t.metadata["integration"].get("max_positive_cap_log_coordinate", 0.) for t in tracks),
                           "events": [{"name": t.name, "kind": t.terminal_kind, "age_gyr": t.terminal_age_gyr} for t in tracks]}
            products[label] = (tracks, kernel, result)
            print(json.dumps({"finished": label, "physics_s": physics_s, "conditional_outcomes": runs[label]["conditional_outcomes"]}), flush=True)
        fine_tracks, fine_kernel, fine_result = products["fine"]
        age_kernel = build_orbital_kernel(fine_tracks, layout=layout, age_step=base["response_age_step_gyr"]/2)
        initial, edges, rates = inputs(refine_cells(base,args.fine_knots), age_kernel)
        age_result = age_kernel.compile(base["output_times_gyr"], source_edges=edges).apply(initial,rates)
    summary = {"physics_provider": "independent", "python": platform.python_version(), "numpy": np.__version__,
               "timing_scope": "fresh representative-orbit integration vs repeated fixed-physics source propagation; no realized catalogue sampling",
               "runs": runs, "initial_mass_grid_refinement": errors(products["coarse"][2], fine_result),
               "response_age_grid_refinement": errors(fine_result, age_result),
               "limitations": ["First-order shell heating; second-order energy diffusion and N-body calibration remain distinct model extensions.",
                               "Initial mass quadrature is refined; concentration/orbital quadrature convergence is not established by this test.",
                               "Frozen-response online timing applies to reweighting and infall changes at fixed host and physics."]}
    write(args.output/"benchmark.json", summary)
    figdir = ROOT/"figures/independent_orbits"
    figdir.mkdir(parents=True, exist_ok=True)
    plot(fine_result, figdir/"independent_population.png")
    print(json.dumps({"output": str(args.output/"benchmark.json"), "fine": runs["fine"]}, indent=2))


if __name__ == "__main__": main()
