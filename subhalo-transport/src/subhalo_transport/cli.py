"""Command-line interface for conditional subhalo population calculations."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from .initial_conditions import ConditionalMassGrid
from .population import ResponseKernel, OUTCOMES, MASS_COMPONENTS


def _json_write(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False)+"\n")


def _resolve(base, value):
    path = Path(value)
    return path if path.is_absolute() else (base/path).resolve()


def _grid(kernel):
    cells = kernel.metadata.get("cells", [])
    if len(cells) != kernel.n_initial:
        raise ValueError("Power-law input requires kernel cell metadata")
    return ConditionalMassGrid(kernel.initial_mass, [c["family"] for c in cells])


def _weights(spec, kernel, amplitude_key):
    if spec is None:
        return np.zeros(kernel.n_initial)
    if isinstance(spec, list):
        values = np.asarray(spec, dtype=float)
    elif "weights" in spec:
        values = np.asarray(spec["weights"], dtype=float)
    elif "power_laws" in spec:
        grid = _grid(kernel)
        values = np.zeros(kernel.n_initial)
        for part in spec["power_laws"]:
            values += grid.power_law(
                part["family"], slope=float(part.get("slope", -0.9)),
                number=float(part[amplitude_key]),
                lower=part.get("minimum_mass_msun"), upper=part.get("maximum_mass_msun"),
                quadrature_order=int(part.get("quadrature_order", 12)))
    else:
        raise ValueError("Population specification needs weights or power_laws")
    if values.shape != (kernel.n_initial,) or np.any(~np.isfinite(values)) or np.any(values < 0):
        raise ValueError("Population weights must be one finite nonnegative value per initial cell")
    return values


def save_result(result, output_dir, *, metadata=None):
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    meta = {"schema_version": 1, "layout": result.layout.to_dict(), **(metadata or {})}
    np.savez_compressed(output/"population.npz", values=result.values,
                        output_times=result.output_times, expected_number=result.expected_number,
                        expected_mass=result.expected_mass, metadata=np.array(json.dumps(meta)))
    records = []
    for i, t in enumerate(result.output_times):
        row = {"time_gyr": float(t),
               "injected_number": float(result.expected_number[i]),
               "injected_mass_msun": float(result.expected_mass[i])}
        row.update({f"number_{k}": float(result.outcome(k)[i]) for k in OUTCOMES})
        row.update({f"mass_{k}_msun": float(result.mass(k)[i]) for k in MASS_COMPONENTS})
        row.update({f"release_number_depth_{d}": float(result.release_counts()[i,d-2])
                    for d in range(2,result.layout.n_depth+1)})
        row.update({f"release_mass_depth_{d}_msun": float(result.released_mass()[i,d-2])
                    for d in range(2,result.layout.n_depth+1)})
        alive=float(result.outcome("surviving")[i])
        for moment in result.layout.moments:
            total=float(result.moment(moment.name)[i])
            row[f"sum_{moment.name}"]=total
            row[f"mean_{moment.name}_alive"]=total/alive if alive>0 else None
        records.append(row)
    with (output/"population.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]))
        writer.writeheader(); writer.writerows(records)
    summary = {**meta, "diagnostics": result.diagnostics(), "epochs": records,
               "artifacts": ["population.npz", "population.csv", "summary.json"]}
    _json_write(output/"summary.json", summary)
    return summary


def evolve_config(config_path, output_dir):
    """Run a complete initial-population + accretion calculation from JSON."""
    config_path = Path(config_path).resolve()
    config = json.loads(config_path.read_text())
    if config.get("schema_version", 1) != 1:
        raise ValueError("Unsupported population configuration schema")
    kernel_path = _resolve(config_path.parent, config["kernel"])
    start = time.perf_counter()
    kernel = ResponseKernel.load(kernel_path)
    load_seconds = time.perf_counter()-start
    times = np.asarray(config["output_times_gyr"],dtype=float)
    initial = _weights(config.get("initial"), kernel, "number")
    source = config.get("accretion")
    edges, rates = None, None
    if source is not None:
        edges = np.asarray(source["time_edges_gyr"],dtype=float)
        if len(source["intervals"]) != len(edges)-1:
            raise ValueError("One source specification is required per accretion interval")
        rates = np.stack([_weights(s,kernel,"rate_per_gyr") for s in source["intervals"]])
    start = time.perf_counter()
    operator = kernel.compile(times, source_edges=edges, include_initial=config.get("include_initial",True))
    preparation_seconds = time.perf_counter()-start
    start = time.perf_counter()
    result = operator.apply(initial,rates)
    application_seconds = time.perf_counter()-start
    metadata = {
        "config": config,
        "config_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "kernel_file": str(kernel_path),
        "kernel_sha256": hashlib.sha256(kernel_path.read_bytes()).hexdigest(),
        "kernel_metadata": kernel.metadata,
        "timing": {"scope": "one run, no repeated timing statistics",
                   "load_s": load_seconds, "compile_s": preparation_seconds, "apply_s": application_seconds},
        "initial_cell_weights": initial.tolist(),
        "source_rates_per_gyr": None if rates is None else rates.tolist(),
        "source_rate_units": "expected number per Gyr per initial cell",
        "mass_accounting": "per-lineage inclusive mass; terminal reservoirs are population accounting, not an update to native host basicMass",
    }
    return save_result(result,output_dir,metadata=metadata)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Conservative subhalo populations with friction, mergers and disruption")
    sub = parser.add_subparsers(dest="command", required=True)
    build = sub.add_parser("build-kernel", help="Compile a normalized native response bank")
    build.add_argument("bank", type=Path)
    build.add_argument("--output", type=Path, required=True)
    build.add_argument("--cases", nargs="+")
    build.add_argument("--age-step", type=float, default=0.1)
    build.add_argument("--max-age", type=float)
    evolve = sub.add_parser("evolve", help="Propagate a population/accretion configuration")
    evolve.add_argument("config", type=Path)
    evolve.add_argument("--output", type=Path, required=True)
    inspect = sub.add_parser("inspect", help="Inspect a saved response kernel")
    inspect.add_argument("kernel", type=Path)
    cosmological = sub.add_parser("cosmological", help="Standalone EPS population, SHMF, Vmax-rmax and annihilation")
    cosmological.add_argument("config", type=Path)
    cosmological.add_argument("--output", type=Path, required=True)
    orbital = sub.add_parser("orbital", help="Generate independent orbital responses and propagate a population")
    orbital.add_argument("config", type=Path)
    orbital.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == "build-kernel":
        from .native_population import build_native_kernel
        kernel = build_native_kernel(args.bank,cases=args.cases,age_step=args.age_step,max_age=args.max_age)
        args.output.parent.mkdir(parents=True,exist_ok=True)
        kernel.save(args.output)
        print(json.dumps({"kernel": str(args.output), "initial_cells": kernel.n_initial,
                          "maximum_age_gyr": float(kernel.ages[-1]), "response_frames": len(kernel.ages),
                          "output_channels": kernel.layout.size,
                          "physics_fingerprints": kernel.metadata.get("physics_fingerprints"),
                          "case_selection": kernel.metadata.get("case_selection_policy")},indent=2))
    elif args.command == "evolve":
        summary = evolve_config(args.config,args.output)
        print(json.dumps({"output": str(args.output), "diagnostics": summary["diagnostics"],
                          "timing": summary["timing"], "final": summary["epochs"][-1]},indent=2))
    elif args.command == "orbital":
        from .orbital_run import run_orbital_config
        result = run_orbital_config(args.config, args.output)
        print(json.dumps({"output": str(args.output), "physics_provider": result["physics_provider"],
                          "terminal_counts": result["terminal_counts"], "timing": result["timing"],
                          "diagnostics": result["diagnostics"], "final": result["epochs"][-1]}, indent=2))
    elif args.command == "cosmological":
        from .cosmological_run import run_cosmological_config
        result = run_cosmological_config(args.config, args.output)
        print(json.dumps({"output": str(args.output), "population": result["population"],
                          "annihilation": result["annihilation"], "timing": result["timing"]}, indent=2))
    else:
        kernel = ResponseKernel.load(args.kernel)
        print(json.dumps({"initial_cells": kernel.n_initial, "maximum_age_gyr": float(kernel.ages[-1]),
                          "response_frames": len(kernel.ages), "layout": kernel.layout.to_dict(),
                          "metadata": kernel.metadata},indent=2))


if __name__ == "__main__":
    main()

