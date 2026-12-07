"""JSON entry point: independent orbital physics -> population observables."""
from __future__ import annotations

from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from .orbital import SatelliteInitial, OrbitPhysics, evolve_orbit, evolve_hierarchy
from .orbital_profiles import host_from_dict
from .orbital_population import build_orbital_kernel


def _write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False)+"\n")


def generate_orbital_tracks(config):
    """Generate conditional responses using only the supplied numerical model.

    ``cells`` are independent initial conditions. ``hierarchies`` each contain
    ``cells`` and ``parent_indices`` for a coherent coupled response. All cells
    retain their explicit mass, orbit and concentration; they are quadrature
    points in the initial distribution, not a sampled list of realized halos.
    """
    if config.get("schema_version", 1) != 1:
        raise ValueError("Unsupported independent orbital configuration schema")
    host = host_from_dict(config["host"])
    physics = OrbitPhysics(**config.get("physics", {}))
    duration = float(config["max_age_gyr"])
    integration = dict(config.get("integration", {}))
    allowed = {"rtol", "atol", "max_step"}
    if set(integration)-allowed:
        raise ValueError(f"Unknown integration settings: {sorted(set(integration)-allowed)}")
    tracks = []
    for cell in config.get("cells", []):
        tracks.append(evolve_orbit(host, SatelliteInitial(**cell), duration,
                                  physics=physics, **integration))
    for group in config.get("hierarchies", []):
        tracks.extend(evolve_hierarchy(host, [SatelliteInitial(**cell) for cell in group["cells"]],
                                       group["parent_indices"], duration, physics=physics, **integration))
    if not tracks:
        raise ValueError("Provide independent cells or conditional hierarchies")
    if len({track.name for track in tracks}) != len(tracks):
        raise ValueError("Every conditional cell name must be unique")
    return tracks


def run_orbital_config(config_path, output_dir):
    """Fresh independent physics and continuous-source distribution from JSON."""
    from .cli import _weights, save_result
    config_path = Path(config_path).resolve()
    config = json.loads(config_path.read_text())
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    tracks = generate_orbital_tracks(config)
    physics_s = time.perf_counter()-t0
    t0 = time.perf_counter()
    kernel = build_orbital_kernel(tracks, age_step=config.get("response_age_step_gyr", .05),
                                  max_age=config["max_age_gyr"])
    build_s = time.perf_counter()-t0
    kernel.save(output/"kernel.npz")
    sampling = np.asarray(config.get("track_output_times_gyr", config["output_times_gyr"]), dtype=float)
    raw_tracks = []
    for track in tracks:
        times = np.unique(np.r_[sampling, [event["age_gyr"] for event in track.events]])
        raw_tracks.append({"name": track.name, "metadata": track.metadata,
                           "terminal_kind": track.terminal_kind,
                           "terminal_age_gyr": track.terminal_age_gyr,
                           "terminal_mass_msun": track.terminal_mass_msun,
                           "events": track.events, "samples": track.samples(times)})
    _write_json(output/"orbital_tracks.json", {"schema_version": 1, "physics_provider": "independent", "tracks": raw_tracks})
    _write_json(output/"configuration.json", config)
    initial = _weights(config.get("initial"), kernel, "number")
    edges, rates = None, None
    if "accretion" in config:
        source = config["accretion"]
        edges = np.asarray(source["time_edges_gyr"], dtype=float)
        if len(source["intervals"]) != len(edges)-1:
            raise ValueError("One source specification is required per interval")
        rates = np.stack([_weights(part, kernel, "rate_per_gyr") for part in source["intervals"]])
    t0 = time.perf_counter()
    operator = kernel.compile(config["output_times_gyr"], source_edges=edges,
                               include_initial=config.get("include_initial", True))
    compile_s = time.perf_counter()-t0
    t0 = time.perf_counter()
    result = operator.apply(initial, rates)
    apply_s = time.perf_counter()-t0
    metadata = {"model_version": "independent_orbital_v1", "physics_provider": "independent",
                "configuration_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
                "config": config, "kernel_metadata": kernel.metadata,
                "mass_accounting": "per-lineage inclusive mass; a hierarchy sum is not a unique-particle budget",
                "timing": {"scope": "one fresh run; no Galacticus timing in these values",
                           "physics_s": physics_s, "kernel_build_s": build_s,
                           "compile_s": compile_s, "apply_s": apply_s},
                "terminal_counts": {kind: sum(t.terminal_kind == kind for t in tracks)
                                     for kind in ("surviving", "merged", "disrupted", "unresolved")},
                "artifacts": ["configuration.json", "orbital_tracks.json", "kernel.npz",
                              "population.npz", "population.csv", "summary.json", "observables.npz"]}
    summary = save_result(result, output, metadata=metadata)
    histograms = {h.name: result.histogram(h.name) for h in result.layout.histograms}
    edges_dict = {f"{h.name}_axis{j}_edges": axis.edges
                  for h in result.layout.histograms for j, axis in enumerate(h.axes)}
    np.savez_compressed(output/"observables.npz", output_times_gyr=result.output_times,
                        **histograms, **edges_dict,
                        annihilation_j_msun2_kpc3=result.moment("annihilation_j"),
                        histogram_convention=np.array("expected counts with explicit underflow/overflow; divide finite bins by log widths for densities"))
    return summary
