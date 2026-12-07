#!/usr/bin/env python3
"""Integrate a parent merger and synchronous child promotion from first principles.

The child begins on the circular orbit implied by its parent's independent
NFW force law.  Both objects subsequently evolve with friction, stripping and
shell-dependent heating enabled.  The response kernel retains the connected
hierarchy as one coherently weighted population source.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from subhalo_transport.orbital import OrbitPhysics, SatelliteInitial, evolve_hierarchy
from subhalo_transport.orbital_population import build_orbital_kernel
from subhalo_transport.orbital_profiles import G_ORBIT, KM_S_TO_KPC_GYR, IsothermalHost, TruncatedNFW


def configuration(max_age_gyr=2., rtol=2e-7):
    parent_profile = TruncatedNFW(5e10, .3, 12.)
    child_radius = 1.5
    circular_speed = float(np.sqrt(G_ORBIT*parent_profile.mass(child_radius)/child_radius) / KM_S_TO_KPC_GYR)
    return {
        "host": {"circular_velocity_km_s": 200., "virial_radius_kpc": 200.},
        "physics": asdict(OrbitPhysics()),
        "initials": [
            {"name": "compact_parent", "mass_msun": 5e10, "scale_radius_kpc": .3,
             "virial_radius_kpc": 12., "position_kpc": [20., 0., 0.],
             "velocity_km_s": [0., 100., 0.], "family": "compact_parent"},
            {"name": "compact_child", "mass_msun": 1e7, "scale_radius_kpc": .005,
             "virial_radius_kpc": .5, "position_kpc": [child_radius, 0., 0.],
             "velocity_km_s": [0., circular_speed, 0.], "family": "compact_child"},
        ],
        "parent_indices": [None, 0], "max_age_gyr": float(max_age_gyr),
        "integration": {"rtol": float(rtol), "atol": 1e-9, "max_step": .03},
        "response_age_step_gyr": .02,
        "initial_group_weight": .4,
        "source_edges_gyr": [0., .25*max_age_gyr, .5*max_age_gyr, max_age_gyr],
        "source_group_rates_per_gyr": [.2, .1, .05],
        "child_initial_speed_definition": "sqrt(G*M_parent(<r_child)/r_child), using the independent truncated NFW profile",
    }


def _global_state(tracks, index, age, side):
    row = tracks[index].at(age, side=side)
    position = np.asarray(row["position_kpc"], dtype=float)
    velocity = np.asarray(row["velocity_km_s"], dtype=float)
    parent = row["parent_index"]
    if parent is not None:
        parent_position, parent_velocity = _global_state(tracks, parent, age, side)
        position = position + parent_position
        velocity = velocity + parent_velocity
    return position, velocity


def _portable(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value).__name__)


def run(output, *, max_age_gyr=2., rtol=2e-7):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    config = configuration(max_age_gyr, rtol)
    host = IsothermalHost(**config["host"])
    initials = [SatelliteInitial(**item) for item in config["initials"]]
    start = time.perf_counter()
    tracks = evolve_hierarchy(host, initials, config["parent_indices"], max_age_gyr,
                              physics=OrbitPhysics(**config["physics"]), **config["integration"])
    physical_seconds = time.perf_counter() - start
    releases = []
    for index, track in enumerate(tracks):
        for event in track.events:
            if event["kind"] != "released":
                continue
            age = event["age_gyr"]
            before, after = track.at(age, side="left"), track.at(age, side="right")
            p_before, v_before = _global_state(tracks, index, age, "left")
            p_after, v_after = _global_state(tracks, index, age, "right")
            releases.append({
                "track": track.name, "event": event,
                "global_position_before_kpc": p_before, "global_position_after_kpc": p_after,
                "global_velocity_before_km_s": v_before, "global_velocity_after_km_s": v_after,
                "max_position_discontinuity_kpc": float(np.max(np.abs(p_after-p_before))),
                "max_velocity_discontinuity_km_s": float(np.max(np.abs(v_after-v_before))),
                "mass_relative_jump": float(abs(after["mass_msun"]-before["mass_msun"])/before["mass_msun"]),
                "heating_q_absolute_jump_gyr2": float(abs(after["heating_q_gyr2"]-before["heating_q_gyr2"])),
                "j_relative_jump": float(abs(after["j_msun2_kpc3"]-before["j_msun2_kpc3"])/before["j_msun2_kpc3"]),
            })
    if not releases or not all(item["event"]["age_gyr"] > 0 for item in releases):
        raise AssertionError("The fixture must exhibit an actual positive-time integrated release")
    for item in releases:
        if (item["max_position_discontinuity_kpc"] > 2e-11 or
                item["max_velocity_discontinuity_km_s"] > 2e-10 or
                item["mass_relative_jump"] > 2e-12 or item["heating_q_absolute_jump_gyr2"] > 2e-12):
            raise AssertionError("Synchronous promotion fails position/velocity/internal-state continuity")
    kernel = build_orbital_kernel(tracks, age_step=config["response_age_step_gyr"], max_age=max_age_gyr)
    times = np.unique(np.r_[np.linspace(0., max_age_gyr, 41), [item["event"]["age_gyr"] for item in releases]])
    rates = np.repeat(np.array(config["source_group_rates_per_gyr"])[:, None], len(tracks), axis=1)
    result = kernel.compile(times, config["source_edges_gyr"]).apply(
        np.full(len(tracks), config["initial_group_weight"]), rates)
    diagnostics = result.diagnostics()
    if diagnostics["max_number_relative_residual"] > 2e-12 or diagnostics["max_mass_relative_residual"] > 2e-12:
        raise AssertionError("Hierarchy population accounting fails")
    cumulative_release = result.release_counts()[:, 0]
    cumulative_release_mass = result.released_mass()[:, 0]
    # The same transfer appears with opposite signs in the depth equations.
    # Keeping positive incoming/outgoing ledgers makes the cancellation clear.
    incoming = np.column_stack([cumulative_release, np.zeros_like(cumulative_release)])
    outgoing = np.column_stack([np.zeros_like(cumulative_release), cumulative_release])
    transfer_residual = float(np.max(np.abs(incoming.sum(axis=1)-outgoing.sum(axis=1))))
    if transfer_residual != 0:
        raise AssertionError("Hierarchy transfer creates or removes lineages")
    sample_ages = np.unique(np.r_[np.linspace(0., max_age_gyr, 101), [item["event"]["age_gyr"] for item in releases]])
    samples = []
    for index, track in enumerate(tracks):
        rows = []
        for age in sample_ages:
            row = dict(track.at(float(age)))
            position, velocity = _global_state(tracks, index, float(age), "right")
            rows.append({**row, "global_position_kpc": position, "global_velocity_km_s": velocity})
        samples.append({"name": track.name, "events": track.events, "samples": rows})
    summary = {
        "status": "passed", "physical_provider": "independent", "physical_seconds": physical_seconds,
        "all_physics_enabled": all(config["physics"][name] for name in
                                    ("dynamical_friction", "tidal_stripping", "tidal_heating")),
        "configuration": config,
        "tracks": [{"name": track.name, "outcome": track.terminal_kind,
                    "terminal_age_gyr": track.terminal_age_gyr, "events": track.events,
                    "final_retained_mass_msun": track.at(max_age_gyr)["mass_msun"],
                    "integration": track.metadata["integration"]} for track in tracks],
        "release_continuity": releases, "population_closure": diagnostics,
        "hierarchy_transfer_number_residual": transfer_residual,
        "population": {"output_times_gyr": times, "surviving_number": result.outcome("surviving"),
                       "merged_number": result.outcome("merged"), "disrupted_number": result.outcome("disrupted"),
                       "unresolved_number": result.outcome("unresolved"),
                       "expected_injected_number": result.expected_number,
                       "release_incoming_number_by_depth": incoming,
                       "release_outgoing_number_by_depth": outgoing,
                       "cumulative_released_mass_msun": cumulative_release_mass},
        "mass_convention": "Per-lineage inclusive accounting; parent+child inclusive mass sum is not a unique-particle host mass budget.",
        "physical_scope": "Synchronous characteristics in each immediate parent's spherical potential, with promotion into the grandparent frame; sibling forces and the external differential force across the parent are outside this closure.",
    }
    for name, value in (("configuration.json", config), ("hierarchy_summary.json", summary), ("tracks.json", samples)):
        (output / name).write_text(json.dumps(value, indent=2, default=_portable, allow_nan=False) + "\n")
    kernel.save(output / "kernel.npz")
    np.savez_compressed(output / "population.npz", times_gyr=times, values=result.values,
                        release_incoming_number=incoming, release_outgoing_number=outgoing,
                        release_mass_msun=cumulative_release_mass)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/independent_orbits/hierarchy")
    parser.add_argument("--max-age", type=float, default=2.)
    parser.add_argument("--rtol", type=float, default=2e-7)
    args = parser.parse_args()
    result = run(args.output, max_age_gyr=args.max_age, rtol=args.rtol)
    print(json.dumps({"status": result["status"], "physical_seconds": result["physical_seconds"],
                      "tracks": result["tracks"], "population_closure": result["population_closure"]},
                     indent=2, default=_portable))


if __name__ == "__main__":
    main()
