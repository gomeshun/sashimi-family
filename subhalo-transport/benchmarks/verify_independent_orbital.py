#!/usr/bin/env python3
"""Audit an orbital-to-population run in a fresh, reference-free process.

Only this project's Python source and an explicit numeric configuration are
copied into a temporary directory.  The child process denies reference-code
imports, reference trajectory files, subprocess execution and network access
before importing the physical solver.  Those guards are exercised before the
actual workflow, whose forbidden-attempt counter must remain empty.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
CONFIGURATION = {
    "host": {"circular_velocity_km_s": 200., "virial_radius_kpc": 200.},
    "physics": {
        "dynamical_friction": True, "tidal_stripping": True, "tidal_heating": True,
        "extended_friction": True, "coulomb_log": 1.3, "stripping_efficiency": 3.,
        "heating_efficiency": 5.3, "adiabatic_index": 1.5, "heating_memory_decay": 1.,
        "merger_radius_fraction": .01, "disruption_density_fraction": .001,
        "resolution_mass_fraction": 1e-6, "satellite_force_fraction": 1.,
        "recoil_correction": False,
    },
    "initials": [
        {"name": "infall", "mass_msun": 1e8, "scale_radius_kpc": .5,
         "virial_radius_kpc": 12., "position_kpc": [100., 0., 0.],
         "velocity_km_s": [-40., 120., 0.], "family": "independent_audit"},
        {"name": "central_boundary", "mass_msun": 1e7, "scale_radius_kpc": .05,
         "virial_radius_kpc": 3., "position_kpc": [1., 0., 0.],
         "velocity_km_s": [0., 70., 0.], "family": "independent_audit"},
    ],
    "max_age_gyr": .6, "rtol": 2e-7, "max_step_gyr": .03,
    "response_age_step_gyr": .03, "output_times_gyr": [0., .15, .3, .6],
    "source_edges_gyr": [0., .2, .6], "initial_weights": [.7, .3],
    "source_rates_per_gyr": [[.4, .1], [.2, .05]],
}


CHILD_PROGRAM = r'''
import importlib.abc
import importlib.util
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
import time

workspace = Path(sys.argv[1]).resolve()
os.chdir(workspace)
sys.path.insert(0, str(workspace / "src"))
attempts = []
guard_self_tests = {}
forbidden_names = ("galacticus", "sashimi", "native_population", "picard_tidal_stripping", "prompt_cusps")
forbidden_file_fragments = ("/external/", "/results/full_native/", "/results/full_physics/",
                            "native_population", "galacticus", "sashimi")

class IndependentImports(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if any(name in fullname.lower() for name in forbidden_names):
            attempts.append({"channel": "import", "target": fullname})
            raise RuntimeError("Forbidden reference import: " + fullname)
        return None

def audit(event, arguments):
    if event == "open" and arguments and isinstance(arguments[0], (str, bytes, os.PathLike)):
        target = os.fsdecode(arguments[0]).replace("\\", "/").lower()
        if any(fragment in target for fragment in forbidden_file_fragments):
            attempts.append({"channel": "file", "target": target})
            raise RuntimeError("Forbidden reference file: " + target)
    if event.startswith("subprocess.") or event in {"os.system", "os.posix_spawn", "os.posix_spawnp", "os.exec", "os.spawn"}:
        attempts.append({"channel": "process", "target": event})
        raise RuntimeError("Subprocess execution prohibited during orbital audit")
    if event.startswith("socket."):
        attempts.append({"channel": "network", "target": event})
        raise RuntimeError("Network access prohibited during orbital audit")

sys.meta_path.insert(0, IndependentImports())
sys.addaudithook(audit)
for name, action in (
    ("import", lambda: importlib.util.find_spec("galacticus")),
    ("reference_file", lambda: open("/external/forbidden_response.json", "rb")),
    ("process", lambda: subprocess.run([sys.executable, "-c", "pass"], check=True)),
    ("network", lambda: socket.socket()),
):
    try:
        action()
    except RuntimeError:
        guard_self_tests[name] = True
    else:
        raise RuntimeError("An independence guard failed: " + name)
self_test_attempts = list(attempts)
attempts.clear()

import numpy as np
from subhalo_transport.orbital import SatelliteInitial, OrbitPhysics, evolve_orbit
from subhalo_transport.orbital_profiles import IsothermalHost
from subhalo_transport.orbital_population import build_orbital_kernel
from subhalo_transport.population import ResponseKernel

config = json.loads(Path("configuration.json").read_text())
host = IsothermalHost(**config["host"])
physics = OrbitPhysics(**config["physics"])
start = time.perf_counter()
tracks = [evolve_orbit(host, SatelliteInitial(**initial), config["max_age_gyr"],
                       physics=physics, rtol=config["rtol"], max_step=config["max_step_gyr"])
          for initial in config["initials"]]
physical_seconds = time.perf_counter() - start
kernel = build_orbital_kernel(tracks, age_step=config["response_age_step_gyr"],
                              max_age=config["max_age_gyr"])
kernel.save("independent_kernel.npz")
restored = ResponseKernel.load("independent_kernel.npz")
operator = restored.compile(config["output_times_gyr"], config["source_edges_gyr"])
start = time.perf_counter()
result = operator.apply(config["initial_weights"], config["source_rates_per_gyr"])
apply_seconds = time.perf_counter() - start
diagnostics = result.diagnostics()
if diagnostics["max_number_relative_residual"] > 2e-12 or diagnostics["max_mass_relative_residual"] > 2e-12:
    raise RuntimeError("Population accounting failed")
if diagnostics["minimum_output"] < 0:
    raise RuntimeError("Negative population output")
if attempts:
    raise RuntimeError("Forbidden dependency was attempted during the physical workflow")
for name in ("mass", "mass_radius", "vmax_rmax"):
    histogram = result.histogram(name)
    axes = tuple(range(1, histogram.ndim))
    if not np.allclose(histogram.sum(axis=axes), result.outcome("surviving"), rtol=2e-12, atol=1e-14):
        raise RuntimeError("Histogram count accounting failed: " + name)
np.savez_compressed("independent_population.npz", output_times_gyr=result.output_times,
    values=result.values, mass_counts=result.histogram("mass"),
    vmax_rmax_counts=result.histogram("vmax_rmax"),
    smooth_annihilation_j=result.moment("annihilation_j"))
report = {
    "status": "passed", "physical_provider": "independent",
    "fresh_isolated_python_process": True, "different_working_directory": True,
    "input_copy_scope": "project src/ and explicit numeric configuration only",
    "precomputed_orbit_responses_supplied": False,
    "forbidden_import_fragments": list(forbidden_names),
    "forbidden_file_fragments": list(forbidden_file_fragments),
    "subprocesses_prohibited_during_workflow": True, "network_prohibited_during_workflow": True,
    "guard_self_tests": guard_self_tests, "guard_self_test_attempts": self_test_attempts,
    "forbidden_attempts_during_workflow": attempts,
    "configuration": config,
    "physical_seconds": physical_seconds, "single_apply_seconds": apply_seconds,
    "kernel_frames": len(kernel.ages), "initial_cells": kernel.n_initial,
    "physics_metadata": [track.metadata for track in tracks],
    "last_live_states": [track.at(track.terminal_age_gyr if track.terminal_age_gyr is not None
                                    else config["max_age_gyr"], side="left") for track in tracks],
    "terminal_outcomes": [{"name": track.name, "kind": track.terminal_kind,
                            "age_gyr": track.terminal_age_gyr} for track in tracks],
    "closure": diagnostics,
    "population": {"output_times_gyr": result.output_times.tolist(),
                   "surviving_number": result.outcome("surviving").tolist(),
                   "merged_number": result.outcome("merged").tolist(),
                   "disrupted_number": result.outcome("disrupted").tolist(),
                   "unresolved_number": result.outcome("unresolved").tolist(),
                   "bound_mass_msun": result.mass("bound").tolist(),
                   "smooth_annihilation_j_msun2_kpc3": result.moment("annihilation_j").tolist()},
}
def portable(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value).__name__)
Path("dependency_check.json").write_text(json.dumps(report, indent=2, default=portable, allow_nan=False) + "\n")
print(json.dumps({"status": "passed", "closure": diagnostics, "terminal_outcomes": report["terminal_outcomes"]}))
'''


def run_check(output):
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="subhalo-orbital-independent-") as directory:
        workspace = Path(directory)
        shutil.copytree(ROOT / "src", workspace / "src", ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.egg-info"))
        (workspace / "configuration.json").write_text(json.dumps(CONFIGURATION, indent=2) + "\n")
        process = subprocess.run([sys.executable, "-I", "-c", CHILD_PROGRAM, str(workspace)],
                                 cwd=workspace, text=True, capture_output=True, timeout=240)
        if process.returncode:
            raise RuntimeError("Independent child workflow failed:\n" + process.stdout + process.stderr)
        for filename in ("configuration.json", "dependency_check.json", "independent_kernel.npz", "independent_population.npz"):
            shutil.copy2(workspace / filename, output / filename)
        report = json.loads((output / "dependency_check.json").read_text())
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results/independent_orbits/standalone_dependency_check")
    arguments = parser.parse_args()
    report = run_check(arguments.output)
    print(json.dumps({"status": report["status"], "guards": report["guard_self_tests"],
                      "forbidden_attempts": report["forbidden_attempts_during_workflow"],
                      "closure": report["closure"], "output": str(arguments.output.resolve())}, indent=2))


if __name__ == "__main__":
    main()
