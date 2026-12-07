#!/usr/bin/env python3
"""Compute independent cosmological orbital distributions and a reusable operator.

Existing bank:
  python benchmarks/run_orbit_distribution.py --bank PATH/TO/BANK --output OUTPUT

Build the default 360-node bank, then compute the distributions:
  python benchmarks/run_orbit_distribution.py --output OUTPUT --workers 6

JSON configuration example: examples/orbit_distribution.json.
The initial source and physical response use only this package, NumPy and SciPy.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))
from subhalo_transport.cosmological import CosmologicalModel, CosmologyParameters
from subhalo_transport.orbital import OrbitPhysics
from subhalo_transport.orbital_profiles import G_ORBIT, KM_S_TO_KPC_GYR
from subhalo_transport.orbital_cosmological_response import (
    accretion_source, build_response_bank, project_source, compile_observable_operator,
)
from subhalo_transport.response_interpolation import transport_barycenter

DEFAULT_SOURCE = {
    "z_min": .2, "z_max": 4., "dz": .1, "n_mass": 128,
    "logm_min": 6., "logm_max": 10., "n_concentration": 3,
    "sigma_logc": .128, "n_herm_eps": 40,
}
DEFAULT_BUILD = {
    "z_nodes": [.2,.5,1.,2.,3.,4.],
    "concentration_nodes": [2.3,5.,10.,20.,45.],
    "mass_ratio_nodes": [0.,.001,.01,.15],
    "circularity_order": 3, "host_mode": "growing",
    "rtol": 2e-6, "atol": 1e-9, "max_step": .1, "workers": 6,
}
DEFAULT_BINS = {
    "log10_mass": [3.,11.,.2],
    "log10_vmax": [-1.,2.36,.12],
    "log10_rmax": [-3.,2.1,.15],
    "log10_radius": [-2.,3.,.1],
}
OUTCOMES = ("surviving", "merged", "disrupted", "unresolved")


def _json(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


def _merge(defaults, supplied, name):
    if not isinstance(supplied, dict):
        raise ValueError(f"{name} settings must be a JSON object")
    unknown = set(supplied)-set(defaults)
    if unknown:
        raise ValueError(f"Unknown {name} settings: {sorted(unknown)}")
    return {**defaults, **supplied}


def _edges(specification, name):
    value = np.asarray(specification, dtype=float)
    if value.shape != (3,) or np.any(~np.isfinite(value)):
        raise ValueError(f"{name} bins require [minimum_log10, maximum_log10, width_dex]")
    lower, upper, step = value
    if upper <= lower or step <= 0:
        raise ValueError(f"{name} bins require increasing limits and a positive width")
    number = int(round((upper-lower)/step))
    if number < 1 or not np.isclose(number*step, upper-lower, rtol=0, atol=1e-10):
        raise ValueError(f"{name} bin range must be an integer multiple of its width")
    edges = 10**np.linspace(lower, upper, number+1)
    if np.any(~np.isfinite(edges)) or np.any(edges <= 0):
        raise ValueError(f"{name} logarithmic edges must be finite and positive")
    return edges


def _load_bank(path):
    path = Path(path)
    if path.is_dir():
        path = path/"bank.json"
    if not path.is_file():
        raise ValueError(f"Completed bank file is required: {path}")
    bank = json.loads(path.read_text())
    config = bank["configuration"]
    shape = tuple(len(config["axes"][key]) for key in
                  ("z_acc", "concentration", "mass_ratio", "eta"))
    if len(bank["nodes"]) != int(np.prod(shape)):
        raise ValueError("The loaded bank must contain every configured response node")
    if any(row is None or row["index"] != i for i,row in enumerate(bank["nodes"])):
        raise ValueError("The loaded bank requires ordered, complete response nodes")
    return bank, path.resolve()


def _check_override(name, supplied, actual):
    if isinstance(actual, (int,float)) and not isinstance(actual,bool):
        matches = np.isclose(float(supplied), actual, rtol=1e-12, atol=0)
    else:
        matches = supplied == actual
    if not matches:
        raise ValueError(f"Requested {name}={supplied!r} differs from loaded bank value {actual!r}; use a matching bank")


def run_distribution(output, *, config=None, bank_path=None, workers=None,
                     interpolation=None):
    """Create source, projected components, distributions and a sparse operator.

    An existing bank fixes the host, cosmology and physical evolution. Source
    resolution and binning are independent configuration choices. Changing
    input coordinates or response physics requires an appropriate new operator.
    """
    started = time.perf_counter()
    config = dict(config or {})
    unknown = set(config)-{"host_m200_msun","z_obs","cosmology","physics","source","build","bins","interpolation"}
    if unknown:
        raise ValueError(f"Unknown top-level settings: {sorted(unknown)}")
    interpolation = config.get("interpolation", "mixture") if interpolation is None else interpolation
    if interpolation not in ("mixture", "transport"):
        raise ValueError("Interpolation must be mixture or transport")
    source_settings = _merge(DEFAULT_SOURCE, config.get("source", {}), "source")
    build_settings = _merge(DEFAULT_BUILD, config.get("build", {}), "build")
    bin_settings = _merge(DEFAULT_BINS, config.get("bins", {}), "bins")
    edges = [_edges(bin_settings[key], key) for key in
             ("log10_mass","log10_vmax","log10_rmax","log10_radius")]
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    bank_started = time.perf_counter()
    if bank_path is not None:
        bank, bank_file = _load_bank(bank_path)
        selected = bank["configuration"]
        for key in ("host_m200_msun", "z_obs"):
            if key in config:
                _check_override(key, config[key], selected[key])
        for group in ("cosmology", "physics"):
            values = config.get(group, {})
            if not isinstance(values, dict):
                raise ValueError(f"{group} settings must be a JSON object")
            for key, value in values.items():
                if key not in selected[group]:
                    raise ValueError(f"Unknown {group} setting: {key}")
                _check_override(f"{group}.{key}", value, selected[group][key])
        bank_mode = "loaded_complete_bank"
    else:
        if workers is not None:
            build_settings["workers"] = workers
        cosmology = CosmologyParameters(**config.get("cosmology", {}))
        physics = OrbitPhysics(**config.get("physics", {}))
        bank = build_response_bank(
            output/"response_bank",
            host_m200_msun=config.get("host_m200_msun", 1e12),
            z_obs=config.get("z_obs", 0.), cosmology=cosmology, physics=physics,
            **build_settings,
        )
        selected = bank["configuration"]
        bank_file = output/"response_bank"/"bank.json"
        bank_mode = "built_or_resumed_bank"
    bank_seconds = time.perf_counter()-bank_started
    cosmology = CosmologyParameters(**selected["cosmology"])
    source_started = time.perf_counter()
    source = accretion_source(host_m200_msun=selected["host_m200_msun"],
                              z_obs=selected["z_obs"], cosmology=cosmology,
                              **source_settings)
    source_seconds = time.perf_counter()-source_started
    projection_started = time.perf_counter()
    # Keep zero-weight columns available for later positive reweighting.
    expanded = project_source(bank, source, include_zero_weight=True,
                              structural_coordinates="profile_homology")
    projection_seconds = time.perf_counter()-projection_started
    corner_components = len(expanded["weight"])
    transport_seconds = 0.
    if interpolation == "transport":
        transport_started = time.perf_counter()
        expanded = transport_barycenter(expanded)
        transport_seconds = time.perf_counter()-transport_started
    peak_fraction = (expanded["vmax_km_s"]**2*expanded["rmax_kpc"]
                     /((G_ORBIT/KM_S_TO_KPC_GYR**2)*expanded["mass_msun"]))
    maximum_peak_fraction = float(np.max(peak_fraction))
    if maximum_peak_fraction > 1+2e-10 or np.any(peak_fraction <= 0):
        raise ArithmeticError("Projected profiles must satisfy 0 < Vmax^2 rmax/(G m) <= 1")
    operator_started = time.perf_counter()
    operator, operator_metadata = compile_observable_operator(
        expanded, len(source["weight"]), *edges,
    )
    compilation_seconds = time.perf_counter()-operator_started
    application_started = time.perf_counter()
    vector = np.asarray(operator@source["weight"])
    application_seconds = time.perf_counter()-application_started
    def block(name):
        left, right = operator_metadata["slices"][name]
        return vector[left:right]
    mass_edges, velocity_edges, peak_radius_edges, radius_edges = edges
    mass = block("mass")
    joint = block("vmax_rmax").reshape(len(velocity_edges)+1, len(peak_radius_edges)+1)
    radial = block("radius")
    mass_radius = block("mass_radius").reshape(len(mass_edges)+1, len(radius_edges)+1)
    outcomes = block("outcomes")
    injected = float(block("injected")[0])
    bound_mass = float(block("bound_mass")[0])
    columns = np.asarray(operator[operator_metadata["slices"]["injected"][0]].toarray()).ravel()
    maximum_column_error = float(np.max(np.abs(columns-1.)))
    if maximum_column_error > 1e-12:
        raise ArithmeticError("Compiled response columns must preserve injected number")
    counts_to_check = np.array([mass.sum(), joint.sum(), radial.sum(), mass_radius.sum()])
    if not np.allclose(counts_to_check, outcomes[0], rtol=1e-12, atol=1e-12):
        raise ArithmeticError("Every spatial or structural marginal must preserve surviving number")
    if not np.isclose(outcomes.sum(), injected, rtol=1e-12, atol=1e-12):
        raise ArithmeticError("Terminal outcome counts must sum to injected number")
    log_widths = [np.diff(np.log10(axis)) for axis in edges]
    model = CosmologicalModel(cosmology=cosmology)
    z_obs = selected["z_obs"]
    host200 = float(model.host_mass_m200(selected["host_m200_msun"], z_obs))
    hostvir = float(model.mvir_from_m200(host200, z_obs))
    host_rvir = float((3*hostvir/(4*np.pi*model.rhocrit0*model.expansion_squared(z_obs)
                                 *model.virial_overdensity(z_obs)))**(1/3))
    live_weight = expanded["weight"]*expanded["survival"]
    inside = float(np.sum(live_weight*(expanded["radius_kpc"] <= host_rvir)))
    outside = float(np.sum(live_weight*(expanded["radius_kpc"] > host_rvir)))
    distributions = {
        "mass_edges_msun": mass_edges, "vmax_edges_km_s": velocity_edges,
        "rmax_edges_kpc": peak_radius_edges, "radius_edges_kpc": radius_edges,
        "radius_edges_over_host_rvir": radius_edges/host_rvir,
        "injected_number": np.array(injected), "outcome_counts": outcomes,
        "surviving_bound_mass_msun": np.array(bound_mass),
        "mass_counts": mass, "mass_dndlog10m": mass[1:-1]/log_widths[0],
        "mass_cumulative_number_above_edges": np.cumsum(mass[::-1])[::-1][1:],
        "vmax_rmax_counts": joint,
        "vmax_rmax_dndlog10v_dlog10r": joint[1:-1,1:-1]/log_widths[1][:,None]/log_widths[2][None,:],
        "radius_counts": radial, "radius_dndlog10r": radial[1:-1]/log_widths[3],
        "mass_radius_counts": mass_radius,
        "mass_radius_dndlog10m_dlog10radius": mass_radius[1:-1,1:-1]/log_widths[0][:,None]/log_widths[3][None,:],
    }
    operator_metadata.update(
        source_file="source.npz", source_columns="original source-cell ordering",
        input="expected number weight for each fixed initial source cell",
        output="operator @ source_weight; slices identify the count and mass blocks",
        outcome_order=list(OUTCOMES), bin_edges_file="distributions.npz",
        histogram_convention="left-closed, right-open; exact final edge goes to overflow; explicit underflow and overflow on every axis",
        applicability="fixed source coordinates, host history, orbital prior, physical response, and bin edges; positive source weights may be replaced",
        all_source_columns_represented=True,
        interpolation_method=interpolation,
        structural_coordinates="profile_homology",
    )
    save_started = time.perf_counter()
    np.savez_compressed(output/"source.npz", **source)
    np.savez_compressed(output/"components.npz", **expanded)
    sparse.save_npz(output/"observable_operator.npz", operator)
    np.savez_compressed(output/"distributions.npz", **distributions)
    _json(output/"operator_metadata.json", operator_metadata)
    metadata = {
        "schema_version": 1, "backend": "independent cosmological EPS source and orbital-response distribution",
        "bank_mode": bank_mode, "bank_file": str(bank_file),
        "bank_sha256": hashlib.sha256(bank_file.read_bytes()).hexdigest(),
        "bank_configuration": selected,
        "response_interpolation": {
            "method":interpolation, "structural_coordinates":"profile_homology",
            "corner_components_before_interpolation":corner_components,
            "output_components":len(expanded["weight"]),
            "profile_scaling":"scale node mass and length while retaining Fpeak=Vmax^2*rmax/(G*m), then derive Vmax",
            "method_description":("positive mixture of corner response measures" if interpolation == "mixture" else
                                  "log-coordinate transport barycenter separately for each source, circularity and terminal state"),
            "moment_interpretation":("corner-mixture moments" if interpolation == "mixture" else
                                     "outcome counts preserved; geometric transport changes linear mass and structural moments"),
        },
        "source_settings": source_settings, "bin_settings": bin_settings,
        "source_cells": len(source["weight"]), "response_components": len(expanded["weight"]),
        "expected_infall_number": injected,
        "expected_accreted_mvir_mass_msun": float(np.dot(source["weight"],source["mvir_acc_msun"])),
        "outcome_counts": {key:float(value) for key,value in zip(OUTCOMES,outcomes)},
        "surviving_bound_mass_msun": bound_mass,
        "host_at_observation": {"redshift":z_obs,"m200_msun":host200,"mvir_msun":hostvir,
                                 "virial_radius_kpc":host_rvir},
        "spatial_selection": "all surviving post-infall response components; spatial coordinates marginalized for SHMF and Vmax-rmax",
        "spatial_orientation": "isotropic in a spherical host; radial distribution retained",
        "surviving_inside_observation_rvir_number": inside,
        "surviving_outside_observation_rvir_number": outside,
        "counts_meaning": "deterministic expected counts per host; components are quadrature responses",
        "mass_definitions": "source grid in infall M200; initial bound mass converted to Mvir; final mass is retained bound mass",
        "peak_definition": "circular-speed maximum of the evolved finite independent profile",
        "numerical_checks": {"maximum_injected_column_sum_error": maximum_column_error,
                              "maximum_peak_mass_fraction":maximum_peak_fraction,
                              "maximum_marginal_count_difference":float(np.max(np.abs(counts_to_check-outcomes[0]))),
                              "terminal_count_sum_difference":float(outcomes.sum()-injected)},
        "timing_seconds": {
            "bank_load_or_build":bank_seconds, "independent_source":source_seconds,
            "positive_response_projection":projection_seconds, "operator_compilation":compilation_seconds,
            "transport_interpolation":transport_seconds,
            "one_operator_application":application_seconds,
            "array_export":time.perf_counter()-save_started,
            "total_before_final_metadata":time.perf_counter()-started,
        },
        "timing_scope": "single run on the current process; bank time identifies loading or construction explicitly",
        "dependencies": {"python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__},
        "files": ["source.npz","components.npz","observable_operator.npz","operator_metadata.json",
                  "distributions.npz","run_metadata.json"],
    }
    _json(output/"run_metadata.json", metadata)
    return metadata


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=("The default bank has 6 redshift x 5 concentration x 4 mass-ratio x 3 circularity nodes.\n"
                "Default source: z=0.2..4, dz=0.1, M200_acc=1e6..1e10 Msun, 128 mass nodes,\n"
                "three concentration nodes. Source settings and bins can be changed with JSON.\n"
                "Bank physics and input support determine which source cells can be projected."),
    )
    parser.add_argument("--output", type=Path, required=True, help="Directory for all distribution products")
    parser.add_argument("--bank", type=Path, help="Existing complete bank.json file or its directory; omit to build output/response_bank")
    parser.add_argument("--config", type=Path, help="JSON configuration, as in examples/orbit_distribution.json")
    parser.add_argument("--workers", type=int, help="Worker processes when building a bank")
    parser.add_argument("--n-mass", type=int, help="Override the source mass-grid node count")
    parser.add_argument("--dz", type=float, help="Override the source redshift spacing")
    parser.add_argument("--interpolation", choices=("mixture","transport"),
                        help="Response interpolation: mixture (default) or optional log-coordinate transport")
    args = parser.parse_args()
    try:
        configuration = json.loads(args.config.read_text()) if args.config else {}
        if not isinstance(configuration, dict):
            raise ValueError("Configuration must be a JSON object")
        if args.n_mass is not None or args.dz is not None:
            configuration["source"] = dict(configuration.get("source", {}))
        if args.n_mass is not None:
            configuration["source"]["n_mass"] = args.n_mass
        if args.dz is not None:
            configuration["source"]["dz"] = args.dz
        if args.workers is not None and args.workers < 1:
            raise ValueError("Worker count must be positive")
        metadata = run_distribution(args.output, config=configuration, bank_path=args.bank, workers=args.workers,
                                    interpolation=args.interpolation)
    except (OSError,ValueError,KeyError,TypeError) as error:
        parser.error(str(error))
    print(json.dumps({
        "output": str(args.output.resolve()), "bank_mode":metadata["bank_mode"],
        "interpolation":metadata["response_interpolation"],
        "source_cells":metadata["source_cells"], "response_components":metadata["response_components"],
        "expected_infall_number":metadata["expected_infall_number"],
        "outcome_counts":metadata["outcome_counts"],
        "surviving_bound_mass_msun":metadata["surviving_bound_mass_msun"],
        "timing_seconds":metadata["timing_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
