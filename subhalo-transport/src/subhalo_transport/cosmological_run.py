"""End-to-end standalone cosmological population and annihilation workflow."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import time

import numpy as np

from .annihilation import (annihilation_budget, cusp_retention_fraction,
                          hierarchical_subhalo_luminosity, nfw_j_factor, nfw_mass,
                          prompt_cusp_population, prompt_cusps_from_peak_samples)
from .cosmological import CosmologicalModel, CosmologyParameters, VarianceTable, G_KPC_KMS2_MSUN
from .hierarchy import AncestorTable
from .spectrum import LinearPowerSpectrum, prompt_spectral_moments


def calculate_annihilation(catalogue, model, *, mean_cusp_j=0., f_cusp=0., stripped_survival=1., ancestor_table=None):
    """Compute a volume-J budget with an optional explicit ancestor response."""
    pop, h = catalogue.population, catalogue.host_properties
    weight = pop.effective_weight
    individual = nfw_j_factor(catalogue.rhos_msun_kpc3, catalogue.rs_kpc, catalogue.ct)
    keep, dressed, naked = 1., 0., 0.
    diagnostics = {"ancestor_table": None}
    if ancestor_table is not None:
        z = catalogue.z_acc
        ma = catalogue.mvir_acc_msun
        rvir = np.cbrt(3*ma/(4*np.pi*model.rhocrit0*model.expansion_squared(z)*model.virial_overdensity(z)))
        ca = rvir/catalogue.rs_acc_kpc
        inherited, outside = ancestor_table.evaluate(catalogue.m200_acc_msun, z, return_outside=True)
        keep = cusp_retention_fraction(catalogue.rs_kpc, catalogue.ct, catalogue.rs_acc_kpc, ca)
        ja = nfw_j_factor(catalogue.rhos_acc_msun_kpc3, catalogue.rs_acc_kpc, ca)
        profile_mass = nfw_mass(catalogue.rhos_msun_kpc3, catalogue.rs_kpc, catalogue.ct)
        profile_mass_a = nfw_mass(catalogue.rhos_acc_msun_kpc3, catalogue.rs_acc_kpc, ca)
        nested = hierarchical_subhalo_luminosity(individual, profile_mass, ja, profile_mass_a, keep,
                                                inherited["subhalo_mass_fraction"], inherited["subhalo_boost"])
        direct_sum = np.sum(weight*individual)
        diagnostics = {"ancestor_table": ancestor_table.metadata, "nested": nested.diagnostics(),
                       "outside_number_fraction": float(np.sum(weight[outside])/np.sum(weight)) if np.sum(weight) else 0.,
                       "outside_direct_j_fraction": float(np.sum(weight[outside]*individual[outside])/direct_sum) if direct_sum else 0.,
                       "boundary_rule": "Zero inherited hierarchy outside the ancestor-table convex hull; direct cusp and envelope remain"}
        individual = nested.effective_j
        dressed = inherited.get("cusp_dressed_count", 0.)
        naked = inherited.get("cusp_naked_count", 0.)
    counts = prompt_cusp_population(weight, mean_cusp_j, f_cusp=f_cusp, stripped_survival=stripped_survival,
                                   inherited_dressed=dressed, inherited_naked=naked, retention=keep)
    host_j = nfw_j_factor(h["rhos_msun_kpc3"], h["rs_kpc"], h["c200"])
    fraction = pop.moment("mass_msun")/h["m200_msun"]
    budget = annihilation_budget(host_j, individual, weight, fraction, cusp_mean_j=mean_cusp_j,
                                 cusp_counts_dressed=counts.dressed_count, cusp_counts_naked=counts.naked_count)
    return budget, counts, diagnostics, individual


def run_cosmological_config(config_path, output_dir):
    """Run from explicit JSON inputs; no external halo-program imports/calls."""
    config_path, output = Path(config_path).resolve(), Path(output_dir).resolve()
    config = json.loads(config_path.read_text())
    if config.get("schema_version", 1) != 1:
        raise ValueError("Unsupported cosmological configuration version")
    output.mkdir(parents=True, exist_ok=True)
    def resolve(value):
        p = Path(value)
        return p if p.is_absolute() else config_path.parent/p
    inputs = {}
    def track(path):
        inputs[str(path.resolve())] = hashlib.sha256(path.read_bytes()).hexdigest()
        return path
    starts = time.perf_counter()
    cosmology = CosmologyParameters(**config.get("cosmology", {}))
    model = CosmologicalModel(cosmology=cosmology)
    spectrum = config.get("spectrum")
    if spectrum:
        path = track(resolve(spectrum["power_file"]))
        power = LinearPowerSpectrum.from_h_units(path, h=cosmology.h,
                                                  free_streaming_k_mpc_inv=spectrum.get("k_fs_mpc_inv", 1.06e6))
        power.save_variance_table(output/"variance.npz", model.omega_m*model.rhocrit0*1e9,
                                  alpha=spectrum.get("alpha", 1.8))
        model = CosmologicalModel(VarianceTable.from_npz(output/"variance.npz"), cosmology)
    input_seconds = time.perf_counter()-starts
    starts = time.perf_counter()
    catalogue = model.catalogue(**config["catalogue"])
    catalogue_seconds = time.perf_counter()-starts
    starts = time.perf_counter()
    cusp_cfg = config.get("prompt_cusps")
    mean_j, f_cusp, survival, cusp_summary = 0., 0., 1., None
    if cusp_cfg:
        peak_path = track(resolve(cusp_cfg["spectrum_file"]))
        sigma = prompt_spectral_moments(peak_path, free_streaming_k_mpc_inv=cusp_cfg.get("k_fs_mpc_inv", 1.06e6))
        if cusp_cfg.get("samples_file"):
            peaks = np.loadtxt(track(resolve(cusp_cfg["samples_file"])))
            sampling = {"method": "explicit saved peak sample", "samples": int(len(peaks))}
        else:
            from .peaks import sample_peak_parameters
            sampled = sample_peak_parameters(sigma, size=cusp_cfg.get("sample_count", 10000),
                                              seed=cusp_cfg.get("seed", 20261202))
            peaks = sampled.samples
            sampling = sampled.metadata
        if peaks.ndim != 2 or peaks.shape[1] != 5:
            raise ValueError("Peak sample columns must be x,nu,e,p,f_ec")
        rho_dm = (cosmology.omega_m-cosmology.omega_b)*model.rhocrit0
        fmax = (2*np.pi)**-1.5*(cusp_cfg.get("m_chi_GeV", 100.)/cusp_cfg.get("T_kd_GeV", .03))**1.5\
            *rho_dm*cusp_cfg.get("a_kd", 5.3e-12)**-3/(2.9979e5)**3
        ensemble = prompt_cusps_from_peak_samples(*peaks.T, sigma_0=float(sigma[0]), sigma_2=float(sigma[2])/1e6,
                                                  mean_dark_matter_density=rho_dm, phase_space_density_max=fmax,
                                                  gravitational_constant=G_KPC_KMS2_MSUN,
                                                  redshift=config["catalogue"].get("redshift", 0.))
        mean_j = ensemble.mean_j
        f_cusp, survival = cusp_cfg.get("occupation", 1.), cusp_cfg.get("stripped_survival", 1.)
        np.savez_compressed(output/"prompt_cusps.npz", peak_samples=peaks, sigma=sigma, **ensemble.as_arrays())
        cusp_summary = {"mean_j_msun2_kpc3": mean_j, "collapse_fraction": ensemble.collapse_fraction,
                        "collapsed_samples": int(len(ensemble.j)), "sampling": sampling,
                        "mean_j_standard_error": float(np.std(ensemble.j, ddof=1)/np.sqrt(len(ensemble.j))) if len(ensemble.j)>1 else None,
                        "occupation": f_cusp, "stripped_survival": survival,
                        "occupation_convention": "Conditional mean cusp J times prescribed occupation and EPS collapsed halo counts"}
    table = None
    if config.get("ancestor_table"):
        item = config["ancestor_table"]
        table = AncestorTable.from_directory(resolve(item["directory"]), level=item.get("level", 0),
                                             f_cusp=f_cusp, stripped_survival=survival, prompt_cusps=bool(cusp_cfg))
    budget, counts, hierarchy_diagnostics, individual_j = calculate_annihilation(
        catalogue, model, mean_cusp_j=mean_j, f_cusp=f_cusp, stripped_survival=survival, ancestor_table=table)
    pop = catalogue.population
    bins = config.get("bins", {})
    me = np.geomspace(*bins.get("mass_msun", [1e-14, 1e12, 105]))
    ve = np.geomspace(*bins.get("vmax_km_s", [1e-8, 400., 65]))
    re = np.geomspace(*bins.get("rmax_kpc", [1e-11, 300., 65]))
    mass, joint = pop.mass_function(me), pop.vmax_rmax(ve, re)
    observables_seconds = time.perf_counter()-starts
    np.savez_compressed(output/"catalogue.npz", **catalogue.as_arrays(), subhalo_j_msun2_kpc3=individual_j)
    np.savez_compressed(output/"distributions.npz", mass_edges_msun=me, vmax_edges_km_s=ve, rmax_edges_kpc=re,
                        mass_counts_with_tails=mass.counts, dN_dlnm=mass.density("ln"),
                        vmax_rmax_counts_with_tails=joint.counts, d2N_dlog10V_dlog10r=joint.density("log10"))
    summary = {"config": config, "input_sha256": inputs, "native_runtime_calls": 0,
               "population": pop.totals(), "host": catalogue.host_properties, "model": catalogue.metadata,
               "annihilation": budget.to_dict(), "prompt_cusps": cusp_summary, "cusp_counts": counts.to_dict(),
               "hierarchy": hierarchy_diagnostics,
               "timing": {"spectrum_inputs_s": input_seconds, "catalogue_s": catalogue_seconds,
                          "observables_and_cusp_sampling_s": observables_seconds},
               "units": {"mass": "Msun", "radius": "kpc", "velocity": "km/s", "volume_j": "Msun^2/kpc^3"},
               "physics_scope": "Cosmological EPS source, fitted mass loss and NFW structural response, optional prompt cusps and supplied hierarchy. Orbital dynamical-friction/merger kernels remain a separate backend.",
               "files": ["catalogue.npz", "distributions.npz", "summary.json"]}
    (output/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    return summary
