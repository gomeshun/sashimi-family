"""Comparison conventions tested against native output and independent source."""
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"benchmarks"))
from orbit_sashimi_reference import (run_reference, finite_nfw_peaks,
                                     exact_nfw_truncation, common_domain_source)
from subhalo_transport.cosmological import CosmologicalModel, nfw_f


def test_exact_nfw_mass_closure_and_true_finite_peak():
    concentration = np.array([.01, .1, .77, 1., 2., 5., 30.])
    np.testing.assert_allclose(exact_nfw_truncation(nfw_f(concentration)), concentration, rtol=3e-12)
    rs = np.ones(len(concentration))
    rho = np.ones_like(rs)*1e7
    mass = 4*np.pi*rho*rs**3*nfw_f(concentration)
    G = 4.3009e-6
    velocity, radius, ct = finite_nfw_peaks(mass, rs, rho, G)
    expected_x = np.minimum(concentration, 2.1625815870646098)
    np.testing.assert_allclose(radius, expected_x, rtol=3e-12)
    np.testing.assert_allclose(velocity**2, G*4*np.pi*rho*nfw_f(expected_x)/expected_x, rtol=5e-12)


@pytest.mark.skipif(not (ROOT/"external/sashimi-c-reference/sashimi_c.py").exists(), reason="optional pinned reference snapshot")
def test_native_bridge_preserves_shared_source_and_initial_structure(tmp_path):
    config = dict(M0_msun=1e12, redshift=0., dz=.5, zmax=2., N_ma=8, N_herm=3,
                  N_hermNa=12, sigmalogc=.128, logmamin=6., logmamax=11.,
                  Na_model=3, ct_th=0., profile_change=True, M0_at_redshift=False)
    arrays, meta = run_reference(config, repeats=1, output_dir=tmp_path)
    independent = CosmologicalModel().catalogue(**config, ct_method="legacy")
    for key in ("m200_acc_msun", "mvir_acc_msun", "z_acc", "rs_acc_kpc", "rhos_acc_msun_kpc3"):
        np.testing.assert_allclose(arrays[key], getattr(independent,key), rtol=8e-13)
    np.testing.assert_allclose(arrays["weight"], independent.population.weight, rtol=2e-11, atol=1e-30)
    np.testing.assert_allclose(arrays["source_Na"], independent.source_Na, rtol=2e-11, atol=1e-30)
    np.testing.assert_allclose(arrays["mass_msun"], independent.population.mass_msun, rtol=8e-4)
    assert meta["population"]["quadrature_cells"] == 96
    assert len(meta["timing"]["samples_s"]) == 1
    assert (tmp_path/"reference_catalogue.npz").exists()
    assert np.all(arrays["rmax_physical_kpc"] <= arrays["rmax_parameter_kpc"])
    np.testing.assert_allclose(4*np.pi*arrays["rhos_msun_kpc3"]*arrays["rs_kpc"]**3*nfw_f(arrays["ct_exact"]),
                               arrays["mass_msun"], rtol=3e-13)
    full_weight, full_mask, full_meta = common_domain_source(arrays, z_min=.5)
    np.testing.assert_allclose(full_weight, arrays["weight"], rtol=3e-15)
    assert np.all(full_mask)
    selected_weight, selected_mask, selected_meta = common_domain_source(arrays, z_min=1.)
    assert np.all(selected_weight[~selected_mask] == 0.)
    assert selected_meta["actual_z_min"] == 1.
    assert selected_meta["actual_z_max"] == 2.
    assert selected_meta["number"] < full_meta["number"]


@pytest.mark.skipif(not (ROOT/"external/sashimi-c-reference/sashimi_c.py").exists(), reason="optional pinned reference snapshot")
def test_native_disruption_is_only_a_selection_of_identical_evolved_cells():
    config = dict(dz=1.,zmax=5.,N_ma=6,N_herm=1,N_hermNa=8,profile_change=False)
    zero,_ = run_reference({**config,"ct_th":0.}, repeats=1)
    legacy,_ = run_reference({**config,"ct_th":.77}, repeats=1)
    np.testing.assert_array_equal(zero["mass_msun"], legacy["mass_msun"])
    np.testing.assert_array_equal(zero["weight"], legacy["weight"])
    np.testing.assert_array_equal(legacy["survival"], zero["ct"] > .77)
    assert np.any(~legacy["survival"])
