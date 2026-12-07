"""Independent analytic checks for the standalone cosmological backend."""
import numpy as np
import pytest

from subhalo_transport.cosmological import (
    CosmologicalModel, VarianceTable, evolve_log_mass, inverse_nfw_f, nfw_f,
)


def test_growth_and_variance_derivatives_match_finite_differences():
    model = CosmologicalModel()
    z = np.array([0., .4, 2., 6.])
    step = 1e-5
    numeric = (model.growth(z+step)-model.growth(z-step))/(2*step)
    np.testing.assert_allclose(model.growth_derivative(z), numeric, rtol=2e-9, atol=1e-11)
    assert model.growth(0) == 1
    mass = np.geomspace(1e-9, 1e14, 12)
    numeric_variance = (model.sigma0(mass*np.exp(step))**2-model.sigma0(mass*np.exp(-step))**2)/(2*step*mass)
    np.testing.assert_allclose(model.dvariance_dm(mass), numeric_variance, rtol=2e-8, atol=0)
    np.testing.assert_allclose(model.host_mass_m200(1e12, 0), 1e12, rtol=1e-14)
    assert np.all(np.diff(model.host_mass_m200(1e12, z)) < 0)


@pytest.mark.parametrize("exponent", [0.0, 0.07])
def test_vectorized_log_mass_solution_matches_constant_coefficient_exact_flow(exponent):
    masses = np.array([1e-6, 1e6, 1e10])
    za = np.array([[0.0], [0.5], [3.0], [7.0]])
    rate, host = 0.2, 1e12
    actual = evolve_log_mass(masses, za, 0, host_mass_msun=lambda z: host,
                             phi=lambda z: rate, zeta=lambda z: exponent,
                             rtol=1e-10, atol=1e-12)
    expected = (masses*np.exp(-rate*za) if exponent == 0 else
                masses*(1+exponent*rate*za*(masses/host)**exponent)**(-1/exponent))
    np.testing.assert_allclose(actual, expected, rtol=5e-10, atol=1e-18)
    np.testing.assert_array_equal(actual[0], masses)


def test_exact_truncation_inverse_closes_mass_at_small_and_large_concentration():
    target = np.array([0, 1e-16, 1e-8, 0.01, .3, 1., 8.])
    concentration = inverse_nfw_f(target)
    np.testing.assert_allclose(nfw_f(concentration), target, rtol=3e-12, atol=1e-28)
    assert concentration[0] == 0
    assert np.all(np.diff(concentration) > 0)
    with pytest.raises(ValueError):
        inverse_nfw_f([-1])


def test_catalogue_number_mass_profile_and_gaussian_scatter_without_native_runtime():
    result = CosmologicalModel().catalogue(1e12, dz=.25, zmax=1, N_ma=12,
                                            N_herm=3, N_hermNa=5, Nrand=80,
                                            logmamin=6, logmamax=10)
    population = result.population
    assert population.size == 4*3*12
    np.testing.assert_allclose(population.weight.sum(), result.metadata["source_total_number"], rtol=3e-15)
    np.testing.assert_allclose(4*np.pi*result.rhos_msun_kpc3*result.rs_kpc**3*nfw_f(result.ct),
                               population.mass_msun, rtol=3e-12, atol=0)
    assert np.all(population.mass_msun <= result.mvir_acc_msun)
    log_radius = np.log(result.rs_acc_kpc.reshape(4, 3, 12))
    w = population.weight.reshape(4, 3, 12)
    conditional = w/w.sum(axis=1, keepdims=True)
    mean = (conditional*log_radius).sum(axis=1, keepdims=True)
    variance = (conditional*(log_radius-mean)**2).sum(axis=1)
    np.testing.assert_allclose(variance, (.128*np.log(10))**2, rtol=1e-13, atol=1e-15)
    assert result.metadata["native_runtime_calls"] == 0
    assert result.metadata["mass_solver"]["nfev"] > 0
    assert result.host_properties["r200_kpc"] > result.host_properties["rs_kpc"] > 0
    np.testing.assert_allclose(result.rpeak_kpc, 2.163*result.rs_acc_kpc)
    fraction = population.mass_msun/result.mvir_acc_msun
    np.testing.assert_allclose(population.vmax_km_s/result.vpeak_km_s,
                               2**.4*fraction**.3/(1+fraction)**.4)
    assert "rpeak_kpc" in result.as_arrays() and "vpeak_km_s" in result.as_arrays()


def test_single_redshift_source_preserves_zero_quadrature_measure():
    result = CosmologicalModel().catalogue(1e10, redshift=6.9, dz=.1, zmax=7.,
                                            N_ma=8, N_herm=1, N_hermNa=3,
                                            logmamin=4, logmamax=8)
    assert result.source_z_acc.size == 1
    assert result.metadata["single_redshift_zero_measure"]
    assert result.metadata["source_total_number"] == 0
    assert np.all(result.population.weight == 0)
    assert result.population.totals()["bound_mass_msun"] == 0


def test_external_variance_input_uses_declared_mass_units_and_coverage(tmp_path):
    mass = np.geomspace(1, 1e6, 30)
    sigma = 10*mass**-.1
    derivative = -.2*sigma**2/mass
    path = tmp_path/"variance.npz"
    np.savez(path, log10_mass_msun=np.log10(mass), sigma_z0=sigma, dsigma2_dm_z0=derivative)
    table = VarianceTable.from_npz(path)
    model = CosmologicalModel(variance_table=table)
    np.testing.assert_allclose(model.sigma0(mass), sigma, rtol=3e-15)
    np.testing.assert_allclose(model.dvariance_dm(mass), derivative, rtol=3e-15)
    with pytest.raises(ValueError):
        model.sigma0(1e8)
