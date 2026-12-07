"""Mass, energy and analytic scaling checks of the independent response closure."""
import numpy as np
import pytest
from scipy.integrate import quad

from subhalo_transport.orbital_profiles import TruncatedNFW, nfw_mass_function
from subhalo_transport.orbital_structure import EvolvingNFW, inverse_nfw_mass_function


def test_inverse_mass_across_retained_fraction_and_concentration():
    for c in [1e-4, 0.1, 1, 20, 1e4]:
        fractions = np.geomspace(1e-12, 1, 35)
        for fraction in fractions:
            target = fraction*nfw_mass_function(c)
            x = inverse_nfw_mass_function(target, c)
            np.testing.assert_allclose(nfw_mass_function(x), target, rtol=5e-12)
            assert 0 < x <= c


def test_lagrangian_mass_and_density_conservation():
    model = EvolvingNFW(1e9, 1, 20)
    original = model.profile(1e9, 0)
    for retained in [1, 0.1, 1e-6, 1e-12]:
        for a in [1, 2, 7]:
            p = model.profile(1e9*retained, np.log(a))
            assert np.isclose(p.mass(p.truncation_radius_kpc), 1e9*retained, rtol=1e-14)
            np.testing.assert_allclose(p.density_scale_msun_kpc3,
                                      original.density_scale_msun_kpc3/a**3, rtol=1e-12)
            r = p.truncation_radius_kpc*np.array([0.01, 0.1, 0.9])
            np.testing.assert_allclose(p.mass(r), original.mass(r/a), rtol=1e-12)
            np.testing.assert_allclose(p.density(r), original.density(r/a)/a**3, rtol=1e-12)


def test_heating_energy_balance_without_fitted_second_response():
    model = EvolvingNFW(1e9, 1, 20)
    m, log_a, qdot = 3e7, 0.6, 0.002
    p = model.profile(m, log_a)
    expansion_rate = model.log_expansion_rate(p, qdot)
    eps = 1e-5
    energy_plus = -model.profile(m, log_a+eps).binding_energy()
    energy_minus = -model.profile(m, log_a-eps).binding_energy()
    power = (energy_plus-energy_minus)/(2*eps)*expansion_rate
    np.testing.assert_allclose(power, m*p.mean_square_radius()*qdot, rtol=1e-9)
    assert model.log_expansion_rate(p, 0) == 0
    assert expansion_rate > 0


def test_homologous_observables_scaling_and_half_mass():
    model = EvolvingNFW(1e9, 1, 20)
    a = 4.0
    p1, p2 = model.profile(3e7, 0), model.profile(3e7, np.log(a))
    np.testing.assert_allclose(p2.rmax_kpc/p1.rmax_kpc, a)
    np.testing.assert_allclose(p2.vmax_km_s/p1.vmax_km_s, a**-0.5)
    np.testing.assert_allclose(model.j_factor(p2)/model.j_factor(p1), a**-3)
    np.testing.assert_allclose(p2.binding_energy()/p1.binding_energy(), 1/a)
    np.testing.assert_allclose(p2.mean_square_radius()/p1.mean_square_radius(), a*a)
    rh = model.half_mass_radius(p1)
    np.testing.assert_allclose(p1.mass(rh), 0.5*p1.mass_msun, rtol=1e-12)
    numeric_j = quad(lambda y: 4*np.pi*p1.density(y*p1.truncation_radius_kpc)**2*
                     (y*p1.truncation_radius_kpc)**2*p1.truncation_radius_kpc,
                     0, 1, epsabs=0, epsrel=1e-10)[0]
    np.testing.assert_allclose(model.j_factor(p1), numeric_j, rtol=1e-10)


def test_truncated_jeans_local_quadrature_and_shape():
    for c in [1e-4, 1, 30]:
        p = TruncatedNFW(1e9, 1, c)
        for fraction in [1e-6, 0.1, 0.6, 0.99999]:
            r = c*fraction
            numeric = quad(lambda lnr: p.density(np.exp(lnr))*p.mass(np.exp(lnr))/np.exp(lnr),
                           np.log(r), np.log(c), epsabs=0, epsrel=1e-10, limit=300)[0]
            from subhalo_transport.orbital_profiles import G_ORBIT
            numeric *= G_ORBIT/p.density(r)
            np.testing.assert_allclose(p.velocity_dispersion(r)**2, numeric, rtol=3e-6)
        assert p.velocity_dispersion(c) == 0
        assert p.velocity_dispersion(2*c) == 0
        assert p.velocity_dispersion(0) == 0
        assert p.velocity_dispersion(np.array([[0., 0.6*c], [0.1*c, c]])).shape == (2, 2)


def test_disruption_density_definition_and_input_validation():
    model = EvolvingNFW(1e9, 1, 20)
    p = model.profile(1e5, 0)
    assert p.truncation_radius_kpc < model.initial_scale_radius_kpc
    assert model.density_at_initial_scale(p) == 0
    assert model.density_at_initial_scale(p, truncated=False) > 0
    with pytest.raises(ValueError):
        model.profile(1e10, 0)
    with pytest.raises(ValueError):
        model.profile(1e9, -1)
    with pytest.raises(ValueError):
        model.log_expansion_rate(p, -1)
