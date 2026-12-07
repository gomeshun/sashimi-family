"""Analytic gravity/Jeans checks for the independent orbital host profiles."""
import numpy as np
import pytest
from scipy.integrate import quad

from subhalo_transport.orbital_profiles import (
    G_ORBIT, KM_S_TO_KPC_GYR, PointMassHost, IsothermalHost, NFWHost,
    TruncatedNFW, nfw_mass_function, host_from_dict,
)


def test_units_and_small_radius_nfw_mass():
    assert np.isclose(KM_S_TO_KPC_GYR, 1.022712165045695, rtol=2e-15)
    assert 4.498e-6 < G_ORBIT < 4.499e-6
    x = np.geomspace(1e-12, 1e-5, 20)
    assert np.allclose(nfw_mass_function(x)/(0.5*x*x), 1, rtol=2e-5)
    assert nfw_mass_function(0) == 0


@pytest.mark.parametrize("host", [
    PointMassHost(1e12, 250),
    PointMassHost(1e12, 250, softening_kpc=3),
    IsothermalHost(200, 250),
    NFWHost(1e12, 10, 250),
    TruncatedNFW(1e9, 1, 20),
])
def test_force_potential_and_tidal_tensor_are_consistent(host):
    x = np.array([16., -6., 8.])
    r = np.linalg.norm(x)
    eps = 1e-4
    radial_derivative = (host.potential(r+eps)-host.potential(r-eps))/(2*eps)
    acceleration = host.acceleration(x)
    np.testing.assert_allclose(acceleration, -radial_derivative*x/r, rtol=2e-9)
    finite_tensor = np.column_stack([
        (host.acceleration(x+eps*np.eye(3)[i])-host.acceleration(x-eps*np.eye(3)[i]))/(2*eps)
        for i in range(3)
    ])
    np.testing.assert_allclose(host.tidal_tensor(x), finite_tensor, rtol=2e-9, atol=1e-8)
    assert np.isclose(np.trace(host.tidal_tensor(x)), -4*np.pi*G_ORBIT*host.density(r), atol=1e-10)


def test_point_mass_hill_tide_and_softened_centre():
    h = PointMassHost(1e12, 250)
    k = G_ORBIT*1e12/100**3
    np.testing.assert_allclose(h.tidal_tensor([100, 0, 0]), np.diag([2*k, -k, -k]))
    with pytest.raises(ValueError):
        h.acceleration([0, 0, 0])
    p = PointMassHost(1e12, 250, softening_kpc=3)
    np.testing.assert_allclose(p.acceleration([0, 0, 0]), 0)
    np.testing.assert_allclose(p.tidal_tensor([0, 0, 0]), -G_ORBIT*1e12/3**3*np.eye(3))


def test_nfw_jeans_independent_quadrature():
    host = NFWHost(1e12, 12, 220)
    assert np.isclose(host.mass(220), 1e12)
    for x in [1e-7, 0.001, 0.1, 1, 10, 1000, 1e7]:
        # Integrate in scaled t/x, not the logarithmic table's variable.
        integral = quad(lambda u: nfw_mass_function(x*u)/(u**3*(1+x*u)**2),
                        1, np.inf, epsabs=1e-40, epsrel=3e-10, limit=400)[0]/x**2
        exact = G_ORBIT*host._mass_scale/host.scale_radius_kpc*x*(1+x)**2*integral
        np.testing.assert_allclose(host.velocity_dispersion(x*host.scale_radius_kpc)**2,
                                   exact, rtol=8e-8)
    assert host.velocity_dispersion(0) == 0


def test_nfw_jeans_differential_equation():
    h = NFWHost(1e12, 10, 250)
    r = np.geomspace(0.01, 2500, 20)
    eps = 2e-4*r
    pressure_plus = h.density(r+eps)*h.velocity_dispersion(r+eps)**2
    pressure_minus = h.density(r-eps)*h.velocity_dispersion(r-eps)**2
    derivative = (pressure_plus-pressure_minus)/(2*eps)
    np.testing.assert_allclose(derivative, -h.density(r)*G_ORBIT*h.mass(r)/r**2, rtol=2e-6)


def test_truncated_nfw_mass_vmax_energy_and_continuous_potential():
    for c in [1e-4, 0.2, 1, 10, 100]:
        p = TruncatedNFW(1e9, 1, c)
        assert np.isclose(p.mass(c), p.mass_msun)
        assert p.mass(c*100) == p.mass(c)
        assert p.density(2*c) == 0
        assert p.rmax_kpc <= c
        eps = 1e-8
        assert np.isclose(p.potential(c*(1-eps)), p.potential(c*(1+eps)), rtol=3e-8)
        numeric_w = quad(lambda y: -4*np.pi*G_ORBIT*p.density(c*y)*p.mass(c*y)*c*y*c,
                         0, 1, epsabs=0, epsrel=2e-10)[0]
        np.testing.assert_allclose(p.potential_energy(), numeric_w, rtol=2e-8)
        numeric_r2 = quad(lambda y: 4*np.pi*p.density(c*y)*(c*y)**4*c/p.mass_msun,
                          0, 1, epsabs=0, epsrel=2e-10)[0]
        np.testing.assert_allclose(p.mean_square_radius(), numeric_r2, rtol=1e-9)
        assert p.binding_energy() > 0
        r = np.geomspace(c/1e6, c*2, 10000)
        v = p.circular_velocity(r)
        np.testing.assert_allclose(p.vmax_km_s*KM_S_TO_KPC_GYR, v.max(), rtol=4e-4)


def test_vector_shape_serialization_and_validation():
    for h in [PointMassHost(1e12, 250), IsothermalHost(220, 250), NFWHost(1e12, 10, 250)]:
        r = np.array([[1., 10.], [100., 1000.]])
        assert h.mass(r).shape == r.shape
        assert h.velocity_dispersion(r).shape == r.shape
        x = np.ones((2, 4, 3))
        assert h.acceleration(x).shape == (2, 4, 3)
        assert h.tidal_tensor(x).shape == (2, 4, 3, 3)
        rebuilt = host_from_dict(h.to_dict())
        np.testing.assert_allclose(h.mass(r), rebuilt.mass(r))
        with pytest.raises(ValueError):
            h.mass(-1)
    with pytest.raises(ValueError):
        NFWHost(1e12, -3, 200)
