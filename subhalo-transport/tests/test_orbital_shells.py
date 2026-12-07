"""Independent physical checks of the first-order heated NFW shell map."""
import math

import numpy as np
from scipy.integrate import quad

from subhalo_transport.orbital_profiles import G_ORBIT, KM_S_TO_KPC_GYR, TruncatedNFW
from subhalo_transport.orbital_shells import EnergyShellNFW


def test_unheated_shells_reduce_to_the_original_truncated_nfw():
    structure = EnergyShellNFW(1e9, 1, 20)
    for fraction in [1., .3, 1e-5]:
        mass = 1e9*fraction
        shell = structure.profile(mass, 0.)
        original = TruncatedNFW(mass, 1, structure.lagrangian_radius(mass))
        radii = np.geomspace(original.truncation_radius_kpc*1e-4, original.truncation_radius_kpc*3, 35)
        np.testing.assert_allclose(shell.mass(radii), original.mass(radii), rtol=5e-13)
        np.testing.assert_allclose(shell.density(radii), original.density(radii), rtol=5e-13)
        np.testing.assert_allclose(shell.potential(radii), original.potential(radii), rtol=5e-13)
        np.testing.assert_allclose(shell.rmax_kpc, original.rmax_kpc, rtol=5e-13)
        np.testing.assert_allclose(shell.vmax_km_s, original.vmax_km_s, rtol=5e-13)
        np.testing.assert_allclose(shell.potential_energy(), original.potential_energy(), rtol=2e-10)
        np.testing.assert_allclose(shell.velocity_dispersion(radii), original.velocity_dispersion(radii), rtol=5e-13)
        assert shell.mass(0) == 0
        assert np.isfinite(shell.potential(0))


def test_shell_energy_map_jacobian_and_enclosed_mass_conservation():
    structure = EnergyShellNFW(1e9, 1, 20)
    Q = 3*structure.outer_shell_binding_q_gyr2
    cap, _ = structure.mass_limit(Q)
    profile = structure.profile(.7*cap, Q)
    ri = np.geomspace(1e-5, .99*profile.outer_initial_radius_kpc, 31)
    rf = profile.map_radius(ri)
    initial_m = profile.initial_mass_at_radius(ri)
    initial_energy = -G_ORBIT*initial_m/(2*ri)
    final_energy = -G_ORBIT*initial_m/(2*rf)
    np.testing.assert_allclose(final_energy-initial_energy, Q*ri**2, rtol=1e-6, atol=2e-12)
    np.testing.assert_allclose(profile.mass(rf), initial_m, rtol=5e-12)
    dr = 2e-5*ri
    derivative = (profile.map_radius(ri+dr)-profile.map_radius(ri-dr))/(2*dr)
    rho_i = structure.initial_density_scale_msun_kpc3/(ri*(1+ri)**2)
    jacobian_density = rho_i*(ri/rf)**2/derivative
    np.testing.assert_allclose(profile.density(rf), jacobian_density, rtol=3e-9)
    assert np.all(np.diff(rf) > 0)
    assert np.all(rf > ri)


def test_heating_mass_cap_derivative_and_infinite_tail():
    structure = EnergyShellNFW(1e9, 1, 20)
    Qvir = structure.outer_shell_binding_q_gyr2
    assert structure.mass_limit(.9*Qvir) == (1e9, 0.)
    for ratio in [1.01, 3, 100, 1e6]:
        Q = ratio*Qvir
        mass, derivative = structure.mass_limit(Q)
        eps = 1e-5
        numeric = (math.log(structure.mass_limit(Q*(1+eps))[0])-math.log(structure.mass_limit(Q*(1-eps))[0]))/(2*Q*eps)
        np.testing.assert_allclose(derivative, numeric, rtol=1e-8)
        p = structure.profile(mass, Q)
        assert math.isinf(p.truncation_radius_kpc)
        assert p.virial_radius_kpc == structure.initial_virial_radius_kpc
        r = 1e7*p.outer_initial_radius_kpc
        np.testing.assert_allclose(p.mass(r), mass, rtol=3e-7)
        np.testing.assert_allclose(p.density(2*r)/p.density(r), 1/16, rtol=2e-6)
        np.testing.assert_allclose(p.velocity_dispersion(r)**2, G_ORBIT*mass/(5*r), rtol=2e-6)


def test_cusp_survives_and_strong_heating_has_expected_asymptotic_scaling():
    structure = EnergyShellNFW(1e9, 1, 20)
    profiles = []
    for ratio in [1e9, 4e9]:
        Q = ratio*structure.outer_shell_binding_q_gyr2
        cap, _ = structure.mass_limit(Q)
        p = structure.profile(cap, Q)
        r = 1e-7*p.outer_initial_radius_kpc
        # As r -> 0, eta -> 0: the original rho_s*r_s/r cusp remains.
        asymptote = structure.initial_density_scale_msun_kpc3*structure.initial_scale_radius_kpc/r
        np.testing.assert_allclose(p.density(r), asymptote, rtol=1e-6)
        profiles.append(p)
    p1, p2 = profiles
    np.testing.assert_allclose(p2.mass_msun/p1.mass_msun, 1/16, rtol=3e-5)
    np.testing.assert_allclose(p2.rmax_kpc/p1.rmax_kpc, 1/4, rtol=3e-5)
    np.testing.assert_allclose(p2.vmax_km_s/p1.vmax_km_s, 1/2, rtol=3e-5)
    np.testing.assert_allclose(p2.j_factor()/p1.j_factor(), 1/4, rtol=3e-5)


def test_shell_potential_force_and_tidal_tensor_match_transformed_density():
    s = EnergyShellNFW(1e9, 1, 20)
    Q = 10*s.outer_shell_binding_q_gyr2
    cap, _ = s.mass_limit(Q)
    for fraction in [.5, 1.]:
        p = s.profile(fraction*cap, Q)
        for r in [.01, .3, 3, 30]:
            dr = 2e-5*r
            gradient = (p.potential(r+dr)-p.potential(r-dr))/(2*dr)
            np.testing.assert_allclose(gradient, G_ORBIT*p.mass(r)/r**2, rtol=3e-7)
            x = r*np.array([.6, 0, .8])
            tensor = p.tidal_tensor(x)
            finite = np.column_stack([(p.acceleration(x+dr*np.eye(3)[i])-p.acceleration(x-dr*np.eye(3)[i]))/(2*dr)
                                      for i in range(3)])
            np.testing.assert_allclose(tensor, finite, rtol=3e-7, atol=1e-8)
            np.testing.assert_allclose(np.trace(tensor), -4*np.pi*G_ORBIT*p.density(r), rtol=3e-10, atol=1e-10)


def test_shell_J_and_velocity_dispersion_against_physical_radius_quadrature():
    s = EnergyShellNFW(1e9, 1, 20)
    Q = 3*s.outer_shell_binding_q_gyr2
    cap, _ = s.mass_limit(Q)
    for fraction in [.7, 1.]:
        p = s.profile(fraction*cap, Q)
        upper = 1. if math.isinf(p.truncation_radius_kpc) else p.truncation_radius_kpc/(1+p.truncation_radius_kpc)
        def j_integrand(u):
            r = u/(1-u)
            return 4*np.pi*p.density(r)**2*r*r/(1-u)**2
        numeric_j = quad(j_integrand, 0, upper, epsabs=0, epsrel=2e-9, limit=250)[0]
        np.testing.assert_allclose(p.j_factor(), numeric_j, rtol=1e-8)
        np.testing.assert_allclose(p.j_factor(order=128), p.j_factor(order=64), rtol=1e-10)
        for r in [.01, .3, 2]:
            if r >= p.truncation_radius_kpc:
                continue
            lower = r/(1+r)
            def pressure_integrand(u):
                x = u/(1-u)
                return p.density(x)*G_ORBIT*p.mass(x)/x**2/(1-u)**2
            pressure = quad(pressure_integrand, lower, upper, epsabs=0, epsrel=2e-9, limit=250)[0]
            np.testing.assert_allclose(p.velocity_dispersion(r)**2, pressure/p.density(r), rtol=2e-7)


def test_shell_vmax_and_half_mass_are_true_mapped_profile_observables():
    s = EnergyShellNFW(1e9, 1, 20)
    Q = 20*s.outer_shell_binding_q_gyr2
    cap, _ = s.mass_limit(Q)
    for fraction in [.03, .3, 1.]:
        p = s.profile(fraction*cap, Q)
        rh = p.half_mass_radius()
        np.testing.assert_allclose(p.mass(rh), .5*p.mass_msun, rtol=3e-12)
        radii = p.rmax_kpc*np.geomspace(.01, 100, 601)
        velocity = p.circular_velocity(radii)/KM_S_TO_KPC_GYR
        np.testing.assert_allclose(velocity.max(), p.vmax_km_s, rtol=6e-4)
        assert p.vmax_km_s >= p.circular_velocity(p.rmax_kpc*.9)/KM_S_TO_KPC_GYR
        assert p.vmax_km_s >= p.circular_velocity(p.rmax_kpc*1.1)/KM_S_TO_KPC_GYR
