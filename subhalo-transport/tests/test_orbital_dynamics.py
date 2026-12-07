"""Analytic dynamics and event-root checks of the independent orbital engine.

Every fixture explicitly selects the processes it tests.  These are physical
checks, not snapshots of implementation output or a Galacticus lookup table.
"""
from dataclasses import replace
import math

import numpy as np
from scipy.special import erf

from subhalo_transport.orbital import (
    OrbitPhysics, SatelliteInitial, chandrasekhar_acceleration,
    evolve_orbit, tidal_radius,
)
from subhalo_transport.orbital_profiles import (
    G_ORBIT, KM_S_TO_KPC_GYR, PointMassHost, IsothermalHost, TruncatedNFW,
)


def processes_off():
    return OrbitPhysics(
        dynamical_friction=False, tidal_stripping=False, tidal_heating=False,
        merger_radius_fraction=0, merger_radius_kpc=0,
        disruption_density_fraction=0, resolution_mass_fraction=0,
        resolution_mass_msun=0,
    )


def test_kepler_energy_and_angular_momentum_conservation():
    host = PointMassHost(1e12, 250)
    r0, v0 = 100., 0.6*math.sqrt(G_ORBIT*1e12/100)
    energy0 = 0.5*v0*v0-G_ORBIT*1e12/r0
    semimajor = -G_ORBIT*1e12/(2*energy0)
    period = 2*np.pi*math.sqrt(semimajor**3/(G_ORBIT*1e12))
    initial = SatelliteInitial("kepler", 1e6, .05, 1, (r0, 0, 0), (0, v0/KM_S_TO_KPC_GYR, 0))
    tr = evolve_orbit(host, initial, 5*period, physics=processes_off(),
                      rtol=1e-10, atol=1e-12, max_step=period/50)
    rows = tr.samples(np.linspace(0, 5*period, 101))
    energy = np.array([row["orbital_specific_energy_kpc2_gyr2"] for row in rows])
    positions = np.array([row["position_kpc"] for row in rows])
    velocity = KM_S_TO_KPC_GYR*np.array([row["velocity_km_s"] for row in rows])
    angular_momentum = np.linalg.norm(np.cross(positions, velocity), axis=1)
    assert np.max(np.abs((energy-energy0)/energy0)) < 2e-8
    assert np.max(np.abs(angular_momentum/angular_momentum[0]-1)) < 5e-9
    assert tr.terminal_kind == "surviving"
    assert all(row["mass_msun"] == initial.mass_msun for row in rows)


def test_circular_isothermal_orbit_and_time_reversal():
    host = IsothermalHost(220, 250)
    initial = SatelliteInitial("circular", 1e6, .05, 1, (100, 0, 0), (0, 220, 0))
    period = 2*np.pi*100/host.velocity_kpc_gyr
    duration = 0.73*period
    forward = evolve_orbit(host, initial, duration, physics=processes_off(),
                           rtol=2e-11, atol=1e-12, max_step=period/60)
    radii = [row["radius_kpc"] for row in forward.samples(np.linspace(0, duration, 51))]
    np.testing.assert_allclose(radii, 100, rtol=5e-10)
    end = forward.at(duration)
    reverse_initial = SatelliteInitial("reverse", 1e6, .05, 1, end["position_kpc"], -np.array(end["velocity_km_s"]))
    backward = evolve_orbit(host, reverse_initial, duration, physics=processes_off(),
                            rtol=2e-11, atol=1e-12, max_step=period/60)
    np.testing.assert_allclose(backward.at(duration)["position_kpc"], initial.position_kpc, rtol=0, atol=1e-7)
    np.testing.assert_allclose(backward.at(duration)["velocity_km_s"], -np.array(initial.velocity_km_s), rtol=0, atol=2e-7)


def test_chandrasekhar_small_speed_linear_limit_and_negative_work():
    host = IsothermalHost(220, 250)
    position = np.array([100., 0, 0])
    sigma = host.velocity_dispersion(100)
    mass, log_lambda = 1e9, 1.3
    coefficient = (4*np.pi*G_ORBIT**2*mass*host.density(100)*log_lambda
                   *4/(3*np.sqrt(np.pi))/(np.sqrt(2)*sigma)**3)
    for speed in sigma*np.array([1e-8, 1e-6, 1e-4]):
        velocity = np.array([0., speed, 0])
        acceleration = chandrasekhar_acceleration(host, position, velocity, mass, log_lambda)
        np.testing.assert_allclose(acceleration, -coefficient*velocity, rtol=4e-9, atol=0)
        assert acceleration @ velocity < 0
    np.testing.assert_array_equal(chandrasekhar_acceleration(host, position, np.zeros(3), mass), np.zeros(3))


def test_orbital_energy_loss_equals_integrated_friction_work():
    host = IsothermalHost(220, 250)
    initial = SatelliteInitial("friction", 1e10, .1, 2, (100, 0, 0), (0, 220, 0))
    physics = replace(processes_off(), dynamical_friction=True, extended_friction=False)
    tr = evolve_orbit(host, initial, 2., physics=physics, rtol=2e-10, atol=1e-12, max_step=.04)
    rows = tr.samples(np.linspace(0, 2, 81))
    energies = np.array([row["orbital_specific_energy_kpc2_gyr2"] for row in rows])
    work = np.array([row["df_specific_work_kpc2_gyr2"] for row in rows])
    assert np.all(np.diff(work) < 0)
    np.testing.assert_allclose(energies-energies[0], work, rtol=1e-7, atol=1e-7)
    assert rows[-1]["radius_kpc"] < rows[0]["radius_kpc"]


def test_slow_isothermal_inspiral_recovers_analytic_chandrasekhar_coefficient():
    host = IsothermalHost(220, 250)
    radius, vc = 100., host.velocity_kpc_gyr
    period = 2*np.pi*radius/vc
    duration = 5*period
    physics = replace(processes_off(), dynamical_friction=True, extended_friction=False)
    coefficient = float(erf(1)-2*np.exp(-1)/np.sqrt(np.pi))  # 0.427593..., usually rounded 0.428
    errors = []
    for mass_ratio in [0.005, 0.0025]:
        mass = mass_ratio*host.mass(radius)
        # Start on the slow circular-inspiral solution, including its O(m/M)
        # radial drift, to remove an unrelated epicyclic starting transient.
        vr = -G_ORBIT*mass*physics.coulomb_log*coefficient/(vc*radius)
        initial = SatelliteInitial("slow", mass, .1, 1, (radius, 0, 0), (vr/KM_S_TO_KPC_GYR, 220, 0))
        tr = evolve_orbit(host, initial, duration, physics=physics,
                          rtol=2e-9, atol=1e-11, max_step=period/50)
        final_r2 = tr.at(duration)["radius_kpc"]**2
        measured = ((radius**2-final_r2)*vc/(2*G_ORBIT*mass*physics.coulomb_log*duration))
        errors.append(abs(measured/coefficient-1))
    assert errors[0] < 2e-4
    assert errors[1] < errors[0]/3


def test_tidal_radius_point_mass_hill_limit_and_extended_mass_balance():
    host = PointMassHost(1e12, 250)
    position = np.array([100., 0, 0])
    velocity = np.array([0., math.sqrt(G_ORBIT*1e12/100), 0])
    compact = TruncatedNFW(1e6, .01, .1)
    expected_hill = 100*(1e6/(3e12))**(1/3)
    actual = tidal_radius(host, compact, position, velocity)
    np.testing.assert_allclose(actual, expected_hill, rtol=2e-15)
    extended = TruncatedNFW(1e9, 2, 30)
    rt = tidal_radius(host, extended, position, velocity)
    assert rt < extended.truncation_radius_kpc
    np.testing.assert_allclose(G_ORBIT*extended.mass(rt)/rt**3, 3*G_ORBIT*host.mass(100)/100**3, rtol=2e-12)


def test_homology_legacy_closure_heating_and_density_disruption_converges():
    host = IsothermalHost(220, 250)
    initial = SatelliteInitial("diffuse", 1e8, .5, 10, (100, 0, 0), (0, 80, 0))
    physics = replace(processes_off(), structure_model="homology", tidal_heating=True, tidal_stripping=True, disruption_density_fraction=1e-3)
    tracks = [evolve_orbit(host, initial, 2, physics=physics, rtol=tol, atol=tol*.01, max_step=step)
              for tol, step in [(1e-6, .05), (1e-10, .005)]]
    assert all(track.terminal_kind == "disrupted" for track in tracks)
    np.testing.assert_allclose(tracks[0].terminal_age_gyr, tracks[1].terminal_age_gyr, rtol=1e-6)
    tr = tracks[1]
    rows = tr.samples(np.linspace(0, tr.terminal_age_gyr*.999, 100))
    assert np.all(np.diff([row["expansion_factor"] for row in rows]) >= -1e-10)
    assert np.all(np.diff([row["heating_q_gyr2"] for row in rows]) >= -1e-12)
    left = tr.at(tr.terminal_age_gyr, side="left")
    threshold = physics.disruption_density_fraction*3*initial.mass_msun/(4*np.pi*initial.virial_radius_kpc**3)
    # Very rapid late expansion makes the residual more sensitive than the
    # event time to floating-point root precision; record that practical limit.
    np.testing.assert_allclose(left["density_criterion_msun_kpc3"], threshold, rtol=1e-5)
    assert tr.at(tr.terminal_age_gyr)["status"] == "disrupted"
    assert tr.at(tr.terminal_age_gyr, side="left")["status"] == "surviving"
    assert tr.terminal_mass_msun > 0


def test_shell_density_disruption_is_an_actual_converged_boundary():
    host = IsothermalHost(220, 250)
    # A deliberately diffuse c=2 halo and explicit density threshold exercise
    # the physical density event without an artificial mass-resolution cutoff.
    initial = SatelliteInitial("shell_density", 1e8, 5, 10, (100, 0, 0), (0, 80, 0))
    physics = replace(processes_off(), structure_model="shells", tidal_heating=True,
                      tidal_stripping=True, disruption_density_fraction=.5)
    tracks = [evolve_orbit(host, initial, 2, physics=physics, rtol=tol,
                           atol=tol*.01, max_step=step)
              for tol, step in [(1e-6, .05), (1e-10, .005)]]
    assert all(track.terminal_kind == "disrupted" for track in tracks)
    np.testing.assert_allclose(tracks[0].terminal_age_gyr, tracks[1].terminal_age_gyr, rtol=1e-7)
    tr = tracks[1]
    threshold = physics.disruption_density_fraction*3*initial.mass_msun/(4*np.pi*initial.virial_radius_kpc**3)
    left = tr.at(tr.terminal_age_gyr, side="left")
    np.testing.assert_allclose(left["density_criterion_msun_kpc3"], threshold, rtol=1e-12)
    assert abs(tr.events[-1]["event_residual"]) < 1e-12
    rows = tr.samples(np.linspace(0, tr.terminal_age_gyr, 100))
    assert np.all(np.diff([row["heating_q_gyr2"] for row in rows]) >= -1e-12)
    assert np.all(np.diff([row["mass_msun"] for row in rows]) <= 1e-4)
    assert 0 < tr.terminal_mass_msun < initial.mass_msun


def test_resolution_absorption_is_at_actual_mass_threshold():
    host = IsothermalHost(220, 250)
    initial = SatelliteInitial("strip", 1e8, 2, 20, (100, 0, 0), (0, 220, 0))
    physics = replace(processes_off(), tidal_stripping=True, resolution_mass_fraction=.8)
    tr = evolve_orbit(host, initial, 5, physics=physics, rtol=1e-9, atol=1e-11, max_step=.03)
    assert tr.terminal_kind == "unresolved"
    assert tr.terminal_age_gyr > 0
    np.testing.assert_allclose(tr.terminal_mass_msun, .8*initial.mass_msun, rtol=1e-12)
    assert abs(tr.events[-1]["event_residual"]) < 1e-12


def test_central_merger_radius_matches_analytic_radial_freefall_time():
    host = PointMassHost(1e10, 20)
    initial = SatelliteInitial("infall", 1e3, .01, .1, (10, 0, 0), (0, 0, 0))
    radius_merge = 2.
    physics = replace(processes_off(), merger_radius_kpc=radius_merge)
    tr = evolve_orbit(host, initial, 1, physics=physics, rtol=1e-10, atol=1e-12, max_step=.002)
    u = radius_merge/10
    exact = math.sqrt(10**3/(2*G_ORBIT*1e10))*(math.acos(math.sqrt(u))+math.sqrt(u*(1-u)))
    assert tr.terminal_kind == "merged"
    np.testing.assert_allclose(tr.terminal_age_gyr, exact, rtol=2e-10)
    np.testing.assert_allclose(tr.at(tr.terminal_age_gyr, side="left")["radius_kpc"], radius_merge, rtol=1e-12)
