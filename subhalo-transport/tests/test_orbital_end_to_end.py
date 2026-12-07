"""Independent physical tracks through population sources and hierarchy sinks."""
import numpy as np
import pytest
from scipy.integrate import quad

from subhalo_transport.orbital import OrbitPhysics, SatelliteInitial, evolve_hierarchy, evolve_orbit
from subhalo_transport.orbital_population import build_orbital_kernel
from subhalo_transport.orbital_profiles import IsothermalHost, TruncatedNFW
from subhalo_transport.population import ResponseKernel


def infall(name="infall", mass=1e8):
    return SatelliteInitial(name=name, mass_msun=mass, scale_radius_kpc=.5,
                            virial_radius_kpc=12., position_kpc=[100., 0., 0.],
                            velocity_km_s=[-40., 120., 0.], family="validation")


def test_physical_response_continuous_accretion_serialization_and_all_observables(tmp_path):
    host = IsothermalHost(200., 200.)
    primary = evolve_orbit(host, infall(), .1, physics=OrbitPhysics(), max_step=.01)
    central = SatelliteInitial(name="central", mass_msun=1e7, scale_radius_kpc=.05,
                               virial_radius_kpc=3., position_kpc=[1., 0., 0.],
                               velocity_km_s=[0., 70., 0.], family="validation")
    merged = evolve_orbit(host, central, .1, physics=OrbitPhysics(), max_step=.01)
    assert primary.terminal_kind == "surviving"
    assert merged.terminal_kind == "merged"
    assert merged.terminal_age_gyr == 0.
    kernel = build_orbital_kernel([primary, merged], age_step=.025, max_age=.1)
    path = tmp_path / "orbital_response.npz"
    kernel.save(path)
    restored = ResponseKernel.load(path)
    result = restored.compile([0., .05, .1], [0., .1]).apply([.7, .3], [[.4, .1]])
    np.testing.assert_allclose(result.outcome("surviving"), [.7, .72, .74], atol=1e-12)
    np.testing.assert_allclose(result.outcome("merged"), [.3, .305, .31], atol=1e-12)
    assert result.diagnostics()["max_number_relative_residual"] < 2e-12
    assert result.diagnostics()["max_mass_relative_residual"] < 2e-12
    for name in ("mass", "mass_radius", "vmax_rmax"):
        histogram = result.histogram(name)
        np.testing.assert_allclose(histogram.sum(axis=tuple(range(1, histogram.ndim))),
                                   result.outcome("surviving"), atol=1e-12)
    assert np.all(result.moment("annihilation_j") > 0)
    assert restored.metadata["physics_provider"] == "independent"
    assert restored.metadata["external_runtime_dependencies"] == []


def test_physical_j_is_density_squared_and_population_moment():
    host = IsothermalHost(200., 200.)
    # This identity checks the explicitly selected NFW homology closure.
    # The default shell-energy response has its own deformed density profile.
    track = evolve_orbit(host, infall(), .1,
                         physics=OrbitPhysics(structure_model="homology"), max_step=.01)
    state = track.at(.1)
    profile = TruncatedNFW(state["mass_msun"], state["scale_radius_kpc"],
                           state["truncation_radius_kpc"])
    integral = quad(lambda radius: 4.*np.pi*radius**2*profile.density(radius)**2,
                    0., profile.truncation_radius_kpc, epsabs=0., epsrel=1e-9)[0]
    np.testing.assert_allclose(state["j_msun2_kpc3"], integral, rtol=2e-9)
    np.testing.assert_allclose(state["rmax_kpc"], profile.rmax_kpc, rtol=2e-12)
    np.testing.assert_allclose(state["vmax_km_s"], profile.vmax_km_s, rtol=2e-12)
    result = build_orbital_kernel([track], age_step=.025).compile([0., .1]).apply([.4])
    np.testing.assert_allclose(result.moment("annihilation_j")[-1], .4*integral, rtol=2e-9)


def test_parent_absorption_promotes_child_with_coordinates_and_history():
    host = IsothermalHost(200., 200.)
    parent = SatelliteInitial(name="parent", mass_msun=1e8, scale_radius_kpc=.3,
                              virial_radius_kpc=10., position_kpc=[1., 0., 0.],
                              velocity_km_s=[0., 50., 0.], family="parent")
    child = SatelliteInitial(name="child", mass_msun=1e5, scale_radius_kpc=.02,
                             virial_radius_kpc=1., position_kpc=[3., 0., 0.],
                             velocity_km_s=[0., 20., 0.], family="child")
    physics = OrbitPhysics(dynamical_friction=False, tidal_stripping=False,
                           tidal_heating=False, disruption_density_fraction=0.,
                           resolution_mass_fraction=0.)
    tracks = evolve_hierarchy(host, [parent, child], [None, 0], .02,
                              physics=physics, max_step=.001)
    parent_track, child_track = tracks
    assert parent_track.terminal_kind == "merged"
    assert parent_track.terminal_age_gyr == 0.
    before = child_track.at(0., side="left")
    after = child_track.at(0., side="right")
    assert before["depth"] == 2
    assert after["depth"] == 1
    np.testing.assert_allclose(before["position_kpc"], [3., 0., 0.], atol=1e-12)
    np.testing.assert_allclose(after["position_kpc"], [4., 0., 0.], atol=1e-12)
    np.testing.assert_allclose(after["velocity_km_s"], [0., 70., 0.], atol=1e-12)
    assert before["mass_msun"] == after["mass_msun"] == 1e5
    release = [event for event in child_track.events if event["kind"] == "released"]
    assert len(release) == 1
    assert release[0]["age_gyr"] == 0.
    kernel = build_orbital_kernel(tracks, age_step=.005)
    result = kernel.compile([0., .01, .02]).apply([.6, .6])
    np.testing.assert_allclose(result.outcome("merged"), [.6, .6, .6], atol=1e-12)
    np.testing.assert_allclose(result.release_counts()[:, 0], [.6, .6, .6], atol=1e-12)
    assert result.diagnostics()["max_number_relative_residual"] < 2e-12
    assert result.diagnostics()["max_mass_relative_residual"] < 2e-12
    with pytest.raises(ValueError, match="equal weights"):
        kernel.compile([0., .02]).apply([1., 2.])


def test_shell_response_j_matches_evolved_density_integral():
    from subhalo_transport.orbital_shells import EnergyShellNFW

    host = IsothermalHost(200., 200.)
    initial = infall()
    track = evolve_orbit(host, initial, .1, physics=OrbitPhysics(), max_step=.01)
    age = .1 if track.terminal_age_gyr is None else track.terminal_age_gyr
    state = track.at(age, side="left")
    structure = EnergyShellNFW(initial.mass_msun, initial.scale_radius_kpc,
                                initial.virial_radius_kpc)
    profile = structure.profile(state["mass_msun"], state["heating_q_gyr2"])
    # A compact coordinate covers both a finite stripping radius and the
    # infinite outer radius of a marginally bound heated shell.
    scale = initial.scale_radius_kpc
    outer = profile.truncation_radius_kpc
    upper = 1. if np.isinf(outer) else outer/(scale+outer)

    def integrand(u):
        radius = scale*u/(1.-u)
        jacobian = scale/(1.-u)**2
        return 4.*np.pi*radius**2*profile.density(radius)**2*jacobian

    integral = quad(integrand, 0., upper, epsabs=0., epsrel=2e-7, limit=200)[0]
    np.testing.assert_allclose(state["j_msun2_kpc3"], integral, rtol=3e-6)
