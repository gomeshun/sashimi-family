"""A genuinely integrated positive-time parent merger releases its child."""
import numpy as np

from subhalo_transport.orbital import OrbitPhysics, SatelliteInitial, evolve_hierarchy
from subhalo_transport.orbital_population import build_orbital_kernel
from subhalo_transport.orbital_profiles import G_ORBIT, KM_S_TO_KPC_GYR, IsothermalHost, TruncatedNFW


def test_integrated_parent_merger_release_preserves_synchronous_coordinates_and_population():
    host = IsothermalHost(200., 200.)
    profile = TruncatedNFW(5e10, .3, 12.)
    child_speed = float(np.sqrt(G_ORBIT*profile.mass(1.5)/1.5)/KM_S_TO_KPC_GYR)
    parent = SatelliteInitial("parent", 5e10, .3, 12., (20., 0., 0.), (0., 100., 0.))
    child = SatelliteInitial("child", 1e7, .005, .5, (1.5, 0., 0.), (0., child_speed, 0.))
    tracks = evolve_hierarchy(host, [parent, child], [None, 0], .24,
                              physics=OrbitPhysics(), rtol=1e-6, max_step=.03)
    parent_track, child_track = tracks
    assert parent_track.terminal_kind == "merged"
    assert child_track.terminal_kind == "surviving"
    release = [event for event in child_track.events if event["kind"] == "released"]
    assert len(release) == 1
    event = release[0]
    age = event["age_gyr"]
    assert 0.1 < age < .24
    assert age == parent_track.terminal_age_gyr
    assert event["reason"] == "parent_merged"
    before, after = child_track.at(age, side="left"), child_track.at(age, side="right")
    parent_at_release = parent_track.at(age, side="left")
    assert before["depth"] == 2 and after["depth"] == 1
    np.testing.assert_allclose(after["position_kpc"],
                               np.array(before["position_kpc"])+parent_at_release["position_kpc"],
                               rtol=0., atol=2e-12)
    np.testing.assert_allclose(after["velocity_km_s"],
                               np.array(before["velocity_km_s"])+parent_at_release["velocity_km_s"],
                               rtol=0., atol=2e-11)
    assert before["mass_msun"] == after["mass_msun"]
    assert before["heating_q_gyr2"] == after["heating_q_gyr2"]
    assert before["j_msun2_kpc3"] == after["j_msun2_kpc3"]
    assert after["mass_msun"] > 1e6
    assert after["heating_q_gyr2"] > 0
    kernel = build_orbital_kernel(tracks, age_step=.04)
    times = np.array([0., .1, age, .24])
    result = kernel.compile(times, [0., .24]).apply([.4, .4], [[.2, .2]])
    # Each complete infalling group provides one parent and one child.
    expected_released = .4*(times >= age) + .2*np.maximum(times-age, 0.)
    np.testing.assert_allclose(result.release_counts()[:, 0], expected_released, atol=2e-13)
    np.testing.assert_allclose(result.outcome("merged"), expected_released, atol=2e-13)
    np.testing.assert_allclose(result.outcome("surviving")+result.outcome("merged"),
                               .8+.4*times, atol=2e-13)
    assert result.diagnostics()["max_number_relative_residual"] < 2e-12
    assert result.diagnostics()["max_mass_relative_residual"] < 2e-12
