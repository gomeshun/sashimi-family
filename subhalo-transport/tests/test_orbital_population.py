"""Independent provider, absorbing-boundary and hierarchy-source contracts."""
from dataclasses import dataclass, field

import numpy as np
import pytest

from subhalo_transport.orbital_population import build_orbital_kernel
from subhalo_transport.population import PopulationLayout, ResponseKernel


@dataclass
class AnalyticTrack:
    name: str = "analytic"
    initial_mass_msun: float = 100.
    max_age_gyr: float = 2.
    terminal_kind: str = "surviving"
    terminal_age_gyr: float | None = None
    initial_depth: int = 1
    source_group: str | None = None
    events: list = field(default_factory=list)
    metadata: dict = field(default_factory=lambda: {
        "physics_provider": "independent", "stationary_host": True,
        "family": "analytic_validation", "initial_position_kpc": np.array([10., 0., 0.])})

    @property
    def terminal_mass_msun(self):
        return None if self.terminal_age_gyr is None else self.initial_mass_msun * (1. - 0.1*self.terminal_age_gyr)

    def at(self, age, side="right"):
        terminal = self.terminal_age_gyr is not None and (
            age > self.terminal_age_gyr or (age == self.terminal_age_gyr and side == "right"))
        if terminal:
            status, mass = self.terminal_kind, self.terminal_mass_msun
        else:
            status, mass = "surviving", self.initial_mass_msun*(1. - 0.1*age)
        depth = self.initial_depth
        for event in self.events:
            if event["kind"] == "released" and (age > event["age_gyr"] or (
                    age == event["age_gyr"] and side == "right")):
                depth = event["depth_after"]
        return {"status": status, "depth": depth, "mass_msun": mass,
                "radius_kpc": 10. + age, "rmax_kpc": 1. + 0.1*age,
                "vmax_km_s": 5., "scale_radius_kpc": 0.5,
                "truncation_radius_kpc": 4., "j_msun2_kpc3": 200.*(1. - 0.1*age)}


def test_absorbing_age_and_continuous_source_are_analytic():
    """Exact sink causality survives a knot off the regular response grid."""
    track = AnalyticTrack(terminal_kind="merged", terminal_age_gyr=0.375)
    kernel = build_orbital_kernel([track], age_step=0.2)
    index = np.flatnonzero(kernel.ages == 0.375)
    assert len(index) == 2
    assert kernel.matrices[index[0]][0, 0] == 1.
    assert kernel.matrices[index[1]][1, 0] == 1.
    assert kernel.at(0.374999)[1, 0] == 0.
    assert kernel.at(0.375)[1, 0] == 1.
    times = np.array([0., 0.2, 0.375, 0.9, 2.])
    result = kernel.compile(times, [0., 2.]).apply([2.], [[3.]])
    expected_live = 2.*(times < .375) + 3.*np.minimum(times, .375)
    expected_merged = 2.*(times >= .375) + 3.*np.maximum(times-.375, 0.)
    np.testing.assert_allclose(result.outcome("surviving"), expected_live, atol=2e-15)
    np.testing.assert_allclose(result.outcome("merged"), expected_merged, atol=2e-15)
    np.testing.assert_allclose(result.mass("merged"), expected_merged*96.25, atol=1e-12)
    # Before removal m(a)=100-10a gives an analytic source integral.
    live_age = np.minimum(times, .375)
    expected_bound = 2.*(times < .375)*(100.-10.*times) + 3.*(100.*live_age-5.*live_age**2)
    np.testing.assert_allclose(result.mass("bound"), expected_bound, atol=1e-12)
    assert result.diagnostics()["max_number_relative_residual"] < 1e-14
    assert result.diagnostics()["max_mass_relative_residual"] < 1e-14


def test_all_sink_channels_and_histogram_tails_preserve_budget():
    tracks = [AnalyticTrack(name="alive"),
              AnalyticTrack(name="merged", terminal_kind="merged", terminal_age_gyr=.5),
              AnalyticTrack(name="disrupted", terminal_kind="disrupted", terminal_age_gyr=.7),
              AnalyticTrack(name="unresolved", terminal_kind="unresolved", terminal_age_gyr=.9)]
    kernel = build_orbital_kernel(tracks, age_step=.3)
    result = kernel.compile([0., 1., 2.]).apply([.2, .3, .4, .5])
    for name in ("mass", "mass_radius", "vmax_rmax"):
        histogram = result.histogram(name)
        np.testing.assert_allclose(histogram.sum(axis=tuple(range(1, histogram.ndim))),
                                   result.outcome("surviving"))
        histogram_mass = result.histogram(name, mass_weighted=True)
        np.testing.assert_allclose(histogram_mass.sum(axis=tuple(range(1, histogram_mass.ndim))),
                                   result.mass("bound"))
    np.testing.assert_allclose(result.moment("annihilation_j")[-1], .2*160.)
    assert result.diagnostics()["minimum_output"] >= 0
    assert result.diagnostics()["max_mass_relative_residual"] < 1e-14


def test_connected_hierarchy_releases_existing_columns_and_requires_coherent_weights():
    parent = AnalyticTrack(name="parent", terminal_kind="disrupted", terminal_age_gyr=.4,
                           source_group="shared")
    child = AnalyticTrack(name="child", initial_mass_msun=10., initial_depth=2,
                          source_group="shared", events=[{
                              "kind": "released", "age_gyr": .4, "depth_before": 2,
                              "depth_after": 1, "mass_msun": 9.6}])
    kernel = build_orbital_kernel([parent, child], age_step=.3)
    result = kernel.compile([0., .3999, .4, 1.]).apply([2., 2.])
    np.testing.assert_allclose(result.release_counts()[:, 0], [0., 0., 2., 2.])
    np.testing.assert_allclose(result.released_mass()[:, 0], [0., 0., 19.2, 19.2])
    np.testing.assert_allclose(result.outcome("surviving"), [4., 4., 2., 2.])
    # The depth-two population is moved; it is not duplicated on release.
    histogram = result.histogram("mass")
    np.testing.assert_allclose(histogram[0].sum(axis=1), [2., 2.])
    np.testing.assert_allclose(histogram[-1].sum(axis=1), [2., 0.])
    with pytest.raises(ValueError, match="equal weights"):
        kernel.compile([0., 1.]).apply([1., 2.])
    with pytest.raises(ValueError, match="equal weights"):
        kernel.compile([0., 1.], [0., 1.]).apply([1., 1.], [[2., 3.]])


def test_multilevel_release_counts_crossed_interfaces():
    child = AnalyticTrack(initial_depth=3, events=[{
        "kind": "released", "age_gyr": .5, "depth_before": 3,
        "depth_after": 1, "mass_msun": 95.}])
    result = build_orbital_kernel([child]).compile([0., .5]).apply([.7])
    np.testing.assert_allclose(result.release_counts(), [[0., 0.], [.7, .7]])
    np.testing.assert_allclose(result.released_mass(), [[0., 0.], [66.5, 66.5]])


def test_initial_absorption_is_right_continuous_and_serializable(tmp_path):
    track = AnalyticTrack(terminal_kind="disrupted", terminal_age_gyr=0.)
    kernel = build_orbital_kernel([track], max_age=4.)
    assert kernel.ages[0] == kernel.ages[1] == 0.
    assert kernel.at(0.)[2, 0] == 1.
    path = tmp_path / "independent_kernel.npz"
    kernel.save(path)
    restored = ResponseKernel.load(path)
    assert restored.metadata["physics_provider"] == "independent"
    assert restored.metadata["external_runtime_dependencies"] == []
    assert restored.metadata["cells"][0]["physics"]["initial_position_kpc"] == [10., 0., 0.]
    np.testing.assert_allclose(restored.at(4.).toarray(), kernel.at(4.).toarray())


def test_provenance_coverage_and_infall_epoch_guards():
    bad = AnalyticTrack(metadata={"physics_provider": "reference"})
    with pytest.raises(ValueError, match="physics_provider"):
        build_orbital_kernel([bad])
    with pytest.raises(ValueError, match="coverage"):
        build_orbital_kernel([AnalyticTrack()], max_age=2.01)
    moving = AnalyticTrack(metadata={"physics_provider": "independent", "stationary_host": False})
    kernel = build_orbital_kernel([moving], layout=PopulationLayout())
    assert kernel.metadata["age_translation_valid"] is False
    with pytest.raises(ValueError, match="infall-time"):
        kernel.compile([0., 1.], [0., 1.])
    # A specified, non-shifted initial cohort remains well defined.
    result = kernel.compile([0., 1.]).apply([1.])
    np.testing.assert_allclose(result.mass("bound"), [100., 90.])


def test_unreported_depth_changes_and_terminal_conflicts_are_rejected():
    track = AnalyticTrack(terminal_kind="merged", terminal_age_gyr=.3,
                          events=[{"kind": "disrupted", "age_gyr": .3}])
    with pytest.raises(ValueError, match="disagrees"):
        build_orbital_kernel([track])
    track = AnalyticTrack(initial_depth=2, events=[{
        "kind": "released", "age_gyr": .3, "depth_before": 3,
        "depth_after": 1, "mass_msun": 97.}])
    with pytest.raises(ValueError, match="depth sequence"):
        build_orbital_kernel([track])


def test_input_fingerprint_uses_configuration_and_excludes_runtime_diagnostics():
    track = AnalyticTrack()
    track.metadata["integration"] = {"method": "DOP853", "rtol": 2e-7, "atol": 1e-9,
                                     "max_step_gyr": .05, "system_wall_s": .3,
                                     "system_nfev": 100, "system_segments": 1}
    first = build_orbital_kernel([track], layout=PopulationLayout())
    track.metadata["integration"].update({"system_wall_s": 1.7, "system_nfev": 200,
                                           "system_segments": 3,
                                           "max_positive_cap_log_coordinate": 1e-9})
    repeated = build_orbital_kernel([track], layout=PopulationLayout())
    assert first.metadata["input_fingerprint_sha256"] == repeated.metadata["input_fingerprint_sha256"]
    # Complete diagnostics remain available separately as provenance.
    assert repeated.metadata["cells"][0]["physics"]["integration"]["system_wall_s"] == 1.7
    track.metadata["integration"]["rtol"] = 1e-8
    refined = build_orbital_kernel([track], layout=PopulationLayout())
    assert refined.metadata["input_fingerprint_sha256"] != repeated.metadata["input_fingerprint_sha256"]
    changed_sampling = build_orbital_kernel([track], layout=PopulationLayout(), age_step=.05)
    assert refined.metadata["input_fingerprint_sha256"] != changed_sampling.metadata["input_fingerprint_sha256"]
