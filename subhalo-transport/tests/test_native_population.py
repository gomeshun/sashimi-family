"""Portable native-bank contract tests using explicitly artificial trajectories.

These fixtures test importing and population accounting. Physical accuracy is
measured separately against recorded, genuine Galacticus runs.
"""

import copy
import json

import numpy as np
import pytest

import subhalo_transport.native_population as native_population
from subhalo_transport.native_population import build_native_kernel
from subhalo_transport.population import HistogramAxis, HistogramSpec, PopulationLayout


def _row(age, bound_mass, *, initial_mass=10.0, depth=1, parent=1, radius=0.2):
    return dict(time_gyr=1.0+age, age_gyr=age, status="alive", node_index=3,
                initial_mass_msun=initial_mass, bound_mass_msun=bound_mass,
                rscale_mpc=0.001, rmax_mpc=0.002, vmax_km_s=20.0,
                radius_mpc=radius, position_mpc=[radius, 0.0, 0.0],
                velocity_km_s=[0.0, 20.0, 0.0], parent_index=parent, depth=depth)


def _case(name, node, horizon=2.0, role="training"):
    return dict(case=name,
                manifest=dict(t_initial_gyr=1.0, output_times_gyr=[1.0, 1.0+horizon],
                              initial_nodes=[], role=role),
                physics=dict(cosmology="staticUniverse",
                             global_host_evolution="prescribed constant external mass"),
                physics_fingerprint="artificial-shared-physics", nodes=[node])


def _survivor_case(name="survivor", mass=10.0, horizon=2.0, role="training"):
    rows = [_row(0.0, mass, initial_mass=mass),
            _row(horizon, mass*(1-0.2*horizon), initial_mass=mass)]
    node = dict(node_index=3, initial_mass_msun=mass, initial_scale_radius_mpc=0.001,
                initial_parent_index=1, initial_depth=1, snapshots=rows,
                trajectory=copy.deepcopy(rows), events=[], terminal_status="alive",
                right_censored_at_gyr=1.0+horizon)
    return _case(name, node, horizon, role)


def _terminal_case(kind="merged", name="terminal", mass=10.0, horizon=2.0):
    event_age = 0.625
    initial = _row(0.0, mass, initial_mass=mass)
    middle = _row(0.25, mass*(1-0.4*0.25/event_age), initial_mass=mass)
    before = _row(event_age, 0.6*mass, initial_mass=mass)
    absent = dict(time_gyr=1.0+horizon, age_gyr=horizon, status=kind,
                  node_index=3, initial_mass_msun=mass, bound_mass_msun=0.0)
    event = dict(kind=kind, time_gyr=1.0+event_age, age_gyr=event_age,
                 bound_mass_msun=0.6*mass, state_before=before,
                 snapshot_bracket_gyr=[1.25, 1.75], time_precision="artificial exact time")
    node = dict(node_index=3, initial_mass_msun=mass, initial_scale_radius_mpc=0.001,
                initial_parent_index=1, initial_depth=1,
                snapshots=[initial, middle, absent], trajectory=[initial, middle, before],
                events=[event], terminal_status=kind, right_censored_at_gyr=None)
    return _case(name, node, horizon)


def _write_bank(tmp_path, cases):
    path = tmp_path / "artificial_native_bank.json"
    path.write_text(json.dumps({"schema_version": 1, "cases": cases}), encoding="utf-8")
    return path


def test_native_event_failing_its_accepted_state_criterion_is_rejected(tmp_path):
    case = _terminal_case()
    case["nodes"][0]["events"][0]["native_criterion_satisfied"] = False
    path = _write_bank(tmp_path, [case])
    with pytest.raises(ValueError, match="fails its declared event criterion"):
        build_native_kernel(path, layout=PopulationLayout())


@pytest.mark.parametrize("kind,outcome", [
    ("merged", "merged"), ("disrupted", "disrupted"), ("resolution_cut", "unresolved"),
])
def test_native_terminal_events_preserve_exact_time_and_frozen_mass(tmp_path, kind, outcome):
    case = _terminal_case(kind)
    path = _write_bank(tmp_path, [case])
    layout = PopulationLayout()
    kernel = build_native_kernel(path, age_step=0.4, layout=layout)
    assert np.count_nonzero(kernel.ages == 0.625) == 2
    result = kernel.compile([0.625-1e-9, 0.625, 1.1, 2.0]).apply([1.0])
    np.testing.assert_array_equal(result.outcome("surviving"), [1, 0, 0, 0])
    np.testing.assert_array_equal(result.outcome(outcome), [0, 1, 1, 1])
    np.testing.assert_allclose(result.mass(outcome), [0, 6, 6, 6], atol=0, rtol=0)
    np.testing.assert_allclose(result.mass("stripped")[1:], 4, atol=0, rtol=0)
    source = kernel.compile([2.0], [0.0, 2.0], include_initial=False).apply(
        source_rates=[[2.0]])
    np.testing.assert_allclose(source.outcome("surviving"), [1.25], atol=2e-14, rtol=0)
    np.testing.assert_allclose(source.outcome(outcome), [2.75], atol=2e-14, rtol=0)
    np.testing.assert_allclose(source.mass("bound"), [10], atol=2e-14, rtol=0)
    np.testing.assert_allclose(source.mass("stripped"), [13.5], atol=2e-14, rtol=0)
    np.testing.assert_allclose(source.mass(outcome), [16.5], atol=2e-14, rtol=0)
    # An absorbing column may be extended to a later observation horizon.
    extended = build_native_kernel(path, age_step=1, layout=layout, max_age=4)
    np.testing.assert_array_equal(extended.at(4).toarray(), kernel.at(2).toarray())


def test_native_release_keeps_one_child_and_changes_depth_at_reported_time(tmp_path):
    initial = _row(0, 10, depth=2, parent=7, radius=0.02)
    before = _row(0.5, 8, depth=2, parent=7, radius=0.02)
    after = _row(0.5, 8, depth=1, parent=1, radius=0.2)
    final = _row(2, 2, depth=1, parent=1, radius=0.3)
    event = dict(kind="released", time_gyr=1.5, age_gyr=0.5,
                 bound_mass_msun=8, new_parent_index=1, state_before=before,
                 state_after=after, time_precision="artificial exact time")
    node = dict(node_index=3, initial_mass_msun=10, initial_scale_radius_mpc=0.001,
                initial_parent_index=7, initial_depth=2, snapshots=[initial, final],
                trajectory=[initial, before, after, final], events=[event],
                terminal_status="alive", right_censored_at_gyr=3.0)
    path = _write_bank(tmp_path, [_case("release", node)])
    layout = PopulationLayout(2, (HistogramSpec("radius", (
        HistogramAxis("radius_mpc", [0.05, 0.15]),)),))
    kernel = build_native_kernel(path, age_step=0.3, layout=layout)
    assert kernel.n_initial == 1
    result = kernel.compile([0.5-1e-9, 0.5, 1.1, 2.0]).apply([1.0])
    np.testing.assert_array_equal(result.outcome("surviving"), 1)
    np.testing.assert_array_equal(result.release_counts()[:, 0], [0, 1, 1, 1])
    np.testing.assert_array_equal(result.released_mass()[:, 0], [0, 8, 8, 8])
    np.testing.assert_array_equal(result.histogram("radius")[0], [[0, 0, 0], [1, 0, 0]])
    np.testing.assert_array_equal(result.histogram("radius")[1], [[0, 0, 1], [0, 0, 0]])
    np.testing.assert_allclose(result.values[:, layout.mass_slice].sum(axis=1), 10, atol=0, rtol=0)


def test_native_surviving_coverage_and_terminal_plateau_have_distinct_limits(tmp_path):
    path = _write_bank(tmp_path, [_survivor_case(horizon=1.0), _terminal_case(horizon=2.0)])
    kernel = build_native_kernel(path, age_step=0.3, layout=PopulationLayout())
    assert kernel.ages[-1] == 1.0
    assert kernel.metadata["common_right_censor_age_gyr"] == 1.0
    with pytest.raises(ValueError, match="right-censored coverage"):
        build_native_kernel(path, layout=PopulationLayout(), max_age=1.01)
    truncated = build_native_kernel(path, layout=PopulationLayout(), max_age=0.75)
    assert truncated.ages[-1] == 0.75


@pytest.mark.parametrize("corruption,match", [
    ("bracket_only", "explicit age/time"),
    ("missing_event", "status and event evidence disagree"),
    ("resurrection", "resurrects"),
    ("inconsistent_time", "Inconsistent absolute time and age"),
    ("wrong_terminal_mass", "deposited mass disagrees"),
])
def test_native_event_evidence_is_required_and_consistent(tmp_path, corruption, match):
    case = _terminal_case()
    node = case["nodes"][0]
    event = node["events"][0]
    if corruption == "bracket_only":
        event.pop("age_gyr")
        event.pop("time_gyr")
    elif corruption == "missing_event":
        node["events"] = []
    elif corruption == "resurrection":
        node["snapshots"][-1] = _row(2, 5)
    elif corruption == "inconsistent_time":
        event["time_gyr"] += 0.1
    elif corruption == "wrong_terminal_mass":
        event["bound_mass_msun"] += 1
    with pytest.raises(ValueError, match=match):
        build_native_kernel(_write_bank(tmp_path, [case]), layout=PopulationLayout())


def test_native_training_selection_and_physics_fingerprint_separation(tmp_path):
    training = _survivor_case("training", mass=10, role="training")
    heldout = _survivor_case("heldout", mass=20, role="heldout")
    control = _survivor_case("control", mass=30, role="diagnostic")
    control["physics_fingerprint"] = "artificial-control-physics"
    path = _write_bank(tmp_path, [training, heldout, control])
    default = build_native_kernel(path, layout=PopulationLayout())
    assert default.metadata["cases"] == ["training"]
    np.testing.assert_array_equal(default.initial_mass, [10])
    selected = build_native_kernel(path, cases=["heldout"], layout=PopulationLayout())
    np.testing.assert_array_equal(selected.initial_mass, [20])
    with pytest.raises(ValueError, match="different physics fingerprints"):
        build_native_kernel(path, cases=["training", "control"], layout=PopulationLayout())
    diagnostic = build_native_kernel(path, cases=["training", "control"],
                                     layout=PopulationLayout(), allow_mixed_physics=True)
    assert diagnostic.n_initial == 2
    assert diagnostic.metadata["allow_mixed_physics"] is True


def test_native_host_history_metadata_controls_age_translation(tmp_path):
    case = _survivor_case()
    case["physics"]["global_host_evolution"] = "time-dependent externally prescribed history"
    kernel = build_native_kernel(_write_bank(tmp_path, [case]), layout=PopulationLayout())
    assert kernel.metadata["age_translation_valid"] is False
    kernel.compile([0, 1]).apply([1])
    with pytest.raises(ValueError, match="Age translation is disabled"):
        kernel.compile([0, 1], [0, 1])


def test_native_default_unconditional_moments_include_radius_structure_and_speed(tmp_path):
    kernel = build_native_kernel(_write_bank(tmp_path, [_survivor_case()]), age_step=0.5)
    assert [spec.name for spec in kernel.layout.moments] == ["radius_mpc", "rmax_mpc", "vmax_km_s"]
    result = kernel.compile([0, 1, 2]).apply([4])
    for name, single_value in (("radius_mpc", 0.2), ("rmax_mpc", 0.002), ("vmax_km_s", 20)):
        np.testing.assert_allclose(result.moment(name), 4*single_value, atol=1e-14, rtol=0)
        np.testing.assert_allclose(result.moment(name, by_depth=True), 4*single_value, atol=1e-14, rtol=0)
    source = kernel.compile([2], [0, 2], include_initial=False).apply(source_rates=[[3]])
    np.testing.assert_allclose(source.moment("vmax_km_s"), [120], atol=1e-14, rtol=0)


def test_native_segment_caches_field_extraction_and_preserves_interpolation_gates(monkeypatch):
    rows = [(0, {"q": 0}), (1, {"q": np.nan}), (2, {"q": 4})]
    segment = native_population._Segment(0, 2, 1, 1, rows)
    original_scalar = native_population._scalar
    extracted = []

    def counted_scalar(row, key):
        extracted.append(key)
        return original_scalar(row, key)

    monkeypatch.setattr(native_population, "_scalar", counted_scalar)
    for age in (0.5, 1.5, 0.0, 2.0, 1.0):
        assert segment.interpolate(age, "q") == np.interp(age, [0, 2], [0, 4])
    assert extracted == ["q"] * len(rows)
    with pytest.raises(ValueError, match="no native interpolation coverage"):
        segment.interpolate(2.01, "q")
    assert extracted == ["q"] * len(rows)
    with pytest.raises(ValueError, match="lacks observable"):
        segment.interpolate(1.0, "missing")
