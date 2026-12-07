"""Independent event, population-count, and mass-ledger validation fixtures."""

import numpy as np
import pytest
from scipy import sparse

from subhalo_transport.population import (
    HistogramAxis, HistogramSpec, PopulationLayout, ResponseKernel,
)
from subhalo_transport.population_reference import direct_cohort_sum, direct_uniform_source_sum


CHANNELS = (
    "alive_direct", "alive_nested", "merged", "disrupted", "resolution_cut",
    "release_in", "release_out", "alive_mass", "stripped_mass", "merged_mass",
    "disrupted_mass", "resolution_mass",
)
COUNT_CHANNELS = (0, 1, 2, 3, 4)
MASS_CHANNELS = (7, 8, 9, 10, 11)


def population_event_fixture():
    """Three cells with distinct sharp release/merge/disruption/cut times.

    Cell A: m0=10, mass=10-4*age until merger at1.5; released at0.5.
    Cell B: m0=20, mass=20-8*age until disruption at1.
    Cell C: m0=5, mass=5-(8/3)*age until resolution censoring at0.75.

    Every exact event has left/right frames at the same age.  Counts are
    exclusive except for the separately labelled cumulative release counters.
    The unresolved mass is retained as its own reservoir.
    """
    ages = np.array([0.0, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.5, 1.5, 2.0])
    matrices = np.zeros((len(ages), len(CHANNELS), 3))
    for frame, age in enumerate(ages):
        left = frame+1 < len(ages) and ages[frame+1] == age

        def happened(event_age):
            return age > event_age or (age == event_age and not left)

        # A: stripping while alive; a classification change at release, then merger.
        released, merged = happened(0.5), happened(1.5)
        matrices[frame, 5:7, 0] = float(released)
        matrices[frame, 8, 0] = 4*min(age, 1.5)
        if merged:
            matrices[frame, 2, 0] = 1
            matrices[frame, 9, 0] = 4
        else:
            matrices[frame, 0 if released else 1, 0] = 1
            matrices[frame, 7, 0] = 10-4*age
        # B: physical disruption deposits remaining bound mass into its reservoir.
        disrupted = happened(1.0)
        matrices[frame, 8, 1] = 8*min(age, 1.0)
        if disrupted:
            matrices[frame, 3, 1] = 1
            matrices[frame, 10, 1] = 12
        else:
            matrices[frame, 0, 1] = 1
            matrices[frame, 7, 1] = 20-8*age
        # C: a numerical resolution cut keeps the untracked mass separate.
        cut = happened(0.75)
        matrices[frame, 8, 2] = (8/3)*min(age, 0.75)
        if cut:
            matrices[frame, 4, 2] = 1
            matrices[frame, 11, 2] = 3
        else:
            matrices[frame, 0, 2] = 1
            matrices[frame, 7, 2] = 5-(8/3)*age
    return ages, matrices, np.array([10.0, 20.0, 5.0])


def _responses(matrices):
    return {"channels": matrices.transpose(0, 2, 1)}


def test_fixture_column_count_and_mass_conservation():
    ages, matrices, initial_mass = population_event_fixture()
    np.testing.assert_allclose(matrices[:, COUNT_CHANNELS, :].sum(axis=1), 1.0, atol=0, rtol=0)
    np.testing.assert_allclose(matrices[:, MASS_CHANNELS, :].sum(axis=1),
                               np.broadcast_to(initial_mass, (len(ages), 3)), atol=2e-15, rtol=0)
    np.testing.assert_array_equal(matrices[:, 5, :], matrices[:, 6, :])
    assert np.all(matrices >= 0)


def test_reference_exact_events_are_right_continuous_and_not_premature():
    ages, matrices, _ = population_event_fixture()
    times = [0.5-1e-9, 0.5, 0.75-1e-9, 0.75, 1.0-1e-9, 1.0, 1.5-1e-9, 1.5]
    actual = direct_cohort_sum(times, [0.0], [[1.0, 1.0, 1.0]], ages, _responses(matrices))["channels"]
    assert actual[0, 1] == 1 and actual[0, 5] == 0
    assert actual[1, 1] == 0 and actual[1, 5] == 1
    assert actual[2, 4] == 0 and actual[3, 4] == 1
    assert actual[4, 3] == 0 and actual[5, 3] == 1
    assert actual[6, 2] == 0 and actual[7, 2] == 1
    np.testing.assert_allclose(actual[:, COUNT_CHANNELS].sum(axis=1), 3.0, atol=1e-14, rtol=0)


def test_reference_weighted_event_ledger_closed_form():
    ages, matrices, _ = population_event_fixture()
    actual = direct_cohort_sum([2.0], [0.0], [[2.0, 3.0, 4.0]], ages, _responses(matrices))["channels"][0]
    np.testing.assert_allclose(actual, [0, 0, 2, 3, 4, 2, 2, 0, 44, 8, 36, 12], atol=1e-13, rtol=0)
    assert actual[list(MASS_CHANNELS)].sum() == 100


def test_reference_continuous_source_closed_form_and_future_causality():
    ages, matrices, _ = population_event_fixture()
    actual = direct_uniform_source_sum([-0.5, 0.0, 1.0, 2.0], [0.0, 2.0],
                                       [[1.0, 2.0, 0.0]], ages, _responses(matrices))["channels"]
    np.testing.assert_array_equal(actual[:2], 0.0)
    np.testing.assert_allclose(actual[2, list(COUNT_CHANNELS)].sum(), 3.0, atol=1e-14, rtol=0)
    np.testing.assert_allclose(actual[3, :7], [3.0, 0.5, 0.5, 2.0, 0.0, 1.5, 1.5], atol=1e-14, rtol=0)
    np.testing.assert_allclose(actual[3, list(MASS_CHANNELS)], [42.5, 31.5, 2.0, 24.0, 0.0], atol=1e-13, rtol=0)


def test_reference_late_cohorts_preserve_counts_and_input_mass():
    ages, matrices, initial_mass = population_event_fixture()
    births = np.array([0.0, 0.6, 1.25, 2.25])
    weights = np.array([[0.5, 1.5, 0.2], [1.0, 0.5, 2.0], [0.7, 0.4, 1.1], [8.0, 9.0, 7.0]])
    times = np.array([0.0, 0.5, 0.75, 1.0, 1.5, 2.0])
    actual = direct_cohort_sum(times, births, weights, ages, _responses(matrices))["channels"]
    for i, time in enumerate(times):
        injected = weights[births <= time].sum(axis=0)
        np.testing.assert_allclose(actual[i, list(COUNT_CHANNELS)].sum(), injected.sum(), atol=2e-14, rtol=0)
        np.testing.assert_allclose(actual[i, list(MASS_CHANNELS)].sum(), injected@initial_mass, atol=5e-14, rtol=0)


def test_reference_source_interval_splitting_is_exact():
    ages, matrices, _ = population_event_fixture()
    times = [0.2, 0.8, 1.1, 1.7, 2.0]
    whole = direct_uniform_source_sum(times, [0.0, 2.0], [[1.0, 2.0, 3.0]], ages, _responses(matrices))["channels"]
    split = direct_uniform_source_sum(times, [0.0, 0.13, 0.6, 1.21, 2.0],
                                      [[1.0, 2.0, 3.0]]*4, ages, _responses(matrices))["channels"]
    np.testing.assert_allclose(whole, split, atol=5e-14, rtol=1e-14)


def test_reference_horizon_is_explicit_and_terminal_hold_is_optional():
    ages, matrices, _ = population_event_fixture()
    with pytest.raises(ValueError, match="calibrated horizon"):
        direct_cohort_sum([3.0], [0.0], [[1.0, 1.0, 1.0]], ages, _responses(matrices))
    held = direct_cohort_sum([3.0], [0.0], [[1.0, 1.0, 1.0]], ages, _responses(matrices),
                             out_of_range="hold_last")["channels"]
    np.testing.assert_allclose(held[0], matrices[-1].sum(axis=1), atol=0, rtol=0)


def response_kernel_fixture():
    """Map the independent event ledger into the engine's declared channels."""
    ages, raw, initial_mass = population_event_fixture()
    layout = PopulationLayout(n_depth=2)
    matrices = np.zeros((len(ages), layout.size, len(initial_mass)))
    matrices[:, 0] = raw[:, 0] + raw[:, 1]
    matrices[:, 1:4] = raw[:, 2:5]
    matrices[:, layout.mass_slice] = raw[:, 7:12]
    matrices[:, layout.release_count_slice.start] = raw[:, 5]
    # A crosses depth 2 -> 1 exactly at age .5, carrying bound mass 8.
    matrices[:, layout.release_mass_slice.start] = 8 * raw[:, 5]
    kernel = ResponseKernel(ages, [sparse.csr_matrix(x) for x in matrices],
                            layout, initial_mass,
                            metadata={"fixture": "independent sharp events"})
    return kernel, matrices


def test_kernel_exact_events_match_independent_column_reference():
    kernel, matrices = response_kernel_fixture()
    times = np.array([0.0, 0.13, 0.5-1e-10, 0.5, 0.5+1e-10,
                      0.75-1e-10, 0.75, 1.0-1e-10, 1.0, 1.31,
                      1.5-1e-10, 1.5, 2.0])
    for cell in range(kernel.n_initial):
        weight = np.eye(kernel.n_initial)[cell:cell+1]
        expected = direct_cohort_sum(times, [0.0], weight, kernel.ages,
                                     _responses(matrices))["channels"]
        actual = np.stack([kernel.at(time).toarray()[:, cell] for time in times])
        np.testing.assert_allclose(actual, expected, atol=2e-14, rtol=2e-14)
    assert kernel.at(1.5-1e-10).toarray()[0, 0] == 1
    assert kernel.at(1.5).toarray()[1, 0] == 1
    # A release changes membership and the release ledger, preserving count.
    for time in (0.5-1e-10, 0.5, 0.5+1e-10):
        assert kernel.at(time).toarray()[kernel.layout.outcome_slice, 0].sum() == 1


def test_kernel_integral_matches_independent_source_and_event_additivity():
    kernel, matrices = response_kernel_fixture()
    for lower, upper in ((0.0, 2.0), (0.17, 1.89), (0.5, 0.75),
                         (0.75, 1.0), (1.0, 1.5), (1.5, 2.0)):
        actual = kernel.integral(lower, upper).toarray()
        for cell in range(kernel.n_initial):
            # At output upper, birth in [0, upper-lower] gives this age range.
            expected = direct_uniform_source_sum(
                [upper], [0.0, upper-lower], np.eye(kernel.n_initial)[cell:cell+1],
                kernel.ages, _responses(matrices))["channels"][0]
            np.testing.assert_allclose(actual[:, cell], expected, atol=2e-14, rtol=2e-14)
    split = sum((kernel.integral(a, b) for a, b in
                 zip([0.0, 0.5, 0.75, 1.0, 1.5], [0.5, 0.75, 1.0, 1.5, 2.0])),
                sparse.csr_matrix((kernel.layout.size, kernel.n_initial)))
    np.testing.assert_allclose(split.toarray(), kernel.integral(0, 2).toarray(),
                               atol=2e-14, rtol=2e-14)
    assert kernel.integral(0.75, 0.75).nnz == 0


def test_compiled_initial_plus_source_arbitrary_batch_matches_explicit_sums():
    kernel, matrices = response_kernel_fixture()
    times = np.array([0.0, 0.3, 0.5, 0.75, 1.0, 1.5, 1.77, 2.0])
    edges = np.array([0.0, 0.2, 0.9, 1.4, 2.3])
    rng = np.random.default_rng(5073)
    initial = rng.uniform(0, 2, size=(2, 1, 3))
    rates = rng.uniform(0, 3, size=(1, 3, len(edges)-1, 3))
    actual = kernel.compile(times, edges).apply(initial, rates)
    assert actual.values.shape == (2, 3, len(times), kernel.layout.size)
    for i in range(2):
        for j in range(3):
            expected = direct_cohort_sum(times, [0], initial[i], kernel.ages,
                                         _responses(matrices))["channels"]
            expected += direct_uniform_source_sum(times, edges, rates[0, j], kernel.ages,
                                                   _responses(matrices))["channels"]
            np.testing.assert_allclose(actual.values[i, j], expected, atol=1e-13, rtol=2e-14)
    diagnostics = actual.diagnostics()
    assert diagnostics["minimum_output"] >= 0
    assert diagnostics["max_number_relative_residual"] < 5e-15
    assert diagnostics["max_mass_relative_residual"] < 5e-15
    for name in ("merged", "disrupted", "unresolved"):
        assert np.all(actual.event_increments(name) >= -1e-14)


def test_compiled_source_only_closed_form_ledger_and_late_source_coverage():
    kernel, _ = response_kernel_fixture()
    result = kernel.compile([0.0, 1.0, 2.0], [0.0, 2.0], include_initial=False).apply(
        source_rates=[[1.0, 2.0, 0.0]])
    np.testing.assert_array_equal(result.values[0], 0)
    np.testing.assert_allclose(result.values[-1, :9],
                               [3.5, 0.5, 2, 0, 42.5, 31.5, 2, 24, 0], atol=1e-14, rtol=0)
    np.testing.assert_allclose(result.release_counts()[-1], [1.5], atol=1e-14, rtol=0)
    np.testing.assert_allclose(result.released_mass()[-1], [12], atol=1e-14, rtol=0)
    np.testing.assert_allclose(result.expected_number, [0, 3, 6], atol=0, rtol=0)
    np.testing.assert_allclose(result.expected_mass, [0, 50, 100], atol=0, rtol=0)
    # Absolute output time may exceed the bank horizon when all source ages fit.
    late = kernel.compile([4.0, 5.0, 6.0], [4.0, 6.0], include_initial=False).apply(
        source_rates=[[1.0, 2.0, 0.0]])
    np.testing.assert_allclose(late.values, result.values, atol=1e-14, rtol=0)


def test_compiled_cohorts_match_independent_causal_sum_with_batches():
    kernel, matrices = response_kernel_fixture()
    births = np.array([0.0, 0.6, 1.25, 2.25])
    times = np.array([0.0, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5, 2.0])
    weights = np.array([[0.5, 1.5, 0.2], [1.0, 0.5, 2.0],
                        [0.7, 0.4, 1.1], [8.0, 9.0, 7.0]])
    batch_weights = np.stack([weights, 2.3*weights]).reshape(1, 2, 4, 3)
    actual = kernel.compile_cohorts(times, births).apply(batch_weights)
    for j in range(2):
        expected = direct_cohort_sum(times, births, batch_weights[0, j], kernel.ages,
                                     _responses(matrices))["channels"]
        np.testing.assert_allclose(actual.values[0, j], expected, atol=1e-13, rtol=2e-14)
    assert actual.diagnostics()["max_mass_relative_residual"] < 5e-15


def test_histogram_underflow_overflow_depth_and_absorption_keep_both_measures():
    axis = HistogramAxis("bound_mass_msun", [2.0, 4.0])
    layout = PopulationLayout(n_depth=2, histograms=(HistogramSpec("mass", (axis,)),))
    initial = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 7.0])
    depths = np.array([1, 2, 1, 2, 1, 1])
    frame0 = layout.frame(initial, np.zeros(6, dtype=int), initial, depths)
    statuses = np.array([0, 0, 0, 0, 0, 1])
    frame1 = layout.frame(initial, statuses, initial, depths)
    kernel = ResponseKernel([0, 1, 1, 2], [frame0, frame0, frame1, frame1], layout, initial)
    result = kernel.compile([0, 1, 2]).apply(np.ones(6))
    expected_counts = np.array([[1, 1, 1], [0, 1, 1]])
    expected_mass = np.array([[1, 3, 5], [0, 2, 4]])
    np.testing.assert_array_equal(result.histogram("mass")[1], expected_counts)
    np.testing.assert_array_equal(result.histogram("mass", mass_weighted=True)[1], expected_mass)
    np.testing.assert_allclose(result.histogram("mass").sum(axis=(-1, -2)), result.outcome("surviving"))
    np.testing.assert_allclose(result.histogram("mass", True).sum(axis=(-1, -2)), result.mass("bound"))
    assert result.outcome("merged")[1] == 1
    assert result.mass("merged")[1] == 7


def test_kernel_portable_round_trip_preserves_sharp_events(tmp_path):
    kernel, _ = response_kernel_fixture()
    path = tmp_path / "event_kernel.npz"
    kernel.save(path)
    restored = ResponseKernel.load(path)
    np.testing.assert_array_equal(restored.ages, kernel.ages)
    np.testing.assert_array_equal(restored.initial_mass, kernel.initial_mass)
    assert restored.layout.to_dict() == kernel.layout.to_dict()
    assert restored.metadata == kernel.metadata
    for actual, expected in zip(restored.matrices, kernel.matrices):
        np.testing.assert_array_equal(actual.toarray(), expected.toarray())
    actual = restored.compile([0, 0.5, 0.75, 1, 1.5, 2]).apply([2, 3, 4])
    np.testing.assert_allclose(actual.values[-1], [0, 2, 3, 4, 0, 44, 8, 36, 12, 2, 16],
                               atol=0, rtol=0)


def test_kernel_rejects_resurrection_bad_ledgers_and_bad_inputs():
    kernel, matrices = response_kernel_fixture()
    # Conservation alone can hide an invalid resurrection at the final frame.
    resurrected = matrices.copy()
    resurrected[-1, 0, 0], resurrected[-1, 1, 0] = 1, 0
    with pytest.raises(ValueError, match="cannot resurrect"):
        ResponseKernel(kernel.ages, resurrected, kernel.layout, kernel.initial_mass)
    wrong_mass = matrices.copy()
    wrong_mass[-1, kernel.layout.mass_slice.start+1, 0] += 1
    with pytest.raises(ValueError, match="mass accounting"):
        ResponseKernel(kernel.ages, wrong_mass, kernel.layout, kernel.initial_mass)
    forgotten_release_mass = matrices.copy()
    forgotten_release_mass[-1, kernel.layout.release_mass_slice.start, 0] = 7
    with pytest.raises(ValueError, match="Released mass must be cumulative"):
        ResponseKernel(kernel.ages, forgotten_release_mass, kernel.layout, kernel.initial_mass)
    with pytest.raises(ValueError, match="nonnegative"):
        kernel.compile([0, 1]).apply([1, -1, 0])
    with pytest.raises(ValueError, match="calibrated coverage"):
        kernel.at(2.01)
    with pytest.raises(ValueError, match="calibrated coverage"):
        kernel.compile([2.01])


def test_time_dependent_host_metadata_requires_infall_conditioning_for_sources():
    kernel, matrices = response_kernel_fixture()
    history_conditioned = ResponseKernel(kernel.ages, matrices, kernel.layout, kernel.initial_mass,
                                         metadata={"age_translation_valid": False})
    # An already calibrated time-zero population remains supported.
    expected = kernel.compile([0, 0.5, 1.0]).apply([1, 2, 3])
    initial = history_conditioned.compile([0, 0.5, 1.0]).apply([1, 2, 3])
    coincident = history_conditioned.compile_cohorts([0, 0.5, 1.0], [0, 0]).apply(
        [[1, 1, 1], [0, 1, 2]])
    np.testing.assert_array_equal(initial.values, expected.values)
    np.testing.assert_allclose(coincident.values, expected.values, atol=2e-14, rtol=1e-15)
    with pytest.raises(ValueError, match="Age translation is disabled"):
        history_conditioned.compile([0, 1], [0, 1])
    with pytest.raises(ValueError, match="Age translation is disabled"):
        history_conditioned.compile([0, 1], [0, 1], include_initial=False)
    with pytest.raises(ValueError, match="Age translation is disabled"):
        history_conditioned.compile_cohorts([0, 1], [0, 0.5])


def _coherent_kernel_fixture():
    kernel, matrices = response_kernel_fixture()
    coherent = ResponseKernel(kernel.ages, matrices, kernel.layout, kernel.initial_mass,
                              metadata={"group_weight_policy": "coherent", "cells": [
                                  {"group_id": "parent_child", "group_conditioned": True},
                                  {"group_id": "parent_child", "group_conditioned": True},
                                  {"group_id": "independent", "group_conditioned": False},
                              ]})
    return kernel, coherent


def test_coherent_group_initial_and_source_weights_preserve_calibrated_occupancy():
    generic, coherent = _coherent_kernel_fixture()
    times, edges = [0, 0.5, 2.0], [0, 1, 2]
    weights = np.array([[2.0, 2.0, 7.0], [0.5, 0.5, 8.0]])
    rates = np.array([[[1, 1, 3], [0, 0, 4]], [[2, 2, 9], [0.3, 0.3, 2]]])
    operator = coherent.compile(times, edges)
    expected = generic.compile(times, edges).apply(weights, rates)
    actual = operator.apply(weights, rates)
    np.testing.assert_array_equal(actual.values, expected.values)
    bad_initial = weights.copy()
    bad_initial[1, :2] = [0, 1]
    with pytest.raises(ValueError, match="initial_weights.*coherent group"):
        operator.apply(bad_initial, rates)
    bad_source = rates.copy()
    bad_source[0, 1, :2] = [0, 1]
    with pytest.raises(ValueError, match="source_rates.*coherent group"):
        operator.apply(weights, bad_source)
    source_only = coherent.compile(times, edges, include_initial=False)
    source_only.apply(source_rates=rates)
    with pytest.raises(ValueError, match="source_rates.*coherent group"):
        source_only.apply(source_rates=bad_source)
    # The generic response retains independent quadrature-cell weights.
    generic.compile(times, edges).apply(bad_initial, bad_source)


def test_coherent_group_cohort_weights_match_within_each_batch_and_birth_time():
    generic, coherent = _coherent_kernel_fixture()
    times, births = [0, 1, 2], [0, 0.75, 1.2]
    weights = np.array([[[2, 2, 8], [0.5, 0.5, 3], [0, 0, 1]],
                        [[3, 3, 2], [0.1, 0.1, 4], [1.7, 1.7, 6]]])
    operator = coherent.compile_cohorts(times, births)
    expected = generic.compile_cohorts(times, births).apply(weights)
    actual = operator.apply(weights)
    np.testing.assert_array_equal(actual.values, expected.values)
    weights[1, 1, 1] = 0.2
    with pytest.raises(ValueError, match="cohort_weights.*coherent group"):
        operator.apply(weights)

