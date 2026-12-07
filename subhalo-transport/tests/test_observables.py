"""Analytic weighted-catalogue checks independent of any evolution backend."""
import numpy as np
import pytest

from subhalo_transport.observables import WeightedPopulation, aggregate_populations


def test_number_measure_survival_and_log_histogram_keep_zero_and_tail_counts():
    p = WeightedPopulation([0, 1, 10, 100, np.nan], [0, 1, 2, 3, np.nan],
                           [0, 10, 20, 30, np.nan], [2, 3, 4, 5, 7], [1, 0.5, 1, 1, 0])
    assert p.totals() == {"represented_number": 21, "surviving_number": 12.5,
                          "removed_number": 8.5, "bound_mass_msun": 541.5}
    h = p.mass_function([1, 10, 100])
    np.testing.assert_array_equal(h.counts, [2, 1.5, 4, 5])
    np.testing.assert_array_equal(h.cumulative_below(), [2, 3.5, 7.5])
    np.testing.assert_array_equal(h.cumulative_above(), [10.5, 9, 5])
    np.testing.assert_allclose(h.density("ln")*np.log(10), [1.5, 4])
    np.testing.assert_array_equal(h.density("log10"), [1.5, 4])
    assert h.zero_counts == (2,)
    assert h.bound_mass_msun.sum() == 541.5


def test_joint_velocity_radius_distribution_retains_correlation_and_units():
    p = WeightedPopulation([1, 2, 3, 4], [0.5, 2, 0.5, 2], [5, 5, 20, 20], [1, 2, 3, 4])
    h = p.vmax_rmax([1, 10, 30], [0.1, 1, 3])
    np.testing.assert_array_equal(h.interior_counts, [[1, 2], [3, 4]])
    assert h.axis_units == ("km/s", "kpc")
    assert h.counts.sum() == 10
    assert p.moment("vmax_km_s", mass_weighted=True) == 525
    np.testing.assert_allclose(h.density("log10")*np.diff(np.log10([1, 10, 30]))[:, None]
                               *np.diff(np.log10([0.1, 1, 3]))[None, :], h.interior_counts)


def test_source_cohort_aggregation_scales_number_once_and_preserves_marks():
    a = WeightedPopulation([2, 4], [1, 2], [10, 20], [.25, .75], [1, .5],
                           marks={"profile": ["nfw", "nfw"], "cusp": [True, False]},
                           mark_units={"profile": "label", "cusp": "boolean"})
    b = WeightedPopulation([3], [1.5], [15], [1], [1],
                           marks={"profile": ["nfw"], "cusp": [True]},
                           mark_units=a.mark_units)
    # Integrated source counts 2 and 3 multiply per-injected-object responses.
    combined = aggregate_populations([a, b], [2, 3])
    assert combined.totals()["represented_number"] == 5
    assert combined.totals()["surviving_number"] == 4.25
    assert combined.moment("mass_msun") == 13
    np.testing.assert_array_equal(combined.marks["cusp"], [True, False, True])
    np.testing.assert_allclose(combined.mass_function([1, 3, 10]).counts,
                               2*a.mass_function([1, 3, 10]).counts+3*b.mass_function([1, 3, 10]).counts)


def test_population_rejects_invalid_live_properties_and_handles_empty_measure():
    with pytest.raises(ValueError, match="Active rmax_kpc"):
        WeightedPopulation([1], [np.nan], [1], [1])
    with pytest.raises(ValueError, match="Survival probabilities"):
        WeightedPopulation([1], [1], [1], [1], [1.1])
    empty = WeightedPopulation([], [], [], [])
    assert empty.totals()["surviving_number"] == 0
    assert empty.mass_function([1, 10]).counts.sum() == 0
