import json

import numpy as np
import pytest

from subhalo_transport.observables import WeightedPopulation
from subhalo_transport.distribution_comparison import (
    compare_populations, conditional_structure, select_mass,
    truncated_nfw_peaks, weighted_cdf_distance, weighted_quantile,
)


def population(mass, weight, survival=1., radius=None, velocity=None):
    m = np.asarray(mass, dtype=float)
    return WeightedPopulation(m, m**.3 if radius is None else radius,
                              m**.2 if velocity is None else velocity,
                              weight, survival)


def compare(a, b, **kwargs):
    return compare_populations(a, b, [1., 10., 100.], [.1, 1., 10., 100.],
                               [.1, 1., 10., 100.], **kwargs)


def test_absolute_abundance_is_distinct_from_normalized_shape(tmp_path):
    ref = population([.5, 1., 10., 100., 1000.], [1., 2., 3., 4., 5.])
    mod = population(ref.mass_msun, 2*ref.weight)
    result = compare(ref, mod, resolved_mass_cuts=(0.,))
    row = result.summary["selections"][0]
    assert row["mass_histogram"]["number_ratio"] == 2.
    assert row["mass_histogram"]["l1_per_reference_surviving_number"] == 1.
    assert row["mass_histogram"]["shape_total_variation"] == 0.
    assert row["mass_histogram"]["shape_hellinger"] == 0.
    assert row["mass_exact_cdf"]["conditional_shape_ks"] == 0.
    np.testing.assert_array_equal(result.arrays["ref_mass_counts"], [1., 2., 3., 9.])
    np.testing.assert_array_equal(result.arrays["ref_cumulative_above"], [14., 12., 9.])
    assert result.arrays["ref_joint_counts"].sum() == 15.
    result.save(tmp_path)
    stored = json.loads((tmp_path/"comparison.json").read_text())
    assert stored["reference_totals"]["surviving_number"] == 15.
    with np.load(tmp_path/"comparison.npz") as data:
        assert data["model_joint_counts"].sum() == 30.


def test_final_mass_cuts_are_separate_from_infall_and_keep_input_ledger():
    ref = population([2., 20., 200.], [1., 2., 3.], survival=[1., .5, 1.])
    mod = population([.2, 2., 20.], [1., 2., 3.], survival=[1., .5, 1.])
    result = compare(ref, mod, resolved_mass_cuts=(0., 10., 1000.))
    selected = result.summary["selections"][1]
    assert selected["reference"]["represented_number"] == 6.
    assert selected["model"]["represented_number"] == 6.
    assert selected["reference"]["surviving_number"] == 4.
    assert selected["model"]["surviving_number"] == 3.
    assert selected["reference"]["bound_mass_msun"] == 620.
    empty = result.summary["selections"][2]
    assert empty["mass_histogram"]["absolute_l1_counts"] == 0.
    assert empty["mass_histogram"]["shape_total_variation"] is None
    assert empty["mass_exact_cdf"]["conditional_shape_ks"] is None
    json.dumps(result.summary, allow_nan=False)


def test_exact_weighted_cdf_detects_within_bin_changes():
    ref = population([1.1, 1.2], [2., 3.])
    mod = population([1.3, 1.4], [2., 3.])
    result = compare(ref, mod, resolved_mass_cuts=(0.,))
    row = result.summary["selections"][0]
    assert row["mass_histogram"]["absolute_l1_counts"] == 0.
    assert row["mass_exact_cdf"]["conditional_shape_ks"] == 1.
    assert row["mass_exact_cdf"]["absolute_cdf_supremum_counts"] == 5.


def test_weighted_cdf_ties_survival_and_missing_inactive_values():
    ref = population([2., 2., 10., np.nan], [1., 3., 4., 7.], [1., .5, 1., 0.],
                     radius=[1., 1., 1., np.nan], velocity=[1., 1., 1., np.nan])
    mod = population([2., 10.], [2.5, 4.])
    metrics = weighted_cdf_distance(ref, mod)
    assert metrics["absolute_cdf_supremum_counts"] == 0.
    assert metrics["conditional_shape_ks"] == 0.
    result = compare(ref, mod, resolved_mass_cuts=(0.,))
    assert result.summary["reference_totals"]["surviving_number"] == 6.5


def test_disjoint_joint_support_has_maximal_shape_distance():
    ref = population([10.], [3.], radius=[.5], velocity=[.5])
    mod = population([10.], [3.], radius=[50.], velocity=[50.])
    row = compare(ref, mod, resolved_mass_cuts=(0.,)).summary["selections"][0]
    hist = row["joint_histogram"]
    assert hist["shape_total_variation"] == 1.
    assert hist["shape_hellinger"] == 1.
    assert hist["shape_jensen_shannon_nats"] == pytest.approx(np.log(2))
    assert hist["l1_per_reference_surviving_number"] == 2.
    assert row["mass_exact_cdf"]["conditional_shape_ks"] == 0.


def test_conditional_quantiles_are_population_spread_not_row_counts():
    p = population([2., 3., 5., 30.], [1., 7., 2., 4.],
                   radius=[1., 10., 100., 8.], velocity=[2., 20., 200., 16.])
    c = conditional_structure(p, [1., 10., 100., 1000.])
    np.testing.assert_array_equal(c["number"], [10., 4., 0.])
    np.testing.assert_array_equal(c["positive_weight_rows"], [3, 1, 0])
    np.testing.assert_array_equal(c["rmax_quantiles_kpc"][0], [10., 10., 100.])
    assert c["kish_weight_concentration"][0] == pytest.approx(100/54)
    assert np.all(np.isnan(c["rmax_quantiles_kpc"][-1]))
    np.testing.assert_array_equal(weighted_quantile([1., 2., 3.], [1., 2., 1.], [0., .5, 1.]), [1., 2., 3.])


def test_physical_nfw_peak_conversion_accounts_for_truncation():
    g = 4.3e-6
    rs = np.array([2., 2., 2., 2.])
    rho = np.full(4, 3.e6)
    cutoff = np.array([0., .1, 2.1625815870646098, np.inf])
    peaks = truncated_nfw_peaks(rs, rho, cutoff, G_kpc_kms2_msun=g)
    np.testing.assert_allclose(peaks["rmax_kpc"], [0., .2, 4.3251631741292196, 4.3251631741292196])
    assert peaks["vmax_km_s"][0] == 0.
    mass_at_edge = 4*np.pi*rho[1]*rs[1]**3*(np.log1p(.1)-.1/1.1)
    assert peaks["vmax_km_s"][1] == pytest.approx(np.sqrt(g*mass_at_edge/.2))
    assert peaks["vmax_km_s"][1] < peaks["vmax_km_s"][2]
    assert peaks["vmax_km_s"][2] == peaks["vmax_km_s"][3]


def test_invalid_bins_weights_and_cuts_fail_clearly():
    p = population([2.], [1.])
    with pytest.raises(ValueError): compare_populations(p, p, [0., 1.], [1., 10.], [1., 10.])
    with pytest.raises(ValueError): compare(p, p, resolved_mass_cuts=(0., 0.))
    with pytest.raises(ValueError): select_mass(p, -1)
    with pytest.raises(ValueError): weighted_quantile([1.], [-1.])
    with pytest.raises(ValueError): truncated_nfw_peaks(1., 2., -1.)

