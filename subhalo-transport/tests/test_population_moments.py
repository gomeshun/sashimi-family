"""Unconditional moment transport with analytic source integrals."""

import numpy as np
import pytest

from subhalo_transport import MomentSpec
from subhalo_transport.population import (
    HistogramAxis, HistogramSpec, PopulationLayout, ResponseKernel,
)


def _moment_kernel():
    """Two constant-radius cells: one releases and merges, one survives."""
    histograms = (HistogramSpec("radius", (HistogramAxis("radius", [0, 2.5, 4]),)),)
    moments = (MomentSpec("radius", "radius"), MomentSpec("radius_squared", "radius", 2),
               MomentSpec("mass_radius", "radius", mass_weighted=True),
               MomentSpec("number", "radius", 0))
    layout = PopulationLayout(2, histograms, moments)
    ages = np.array([0, 0.5, 0.5, 1, 1, 2])
    frames = []
    for index, age in enumerate(ages):
        left = index+1 < len(ages) and ages[index+1] == age
        released = age > 0.5 or (age == 0.5 and not left)
        merged = age > 1 or (age == 1 and not left)
        frames.append(layout.frame(
            [10, 20], [1 if merged else 0, 0], [10-2*min(age, 1), 20-4*age],
            [1 if released else 2, 1],
            observables={"radius": [np.nan if merged else 2, 3]},
            release_counts=[[int(released)], [0]], release_mass=[[9*int(released)], [0]]))
    return ResponseKernel(ages, frames, layout, [10, 20])


def test_unconditional_moments_match_survival_depth_and_analytic_source_integrals():
    kernel = _moment_kernel()
    initial = kernel.compile([0, 0.5, 1, 2]).apply([2, 3])
    np.testing.assert_allclose(initial.moment("radius"), [13, 13, 9, 9], atol=0, rtol=0)
    np.testing.assert_allclose(initial.moment("radius_squared"), [35, 35, 27, 27], atol=0, rtol=0)
    np.testing.assert_array_equal(initial.moment("radius", by_depth=True)[-1], [9, 0])
    assert initial.moment("mass_radius")[-1] == 108
    np.testing.assert_array_equal(initial.moment("number"), initial.outcome("surviving"))

    rates = np.array([[[1, 2]], [[2, 4]]])
    source = kernel.compile([2], [0, 2], include_initial=False).apply(source_rates=rates)
    # A lives for age < 1 with radius 2, B for all ages with radius 3.
    # The second batch simply doubles the entire injected measure.
    np.testing.assert_allclose(source.moment("radius"), [[14], [28]], atol=1e-14, rtol=0)
    np.testing.assert_allclose(source.moment("radius_squared"), [[40], [80]], atol=1e-14, rtol=0)
    np.testing.assert_allclose(source.moment("radius", by_depth=True),
                               [[[13, 1]], [[26, 2]]], atol=1e-14, rtol=0)
    # Integral A: 2*integral_0^1 (10-2a) da = 18.
    # Integral B: 2*3*integral_0^2 (20-4a) da = 192.
    np.testing.assert_allclose(source.moment("mass_radius"), [[210], [420]], atol=1e-13, rtol=0)
    np.testing.assert_allclose(source.moment("mass_radius", by_depth=True),
                               [[[200.5, 9.5]], [[401, 19]]], atol=1e-13, rtol=0)
    np.testing.assert_array_equal(source.moment("number"), source.outcome("surviving"))
    # Moment blocks and histogram blocks coexist without changing stock slices.
    assert kernel.layout.outcome_slice == slice(0, 4)
    assert kernel.layout.mass_slice == slice(4, 9)
    assert kernel.layout.release_count_slice == slice(9, 10)
    assert kernel.layout.release_mass_slice == slice(10, 11)
    np.testing.assert_allclose(source.histogram("radius").sum(axis=(-1, -2)),
                               source.outcome("surviving"), atol=1e-14, rtol=0)


def test_moment_serialization_and_legacy_layout_dictionary(tmp_path):
    kernel = _moment_kernel()
    path = tmp_path / "moments.npz"
    kernel.save(path)
    restored = ResponseKernel.load(path)
    assert restored.layout.to_dict() == kernel.layout.to_dict()
    expected = kernel.compile([0, 0.5, 1, 2], [0, 2]).apply([2, 3], [[1, 2]])
    actual = restored.compile([0, 0.5, 1, 2], [0, 2]).apply([2, 3], [[1, 2]])
    np.testing.assert_array_equal(actual.values, expected.values)
    for spec in kernel.layout.moments:
        np.testing.assert_array_equal(actual.moment(spec.name), expected.moment(spec.name))
    legacy = kernel.layout.to_dict()
    legacy.pop("moments")
    old_layout = PopulationLayout.from_dict(legacy)
    assert old_layout.moments == ()
    assert old_layout.histogram_slice("radius").start == old_layout.release_mass_slice.stop
    assert old_layout.to_dict() == PopulationLayout(2, kernel.layout.histograms).to_dict()


def test_moment_observables_and_evaluated_powers_remain_finite_and_nonnegative():
    layout = PopulationLayout(moments=(MomentSpec("q2", "q", 2),))
    # An absorbed column has zero observable contribution, with no value needed.
    frame = layout.frame([10, 20], [0, 1], [10, 4], [1, 1], {"q": [2, np.nan]})
    np.testing.assert_array_equal(frame[layout.moment_slice("q2")].toarray(), [[4, 0]])
    absorbed = layout.frame([10], [1], [4], [1])
    assert absorbed[layout.moment_slice("q2")].nnz == 0
    for value in (-1.0, np.nan, np.inf):
        with pytest.raises(ValueError, match="Moment observable.*finite and nonnegative"):
            layout.frame([10], [0], [10], [1], {"q": [value]})
    with pytest.raises(ValueError, match="Evaluated moment.*finite and nonnegative"):
        layout.frame([10], [0], [10], [1], {"q": [1e308]})
    with pytest.raises(ValueError, match="powers must be finite"):
        MomentSpec("q", "q", np.inf)
    with pytest.raises(ValueError, match="Moment names must be unique"):
        PopulationLayout(moments=(MomentSpec("same", "q"), MomentSpec("same", "r")))
