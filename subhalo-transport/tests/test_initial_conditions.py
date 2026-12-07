"""Independent number and mass moments for conditional-grid projection."""

import numpy as np
import pytest

from subhalo_transport.initial_conditions import ConditionalMassGrid


def test_physical_mass_projection_preserves_batched_number_mass_and_family():
    # Deliberately interleave and unsort knots to exercise the family indexing.
    knots = np.array([2.0, 100.0, 10.0, 4.0, 40.0])
    families = np.array(["a", "b", "a", "a", "b"])
    grid = ConditionalMassGrid(knots, families)
    masses = np.array([3.0, 9.0, 50.0, 70.0, 2.0, 100.0])
    query_families = np.array(["a", "a", "b", "b", "a", "b"])
    weights = np.arange(1, 37, dtype=float).reshape(2, 3, 6) / 7
    matrix = grid.projection(masses, query_families)
    np.testing.assert_allclose(np.asarray(matrix.sum(axis=0)).ravel(), 1.0, atol=0, rtol=0)
    np.testing.assert_allclose(knots @ matrix.toarray(), masses, atol=1e-14, rtol=0)
    assert np.all(matrix.data >= 0)
    assert np.all(np.diff(matrix.tocsc().indptr) <= 2)
    result = grid.project(masses, query_families, weights)
    assert result.shape == (2, 3, 5)
    np.testing.assert_allclose(result.sum(axis=-1), weights.sum(axis=-1), atol=1e-14, rtol=1e-15)
    np.testing.assert_allclose(result @ knots, weights @ masses, atol=1e-12, rtol=1e-15)
    for family in ("a", "b"):
        np.testing.assert_allclose(result[..., families == family].sum(axis=-1),
                                   weights[..., query_families == family].sum(axis=-1),
                                   atol=1e-14, rtol=1e-15)


def test_log_density_measure_uses_physical_mass_callback_and_log_jacobian():
    grid = ConditionalMassGrid([2, 4, 10, 50], ["a", "a", "a", "b"])
    lower, upper = 2.3, 9.1
    weights = grid.integrate_log_density("a", lambda mass: mass**2,
                                         lower, upper, quadrature_order=12)
    # dN = m^2 dln(m) = m dm, so M = integral m^2 dm.
    expected_number = (upper**2 - lower**2) / 2
    expected_mass = (upper**3 - lower**3) / 3
    np.testing.assert_allclose(weights.sum(), expected_number, rtol=4e-15, atol=1e-14)
    np.testing.assert_allclose(weights @ grid.initial_mass, expected_mass, rtol=4e-15, atol=1e-13)
    assert weights[3] == 0
    assert np.all(weights >= 0)


@pytest.mark.parametrize("slope", [-1.0, -0.9, 0.0, 1e-12, 0.4])
def test_power_law_number_and_mass_match_analytic_integrals(slope):
    grid = ConditionalMassGrid(np.geomspace(1e6, 1e10, 9), ["orbit_c"] * 9)
    lower, upper, number = 2.7e6, 6.3e9, 37.0
    weights = grid.power_law("orbit_c", slope=slope, number=number,
                             lower=lower, upper=upper, quadrature_order=16)
    span = np.log(upper/lower)

    def log_integral(exponent):
        return span if exponent == 0 else np.expm1(exponent*span)/exponent

    expected_mass = number * lower * log_integral(slope+1) / log_integral(slope)
    np.testing.assert_allclose(weights.sum(), number, rtol=4e-14, atol=1e-13)
    np.testing.assert_allclose(weights @ grid.initial_mass, expected_mass, rtol=4e-14, atol=1e-5)
    assert np.all(weights >= 0)


def test_projection_requires_covered_mass_and_known_physical_family():
    grid = ConditionalMassGrid([1, 3, 5], ["a", "a", "b"])
    # A single-knot family accepts the calibrated mass itself.
    np.testing.assert_array_equal(grid.project([5], ["b"]), [0, 0, 1])
    with pytest.raises(ValueError, match="outside family"):
        grid.project([4], ["a"])
    with pytest.raises(ValueError, match="Unknown conditional family"):
        grid.project([2], ["missing"])
    with pytest.raises(ValueError, match="nonnegative"):
        grid.project([2], ["a"], [-1])
    with pytest.raises(ValueError, match="calibrated mass interval"):
        grid.integrate_log_density("a", lambda mass: np.ones_like(mass), 0.5, 2)
    with pytest.raises(ValueError, match="nonnegative"):
        grid.integrate_log_density("a", lambda mass: -np.ones_like(mass))
