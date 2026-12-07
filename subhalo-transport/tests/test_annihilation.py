import numpy as np
import pytest
from scipy.integrate import quad

from subhalo_transport.annihilation import (
    annihilation_budget, cusp_retention_fraction, hierarchical_subhalo_luminosity,
    nfw_j_factor, nfw_mass,
    prompt_cusp_j, prompt_cusp_population, prompt_cusps_from_peak_samples,
)


@pytest.mark.parametrize("cut", [1e-6, .2, 3., 50.])
def test_nfw_integrals_against_independent_density_quadrature(cut):
    rho, rs = 7.2, .03
    mass = quad(lambda x: 4*np.pi*rho*rs**3*x/(1+x)**2, 0, cut,
                epsabs=1e-30, epsrel=2e-12)[0]
    luminosity = quad(lambda x: 4*np.pi*rho**2*rs**3/(1+x)**4, 0, cut,
                      epsabs=1e-30, epsrel=2e-12)[0]
    assert nfw_mass(rho, rs, cut) == pytest.approx(mass, rel=3e-11)
    assert nfw_j_factor(rho, rs, cut) == pytest.approx(luminosity, rel=3e-11)


def test_cusp_shell_integral_and_explicit_core_prescription():
    amplitude, core, outer = 2e-4, 1e-5, .01
    shell = quad(lambda log_r: 4*np.pi*amplitude**2,
                 np.log(core), np.log(outer))[0]
    assert prompt_cusp_j(amplitude, core, outer, core_constant=0.) == pytest.approx(shell)
    assert prompt_cusp_j(amplitude, core, outer)-shell == pytest.approx(4*np.pi*amplitude**2*.531)
    with pytest.raises(ValueError, match="r_cusp"):
        prompt_cusp_j(amplitude, outer, core)


def test_peak_formation_retains_collapse_condition_and_physical_units():
    # Dimensionless reference units keep this an algebraic test independent of
    # any upstream peak sample, cosmology, particle model, or native luminosity.
    result = prompt_cusps_from_peak_samples(
        [2., 2., 2.], [4., .1, 4.], [0., 0., 1.], [0., 0., 0.], [1., 1., np.nan],
        sigma_0=1., sigma_2=2., mean_dark_matter_density=.01,
        phase_space_density_max=1e12, gravitational_constant=1.)
    np.testing.assert_array_equal(result.collapsed, [True, False, False])
    assert result.collapse_fraction == pytest.approx(1/3)
    a = (1.686/4.)**(1/.901)
    assert result.collapse_scale_factor[0] == pytest.approx(a)
    assert result.curvature_scale[0] == pytest.approx(1.)
    assert result.amplitude[0] == pytest.approx(24*.01*a**-1.5)
    assert result.outer_radius[0] == pytest.approx(.11*a)
    assert result.mean_j == result.j[0]
    early = prompt_cusps_from_peak_samples(
        [2.], [4.], [0.], [0.], [1.], sigma_0=1., sigma_2=2.,
        mean_dark_matter_density=.01, phase_space_density_max=1e12,
        gravitational_constant=1., redshift=100.)
    assert early.collapse_fraction == 0. and early.mean_j == 0.


def test_cusp_retention_is_integrated_cored_number_profile():
    rs0, ct, rsa, ca = .7, .3, 1., 12.
    expected = rs0**3*quad(lambda x: x*x/(1+x*x)**1.5, 0, ct)[0]
    expected /= rsa**3*quad(lambda x: x*x/(1+x*x)**1.5, 0, ca)[0]
    assert cusp_retention_fraction(rs0, ct, rsa, ca) == pytest.approx(expected, rel=1e-12)


def test_cusp_occupation_and_released_cusps_have_separate_count_ledgers():
    weights = np.array([2., 3.])
    base = prompt_cusp_population(weights, 4., f_cusp=.5)
    assert base.dressed_count == 2.5 and base.naked_count == 0.
    # Inputs are lower-level counts, already including their occupation.
    dressed, naked, keep = np.array([5., 7.]), np.array([1., 2.]), np.array([.2, .6])
    result = prompt_cusp_population(weights, 4., f_cusp=.5, stripped_survival=.3,
                                    inherited_dressed=dressed, inherited_naked=naked, retention=keep)
    before = .5*weights.sum()+np.sum(weights*(dressed+naked))
    after = result.dressed_count+result.naked_count+result.suppressed_stripped_count
    assert after == pytest.approx(before)
    assert result.dressed_j+result.naked_j == pytest.approx(4*(after-result.suppressed_stripped_count))


def test_host_cross_term_budget_and_additive_cusp_boost():
    result = annihilation_budget(10., [2., 3.], [4., 5.], .2,
                                 cusp_mean_j=.5, cusp_counts_dressed=6., cusp_counts_naked=8.)
    assert result.host_smooth_j == pytest.approx(6.4)
    assert result.host_subhalo_cross_j == pytest.approx(3.2)
    assert result.Bsh == pytest.approx(2.3)
    assert result.luminosity_ratio == pytest.approx(1-.2**2+2.3+.3+.4)


def test_hierarchy_preserves_no_stripping_limit_and_retained_mass_luminosity():
    unchanged = hierarchical_subhalo_luminosity(7., 100., 7., 100., 1., .2, 3.)
    assert unchanged.subhalo_fraction_now == pytest.approx(.2)
    assert unchanged.subhalo_boost_now == pytest.approx(3.)
    assert unchanged.effective_j == pytest.approx((1-.2**2+3)*7)
    assert unchanged.stripped_nested_mass == 0.
    stripped = hierarchical_subhalo_luminosity(2., 40., 7., 100., .1, .2, 3.)
    assert stripped.retained_nested_mass+stripped.stripped_nested_mass == pytest.approx(20.)
    assert stripped.nested_j == pytest.approx(.1*3*7)
    assert stripped.subhalo_fraction_now*40 == pytest.approx(stripped.retained_nested_mass)


def test_hierarchy_invalid_mass_fraction_is_diagnosed_without_clipping():
    with pytest.raises(ValueError, match="Retained nested mass"):
        hierarchical_subhalo_luminosity(1., 1., 1., 3., 1., .5, 0.)
    raw = hierarchical_subhalo_luminosity(1., 1., 1., 3., 1., .5, 0., strict=False)
    assert raw.subhalo_fraction_now == 1.5
    assert raw.effective_j == pytest.approx(1-1.5**2)
    assert raw.diagnostics()["subhalo_fraction_above_one_count"] == 1
