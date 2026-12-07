import numpy as np
import pytest
from scipy.integrate import quad

from subhalo_transport.peaks import (
    bbks_curvature_weight, bbks_peak_density, ellipsoidal_collapse_factor,
    sample_bbks_peaks,
)


def test_ellipsoidal_lowest_root_and_no_collapse_sentinel():
    e = np.sqrt([0., .01, .1, .2599, .26, .3])
    roots = ellipsoidal_collapse_factor(e, np.zeros(e.shape))
    np.testing.assert_allclose(roots[:4]-1-.47*(5*e[:4]**2*roots[:4]**2)**.615,
                               0., atol=8e-15)
    assert roots[0] == 1.
    assert np.all(roots[:4] >= 1) and np.all(roots[:4] <= 1.23/.23)
    assert np.all(np.diff(roots[:4]) > 0)
    assert np.isnan(roots[-2:]).all()
    # A more permissive shape cutoff still recognizes the analytic loss of
    # a real positive root; it does not turn solver failure into collapse.
    assert np.isnan(ellipsoidal_collapse_factor(np.sqrt(.27), 0., shape_limit=.5))
    with pytest.raises(ValueError, match="shapes"):
        ellipsoidal_collapse_factor(.1, .2)


def test_bbks_curvature_origin_and_density_units():
    x = np.array([1e-8, 1e-5, 1e-3])
    asymptotic = 1215*np.sqrt(10/np.pi)/28672
    np.testing.assert_allclose(bbks_curvature_weight(x)/x**8, asymptotic, rtol=7e-7)
    value = bbks_peak_density(2., 3., sigma_0=1., sigma_1=.5, sigma_2=1.)
    # Rescaling length by a factor ten changes sigma_1 by 1/10 and sigma_2
    # by 1/100, keeps gamma, and changes a volume number density by 1/1000.
    rescaled = bbks_peak_density(2., 3., sigma_0=1., sigma_1=.05, sigma_2=.01)
    assert rescaled == pytest.approx(value/1000, rel=2e-14)


def test_peak_sampler_reproducibility_and_conditional_shape_moments():
    sample = sample_bbks_peaks(1., .5, 1., size=50000, seed=125,
                               n_nu=401, n_x=400)
    repeated = sample_bbks_peaks(1., .5, 1., size=50000, seed=125,
                                 n_nu=401, n_x=400)
    for name, value in sample.as_arrays().items():
        np.testing.assert_array_equal(value, repeated.as_arrays()[name])
    u = sample.p/sample.e
    density = lambda v: (1-v*v)*(3+v*v)**(-2.5)
    normalization = quad(density, -1, 1)[0]
    expected_u2 = quad(lambda v: v*v*density(v), -1, 1)[0]/normalization
    assert abs(u.mean()) < .008
    assert np.mean(u*u) == pytest.approx(expected_u2, abs=.004)
    gamma_draw = 2.5*sample.nu**2*(3+u*u)*sample.e**2
    assert gamma_draw.mean() == pytest.approx(2.5, abs=.035)
    assert gamma_draw.var() == pytest.approx(2.5, abs=.09)
    assert np.all(sample.e >= np.abs(sample.p))
    finite = np.isfinite(sample.f_ec)
    residual = (sample.f_ec[finite]-1-.47*(5*(sample.e[finite]**2
                -sample.p[finite]*np.abs(sample.p[finite]))*sample.f_ec[finite]**2)**.615)
    assert np.max(np.abs(residual)) < 1e-14


def test_uncorrelated_peak_heights_approach_half_normal_distribution():
    # gamma -> 0 separates nu and x. The continuous positive nu marginal
    # is a half normal, providing a check independent of the grid-CDF code.
    sample = sample_bbks_peaks(1., 1e-6, 1., size=60000, seed=720,
                               n_nu=1601, n_x=301)
    assert sample.nu.mean() == pytest.approx(np.sqrt(2/np.pi), abs=.012)
    assert np.mean(sample.nu**2) == pytest.approx(1., abs=.024)
    assert abs(np.corrcoef(sample.nu, sample.x)[0, 1]) < .018
    assert np.any(np.isnan(sample.f_ec))


def test_singular_or_unphysical_spectral_input_is_explicit():
    with pytest.raises(ValueError, match="correlation"):
        sample_bbks_peaks(1., 1., 1.)
    with pytest.raises(ValueError, match="moments"):
        sample_bbks_peaks(1., -1., 2.)
