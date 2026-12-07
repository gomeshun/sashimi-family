"""Conservation, physical-domain and exactness checks for transport interpolation."""
import numpy as np
import pytest

from subhalo_transport.orbital_profiles import G_ORBIT, KM_S_TO_KPC_GYR
from subhalo_transport.response_interpolation import moment_barycenter, transport_barycenter

G = G_ORBIT/KM_S_TO_KPC_GYR**2


def _responses(source, eta, status, fraction, mass_fraction, counts=None):
    source = np.asarray(source, dtype=int)
    eta, fraction, mass_fraction = [np.asarray(x, dtype=float) for x in (eta, fraction, mass_fraction)]
    status = np.asarray(status, dtype=int)
    mass0 = 1e7*(source+1)
    radius0 = .5*(source+1)**(1/3)
    vmax0 = np.sqrt(.5*G*mass0/radius0)
    counts = np.ones(len(source)) if counts is None else np.asarray(counts)
    n = len(source)
    return {"source_index": source, "bank_index": np.arange(n),
            "response_fraction": fraction, "weight": counts*fraction,
            "survival": (status == 0).astype(float), "status_code": status,
            "mass_msun": mass0*mass_fraction,
            "vmax_km_s": vmax0*mass_fraction**.3,
            "rmax_kpc": radius0*mass_fraction**.4,
            "radius_kpc": 40.+5*np.arange(n),
            "radial_velocity_km_s": -10.+3*np.arange(n),
            "mvir_acc_msun": mass0, "rmax_acc_kpc": radius0, "vmax_acc_km_s": vmax0,
            "z_acc": .4+.1*source, "concentration_acc": 8.+source,
            "mass_ratio_acc": mass0/1e12, "eta": eta, "q_gyr2": .1+.2*np.arange(n),
            "family": np.array([f"cohort_{i}" for i in source])}


def test_positive_barycenter_preserves_source_counts_and_terminal_probabilities():
    x = _responses([0, 0, 0, 0, 0, 1, 1, 1, 2, 2],
                   [.2, .2, .2, .2, .8, .5, .5, .5, .5, .5],
                   [0, 0, 2, 2, 0, 1, 3, 3, 0, 0],
                   [.1, .2, .15, .15, .4, .25, .25, .5, .4, .6],
                   [.1, .4, .01, .02, .8, .5, .001, .004, .2, .3],
                   [7., 7., 7., 7., 7., 3., 3., 3., 0., 0.])
    y = transport_barycenter(x)
    assert set(y) == set(x)
    assert len(y["weight"]) == 6 < len(x["weight"])
    assert np.all(y["response_fraction"] > 0)
    assert np.all(y["weight"] >= 0)
    assert np.all(y["bank_index"] == -1)
    np.testing.assert_array_equal(y["survival"], y["status_code"] == 0)
    for field in ("response_fraction", "weight"):
        for keys in (("source_index",), ("source_index", "status_code"), ("source_index", "eta", "status_code")):
            before, after = {}, {}
            for data, grouped in ((x, before), (y, after)):
                for i, value in enumerate(data[field]):
                    group = tuple(data[key][i] for key in keys)
                    grouped[group] = grouped.get(group, 0.)+value
            assert before.keys() == after.keys()
            for group in before:
                assert after[group] == pytest.approx(before[group], rel=2e-15)
    for field in ("mass_msun", "vmax_km_s", "rmax_kpc", "radius_kpc"):
        assert np.all(y[field] > 0)
    # A physical circular-speed peak must enclose at most the retained mass.
    # Geometric interpolation preserves this multiplicative inequality.
    before_peak = x["vmax_km_s"]**2*x["rmax_kpc"]/(G*x["mass_msun"])
    after_peak = y["vmax_km_s"]**2*y["rmax_kpc"]/(G*y["mass_msun"])
    np.testing.assert_allclose(before_peak, .5, rtol=2e-15)
    np.testing.assert_allclose(after_peak, .5, rtol=4e-15)
    # Linear bound-mass moments change; this diagnostic promises count and
    # outcome conservation, and the change follows the geometric mean.
    before_mass = np.dot(x["weight"]*x["survival"], x["mass_msun"])
    after_mass = np.dot(y["weight"]*y["survival"], y["mass_msun"])
    assert after_mass < before_mass
    zero_source = y["source_index"] == 2
    assert y["response_fraction"][zero_source].sum() == pytest.approx(1.)
    assert y["weight"][zero_source].sum() == 0.


@pytest.mark.parametrize("interpolate", [transport_barycenter, moment_barycenter])
def test_exact_node_and_each_discrete_orbit_are_preserved(interpolate):
    x = _responses([0, 0, 0], [.1, .5, .9], [0, 0, 2], [.2, .6, .2], [.4, .7, .02], [5., 5., 5.])
    y = interpolate(x)
    for key in x:
        if key == "bank_index":
            np.testing.assert_array_equal(y[key], -np.ones(3, dtype=int))
        else:
            np.testing.assert_array_equal(y[key], x[key], err_msg=key)


def test_loglinear_response_is_interpolated_exactly_and_linear_marks_remain_linear():
    # Coordinates -1,+1 with weights 1/4,3/4 correspond to the interior
    # coordinate +1/2. Every log observable is an affine function of it.
    node = np.array([-1., 1.])
    x = _responses([0, 0], [.5, .5], [0, 0], [.25, .75], np.exp(-1+.3*node), [2., 2.])
    x["vmax_km_s"] = x["vmax_acc_km_s"]*.8*np.exp(.1*node)
    x["rmax_kpc"] = x["rmax_acc_kpc"]*.5*np.exp(.2*node)
    x["radius_kpc"] = 100*np.exp(.4*node)
    x["radial_velocity_km_s"] = -20+10*node
    x["q_gyr2"] = 1+.2*node
    y = transport_barycenter(x)
    assert len(y["weight"]) == 1
    midpoint = .5
    expected = {"mass_msun": x["mvir_acc_msun"][0]*np.exp(-1+.3*midpoint),
                "vmax_km_s": x["vmax_acc_km_s"][0]*.8*np.exp(.1*midpoint),
                "rmax_kpc": x["rmax_acc_kpc"][0]*.5*np.exp(.2*midpoint),
                "radius_kpc": 100*np.exp(.4*midpoint),
                "radial_velocity_km_s": -15., "q_gyr2": 1.1,
                "response_fraction": 1., "weight": 2.}
    for key, value in expected.items():
        assert y[key][0] == pytest.approx(value, rel=3e-15), key
    assert y["family"][0] == "cohort_0"


def test_zero_counts_remain_a_reusable_measure_and_invalid_profiles_are_rejected():
    x = _responses([0, 0], [.5, .5], [0, 0], [.25, .75], [.2, .5], [0., 0.])
    y = transport_barycenter(x)
    assert y["weight"][0] == 0
    assert y["response_fraction"][0] == 1
    x["mass_msun"][0] = 0.
    with pytest.raises(ValueError, match="strictly positive"):
        transport_barycenter(x)


def test_groups_with_inconsistent_initial_profiles_fail_explicitly():
    x = _responses([0, 0], [.5, .5], [0, 0], [.5, .5], [.2, .5])
    x["rmax_acc_kpc"][1] *= 2
    with pytest.raises(ValueError, match="varies within"):
        transport_barycenter(x)


def test_moment_coordinates_preserve_first_moments_and_physical_peak_bound():
    x = _responses([0, 0, 0, 0, 1, 1], [.2, .2, .8, .8, .5, .5],
                   [0, 0, 2, 2, 0, 0], [.2, .3, .1, .4, .4, .6],
                   [.1, .9, .02, .03, .5, .2], [5., 5., 5., 5., 0., 0.])
    peak_fraction = np.array([.2, 1., .7, .3, .9, .1])
    x["vmax_km_s"] *= np.sqrt(peak_fraction/.5)
    y = moment_barycenter(x)
    assert len(y["weight"]) == 3
    np.testing.assert_array_equal(y["survival"], y["status_code"] == 0)
    peak_mass = lambda p: p["vmax_km_s"]**2*p["rmax_kpc"]/G
    assert np.all(peak_mass(y) <= y["mass_msun"]*(1+3e-15))
    # Check both the source-response moments and actual weighted population.
    # A zero-count source keeps its response moments for later reweighting.
    for coefficient in ("response_fraction", "weight"):
        assert y[coefficient].sum() == pytest.approx(x[coefficient].sum(), rel=2e-15)
        for observable in ("mass_msun", "rmax_kpc", "radius_kpc"):
            assert np.dot(y[coefficient], y[observable]) == pytest.approx(
                np.dot(x[coefficient], x[observable]), rel=3e-15)
        assert np.dot(y[coefficient], peak_mass(y)) == pytest.approx(
            np.dot(x[coefficient], peak_mass(x)), rel=4e-15)
    old_counts = np.bincount(x["status_code"], weights=x["weight"], minlength=4)
    new_counts = np.bincount(y["status_code"], weights=y["weight"], minlength=4)
    np.testing.assert_allclose(new_counts, old_counts, rtol=2e-15)
