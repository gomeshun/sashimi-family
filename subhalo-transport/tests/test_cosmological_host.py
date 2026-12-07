"""Cosmological time and growing-host tests with direct physical references."""
import json

import numpy as np
import pytest
from scipy.integrate import quad

from subhalo_transport.cosmological import CosmologicalModel, CosmologyParameters
from subhalo_transport.cosmological_host import (
    GrowingNFWHost, cosmic_time_gyr, redshift_at_cosmic_time_gyr,
)
from subhalo_transport.orbital_profiles import G_ORBIT


def test_cosmic_clock_matches_hubble_integral_and_inverts():
    model = CosmologicalModel()
    z = np.array([0., .01, .3, 1., 4., 7., 20., 100.])
    time = cosmic_time_gyr(z, model)
    np.testing.assert_allclose(redshift_at_cosmic_time_gyr(time, model), z, rtol=3e-14, atol=5e-15)
    for a, b in ((0., 1.), (1., 7.), (4., 20.)):
        integral = quad(lambda value: 1/((1+value)*model.hubble_gyr_inv(value)), a, b,
                        epsabs=1e-12, epsrel=1e-12)[0]
        assert cosmic_time_gyr(a, model)-cosmic_time_gyr(b, model) == pytest.approx(integral, rel=2e-13)


def test_initial_final_host_virial_normalization_and_concentration():
    model = CosmologicalModel()
    history = GrowingNFWHost(model, 1e12, 3., .2)
    for age, z in ((0., 3.), (history.duration_gyr, .2)):
        profile = history.for_age(age)
        direct = history.properties_at_redshift(z)
        assert profile.mass(profile.virial_radius_kpc) == pytest.approx(direct["mvir_msun"], rel=2e-14)
        assert profile.scale_radius_kpc == pytest.approx(direct["r200_kpc"]/direct["concentration_200"], rel=2e-14)
        average_density = 3*profile.mass_msun/(4*np.pi*profile.virial_radius_kpc**3)
        expected = model.rhocrit0*model.expansion_squared(z)*model.virial_overdensity(z)
        assert average_density == pytest.approx(expected, rel=2e-14)
        p = np.array([profile.virial_radius_kpc, 0., 0.])
        assert -profile.acceleration(p)[0] == pytest.approx(G_ORBIT*direct["mvir_msun"]/profile.virial_radius_kpc**2, rel=2e-14)
    assert history.initial_host.mass_msun < history.final_host.mass_msun
    assert history.duration_gyr == pytest.approx(cosmic_time_gyr(.2, model)-cosmic_time_gyr(3., model))


def test_interpolation_matches_direct_history_and_refines():
    model = CosmologicalModel()
    errors = []
    ages_fraction = np.random.default_rng(7731).uniform(0.001, .999, 301)
    for samples in (65, 257, 1025):
        history = GrowingNFWHost(model, 1e12, 7., 0., samples=samples)
        local = []
        for age in ages_fraction*history.duration_gyr:
            z = history.redshift_for_age(age)
            direct = history.properties_at_redshift(z)
            profile = history.for_age(age)
            local.extend(abs(np.array([profile.mass_msun, profile.virial_radius_kpc, profile.concentration])
                             /np.array([direct["mvir_msun"], direct["virial_radius_kpc"], direct["concentration_virial"]])-1))
        errors.append(max(local))
    assert errors[2] < errors[1] < errors[0]
    assert errors[1] < 8e-5
    assert errors[2] < 2e-6


def test_known_concentration_fit_jump_is_preserved():
    model = CosmologicalModel()
    history = GrowingNFWHost(model, 1e12, 7., 0., samples=513)
    values = []
    for z in (4.+1e-9, 4., 4.-1e-9):
        age = cosmic_time_gyr(z, model)-history.initial_cosmic_time_gyr
        profile = history.for_age(age)
        direct = history.properties_at_redshift(z)
        assert profile.concentration == pytest.approx(direct["concentration_virial"], rel=1e-8)
        values.append(profile.concentration)
    assert values[1]/values[0] > 1.02
    assert values[2] == pytest.approx(values[1], rel=1e-8)
    # When z=4 is the observation endpoint, select the same exact low-z branch.
    endpoint = GrowingNFWHost(model, 1e12, 5., 4.)
    assert endpoint.final_host.concentration == pytest.approx(history.properties_at_redshift(4.)["concentration_virial"])


def test_metadata_is_reconstructible_and_conditional_on_infall_epoch():
    model = CosmologicalModel()
    history = GrowingNFWHost(model, 1e12, 2.)
    info = json.loads(json.dumps(history.to_dict(), allow_nan=False))
    assert info["stationary"] is False
    assert info["age_translation_valid"] is False
    restored = GrowingNFWHost(CosmologicalModel(cosmology=CosmologyParameters(**info["cosmology"])),
                              info["M0_m200_msun"], info["z_acc"], info["z_obs"], samples=info["samples_requested"])
    p = np.array([50., 20., 10.])
    np.testing.assert_allclose(restored.for_age(1.).acceleration(p), history.for_age(1.).acceleration(p), rtol=0, atol=0)
    # Equal relative age at a different accretion epoch is a different host.
    other = GrowingNFWHost(model, 1e12, 3.)
    assert other.for_age(1.).mass_msun != pytest.approx(history.for_age(1.).mass_msun)


def test_domain_guards_and_past_clock():
    model = CosmologicalModel()
    for z in (-1., np.inf, np.nan):
        with pytest.raises(ValueError): cosmic_time_gyr(z, model)
    for t in (0., -1., np.inf, cosmic_time_gyr(0., model)+1.):
        with pytest.raises(ValueError): redshift_at_cosmic_time_gyr(t, model)
    for args in ((1e12, 0., 0.), (1e12, 1., 2.), (-1e12, 1., 0.)):
        with pytest.raises(ValueError): GrowingNFWHost(model, *args)
    history = GrowingNFWHost(model, 1e12, 2.)
    with pytest.raises(ValueError): history.for_age(-.1)
    with pytest.raises(ValueError): history.for_age(history.duration_gyr+.1)
    with pytest.raises(ValueError):
        GrowingNFWHost(model, 1e12, 2., history_model=CosmologicalModel(cosmology=CosmologyParameters(h=.7)))
