"""Physical and measure-level checks for the cosmological response bank.

Synthetic response measures exercise interpolation and observables without
paying for a trajectory grid. Two small physical checks independently test
the growing potential and the mass homology used to reduce that grid.
"""
from dataclasses import asdict, replace
import itertools
import math

import numpy as np
import pytest
from scipy.integrate import simpson, solve_ivp

from subhalo_transport.cosmological import CosmologicalModel, CosmologyParameters
from subhalo_transport.cosmological_host import GrowingNFWHost
from subhalo_transport.orbital import OrbitPhysics
from subhalo_transport.orbital_cosmological_response import (
    _one_response, accretion_source, as_weighted_population, build_response_bank, circularity_quadrature,
    compile_observable_operator, project_source,
)
from subhalo_transport.orbital_profiles import (
    G_ORBIT, KM_S_TO_KPC_GYR, NFW_VMAX_X, nfw_mass_function,
)
from subhalo_transport.response_interpolation import transport_barycenter


def _synthetic_bank():
    """A known mixture with surviving and all three absorbing outcomes."""
    axes = {"z_acc": [.2, 1.1], "concentration": [4., 16.],
            "mass_ratio": [.001, .02]}
    eta, eta_weights = circularity_quadrature(3)
    axes["eta"] = eta.tolist()
    nodes = []
    statuses = ("surviving", "merged", "disrupted", "unresolved")
    for index, (iz, ic, im, ie) in enumerate(itertools.product(range(2), range(2), range(2), range(3))):
        nodes.append({
            "index": index,
            "coordinates": [axes["z_acc"][iz], axes["concentration"][ic],
                            axes["mass_ratio"][im], axes["eta"][ie]],
            "status": statuses[(iz+ic+im+ie) % 4],
            "mass_fraction": .18+.08*iz+.05*ic+.04*im+.02*ie,
            "vmax_ratio": .55+.05*ic+.01*ie,
            "rmax_ratio": .15+.03*iz+.02*im+.01*ie,
            "radius_kpc": 40.+30*iz+15*ic+3*im+ie,
            "radial_velocity_km_s": -25.+10*ie,
            "q_gyr2": .2*index,
        })
    return {"configuration": {
        "cosmology": asdict(CosmologyParameters()), "host_m200_msun": 1e12,
        "axes": axes, "eta_weights": eta_weights.tolist(),
        "physics": asdict(OrbitPhysics()),
    }, "nodes": nodes}


def _source(z, concentration, mass_ratio, weight):
    """Construct initial NFW spheres with exact virial mass normalization."""
    model = CosmologicalModel()
    z, concentration, mass_ratio, weight = [np.atleast_1d(x).astype(float) for x in
                                             (z, concentration, mass_ratio, weight)]
    z, concentration, mass_ratio, weight = np.broadcast_arrays(z, concentration, mass_ratio, weight)
    host_mass = model.mvir_from_m200(model.host_mass_m200(1e12, z), z)
    mass = mass_ratio*host_mass
    density = model.rhocrit0*model.expansion_squared(z)*model.virial_overdensity(z)
    radius = (3*mass/(4*np.pi*density))**(1/3)
    rs = radius/concentration
    return {"z_acc": z.copy(), "mvir_acc_msun": mass.copy(), "rs_acc_kpc": rs.copy(),
            "rhos_acc_msun_kpc3": mass/(4*np.pi*rs**3*nfw_mass_function(concentration)),
            "weight": weight.copy()}


@pytest.fixture
def synthetic_case():
    # First source lies at the midpoint in every interpolation coordinate;
    # endpoints and a zero-count source exercise the edges of the measure.
    middle_z = math.sqrt(1.2*2.1)-1
    middle_mu = .001*(math.sqrt((1+.001/.001)*(1+.02/.001))-1)
    source = _source([middle_z, .2, 1.1, .7], [8., 4., 16., 7.],
                     [middle_mu, .001, .02, .006], [7., 2.5, .125, 0.])
    return _synthetic_bank(), source


def test_declared_circularity_prior_has_correct_moments():
    # Beta(2,2) moments are 6/[(k+2)(k+3)]. A three-node Gauss rule
    # integrates the density times powers through degree three exactly.
    eta, weight = circularity_quadrature(3)
    assert np.all((eta > 0) & (eta < 1))
    assert np.all(weight > 0)
    for power in range(4):
        assert np.dot(weight, eta**power) == pytest.approx(6/((power+2)*(power+3)), abs=3e-16)


def test_positive_mixture_preserves_each_source_and_all_outcomes(synthetic_case):
    bank, source = synthetic_case
    expanded = project_source(bank, source)
    n = len(source["weight"])
    counts = np.bincount(expanded["source_index"], weights=expanded["weight"], minlength=n)
    np.testing.assert_allclose(counts, source["weight"], rtol=2e-15, atol=0)
    fractions = np.bincount(expanded["source_index"], weights=expanded["response_fraction"], minlength=n)
    np.testing.assert_allclose(fractions, [1., 1., 1., 0.], rtol=0, atol=3e-15)
    assert np.all(expanded["response_fraction"] > 0)
    outcome_counts = np.bincount(expanded["status_code"], weights=expanded["weight"], minlength=4)
    assert np.all(outcome_counts > 0)
    assert outcome_counts.sum() == pytest.approx(source["weight"].sum(), rel=2e-15)
    population = as_weighted_population(expanded)
    assert population.totals()["surviving_number"] == pytest.approx(outcome_counts[0], rel=2e-15)

    # At a coordinate midpoint each corner has 1/8 of the source measure,
    # while each corner retains its own terminal state and response shape.
    central = expanded["source_index"] == 0
    central_weights = np.bincount(expanded["bank_index"][central],
                                  weights=expanded["response_fraction"][central], minlength=24)
    np.testing.assert_allclose(central_weights, np.tile(bank["configuration"]["eta_weights"], 8)/8,
                               rtol=3e-15, atol=1e-16)


def test_grid_node_reproduces_the_declared_discrete_orbit_measure():
    bank = _synthetic_bank()
    source = _source(1.1, 16., .02, 3.)
    expanded = project_source(bank, source)
    fractions = np.bincount(expanded["bank_index"], weights=expanded["response_fraction"], minlength=24)
    expected = np.zeros(24)
    expected[-3:] = bank["configuration"]["eta_weights"]
    np.testing.assert_allclose(fractions, expected, rtol=2e-15, atol=1e-15)
    for row in range(len(expanded["weight"])):
        node = bank["nodes"][expanded["bank_index"][row]]
        assert expanded["mass_msun"][row]/source["mvir_acc_msun"][0] == pytest.approx(node["mass_fraction"], rel=2e-15)
        assert expanded["radius_kpc"][row] == node["radius_kpc"]
        if expanded["response_fraction"][row] > 1e-14:
            assert expanded["vmax_km_s"][row] == pytest.approx(expanded["vmax_acc_km_s"][row]*node["vmax_ratio"], rel=4e-15)
            assert expanded["rmax_kpc"][row] == pytest.approx(expanded["rmax_acc_kpc"][row]*node["rmax_ratio"], rel=4e-15)


def test_profile_homology_preserves_physical_peak_mass_between_concentration_nodes():
    bank = _synthetic_bank()
    for node in bank["nodes"]:
        c = node["coordinates"][1]
        initial_peak_fraction = nfw_mass_function(min(NFW_VMAX_X, c))/nfw_mass_function(c)
        node.update(status="surviving", mass_fraction=.005, rmax_ratio=.05,
                    vmax_ratio=math.sqrt(.005/(.05*initial_peak_fraction)))
    # Every endpoint is a physically valid boundary peak enclosing all its
    # retained mass. Using independent initial-peak ratios at c=8 would give
    # the high-c corner an enclosed peak mass larger than its total mass.
    source = _source(.5, 8., .006, 2.)
    coherent = project_source(bank, source)
    legacy = project_source(bank, source, structural_coordinates="independent_ratios")
    G = G_ORBIT/KM_S_TO_KPC_GYR**2
    peak_fraction = lambda x: x["vmax_km_s"]**2*x["rmax_kpc"]/(G*x["mass_msun"])
    np.testing.assert_allclose(peak_fraction(coherent), 1., rtol=3e-15)
    np.testing.assert_allclose(peak_fraction(transport_barycenter(coherent)), 1., rtol=5e-15)
    invalid = peak_fraction(legacy) > 1.0001
    assert legacy["weight"][invalid].sum()/legacy["weight"].sum() > .1
    for field in ("weight", "response_fraction", "mass_msun", "rmax_kpc", "status_code"):
        np.testing.assert_array_equal(coherent[field], legacy[field])


def test_projection_uses_initial_source_fields_only(synthetic_case):
    bank, source = synthetic_case
    expected = project_source(bank, source)
    evolved = {"mass_msun", "rs_kpc", "rhos_msun_kpc3", "survival", "ct",
               "vmax_physical_km_s", "rmax_physical_kpc",
               "vmax_parameter_km_s", "rmax_parameter_kpc"}

    class GuardedSource(dict):
        def __getitem__(self, key):
            if key in evolved:
                raise AssertionError(f"Independent evolution accessed reference output {key}")
            return super().__getitem__(key)

    guarded = GuardedSource(source)
    guarded.update({key: object() for key in evolved})
    actual = project_source(bank, guarded)
    assert actual.keys() == expected.keys()
    for key in expected:
        np.testing.assert_array_equal(actual[key], expected[key], err_msg=key)


def test_friction_ablation_selects_only_the_zero_friction_responses():
    bank = _synthetic_bank()
    bank["configuration"]["axes"]["mass_ratio"][0] = 0.
    for node in bank["nodes"]:
        if node["coordinates"][2] == .001:
            node["coordinates"][2] = 0.
    # Different physical satellite masses have identical dimensionless
    # structural responses once the exact zero-friction slice is selected.
    source = _source([.5, .5], [8., 8.], [.001, .015], [1., 1.])
    expanded = project_source(bank, source, ignore_friction=True)
    assert all(bank["nodes"][i]["coordinates"][2] == 0 for i in expanded["bank_index"])
    first, second = [expanded["source_index"] == i for i in (0, 1)]
    np.testing.assert_array_equal(expanded["bank_index"][first], expanded["bank_index"][second])
    np.testing.assert_allclose(expanded["response_fraction"][first], expanded["response_fraction"][second], rtol=3e-15)
    mass_ratio = source["mvir_acc_msun"][1]/source["mvir_acc_msun"][0]
    for field, factor in (("mass_msun", mass_ratio), ("vmax_km_s", mass_ratio**(1/3)),
                          ("rmax_kpc", mass_ratio**(1/3)), ("radius_kpc", 1.)):
        np.testing.assert_allclose(expanded[field][second], factor*expanded[field][first], rtol=3e-15)


@pytest.mark.parametrize("override", [{"recoil_correction": True}, {"resolution_mass_msun": 100.}])
def test_bank_rejects_absolute_scales_that_break_mass_homology(tmp_path, override):
    physics = replace(OrbitPhysics(), **override)
    with pytest.raises(ValueError, match="Scale-aware banks"):
        build_response_bank(tmp_path/"incompatible", physics=physics, workers=1)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -.5])
def test_invalid_number_weights_cannot_silently_remove_a_source(synthetic_case, bad):
    bank, source = synthetic_case
    source["weight"][1] = bad
    with pytest.raises(ValueError, match="finite|nonnegative"):
        project_source(bank, source)


def test_positive_small_mass_ratio_is_preserved_before_integrating(monkeypatch):
    class CapturedInitial(Exception):
        pass

    captured = {}

    def capture(host, initial, duration, **kwargs):
        captured.update(mass=initial.mass_msun, friction=kwargs["physics"].dynamical_friction)
        raise CapturedInitial

    monkeypatch.setattr("subhalo_transport.orbital_cosmological_response.evolve_orbit", capture)
    z, mu = .2, 1e-7
    with pytest.raises(CapturedInitial):
        _one_response((_physical_configuration(OrbitPhysics()), 0, (z, 8., mu, .5)))
    expected = mu*GrowingNFWHost(CosmologicalModel(), 1e12, z).initial_host.mass_msun
    assert captured["mass"] == pytest.approx(expected, rel=1e-15)
    assert captured["friction"] is True


def test_source_only_generation_matches_existing_initial_measure_on_selected_support(monkeypatch):
    model = CosmologicalModel()
    catalogue = model.catalogue(1e12, dz=.2, zmax=1., N_ma=7, N_herm=3,
                                N_hermNa=8, logmamin=6., logmamax=9.)

    def forbidden_evolution(*args, **kwargs):
        raise AssertionError("Generating initial source cells called post-infall mass evolution")

    monkeypatch.setattr("subhalo_transport.cosmological.evolve_log_mass", forbidden_evolution)
    source = accretion_source(host_m200_msun=1e12, z_min=.4, z_max=1., dz=.2,
                              n_mass=7, n_concentration=3, n_herm_eps=8,
                              logm_min=6., logm_max=9.)
    selected = catalogue.z_acc >= .4
    for key in ("m200_acc_msun", "mvir_acc_msun", "z_acc", "rs_acc_kpc", "rhos_acc_msun_kpc3"):
        np.testing.assert_allclose(source[key], getattr(catalogue, key)[selected], rtol=3e-15, atol=0, err_msg=key)
    z_selected = catalogue.source_z_acc >= .4
    number = simpson(simpson(catalogue.source_Na[z_selected],
                              x=np.log(catalogue.source_m200_grid_msun), axis=-1),
                       x=np.log1p(catalogue.source_z_acc[z_selected]))
    retained_weights = catalogue.population.weight[selected]
    expected_weights = retained_weights/retained_weights.sum()*number
    np.testing.assert_allclose(source["weight"], expected_weights, rtol=5e-15, atol=0)
    assert source["weight"].sum() == pytest.approx(number, rel=2e-15)
    assert {"mass_msun", "survival", "vmax_km_s", "rmax_kpc"}.isdisjoint(source)


def test_observable_operator_matches_independent_histograms_and_reweighting(synthetic_case):
    bank, source = synthetic_case
    # Keeping zero-count cells makes this a general source-response operator:
    # a later source vector can assign those cells positive counts.
    expanded = project_source(bank, source, include_zero_weight=True)
    live = expanded["status_code"] == 0
    mass_values = expanded["mass_msun"][live]
    mass_edges = np.unique(np.quantile(mass_values, [.15, .45, .8]))
    vmax_edges = np.unique(np.quantile(expanded["vmax_km_s"][live], [.1, .6, .85]))
    rmax_edges = np.unique(np.quantile(expanded["rmax_kpc"][live], [.2, .55, .9]))
    radius_edges = np.array([40., 75., 90.])
    matrix, metadata = compile_observable_operator(expanded, len(source["weight"]), mass_edges,
                                                   vmax_edges, rmax_edges, radius_edges)
    assert np.all(matrix.data >= 0)
    assert matrix.shape[1] == len(source["weight"])
    slices = {key: slice(*value) for key, value in metadata["slices"].items()}
    np.testing.assert_allclose(matrix[slices["injected"]].toarray(), 1., rtol=0, atol=3e-15)
    np.testing.assert_allclose(np.asarray(matrix[slices["outcomes"]].sum(axis=0)), 1., rtol=0, atol=3e-15)

    for source_weight in (source["weight"], np.array([.5, 4., 1.5, 8.])):
        response = matrix @ source_weight
        direct = project_source(bank, source, weights=source_weight, include_zero_weight=True)
        population = as_weighted_population(direct)
        weighted = direct["weight"]*direct["survival"]
        assert response[slices["injected"]][0] == pytest.approx(source_weight.sum(), rel=2e-15)
        assert response[slices["bound_mass"]][0] == pytest.approx(np.dot(weighted, direct["mass_msun"]), rel=3e-15)
        expected_outcomes = np.bincount(direct["status_code"], weights=direct["weight"], minlength=4)
        np.testing.assert_allclose(response[slices["outcomes"]], expected_outcomes, rtol=3e-15, atol=1e-15)
        np.testing.assert_allclose(response[slices["mass"]], population.mass_function(mass_edges).counts,
                                   rtol=3e-15, atol=1e-15)
        np.testing.assert_allclose(response[slices["vmax_rmax"]], population.vmax_rmax(vmax_edges, rmax_edges).counts.ravel(),
                                   rtol=3e-15, atol=1e-15)

        # NumPy is an independent histogram implementation. Infinite outside
        # edges retain both tails and put the finite final edge in overflow.
        extended_radius = np.r_[-np.inf, radius_edges, np.inf]
        direct_radius = np.histogram(direct["radius_kpc"], bins=extended_radius, weights=weighted)[0]
        joint = np.histogram2d(direct["mass_msun"], direct["radius_kpc"],
                                bins=(np.r_[-np.inf, mass_edges, np.inf], extended_radius), weights=weighted)[0]
        np.testing.assert_allclose(response[slices["radius"]], direct_radius, rtol=3e-15, atol=1e-15)
        np.testing.assert_allclose(response[slices["mass_radius"]], joint.ravel(), rtol=3e-15, atol=1e-15)
        assert response[slices["mass"]].sum() == pytest.approx(expected_outcomes[0], rel=3e-15)


def _physical_configuration(physics):
    return {"cosmology": asdict(CosmologyParameters()), "host_m200_msun": 1e12,
            "z_obs": 0., "host_mode": "growing", "physics": asdict(physics),
            "integration": {"rtol": 3e-8, "atol": 1e-10, "max_step": .08}}


def test_df_off_mass_homology_includes_stripping_and_heating():
    # At fixed accretion epoch and concentration, m->lambda*m and
    # r_sat->lambda**(1/3)*r_sat preserve all internal density/time scales.
    # Recoil and fixed absolute resolution masses would break this symmetry.
    physics = OrbitPhysics(dynamical_friction=False, recoil_correction=False,
                           resolution_mass_msun=0.)
    cfg = _physical_configuration(physics)
    small = _one_response((cfg, 0, (.2, 8., 0., .5)))
    large = _one_response((cfg, 1, (.2, 8., .01, .5)))
    assert small["status"] == large["status"] == "surviving"
    assert 0 < small["mass_fraction"] < .99
    assert small["q_gyr2"] > 0
    for key in ("mass_fraction", "vmax_ratio", "rmax_ratio", "radius_kpc", "radial_velocity_km_s", "q_gyr2"):
        np.testing.assert_allclose(small[key], large[key], rtol=4e-6, atol=2e-8, err_msg=key)


def test_response_orbit_uses_time_dependent_host_field():
    # Independent six-state integration verifies that the engine actually
    # samples the growing potential at the current cosmic time.
    physics = OrbitPhysics(dynamical_friction=False, tidal_stripping=False, tidal_heating=False,
                           merger_radius_fraction=0., disruption_density_fraction=0.,
                           resolution_mass_fraction=0.)
    config = _physical_configuration(physics)
    za, concentration, mu, eta = .12, 10., .001, .5
    response = _one_response((config, 0, (za, concentration, mu, eta)))
    host = GrowingNFWHost(CosmologicalModel(), 1e12, za)
    radius = host.initial_host.virial_radius_kpc
    speed = math.sqrt(G_ORBIT*host.initial_host.mass_msun/radius)
    state = np.array([radius, 0., 0., -math.sqrt(1-eta**2)*speed, eta*speed, 0.])

    def rhs(age, vector):
        return np.r_[vector[3:], host.for_age(age).acceleration(vector[:3])]

    direct = solve_ivp(rhs, (0., host.duration_gyr), state, method="DOP853",
                        rtol=3e-10, atol=1e-11, max_step=.05).y[:, -1]
    actual_radius = np.linalg.norm(direct[:3])
    actual_radial_speed = np.dot(direct[:3], direct[3:])/actual_radius/KM_S_TO_KPC_GYR
    assert response["radius_kpc"] == pytest.approx(actual_radius, rel=5e-7)
    assert response["radial_velocity_km_s"] == pytest.approx(actual_radial_speed, rel=5e-7, abs=1e-6)
    assert response["mass_fraction"] == pytest.approx(1., rel=1e-14)
    assert response["vmax_ratio"] == pytest.approx(1., rel=1e-14)
    assert response["rmax_ratio"] == pytest.approx(1., rel=1e-14)
    frozen = _one_response(({**config, "host_mode": "fixed_infall"}, 1, (za, concentration, mu, eta)))
    # This cohort has sufficient growth to distinguish current-time sampling
    # from accidentally freezing the host at age zero.
    assert abs(frozen["radius_kpc"]/response["radius_kpc"]-1) > 1e-3
