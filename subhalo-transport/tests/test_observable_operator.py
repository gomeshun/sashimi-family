import numpy as np

from subhalo_transport.observables import WeightedPopulation
from subhalo_transport.observable_operator import ObservableOperator


def test_sparse_projection_preserves_weighted_observables_and_tails():
    pop = WeightedPopulation([.5, 2, 20, np.nan], [.05, .2, 2, np.nan],
                             [1, 3, 30, np.nan], [2, 3, 4, 5], [1, .5, 1, 0])
    mass, velocity, radius = [1, 10], [2, 20], [.1, 1.]
    j = np.array([10., 20, 30, np.nan])
    op = ObservableOperator.build(pop, mass, velocity, radius, subhalo_j_msun2_kpc3=j)
    out = op.apply()
    np.testing.assert_allclose(out['number'], pop.totals()['surviving_number'])
    np.testing.assert_allclose(out['bound_mass_msun'], pop.moment('mass_msun'))
    np.testing.assert_allclose(out['mass_counts_with_tails'], pop.mass_function(mass).counts)
    np.testing.assert_allclose(out['vmax_rmax_counts_with_tails'], pop.vmax_rmax(velocity, radius).counts)
    np.testing.assert_allclose(out['subhalo_j_msun2_kpc3'], 2*10+1.5*20+4*30)


def test_batched_reweighting_has_same_number_and_mass_as_independent_sums():
    pop = WeightedPopulation([1, 4, 20], [.1, .3, 3], [1, 5, 20], [1, 1, 1], [.2, 1, .5])
    op = ObservableOperator.build(pop, [1, 10], [1, 10], [.1, 1.])
    weights = np.array([[0, 4], [2, 3], [8, 1]])
    out = op.apply(weights)
    np.testing.assert_allclose(out['number'], pop.survival@weights)
    np.testing.assert_allclose(out['bound_mass_msun'], (pop.survival*pop.mass_msun)@weights)
    np.testing.assert_allclose(out['mass_counts_with_tails'].sum(0), out['number'])
    np.testing.assert_allclose(out['vmax_rmax_counts_with_tails'].sum((0, 1)), out['number'])
