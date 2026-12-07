import numpy as np
from subhalo_transport.observables import WeightedPopulation


def test_cumulative_above_preserves_rare_tail_without_cancellation():
    pop=WeightedPopulation([1.,10.,100.],[1.,1.,1.],[1.,1.,1.],[1e20,1.,1e-12])
    histogram=pop.mass_function([1.,10.,100.,1000.])
    tail=histogram.cumulative_above()
    np.testing.assert_array_equal(tail,[1e20,1.+1e-12,1e-12,0.])
    assert np.all(tail>=0)
    assert np.all(np.diff(tail)<=0)
