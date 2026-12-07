import numpy as np
import pytest

from subhalo_transport import EmpiricalMassCDF, PowerLawMassMap


@pytest.mark.parametrize('zeta',[0.,.36])
def test_cdf_pullback_matches_weighted_particle_pushforward(zeta):
    rng=np.random.default_rng(231)
    u=rng.normal(-5.,2.,1000)
    weights=rng.random(len(u))
    edges=np.linspace(-30.,3.,110)
    mapping=PowerLawMassMap(zeta,12.)
    actual=EmpiricalMassCDF(u,weights).bin_counts(edges,mapping)
    values=mapping.forward_log_mass(u)
    # Independent right-closed count definition, including ceiling bins.
    expected=np.array([weights[(values>lo)&(values<=hi)].sum() for lo,hi in zip(edges[:-1],edges[1:])])
    np.testing.assert_allclose(actual,expected,atol=3.e-12)


def test_cdf_atom_endpoint_convention():
    cdf=EmpiricalMassCDF([0.,1.,2.])
    np.testing.assert_array_equal(cdf.bin_counts([-2.,-1.,0.,1.],PowerLawMassMap(0.,1.)),[1.,1.,1.])


@pytest.mark.parametrize('zeta',[0.,.36])
def test_batched_cdf_with_ceiling(zeta):
    cdf=EmpiricalMassCDF(np.linspace(-10.,0.,300))
    edges=np.linspace(-20.,2.,110)
    exposures=np.array([0.,2.,15.,50.])
    expected=np.stack([cdf.bin_counts(edges,PowerLawMassMap(zeta,E)) for E in exposures])
    np.testing.assert_array_equal(cdf.bin_counts_many(edges,zeta,exposures),expected)

