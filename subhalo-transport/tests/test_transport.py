import numpy as np
import pytest
from scipy.linalg import expm

from subhalo_transport import Jump, TransportModel, SpectralPropagator, PowerLawMassMap
from subhalo_transport import integrated_number, boundary_fraction


def gaussian(u, mean, sigma):
    return np.exp(-.5*((u-mean)/sigma)**2)/(np.sqrt(2*np.pi)*sigma)


def test_exact_translation_and_killing():
    u=np.linspace(-24.,8.,1024,endpoint=False)
    f=gaussian(u,-3.,.6)[None,:]
    model=TransportModel([.27],[[-.04]])
    actual=SpectralPropagator(model,u,5.,False).advance(f)
    expected=np.exp(-.2)*gaussian(u,-3.-.27*5.,.6)
    np.testing.assert_allclose(actual[0],expected,atol=5.e-14,rtol=1.e-12)
    assert boundary_fraction(actual)<1.e-13


def test_source_zero_mode_and_batch():
    u=np.linspace(-25.,8.,512,endpoint=False)
    model=TransportModel([.1,.3],[[0,.4],[0,-.4]])
    f=np.array([gaussian(u,-4.,.8),2*gaussian(u,-6.,.6)])
    source=.07*f[::-1]
    propagator=SpectralPropagator(model,u,3.)
    result=propagator.advance(f,source)
    Q=model.transition
    augmented=np.block([[Q,np.eye(2)],[np.zeros((2,4))]])
    expected=expm(3*augmented)@np.r_[integrated_number(f,u),integrated_number(source,u)]
    np.testing.assert_allclose(integrated_number(result,u),expected[:2],rtol=1.e-13)
    batched=propagator.advance(np.array([f,2*f]),np.array([source,2*source]))
    np.testing.assert_allclose(batched,np.array([result,2*result]),atol=1.e-14)


def test_compound_poisson_jump_matches_explicit_history_sum():
    from scipy.stats import poisson
    u=np.linspace(-32.,8.,2048,endpoint=False)
    f=gaussian(u,-3.,.5)[None,:]
    model=TransportModel([.1],[[-.02]],jumps=(Jump(0,0,.8,-.4),))
    t=4.
    actual=SpectralPropagator(model,u,t,False).advance(f)[0]
    expected=sum(poisson.pmf(n,.8*t)*gaussian(u,-3.-.1*t-.4*n,.5) for n in range(40))*np.exp(-.02*t)
    np.testing.assert_allclose(actual,expected,atol=3.e-14,rtol=2.e-11)


def test_two_level_formula_different_drifts_and_equal_rate_limit():
    for a1,a2,r,g1,g2 in [(.35,.08,.4,.03,.02),(.2,.2,.3,.3,0)]:
        model=TransportModel([a1,a2],[[-g1,r],[0,-g2-r]])
        for p in [0,1,.3+2.1j]:
            d1=p*a1+g1; d2=p*a2+g2+r; t=4.
            if abs(d2-d1)<1.e-12: expected=r*t*np.exp(-d1*t)
            else: expected=r*(np.exp(-d1*t)-np.exp(-d2*t))/(d2-d1)
            np.testing.assert_allclose(expm(t*model.moment_generator(p))[0,1],expected,rtol=3.e-14,atol=1.e-14)


def test_noncommuting_finite_hierarchy_resolvent():
    Q=np.array([[-.2,.1,.2,0],[.1,-.3,0,.3],[0,0,-.4,.1],[0,0,.1,-.5]])
    model=TransportModel([.1,.2,.3,.4],Q)
    s=.7+.3j; p=.2+1j
    expected=np.linalg.inv(s*np.eye(4)-model.moment_generator(p))
    np.testing.assert_allclose(model.finite_hierarchy_resolvent(s,p,[1,1,2,2]),expected,rtol=1.e-13,atol=1.e-14)
    with pytest.raises(ValueError): model.finite_hierarchy_resolvent(s,p,[2,2,1,1])


@pytest.mark.parametrize('zeta',[0.,.07,.36])
def test_powerlaw_flow_semigroup_and_density(zeta):
    u=np.linspace(-16.,2.,4096)
    one=PowerLawMassMap(zeta,2.3)
    half=PowerLawMassMap(zeta,1.15)
    np.testing.assert_allclose(one.forward_log_mass(u),half.forward_log_mass(half.forward_log_mass(u)),rtol=1.e-13,atol=1.e-13)
    u0,jac,valid=one.inverse_log_mass(one.forward_log_mass(u))
    assert np.all(valid)
    np.testing.assert_allclose(u0,u,atol=2.e-13)
    f=gaussian(u,-6.,.7)
    result=one.apply_density(u,f)
    np.testing.assert_allclose(np.trapezoid(result,u),np.trapezoid(f,u),rtol=3.e-7)


def test_input_validation():
    with pytest.raises(ValueError): TransportModel([1.],[[.1]])
    with pytest.raises(ValueError): TransportModel([1.,2.],[[-1,-1],[1,-1]])
    with pytest.raises(ValueError): PowerLawMassMap(-1.,1.)

