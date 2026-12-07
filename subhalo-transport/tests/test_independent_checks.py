"""Independent mathematical checks, including a synthetic correlated fixture.

The four-state model is a numerical validation problem.  Its transition rates
are deliberately synthetic and carry no Galacticus calibration claim.
"""

import numpy as np
from scipy.integrate import solve_ivp

from subhalo_transport import Jump, PowerLawMassMap, SpectralPropagator, TransportModel
from subhalo_transport.reference import sample_trajectories


def four_state_fixture():
    """Two hierarchy levels, each with low/high internal-density classes.

    States 0,1 are direct subhaloes; 2,3 remain nested.  Release probabilities
    correlate the initial density class with the final class, while ongoing
    type changes and unequal drift retain mass/environment correlations.
    """
    drift = np.array([0.32, 0.12, 0.10, 0.035])
    q = np.zeros((4, 4))
    q[1, 0], q[0, 1] = 0.04, 0.015
    q[3, 2], q[2, 3] = 0.05, 0.01
    q[0, 2], q[1, 2] = 0.28*0.8, 0.28*0.2
    q[0, 3], q[1, 3] = 0.13*0.1, 0.13*0.9
    kill = np.array([0.025, 0.008, 0.010, 0.004])
    np.fill_diagonal(q, -q.sum(axis=0)-kill)
    model = TransportModel(
        drift, q, ("direct_low_density", "direct_high_density", "nested_low_density", "nested_high_density")
    )
    weight = np.array([0.15, 0.25, 0.35, 0.25])
    mean = np.array([-4.0, -4.8, -6.0, -6.5])
    sigma = np.array([0.7, 0.4, 0.8, 0.5])
    return model, weight, mean, sigma


def _normal_pdf(u, mean, sigma):
    return np.exp(-0.5*((u-mean)/sigma)**2)/(np.sqrt(2*np.pi)*sigma)


def test_even_grid_nyquist_semigroup_including_source_and_shift():
    """Real collocation propagates the generator projected onto Nyquist cosine."""
    u = np.linspace(-2.0, 2.0, 64, endpoint=False)
    nyquist = (-1.0)**np.arange(u.size)
    f = np.vstack((1.0+0.2*nyquist, 0.7-0.1*nyquist))
    source = np.vstack((0.03+0.005*nyquist, 0.07+0.01*nyquist))
    model = TransportModel(
        [0.3, 0.1], [[-0.04, 0.3], [0.0, -0.34]], jumps=(Jump(1, 0, 0.2, -0.17),)
    )
    duration = 0.7
    full = SpectralPropagator(model, u, duration).advance(f, source)
    half_step = SpectralPropagator(model, u, duration/2)
    twice = half_step.advance(half_step.advance(f, source), source)
    np.testing.assert_allclose(full, twice, rtol=3e-13, atol=2e-14)


def test_powerlaw_inverse_continuity_at_zero_exponent():
    u0 = np.array([-8.0, -6.0, -1.0, 0.0, 2.0])
    for zeta in (1e-6, 1e-8, 1e-10, 1e-12):
        flow = PowerLawMassMap(zeta, 2.3)
        evolved = flow.forward_log_mass(u0)
        restored, jacobian, valid = flow.inverse_log_mass(evolved)
        assert np.all(valid)
        np.testing.assert_allclose(restored, u0, rtol=0, atol=2e-12)
        assert np.all(jacobian >= 1.0)


def test_four_state_distribution_moments_match_independent_ode():
    model, weight, mean, sigma = four_state_fixture()
    u = np.linspace(-30.0, 2.0, 1025, endpoint=False)
    du = u[1]-u[0]
    f0 = weight[:, None]*_normal_pdf(u[None, :], mean[:, None], sigma[:, None])
    source_factor = 0.07*np.array([0.5, 1.2, 0.8, 0.4])
    source = source_factor[:, None]*f0
    duration = 4.0
    actual = SpectralPropagator(model, u, duration).advance(f0, source)
    for p in (0.0, 1.0, 2.0):
        initial_moment = weight*np.exp(p*mean+0.5*(p*sigma)**2)
        source_moment = source_factor*initial_moment
        # Build the moment equation directly, independently of moment_generator.
        generator = model.transition-p*np.diag(model.drift)
        reference = solve_ivp(
            lambda time, value: generator@value+source_moment,
            (0.0, duration), initial_moment, method="DOP853", rtol=2e-12, atol=1e-15
        )
        assert reference.success
        measured = np.sum(actual*np.exp(p*u)[None, :], axis=1)*du
        np.testing.assert_allclose(measured, reference.y[:, -1], rtol=2e-8, atol=3e-13)


def test_state_changing_mass_jumps_preserve_joint_moment_equation():
    u = np.linspace(-28.0, 2.0, 1025, endpoint=False)
    du = u[1]-u[0]
    mean, sigma, duration = -4.0, 0.5, 3.0
    f0 = np.vstack((np.zeros_like(u), _normal_pdf(u, mean, sigma)))
    model = TransportModel(
        [0.18, 0.08], [[-0.02, 0.0], [0.0, -0.01]],
        jumps=(Jump(1, 0, 0.7, -0.35), Jump(0, 0, 0.25, -0.2))
    )
    actual = SpectralPropagator(model, u, duration, False).advance(f0)
    for p in (0.0, 1.0, 2.0):
        initial = np.array([0.0, np.exp(p*mean+0.5*(p*sigma)**2)])
        q = np.array([
            [-0.02-0.18*p+0.25*(np.exp(-0.2*p)-1), 0.7*np.exp(-0.35*p)],
            [0.0, -0.01-0.08*p-0.7],
        ])
        reference = solve_ivp(lambda time, value: q@value, (0.0, duration), initial,
                              method="DOP853", rtol=2e-12, atol=1e-15)
        measured = np.sum(actual*np.exp(p*u)[None, :], axis=1)*du
        np.testing.assert_allclose(measured, reference.y[:, -1], rtol=2e-8, atol=3e-13)


def test_four_state_particle_joint_moments_with_sampling_error():
    model, weight, mean, sigma = four_state_fixture()
    number, duration = 30000, 4.0
    rng = np.random.default_rng(491)
    initial_state = rng.choice(4, size=number, p=weight)
    u0 = rng.normal(mean[initial_state], sigma[initial_state])
    final_u, final_state, _ = sample_trajectories(
        u0, initial_state, model.drift, model.transition, duration, 521
    )
    for p in (0.0, 1.0):
        initial = weight*np.exp(p*mean+0.5*(p*sigma)**2)
        q = model.transition-p*np.diag(model.drift)
        reference = solve_ivp(lambda time, value: q@value, (0.0, duration), initial,
                              method="DOP853", rtol=2e-12, atol=1e-15)
        for state in range(4):
            measured = (final_state == state)*np.exp(p*final_u)
            standard_error = measured.std(ddof=1)/np.sqrt(number)
            assert abs(measured.mean()-reference.y[state, -1]) < 6*standard_error+1e-12

