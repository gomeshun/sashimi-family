"""Independent references for a log-mass, finite-type population equation.

These routines implement a controlled transport model, rather than Galacticus.
The convention is ``df/dt = drift[:, None] * df/du + transition @ f + source``.
Thus a trajectory has ``du/dt = -drift[state]``.  ``transition`` acts on column
vectors: its off-diagonal entries are transition rates, and any negative column
sum is a killing rate.

``evolve_rk4`` advances a periodic pseudospectral discretization using ordinary
RK4 time steps.  A physical mass interval should be padded sufficiently that
periodic wrap-around lies below the requested error.  ``sample_trajectories``
instead evolves unbounded log-mass coordinates by exact CTMC holding times;
its output can therefore diagnose both time discretization and wrapping errors.
"""

from __future__ import annotations

import math

import numpy as np


def _validate_dynamics(drift, transition):
    """Validate the shared column-generator convention independently."""
    drift = np.asarray(drift, dtype=float)
    transition = np.asarray(transition, dtype=float)
    if drift.ndim != 1 or drift.size == 0:
        raise ValueError("drift must be a nonempty one-dimensional array")
    if transition.shape != (drift.size, drift.size):
        raise ValueError("transition must have shape (len(drift), len(drift))")
    if not np.all(np.isfinite(drift)) or not np.all(np.isfinite(transition)):
        raise ValueError("drift and transition must be finite")
    if np.any(drift < 0):
        raise ValueError("drift must be nonnegative (du/dt = -drift)")
    tolerance = 1e-12 * max(1.0, float(np.max(np.abs(transition))))
    off_diagonal = transition.copy()
    np.fill_diagonal(off_diagonal, 0.0)
    if np.any(off_diagonal < -tolerance):
        raise ValueError("transition off-diagonal rates must be nonnegative")
    if np.any(np.diag(transition) > tolerance):
        raise ValueError("transition diagonal entries must be nonpositive")
    if np.any(np.sum(transition, axis=0) > tolerance):
        raise ValueError("transition column sums must be nonpositive")
    return drift, transition


def _wave_numbers(u):
    u = np.asarray(u, dtype=float)
    if u.ndim != 1 or u.size < 2 or not np.all(np.isfinite(u)):
        raise ValueError("u must contain at least two finite grid coordinates")
    spacing = float(u[1] - u[0])
    if spacing <= 0 or not np.allclose(np.diff(u), spacing, rtol=1e-10, atol=1e-13):
        raise ValueError("u must be an increasing uniformly spaced grid")
    k = 2.0 * np.pi * np.fft.fftfreq(u.size, d=spacing)
    # The first derivative of the real Nyquist cosine is zero on its own grid.
    # Treating that mode explicitly keeps the collocation derivative real.
    if u.size % 2 == 0:
        k[u.size // 2] = 0.0
    return k


def recommended_rk4_steps(u, drift, transition, t_final):
    """Return a conservative step count for the reference time integrator.

    The bound includes advection and generator rates; convergence refinement
    remains the accuracy test.  It is a safe initial choice, rather than an
    assertion of a particular truncation error.
    """
    drift, transition = _validate_dynamics(drift, transition)
    k = _wave_numbers(u)
    if not np.isfinite(t_final) or t_final < 0:
        raise ValueError("t_final must be finite and nonnegative")
    bound = float(np.max(drift) * np.max(np.abs(k)))
    bound += float(np.linalg.norm(transition, ord=1))
    return max(1, math.ceil(float(t_final) * bound / 0.8))


def evolve_rk4(f0, u, drift, transition, source, t_final, n_steps):
    """Time-step a periodic density using an independent FFT/RK4 reference.

    Parameters
    ----------
    f0 : array, shape (K, N)
        Initial density per unit log mass in each state.
    u : array, shape (N,)
        Uniform, increasing, endpoint-excluded periodic grid.
    drift : array, shape (K,)
        Nonnegative continuous log-mass loss rates.
    transition : array, shape (K, K)
        Column-vector sub-Markov generator, including sink rates on its diagonal.
    source : array, shape (K, N), or None
        Constant density injected per unit time and log mass.
    t_final : float
        Nonnegative duration.
    n_steps : int
        Positive RK4 step count.  ``recommended_rk4_steps`` supplies a useful
        initial value; doubling this count checks temporal convergence.

    Returns
    -------
    ndarray, shape (K, N)
        Evolved real density.  Small signed spectral truncation errors remain
        visible; the routine preserves them for diagnostics.
    """
    drift, transition = _validate_dynamics(drift, transition)
    k = _wave_numbers(u)
    f = np.asarray(f0, dtype=float).copy()
    expected_shape = (drift.size, k.size)
    if f.shape != expected_shape or not np.all(np.isfinite(f)):
        raise ValueError(f"f0 must be finite and have shape {expected_shape}")
    if source is None:
        source_array = np.zeros_like(f)
    else:
        source_array = np.asarray(source, dtype=float)
        if source_array.shape != f.shape or not np.all(np.isfinite(source_array)):
            raise ValueError("source must be finite and have the same shape as f0")
    if not np.isfinite(t_final) or t_final < 0:
        raise ValueError("t_final must be finite and nonnegative")
    if isinstance(n_steps, bool) or not isinstance(n_steps, (int, np.integer)) or n_steps < 1:
        raise ValueError("n_steps must be a positive integer")
    if t_final == 0:
        return f
    dt = float(t_final) / int(n_steps)

    def rhs(value):
        derivative = np.fft.ifft(1j * k[None, :] * np.fft.fft(value, axis=1), axis=1).real
        return drift[:, None] * derivative + transition @ value + source_array

    for _ in range(int(n_steps)):
        k1 = rhs(f)
        k2 = rhs(f + 0.5 * dt * k1)
        k3 = rhs(f + 0.5 * dt * k2)
        k4 = rhs(f + dt * k3)
        f += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    if not np.all(np.isfinite(f)):
        raise FloatingPointError("RK4 reference diverged; increase n_steps")
    return f


def sample_trajectories(u0, state0, drift, transition, t_final, seed):
    """Sample independent piecewise-deterministic CTMC trajectories exactly.

    Between type changes log mass evolves linearly.  The next event is sampled
    from an exponential holding time using the *current* type's total exit rate,
    preserving the correlation of release time, type, and accumulated mass loss.
    The initial population has fixed size; this function has no immigration.

    A negative column sum of ``transition`` supplies an absorbing death channel.
    The state of an absorbed trajectory is -1, and its coordinate is frozen at
    its death time.  Initial states -1 are accepted and remain absorbed.  Output
    mass statistics should use only entries whose returned state is nonnegative.

    Returns ``(u_final, state_final, event_count)``.  ``event_count`` is the total
    integer number of state transitions and killing events across the population.
    Events that leave the type unchanged are already marginalized by a CTMC
    generator and therefore do not contribute to this count.
    """
    drift, transition = _validate_dynamics(drift, transition)
    u = np.asarray(u0, dtype=float).copy()
    supplied_states = np.asarray(state0)
    if u.ndim != 1 or supplied_states.shape != u.shape or not np.all(np.isfinite(u)):
        raise ValueError("u0 and state0 must be matching one-dimensional arrays with finite u0")
    if not np.issubdtype(supplied_states.dtype, np.integer):
        raise ValueError("state0 must contain integer type indices")
    states = supplied_states.astype(np.int64, copy=True)
    number_types = drift.size
    if np.any(states < -1) or np.any(states >= number_types):
        raise ValueError("state0 values must be -1 or a valid type index")
    if not np.isfinite(t_final) or t_final < 0:
        raise ValueError("t_final must be finite and nonnegative")
    if t_final == 0 or u.size == 0:
        return u, states, 0

    exit_rates = np.maximum(-np.diag(transition), 0.0)
    destination_rates = transition.copy()
    np.fill_diagonal(destination_rates, 0.0)
    destination_rates = np.maximum(destination_rates, 0.0)
    killing_rates = np.maximum(exit_rates - destination_rates.sum(axis=0), 0.0)
    all_rates = np.vstack((destination_rates, killing_rates[None, :]))
    cumulative = np.zeros_like(all_rates)
    positive_rate = exit_rates > 0
    cumulative[:, positive_rate] = np.cumsum(
        all_rates[:, positive_rate] / exit_rates[None, positive_rate], axis=0
    )
    cumulative[-1, positive_rate] = 1.0

    rng = np.random.default_rng(seed)
    times = np.zeros_like(u)
    active = np.flatnonzero(states >= 0)
    event_count = 0
    while active.size:
        current_states = states[active]
        rates = exit_rates[current_states]
        waiting_times = np.full(active.size, np.inf)
        moving = rates > 0
        waiting_times[moving] = rng.exponential(1.0 / rates[moving])
        remaining = float(t_final) - times[active]
        advance = np.minimum(waiting_times, remaining)
        u[active] -= drift[current_states] * advance
        times[active] += advance
        event_mask = waiting_times < remaining
        event_indices = active[event_mask]
        old_states = current_states[event_mask]
        if event_indices.size == 0:
            break
        event_count += int(event_indices.size)
        uniforms = rng.random(event_indices.size)
        for old_state in np.unique(old_states):
            selected = old_states == old_state
            targets = np.searchsorted(cumulative[:, old_state], uniforms[selected], side="right")
            targets[targets == number_types] = -1
            states[event_indices[selected]] = targets
        active = event_indices[states[event_indices] >= 0]
    return u, states, event_count

