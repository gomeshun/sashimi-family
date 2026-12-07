"""A finite-state Markov additive model on log mass.

An object has log mass u and a discrete state. Its drift is du/dt=-drift[a].
The zero-mass-shift generator acts on COLUMN population vectors. A column
deficit is a killing rate. Jump channels additionally change log mass and
may change the state. Statistical independence between siblings is not
assumed by the first-moment equation; the generator is a declared closure.
"""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Jump:
    source: int
    target: int
    rate: float
    delta_log_mass: float


@dataclass(frozen=True)
class TransportModel:
    drift: np.ndarray
    transition: np.ndarray
    labels: tuple[str, ...] = ()
    jumps: tuple[Jump, ...] = ()

    def __post_init__(self):
        drift = np.array(self.drift, dtype=float, copy=True)
        transition = np.array(self.transition, dtype=float, copy=True)
        if drift.ndim != 1 or not drift.size or not np.all(np.isfinite(drift)):
            raise ValueError("drift must be a finite nonempty one-dimensional array")
        n = drift.size
        if transition.shape != (n, n) or not np.all(np.isfinite(transition)):
            raise ValueError("transition must be a finite K-by-K column generator")
        offdiag = transition.copy()
        np.fill_diagonal(offdiag, 0.)
        if np.min(offdiag) < -1.e-14:
            raise ValueError("off-diagonal transition rates must be nonnegative")
        if np.max(np.sum(transition, axis=0)) > 1.e-12:
            raise ValueError("column sums must be nonpositive (one-to-one transitions)")
        labels = tuple(self.labels) or tuple(f"state_{i}" for i in range(n))
        if len(labels) != n:
            raise ValueError("one label is required per state")
        jumps = tuple(self.jumps)
        for jump in jumps:
            if not 0 <= jump.source < n or not 0 <= jump.target < n:
                raise ValueError("jump state index is out of range")
            if not np.isfinite(jump.rate) or jump.rate < 0:
                raise ValueError("jump rate must be finite and nonnegative")
            if not np.isfinite(jump.delta_log_mass):
                raise ValueError("jump mass shift must be finite")
        drift.setflags(write=False)
        transition.setflags(write=False)
        object.__setattr__(self, "drift", drift)
        object.__setattr__(self, "transition", transition)
        object.__setattr__(self, "labels", labels)
        object.__setattr__(self, "jumps", jumps)

    @property
    def n_states(self):
        return self.drift.size

    def moment_generator(self, p):
        """Generator for M(p)=integral exp(p*u) f(u) du on the full real line.

        Broadcasting p produces shape p.shape + (K,K). For numpy's FFT
        convention use p=-1j*k. Moment identities presume no boundary flux.
        """
        p = np.asarray(p, dtype=complex)
        out = np.broadcast_to(self.transition, p.shape + self.transition.shape).astype(complex).copy()
        for i, drift in enumerate(self.drift):
            out[..., i, i] -= p*drift
        for jump in self.jumps:
            out[..., jump.source, jump.source] -= jump.rate
            out[..., jump.target, jump.source] += jump.rate*np.exp(p*jump.delta_log_mass)
        return out

    def finite_hierarchy_resolvent(self, s, p, depths):
        """Exact finite block expansion for strictly outward hierarchy changes.

        Same-depth dynamics may be noncommuting matrices. Outflow from each
        level remains in its diagonal block. A reverse transition raises an
        error because it changes the finite-expansion assumption.
        """
        depths = np.asarray(depths)
        if depths.shape != (self.n_states,):
            raise ValueError("depths must have one entry per state")
        A = self.moment_generator(p)
        if A.ndim != 2:
            raise ValueError("p must be scalar for the resolvent")
        reverse = depths[:, None] > depths[None, :]
        if np.any(np.abs(A[reverse]) > 1.e-14):
            raise ValueError("finite hierarchy expansion requires outward-only transitions")
        same = depths[:, None] == depths[None, :]
        diagonal = np.where(same, A, 0.)
        transfer = np.where(same, 0., A)
        R0 = np.linalg.inv(s*np.eye(self.n_states)-diagonal)
        step = R0@transfer
        answer = R0.copy()
        term = R0.copy()
        for _ in range(1, np.unique(depths).size):
            term = step@term
            answer += term
        return answer

