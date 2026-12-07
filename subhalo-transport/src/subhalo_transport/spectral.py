"""Cached exact-in-time propagation of a periodic Fourier discretization.

The implemented Fourier domain is periodic. Physical applications use a
padding region and verify that probability near both edges is negligible.
There is no implicit clipping of negative densities or renormalization.
"""
from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import expm

from .model import TransportModel


def _grid(u):
    u = np.asarray(u, dtype=float)
    if u.ndim != 1 or len(u) < 4 or not np.all(np.isfinite(u)):
        raise ValueError("u must be a finite uniform grid with at least four points")
    du = u[1]-u[0]
    if du <= 0 or not np.allclose(np.diff(u), du, rtol=1.e-10, atol=1.e-12):
        raise ValueError("u must be increasing and uniformly spaced")
    return u, du


def integrated_number(f, u):
    """Periodic rectangle integral; returns one count per state and batch."""
    _, du = _grid(u)
    return np.sum(f, axis=-1)*du


def boundary_fraction(f, width=8):
    """Absolute density in edge cells / total absolute density (diagnostic)."""
    f = np.asarray(f)
    if int(width) < 1:
        raise ValueError("edge width must be positive")
    width = min(int(width), f.shape[-1]//2)
    denominator = np.abs(f).sum()
    if denominator == 0:
        return 0.
    return float((np.abs(f[..., :width]).sum()+np.abs(f[..., -width:]).sum())/denominator)


@dataclass
class SpectralPropagator:
    model: TransportModel
    u: np.ndarray
    dt: float
    include_source: bool = True
    transfer: np.ndarray = field(init=False, repr=False)
    source_response: np.ndarray | None = field(init=False, repr=False)

    def __post_init__(self):
        self.u, self.du = _grid(self.u)
        self.u = self.u.copy()
        if not np.isfinite(self.dt) or self.dt < 0:
            raise ValueError("dt must be finite and nonnegative")
        self.k = 2*np.pi*np.fft.rfftfreq(len(self.u), self.du)
        A = self.model.moment_generator(-1j*self.k)
        # A real collocation grid has only a cosine at an even-grid Nyquist
        # frequency. Project its GENERATOR (not its evolved coefficient) onto
        # that real subspace. This keeps the discrete semigroup property;
        # discarding the imaginary part only after expm would break it.
        if len(self.u) % 2 == 0:
            A[-1] = A[-1].real
        K = self.model.n_states
        if self.include_source:
            augmented = np.zeros((len(self.k), 2*K, 2*K), dtype=complex)
            augmented[:, :K, :K] = A
            augmented[:, :K, K:] = np.eye(K)
            propagated = expm(self.dt*augmented)
            self.transfer = propagated[:, :K, :K].copy()
            self.source_response = propagated[:, :K, K:].copy()
        else:
            self.transfer = expm(self.dt*A)
            self.source_response = None

    def _check(self, values):
        values = np.asarray(values, dtype=float)
        if values.shape[-2:] != (self.model.n_states, len(self.u)):
            raise ValueError("density shape must end in (K,N_u)")
        if not np.all(np.isfinite(values)):
            raise ValueError("density values must be finite")
        return values

    def advance(self, density, source=None):
        """Advance one or batched populations; source is constant during dt.

        Input shape is (...,K,N_u), source has the same trailing dimensions.
        Both are expected counts per log mass, source additionally per time.
        """
        density = self._check(density)
        modes = np.fft.rfft(density, axis=-1)
        answer = np.einsum("kab,...bk->...ak", self.transfer, modes, optimize=True)
        if source is not None:
            if self.source_response is None:
                raise ValueError("construct with include_source=True to propagate sources")
            source_modes = np.fft.rfft(self._check(source), axis=-1)
            answer += np.einsum("kab,...bk->...ak", self.source_response, source_modes, optimize=True)
        return np.fft.irfft(answer, n=len(self.u), axis=-1)

