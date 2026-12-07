"""Independent BBKS peak sampling for the prompt-cusp prescription.

The physical inputs are the spectral moments sigma_0, sigma_1, sigma_2 in one
consistent length unit. The finite positive (nu,x) grid samples the BBKS joint
peak density. Ellipticity/prolateness use the Doroshkevich conditional density
in the SASHIMI-C / Delos--White prescription. The collapse factor is the lowest
positive solution of its stated ellipsoidal equation, found by vectorized
bisection rather than a separate nonlinear optimizer for every sample.

This module contains no upstream runtime import or fitted evolved output.
Its random draws need not match any upstream Monte Carlo cache. The finite
nu/x support and grid resolution are explicit numerical approximations;
changing the input spectrum requires new moments and a new sample.

Primary sources: Bardeen et al. (1986), doi:10.1086/164143; Delos & White
(2023), doi:10.1088/1475-7516/2023/10/008; arXiv:2601.19863v3; and the public
prompt_cusps.py at SASHIMI-C commit 7a42a167fdbb91ad92a32285ce6de97280f34fc5.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.special import erf


def _spectral_parameters(sigma_0, sigma_1, sigma_2):
    sigma = np.asarray([sigma_0, sigma_1, sigma_2], dtype=float)
    if sigma.shape != (3,) or np.any(~np.isfinite(sigma)) or np.any(sigma <= 0):
        raise ValueError("Spectral moments must be three positive finite scalars")
    gamma = float(sigma[1]**2/(sigma[0]*sigma[2]))
    if not 0 < gamma < 1:
        raise ValueError("BBKS spectral correlation sigma_1^2/(sigma_0 sigma_2) must lie in (0, 1)")
    return np.sqrt(3.)*sigma[1]/sigma[2], gamma


def bbks_curvature_weight(x):
    """BBKS curvature weight f(x), including its stable small-x limit."""
    x = np.asarray(x, dtype=float)
    if np.any(~np.isfinite(x)) or np.any(x < 0):
        raise ValueError("Peak curvature x must be finite and nonnegative")
    x2 = x*x
    regular = ((x**3-3*x)/2*(erf(np.sqrt(5/2)*x)+erf(np.sqrt(5/8)*x))
               +np.sqrt(2/(5*np.pi))*((31/4*x2+8/5)*np.exp(-5/8*x2)
                                      +(x2/2-8/5)*np.exp(-5/2*x2)))
    # The cancellations in the closed expression start at x^8. This Taylor
    # series retains relative accuracy for curvatures near the origin.
    series = (np.sqrt(10/np.pi)*x**8
              *(1215/28672+x2*(-6075/229376+x2*(30375/2883584
                +x2*(-7036875/2099249152+x2*22528125/24427626496)))))
    return np.where(x < .08, series, regular)


def bbks_peak_density(nu, x, *, sigma_0, sigma_1, sigma_2):
    """d^2 n_peak/(d nu d x), in inverse input-length cubed.

    nu=delta/sigma_0 and x=-laplacian(delta)/sigma_2. This expression is the
    peak density; an EPS halo occupation is a separate modeling input.
    """
    radius, gamma = _spectral_parameters(sigma_0, sigma_1, sigma_2)
    nu, x = np.broadcast_arrays(np.asarray(nu, dtype=float), np.asarray(x, dtype=float))
    if np.any(~np.isfinite(nu)) or np.any(nu < 0):
        raise ValueError("Peak height nu must be finite and nonnegative")
    return (np.exp(-nu*nu/2)/(2*np.pi)**2/radius**3*bbks_curvature_weight(x)
            *np.exp(-(x-gamma*nu)**2/(2*(1-gamma*gamma)))
            /np.sqrt(2*np.pi*(1-gamma*gamma)))


def ellipsoidal_collapse_factor(ellipticity, prolateness, *, shape_limit=.26,
                                iterations=64):
    """Lowest root f-1-0.47[5(e^2-p|p|) f^2]^0.615=0.

    Samples with e^2-p|p| >= shape_limit or no positive root receive NaN.
    NaN is a no-collapse sentinel and remains in any formation-fraction
    denominator. The default shape limit 0.26 is part of the adopted model.

    Writing the equation as f-1-C f^a=0, a=1.23, a root exists only when
    C <= (a-1)^(a-1)/a^a. The lowest root lies in [1,a/(a-1)], allowing one
    common, finite bisection bracket for every eligible sample. At the
    critical C the double root is exactly a/(a-1).
    """
    e, p = np.broadcast_arrays(np.asarray(ellipticity, dtype=float),
                               np.asarray(prolateness, dtype=float))
    if np.any(~np.isfinite(e+p)) or np.any(e < 0) or np.any(np.abs(p) > e):
        raise ValueError("Peak shapes require finite e >= 0 and |p| <= e")
    if not np.isfinite(shape_limit) or shape_limit <= 0:
        raise ValueError("shape_limit must be positive and finite")
    if int(iterations) != iterations or iterations < 1:
        raise ValueError("iterations must be a positive integer")
    shape = e*e-p*np.abs(p)
    exponent = 1.23
    coefficient = .47*(5*shape)**.615
    critical = (exponent-1)**(exponent-1)/exponent**exponent
    eligible = (shape < shape_limit) & (coefficient <= critical)
    c = coefficient[eligible]
    low = np.ones(c.shape)
    high = np.full(c.shape, exponent/(exponent-1))
    for _ in range(int(iterations)):
        middle = (low+high)/2
        residual = middle-1-c*middle**exponent
        low, high = np.where(residual < 0, middle, low), np.where(residual < 0, high, middle)
    root = np.full(e.shape, np.nan)
    root[eligible] = (low+high)/2
    return root


@dataclass(frozen=True)
class PeakSamples:
    x: np.ndarray
    nu: np.ndarray
    e: np.ndarray
    p: np.ndarray
    f_ec: np.ndarray
    metadata: dict

    @property
    def samples(self):
        """Five columns x, nu, e, p, f_ec for a portable cache or CLI."""
        return np.column_stack((self.x, self.nu, self.e, self.p, self.f_ec))

    def as_arrays(self):
        """Return the five peak columns, suitable for np.savez."""
        return {"x": self.x, "nu": self.nu, "e": self.e, "p": self.p, "f_ec": self.f_ec}


def sample_bbks_peaks(sigma_0, sigma_1, sigma_2, *, size=10000, seed=None,
                      nu_max=10., x_max=10., n_nu=1001, n_x=1000):
    """Draw a finite positive BBKS grid and conditional peak shapes.

    nu and x are discrete grid samples. The conditional u=p/e has density
    proportional to (1-u^2)(3+u^2)^(-5/2), u in [-1,1], sampled by rejection.
    At fixed u,nu, e^2 follows Gamma(5/2, scale=1/[2.5 nu^2(3+u^2)]).
    Shape sampling is continuous and independent of x at fixed nu in this
    adopted closure. The returned f_ec uses vectorized bisection.
    """
    radius, gamma = _spectral_parameters(sigma_0, sigma_1, sigma_2)
    for value, name, minimum in ((size, "size", 1), (n_nu, "n_nu", 2), (n_x, "n_x", 2)):
        if int(value) != value or value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    if not np.all(np.isfinite([nu_max, x_max])) or min(nu_max, x_max) <= 1e-12:
        raise ValueError("Grid maxima must be finite and greater than 1e-12")
    if seed is not None and (int(seed) != seed or seed < 0):
        raise ValueError("seed must be a nonnegative integer or None")
    size, n_nu, n_x = int(size), int(n_nu), int(n_x)
    rng = np.random.default_rng(seed)
    nu_grid = np.linspace(1e-12, float(nu_max), n_nu)
    x_grid = np.linspace(1e-12, float(x_max), n_x)
    # Common density normalization cancels. Omitting R_*^-3 keeps sampling
    # well-scaled when the chosen length unit makes R_* very small or large.
    probability = (np.exp(-nu_grid[:, None]**2/2)*bbks_curvature_weight(x_grid)[None, :]
                   *np.exp(-(x_grid[None, :]-gamma*nu_grid[:, None])**2/(2*(1-gamma*gamma))))
    if np.any(~np.isfinite(probability)) or np.any(probability < 0) or probability.sum() <= 0:
        raise ValueError("The finite BBKS grid has invalid or zero probability")
    cumulative = np.cumsum(probability.ravel(), dtype=float)
    cumulative /= cumulative[-1]
    indices = np.searchsorted(cumulative, rng.random(size), side="right")
    nu = nu_grid[indices//n_x]
    x = x_grid[indices % n_x]

    u = np.empty(size)
    filled = 0
    while filled < size:
        proposal_count = 2*(size-filled)+64
        proposal = rng.uniform(-1., 1., proposal_count)
        acceptance = (1-proposal**2)*(3/(3+proposal**2))**2.5
        accepted = proposal[rng.random(proposal_count) < acceptance]
        take = min(accepted.size, size-filled)
        u[filled:filled+take] = accepted[:take]
        filled += take
    alpha = 2.5*nu**2*(3+u*u)
    e = np.sqrt(rng.gamma(shape=2.5, scale=1/alpha))
    p = e*u
    fec = ellipsoidal_collapse_factor(e, p)
    metadata = {
        "sampler": "independent discrete BBKS nu,x; exact conditional u rejection and Gamma e^2",
        "size": size, "seed": None if seed is None else int(seed),
        "spectral_moments": [float(sigma_0), float(sigma_1), float(sigma_2)],
        "spectral_gamma": gamma, "correlation_radius_in_input_length_unit": float(radius),
        "nu_grid": {"minimum": 1e-12, "maximum": float(nu_max), "size": n_nu},
        "x_grid": {"minimum": 1e-12, "maximum": float(x_max), "size": n_x},
        "finite_grid_support": "Positive peak heights and curvatures only; tails beyond the maxima are excluded",
        "ellipsoidal_root": "lowest root, vectorized 64-step bisection; shape limit 0.26",
        "no_collapse_sentinel": "NaN f_ec; retain these samples in the collapse fraction denominator",
        "no_collapse_samples": int(np.count_nonzero(~np.isfinite(fec))),
        "native_runtime_calls": 0,
    }
    return PeakSamples(x, nu, e, p, fec, metadata)


def sample_peak_parameters(sigma, *, size=10000, seed=None, **grid_options):
    """Vector-input convenience API returning .samples and .metadata."""
    sigma = np.asarray(sigma, dtype=float)
    if sigma.shape != (3,):
        raise ValueError("sigma must contain exactly sigma_0, sigma_1, sigma_2")
    return sample_bbks_peaks(*sigma, size=size, seed=seed, **grid_options)
