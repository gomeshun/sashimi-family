"""Independent spectrum integrals for cosmological subhalo and cusp inputs.

All wave numbers are in 1/Mpc, masses in Msun and volume power in Mpc**3.
Input spectra are physical model choices. No Galacticus, SASHIMI or CAMB
import is performed by this module.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import interp1d


@dataclass(frozen=True)
class LinearPowerSpectrum:
    k_mpc_inv: np.ndarray
    power_mpc3: np.ndarray
    free_streaming_k_mpc_inv: float | None = 1.06e6

    def __post_init__(self):
        k, p = np.asarray(self.k_mpc_inv, dtype=float), np.asarray(self.power_mpc3, dtype=float)
        if k.ndim != 1 or len(k) < 2 or p.shape != k.shape:
            raise ValueError("A spectrum requires matching one-dimensional k and P arrays")
        if np.any(~np.isfinite(k)) or np.any(~np.isfinite(p)) or np.any(k <= 0) or np.any(p <= 0) or np.any(np.diff(k) <= 0):
            raise ValueError("Spectrum k and P must be finite and positive, with increasing k")
        if self.free_streaming_k_mpc_inv is not None and not (np.isfinite(self.free_streaming_k_mpc_inv) and self.free_streaming_k_mpc_inv > 0):
            raise ValueError("The free-streaming wave number must be positive")
        object.__setattr__(self, "k_mpc_inv", k.copy())
        object.__setattr__(self, "power_mpc3", p.copy())
        logp = np.log(p)
        if self.free_streaming_k_mpc_inv is not None:
            logp = logp-(k/self.free_streaming_k_mpc_inv)**2
        object.__setattr__(self, "_interpolator", interp1d(np.log(k), logp, bounds_error=True))

    @classmethod
    def from_h_units(cls, path, h=.674, free_streaming_k_mpc_inv=1.06e6):
        """Read columns k [h/Mpc], P [(Mpc/h)^3]."""
        k, p = np.loadtxt(path, unpack=True)
        return cls(k*h, p/h**3, free_streaming_k_mpc_inv)

    def power(self, wave_number):
        k = np.asarray(wave_number, dtype=float)
        if np.any(~np.isfinite(k)) or np.any(k <= 0):
            raise ValueError("Requested wave numbers must be finite and positive")
        return np.exp(self._interpolator(np.log(k)))

    def sharp_k_variance(self, mass_msun, mean_matter_density_msun_mpc3, *, alpha=1.8, quadrature_points=1000):
        """Return sigma^2(M) and its negative derivative d sigma^2/dM.

        R=(3M/(4*pi*rho_m))**(1/3), k_cut=alpha/R, and sigma^2
        integrates k^3 P(k)/(2*pi^2) dlnk up to k_cut. The finite input
        lower limit is retained explicitly. The derivative is analytic at
        the upper boundary, with the same interpolated power spectrum.
        """
        m = np.asarray(mass_msun, dtype=float)
        density = float(mean_matter_density_msun_mpc3)
        if np.any(~np.isfinite(m)) or np.any(m <= 0) or not (density > 0 and np.isfinite(density)):
            raise ValueError("Masses and mean density must be finite and positive")
        if not np.isfinite(alpha) or alpha <= 0 or quadrature_points < 3:
            raise ValueError("Require positive alpha and at least three quadrature points")
        kcut = alpha/np.cbrt(3*m/(4*np.pi*density))
        if np.any(kcut < self.k_mpc_inv[0]) or np.any(kcut > self.k_mpc_inv[-1]):
            raise ValueError("The input spectrum must cover every sharp-k cutoff")
        original_shape = m.shape
        cuts = kcut.ravel()
        variance = np.empty(cuts.size)
        for start in range(0, len(cuts), 256):
            stop = min(start+256, len(cuts))
            logk = np.linspace(np.log(self.k_mpc_inv[0]), np.log(cuts[start:stop]), int(quadrature_points))
            k = np.exp(logk)
            integrand = k**3*self.power(k)/(2*np.pi**2)
            variance[start:stop] = simpson(integrand, x=logk, axis=0)
        derivative = -kcut**3*self.power(kcut)/(6*np.pi**2*m)
        return variance.reshape(original_shape), derivative

    def save_variance_table(self, path, mean_matter_density_msun_mpc3, *, logmass_min=-12., logmass_max=17., n_mass=2000, alpha=1.8, quadrature_points=1000):
        logmass = np.linspace(logmass_min, logmass_max, n_mass)
        variance, derivative = self.sharp_k_variance(10.**logmass, mean_matter_density_msun_mpc3,
                                                     alpha=alpha, quadrature_points=quadrature_points)
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(path, log10_mass_msun=logmass, sigma_z0=np.sqrt(variance),
                            dsigma2_dm_z0=derivative)
        return {"log10_mass_msun": logmass, "sigma_z0": np.sqrt(variance), "dsigma2_dm_z0": derivative}


def prompt_spectral_moments(path, *, input_redshift=31., free_streaming_k_mpc_inv=1.06e6,
                            growth_index=.901, k_min=.1, k_max=1e7, quadrature_points=1000):
    """Compute (sigma_0,sigma_1,sigma_2) of the prompt-peak field at a=1.

    The two-column comma-separated input contains k [1/Mpc] and Delta^2 at
    input_redshift. Growth proportional to a**growth_index is the explicit
    small-scale prescription used by the cusp model.
    """
    k, delta2 = np.loadtxt(path, delimiter=",", unpack=True)
    if np.any(k <= 0) or np.any(delta2 <= 0) or np.any(np.diff(k) <= 0):
        raise ValueError("Peak spectrum must have positive increasing k and positive Delta^2")
    if not (input_redshift >= 0 and free_streaming_k_mpc_inv > 0 and 0 < k_min < k_max and quadrature_points >= 3):
        raise ValueError("Invalid peak-spectrum integration settings")
    q = np.geomspace(k_min, k_max, int(quadrature_points))
    logd = interp1d(np.log(k), np.log(delta2), bounds_error=True)(np.log(q))
    logd += 2*growth_index*np.log1p(input_redshift)-(q/free_streaming_k_mpc_inv)**2
    values = np.exp(logd)
    sigma = np.sqrt([simpson(values*q**(2*j), x=np.log(q)) for j in range(3)])
    return np.asarray(sigma)
