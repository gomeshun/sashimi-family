"""Homologous NFW structural response, implemented independently.

The remaining mass identifies an outer Lagrangian shell of the initial
NFW profile.  Heating expands all retained shells by a common factor a.
Thus r_s=a*r_s,0, r_t=a*r_0(m), and rho_s=rho_s,0/a^3.  Stripping removes
outer shells while preserving the interior enclosed-mass function in
Lagrangian coordinates.  At fixed retained mass the self energy is E=W/2,
W proportional to 1/a.  Consequently d ln(a)/dt = P_heat/|E|.

This is a declared homologous virial closure, rather than a calibrated
claim about a tidally heated halo's exact radial shape.  The energy equation
counts supplied heating once, without an additional empirical tidal-track
fit for the same response.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

from .orbital_profiles import TruncatedNFW, nfw_mass_function


def _nfw_f_scalar(x):
    if x < 1e-4:
        return x*x*(0.5+x*(-2/3+x*(3/4+x*(-4/5+x*(5/6+x*(-6/7))))))
    return math.log1p(x)-x/(1+x)


def inverse_nfw_mass_function(target, upper):
    """Monotone, bracketed Newton inversion on 0 <= x <= upper.

    Both the stopping rule and the small-radius evaluation are relative, so
    tiny retained masses preserve accuracy.  The supplied finite upper bound
    avoids an unconstrained exponential inversion for very large targets.
    """
    target, upper = float(target), float(upper)
    if not np.isfinite(target) or target < 0 or not np.isfinite(upper) or upper <= 0:
        raise ValueError("NFW inverse requires a nonnegative finite target and positive upper bound")
    f_upper = _nfw_f_scalar(upper)
    if target > f_upper*(1+2e-13):
        raise ValueError("NFW inverse target exceeds the enclosing shell")
    if target == 0:
        return 0.0
    if target >= f_upper:
        return upper
    if target < 0.2:
        x = min(upper, math.sqrt(2*target)+4*target/3)
    else:
        x = min(upper, math.expm1(min(target+1, 700)))
    lo, hi = 0.0, upper
    for _ in range(64):
        f = _nfw_f_scalar(x)
        if abs(f-target) <= 4e-14*target:
            return x
        if f > target:
            hi = x
        else:
            lo = x
        derivative = x/(1+x)**2
        candidate = x-(f-target)/derivative
        if not lo < candidate < hi:
            candidate = 0.5*(lo+hi)
        if abs(candidate-x) <= 4e-15*x:
            return candidate
        x = candidate
    raise RuntimeError("Bracketed NFW mass inversion failed to converge")


@dataclass(frozen=True)
class EvolvingNFW:
    """Initial truncated NFW sphere plus retained mass and log expansion state."""
    initial_mass_msun: float
    initial_scale_radius_kpc: float
    initial_virial_radius_kpc: float

    def __post_init__(self):
        for name in ("initial_mass_msun", "initial_scale_radius_kpc", "initial_virial_radius_kpc"):
            value = float(getattr(self, name))
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive")
            object.__setattr__(self, name, value)
        object.__setattr__(self, "_initial_c", self.initial_virial_radius_kpc/self.initial_scale_radius_kpc)
        object.__setattr__(self, "_initial_f", _nfw_f_scalar(self._initial_c))

    @property
    def initial_concentration(self):
        return self._initial_c

    @property
    def initial_density_scale_msun_kpc3(self):
        return self.initial_mass_msun/(4*np.pi*self.initial_scale_radius_kpc**3*self._initial_f)

    def lagrangian_radius(self, mass_msun):
        """Initial radius of the shell enclosing the retained bound mass."""
        mass = float(mass_msun)
        if not np.isfinite(mass) or mass <= 0 or mass > self.initial_mass_msun*(1+2e-12):
            raise ValueError("Retained mass must be positive and no greater than the initial mass")
        fraction = min(1., mass/self.initial_mass_msun)
        x = inverse_nfw_mass_function(fraction*self._initial_f, self._initial_c)
        return self.initial_scale_radius_kpc*x

    def profile(self, mass_msun, log_expansion):
        """Construct the physical profile for a positive retained mass and a>=1."""
        log_a = float(log_expansion)
        if not np.isfinite(log_a) or log_a < -2e-12:
            raise ValueError("Log expansion must be finite and nonnegative")
        mass = min(float(mass_msun), self.initial_mass_msun)
        r0 = self.lagrangian_radius(mass_msun)
        try:
            a = math.exp(max(0., log_a))
        except OverflowError as error:
            raise ValueError("Expansion lies beyond the finite profile range") from error
        return TruncatedNFW(mass, a*self.initial_scale_radius_kpc, a*r0)

    @staticmethod
    def log_expansion_rate(profile, qdot):
        """d ln(a)/dt for heating per unit mass dE/dt = r^2*qdot.

        qdot is in Gyr^-3, so the returned expansion rate is in Gyr^-1.
        Nonnegative heating is required by this irreversible expansion
        closure; the orbital heating prescription defines that input.
        """
        qdot = float(qdot)
        if not np.isfinite(qdot) or qdot < 0:
            raise ValueError("The homologous expansion closure requires nonnegative finite heating")
        return profile.mass_msun*profile.mean_square_radius()*qdot/profile.binding_energy()

    @staticmethod
    def half_mass_radius(profile):
        x = inverse_nfw_mass_function(0.5*_nfw_f_scalar(profile.concentration), profile.concentration)
        return profile.scale_radius_kpc*x

    @staticmethod
    def mean_square_radius(profile):
        return profile.mean_square_radius()

    @staticmethod
    def j_factor(profile):
        """Integral rho^2 dV of the smooth truncated NFW sphere, Msun^2/kpc^3."""
        integral = -math.expm1(-3*math.log1p(profile.concentration))/3
        return 4*np.pi*profile.density_scale_msun_kpc3**2*profile.scale_radius_kpc**3*integral

    def density_at_initial_scale(self, profile, *, truncated=True):
        """Density at the fixed initial scale radius, Msun/kpc^3.

        ``truncated=True`` uses the physical sharp-cutoff profile and returns
        zero once that radius lies outside the retained shell.  ``False``
        evaluates the formally continued NFW density as a smooth diagnostic.
        The caller explicitly chooses which enters a disruption criterion.
        """
        radius = self.initial_scale_radius_kpc
        if truncated:
            return profile.density(radius)
        x = radius/profile.scale_radius_kpc
        return profile.density_scale_msun_kpc3/(x*(1+x)**2)

    def to_dict(self):
        return {
            "kind": "homologous_truncated_nfw",
            "initial_mass_msun": self.initial_mass_msun,
            "initial_scale_radius_kpc": self.initial_scale_radius_kpc,
            "initial_virial_radius_kpc": self.initial_virial_radius_kpc,
            "heating_energy_closure": "E=W/2; dln(a)/dt=M*<r^2>*qdot/abs(E)",
            "stripping_closure": "remove outer Lagrangian shells",
        }
