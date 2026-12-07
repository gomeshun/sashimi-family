"""Independent first-order, shell-dependent tidal-heating response.

For an initially spherical NFW halo each Lagrangian shell is assigned a
specific circular-orbit energy -G M_i(<r_i)/(2 r_i).  A cumulative input
Delta E = Q r_i^2 moves a bound shell to r_f = r_i/(1-eta), where
eta = 2 Q r_i^3/(G M_i(<r_i)).  The monotone map conserves enclosed shell
mass.  Shells with eta >= 1 are unbound; the remaining outer shell can also
be removed by tidal stripping.  This first-order circular-shell closure
is explicit and is independent of Galacticus executable or response data.

It differs from an exact collisionless solution: angular momentum mixing,
second-order energy diffusion, and self-consistent non-spherical dynamics
are outside this structural approximation.  Units are kpc, Msun and Gyr;
Q has units Gyr^-2.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property, lru_cache
import math

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq

from .orbital_profiles import (
    G_ORBIT, KM_S_TO_KPC_GYR, NFW_VMAX_X, TruncatedNFW,
    _SphericalGravity, _radius, _scalarize, nfw_mass_function,
)
from .orbital_structure import inverse_nfw_mass_function, _nfw_f_scalar


@lru_cache(maxsize=8)
def _gauss(order=64):
    return leggauss(order)


def _kappa_scalar(x):
    if x == 0:
        return 2.0
    return x*x/((1+x)**2*_nfw_f_scalar(x))


@dataclass(frozen=True)
class EnergyShellNFW:
    initial_mass_msun: float
    initial_scale_radius_kpc: float
    initial_virial_radius_kpc: float

    def __post_init__(self):
        for name in ("initial_mass_msun", "initial_scale_radius_kpc", "initial_virial_radius_kpc"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive")
            object.__setattr__(self, name, value)
        c = self.initial_virial_radius_kpc/self.initial_scale_radius_kpc
        object.__setattr__(self, "_initial_c", c)
        object.__setattr__(self, "_initial_f", _nfw_f_scalar(c))
        object.__setattr__(self, "_mass_scale", self.initial_mass_msun/self._initial_f)
        object.__setattr__(self, "_rho_scale", self._mass_scale/(4*np.pi*self.initial_scale_radius_kpc**3))

    @property
    def initial_concentration(self):
        return self._initial_c

    @property
    def initial_density_scale_msun_kpc3(self):
        return self._rho_scale

    @property
    def outer_shell_binding_q_gyr2(self):
        return G_ORBIT*self.initial_mass_msun/(2*self.initial_virial_radius_kpc**3)

    def lagrangian_radius(self, mass_msun):
        mass = float(mass_msun)
        if not math.isfinite(mass) or mass <= 0 or mass > self.initial_mass_msun*(1+2e-12):
            raise ValueError("Retained mass must be positive and no greater than the initial mass")
        target = min(mass, self.initial_mass_msun)/self._mass_scale
        return self.initial_scale_radius_kpc*inverse_nfw_mass_function(target, self._initial_c)

    @lru_cache(maxsize=256)
    def _mass_limit_details(self, Q):
        Q = float(Q)
        if not math.isfinite(Q) or Q < 0:
            raise ValueError("Cumulative heating Q must be finite and nonnegative")
        if Q <= self.outer_shell_binding_q_gyr2:
            return self.initial_mass_msun, 0.0, self._initial_c
        # log eta = log(2Q rs^3/(G C)) + 3log x - log f(x).
        log_coefficient = math.log(2*Q*self.initial_scale_radius_kpc**3/(G_ORBIT*self._mass_scale))
        def residual(logx):
            x = math.exp(logx)
            return log_coefficient+3*logx-math.log(_nfw_f_scalar(x))
        hi = math.log(self._initial_c)
        lo = min(hi-40., -40.)
        while residual(lo) > 0:
            lo -= 40.
        x = math.exp(brentq(residual, lo, hi, xtol=2e-13, rtol=2e-14))
        mass = self._mass_scale*_nfw_f_scalar(x)
        kappa = _kappa_scalar(x)
        derivative = kappa/(Q*(kappa-3))
        return mass, derivative, x

    def mass_limit(self, Q):
        """Return (bound shell mass cap, d ln(cap mass)/dQ)."""
        mass, derivative, _ = self._mass_limit_details(float(Q))
        return mass, derivative

    def profile(self, mass_msun, Q):
        return ShellProfile(self, mass_msun, Q)

    @staticmethod
    def half_mass_radius(profile):
        return profile.half_mass_radius()

    @staticmethod
    def j_factor(profile):
        return profile.j_factor()

    def density_at_initial_scale(self, profile, *, truncated=True):
        return profile.density(self.initial_scale_radius_kpc, truncated=truncated)

    def to_dict(self):
        return {
            "kind": "first_order_energy_shell_nfw",
            "initial_mass_msun": self.initial_mass_msun,
            "initial_scale_radius_kpc": self.initial_scale_radius_kpc,
            "initial_virial_radius_kpc": self.initial_virial_radius_kpc,
            "shell_response": "r_f=r_i/(1-2Q*r_i^3/(G*M_i)); remove unbound shells",
            "scale_radius_definition": "equivalent NFW rmax/2.162581587",
            "virial_radius_definition": "fixed initial reference; distinct from outer truncation",
        }


class ShellProfile(_SphericalGravity):
    """Mass-conserving heated NFW shells truncated at a retained initial shell."""
    def __init__(self, structure, mass_msun, Q):
        self.structure = structure
        self.Q = float(Q)
        cap, _, cap_x = structure._mass_limit_details(self.Q)
        mass = float(mass_msun)
        if not math.isfinite(mass) or mass <= 0 or mass > cap*(1+2e-10):
            raise ValueError("Shell profile mass must be positive and at or below the heating bound-mass cap")
        self.mass_msun = min(mass, cap)
        self._rs = structure.initial_scale_radius_kpc
        self._C = structure._mass_scale
        self._rho_s = structure._rho_scale
        self._coefficient = 2*self.Q*self._rs**3/(G_ORBIT*self._C)
        self._at_cap = self.Q >= structure.outer_shell_binding_q_gyr2 and math.isclose(self.mass_msun, cap, rel_tol=2e-13)
        if self._at_cap:
            self._outer_x = cap_x
        else:
            self._outer_x = inverse_nfw_mass_function(self.mass_msun/self._C, structure._initial_c)
        self.outer_initial_radius_kpc = self._rs*self._outer_x
        self.virial_radius_kpc = structure.initial_virial_radius_kpc
        self.truncation_radius_kpc = math.inf if self._at_cap else self.map_radius(self.outer_initial_radius_kpc)

    def _eta_scalar(self, x):
        if x == 0 or self.Q == 0:
            return 0.0
        return self._coefficient*x**3/_nfw_f_scalar(x)

    def _eta(self, x):
        x = np.asarray(x, dtype=float)
        result = np.zeros_like(x)
        if self.Q > 0:
            np.divide(self._coefficient*x**3, np.asarray(nfw_mass_function(x)), out=result, where=x > 0)
        return result

    def initial_mass_at_radius(self, initial_radius_kpc):
        return _scalarize(self._C*np.asarray(nfw_mass_function(_radius(initial_radius_kpc)/self._rs)))

    def lagrangian_radius_for_mass(self, mass_msun):
        return self.structure.lagrangian_radius(mass_msun)

    def map_radius(self, initial_radius_kpc):
        radius = _radius(initial_radius_kpc)
        if radius.ndim == 0:
            ri = float(radius)
            eta = self._eta_scalar(ri/self._rs)
            if self._at_cap and math.isclose(ri, self.outer_initial_radius_kpc, rel_tol=2e-13):
                return math.inf
            return ri/(1-eta) if eta < 1 else math.inf
        eta = self._eta(radius/self._rs)
        result = np.full_like(radius, np.inf)
        np.divide(radius, 1-eta, out=result, where=eta < 1)
        if self._at_cap:
            result[np.isclose(radius, self.outer_initial_radius_kpc, rtol=2e-13, atol=0)] = np.inf
        return result

    def _x_for_radius_scalar(self, radius, *, truncated=True):
        if radius == 0:
            return 0.0
        if truncated and radius >= self.truncation_radius_kpc:
            return self._outer_x
        if self.Q == 0:
            return min(radius/self._rs, self._outer_x) if truncated else radius/self._rs
        upper = min(radius/self._rs, self._outer_x) if truncated else radius/self._rs
        if not truncated and upper > self._outer_x and self._at_cap:
            upper = self._outer_x
        inv_radius = self._rs/radius
        def residual(x):
            return inv_radius*x+self._eta_scalar(x)-1
        if residual(upper) <= 0:
            return upper
        return brentq(residual, 0., upper, xtol=1e-300, rtol=4e-14, maxiter=250)

    def mass(self, radius_kpc):
        radius = _radius(radius_kpc)
        result = np.empty_like(radius)
        for index in np.ndindex(radius.shape):
            r = float(radius[index])
            if r >= self.truncation_radius_kpc:
                result[index] = self.mass_msun
            else:
                x = self._x_for_radius_scalar(r)
                result[index] = self._C*_nfw_f_scalar(x)
        return _scalarize(result)

    def density(self, radius_kpc, *, truncated=True):
        radius = _radius(radius_kpc, zero=False)
        result = np.empty_like(radius)
        for index in np.ndindex(radius.shape):
            r = float(radius[index])
            if truncated and r >= self.truncation_radius_kpc:
                result[index] = 0.0
                continue
            x = self._x_for_radius_scalar(r, truncated=truncated)
            # Use the exactly known map ratio rather than subtracting eta~1.
            one_minus_eta = min(1., self._rs*x/r)
            eta = 1-one_minus_eta
            denominator = 1+eta*(2-_kappa_scalar(x))
            result[index] = self._rho_s/(x*(1+x)**2)*one_minus_eta**4/denominator
        return _scalarize(result)

    def _integral_t(self, lower_x, *, energy=False, order=64):
        """Integral (1-eta) dt, optionally times f(x), t=x/(1+x)."""
        lo, hi = lower_x/(1+lower_x), self._outer_x/(1+self._outer_x)
        if hi <= lo:
            return 0.0
        nodes, weights = _gauss(order)
        t = lo+0.5*(hi-lo)*(nodes+1)
        x = t/(1-t)
        integrand = np.maximum(0., 1-self._eta(x))
        if energy:
            integrand *= np.asarray(nfw_mass_function(x))
        return 0.5*(hi-lo)*float(np.dot(weights, integrand))

    def potential(self, radius_kpc):
        radius = _radius(radius_kpc)
        result = np.empty_like(radius)
        for index in np.ndindex(radius.shape):
            r = float(radius[index])
            if r >= self.truncation_radius_kpc:
                result[index] = -G_ORBIT*self.mass_msun/r
                continue
            x = self._x_for_radius_scalar(r)
            inner = 0. if r == 0 else self._C*_nfw_f_scalar(x)/r
            result[index] = -G_ORBIT*(inner+self._C/self._rs*self._integral_t(x))
        return _scalarize(result)

    @cached_property
    def _maximum(self):
        upper = min(NFW_VMAX_X, self._outer_x)
        def derivative(x):
            return _kappa_scalar(x)-1-2*self._eta_scalar(x)
        if derivative(upper) >= 0:
            x = upper
        else:
            x = brentq(derivative, 0., upper, xtol=1e-300, rtol=4e-14)
        radius = self.map_radius(x*self._rs)
        velocity2 = G_ORBIT*self._C*_nfw_f_scalar(x)/radius
        return radius, math.sqrt(velocity2)/KM_S_TO_KPC_GYR

    @property
    def rmax_kpc(self):
        return self._maximum[0]

    @property
    def vmax_km_s(self):
        return self._maximum[1]

    @property
    def scale_radius_kpc(self):
        """Equivalent NFW scale from rmax; actual heated shape is shell dependent."""
        return self.rmax_kpc/NFW_VMAX_X

    @property
    def density_scale_msun_kpc3(self):
        """Equivalent NFW scale density fitted to the actual (vmax,rmax)."""
        v2 = (self.vmax_km_s*KM_S_TO_KPC_GYR)**2
        return v2*NFW_VMAX_X/(4*np.pi*G_ORBIT*self.scale_radius_kpc**2*_nfw_f_scalar(NFW_VMAX_X))

    @property
    def concentration(self):
        return self.truncation_radius_kpc/self.scale_radius_kpc

    def half_mass_radius(self):
        return self.map_radius(self.lagrangian_radius_for_mass(0.5*self.mass_msun))

    def j_factor(self, *, order=64):
        nodes, weights = _gauss(order)
        hi = self._outer_x/(1+self._outer_x)
        t = 0.5*hi*(nodes+1)
        x = t/(1-t)
        f = np.asarray(nfw_mass_function(x))
        eta = self._eta(x)
        kappa = x*x/((1+x)**2*f)
        integrand = (1-t)**2*np.maximum(0., 1-eta)**4/(1+eta*(2-kappa))
        dimensionless = 0.5*hi*float(np.dot(weights, integrand))
        return 4*np.pi*self._rho_s**2*self._rs**3*dimensionless

    def potential_energy(self, *, order=64):
        return -G_ORBIT*self._C**2/self._rs*self._integral_t(0., energy=True, order=order)

    def binding_energy(self):
        """Positive -W/2 diagnostic; shell heating uses its Lagrangian energies."""
        return -0.5*self.potential_energy()

    @cached_property
    def _unheated(self):
        return TruncatedNFW(self.mass_msun, self._rs, self.outer_initial_radius_kpc)

    def velocity_dispersion(self, radius_kpc):
        """Isotropic Jeans moment of the mapped density, with zero outer pressure."""
        if self.Q == 0:
            return self._unheated.velocity_dispersion(radius_kpc)
        radius = _radius(radius_kpc)
        result = np.zeros_like(radius)
        nodes, weights = _gauss(64)
        for index in np.ndindex(radius.shape):
            r = float(radius[index])
            if r == 0 or r >= self.truncation_radius_kpc:
                continue
            lower = self._x_for_radius_scalar(r)
            one_minus_eta = min(1., self._rs*lower/r)
            if self._at_cap and one_minus_eta < 1e-8:
                # rho~r^-4, M~M_total => sigma_r^2=G*M/(5*r).
                result[index] = math.sqrt(G_ORBIT*self.mass_msun/(5*r))
                continue
            loglo, loghi = math.log(lower), math.log(self._outer_x)
            if loghi <= loglo:
                continue
            logx = loglo+0.5*(loghi-loglo)*(nodes+1)
            x = np.exp(logx)
            ratio4 = (np.maximum(0., 1-self._eta(x))/one_minus_eta)**4
            integrand = np.asarray(nfw_mass_function(x))/(x*x*(1+x)**2)*ratio4
            integral = 0.5*(loghi-loglo)*float(np.dot(weights, integrand))
            denominator = 1+(1-one_minus_eta)*(2-_kappa_scalar(lower))
            sigma2 = G_ORBIT*self._C/self._rs*lower*(1+lower)**2*denominator*integral
            result[index] = math.sqrt(max(0., sigma2))
        return _scalarize(result)

    def to_dict(self):
        return {**self.structure.to_dict(), "mass_msun": self.mass_msun, "Q_gyr2": self.Q,
                "truncation_radius_kpc": None if math.isinf(self.truncation_radius_kpc) else self.truncation_radius_kpc}
