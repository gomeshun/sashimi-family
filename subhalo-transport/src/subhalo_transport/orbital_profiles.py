"""Independent spherical gravity and internal NFW profiles for orbital transport.

Units are kpc, Msun and Gyr.  Vector velocities and velocity dispersions are
therefore in kpc/Gyr; the isothermal constructor explicitly accepts km/s.
No native solver, response table or cosmological catalogue is used here.

NFW density: Navarro, Frenk & White (1997), ApJ 490, 493,
https://arxiv.org/abs/astro-ph/9611107.  The host velocity dispersion solves
the isotropic spherical Jeans equation with rho*sigma_r**2 -> 0 at infinity.
An untruncated NFW halo has finite potential but logarithmically divergent
mass.  Its virial mass labels the normalization at the supplied r_vir.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math
from typing import Protocol

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import cumulative_simpson, quad
from scipy.interpolate import PchipInterpolator

# SI definitions, explicit so numerical comparisons can account for constants.
SECONDS_PER_GYR = 3.15576e16
METRES_PER_KPC = 3.0856775814913673e19
SOLAR_MASS_KG = 1.98847e30
G_SI = 6.67430e-11
KM_S_TO_KPC_GYR = 1000.0 * SECONDS_PER_GYR / METRES_PER_KPC
G_ORBIT = G_SI * SOLAR_MASS_KG * SECONDS_PER_GYR**2 / METRES_PER_KPC**3
NFW_VMAX_X = 2.1625815870646098


def _positive(value, name, *, allow_zero=False):
    value = float(value)
    if not np.isfinite(value) or value < 0 or (value == 0 and not allow_zero):
        raise ValueError(f"{name} must be finite and {'nonnegative' if allow_zero else 'positive'}")
    return value


def _radius(radius, *, zero=True):
    r = np.asarray(radius, dtype=float)
    if r.ndim == 0:
        value = float(r)
        invalid = not math.isfinite(value) or value < 0 or (not zero and value == 0)
    else:
        invalid = np.any(~np.isfinite(r)) or np.any(r < 0) or (not zero and np.any(r == 0))
    if invalid:
        raise ValueError("Radius must be finite and " + ("nonnegative" if zero else "positive"))
    return r


def _scalarize(value):
    value = np.asarray(value)
    return float(value) if value.ndim == 0 else value


def nfw_mass_function(x):
    """f(x) = ln(1+x) - x/(1+x), accurate down to the NFW centre."""
    x = _radius(x)
    if x.ndim == 0:
        value = float(x)
        if value < 1e-4:
            return value*value*(0.5+value*(-2/3+value*(3/4+value*(-4/5+value*(5/6+value*(-6/7))))))
        return math.log1p(value)-value/(1+value)
    regular = np.log1p(x) - x / (1 + x)
    series = x*x*(0.5+x*(-2/3+x*(3/4+x*(-4/5+x*(5/6+x*(-6/7))))))
    return _scalarize(np.where(x < 1e-4, series, regular))


def _log1p_over_x(x):
    x = np.asarray(x, dtype=float)
    result = np.ones_like(x)
    np.divide(np.log1p(x), x, out=result, where=x != 0)
    return result


class SphericalHost(Protocol):
    virial_radius_kpc: float
    def mass(self, radius_kpc): ...
    def density(self, radius_kpc): ...
    def potential(self, radius_kpc): ...
    def acceleration(self, position_kpc): ...
    def tidal_tensor(self, position_kpc): ...
    def velocity_dispersion(self, radius_kpc): ...
    def to_dict(self): ...


class _SphericalGravity:
    """Force and its spatial derivative from the same enclosed mass law."""
    def acceleration(self, position_kpc):
        position = np.asarray(position_kpc, dtype=float)
        if position.shape[-1:] != (3,) or np.any(~np.isfinite(position)):
            raise ValueError("Positions must have shape (..., 3) and finite entries")
        if position.shape == (3,):
            radius = math.sqrt(float(np.dot(position, position)))
            if radius == 0:
                raise ValueError("Singular spherical profiles require a nonzero orbital radius")
            return (-G_ORBIT*float(self.mass(radius))/radius**3)*position
        radius = np.linalg.norm(position, axis=-1)
        if np.any(radius == 0):
            raise ValueError("Singular spherical profiles require a nonzero orbital radius")
        return -G_ORBIT*np.asarray(self.mass(radius))[..., None]*position/radius[..., None]**3

    def tidal_tensor(self, position_kpc):
        """T_ij = d a_i / d x_j, in Gyr^-2; radial stretching is positive."""
        position = np.asarray(position_kpc, dtype=float)
        if position.shape[-1:] != (3,) or np.any(~np.isfinite(position)):
            raise ValueError("Positions must have shape (..., 3) and finite entries")
        if position.shape == (3,):
            radius = math.sqrt(float(np.dot(position, position)))
            if radius == 0:
                raise ValueError("Singular spherical profiles require a nonzero orbital radius")
            tangential = -G_ORBIT*float(self.mass(radius))/radius**3
            anisotropic = -3*tangential-4*np.pi*G_ORBIT*float(self.density(radius))
            return tangential*np.eye(3)+(anisotropic/radius**2)*np.outer(position, position)
        radius = np.linalg.norm(position, axis=-1)
        if np.any(radius == 0):
            raise ValueError("Singular spherical profiles require a nonzero orbital radius")
        unit = position/radius[..., None]
        tangential = -G_ORBIT*np.asarray(self.mass(radius))/radius**3
        anisotropic = -3*tangential-4*np.pi*G_ORBIT*np.asarray(self.density(radius))
        return tangential[..., None, None]*np.eye(3)+anisotropic[..., None, None]*unit[..., :, None]*unit[..., None, :]

    def circular_velocity(self, radius_kpc):
        r = _radius(radius_kpc, zero=False)
        return _scalarize(np.sqrt(G_ORBIT*np.asarray(self.mass(r))/r))


@dataclass(frozen=True)
class PointMassHost(_SphericalGravity):
    """Kepler host; positive softening explicitly selects a Plummer sphere."""
    mass_msun: float
    virial_radius_kpc: float = 1.0
    softening_kpc: float = 0.0

    def __post_init__(self):
        for field in ("mass_msun", "virial_radius_kpc"):
            object.__setattr__(self, field, _positive(getattr(self, field), field))
        object.__setattr__(self, "softening_kpc", _positive(self.softening_kpc, "softening_kpc", allow_zero=True))

    def mass(self, radius_kpc):
        r = _radius(radius_kpc)
        if self.softening_kpc == 0:
            return _scalarize(np.full_like(r, self.mass_msun))
        return _scalarize(self.mass_msun*r**3/(r*r+self.softening_kpc**2)**1.5)

    def density(self, radius_kpc):
        r = _radius(radius_kpc)
        if self.softening_kpc == 0:
            return _scalarize(np.zeros_like(r))  # The delta function is at r=0.
        return _scalarize(3*self.mass_msun*self.softening_kpc**2/(4*np.pi*(r*r+self.softening_kpc**2)**2.5))

    def potential(self, radius_kpc):
        r = _radius(radius_kpc, zero=self.softening_kpc > 0)
        return _scalarize(-G_ORBIT*self.mass_msun/np.sqrt(r*r+self.softening_kpc**2))

    def acceleration(self, position_kpc):
        if self.softening_kpc == 0:
            return super().acceleration(position_kpc)
        position = np.asarray(position_kpc, dtype=float)
        if position.shape[-1:] != (3,) or np.any(~np.isfinite(position)):
            raise ValueError("Positions must have shape (..., 3) and finite entries")
        radius2 = np.sum(position*position, axis=-1)
        return -G_ORBIT*self.mass_msun*position/(radius2+self.softening_kpc**2)[..., None]**1.5

    def tidal_tensor(self, position_kpc):
        if self.softening_kpc == 0:
            return super().tidal_tensor(position_kpc)
        position = np.asarray(position_kpc, dtype=float)
        if position.shape[-1:] != (3,) or np.any(~np.isfinite(position)):
            raise ValueError("Positions must have shape (..., 3) and finite entries")
        s2 = np.sum(position*position, axis=-1)+self.softening_kpc**2
        return G_ORBIT*self.mass_msun*(3*position[..., :, None]*position[..., None, :]/s2[..., None, None]**2.5-np.eye(3)/s2[..., None, None]**1.5)

    def velocity_dispersion(self, radius_kpc):
        r = _radius(radius_kpc)
        if self.softening_kpc == 0:
            return _scalarize(np.zeros_like(r))
        return _scalarize(np.sqrt(G_ORBIT*self.mass_msun/(6*np.sqrt(r*r+self.softening_kpc**2))))

    def to_dict(self):
        return {"kind": "point_mass", "mass_msun": self.mass_msun, "virial_radius_kpc": self.virial_radius_kpc, "softening_kpc": self.softening_kpc}


@dataclass(frozen=True)
class IsothermalHost(_SphericalGravity):
    """Singular isothermal sphere, extending beyond the reference virial radius.

    Potential is zero at r_vir; this is an additive convention.  Density and
    velocity dispersion belong to the same self-gravitating mass profile.
    """
    circular_velocity_km_s: float
    virial_radius_kpc: float

    def __post_init__(self):
        for field in ("circular_velocity_km_s", "virial_radius_kpc"):
            object.__setattr__(self, field, _positive(getattr(self, field), field))

    @property
    def velocity_kpc_gyr(self):
        return self.circular_velocity_km_s*KM_S_TO_KPC_GYR

    @property
    def mass_msun(self):
        return self.velocity_kpc_gyr**2*self.virial_radius_kpc/G_ORBIT

    def mass(self, radius_kpc):
        return _scalarize(self.velocity_kpc_gyr**2*_radius(radius_kpc)/G_ORBIT)

    def density(self, radius_kpc):
        r = _radius(radius_kpc, zero=False)
        return _scalarize(self.velocity_kpc_gyr**2/(4*np.pi*G_ORBIT*r*r))

    def potential(self, radius_kpc):
        r = _radius(radius_kpc, zero=False)
        return _scalarize(self.velocity_kpc_gyr**2*np.log(r/self.virial_radius_kpc))

    def velocity_dispersion(self, radius_kpc):
        r = _radius(radius_kpc)
        return _scalarize(np.full_like(r, self.velocity_kpc_gyr/np.sqrt(2)))

    def to_dict(self):
        return {"kind": "isothermal", "circular_velocity_km_s": self.circular_velocity_km_s, "virial_radius_kpc": self.virial_radius_kpc}


@lru_cache(maxsize=1)
def _nfw_jeans_table():
    """Dimensionless sigma^2 on log radius; reverse quadrature avoids cancellation."""
    logx = np.linspace(np.log(1e-9), np.log(1e8), 8193)
    x = np.exp(logx)
    integrand = np.asarray(nfw_mass_function(x))/(x*x*(1+x)**2)
    # Integral from x_max to infinity; relative remainder is O(1/x_max).
    tail = (np.log(x[-1])/4-3/16)/x[-1]**4
    integral = cumulative_simpson(integrand[::-1], x=-logx[::-1], initial=0)[::-1]+tail
    dimensionless = x*(1+x)**2*integral
    return PchipInterpolator(logx, np.log(dimensionless), extrapolate=False), logx[[0, -1]]


def _nfw_jeans_dimensionless_scalar(x):
    # Used only outside the tabulated dynamic range; integration is in log r.
    if x == 0:
        return 0.0
    if x >= 1e8:
        return (np.log(x)/4-3/16)/x
    low, high = np.log(x), np.log(1e8)
    def integrand(logt):
        t = np.exp(logt)
        return nfw_mass_function(t)/(t*t*(1+t)**2)
    value = quad(integrand, low, high, epsabs=1e-11, epsrel=2e-10, limit=200)[0]
    return x*(1+x)**2*value


@dataclass(frozen=True)
class NFWHost(_SphericalGravity):
    """NFW host normalized to mass_msun inside virial_radius_kpc."""
    mass_msun: float
    concentration: float
    virial_radius_kpc: float

    def __post_init__(self):
        for field in ("mass_msun", "concentration", "virial_radius_kpc"):
            object.__setattr__(self, field, _positive(getattr(self, field), field))
        object.__setattr__(self, "_mass_scale", self.mass_msun/nfw_mass_function(self.concentration))
        _nfw_jeans_table()

    @property
    def scale_radius_kpc(self):
        return self.virial_radius_kpc/self.concentration

    @property
    def density_scale_msun_kpc3(self):
        return self._mass_scale/(4*np.pi*self.scale_radius_kpc**3)

    def mass(self, radius_kpc):
        x = _radius(radius_kpc)/self.scale_radius_kpc
        return _scalarize(self._mass_scale*np.asarray(nfw_mass_function(x)))

    def density(self, radius_kpc):
        x = _radius(radius_kpc, zero=False)/self.scale_radius_kpc
        return _scalarize(self.density_scale_msun_kpc3/(x*(1+x)**2))

    def potential(self, radius_kpc):
        x = _radius(radius_kpc)/self.scale_radius_kpc
        return _scalarize(-G_ORBIT*self._mass_scale/self.scale_radius_kpc*_log1p_over_x(x))

    def velocity_dispersion(self, radius_kpc):
        x = _radius(radius_kpc)/self.scale_radius_kpc
        scalar = x.ndim == 0
        xa = np.atleast_1d(x)
        table, limits = _nfw_jeans_table()
        result = np.zeros_like(xa)
        inside = (xa >= np.exp(limits[0])) & (xa <= np.exp(limits[1]))
        result[inside] = np.exp(table(np.log(xa[inside])))
        outside = np.flatnonzero(~inside)
        flat_x, flat_r = xa.ravel(), result.ravel()
        for i in outside:
            flat_r[i] = _nfw_jeans_dimensionless_scalar(float(flat_x[i]))
        result = np.sqrt(G_ORBIT*self._mass_scale/self.scale_radius_kpc*result)
        return float(result[0]) if scalar else result

    def to_dict(self):
        return {"kind": "nfw", "mass_msun": self.mass_msun, "concentration": self.concentration, "virial_radius_kpc": self.virial_radius_kpc}


@dataclass(frozen=True)
class TruncatedNFW(_SphericalGravity):
    """Sharp finite NFW sphere; input mass is the mass inside r_truncation.

    This profile is an explicit structural closure.  A sharp outer truncation
    alone does not specify a full collisionless distribution function.
    """
    mass_msun: float
    scale_radius_kpc: float
    truncation_radius_kpc: float

    def __post_init__(self):
        for field in ("mass_msun", "scale_radius_kpc", "truncation_radius_kpc"):
            object.__setattr__(self, field, _positive(getattr(self, field), field))
        object.__setattr__(self, "_mass_scale", self.mass_msun/nfw_mass_function(self.truncation_radius_kpc/self.scale_radius_kpc))

    @property
    def concentration(self):
        return self.truncation_radius_kpc/self.scale_radius_kpc

    @property
    def virial_radius_kpc(self):
        return self.truncation_radius_kpc

    @property
    def density_scale_msun_kpc3(self):
        return self._mass_scale/(4*np.pi*self.scale_radius_kpc**3)

    def mass(self, radius_kpc):
        x = np.minimum(_radius(radius_kpc)/self.scale_radius_kpc, self.concentration)
        return _scalarize(self._mass_scale*np.asarray(nfw_mass_function(x)))

    def density(self, radius_kpc):
        r = _radius(radius_kpc, zero=False)
        x = r/self.scale_radius_kpc
        return _scalarize(np.where(r < self.truncation_radius_kpc, self.density_scale_msun_kpc3/(x*(1+x)**2), 0.0))

    def potential(self, radius_kpc):
        r = _radius(radius_kpc)
        x = r/self.scale_radius_kpc
        inside = -G_ORBIT*self._mass_scale/self.scale_radius_kpc*(_log1p_over_x(x)-1/(1+self.concentration))
        outside = np.zeros_like(r)
        np.divide(-G_ORBIT*self.mass_msun, r, out=outside, where=r > 0)
        return _scalarize(np.where(r <= self.truncation_radius_kpc, inside, outside))

    def velocity_dispersion(self, radius_kpc):
        """Isotropic Jeans moment with rho*sigma_r^2=0 at the outer edge.

        Outside the sphere the local density and this local dispersion are
        both zero.  Near the edge a direct bounded quadrature avoids the
        subtraction of nearly equal infinite-halo pressure integrals.
        """
        x = _radius(radius_kpc)/self.scale_radius_kpc
        result = np.zeros_like(np.atleast_1d(x))
        xx = np.atleast_1d(x)
        c = self.concentration
        outer = (xx >= 0.5*c) & (xx < c)
        inner = (xx > 0) & (xx < 0.5*c)
        if np.any(outer):
            nodes, weights = _gauss16()
            lo = xx[outer]
            t = lo[:, None]+0.5*(c-lo[:, None])*(nodes+1)
            integral = 0.5*(c-lo)*np.sum(weights*np.asarray(nfw_mass_function(t))/(t**3*(1+t)**2), axis=-1)
            result[outer] = lo*(1+lo)**2*integral
        if np.any(inner):
            table, limits = _nfw_jeans_table()
            def pressure_integral(t):
                if np.exp(limits[0]) <= t <= np.exp(limits[1]):
                    sigma2 = float(np.exp(table(np.log(t))))
                else:
                    sigma2 = _nfw_jeans_dimensionless_scalar(float(t))
                return sigma2/(t*(1+t)**2)
            boundary = pressure_integral(c)
            for index in np.flatnonzero(inner):
                value = float(xx.ravel()[index])
                result.ravel()[index] = value*(1+value)**2*max(0., pressure_integral(value)-boundary)
        result = np.sqrt(G_ORBIT*self._mass_scale/self.scale_radius_kpc*result)
        return float(result[0]) if x.ndim == 0 else result

    @property
    def rmax_kpc(self):
        return min(NFW_VMAX_X*self.scale_radius_kpc, self.truncation_radius_kpc)

    @property
    def vmax_km_s(self):
        return np.sqrt(G_ORBIT*self.mass(self.rmax_kpc)/self.rmax_kpc)/KM_S_TO_KPC_GYR

    def potential_energy(self):
        """Self gravitational energy W=-4*pi*G integral rho(r)*M(r)*r dr."""
        c = self.concentration
        if c < 0.01:
            nodes, weights = _gauss16()
            x = 0.5*c*(nodes+1)
            integral = 0.5*c*np.sum(weights*np.asarray(nfw_mass_function(x))/(1+x)**2)
        else:
            integral = 0.5-np.log1p(c)/(1+c)-0.5/(1+c)**2
        return -G_ORBIT*self._mass_scale**2/self.scale_radius_kpc*float(integral)

    def binding_energy(self):
        """Positive |E|=-W/2 for an isolated, zero-surface-pressure virial closure."""
        return -0.5*self.potential_energy()

    def mean_square_radius(self):
        """Mass-weighted <r^2>, in kpc^2, useful for spherical impulse heating."""
        c = self.concentration
        if c < 0.03:
            nodes, weights = _gauss16()
            x = 0.5*c*(nodes+1)
            integral = 0.5*c*np.sum(weights*x**3/(1+x)**2)
        else:
            integral = 0.5*c*c-2*c+3*np.log1p(c)-c/(1+c)
        return self.scale_radius_kpc**2*float(integral)/nfw_mass_function(c)

    def to_dict(self):
        return {"kind": "truncated_nfw", "mass_msun": self.mass_msun, "scale_radius_kpc": self.scale_radius_kpc, "truncation_radius_kpc": self.truncation_radius_kpc}


@lru_cache(maxsize=1)
def _gauss16():
    return leggauss(16)


def host_from_dict(spec):
    """Construct an independent host from its JSON-safe parameter dictionary."""
    pars = dict(spec)
    kind = pars.pop("kind")
    classes = {"point_mass": PointMassHost, "isothermal": IsothermalHost, "nfw": NFWHost}
    try:
        cls = classes[kind]
    except KeyError as error:
        raise ValueError(f"Unknown host profile {kind!r}") from error
    return cls(**pars)
