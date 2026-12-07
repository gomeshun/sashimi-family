"""Standalone cosmological quadrature populations, with no native runtime call.

Prescriptions: Correa et al. (2015) concentrations and mass assembly, Ludlow
et al. (2016) variance fit, Yang et al. (2011) EPS source, and the stripping /
profile fits used by Hiroshima, Ando & Ishiyama (2018). Formula conventions
are matched to SASHIMI-C commit 7a42a167fdbb91ad92a32285ce6de97280f34fc5.
The mass equation is integrated independently using a vectorized log-mass
DOP853 solve, with one unit-interval coordinate for all accretion cohorts.

Formula adaptations from SASHIMI-C are covered by its MIT license:
Copyright (c) 2026 Shin'ichiro Ando
Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, and to permit persons to whom the Software is furnished to
do so, subject to the following conditions:
The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.
THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
from pathlib import Path

import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.integrate import simpson, solve_ivp
from scipy.interpolate import interp1d
from scipy.special import gammainc, hyp2f1

from .observables import WeightedPopulation


G_KPC_KMS2_MSUN = 6.6742e-8 * 1.988e33 / (3.086e21 * 1e10)
SECONDS_PER_GYR = 3.15576e16
KM_PER_KPC = 3.086e16


def nfw_f(x):
    """NFW enclosed-mass function, with a stable small-radius expansion."""
    x = np.asarray(x, dtype=float)
    regular = np.log1p(x)-x/(1+x)
    series = x*x*(0.5+x*(-2/3+x*(3/4+x*(-4/5+x*(5/6)))))
    return np.where(x < 1e-4, series, regular)


def inverse_nfw_f(value, method="exact"):
    """Invert f(c_t), preserving the legacy 1000-node option for parity."""
    target = np.asarray(value, dtype=float)
    if np.any(~np.isfinite(target)) or np.any(target < 0):
        raise ValueError("NFW mass ratios must be finite and nonnegative")
    if method in ("legacy", "legacy_linear"):
        c = np.linspace(0, 100, 1000)
        legacy_f = np.log(1+c)-c/(1+c)
        return interp1d(legacy_f, c, bounds_error=False, fill_value="extrapolate")(target)
    if method != "exact":
        raise ValueError("ct_method must be 'exact' or 'legacy_linear'")
    if np.any(target > 700):
        raise ValueError("Requested truncation exceeds the finite floating-point range")
    lo = np.zeros_like(target)
    hi = np.where(target < 1, 2*np.sqrt(2*target)+4*target, np.expm1(target+1))
    for _ in range(80):
        mid = (lo+hi)/2
        below = nfw_f(mid) < target
        lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
    return (lo+hi)/2


@dataclass(frozen=True)
class CosmologyParameters:
    omega_m: float = 0.315
    omega_b: float = 0.049
    h: float = 0.674

    def __post_init__(self):
        if not (0 < self.omega_m < 1 and 0 <= self.omega_b < self.omega_m and self.h > 0):
            raise ValueError("Use finite physical flat-LCDM parameters")
        if not np.all(np.isfinite([self.omega_m, self.omega_b, self.h])):
            raise ValueError("Cosmology parameters must be finite")


@dataclass
class VarianceTable:
    """Shared primordial-input table; it contains no evolved halo responses.

    sigma0 is dimensionless and dvariance_dm is d(sigma0**2)/d(M/Msun).
    Cubic interpolation in log10 mass follows the reference input convention.
    """
    mass_msun: np.ndarray
    sigma0: np.ndarray
    dvariance_dm: np.ndarray
    metadata: dict = field(default_factory=dict)

    def __post_init__(self):
        self.mass_msun = np.asarray(self.mass_msun, dtype=float).copy()
        self.sigma0 = np.asarray(self.sigma0, dtype=float).copy()
        self.dvariance_dm = np.asarray(self.dvariance_dm, dtype=float).copy()
        if self.mass_msun.ndim != 1 or len(self.mass_msun) < 4:
            raise ValueError("A variance table needs at least four mass points")
        if self.sigma0.shape != self.mass_msun.shape or self.dvariance_dm.shape != self.mass_msun.shape:
            raise ValueError("Variance-table arrays must have matching shapes")
        if (np.any(~np.isfinite(self.mass_msun)) or np.any(self.mass_msun <= 0) or
                np.any(np.diff(self.mass_msun) <= 0) or np.any(~np.isfinite(self.sigma0)) or
                np.any(self.sigma0 <= 0) or np.any(~np.isfinite(self.dvariance_dm)) or
                np.any(self.dvariance_dm > 0)):
            raise ValueError("Variance inputs must be finite, positive sigma and nonincreasing variance")
        self._sigma = interp1d(np.log10(self.mass_msun), self.sigma0, kind="cubic", bounds_error=True)
        self._derivative = interp1d(np.log10(self.mass_msun), self.dvariance_dm, kind="cubic", bounds_error=True)

    @classmethod
    def from_npz(cls, path):
        path = Path(path)
        with np.load(path, allow_pickle=False) as data:
            mass = data["mass_msun"] if "mass_msun" in data else 10.**data["log10_mass_msun"]
            sigma = data["sigma0"] if "sigma0" in data else data["sigma_z0"]
            derivative = data["dvariance_dm"] if "dvariance_dm" in data else data["dsigma2_dm_z0"]
            return cls(mass, sigma, derivative,
                       {"input_path": str(path.resolve()), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})


def evolve_log_mass(accreted_mass_msun, z_acc, z_obs, *, host_mass_msun, phi, zeta,
                    rtol=2e-8, atol=2e-10, return_diagnostics=False):
    """Independently integrate dln(m)/dz=Phi(z)*(m/Mhost(z))**zeta(z).

    A single u in [0,1] maps each cohort from its own z_acc to z_obs. The
    coefficients are callables and broadcast across accreted masses. No
    concentration trajectories are repeated because this mass law omits c.
    """
    ma = np.asarray(accreted_mass_msun, dtype=float)
    za = np.asarray(z_acc, dtype=float)
    ma, _ = np.broadcast_arrays(ma, za)
    if np.any(~np.isfinite(ma)) or np.any(ma <= 0) or np.any(~np.isfinite(za)):
        raise ValueError("Accreted masses must be positive and redshifts finite")
    if not np.isfinite(z_obs) or z_obs < 0 or np.any(za < z_obs):
        raise ValueError("Accretion redshifts must be at least the nonnegative observation redshift")
    if not (np.isfinite(rtol) and np.isfinite(atol) and rtol > 0 and atol > 0):
        raise ValueError("ODE tolerances must be positive and finite")
    log_initial, redshift_span = np.log(ma), z_obs-za

    def rhs(coordinate, flattened_delta):
        redshift = za+coordinate*redshift_span
        host = np.asarray(host_mass_msun(redshift), dtype=float)
        rate = np.asarray(phi(redshift), dtype=float)
        exponent = np.asarray(zeta(redshift), dtype=float)
        if np.any(host <= 0) or np.any(rate < 0) or np.any(~np.isfinite(host+rate+exponent)):
            raise ValueError("Stripping host/rates must be finite, with positive host and nonnegative rate")
        delta = flattened_delta.reshape(ma.shape)
        return (redshift_span*rate*np.exp(exponent*(log_initial+delta-np.log(host)))).ravel()

    if np.all(redshift_span == 0) or ma.size == 0:
        result, info = ma.copy(), {"method": "DOP853 log mass", "nfev": 0, "rtol": rtol, "atol": atol}
    else:
        solution = solve_ivp(rhs, (0, 1), np.zeros(ma.size), method="DOP853",
                             t_eval=[1.], rtol=rtol, atol=atol)
        if not solution.success:
            raise RuntimeError(f"Log-mass integration failed: {solution.message}")
        delta = solution.y[:, -1].reshape(ma.shape)
        if np.any(delta > 100*atol):
            raise RuntimeError("The stripping solution gained mass")
        result = ma*np.exp(np.minimum(delta, 0))
        info = {"method": "DOP853 log mass", "nfev": int(solution.nfev), "rtol": rtol, "atol": atol,
                "state_count": int(ma.size)}
    return (result, info) if return_diagnostics else result


@dataclass
class CosmologicalCatalogue:
    population: WeightedPopulation
    m200_acc_msun: np.ndarray
    mvir_acc_msun: np.ndarray
    z_acc: np.ndarray
    rs_acc_kpc: np.ndarray
    rhos_acc_msun_kpc3: np.ndarray
    rs_kpc: np.ndarray
    rhos_msun_kpc3: np.ndarray
    ct: np.ndarray
    host_properties: dict
    metadata: dict
    source_Na: np.ndarray
    source_m200_grid_msun: np.ndarray
    source_z_acc: np.ndarray

    @property
    def rpeak_kpc(self):
        """Accretion-time NFW 2.163*r_s, matching the reference rpeak convention."""
        return 2.163*self.rs_acc_kpc

    @property
    def vpeak_km_s(self):
        """Accretion-time NFW Vmax parameter, matching the reference Vpeak convention."""
        return np.sqrt(4*np.pi*G_KPC_KMS2_MSUN*self.rhos_acc_msun_kpc3/4.625)*self.rs_acc_kpc

    def as_arrays(self):
        names = ("m200_acc_msun", "mvir_acc_msun", "z_acc", "rs_acc_kpc", "rhos_acc_msun_kpc3",
                 "rs_kpc", "rhos_msun_kpc3", "ct", "rpeak_kpc", "vpeak_km_s", "source_Na",
                 "source_m200_grid_msun", "source_z_acc")
        result = {name: getattr(self, name) for name in names}
        result.update({name: getattr(self.population, name) for name in
                       ("mass_msun", "rmax_kpc", "vmax_km_s", "weight", "survival")})
        return result


class CosmologicalModel:
    def __init__(self, variance_table=None, cosmology=None):
        self.cosmology = CosmologyParameters() if cosmology is None else cosmology
        self.variance_table = variance_table
        self.omega_m = self.cosmology.omega_m
        self.omega_l = 1-self.omega_m
        self.h = self.cosmology.h
        self.rhocrit0 = 3*(0.1*self.h)**2/(8*np.pi*G_KPC_KMS2_MSUN)

    def expansion_squared(self, z):
        return self.omega_m*(1+np.asarray(z))**3+self.omega_l

    def hubble_gyr_inv(self, z):
        return 0.1*self.h*np.sqrt(self.expansion_squared(z))*SECONDS_PER_GYR/KM_PER_KPC

    def omega_m_at(self, z):
        return self.omega_m*(1+np.asarray(z))**3/self.expansion_squared(z)

    def virial_overdensity(self, z):
        x = self.omega_m_at(z)-1
        return 18*np.pi**2+82*x-39*x*x

    @staticmethod
    def _growth_suppression(omega):
        return omega**(4/7)-(1-omega)+(1+omega/2)*(1+(1-omega)/70)

    def growth(self, z):
        omega = self.omega_m_at(z)
        return omega/self.omega_m*self._growth_suppression(self.omega_m)/self._growth_suppression(omega)/(1+np.asarray(z))

    def growth_derivative(self, z):
        z = np.asarray(z)
        omega = self.omega_m_at(z)
        omega_prime = 3*omega*(1-omega)/(1+z)
        suppression = self._growth_suppression(omega)
        derivative = omega_prime*((4/7)*omega**(-3/7)+1.5-1/70+(1-2*omega)/140)
        return self._growth_suppression(self.omega_m)/self.omega_m*(
            omega_prime/(suppression*(1+z))-omega*derivative/(suppression**2*(1+z))
            -omega/(suppression*(1+z)**2))

    def sigma0(self, mass):
        mass = np.asarray(mass, dtype=float)
        if self.variance_table is not None:
            return self.variance_table._sigma(np.log10(mass))
        xi = (mass/(1e10/self.h))**-1
        return 22.26*xi**0.292/(1+1.53*xi**0.275+3.36*xi**0.198)

    def dvariance_dm(self, mass):
        mass = np.asarray(mass, dtype=float)
        if self.variance_table is not None:
            return self.variance_table._derivative(np.log10(mass))
        xi = (mass/(1e10/self.h))**-1
        denominator = 1+1.53*xi**0.275+3.36*xi**0.198
        return 2*self.sigma0(mass)**2/mass*(-0.292+
            (1.53*0.275*xi**0.275+3.36*0.198*xi**0.198)/denominator)

    def concentration(self, mass_m200, z):
        z = np.asarray(z)
        lm = np.log10(mass_m200)
        a = 1.7543-0.2766*(1+z)+0.02039*(1+z)**2
        b = 0.2753+0.00351*(1+z)-0.3038*(1+z)**0.0269
        c = -0.01537+0.02102*(1+z)**-0.1475
        low = 10**(a+b*lm*(1+c*lm**2))
        high = 10**(1.3081-0.1078*(1+z)+0.00398*(1+z)**2+
                    (0.0223-0.0944*(1+z)**-0.3907)*lm)
        return np.where(z <= 4, low, high)

    def mvir_from_m200(self, mass_m200, z):
        c = self.concentration(mass_m200, z)
        ratio = self.virial_overdensity(z)/200
        f = ratio*nfw_f(c)/c**3
        p = -0.4283-3.13e-3*np.log(f)-3.52e-5*np.log(f)**2
        inverse_radius = (0.5116*f**(2*p)+(3/4)**2)**-0.5+2*f
        return ratio*np.asarray(mass_m200)*(c*inverse_radius)**-3

    def host_mass_m200(self, M0_msun, z, anchor_redshift=0):
        logm = np.log10(M0_msun)
        formation = -0.0064*logm**2+0.0237*logm+1.8837
        q = 4.137/formation**0.9476
        f0 = (self.sigma0(M0_msun/q)**2-self.sigma0(M0_msun)**2)**-0.5
        a0 = 1.686*np.sqrt(2/np.pi)*self.growth_derivative(0)+1
        mass_at_anchor = M0_msun*(1+anchor_redshift)**(a0*f0)*np.exp(-f0*anchor_redshift)
        growth = self.growth(anchor_redshift)
        factor = (growth**2*(self.sigma0(mass_at_anchor/q)**2-self.sigma0(mass_at_anchor)**2))**-0.5
        alpha = factor*(1.686*np.sqrt(2/np.pi)/growth**2*self.growth_derivative(anchor_redshift)+1)
        return mass_at_anchor*(1+np.asarray(z)-anchor_redshift)**alpha*np.exp(-factor*(np.asarray(z)-anchor_redshift))

    def host_mass_derivative_proxy(self, M0_msun, z, anchor_redshift=0):
        """Native EPS convention: Mvir(z) times dln(M200(z))/dz."""
        z = np.asarray(z)
        logm = np.log10(M0_msun)
        q = 4.137/(-0.0064*logm**2+0.0237*logm+1.8837)**0.9476
        anchor = self.host_mass_m200(M0_msun, anchor_redshift)
        growth = self.growth(anchor_redshift)
        factor = (growth**2*(self.sigma0(anchor/q)**2-self.sigma0(anchor)**2))**-0.5
        alpha = factor*(1.686*np.sqrt(2/np.pi)/growth**2*self.growth_derivative(anchor_redshift)+1)
        mass200 = self.host_mass_m200(M0_msun, z, anchor_redshift)
        return (-factor+alpha/(1+z-anchor_redshift))*self.mvir_from_m200(mass200, z)

    def eps_source(self, mass_m200, z_acc, M0_msun, N_herm=40, Na_model=3, Nrand=1000):
        """dN/dln(m200)/dln(1+z_acc), including host-assembly scatter."""
        mass, z = np.asarray(mass_m200), np.asarray(z_acc)[:, None]
        xi, wi = hermgauss(int(N_herm))
        median_host = self.host_mass_m200(M0_msun, z)
        scatter = 0.12-0.15*np.log10(median_host/M0_msun)
        host = 10**(np.log10(median_host)+np.sqrt(2)*scatter*xi[:, None, None])
        mmax = np.minimum(host, M0_msun/2)
        Mmax = np.minimum(median_host+mmax, M0_msun)
        delta = 1.686/self.growth(z)
        sa = self.sigma0(mass)**2
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            if Na_model == 3:
                search_z = z*np.linspace(1, 0, int(Nrand))
                search_mass = self.host_mass_m200(M0_msun, search_z)
                closest = np.argmin(np.abs(search_mass-Mmax), axis=-1)
                zmax = search_z[np.arange(len(z)), closest][..., None]
                delta_max = 1.686/self.growth(zmax)
                sm = self.sigma0(Mmax)**2
                xmax = (delta-delta_max)**2/(2*(self.sigma0(mmax)**2-sm))
                normalization = gammainc(0.5, xmax)
                d = delta-delta_max
                phi = d/np.sqrt(2*np.pi)/(sa-sm)**1.5*np.exp(-d*d/(2*(sa-sm)))/normalization
            elif Na_model in (1, 2):
                sm = self.sigma0(host)**2
                xmin = self.sigma0(mmax)**2-sm
                phi = delta/np.sqrt(2*np.pi)/(sa-sm)**1.5
                if Na_model == 1:
                    normalization = 2*delta/np.sqrt(2*np.pi*xmin)*hyp2f1(.5, 0, 1.5, -sm/xmin)
                else:
                    normalization = delta/np.sqrt(2*np.pi)*.57*(delta/np.sqrt(sm))**-.01*2/(1-.38)\
                        *sm**(-.38/2)*xmin**((.38-1)/2)*hyp2f1((1-.38)/2, -.38/2, (3-.38)/2, -sm/xmin)
                    phi = phi*.57*(np.sqrt(sa)/np.sqrt(sm))**.38*(delta/np.sqrt(sm))**-.01
                phi /= normalization
            else:
                raise ValueError("Na_model must be 1, 2, or 3")
            phi *= np.heaviside(mmax-mass, 0)
            averaged = np.sum(np.nan_to_num(phi)*wi[:, None, None]/np.sqrt(np.pi), axis=0)
        result = averaged*self.dvariance_dm(mass)*self.host_mass_derivative_proxy(M0_msun, z)*(1+z)
        if np.any(~np.isfinite(result)) or np.any(result < 0):
            raise ValueError("EPS source produced an invalid number measure")
        return result

    def catalogue(self, M0_msun, redshift=0., dz=.1, zmax=7., N_ma=128, N_herm=5,
                  N_hermNa=40, sigmalogc=.128, logmamin=-6., logmamax=None,
                  Na_model=3, ct_th=0., profile_change=True, M0_at_redshift=False,
                  ct_method="exact", rtol=2e-8, atol=2e-10, legacy_stripping_variance=True,
                  Nrand=1000):
        """Compute weighted quadrature cells using only NumPy/SciPy physics."""
        for value, name, minimum in ((N_ma, "N_ma", 2), (N_herm, "N_herm", 1),
                                      (N_hermNa, "N_hermNa", 1), (Nrand, "Nrand", 2)):
            if int(value) != value or value < minimum:
                raise ValueError(f"{name} must be an integer >= {minimum}")
        if not (np.isfinite(M0_msun) and M0_msun > 0 and 0 <= redshift < zmax and dz > 0
                and np.isfinite(dz+zmax+redshift+sigmalogc+ct_th) and sigmalogc >= 0 and ct_th >= 0):
            raise ValueError("Mass, redshift, scatter, threshold, and step inputs must be physical")
        requested_host_mass = float(M0_msun)
        if M0_at_redshift:
            trial = np.logspace(0, 5, 1500)*M0_msun
            M0_msun = float(interp1d(self.host_mass_m200(trial, redshift), trial,
                                     bounds_error=False, fill_value="extrapolate")(M0_msun))
        logmamax = np.log10(.1*M0_msun) if logmamax is None else float(logmamax)
        if not np.isfinite(logmamin+logmamax) or logmamin >= logmamax:
            raise ValueError("The accreted-mass interval must be finite and ordered")
        za = np.arange(redshift+dz, zmax+dz, dz)
        if len(za) < 1:
            raise ValueError("At least one accretion-redshift quadrature point is needed")
        mass200 = np.logspace(logmamin, logmamax, int(N_ma))
        ma = self.mvir_from_m200(mass200[None, :], za[:, None])
        stripping = CosmologicalModel(cosmology=self.cosmology) if legacy_stripping_variance else self

        def host(z):
            return stripping.mvir_from_m200(stripping.host_mass_m200(M0_msun, z), z)

        def amplitude(z):
            lm = np.log10(host(z))
            a = 10**((-0.0003*lm+.02)*z+.011*lm-.354)
            tdyn = 1.628/self.h*(stripping.virial_overdensity(z)/178)**-.5/np.sqrt(stripping.expansion_squared(z))
            return a/tdyn/stripping.hubble_gyr_inv(z)/(1+z)

        def exponent(z):
            lm = np.log10(host(z))
            return (.00012*lm-.0033)*z-.0011*lm+.026

        evolved_mass, ode_info = evolve_log_mass(ma, za[:, None], redshift, host_mass_msun=host,
                                                  phi=amplitude, zeta=exponent, rtol=rtol, atol=atol,
                                                  return_diagnostics=True)
        rvir = (3*ma/(4*np.pi*self.rhocrit0*self.expansion_squared(za[:, None])
                         *self.virial_overdensity(za[:, None])))**(1/3)
        r200 = (3*mass200/(4*np.pi*200*self.rhocrit0*self.expansion_squared(za[:, None])))**(1/3)
        cvir = self.concentration(mass200, za[:, None])*rvir/r200
        xi, wi = hermgauss(int(N_herm))
        concentration = 10**(np.log10(cvir[:, None, :])+np.sqrt(2)*sigmalogc*xi[None, :, None])
        rs_acc = rvir[:, None, :]/concentration
        rhos_acc = ma[:, None, :]/(4*np.pi*rs_acc**3*nfw_f(concentration))
        rmax_acc = 2.163*rs_acc
        vmax_acc = np.sqrt(4*np.pi*G_KPC_KMS2_MSUN*rhos_acc/4.625)*rs_acc
        fraction = (evolved_mass/ma)[:, None, :]
        if profile_change:
            rmax = rmax_acc*2**-.3*fraction**.4*(1+fraction)**.3
            vmax = vmax_acc*2**.4*fraction**.3*(1+fraction)**-.4
            rs = rmax/2.163
            rhos = 4.625/(4*np.pi*G_KPC_KMS2_MSUN)*(vmax/rs)**2
        else:
            rs, rhos, rmax, vmax = rs_acc, rhos_acc, rmax_acc, vmax_acc
        ct = inverse_nfw_f(evolved_mass[:, None, :]/(4*np.pi*rhos*rs**3), ct_method)
        source = self.eps_source(mass200, za, M0_msun, N_hermNa, Na_model, Nrand)
        total_number = float(simpson(simpson(source, x=np.log(mass200), axis=-1), x=np.log1p(za)))
        source_weights = source/(1+za[:, None])
        if total_number < 0 or not np.isfinite(total_number):
            raise ValueError("The selected source quadrature must define a finite nonnegative population")
        if total_number == 0:
            # A singleton redshift quadrature integrates to zero, as in the
            # reference; preserve that zero measure explicitly in the ledger.
            source_weights.fill(0.)
        else:
            if source_weights.sum() <= 0:
                raise ValueError("A positive integrated source needs a positive discrete number measure")
            source_weights *= total_number/source_weights.sum()
        weights = source_weights[:, None, :]*wi[None, :, None]/np.sqrt(np.pi)
        shape = rs.shape
        flatten = lambda value: np.broadcast_to(value, shape).copy().ravel()
        ma_flat, za_flat = flatten(ma[:, None, :]), flatten(za[:, None, None])
        population = WeightedPopulation(flatten(evolved_mass[:, None, :]), rmax.ravel(), vmax.ravel(),
                                        weights.ravel(), (ct > ct_th).ravel(),
                                        marks={"ct": ct.ravel(), "z_acc": za_flat, "profile": "NFW parameters"},
                                        mark_units={"ct": "dimensionless", "z_acc": "dimensionless", "profile": "label"})
        host200 = float(self.host_mass_m200(M0_msun, redshift))
        host_c = float(self.concentration(host200, redshift))
        host_r200 = (3*host200/(4*np.pi*200*self.rhocrit0*self.expansion_squared(redshift)))**(1/3)
        host_rs = host_r200/host_c
        host_rhos = host200/(4*np.pi*host_rs**3*nfw_f(host_c))
        host_properties = {"m200_msun": host200, "mvir_msun": float(self.mvir_from_m200(host200, redshift)),
                           "c200": host_c, "r200_kpc": float(host_r200), "rs_kpc": float(host_rs),
                           "rhos_msun_kpc3": float(host_rhos), "M0_msun": float(M0_msun)}
        metadata = {"backend": "independent cosmological EPS/log-mass transport", "native_runtime_calls": 0,
                    "variance": "Ludlow fit" if self.variance_table is None else self.variance_table.metadata,
                    "legacy_stripping_variance": bool(legacy_stripping_variance), "mass_solver": ode_info,
                    "ct_method": ct_method, "ct_threshold": float(ct_th), "profile_change": bool(profile_change),
                    "requested_host_mass_msun": requested_host_mass, "M0_at_redshift": bool(M0_at_redshift),
                    "source_total_number": total_number, "redshift": float(redshift),
                    "source_anchor_redshift": 0.0,
                    "single_redshift_zero_measure": len(za) == 1,
                    "grid_shape_z_concentration_mass": list(shape), "source_model": int(Na_model),
                    "source_weight_convention": "Na/(1+za), normalized to double-Simpson integral in ln(m200),ln(1+za); Hermite concentration weights sum to one",
                    "mass_definitions": "EPS accretion coordinate m200; stripping evolves converted mvir; output mass is bound/truncation mass",
                    "profile_observables": "rmax=2.163rs and Vmax=sqrt(4piG rhos/4.625)rs are NFW parameter values, including when ct<2.163",
                    "G_kpc_kms2_msun": G_KPC_KMS2_MSUN,
                    "independence": "No SASHIMI/Galacticus runtime imports; externally supplied variance tables are explicit shared primordial inputs"}
        return CosmologicalCatalogue(population, flatten(mass200[None, None, :]), ma_flat, za_flat,
                                     rs_acc.ravel(), rhos_acc.ravel(), rs.ravel(), rhos.ravel(), ct.ravel(),
                                     host_properties, metadata, source, mass200, za)
