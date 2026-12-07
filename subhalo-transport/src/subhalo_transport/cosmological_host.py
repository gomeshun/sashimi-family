"""Cosmological NFW host histories for independent orbital responses.

The history uses the same explicitly selected mass assembly, concentration,
and virial conventions as ``CosmologicalModel``. It never imports a reference
solver or reads an evolved response table. A host instance is conditioned on
one accretion epoch; translating its response to another epoch changes the
physical problem and must not use an autonomous age-only source convolution.
"""
from __future__ import annotations

from dataclasses import asdict
from functools import cached_property, lru_cache
import math

import numpy as np
from scipy.interpolate import PchipInterpolator

from .cosmological import CosmologicalModel
from .orbital_profiles import NFWHost


def cosmic_time_gyr(redshift, model=None):
    """Age in a flat matter+Lambda cosmology, matching the selected H(z).

    Radiation is absent from this same cosmological approximation used by the
    source/stripping model. The Hubble normalization is taken from that model,
    including its stated physical-unit constants.
    """
    model = CosmologicalModel() if model is None else model
    z = np.asarray(redshift, dtype=float)
    if np.any(~np.isfinite(z)) or np.any(z < 0):
        raise ValueError("Redshift must be finite and nonnegative")
    H0 = float(model.hubble_gyr_inv(0.))
    answer = (2/(3*H0*math.sqrt(model.omega_l))
              *np.arcsinh(math.sqrt(model.omega_l/model.omega_m)/(1+z)**1.5))
    return float(answer) if answer.ndim == 0 else answer


def redshift_at_cosmic_time_gyr(cosmic_time, model=None):
    """Inverse of cosmic_time_gyr on the past light-cone, z>=0."""
    model = CosmologicalModel() if model is None else model
    time = np.asarray(cosmic_time, dtype=float)
    now = cosmic_time_gyr(0., model)
    if np.any(~np.isfinite(time)) or np.any(time <= 0) or np.any(time > now*(1+2e-13)):
        raise ValueError("Cosmic time must be positive and at most the current model age")
    H0 = float(model.hubble_gyr_inv(0.))
    argument = 1.5*H0*math.sqrt(model.omega_l)*np.minimum(time, now)
    answer = (math.sqrt(model.omega_l/model.omega_m)/np.sinh(argument))**(2/3)-1
    answer = np.maximum(answer, 0.)
    return float(answer) if answer.ndim == 0 else answer


class GrowingNFWHost:
    """An infall-epoch-conditioned, prescribed growing NFW potential.

    Parameters
    ----------
    model : CosmologicalModel
        Defines H(z), critical density, M200->Mvir and concentration.
    M0_msun : float
        Present-day M200 anchor of the host mass assembly history.
    z_acc, z_obs : float
        Accretion and observation redshift. z_acc must exceed z_obs.
    samples : int
        Approximate total number of tabulation nodes in cosmic time. Each
        branch has at least eight points. Log physical parameters use a PCHIP
        interpolator; the known Correa z=4 branch jump is retained explicitly.
    history_model : CosmologicalModel, optional
        Model supplying the mass assembly history. This can explicitly match
        the legacy analytic-variance stripping MAH while a primordial table
        is used for accretion weights. Defaults to ``model``.
    """
    stationary = False
    age_translation_valid = False

    def __init__(self, model, M0_msun, z_acc, z_obs=0., samples=513, history_model=None):
        self.model = model
        self.history_model = model if history_model is None else history_model
        self.M0_msun = float(M0_msun)
        self.z_acc, self.z_obs = float(z_acc), float(z_obs)
        if not math.isfinite(self.M0_msun) or self.M0_msun <= 0:
            raise ValueError("M0_msun must be finite and positive")
        if not math.isfinite(self.z_acc+self.z_obs) or not 0 <= self.z_obs < self.z_acc:
            raise ValueError("Use 0 <= z_obs < z_acc")
        if isinstance(samples, bool) or int(samples) != samples or samples < 8:
            raise ValueError("samples must be an integer >=8")
        if self.model.cosmology != self.history_model.cosmology:
            raise ValueError("Source/profile and mass-history cosmologies must agree")
        self.samples = int(samples)
        self.initial_cosmic_time_gyr = cosmic_time_gyr(self.z_acc, model)
        self.final_cosmic_time_gyr = cosmic_time_gyr(self.z_obs, model)
        self.duration_gyr = self.final_cosmic_time_gyr-self.initial_cosmic_time_gyr
        self._branch_time = cosmic_time_gyr(4., model)
        cuts = [self.initial_cosmic_time_gyr, self.final_cosmic_time_gyr]
        if self.initial_cosmic_time_gyr < self._branch_time < self.final_cosmic_time_gyr:
            cuts.insert(1, self._branch_time)
        self._interpolators = []
        log_time_span = math.log(self.final_cosmic_time_gyr/self.initial_cosmic_time_gyr)
        for left, right in zip(cuts[:-1], cuts[1:]):
            count = max(8, int(math.ceil(math.log(right/left)/log_time_span*(self.samples-1)))+1)
            # Log-time spacing resolves fast early growth without allocating
            # most points to the slowly evolving low-redshift endpoint.
            time = np.geomspace(left, right, count)
            z = np.asarray(redshift_at_cosmic_time_gyr(time, model))
            # The low-z branch is selected exactly at z=4. The early-time
            # branch retains the high-z one-sided limit at its right edge.
            if right <= self._branch_time and self.z_acc > 4:
                z = np.maximum(z, np.nextafter(4., np.inf))
            elif left >= self._branch_time:
                z = np.minimum(z, 4.)
            if left == self.initial_cosmic_time_gyr:
                z[0] = self.z_acc
            if right == self.final_cosmic_time_gyr and self.z_obs != 4.:
                z[-1] = self.z_obs
            properties = self.properties_at_redshift(z)
            values = np.column_stack([properties[key] for key in
                                      ("mvir_msun", "virial_radius_kpc", "concentration_virial")])
            self._interpolators.append((left, right,
                                        PchipInterpolator(time, np.log(values), axis=0, extrapolate=False)))
        # The exact z=4 boundary is represented by its specified low-z fit,
        # including the special case where it coincides with an endpoint.
        self._boundary_host = None
        if self.z_obs <= 4 <= self.z_acc:
            props = self.properties_at_redshift(4.)
            self._boundary_host = NFWHost(props["mvir_msun"], props["concentration_virial"],
                                          props["virial_radius_kpc"])

    def properties_at_redshift(self, redshift):
        """Direct physical parameters before interpolation, scalar or vector."""
        z = np.asarray(redshift, dtype=float)
        if np.any(~np.isfinite(z)) or np.any(z < 0):
            raise ValueError("Redshift must be finite and nonnegative")
        mass200 = np.asarray(self.history_model.host_mass_m200(self.M0_msun, z))
        massvir = np.asarray(self.model.mvir_from_m200(mass200, z))
        critical = self.model.rhocrit0*self.model.expansion_squared(z)
        r200 = (3*mass200/(4*np.pi*200*critical))**(1/3)
        rvir = (3*massvir/(4*np.pi*self.model.virial_overdensity(z)*critical))**(1/3)
        c200 = self.model.concentration(mass200, z)
        out = {"redshift": z, "m200_msun": mass200, "mvir_msun": massvir,
               "r200_kpc": r200, "virial_radius_kpc": rvir,
               "concentration_200": c200, "concentration_virial": c200*rvir/r200}
        if z.ndim == 0:
            return {key: float(value) for key, value in out.items()}
        return out

    def _checked_age(self, age_gyr):
        age = float(age_gyr)
        tolerance = 2e-12*max(1., self.duration_gyr)
        if not math.isfinite(age) or age < -tolerance or age > self.duration_gyr+tolerance:
            raise ValueError("Host age is outside its accretion-to-observation interval")
        return min(max(0., age), self.duration_gyr)

    def redshift_for_age(self, age_gyr):
        age = self._checked_age(age_gyr)
        if age == 0.: return self.z_acc
        if age == self.duration_gyr: return self.z_obs
        return redshift_at_cosmic_time_gyr(self.initial_cosmic_time_gyr+age, self.model)

    @lru_cache(maxsize=128)
    def for_age(self, age_gyr):
        """Return the ordinary independent NFW profile at this cohort age."""
        age = self._checked_age(age_gyr)
        time = self.initial_cosmic_time_gyr+age
        if self._boundary_host is not None and time == self._branch_time:
            return self._boundary_host
        if age == 0.:
            direct = self.properties_at_redshift(self.z_acc)
            return NFWHost(direct["mvir_msun"], direct["concentration_virial"], direct["virial_radius_kpc"])
        if age == self.duration_gyr:
            direct = self.properties_at_redshift(self.z_obs)
            return NFWHost(direct["mvir_msun"], direct["concentration_virial"], direct["virial_radius_kpc"])
        # A high-z to low-z transition is one-sided at the specified fit jump.
        chosen = self._interpolators[-1]
        for item in self._interpolators:
            if time < item[1]:
                chosen = item
                break
        mass, radius, concentration = np.exp(chosen[2](time))
        return NFWHost(float(mass), float(concentration), float(radius))

    @cached_property
    def initial_host(self):
        return self.for_age(0.)

    @cached_property
    def final_host(self):
        return self.for_age(self.duration_gyr)

    @property
    def virial_radius_kpc(self):
        """Initial reference radius, for display; physical queries use for_age."""
        return self.initial_host.virial_radius_kpc

    def to_dict(self):
        def variance(model):
            return "Ludlow analytic fit" if model.variance_table is None else dict(model.variance_table.metadata)
        return {"kind": "growing_nfw", "M0_m200_msun": self.M0_msun,
                "z_acc": self.z_acc, "z_obs": self.z_obs, "duration_gyr": self.duration_gyr,
                "cosmology": asdict(self.model.cosmology), "samples_requested": self.samples,
                "stationary": False, "age_translation_valid": False,
                "mass_history": "CosmologicalModel.host_mass_m200 followed by mvir_from_m200",
                "mass_history_variance": variance(self.history_model),
                "profile_source_variance": variance(self.model),
                "profile_normalization": "Mvir within Rvir; cvir=c200*Rvir/R200; untruncated NFW host",
                "time_convention": "flat matter+Lambda age from CosmologicalModel H(z); radiation omitted",
                "interpolation": "piecewise PCHIP in cosmic time for log(Mvir,Rvir,cvir), with explicit z=4 Correa fit jump",
                "initial_host": self.initial_host.to_dict(), "final_host": self.final_host.to_dict()}
