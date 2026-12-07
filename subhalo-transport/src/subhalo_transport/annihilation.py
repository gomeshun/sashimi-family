"""Volume-integrated annihilation luminosities and prompt-cusp accounting.

These functions have no Galacticus or SASHIMI runtime dependency. They implement
explicit profile integrals and the prescribed cusp-occupation/retention model
used in arXiv:2601.19863v3 and SASHIMI-C commit
7a42a167fdbb91ad92a32285ce6de97280f34fc5.

J means integral rho**2 dV, with dimensions mass**2 / length**3. It excludes
the annihilation cross section, particle mass, photon yield and distance. It
is not a line-of-sight J factor. All lengths and densities supplied to one
calculation must use one consistent unit, e.g. kpc and Msun/kpc**3. For cusps,
the amplitude in rho=A*r**(-3/2) has units mass/length**(3/2).
"""
from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np


def _nonnegative(value, name, *, positive=False):
    array = np.asarray(value, dtype=float)
    if np.any(~np.isfinite(array)) or np.any(array <= 0 if positive else array < 0):
        adjective = "positive" if positive else "nonnegative"
        raise ValueError(f"{name} must be finite and {adjective}")
    return array


def _fraction(value, name):
    array = _nonnegative(value, name)
    if np.any(array > 1):
        raise ValueError(f"{name} must lie in [0, 1]")
    return array


def nfw_mass(rho_s, r_s, c_t):
    """Mass inside r_t=c_t*r_s for rho=rho_s/[x(1+x)**2]."""
    rho, radius, c = np.broadcast_arrays(
        _nonnegative(rho_s, "rho_s"), _nonnegative(r_s, "r_s", positive=True),
        _nonnegative(c_t, "c_t"))
    small = c < 1e-3
    f = np.log1p(c) - c/(1+c)
    # Avoid cancellation when a strongly stripped profile has c_t << 1.
    f = np.where(small, c*c*(.5+c*(-2/3+c*(3/4+c*(-4/5+c*5/6)))), f)
    return 4*np.pi*rho*radius**3*f


def nfw_j_factor(rho_s, r_s, c_t):
    """Exact truncated-NFW volume J; no profile or concentration calibration."""
    rho, radius, c = np.broadcast_arrays(
        _nonnegative(rho_s, "rho_s"), _nonnegative(r_s, "r_s", positive=True),
        _nonnegative(c_t, "c_t"))
    truncation = -np.expm1(-3*np.log1p(c))
    return (4*np.pi/3)*rho**2*radius**3*truncation


def prompt_cusp_j(amplitude, r_core, r_cusp, *, core_constant=0.531):
    """Cusp J = 4*pi*A**2 [core_constant + log(r_cusp/r_core)].

    The adopted 0.531 is the regularized inner-core contribution in the
    referenced cusp prescription. It is distinct from the 1/3 that a constant
    density core would give. The logarithmic shell is the exact integral of
    A*r**(-3/2); this formula assumes r_cusp >= r_core.
    """
    amplitude, core, outer = np.broadcast_arrays(
        _nonnegative(amplitude, "amplitude"),
        _nonnegative(r_core, "r_core", positive=True),
        _nonnegative(r_cusp, "r_cusp", positive=True))
    constant = _nonnegative(core_constant, "core_constant")
    if np.any(outer < core):
        raise ValueError("The cusp luminosity prescription requires r_cusp >= r_core")
    return 4*np.pi*amplitude**2*(constant+np.log(outer/core))


@dataclass(frozen=True)
class PromptCuspEnsemble:
    """Derived properties of the collapsing subset of supplied peak samples."""
    collapsed: np.ndarray
    collapse_fraction: float
    collapse_scale_factor: np.ndarray
    curvature_scale: np.ndarray
    amplitude: np.ndarray
    core_radius: np.ndarray
    outer_radius: np.ndarray
    mass: np.ndarray
    j: np.ndarray

    @property
    def mean_j(self):
        return float(np.mean(self.j)) if self.j.size else 0.

    def as_arrays(self):
        return asdict(self)


def prompt_cusps_from_peak_samples(x, nu, ellipticity, prolateness,
                                  ellipsoidal_factor, *, sigma_0, sigma_2,
                                  mean_dark_matter_density,
                                  phase_space_density_max,
                                  gravitational_constant, redshift=0.,
                                  growth_index=.901, collapse_threshold=1.686):
    """Derive collapse, structure and J from externally supplied peak samples.

    The joint peak distribution (or its Monte Carlo sample) and spectral
    moments are physical inputs, not calibrated by the luminosity output.
    x=-laplacian(delta)/sigma_2 and nu=delta/sigma_0. sigma_2 has units
    length**(-2); the density is the present-day mean *dark-matter* density.

    phase_space_density_max uses physical velocity units: mass / length**3 /
    velocity**3. G must use the same mass, length and velocity convention.
    For SASHIMI's dimensionless-velocity f_max, divide by c_light**3 first;
    this is equivalent to the c_light**6 in its core-radius formula.

    The returned J array contains only peaks collapsed by the observation
    redshift. Its mean is conditional on collapse. EPS halo counts already
    describe collapsed halos, so cusp occupation does not multiply those
    counts by collapse_fraction again. A NaN or +infinity ellipsoidal factor
    marks a sample without a successful collapse solution, as in the upstream
    peak sampler; it remains in the collapse-fraction denominator.
    """
    x, nu, e, p, fec = np.broadcast_arrays(
        np.asarray(x, dtype=float), np.asarray(nu, dtype=float),
        np.asarray(ellipticity, dtype=float), np.asarray(prolateness, dtype=float),
        np.asarray(ellipsoidal_factor, dtype=float))
    if x.ndim != 1 or not x.size:
        raise ValueError("Peak samples must be nonempty one-dimensional arrays")
    for value, name in ((x, "x"), (nu, "nu")):
        _nonnegative(value, name, positive=True)
    if np.any(~np.isfinite(e)) or np.any(e < 0) or np.any(~np.isfinite(p)):
        raise ValueError("Peak shape parameters must be finite and ellipticity nonnegative")
    if np.any(fec <= 0):
        raise ValueError("Finite ellipsoidal factors must be positive")
    constants = []
    for value, name in ((sigma_0, "sigma_0"), (sigma_2, "sigma_2"),
                        (mean_dark_matter_density, "mean_dark_matter_density"),
                        (phase_space_density_max, "phase_space_density_max"),
                        (gravitational_constant, "gravitational_constant"),
                        (growth_index, "growth_index"), (collapse_threshold, "collapse_threshold")):
        checked = _nonnegative(value, name, positive=True)
        if checked.ndim:
            raise ValueError(f"{name} must be a scalar")
        constants.append(float(checked))
    sig0, sig2, rho0, fmax, grav, growth, threshold = constants
    redshift = float(_nonnegative(redshift, "redshift"))
    scale_factor = 1/(1+redshift)
    delta = nu*sig0
    collapsed = (np.isfinite(fec) & (delta*scale_factor**growth > threshold*fec)
                 & (e*e-p*np.abs(p) < .26))
    collapse_fraction = float(np.mean(collapsed))
    curvature_scale = np.sqrt(delta[collapsed]/(x[collapsed]*sig2))
    a_coll = (threshold*fec[collapsed]/delta[collapsed])**(1/growth)
    amplitude = 24*rho0*a_coll**(-1.5)*curvature_scale**1.5
    outer = .11*a_coll*curvature_scale
    # Logarithms retain a useful range for microscopic core radii.
    log_core = (2/9)*(np.log(3e-5)-3*np.log(grav)-2*np.log(fmax)-np.log(amplitude))
    core = np.exp(log_core)
    mass = (8*np.pi/3)*amplitude*outer**1.5
    j = prompt_cusp_j(amplitude, core, outer)
    return PromptCuspEnsemble(collapsed, collapse_fraction, a_coll, curvature_scale,
                              amplitude, core, outer, mass, j)


def _cored_number_integral(c):
    c = _nonnegative(c, "radius_in_scale_units")
    result = np.arcsinh(c)-c/np.sqrt(1+c*c)
    return np.where(c < 1e-3,
                    c**3*(1/3+c*c*(-3/10+c*c*(15/56-c*c*35/144))), result)


def cusp_retention_fraction(r_s_now, c_t_now, r_s_accretion, c_vir_accretion):
    """Retained fraction for n(R) proportional to (R**2+r_s**2)**(-3/2).

    This is the prescribed hierarchical stripping geometry, not an orbit
    calculation or an independently predicted cusp-destruction rate.
    """
    rs, ct, rsa, ca = np.broadcast_arrays(
        _nonnegative(r_s_now, "r_s_now", positive=True), _nonnegative(c_t_now, "c_t_now"),
        _nonnegative(r_s_accretion, "r_s_accretion", positive=True),
        _nonnegative(c_vir_accretion, "c_vir_accretion", positive=True))
    fraction = (rs/rsa)**3*_cored_number_integral(ct)/_cored_number_integral(ca)
    return _fraction(fraction, "cusp retention fraction")


@dataclass(frozen=True)
class HierarchicalSubhaloLuminosity:
    subhalo_fraction_now: np.ndarray
    subhalo_boost_now: np.ndarray
    smooth_j: np.ndarray
    cross_j: np.ndarray
    nested_j: np.ndarray
    effective_j: np.ndarray
    retained_nested_mass: np.ndarray
    stripped_nested_mass: np.ndarray

    def diagnostics(self):
        return {
            "subhalo_fraction_max": float(np.max(self.subhalo_fraction_now)),
            "subhalo_fraction_above_one_count": int(np.count_nonzero(self.subhalo_fraction_now > 1)),
            "negative_effective_j_count": int(np.count_nonzero(self.effective_j < 0)),
            "negative_cross_j_count": int(np.count_nonzero(self.cross_j < 0)),
        }

    def as_arrays(self):
        return asdict(self)


def hierarchical_subhalo_luminosity(j_now, mass_now, j_at_accretion,
                                    mass_at_accretion, retention,
                                    subhalo_fraction_at_accretion,
                                    subhalo_boost_at_accretion, *, strict=True):
    """Apply a supplied ancestor table to a stripped parent subhalo.

    q=retention multiplies the retained nested population. Its mass fraction
    changes as f_now=f_acc*q*M_acc/M_now, and its boost as
    B_now=B_acc*q*J_acc/J_now. The effective parent luminosity is
    (1-f_now**2+B_now)*J_now. M_acc is the virial mass used for the parent's
    infall NFW profile, not its M200 label. J_acc is integrated to that same
    virial radius. All masses, radii and J values must use consistent units.

    A fraction above unity means that these inputs no longer admit a positive
    smooth-component interpretation. The default raises with a diagnostic.
    strict=False exposes the raw algebra and diagnostic counts for auditing
    a coarse/legacy table; no fraction or luminosity is silently clipped.
    """
    now_j, now_m, acc_j, acc_m, keep, fraction, boost = np.broadcast_arrays(
        _nonnegative(j_now, "j_now", positive=True),
        _nonnegative(mass_now, "mass_now", positive=True),
        _nonnegative(j_at_accretion, "j_at_accretion", positive=True),
        _nonnegative(mass_at_accretion, "mass_at_accretion", positive=True),
        _fraction(retention, "retention"),
        _fraction(subhalo_fraction_at_accretion, "subhalo_fraction_at_accretion"),
        _nonnegative(subhalo_boost_at_accretion, "subhalo_boost_at_accretion"))
    retained_mass = keep*fraction*acc_m
    fraction_now = retained_mass/now_m
    boost_now = keep*boost*acc_j/now_j
    if strict and np.any(fraction_now > 1):
        raise ValueError("Retained nested mass exceeds current parent mass: "
                         f"f_sub_now max={np.max(fraction_now):.9g}, "
                         f"count={np.count_nonzero(fraction_now > 1)}")
    smooth = (1-fraction_now)**2*now_j
    cross = 2*fraction_now*(1-fraction_now)*now_j
    nested = keep*boost*acc_j
    return HierarchicalSubhaloLuminosity(
        fraction_now, boost_now, smooth, cross, nested, smooth+cross+nested,
        retained_mass, (1-keep)*fraction*acc_m)


@dataclass(frozen=True)
class PromptCuspPopulation:
    dressed_count: float
    naked_count: float
    suppressed_stripped_count: float
    dressed_j: float
    naked_j: float

    def to_dict(self):
        return asdict(self)


def prompt_cusp_population(weights, mean_cusp_j, *, f_cusp=1.,
                          stripped_survival=1., inherited_dressed=0.,
                          inherited_naked=0., retention=1.):
    """Aggregate direct cusps and a supplied lower-level cusp population.

    weights are effective *surviving* subhalo counts. At n=0 the inherited
    counts vanish: dressed=f_cusp*sum(weights), naked=0. No peak collapse
    fraction is applied again to the EPS counts. For a higher level,
    inherited counts are per subhalo at accretion and already include their
    own occupation factor. The same factor is therefore not reapplied.

    Retained inherited cusps remain dressed. A fraction stripped_survival of
    released dressed cusps becomes naked; inherited naked cusps remain naked.
    This function accepts a lower-level table as an explicit physical input;
    it does not create that table or imply hierarchy convergence.
    """
    weight, dressed, naked, keep = np.broadcast_arrays(
        _nonnegative(weights, "weights"), _nonnegative(inherited_dressed, "inherited_dressed"),
        _nonnegative(inherited_naked, "inherited_naked"), _fraction(retention, "retention"))
    occupancy = float(_fraction(f_cusp, "f_cusp"))
    survival = float(_fraction(stripped_survival, "stripped_survival"))
    mean_j = float(_nonnegative(mean_cusp_j, "mean_cusp_j"))
    retained_count = float(np.sum(weight*dressed*keep))
    released_count = float(np.sum(weight*dressed*(1-keep)))
    dressed_count = occupancy*float(np.sum(weight))+retained_count
    naked_count = float(np.sum(weight*naked))+survival*released_count
    lost = (1-survival)*released_count
    return PromptCuspPopulation(dressed_count, naked_count, lost,
                                mean_j*dressed_count, mean_j*naked_count)


@dataclass(frozen=True)
class AnnihilationBudget:
    host_reference_j: float
    host_smooth_j: float
    host_subhalo_cross_j: float
    subhalo_j: float
    cusp_dressed_j: float
    cusp_naked_j: float
    total_j: float
    subhalo_mass_fraction: float

    @property
    def Bsh(self):
        return self.subhalo_j/self.host_reference_j

    @property
    def Bcusp_dressed(self):
        return self.cusp_dressed_j/self.host_reference_j

    @property
    def Bcusp_naked(self):
        return self.cusp_naked_j/self.host_reference_j

    @property
    def luminosity_ratio(self):
        return self.total_j/self.host_reference_j

    def to_dict(self):
        return {**asdict(self), "Bsh": self.Bsh, "Bcusp_dressed": self.Bcusp_dressed,
                "Bcusp_naked": self.Bcusp_naked, "luminosity_ratio": self.luminosity_ratio}


def annihilation_budget(host_j, subhalo_j, weights, subhalo_mass_fraction, *,
                        cusp_mean_j=0., cusp_counts_dressed=0., cusp_counts_naked=0.):
    """SASHIMI-style host/subhalo/cusp luminosity accounting.

    The ensemble assumption is mean rho_sub=f_sub*rho_host,0 and
    rho_smooth=(1-f_sub)*rho_host,0. Consequently the smooth and cross terms
    sum to (1-f_sub**2)*J_host,0. Supplied subhalo_j may already include a
    separately calculated internal hierarchy. Prompt cusps are added as an
    independent luminosity component; no additional cusp/envelope cross term
    or spatial overlap is inferred from these aggregate inputs.
    """
    host = float(_nonnegative(host_j, "host_j", positive=True))
    fraction = float(_fraction(subhalo_mass_fraction, "subhalo_mass_fraction"))
    individual, weight = np.broadcast_arrays(_nonnegative(subhalo_j, "subhalo_j"),
                                             _nonnegative(weights, "weights"))
    mean_j = float(_nonnegative(cusp_mean_j, "cusp_mean_j"))
    n_dressed = float(_nonnegative(cusp_counts_dressed, "cusp_counts_dressed"))
    n_naked = float(_nonnegative(cusp_counts_naked, "cusp_counts_naked"))
    smooth = (1-fraction)**2*host
    cross = 2*fraction*(1-fraction)*host
    substructure = float(np.sum(weight*individual))
    cusp_dressed, cusp_naked = mean_j*n_dressed, mean_j*n_naked
    total = smooth+cross+substructure+cusp_dressed+cusp_naked
    return AnnihilationBudget(host, smooth, cross, substructure, cusp_dressed,
                               cusp_naked, total, fraction)
