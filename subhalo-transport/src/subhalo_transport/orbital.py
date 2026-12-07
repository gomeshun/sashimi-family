"""Independent characteristics for subhalo population transport.

The physical model, force evaluations, internal response and event roots live
here and in orbital_profiles/orbital_structure.  A response bank is optional
output, never an input to the physics.  Units inside the ODE are kpc, Msun,
Gyr; public initial velocities and output velocities are in km/s.

Closure: spherical, energy-ordered NFW shells with outside-in stripping,
Maxwellian Chandrasekhar drag, and phenomenological absorbing boundaries.
The host is prescribed. Nested subhalos see their immediate parent's evolving
spherical profile; the external tidal gradient across that parent and sibling
forces are outside this declared hierarchy approximation.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
import math
import time
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import erf

from .orbital_profiles import G_ORBIT, KM_S_TO_KPC_GYR, TruncatedNFW
from .orbital_structure import EvolvingNFW

_NSTATE = 19
_EPS = np.finfo(float).eps


@dataclass(frozen=True)
class SatelliteInitial:
    name: str
    mass_msun: float
    scale_radius_kpc: float
    virial_radius_kpc: float
    position_kpc: tuple[float, float, float]
    velocity_km_s: tuple[float, float, float]
    family: str = "default"

    def __post_init__(self):
        if not self.name:
            raise ValueError("Satellite name is required")
        for key in ("mass_msun", "scale_radius_kpc", "virial_radius_kpc"):
            value = float(getattr(self, key))
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f"{key} must be finite and positive")
            object.__setattr__(self, key, value)
        for key in ("position_kpc", "velocity_km_s"):
            value = np.asarray(getattr(self, key), dtype=float)
            if value.shape != (3,) or not np.all(np.isfinite(value)):
                raise ValueError(f"{key} must contain three finite values")
            object.__setattr__(self, key, tuple(float(x) for x in value))
        if np.linalg.norm(self.position_kpc) == 0:
            raise ValueError("Initial orbital radius must be positive")


@dataclass(frozen=True)
class OrbitPhysics:
    structure_model: str = "shells"
    dynamical_friction: bool = True
    coulomb_log: float = 1.3
    extended_friction: bool = True
    tidal_stripping: bool = True
    stripping_efficiency: float = 3.0
    tidal_heating: bool = True
    heating_efficiency: float = 5.3
    adiabatic_index: float = 1.5
    heating_memory_decay: float = 1.0
    merger_radius_fraction: float = 0.01
    merger_radius_kpc: float = 0.0
    disruption_density_fraction: float = 1.0e-3
    resolution_mass_fraction: float = 1.0e-6
    resolution_mass_msun: float = 0.0
    maximum_expansion: float = 1.0e6
    satellite_force_fraction: float = 1.0
    recoil_correction: bool = False
    promote_at_tidal_boundary: bool = True

    def __post_init__(self):
        if self.structure_model not in ("shells", "homology"):
            raise ValueError("structure_model must be shells or homology")
        nonnegative = ("coulomb_log", "stripping_efficiency", "heating_efficiency",
                       "adiabatic_index", "heating_memory_decay", "merger_radius_fraction",
                       "merger_radius_kpc", "disruption_density_fraction",
                       "resolution_mass_fraction", "resolution_mass_msun")
        for key in nonnegative:
            value = float(getattr(self, key))
            if not np.isfinite(value) or value < 0:
                raise ValueError(f"{key} must be finite and nonnegative")
        if not 0 < self.satellite_force_fraction <= 1:
            raise ValueError("satellite_force_fraction must be in (0, 1]")
        if not np.isfinite(self.maximum_expansion) or self.maximum_expansion <= 1:
            raise ValueError("maximum_expansion must exceed one")
        if self.resolution_mass_fraction >= 1:
            raise ValueError("resolution_mass_fraction must be less than one")


def chandrasekhar_acceleration(host, position, velocity, satellite_mass,
                               coulomb_log=1.3, *, extended_factor=1.0):
    """Drag in kpc/Gyr^2, with the regular small-speed Maxwellian limit."""
    r = float(np.linalg.norm(position))
    v = float(np.linalg.norm(velocity))
    rho = float(host.density(r))
    if rho <= 0 or satellite_mass <= 0 or coulomb_log == 0 or v == 0:
        return np.zeros(3)
    sigma = float(host.velocity_dispersion(r))
    if sigma <= 0:
        # A cold background is well-defined at positive relative speed.
        ratio = 1.0/v**3
    else:
        x = v/(math.sqrt(2.0)*sigma)
        if x < 0.03:
            x2 = x*x
            ratio = (4.0/(3.0*math.sqrt(math.pi))
                     *(1.0-0.6*x2+3.0/14.0*x2*x2-x2**3/18.0)
                     /(math.sqrt(2.0)*sigma)**3)
        else:
            ratio = (erf(x)-2.0*x/math.sqrt(math.pi)*math.exp(-x*x))/v**3
    return (-4.0*math.pi*G_ORBIT**2*satellite_mass*rho*coulomb_log
            *ratio*extended_factor*np.asarray(velocity))


def orbital_period(host, position, velocity):
    """2 pi / max(instantaneous tangential, radial frequency)."""
    r2 = float(np.dot(position, position))
    tangential = float(np.linalg.norm(np.cross(position, velocity)))/r2
    radial = abs(float(np.dot(position, velocity)))/r2
    frequency = max(tangential, radial)
    if frequency <= 0:
        frequency = math.sqrt(G_ORBIT*float(host.mass(math.sqrt(r2)))/r2**1.5)
    return 2.0*math.pi/frequency


def _f_nfw_scalar(x):
    if x < 1.0e-4:
        return x*x*(0.5+x*(-2/3+x*(0.75+x*(-0.8+x*(5/6-x*6/7)))))
    return math.log1p(x)-x/(1+x)


def tidal_radius(host, satellite, position, velocity, *, satellite_force_fraction=1.0):
    """Instantaneous King/Jacobi radius from centrifugal + stretching tides.

    G f_sat M_sat(<r_t)/r_t^3 = Omega_tan^2 + lambda_max(T_host).
    For a circular point-mass orbit this is the usual factor-three Hill limit.
    Returns infinity for a fully compressive effective field.
    """
    r2 = float(np.dot(position, position))
    angular = np.cross(position, velocity)
    omega2 = float(np.dot(angular, angular))/r2**2
    strength = omega2+float(np.linalg.eigvalsh(host.tidal_tensor(position))[-1])
    if strength <= 0:
        return math.inf
    exterior = (G_ORBIT*satellite_force_fraction*satellite.mass_msun/strength)**(1/3)
    if exterior >= satellite.truncation_radius_kpc:
        return exterior
    if hasattr(satellite, "lagrangian_radius_for_mass"):
        # The energy-ordered profile has an analytic monotone shell map. Find
        # the tidal boundary in initial radius, preserving the heated shape.
        def residual(logri):
            ri = math.exp(logri)
            mass = satellite.initial_mass_at_radius(ri)
            radius = satellite.map_radius(ri)
            if not np.isfinite(radius):
                return -1e100
            return math.log(G_ORBIT*satellite_force_fraction*mass/strength)-3*math.log(radius)
        upper = math.log(satellite.outer_initial_radius_kpc)
        lower = min(upper-40., -40.)
        while residual(lower) < 0:
            lower -= 40.
        ri = math.exp(brentq(residual, lower, upper, xtol=2e-12))
        return satellite.map_radius(ri)
    c = satellite.concentration
    target = strength/(4*math.pi*G_ORBIT*satellite_force_fraction*satellite.density_scale_msun_kpc3)
    # log radius retains precision for very deeply stripped profiles.
    def residual(logx):
        x = math.exp(logx)
        return math.log(_f_nfw_scalar(x))-3*logx-math.log(target)
    upper = math.log(c)
    lower = min(upper-40., -40.)
    while residual(lower) < 0:
        lower -= 40.
    return satellite.scale_radius_kpc*math.exp(brentq(residual, lower, upper, xtol=2e-12))


class _ScaledProfile:
    """Scale a nested host's physical gravitating mass, retaining its shape."""
    def __init__(self, profile, fraction, virial_radius_kpc):
        self.profile, self.fraction = profile, fraction
        self.virial_radius_kpc = virial_radius_kpc
    def mass(self, r): return self.fraction*self.profile.mass(r)
    def density(self, r): return self.fraction*self.profile.density(r)
    def potential(self, r): return self.fraction*self.profile.potential(r)
    def acceleration(self, p): return self.fraction*self.profile.acceleration(p)
    def tidal_tensor(self, p): return self.fraction*self.profile.tidal_tensor(p)
    def velocity_dispersion(self, r): return math.sqrt(self.fraction)*self.profile.velocity_dispersion(r)


@dataclass
class _Segment:
    start: float
    stop: float
    solution: Any
    parents: tuple
    active: tuple


@dataclass
class OrbitalTrack:
    name: str
    initial_mass_msun: float
    max_age_gyr: float
    metadata: dict
    source_group: str | None = None
    terminal_kind: str = "surviving"
    terminal_age_gyr: float | None = None
    terminal_mass_msun: float | None = None
    events: list[dict] = field(default_factory=list)
    _system: Any = field(default=None, repr=False)
    _index: int = field(default=0, repr=False)
    _initial_row: dict | None = field(default=None, repr=False)
    _terminal_row: dict | None = field(default=None, repr=False)
    _event_rows: list = field(default_factory=list, repr=False)
    _cache: dict = field(default_factory=dict, repr=False)

    def at(self, age, side="right"):
        age = float(age)
        if side not in ("left", "right"):
            raise ValueError("side must be left or right")
        if not np.isfinite(age) or age < 0 or age > self.max_age_gyr+1e-10:
            raise ValueError("Requested age is outside the track horizon")
        key = (age, side)
        if key in self._cache:
            return dict(self._cache[key])
        if age == 0 and side == "left":
            return dict(self._initial_row)
        if self.terminal_age_gyr is not None and (age > self.terminal_age_gyr or
                                                    (age == self.terminal_age_gyr and side == "right")):
            row = dict(self._terminal_row)
            row.update(age_gyr=age, status=self.terminal_kind)
            return row
        matching = [(left, right) for event_age, left, right in self._event_rows if age == event_age]
        if matching:
            return dict(matching[0][0] if side == "left" else matching[-1][1])
        for segment in (self._system.segments if side == "left" else reversed(self._system.segments)):
            if segment.start <= age <= segment.stop:
                states = np.asarray(segment.solution(age)).reshape(-1, _NSTATE)
                row = self._system.row(self._index, age, states, segment.parents)
                self._cache[key] = row
                return dict(row)
        if age == 0:
            return dict(self._initial_row)
        raise ValueError(f"Dense orbital output has no coverage at {age}")

    def samples(self, ages):
        return [self.at(float(t)) for t in ages]


class _OrbitSystem:
    def __init__(self, host, initials, parents, duration, physics, rtol, atol, max_step):
        self.host, self.initials, self.physics = host, list(initials), physics
        self.n = len(initials)
        self.parents = list(parents)
        self.active = [True]*self.n
        self.duration = duration
        if physics.structure_model == "shells":
            from .orbital_shells import EnergyShellNFW
            structure_class = EnergyShellNFW
        else:
            structure_class = EvolvingNFW
        self.structures = [structure_class(x.mass_msun, x.scale_radius_kpc, x.virial_radius_kpc) for x in initials]
        self.segments = []
        self.nfev = 0
        self.maximum_positive_cap_coordinate = 0.
        self.rtol, self.atol, self.max_step = rtol, atol, max_step
        group = "hierarchy:"+"|".join(x.name for x in initials) if any(p is not None for p in parents) else None
        self.tracks = [OrbitalTrack(x.name, x.mass_msun, duration,
             {"physics_provider": "independent", "stationary_host": not hasattr(host, "for_age"),
             "age_translation_valid": not hasattr(host, "for_age"), "family": x.family,
             "host": host.to_dict(), "initial": asdict(x), "physics": asdict(physics),
             "structure_closure": "first_order_energy_shell_NFW" if physics.structure_model == "shells" else "homologous_NFW_energy_balance_with_outer_truncation",
             "density_sink": "heated_continuation_density_at_initial_scale_radius",
             "scale_radius_output": "rmax/2.162581587 for shells; actual NFW rs for homology",
             "stripped_ledger": "total continuous tidal loss including heating-unbound shells",
             "mass_convention": "per-lineage inclusive mass",
             "integration": {"method": "DOP853", "rtol": rtol, "atol": atol, "max_step_gyr": max_step},
             "hierarchy_force": "immediate_parent_spherical_only"},
            source_group=group, _system=self, _index=i) for i, x in enumerate(initials)]

    def profile(self, i, state):
        if self.physics.structure_model == "shells":
            q = max(0., float(state[8]))
            limit, _ = self.structures[i].mass_limit(q)
            m = limit*math.exp(float(np.clip(state[6], -690., 0.)))
            return self.structures[i].profile(m, q)
        m = self.initials[i].mass_msun*math.exp(float(np.clip(state[6], -690., 0.)))
        return self.structures[i].profile(m, float(np.clip(state[7], 0., 40.)))

    def profiles(self, states):
        return [self.profile(i, states[i]) for i in range(self.n)]

    def host_for(self, i, profiles, parents=None, age=0.):
        p = (self.parents if parents is None else parents)[i]
        if p is None:
            return self.host.for_age(age) if hasattr(self.host, "for_age") else self.host
        return _ScaledProfile(profiles[p], self.physics.satellite_force_fraction,
                              self.initials[p].virial_radius_kpc)

    def depth(self, i, parents):
        depth = 1
        while parents[i] is not None:
            i = parents[i]
            depth += 1
        return depth

    def top_position(self, i, states, parents):
        result = states[i, :3].copy()
        while parents[i] is not None:
            i = parents[i]
            result += states[i, :3]
        return result

    def row(self, i, age, states, parents):
        state = states[i]
        profile = self.profile(i, state)
        structure = self.structures[i]
        host = self.host_for(i, self.profiles(states), parents, age=age)
        r = float(np.linalg.norm(state[:3]))
        rt = tidal_radius(host, profile, state[:3], state[3:6],
                          satellite_force_fraction=self.physics.satellite_force_fraction)
        return {"age_gyr": float(age), "status": "surviving", "depth": self.depth(i, parents),
                "parent_index": parents[i], "mass_msun": profile.mass_msun,
                "bound_mass_msun": profile.mass_msun,
                "radius_kpc": float(np.linalg.norm(self.top_position(i, states, parents))),
                "radius_parent_kpc": r, "position_kpc": state[:3].tolist(),
                "velocity_km_s": (state[3:6]/KM_S_TO_KPC_GYR).tolist(),
                "scale_radius_kpc": profile.scale_radius_kpc,
                "truncation_radius_kpc": float(profile.truncation_radius_kpc) if np.isfinite(profile.truncation_radius_kpc) else None,
                "tidal_radius_kpc": None if not np.isfinite(rt) else float(rt),
                "vmax_km_s": float(profile.vmax_km_s), "rmax_kpc": profile.rmax_kpc,
                "j_msun2_kpc3": structure.j_factor(profile),
                "expansion_factor": (self.structures[i].half_mass_radius(profile)/self.structures[i].lagrangian_radius(0.5*profile.mass_msun)
                                     if self.physics.structure_model == "shells" else math.exp(float(np.clip(state[7], 0, 40)))),
                "heating_q_gyr2": max(0., float(state[8])),
                "density_criterion_msun_kpc3": self.physics.satellite_force_fraction*structure.density_at_initial_scale(profile, truncated=False),
                "df_specific_work_kpc2_gyr2": float(state[18]),
                "orbital_specific_energy_kpc2_gyr2": float(0.5*np.dot(state[3:6], state[3:6])+host.potential(r))}

    def rhs(self, age, flat):
        states = flat.reshape(self.n, _NSTATE)
        profiles = self.profiles(states)
        out = np.zeros_like(states)
        p = self.physics
        for i in range(self.n):
            if not self.active[i]:
                continue
            y = states[i]
            r, v = y[:3], y[3:6]
            radius = float(np.linalg.norm(r))
            profile = profiles[i]
            host = self.host_for(i, profiles, age=age)
            gravity = host.acceleration(r)
            if p.recoil_correction:
                enclosed = p.satellite_force_fraction*float(profile.mass(radius))
                ratio = min(enclosed, profile.mass_msun)/float(host.mass(radius))
                gravity = gravity*(1+np.clip(ratio, 0., 1.))
            drag = np.zeros(3)
            if p.dynamical_friction:
                ext = min(1., p.satellite_force_fraction*float(profile.mass(radius))/profile.mass_msun) if p.extended_friction else 1.
                drag = chandrasekhar_acceleration(host, r, v, profile.mass_msun,
                                                 p.coulomb_log, extended_factor=ext)
            out[i, :3] = v
            out[i, 3:6] = gravity+drag
            out[i, 18] = float(np.dot(v, drag))
            period = orbital_period(host, r, v)
            stripping_log_rate = 0.
            if p.tidal_stripping and p.stripping_efficiency > 0:
                rt = tidal_radius(host, profile, r, v, satellite_force_fraction=p.satellite_force_fraction)
                inside = profile.mass_msun if not np.isfinite(rt) else float(profile.mass(rt))
                stripping_log_rate = -p.stripping_efficiency*max(0., 1-inside/profile.mass_msun)/period
                out[i, 6] = stripping_log_rate
            qdot = 0.
            if p.tidal_heating and p.heating_efficiency > 0:
                tensor = host.tidal_tensor(r)
                memory = y[9:18].reshape(3, 3)
                out[i, 9:18] = (tensor-p.heating_memory_decay*memory/period).ravel()
                speed = float(np.linalg.norm(v))
                rhalf = self.structures[i].half_mass_radius(profile)
                omega_half = math.sqrt(G_ORBIT*p.satellite_force_fraction*0.5*profile.mass_msun/rhalf**3)
                adiabatic = (1+(radius*omega_half/speed)**2)**(-p.adiabatic_index) if speed > 0 else 0.
                qdot = max(0., p.heating_efficiency/3*adiabatic*float(np.sum(tensor*memory)))
                out[i, 8] = qdot
                if p.structure_model == "homology":
                    out[i, 7] = self.structures[i].log_expansion_rate(profile, qdot)
            if p.structure_model == "shells":
                _, dloglimit_dq = self.structures[i].mass_limit(max(0., float(y[8])))
                limit_log_rate = dloglimit_dq*qdot
                relative_log_rate = stripping_log_rate-limit_log_rate
                # Reflected coordinate j=ln(m/M_energy_bound)<=0. In the
                # interior the physical mass changes only by stripping;
                # at j=0 it also follows the shrinking energy-bound cap.
                out[i, 6] = relative_log_rate if y[6] < 0 else min(0., relative_log_rate)
        return out.ravel()

    def event_value(self, kind, i, states, profiles, age=0.):
        p = self.physics
        profile = profiles[i]
        host = self.host_for(i, profiles, age=age)
        if kind == "merged":
            boundary = max(p.merger_radius_kpc, p.merger_radius_fraction*host.virial_radius_kpc)
            return float(np.linalg.norm(states[i, :3]))/boundary-1
        if kind == "disrupted":
            rho = p.satellite_force_fraction*self.structures[i].density_at_initial_scale(profile, truncated=False)
            rho0 = 3*self.initials[i].mass_msun/(4*math.pi*self.initials[i].virial_radius_kpc**3)
            return rho/(rho0*p.disruption_density_fraction)-1
        if kind == "unresolved":
            threshold = max(p.resolution_mass_msun, p.resolution_mass_fraction*self.initials[i].mass_msun)
            return math.log(profile.mass_msun/threshold)
        if kind == "structural_limit":
            return math.log(p.maximum_expansion)-states[i, 7]
        if kind == "released":
            parent = self.parents[i]
            return profiles[parent].truncation_radius_kpc/float(np.linalg.norm(states[i, :3]))-1
        raise ValueError(kind)

    def event_functions(self):
        p = self.physics
        descriptors, functions = [], []
        for i in range(self.n):
            if not self.active[i]:
                continue
            kinds = []
            # Explicit same-time priority: density destruction, numerical cuts,
            # central merging, then promotion. Earliest roots always win.
            if p.disruption_density_fraction > 0: kinds.append("disrupted")
            if max(p.resolution_mass_msun, p.resolution_mass_fraction*self.initials[i].mass_msun) > 0: kinds.append("unresolved")
            if p.tidal_heating and p.structure_model == "homology": kinds.append("structural_limit")
            if max(p.merger_radius_kpc, p.merger_radius_fraction) > 0: kinds.append("merged")
            if p.promote_at_tidal_boundary and self.parents[i] is not None: kinds.append("released")
            for kind in kinds:
                def event(t, flat, kind=kind, i=i):
                    states = flat.reshape(self.n, _NSTATE)
                    return self.event_value(kind, i, states, self.profiles(states), age=t)
                event.terminal, event.direction = True, -1
                descriptors.append((kind, i))
                functions.append(event)
        return descriptors, functions

    def promote(self, i, age, states, reason):
        parent = self.parents[i]
        before_parents = tuple(self.parents)
        before_rows = {j: self.row(j, age, states, before_parents) for j in range(self.n) if self.active[j]}
        old_depths = {j: self.depth(j, before_parents) for j in before_rows}
        states[i, :6] += states[parent, :6]
        self.parents[i] = self.parents[parent]
        for j, left in before_rows.items():
            new_depth = self.depth(j, self.parents)
            if new_depth != old_depths[j]:
                right = self.row(j, age, states, self.parents)
                event = {"kind": "released", "age_gyr": float(age), "depth_before": old_depths[j],
                         "depth_after": new_depth, "mass_msun": right["mass_msun"], "reason": reason,
                         "position_before_kpc": left["position_kpc"], "position_after_kpc": right["position_kpc"],
                         "velocity_before_km_s": left["velocity_km_s"], "velocity_after_km_s": right["velocity_km_s"]}
                self.tracks[j].events.append(event)
                self.tracks[j]._event_rows.append((float(age), left, right))

    def process_event(self, descriptor, age, states):
        kind, i = descriptor
        if kind == "released":
            self.promote(i, age, states, "outside_parent_truncation")
            return
        row = self.row(i, age, states, self.parents)
        track = self.tracks[i]
        terminal = "unresolved" if kind == "structural_limit" else kind
        track.terminal_kind, track.terminal_age_gyr = terminal, float(age)
        track.terminal_mass_msun, track._terminal_row = row["mass_msun"], row
        track.events.append({"kind": terminal, "age_gyr": float(age), "mass_msun": row["mass_msun"],
                             "depth_before": row["depth"], "reason": kind,
                             "event_residual": float(self.event_value(kind, i, states, self.profiles(states), age=age))})
        track._event_rows.append((float(age), row, {**row, "status": terminal}))
        # Synchronize all coordinates at the root time before moving children.
        for child in range(self.n):
            if self.active[child] and self.parents[child] == i:
                self.promote(child, age, states, "parent_"+terminal)
        self.active[i] = False

    def run(self):
        y = np.zeros((self.n, _NSTATE))
        for i, initial in enumerate(self.initials):
            y[i, :3], y[i, 3:6] = initial.position_kpc, np.asarray(initial.velocity_km_s)*KM_S_TO_KPC_GYR
        for i, track in enumerate(self.tracks):
            track._initial_row = self.row(i, 0., y, self.parents)
        age = 0.
        event_count = 0
        while True:
            descriptors, functions = self.event_functions()
            # Initial or simultaneous events are processed without advancing time.
            triggered = [j for j, f in enumerate(functions) if f(age, y.ravel()) <= 1e-10]
            if triggered:
                self.process_event(descriptors[triggered[0]], age, y)
                event_count += 1
                if event_count > 4*self.n*self.n+4*self.n:
                    raise RuntimeError("Hierarchy event processing failed to make progress")
                continue
            if age >= self.duration or not any(self.active):
                break
            parents, active = tuple(self.parents), tuple(self.active)
            solution = solve_ivp(self.rhs, (age, self.duration), y.ravel(), method="DOP853",
                                 rtol=self.rtol, atol=self.atol, max_step=self.max_step,
                                 dense_output=True, events=functions or None)
            self.nfev += solution.nfev
            if self.physics.structure_model == "shells":
                self.maximum_positive_cap_coordinate = max(self.maximum_positive_cap_coordinate,
                                                           float(np.max(solution.y[6::_NSTATE])))
            if not solution.success:
                raise RuntimeError(f"Independent orbit integration failed at {solution.t[-1]} Gyr: {solution.message}")
            stop = float(solution.t[-1])
            self.segments.append(_Segment(age, stop, solution.sol, parents, active))
            age, y = stop, solution.y[:, -1].reshape(self.n, _NSTATE).copy()
            hits = [(float(times[0]), j) for j, times in enumerate(solution.t_events or []) if len(times)]
            if hits:
                _, j = min(hits)
                self.process_event(descriptors[j], age, y)
                event_count += 1
            elif age < self.duration:
                raise RuntimeError("Integrator ended before the requested horizon")
        for track in self.tracks:
            track.metadata["integration"]["system_nfev"] = self.nfev
            track.metadata["integration"]["system_segments"] = len(self.segments)
            if self.physics.structure_model == "shells":
                track.metadata["integration"]["max_positive_cap_log_coordinate"] = self.maximum_positive_cap_coordinate
        return self.tracks


def evolve_hierarchy(host, initials, parent_indices, max_age_gyr, *, physics=None,
                     rtol=2e-7, atol=1e-9, max_step=0.05):
    """Evolve one conditional hierarchy, with synchronous release and sinks.

    Each parent's mass is inclusive. Lineage ledgers can be summed for a
    population accounting identity; that sum is not a unique-particle budget.
    Source weights of members of one hierarchy must remain coherent.
    """
    initials = list(initials)
    parents = list(parent_indices)
    if not initials or len(parents) != len(initials):
        raise ValueError("Provide one parent index per initial satellite")
    if len({x.name for x in initials}) != len(initials):
        raise ValueError("Satellite names must be unique within a hierarchy")
    if not np.isfinite(max_age_gyr) or max_age_gyr <= 0:
        raise ValueError("max_age_gyr must be finite and positive")
    for value, name in ((rtol, "rtol"), (atol, "atol"), (max_step, "max_step")):
        if not np.isfinite(value) or value <= 0: raise ValueError(f"{name} must be finite and positive")
    for i, parent in enumerate(parents):
        if parent is not None and (not isinstance(parent, (int, np.integer)) or parent < 0 or parent >= len(initials)):
            raise ValueError("Parent indices must be None or valid integer indices")
        seen = {i}
        while parent is not None:
            if parent in seen: raise ValueError("Parent graph must be acyclic")
            seen.add(parent)
            parent = parents[parent]
    physics = OrbitPhysics() if physics is None else physics
    system = _OrbitSystem(host, initials, parents, float(max_age_gyr), physics,
                          float(rtol), float(atol), float(max_step))
    start = time.perf_counter()
    tracks = system.run()
    elapsed = time.perf_counter()-start
    for track in tracks: track.metadata["integration"]["system_wall_s"] = elapsed
    return tracks


def evolve_orbit(host, initial, max_age_gyr, *, physics=None, rtol=2e-7,
                 atol=1e-9, max_step=0.05):
    """Evolve one independent conditional response from numerical inputs."""
    return evolve_hierarchy(host, [initial], [None], max_age_gyr, physics=physics,
                             rtol=rtol, atol=atol, max_step=max_step)[0]
