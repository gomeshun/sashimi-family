"""Import native Galacticus trajectories as positive population responses.

The JSON bank is produced by ``galacticus/run_full_physics_suite.py``. Each
column is a conditional initial cell; it retains the native event history,
not a newly sampled object. Terminal and host-change events become repeated
age frames, preserving their jumps under source convolution. Native terminal
bound mass is retained in a separate absorbing ledger, rather than replaced
by the zero *live* mass in later snapshots.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import json
from pathlib import Path
import numpy as np

from .population import HistogramAxis, HistogramSpec, MomentSpec, PopulationLayout, ResponseKernel


_TERMINAL = {"merged": 1, "disrupted": 2, "resolution_cut": 3, "unresolved": 3}
_ALIVE = {"alive", "surviving"}
_ALIASES = {
    "orbital_radius_mpc": "radius_mpc",
    "scale_radius_mpc": "rscale_mpc",
    "heating_normalized": "tidal_heating_normalized",
}


def _finite(value, description):
    try:
        result = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f"Missing or invalid {description}") from error
    if not np.isfinite(result):
        raise ValueError(f"Non-finite {description}")
    return result


def _age(record, initial_time, description):
    """Require a reported time; a snapshot bracket alone is not an event time."""
    if record.get("age_gyr") is not None:
        age = _finite(record["age_gyr"], f"{description} age")
        if record.get("time_gyr") is not None:
            inferred = _finite(record["time_gyr"], f"{description} time") - initial_time
            if not np.isclose(age, inferred, rtol=0, atol=2e-9*max(1., abs(age))):
                raise ValueError(f"Inconsistent absolute time and age for {description}")
    elif record.get("time_gyr") is not None:
        age = _finite(record["time_gyr"], f"{description} time") - initial_time
    else:
        raise ValueError(f"{description} requires an explicit age/time; a bracket alone is insufficient")
    if age < -1e-12:
        raise ValueError(f"Negative age for {description}")
    return max(0., age)


def _scalar(row, key):
    key = _ALIASES.get(key, key)
    value = row.get(key)
    if value is not None and np.ndim(value) == 0:
        try:
            return float(value)
        except (ValueError, TypeError):
            pass
    if key in {"radius_mpc", "speed_km_s"}:
        vector = row.get("position_mpc" if key == "radius_mpc" else "velocity_km_s")
        if vector is not None and len(vector) == 3 and all(x is not None for x in vector):
            return float(np.linalg.norm(np.asarray(vector, dtype=float)))
    for prefix, vector_key, suffix in (("position_", "position_mpc", "_mpc"),
                                       ("velocity_", "velocity_km_s", "_km_s")):
        if key.startswith(prefix) and key.endswith(suffix):
            axis = key[len(prefix):-len(suffix)]
            vector = row.get(vector_key)
            if axis in "xyz" and len(axis) == 1 and vector is not None:
                value = vector["xyz".index(axis)]
                return None if value is None else float(value)
    return None


def _retained_mass(value, initial_mass, description):
    value = _finite(value, description)
    tolerance = 2e-12*initial_mass
    if value < -tolerance or value > initial_mass + tolerance:
        raise ValueError(f"{description} lies outside [0, initial mass]")
    return float(np.clip(value, 0., initial_mass))


@dataclass
class _Segment:
    start: float
    end: float
    depth: int
    parent: int | None
    points: list[tuple[float, dict]]
    _field_samples: dict[str, tuple[np.ndarray, np.ndarray]] = field(default_factory=dict, repr=False)

    def interpolate(self, age, key):
        if key not in self._field_samples:
            samples = [(time, _scalar(row, key)) for time, row in self.points]
            samples = [(time, value) for time, value in samples if value is not None and np.isfinite(value)]
            if not samples:
                raise ValueError(f"Native live segment lacks observable {key}")
            times, values = np.asarray(samples, dtype=float).T
            self._field_samples[key] = times, values
        times, values = self._field_samples[key]
        tolerance = 2e-10*max(1., abs(age))
        if age < times[0]-tolerance or age > times[-1]+tolerance:
            raise ValueError(f"Observable {key} has no native interpolation coverage at age {age}")
        return float(np.interp(age, times, values))


class _Track:
    def __init__(self, case, node):
        self.case, self.node = case, node
        self.label = f"{case['case']}/node{node['node_index']}"
        self.m0 = _finite(node.get("initial_mass_msun"), f"{self.label} initial mass")
        if self.m0 <= 0:
            raise ValueError(f"Initial mass must be positive for {self.label}")
        manifest = case.get("manifest", {})
        self.t0 = _finite(manifest.get("t_initial_gyr", 0.), f"{self.label} initial time")
        self.initial_depth = int(node.get("initial_depth", 1))
        if self.initial_depth < 1:
            raise ValueError(f"A native subhalo cell needs initial depth >= 1: {self.label}")
        self.initial_parent = node.get("initial_parent_index")
        self.initial_parent = None if self.initial_parent is None else int(self.initial_parent)
        self.status = node.get("terminal_status")
        if self.status not in _ALIVE | set(_TERMINAL):
            raise ValueError(f"Unclassified native terminal/disappearance status for {self.label}: {self.status}")

        self.events = []
        for original in node.get("events", []):
            event = dict(original)
            if event.get("native_criterion_satisfied") is False:
                raise ValueError(f"Native accepted state fails its declared event criterion: {self.label}")
            kind = event.get("kind")
            if kind not in set(_TERMINAL) | {"released"}:
                raise ValueError(f"Unknown native event kind for {self.label}: {kind}")
            event["age_gyr"] = _age(event, self.t0, f"{self.label} event")
            self.events.append(event)
        self.events.sort(key=lambda event: event["age_gyr"])
        terminals = [event for event in self.events if event["kind"] in _TERMINAL]
        if len(terminals) > 1:
            raise ValueError(f"Multiple terminal events for {self.label}")
        self.terminal = terminals[0] if terminals else None
        if (self.status in _ALIVE) != (self.terminal is None):
            raise ValueError(f"Native terminal status and event evidence disagree for {self.label}")
        if self.terminal and _TERMINAL[self.status] != _TERMINAL[self.terminal["kind"]]:
            raise ValueError(f"Native terminal event channel disagrees for {self.label}")
        self.releases = [event for event in self.events if event["kind"] == "released"]
        if self.terminal and any(event["age_gyr"] > self.terminal["age_gyr"] for event in self.releases):
            raise ValueError(f"A release follows an absorbing event for {self.label}")

        snapshots = node.get("snapshots", [])
        live_rows = []
        snapshot_ages = []
        for row in snapshots:
            age = _age(row, self.t0, f"{self.label} snapshot")
            snapshot_ages.append(age)
            status = row.get("status")
            if status in _ALIVE:
                if self.terminal and age > self.terminal["age_gyr"] + 2e-9:
                    raise ValueError(f"Native node resurrects after its terminal event: {self.label}")
                live_rows.append((age, 0, dict(row)))
            elif status in _TERMINAL:
                if self.terminal is None or _TERMINAL[status] != _TERMINAL[self.terminal["kind"]]:
                    raise ValueError(f"Unclassified native disappearance for {self.label}")
                if age < self.terminal["age_gyr"] - 2e-9:
                    raise ValueError(f"Native node disappears before its reported event: {self.label}")
            else:
                raise ValueError(f"Unclassified native disappearance/snapshot for {self.label}")
        for row in node.get("trajectory", []):
            if row.get("status", "alive") not in _ALIVE:
                raise ValueError(f"Trajectory rows must be native live/left-limit states: {self.label}")
            age = _age(row, self.t0, f"{self.label} trajectory")
            if self.terminal and age > self.terminal["age_gyr"] + 2e-9:
                raise ValueError(f"Native trajectory continues after absorption: {self.label}")
            live_rows.append((age, 1, dict(row)))
        if not live_rows:
            raise ValueError(f"No native live states for {self.label}")
        for _, _, row in live_rows:
            mass = _retained_mass(row.get("bound_mass_msun"), self.m0, f"{self.label} live mass")
            if mass <= 0:
                raise ValueError(f"Zero live mass needs an explicit native terminal event: {self.label}")
            row["bound_mass_msun"] = mass

        observed = snapshot_ages or [age for age, _, _ in live_rows]
        output_times = manifest.get("output_times_gyr", [])
        self.declared_horizon = max(observed + [float(t)-self.t0 for t in output_times])
        if self.terminal is None:
            censor = node.get("right_censored_at_gyr")
            if censor is None:
                raise ValueError(f"Surviving native cell needs an explicit right-censor horizon: {self.label}")
            self.censor_age = _finite(censor, f"{self.label} censor time") - self.t0
            if self.censor_age <= 0:
                raise ValueError(f"Native censor horizon must exceed initial time: {self.label}")
            self.horizon = min(self.censor_age, max(age for age, _, _ in live_rows))
            if self.horizon < self.censor_age - 2e-9:
                raise ValueError(f"Native live states do not reach the declared censor horizon: {self.label}")
        else:
            self.censor_age = None
            self.horizon = self.terminal["age_gyr"]
            self.terminal_mass = _retained_mass(self.terminal.get("bound_mass_msun"), self.m0,
                                                f"{self.label} terminal bound mass")
            before = self.terminal.get("state_before")
            if not isinstance(before, dict):
                raise ValueError(f"A terminal event needs its native state_before: {self.label}")
            before_mass = _retained_mass(before.get("bound_mass_msun"), self.m0, f"{self.label} pre-terminal mass")
            if not np.isclose(before_mass, self.terminal_mass, rtol=2e-10, atol=1e-12):
                raise ValueError(f"Terminal deposited mass disagrees with state_before for {self.label}")

        self.initial_row = min(live_rows, key=lambda point: (point[0], -point[1]))[2]
        if min(age for age, _, _ in live_rows) > 2e-9:
            raise ValueError(f"Native response must start at age zero: {self.label}")
        self.initial_metadata = next((dict(initial) for initial in manifest.get("initial_nodes", [])
                                      if int(initial.get("node_index", -1)) == int(node["node_index"])), {})
        self.event_notes = []
        depth, parent = self.initial_depth, self.initial_parent
        starts = [(0., depth, parent, None)]
        ends = []
        for event in self.releases:
            age = event["age_gyr"]
            if age > self.horizon + 2e-9:
                raise ValueError(f"Release lies outside native coverage: {self.label}")
            before, after = event.get("state_before"), event.get("state_after")
            if not isinstance(before, dict) or not isinstance(after, dict):
                raise ValueError(f"A release needs both native state_before and state_after: {self.label}")
            before_depth, after_depth = int(before.get("depth", depth)), int(after.get("depth", 0))
            if before_depth != depth or not 1 <= after_depth < before_depth:
                raise ValueError(f"Inconsistent release hierarchy transition for {self.label}")
            new_parent = event.get("new_parent_index", after.get("parent_index"))
            if new_parent is None:
                raise ValueError(f"A release needs its new parent: {self.label}")
            new_parent = int(new_parent)
            if after.get("parent_index") is not None and int(after["parent_index"]) != new_parent:
                raise ValueError(f"Release parent and state_after disagree for {self.label}")
            mass = _retained_mass(event.get("bound_mass_msun", after.get("bound_mass_msun")), self.m0,
                                   f"{self.label} released bound mass")
            event.update(source_depth=depth, target_depth=after_depth, released_mass=mass)
            self.event_notes.append({"kind": "released", "age_gyr": age,
                                     "state_before_age_offset_gyr": _age(before, self.t0, "release before")-age,
                                     "state_after_age_offset_gyr": _age(after, self.t0, "release after")-age,
                                     "time_precision": event.get("time_precision", "reported native time")})
            ends.append((age, before))
            depth, parent = after_depth, new_parent
            starts.append((age, depth, parent, after))
        ends.append((self.horizon, self.terminal.get("state_before") if self.terminal else None))
        self.segments = []
        used_rows = set()
        for (start, depth, parent, anchor_start), (end, anchor_end) in zip(starts, ends):
            if end < start:
                raise ValueError(f"Invalid native event ordering for {self.label}")
            points = []
            for index, (age, priority, row) in enumerate(live_rows):
                if age < start-2e-9 or age > end+2e-9:
                    continue
                if parent is not None and row.get("parent_index") is not None and int(row["parent_index"]) != parent:
                    continue
                if row.get("depth") is not None and int(row["depth"]) != depth:
                    continue
                points.append((float(np.clip(age, start, end)), priority, row))
                used_rows.add(index)
            if anchor_start is not None:
                points.append((start, 2, anchor_start))
            if anchor_end is not None:
                points.append((end, 2, anchor_end))
            if not points:
                raise ValueError(f"Native history has an empty event segment: {self.label}")
            points.sort(key=lambda point: (point[0], point[1]))
            unique = {}
            for age, _, row in points:
                unique[age] = row
            self.segments.append(_Segment(start, end, depth, parent, sorted(unique.items())))
        for index, (age, _, row) in enumerate(live_rows):
            if index not in used_rows and age <= self.horizon+2e-9:
                # Log times have six decimals; near that boundary its explicit
                # before/after anchors supply the intended state.
                near_release = any(abs(age-event["age_gyr"]) <= 5.1e-7 for event in self.releases)
                if not near_release:
                    raise ValueError(f"Unclassified native parent/depth change for {self.label} at age {age}")

    def _active_releases(self, age, right):
        return [event for event in self.releases if event["age_gyr"] < age or
                (right and event["age_gyr"] == age)]

    def sample(self, age, right, observable_names, n_depth):
        releases = self._active_releases(age, right)
        segment = self.segments[len(releases)]
        absorbed = self.terminal is not None and (
            age > self.terminal["age_gyr"] or (right and age == self.terminal["age_gyr"]))
        status = _TERMINAL[self.terminal["kind"]] if absorbed else 0
        mass = self.terminal_mass if absorbed else segment.interpolate(age, "bound_mass_msun")
        mass = _retained_mass(mass, self.m0, f"{self.label} sampled mass")
        if not absorbed and mass <= 0:
            raise ValueError(f"Zero live mass at age {age} requires a terminal event: {self.label}")
        observables = {}
        for key in observable_names:
            if absorbed:
                observables[key] = 0.  # Histogram selection is by live status.
            elif key == "bound_mass_msun":
                observables[key] = mass
            elif key == "bound_fraction":
                observables[key] = mass/self.m0
            elif key == "age_gyr":
                observables[key] = age
            elif key == "depth":
                observables[key] = segment.depth
            elif key in {"rmax_over_initial_rmax", "vmax_over_initial_vmax"}:
                base = "rmax_mpc" if key.startswith("rmax") else "vmax_km_s"
                initial = _scalar(self.initial_row, base)
                if initial is None or initial <= 0:
                    raise ValueError(f"Missing positive initial {base}: {self.label}")
                observables[key] = segment.interpolate(age, base)/initial
            elif key == "rmax_over_rscale":
                observables[key] = segment.interpolate(age, "rmax_mpc")/segment.interpolate(age, "rscale_mpc")
            else:
                observables[key] = segment.interpolate(age, key)
        counts, release_mass = np.zeros(n_depth-1), np.zeros(n_depth-1)
        for event in releases:
            for depth in range(event["source_depth"], event["target_depth"], -1):
                counts[depth-2] += 1.
                release_mass[depth-2] += event["released_mass"]
        return status, mass, segment.depth, observables, counts, release_mass


def _positive_edges(tracks, field, count=33):
    values = []
    for track in tracks:
        for segment in track.segments:
            for _, row in segment.points:
                value = _scalar(row, field)
                if value is not None and np.isfinite(value) and value > 0:
                    values.append(value)
    if not values:
        raise ValueError(f"Default native histograms need positive {field}; supply a custom layout for other outputs")
    low, high = min(values), max(values)
    if np.isclose(low, high, rtol=1e-12, atol=0):
        low, high = low/2, high*2
    else:
        padding = max(.05*np.log(high/low), .01)
        low, high = low*np.exp(-padding), high*np.exp(padding)
    return np.geomspace(low, high, count)


def _default_layout(tracks):
    depth = max(track.initial_depth for track in tracks)
    mass = HistogramAxis("bound_mass_msun", _positive_edges(tracks, "bound_mass_msun"))
    radius = HistogramAxis("radius_mpc", _positive_edges(tracks, "radius_mpc"))
    structure = HistogramAxis("rmax_mpc", _positive_edges(tracks, "rmax_mpc"))
    moments = tuple(MomentSpec(name, name) for name in ("radius_mpc", "rmax_mpc", "vmax_km_s"))
    return PopulationLayout(depth, (HistogramSpec("mass_radius", (mass, radius)),
                                    HistogramSpec("mass_structure", (mass, structure))), moments)


def build_native_kernel(bank_path, cases=None, age_step=.1, layout=None, max_age=None,
                        *, allow_mixed_physics=False) -> ResponseKernel:
    """Build an age response from native schema-1 trajectories and events.

    By default, a production bank uses only ``manifest.role == 'training'``;
    held-out cells require explicit case selection. Smoke-only banks use their
    non-held-out cases. Physics fingerprints must agree unless the caller
    explicitly requests a mixed diagnostic bank.

    The default coverage ends at the earliest surviving right-censor horizon.
    Terminal cells retain their exact absorbing state beyond the event. If all
    selected cells have terminated, the default end is their latest declared
    observation horizon; an explicit finite ``max_age`` may extend that exact
    plateau. No surviving trajectory is extrapolated.
    """
    path = Path(bank_path)
    raw = path.read_bytes()
    bank = json.loads(raw)
    if bank.get("schema_version") != 1:
        raise ValueError("Unsupported native response-bank schema")
    available = bank.get("cases")
    if not isinstance(available, list) or not available:
        raise ValueError("A native response bank requires cases")
    case_names = [case.get("case") for case in available]
    if None in case_names or len(set(case_names)) != len(case_names):
        raise ValueError("Native case names must be present and unique")
    if cases is None:
        training = [case for case in available if case.get("manifest", {}).get("role") == "training"]
        selected = training or [case for case in available if case.get("manifest", {}).get("role") != "heldout"]
        selection_policy = "training_only" if training else "non_heldout_diagnostic_cases"
    else:
        requested = [cases] if isinstance(cases, str) else list(cases)
        if not requested or len(set(requested)) != len(requested):
            raise ValueError("Select one or more unique native case names")
        missing = set(requested)-set(case_names)
        if missing:
            raise ValueError(f"Unknown native cases: {sorted(missing)}")
        lookup = {case["case"]: case for case in available}
        selected = [lookup[name] for name in requested]
        selection_policy = "explicit_cases"
    if not selected:
        raise ValueError("No training or diagnostic cases; held-out cases require explicit selection")
    fingerprints = []
    for case in selected:
        fingerprint = case.get("physics_fingerprint")
        if fingerprint is None:
            fingerprint = hashlib.sha256(json.dumps(case.get("physics", {}), sort_keys=True).encode()).hexdigest()
        fingerprints.append(fingerprint)
    if len(set(fingerprints)) > 1 and not allow_mixed_physics:
        raise ValueError("Native cases have different physics fingerprints; select compatible cases or explicitly allow_mixed_physics")
    tracks = [_Track(case, node) for case in selected for node in case.get("nodes", [])]
    if not tracks:
        raise ValueError("No native satellite cells in the selected cases")
    age_step = _finite(age_step, "age_step")
    if age_step <= 0:
        raise ValueError("age_step must be positive")
    censored = [track.censor_age for track in tracks if track.censor_age is not None]
    common_censor = min(censored) if censored else None
    horizon = (common_censor if common_censor is not None else max(track.declared_horizon for track in tracks)) if max_age is None else _finite(max_age, "max_age")
    if horizon <= 0:
        raise ValueError("Native kernel coverage must be positive")
    if common_censor is not None and horizon > common_censor + 2e-10:
        raise ValueError(f"max_age {horizon} exceeds native right-censored coverage {common_censor}")
    if common_censor is not None:
        horizon = min(horizon, common_censor)
    layout = _default_layout(tracks) if layout is None else layout
    if not isinstance(layout, PopulationLayout):
        raise TypeError("layout must be a PopulationLayout")
    if layout.n_depth < max(track.initial_depth for track in tracks):
        raise ValueError("The layout lacks a native initial hierarchy depth")
    observable_names = {axis.name for histogram in layout.histograms for axis in histogram.axes}
    observable_names.update(moment.observable for moment in layout.moments)

    # Exact native event times are additional knots. Repeating each creates
    # distinct left/right limits and prevents interpolation from leaking a sink
    # or a host change to ages earlier than its event.
    event_ages = {event["age_gyr"] for track in tracks for event in track.events
                  if event["age_gyr"] <= horizon}
    regular = np.arange(0., horizon, age_step).tolist()
    unique_ages = sorted(set(regular + [0., horizon]) | event_ages)
    ages, matrices = [], []
    initial_mass = np.array([track.m0 for track in tracks])
    for age in unique_ages:
        for right in ((False, True) if age in event_ages else (True,)):
            states = [track.sample(age, right, observable_names, layout.n_depth) for track in tracks]
            outcomes = np.array([state[0] for state in states])
            retained = np.array([state[1] for state in states])
            depths = np.array([state[2] for state in states])
            observables = {key: np.array([state[3][key] for state in states]) for key in observable_names}
            releases = np.array([state[4] for state in states])
            release_mass = np.array([state[5] for state in states])
            matrices.append(layout.frame(initial_mass, outcomes, retained, depths,
                                         observables, releases, release_mass))
            ages.append(age)

    # A case may contain independent direct tracers or a connected parent/child
    # environment. Only the latter must keep coherent group weights/history.
    group_conditioned = {}
    for case in selected:
        satellite_ids = {int(node["node_index"]) for node in case.get("nodes", [])}
        group_conditioned[case["case"]] = any(
            node.get("initial_parent_index") is not None and
            int(node["initial_parent_index"]) in satellite_ids
            for node in case.get("nodes", []))
    cells = []
    for track in tracks:
        case, node, initial = track.case, track.node, track.initial_metadata
        manifest = case.get("manifest", {})
        cells.append({
            "case": case["case"], "family": manifest.get("orbit_family", case["case"]),
            "role": manifest.get("role", "diagnostic"), "node_index": node["node_index"],
            "initial_mass_msun": track.m0,
            "scale_radius_mpc": node.get("initial_scale_radius_mpc", initial.get("scale_radius_mpc")),
            "initial_depth": track.initial_depth, "initial_parent_index": track.initial_parent,
            "initial_position_mpc": initial.get("initial_position_mpc", track.initial_row.get("position_mpc")),
            "initial_velocity_km_s": initial.get("initial_velocity_km_s", track.initial_row.get("velocity_km_s")),
            "initial_coordinates": initial,
            "physics_fingerprint": case.get("physics_fingerprint"),
            "source_commit": manifest.get("source_commit"),
            "native_output": case.get("native_output"), "native_output_sha256": case.get("native_output_sha256"),
            "group_id": case["case"], "group_conditioned": group_conditioned[case["case"]],
            "terminal_status": track.status,
            "terminal_age_gyr": None if track.terminal is None else track.terminal["age_gyr"],
            "terminal_bound_mass_msun": None if track.terminal is None else track.terminal_mass,
            "right_censored_at_age_gyr": track.censor_age,
            "events": track.events, "event_state_anchor_notes": track.event_notes,
        })
    age_translation_valid = all(
        case.get("physics", {}).get("cosmology") == "staticUniverse" and
        case.get("physics", {}).get("global_host_evolution") == "prescribed constant external mass"
        for case in selected)
    metadata = {
        "method": "native_Galacticus_conditional_population_response",
        "native_bank_path": str(path.resolve()), "native_bank_sha256": hashlib.sha256(raw).hexdigest(),
        "native_schema_version": 1, "case_selection_policy": selection_policy,
        "cases": [case["case"] for case in selected], "cells": cells,
        "physics_fingerprints": sorted(set(fingerprints)),
        "physics": {case["case"]: case.get("physics", {}) for case in selected},
        "allow_mixed_physics": bool(allow_mixed_physics),
        "age_step_gyr": age_step, "coverage_age_gyr": horizon,
        "common_right_censor_age_gyr": common_censor,
        "age_translation_valid": age_translation_valid,
        "age_translation_condition": "Stationary external host, with each entire group-conditioned infall history shifted coherently; time-dependent host histories require separate kernels.",
        "event_interpolation": "Every reported terminal/release time has separate left and right frames; reported precision is preserved. Bracket-only event times are rejected.",
        "continuous_interpolation": "Linear native-state interpolation within each parent/depth segment, sampled at the age grid; positive response matrices interpolate between grid frames.",
        "release_count_convention": "Cumulative crossings indexed by source depth 2,3,...; a promotion preserves the existing child column and never creates a second object.",
        "mass_accounting": "Per-lineage inclusive budget: initial=retained+stripped; terminal retained mass is frozen at the native event. This is a bookkeeping extension, distinct from native host accretion or a native diffuse-DM reservoir. Summing nested inclusive masses is not a unique-particle host mass budget.",
        "group_weight_policy": "coherent",
        "group_conditioning": "Cases containing a satellite whose initial parent is another satellite in that case retain a shared native group history; all their columns require coherent population weights and source histories. Multiple independent direct tracers may use independent weights.",
    }
    return ResponseKernel(ages, matrices, layout, initial_mass, metadata)
