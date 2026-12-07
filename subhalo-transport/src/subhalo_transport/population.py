"""Positive, causal population transport from conditional response kernels.

A column is one initial quadrature cell (not one realized satellite). Cached
columns retain orbital/structural history and absorbing outcomes; arbitrary
nonnegative initial populations and accretion rates reuse the same operator.
An age grid may repeat a value to represent an instantaneous event exactly.
The last frame at a repeated age is the right-continuous value.

The source operator integrates a piecewise-linear matrix response against
piecewise-constant source rates analytically. Thus number and the declared
per-lineage mass accounting survive interpolation and source convolution.
"""
from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Mapping

import numpy as np
from scipy import sparse


OUTCOMES = ("surviving", "merged", "disrupted", "unresolved")
MASS_COMPONENTS = ("bound", "stripped", "merged", "disrupted", "unresolved")


@dataclass(frozen=True)
class HistogramAxis:
    """Physical bin edges with explicit underflow and overflow bins.

    Bin 0 is x < edges[0]; bin len(edges) is x >= edges[-1].
    Interior bins are left-closed, right-open. Logarithmic histograms use
    logarithmically spaced physical edges; no logarithm of zero is taken.
    """
    name: str
    edges: np.ndarray

    def __post_init__(self):
        e = np.asarray(self.edges, dtype=float).copy()
        if not self.name or e.ndim != 1 or len(e) < 2 or not np.all(np.isfinite(e)):
            raise ValueError("Each histogram axis needs a name and finite bin edges")
        if np.any(np.diff(e) <= 0):
            raise ValueError("Histogram bin edges must be strictly increasing")
        e.setflags(write=False)
        object.__setattr__(self, "edges", e)

    @property
    def size(self):
        return self.edges.size + 1


@dataclass(frozen=True)
class HistogramSpec:
    name: str
    axes: tuple[HistogramAxis, ...]

    def __post_init__(self):
        object.__setattr__(self, "axes", tuple(self.axes))
        if not self.name or not self.axes:
            raise ValueError("A histogram needs a name and at least one axis")
        if len({x.name for x in self.axes}) != len(self.axes):
            raise ValueError("Histogram axis names must be unique")


@dataclass(frozen=True)
class MomentSpec:
    """Unconditional live-object moment of a nonnegative scalar observable.

    Each depth contributes ``observable**power`` per surviving object, with
    an optional additional factor of its retained bound mass. Finite real
    powers are supported wherever the evaluated moment remains finite.
    """
    name: str
    observable: str
    power: float = 1
    mass_weighted: bool = False

    def __post_init__(self):
        if not isinstance(self.name, str) or not self.name or not isinstance(self.observable, str) or not self.observable:
            raise ValueError("A moment needs a name and scalar observable name")
        try:
            power = float(self.power)
        except (TypeError, ValueError) as error:
            raise ValueError("Moment powers must be finite real scalars") from error
        if not np.isfinite(power):
            raise ValueError("Moment powers must be finite real scalars")
        if not isinstance(self.mass_weighted, (bool, np.bool_)):
            raise ValueError("mass_weighted must be a boolean")
        object.__setattr__(self, "power", power)
        object.__setattr__(self, "mass_weighted", bool(self.mass_weighted))


@dataclass(frozen=True)
class PopulationLayout:
    n_depth: int = 1
    histograms: tuple[HistogramSpec, ...] = ()
    moments: tuple[MomentSpec, ...] = ()

    def __post_init__(self):
        object.__setattr__(self, "histograms", tuple(self.histograms))
        object.__setattr__(self, "moments", tuple(self.moments))
        if int(self.n_depth) != self.n_depth or self.n_depth < 1:
            raise ValueError("n_depth must be a positive integer")
        if len({x.name for x in self.histograms}) != len(self.histograms):
            raise ValueError("Histogram names must be unique")
        if len({x.name for x in self.moments}) != len(self.moments):
            raise ValueError("Moment names must be unique")

    @property
    def outcome_names(self):
        return OUTCOMES

    @property
    def mass_names(self):
        return MASS_COMPONENTS

    @property
    def outcome_slice(self):
        return slice(0, len(OUTCOMES))

    @property
    def mass_slice(self):
        return slice(len(OUTCOMES), len(OUTCOMES) + len(MASS_COMPONENTS))

    @property
    def release_count_slice(self):
        return slice(9, 9 + self.n_depth - 1)

    @property
    def release_mass_slice(self):
        start = self.release_count_slice.stop
        return slice(start, start + self.n_depth - 1)

    def moment_slice(self, name):
        for index, spec in enumerate(self.moments):
            if spec.name == name:
                start = self.release_mass_slice.stop + index*self.n_depth
                return slice(start, start + self.n_depth)
        raise KeyError(name)

    def histogram_shape(self, name):
        spec = self.histogram_spec(name)
        return (self.n_depth, *(x.size for x in spec.axes))

    def histogram_spec(self, name):
        for spec in self.histograms:
            if spec.name == name:
                return spec
        raise KeyError(name)

    def histogram_slice(self, name, mass_weighted=False):
        offset = self.release_mass_slice.stop + self.n_depth*len(self.moments)
        for spec in self.histograms:
            size = int(np.prod(self.histogram_shape(spec.name)))
            if spec.name == name:
                return slice(offset + (size if mass_weighted else 0),
                             offset + (2 * size if mass_weighted else size))
            offset += 2 * size
        raise KeyError(name)

    @property
    def size(self):
        return self.release_mass_slice.stop + self.n_depth*len(self.moments) + 2 * sum(
            int(np.prod(self.histogram_shape(spec.name))) for spec in self.histograms
        )

    def to_dict(self):
        return {"n_depth": self.n_depth, "histograms": [
            {"name": h.name, "axes": [{"name": a.name, "edges": a.edges.tolist()} for a in h.axes]}
            for h in self.histograms], "moments": [
                {"name": m.name, "observable": m.observable, "power": m.power,
                 "mass_weighted": m.mass_weighted} for m in self.moments]}

    @classmethod
    def from_dict(cls, value):
        return cls(value["n_depth"], tuple(HistogramSpec(h["name"], tuple(
            HistogramAxis(a["name"], a["edges"]) for a in h["axes"]))
            for h in value["histograms"]),
            tuple(MomentSpec(**m) for m in value.get("moments", [])))

    def frame(self, initial_mass, outcome, retained_mass, depth,
              observables: Mapping[str, np.ndarray] | None = None,
              release_counts=None, release_mass=None):
        """Construct one positive column per initial cell.

        retained_mass is current bound mass while surviving and the bound
        mass deposited at removal afterwards. The stripped component is
        initial_mass-retained_mass, so terminal mass is frozen at removal.
        Release tallies are cumulative transfers, separate from the mass
        reservoirs, and indexed by source depth 2, 3, ..., n_depth.
        Moments are unconditional live-object sums in each hierarchy depth;
        absorbed cells contribute zero even when their observables are absent.
        """
        m0 = np.asarray(initial_mass, dtype=float)
        status = np.asarray(outcome, dtype=int)
        retained = np.asarray(retained_mass, dtype=float)
        depths = np.asarray(depth, dtype=int)
        n = m0.size
        if m0.ndim != 1 or status.shape != (n,) or retained.shape != (n,) or depths.shape != (n,):
            raise ValueError("One mass, outcome, retained mass and depth are required per cell")
        if np.any(~np.isfinite(m0)) or np.any(m0 <= 0):
            raise ValueError("Initial masses must be finite and positive")
        if np.any((status < 0) | (status >= len(OUTCOMES))):
            raise ValueError("Unknown absorbing outcome")
        if np.any(~np.isfinite(retained)) or np.any(retained < 0) or np.any(retained > m0):
            raise ValueError("Retained masses must lie between zero and the initial mass")
        alive = status == 0
        if np.any((depths[alive] < 1) | (depths[alive] > self.n_depth)):
            raise ValueError("A surviving cell has an unrepresented hierarchy depth")
        observables = dict(observables or {})
        observables.setdefault("bound_mass_msun", retained)

        rows, cols, data = [], [], []
        def put(row, col, value):
            rr, cc, vv = np.broadcast_arrays(row, col, value)
            select = vv != 0
            rows.extend(rr[select].astype(int).ravel())
            cols.extend(cc[select].astype(int).ravel())
            data.extend(vv[select].astype(float).ravel())

        j = np.arange(n)
        put(status, j, np.ones(n))
        put(self.mass_slice.start + 1, j, m0 - retained)
        mass_index = np.where(alive, 0, status + 1)
        put(self.mass_slice.start + mass_index, j, retained)
        for values, part in ((release_counts, self.release_count_slice),
                             (release_mass, self.release_mass_slice)):
            values = np.zeros((n, self.n_depth - 1)) if values is None else np.asarray(values, dtype=float)
            if values.shape != (n, self.n_depth - 1) or np.any(~np.isfinite(values)) or np.any(values < 0):
                raise ValueError("Release arrays must be nonnegative (cell, n_depth-1) arrays")
            for d in range(self.n_depth - 1):
                put(part.start + d, j, values[:, d])

        live_cells = j[alive]
        for spec in self.moments:
            if not live_cells.size:
                continue
            if spec.observable not in observables:
                raise ValueError(f"Missing observable for moment: {spec.observable}")
            values = np.asarray(observables[spec.observable], dtype=float)
            if values.shape != (n,) or np.any(~np.isfinite(values[alive])) or np.any(values[alive] < 0):
                raise ValueError(f"Moment observable {spec.observable} must be finite and nonnegative for surviving cells")
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                moment = np.power(values[alive], spec.power)
                if spec.mass_weighted:
                    moment = moment*retained[alive]
            if np.any(~np.isfinite(moment)) or np.any(moment < 0):
                raise ValueError(f"Evaluated moment {spec.name} must be finite and nonnegative")
            put(self.moment_slice(spec.name).start + depths[alive] - 1, live_cells, moment)
        for spec in self.histograms:
            indices = [depths[alive] - 1]
            for axis in spec.axes:
                if axis.name not in observables:
                    raise ValueError(f"Missing observable for histogram axis: {axis.name}")
                values = np.asarray(observables[axis.name], dtype=float)
                if values.shape != (n,) or np.any(~np.isfinite(values[alive])):
                    raise ValueError(f"Invalid active observable {axis.name}")
                indices.append(np.searchsorted(axis.edges, values[alive], side="right"))
            indices = np.ravel_multi_index(tuple(indices), self.histogram_shape(spec.name))
            put(self.histogram_slice(spec.name).start + indices, live_cells, np.ones(live_cells.size))
            put(self.histogram_slice(spec.name, True).start + indices, live_cells, retained[alive])
        return sparse.csr_matrix((data, (rows, cols)), shape=(self.size, n))


class ResponseKernel:
    """Tabulated positive response, including exact jumps at repeated ages."""
    def __init__(self, ages, matrices, layout: PopulationLayout, initial_mass, metadata=None):
        self.ages = np.array(ages, dtype=float, copy=True)
        self.initial_mass = np.array(initial_mass, dtype=float, copy=True)
        self.layout = layout
        self.metadata = dict(metadata or {})
        if self.ages.ndim != 1 or self.ages.size < 2 or not np.all(np.isfinite(self.ages)):
            raise ValueError("ages must be a finite vector with at least two frames")
        if self.ages[0] != 0 or np.any(np.diff(self.ages) < 0) or self.ages[-1] <= 0:
            raise ValueError("ages start at zero and are nondecreasing with positive coverage")
        if self.initial_mass.ndim != 1 or not self.initial_mass.size:
            raise ValueError("initial_mass must be a nonempty vector")
        if not np.all(np.isfinite(self.initial_mass)) or np.any(self.initial_mass <= 0):
            raise ValueError("initial_mass must be finite and positive")
        self.matrices = tuple(sparse.csr_matrix(x, dtype=float, copy=True) for x in matrices)
        if len(self.matrices) != len(self.ages):
            raise ValueError("One response matrix is required per age")
        self._validate()
        self.ages.setflags(write=False)
        self.initial_mass.setflags(write=False)

    @property
    def n_initial(self):
        return self.initial_mass.size

    def _validate(self):
        prev = None
        for age, mat in zip(self.ages, self.matrices):
            if mat.shape != (self.layout.size, self.n_initial):
                raise ValueError("Response matrix shape does not match the declared layout")
            if np.any(~np.isfinite(mat.data)) or np.any(mat.data < 0):
                raise ValueError("Response matrices must be finite and nonnegative")
            counts = mat[self.layout.outcome_slice].toarray()
            mass = mat[self.layout.mass_slice].toarray()
            if not np.allclose(counts.sum(axis=0), 1, atol=2e-12, rtol=0):
                raise ValueError(f"Outcome number conservation fails at age {age}")
            if not np.allclose(mass.sum(axis=0), self.initial_mass, atol=1e-10, rtol=2e-12):
                raise ValueError(f"Per-lineage mass accounting fails at age {age}")
            terminal = counts[1:]
            transfers = mat[self.layout.release_count_slice].toarray()
            transferred_mass = mat[self.layout.release_mass_slice].toarray()
            terminal_mass = mass[2:]
            if prev is not None:
                if np.any(terminal + 1e-12 < prev[0]):
                    raise ValueError("Absorbing outcomes must be cumulative and cannot resurrect")
                if np.any(transfers + 1e-12 < prev[1]):
                    raise ValueError("Release counts must be cumulative")
                if np.any(terminal_mass + 2e-12*self.initial_mass < prev[2]):
                    raise ValueError("Terminal deposited mass must be cumulative")
                if np.any(transferred_mass + 2e-12*self.initial_mass < prev[3]):
                    raise ValueError("Released mass must be cumulative")
            prev = (terminal, transfers, terminal_mass, transferred_mass)
            for h in self.layout.histograms:
                nc = np.asarray(mat[self.layout.histogram_slice(h.name)].sum(axis=0)).ravel()
                nm = np.asarray(mat[self.layout.histogram_slice(h.name, True)].sum(axis=0)).ravel()
                if not np.allclose(nc, counts[0], atol=2e-12, rtol=0):
                    raise ValueError(f"Histogram {h.name} loses surviving counts")
                if not np.allclose(nm, mass[0], atol=1e-10, rtol=2e-12):
                    raise ValueError(f"Histogram {h.name} loses surviving mass")

    def _check_age(self, age):
        age = float(age)
        if not np.isfinite(age) or age < 0 or age > self.ages[-1]:
            raise ValueError(f"Age {age} outside calibrated coverage [0, {self.ages[-1]}]")
        return age

    def at(self, age):
        age = self._check_age(age)
        i = int(np.searchsorted(self.ages, age, side="right") - 1)
        if i == len(self.ages) - 1 or self.ages[i] == age:
            return self.matrices[i].copy()
        frac = (age - self.ages[i]) / (self.ages[i + 1] - self.ages[i])
        return ((1 - frac)*self.matrices[i] + frac*self.matrices[i + 1]).tocsr()

    def integral(self, lower, upper):
        """Analytic integral of the positive piecewise-linear response.

        Integrating each intersected segment uses positive coefficients.
        Duplicate ages carry event jumps and contribute zero interval width.
        """
        lower, upper = self._check_age(lower), self._check_age(upper)
        if upper < lower:
            raise ValueError("Integral bounds must be ordered")
        out = sparse.csr_matrix((self.layout.size, self.n_initial))
        if lower == upper:
            return out
        start = max(0, int(np.searchsorted(self.ages, lower, side="right") - 1))
        stop = min(len(self.ages) - 1, int(np.searchsorted(self.ages, upper, side="left")) + 1)
        for i in range(start, stop):
            a, b = self.ages[i:i+2]
            if b == a:
                continue
            left, right = max(lower, a), min(upper, b)
            if right <= left:
                continue
            width = right - left
            wr = width * ((left - a) + (right - a)) / (2 * (b - a))
            wl = width - wr
            out = out + wl*self.matrices[i] + wr*self.matrices[i+1]
        out.eliminate_zeros()
        return out.tocsr()

    def compile(self, output_times, source_edges=None, include_initial=True):
        """Compile all requested epochs and piecewise-constant accretion rates.

        source_rates[..., interval, initial_cell] has units expected counts/time.
        Each initial cell is a conditional response, including its host history.
        Reusing an age kernel at a new birth time presumes a stationary host
        context, or a separate bank conditioned on that infall epoch/history.
        """
        times = np.asarray(output_times, dtype=float)
        if times.ndim != 1 or not times.size or np.any(~np.isfinite(times)) or np.any(times < 0):
            raise ValueError("Output times must be a nonempty nonnegative finite vector")
        if np.any(np.diff(times) <= 0):
            raise ValueError("Output times must be strictly increasing")
        edges = None if source_edges is None else np.asarray(source_edges, dtype=float)
        if edges is not None and (edges.ndim != 1 or len(edges) < 2 or
                np.any(~np.isfinite(edges)) or np.any(edges < 0) or np.any(np.diff(edges) <= 0)):
            raise ValueError("Source edges must be finite, nonnegative, strictly increasing")
        if edges is not None and self.metadata.get("age_translation_valid") is False:
            raise ValueError("Age translation is disabled for this kernel; source responses require infall-time conditioning")
        if not include_initial and edges is None:
            raise ValueError("At least an initial population or source intervals are required")
        rows = []
        for time in times:
            blocks = [self.at(time)] if include_initial else []
            if edges is not None:
                for left, right in zip(edges[:-1], edges[1:]):
                    if time <= left:
                        block = sparse.csr_matrix((self.layout.size, self.n_initial))
                    else:
                        block = self.integral(max(0., time - right), time - left)
                    blocks.append(block)
            rows.append(sparse.hstack(blocks, format="csr"))
        matrix = sparse.vstack(rows, format="csr")
        return PopulationOperator(matrix, times, self.layout, self.initial_mass, edges,
                                  bool(include_initial), self.metadata)

    def compile_cohorts(self, output_times, birth_times):
        """Compile instantaneous initial/accretion cohorts at arbitrary times."""
        times = np.asarray(output_times, dtype=float)
        births = np.asarray(birth_times, dtype=float)
        if times.ndim != 1 or not times.size or np.any(~np.isfinite(times)) or np.any(times < 0) or np.any(np.diff(times) <= 0):
            raise ValueError("Output times must be finite, nonnegative and strictly increasing")
        if births.ndim != 1 or not births.size or np.any(~np.isfinite(births)) or np.any(births < 0):
            raise ValueError("Birth times must be a finite nonnegative vector")
        if np.any(births != 0) and self.metadata.get("age_translation_valid") is False:
            raise ValueError("Age translation is disabled for this kernel; later cohorts require infall-time conditioning")
        rows = []
        for time in times:
            blocks = [self.at(time-birth) if time >= birth else
                      sparse.csr_matrix((self.layout.size, self.n_initial)) for birth in births]
            rows.append(sparse.hstack(blocks, format="csr"))
        return CohortOperator(sparse.vstack(rows, format="csr"), times, births,
                              self.layout, self.initial_mass, self.metadata)

    def save(self, path):
        """Portable NPZ format containing CSR arrays and JSON, with no pickle."""
        stacked = sparse.vstack(self.matrices, format="csr")
        meta = {"schema_version": 1, "layout": self.layout.to_dict(), "metadata": self.metadata}
        with Path(path).open("wb") as f:
            np.savez_compressed(f, ages=self.ages, initial_mass=self.initial_mass,
                                data=stacked.data, indices=stacked.indices, indptr=stacked.indptr,
                                shape=np.array(stacked.shape), metadata=np.array(json.dumps(meta)))

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as f:
            meta = json.loads(str(f["metadata"]))
            if meta["schema_version"] != 1:
                raise ValueError("Unsupported response-kernel schema")
            layout = PopulationLayout.from_dict(meta["layout"])
            matrix = sparse.csr_matrix((f["data"], f["indices"], f["indptr"]), shape=tuple(f["shape"]))
            frames = [matrix[i*layout.size:(i+1)*layout.size] for i in range(len(f["ages"]))]
            return cls(f["ages"], frames, layout, f["initial_mass"], meta["metadata"])


@dataclass
class PopulationResult:
    values: np.ndarray
    output_times: np.ndarray
    layout: PopulationLayout
    expected_number: np.ndarray
    expected_mass: np.ndarray

    def outcome(self, name):
        return self.values[..., self.layout.outcome_slice.start + OUTCOMES.index(name)]

    def mass(self, name):
        return self.values[..., self.layout.mass_slice.start + MASS_COMPONENTS.index(name)]

    def release_counts(self):
        return self.values[..., self.layout.release_count_slice]

    def released_mass(self):
        return self.values[..., self.layout.release_mass_slice]

    def moment(self, name, by_depth=False):
        """Return an unconditional moment, summed over depth by default."""
        values = self.values[..., self.layout.moment_slice(name)]
        return values if by_depth else values.sum(axis=-1)

    def histogram(self, name, mass_weighted=False):
        values = self.values[..., self.layout.histogram_slice(name, mass_weighted)]
        return values.reshape((*values.shape[:-1], *self.layout.histogram_shape(name)))

    def event_increments(self, name):
        """Counts absorbed between successive requested epochs.

        The first entry is the cumulative count through the first output.
        """
        cumulative = self.outcome(name)
        if name == "surviving":
            raise ValueError("Surviving counts are a stock, not cumulative event counts")
        return np.diff(cumulative, axis=-1, prepend=np.zeros_like(cumulative[..., :1]))

    def diagnostics(self):
        number = self.values[..., self.layout.outcome_slice].sum(axis=-1)
        mass = self.values[..., self.layout.mass_slice].sum(axis=-1)
        nr = number - self.expected_number
        mr = mass - self.expected_mass
        return {
            "max_number_absolute_residual": float(np.max(np.abs(nr))),
            "max_number_relative_residual": float(np.max(np.abs(nr)/np.maximum(self.expected_number, 1.))),
            "max_mass_absolute_residual": float(np.max(np.abs(mr))),
            "max_mass_relative_residual": float(np.max(np.abs(mr)/np.maximum(self.expected_mass, 1.))),
            "minimum_output": float(np.min(self.values)),
        }


def _coherent_weight_groups(metadata, n_initial):
    """Cache the column groups whose calibrated occupancy must be preserved."""
    if metadata.get("group_weight_policy") != "coherent":
        return ()
    cells = metadata.get("cells")
    if not isinstance(cells, (list, tuple)) or len(cells) != n_initial:
        raise ValueError("A coherent group policy requires metadata for every initial cell")
    groups = {}
    for index, cell in enumerate(cells):
        if not isinstance(cell, Mapping):
            raise ValueError("Coherent group cell metadata must be mappings")
        if not cell.get("group_conditioned", False):
            continue
        group = cell.get("group_id")
        if group is None:
            raise ValueError("A group-conditioned cell requires a group_id")
        try:
            groups.setdefault(group, []).append(index)
        except TypeError as error:
            raise ValueError("Coherent group_id values must be hashable") from error
    return tuple((group, np.asarray(indices, dtype=int))
                 for group, indices in groups.items() if len(indices) > 1)


def _validate_group_weights(weights, groups, name):
    """Compare each batch/source/cohort separately, allowing relative roundoff."""
    for group, indices in groups:
        reference = weights[..., indices[0], None]
        if not np.allclose(weights[..., indices], reference, rtol=2e-12, atol=0):
            raise ValueError(f"{name} must assign equal weights to all cells in coherent group {group!r}")


class PopulationOperator:
    def __init__(self, matrix, output_times, layout, initial_mass, source_edges,
                 include_initial, metadata=None):
        self.matrix = matrix.tocsr()
        self.output_times = np.asarray(output_times)
        self.layout = layout
        self.initial_mass = np.asarray(initial_mass)
        self.source_edges = source_edges
        self.include_initial = include_initial
        self.metadata = dict(metadata or {})
        self._weight_groups = _coherent_weight_groups(self.metadata, self.initial_mass.size)

    def apply(self, initial_weights=None, source_rates=None):
        n = self.initial_mass.size
        c = 0 if self.source_edges is None else len(self.source_edges)-1
        wi = np.zeros(n) if initial_weights is None else np.asarray(initial_weights, dtype=float)
        if wi.shape[-1:] != (n,):
            raise ValueError("initial_weights must end in initial_cell")
        if not self.include_initial and np.any(wi != 0):
            raise ValueError("This operator contains source-only inputs")
        ws = np.zeros((c,n)) if source_rates is None else np.asarray(source_rates, dtype=float)
        if ws.shape[-2:] != (c,n):
            raise ValueError("source_rates must end in (source_interval, initial_cell)")
        if any(np.any(~np.isfinite(w)) or np.any(w < 0) for w in (wi, ws)):
            raise ValueError("Population weights and source rates must be finite and nonnegative")
        _validate_group_weights(wi, self._weight_groups, "initial_weights")
        _validate_group_weights(ws, self._weight_groups, "source_rates")
        batch = np.broadcast_shapes(wi.shape[:-1], ws.shape[:-2])
        wi = np.broadcast_to(wi, (*batch,n))
        ws = np.broadcast_to(ws, (*batch,c,n))
        blocks = [wi[...,None,:]] if self.include_initial else []
        if c:
            blocks.append(ws)
        inputs = np.concatenate(blocks, axis=-2).reshape(*batch,-1)
        flat = inputs.reshape(-1, inputs.shape[-1])
        result = (self.matrix @ flat.T).T
        values = result.reshape(*batch,len(self.output_times),self.layout.size)
        expected_number = np.broadcast_to((wi.sum(-1) if self.include_initial else np.zeros(batch))[...,None],
                                          (*batch,len(self.output_times))).copy()
        expected_mass = np.broadcast_to(((wi*self.initial_mass).sum(-1) if self.include_initial else np.zeros(batch))[...,None],
                                        (*batch,len(self.output_times))).copy()
        if c:
            widths = np.maximum(0., np.minimum(self.output_times[:,None], self.source_edges[1:]) -
                                self.source_edges[:-1])
            expected_number += np.einsum("tc,...c->...t", widths, ws.sum(-1))
            expected_mass += np.einsum("tc,...c->...t", widths, (ws*self.initial_mass).sum(-1))
        return PopulationResult(values, self.output_times, self.layout, expected_number, expected_mass)


class CohortOperator:
    def __init__(self, matrix, output_times, birth_times, layout, initial_mass, metadata=None):
        self.matrix = matrix.tocsr()
        self.output_times = output_times
        self.birth_times = birth_times
        self.layout = layout
        self.initial_mass = initial_mass
        self.metadata = dict(metadata or {})
        self._weight_groups = _coherent_weight_groups(self.metadata, len(self.initial_mass))

    def apply(self, cohort_weights):
        weights = np.asarray(cohort_weights, dtype=float)
        shape = (len(self.birth_times), len(self.initial_mass))
        if weights.shape[-2:] != shape or np.any(~np.isfinite(weights)) or np.any(weights < 0):
            raise ValueError("cohort_weights must be nonnegative (..., birth, initial_cell)")
        _validate_group_weights(weights, self._weight_groups, "cohort_weights")
        batch = weights.shape[:-2]
        flat = weights.reshape(-1, int(np.prod(shape)))
        values = (self.matrix @ flat.T).T.reshape(*batch, len(self.output_times), self.layout.size)
        present = (self.output_times[:,None] >= self.birth_times[None,:]).astype(float)
        number = np.einsum("tc,...c->...t", present, weights.sum(-1))
        mass = np.einsum("tc,...c->...t", present, (weights*self.initial_mass).sum(-1))
        return PopulationResult(values, self.output_times, self.layout, number, mass)

