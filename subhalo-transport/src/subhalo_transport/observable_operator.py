"""Sparse observable response for repeatedly reweighting a fixed population.

This is a reusable projection of an already evolved distribution. New weights
can change an accretion/source prior; changing the host, stripping law or
internal structure requires a new physical catalogue and a new projection.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix

from .observables import WeightedPopulation


@dataclass
class ObservableOperator:
    matrix: object
    default_weights: np.ndarray
    mass_edges_msun: np.ndarray
    vmax_edges_km_s: np.ndarray
    rmax_edges_kpc: np.ndarray
    sections: dict
    metadata: dict

    @classmethod
    def build(cls, population: WeightedPopulation, mass_edges_msun, vmax_edges_km_s, rmax_edges_kpc,
              *, subhalo_j_msun2_kpc3=None):
        edges = [np.asarray(e, dtype=float) for e in (mass_edges_msun, vmax_edges_km_s, rmax_edges_kpc)]
        for e in edges:
            if e.ndim != 1 or e.size < 2 or np.any(~np.isfinite(e)) or np.any(np.diff(e) <= 0):
                raise ValueError("Observable edges must be finite and strictly increasing")
        survive = population.survival
        potential = survive > 0
        fields = [population.mass_msun, population.vmax_km_s, population.rmax_kpc]
        for value in fields:
            if np.any(~np.isfinite(value[potential])) or np.any(value[potential] < 0):
                raise ValueError("Potentially occupied live cells require finite nonnegative properties")
        safe = [np.where(potential, a, 0.) for a in fields]
        j = np.zeros(population.size) if subhalo_j_msun2_kpc3 is None else np.broadcast_to(np.asarray(subhalo_j_msun2_kpc3, dtype=float), survive.shape)
        if np.any(~np.isfinite(j[potential])) or np.any(j[potential] < 0):
            raise ValueError("Live annihilation luminosities must be finite and nonnegative")
        j = np.where(potential, j, 0.)
        n_mass, n_v, n_r = (len(e)+1 for e in edges)
        sections = {"totals": (0, 3), "mass": (3, 3+n_mass),
                    "joint": (3+n_mass, 3+n_mass+n_v*n_r)}
        cells = np.arange(population.size)
        rows = [np.zeros(population.size, dtype=int), np.ones(population.size, dtype=int),
                np.full(population.size, 2),
                3+np.searchsorted(edges[0], safe[0], side="right"),
                sections["joint"][0]+np.searchsorted(edges[1], safe[1], side="right")*n_r
                    +np.searchsorted(edges[2], safe[2], side="right")]
        data = [survive, survive*safe[0], survive*j, survive, survive]
        matrix = coo_matrix((np.concatenate(data), (np.concatenate(rows), np.tile(cells, len(rows)))),
                            shape=(sections["joint"][1], population.size)).tocsr()
        matrix.eliminate_zeros()
        return cls(matrix, population.weight.copy(), *[e.copy() for e in edges], sections,
                   {"scope": "fixed physical responses and survival; new source weights only",
                    "number_rows": population.size, "nnz": int(matrix.nnz),
                    "annihilation_j_unit": "Msun^2/kpc^3", "histogram_tails": "explicit on every axis"})

    def apply(self, weights=None):
        """Return counts, mass and J for one vector or (cells, scenarios)."""
        w = self.default_weights if weights is None else np.asarray(weights, dtype=float)
        if w.ndim not in (1, 2) or w.shape[0] != self.matrix.shape[1] or np.any(~np.isfinite(w)) or np.any(w < 0):
            raise ValueError("Weights must be nonnegative finite (cells,) or (cells, scenarios)")
        result = self.matrix@w
        first, last = self.sections["mass"]
        mass = result[first:last]
        first, last = self.sections["joint"]
        suffix = () if w.ndim == 1 else (w.shape[1],)
        joint = result[first:last].reshape((len(self.vmax_edges_km_s)+1, len(self.rmax_edges_kpc)+1)+suffix)
        return {"number": result[0], "bound_mass_msun": result[1],
                "subhalo_j_msun2_kpc3": result[2], "mass_counts_with_tails": mass,
                "vmax_rmax_counts_with_tails": joint}
