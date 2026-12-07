"""Analytic flow for the Galacticus vanDenBosch mass-loss family.

u=ln(m/m_ref), exposure E=int (m_ref/M_parent(t))**zeta / tau(t) dt.
du/dE=-exp(zeta*u). The model uses the parent's BASIC mass, in agreement
with the independently pinned Galacticus source; cosmology is supplied by
the caller when computing exposure. This module does not implement the
Galacticus orbital/tidal-heating model.
"""
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import PchipInterpolator


@dataclass(frozen=True)
class PowerLawMassMap:
    zeta: float
    exposure: float
    reference_mass: float = 1.

    def __post_init__(self):
        if not np.isfinite(self.zeta) or self.zeta < 0:
            raise ValueError("zeta must be finite and nonnegative")
        if not np.isfinite(self.exposure) or self.exposure < 0:
            raise ValueError("exposure must be finite and nonnegative")
        if not np.isfinite(self.reference_mass) or self.reference_mass <= 0:
            raise ValueError("reference_mass must be finite and positive")

    def forward_log_mass(self, u0):
        u0 = np.asarray(u0, dtype=float)
        if self.zeta == 0:
            return u0-self.exposure
        return u0-np.log1p(self.zeta*self.exposure*np.exp(self.zeta*u0))/self.zeta

    def forward_mass(self, m0):
        m0 = np.asarray(m0, dtype=float)
        if np.any(m0 <= 0):
            raise ValueError("initial masses must be positive")
        return self.reference_mass*np.exp(self.forward_log_mass(np.log(m0/self.reference_mass)))

    def inverse_log_mass(self, u):
        """Return initial log mass, log-density Jacobian, and valid support."""
        u = np.asarray(u, dtype=float)
        if self.zeta == 0:
            return u+self.exposure, np.ones_like(u), np.ones_like(u, dtype=bool)
        loss = self.zeta*self.exposure*np.exp(self.zeta*u)
        valid = loss < 1
        safe_loss = np.where(valid, loss, 0.)
        u0 = np.where(valid, u-np.log1p(-safe_loss)/self.zeta, np.nan)
        jacobian = np.where(valid, 1/(1-safe_loss), 0.)
        return u0, jacobian, valid

    def apply_density(self, u, initial_density):
        """Push forward sampled dN/du using a monotone cubic reconstruction.

        This is a nonperiodic interpolation method. Values outside the input
        grid are zero. Grid convergence and number conservation are measured
        rather than forced by normalization. Analytic PDFs can instead use
        inverse_log_mass directly and avoid interpolation error.
        """
        u = np.asarray(u, dtype=float)
        initial_density = np.asarray(initial_density, dtype=float)
        if initial_density.shape[-1] != len(u):
            raise ValueError("density and grid lengths must match")
        u0, jacobian, valid = self.inverse_log_mass(u)
        safe_u0 = np.where(valid, u0, u[0])
        interp = PchipInterpolator(u, initial_density, axis=-1, extrapolate=False)
        values = np.nan_to_num(interp(safe_u0), nan=0.)
        return values*jacobian


class EmpiricalMassCDF:
    """Initial population CDF, reusable without evolving its individual points.

    This representation gives exact histogram counts for a monotone mass map:
    pull back each OUTPUT BIN EDGE and query the INITIAL CDF. Application
    scales with output-bin count, rather than initial population size.
    All logarithms use the reference mass chosen by the caller.
    """

    def __init__(self, initial_log_mass, weights=None):
        initial_log_mass = np.asarray(initial_log_mass, dtype=float)
        if initial_log_mass.ndim != 1 or not np.all(np.isfinite(initial_log_mass)):
            raise ValueError("initial log masses must be a finite one-dimensional array")
        if weights is None:
            weights = np.ones_like(initial_log_mass)
        weights = np.asarray(weights, dtype=float)
        if weights.shape != initial_log_mass.shape or not np.all(np.isfinite(weights)) or np.any(weights < 0):
            raise ValueError("weights must be finite, nonnegative, and match the masses")
        order = np.argsort(initial_log_mass)
        self.u = initial_log_mass[order]
        self.cumulative = np.r_[0., np.cumsum(weights[order])]

    def cdf(self, u):
        return self.cumulative[np.searchsorted(self.u, u, side="right")]

    def bin_counts(self, output_edges, mapping):
        """Counts in (edge_i, edge_{i+1}], as differences of the CDF.

        For continuous input distributions the interval-endpoint convention
        is immaterial. Exact atoms on edges follow the explicitly stated
        right-closed convention. All atoms above the finite reachable mass
        ceiling are included in the CDF at those upper edges.
        """
        output_edges = np.asarray(output_edges, dtype=float)
        if output_edges.ndim != 1 or np.any(np.diff(output_edges) <= 0):
            raise ValueError("output edges must be a strictly increasing vector")
        u0, _, valid = mapping.inverse_log_mass(output_edges)
        initial_edges = np.where(valid, u0, np.inf)
        return np.diff(self.cdf(initial_edges))

    def bin_counts_many(self, output_edges, zeta, exposures):
        """Vectorized output-epoch version, sharing the same zeta and bins.

        Output shape is (number_of_exposures, number_of_bins). The source CDF
        and mass-dependent edge factors are shared across all output epochs.
        """
        edges = np.asarray(output_edges, dtype=float)
        exposure = np.asarray(exposures, dtype=float)
        if edges.ndim != 1 or len(edges)<2 or np.any(np.diff(edges)<=0):
            raise ValueError("output edges must be a strictly increasing vector")
        if exposure.ndim != 1 or not np.all(np.isfinite(exposure)) or np.any(exposure<0):
            raise ValueError("exposures must be a finite nonnegative vector")
        if not np.isfinite(zeta) or zeta<0:
            raise ValueError("zeta must be finite and nonnegative")
        if zeta == 0:
            initial_edges = edges[None,:]+exposure[:,None]
        else:
            loss = zeta*exposure[:,None]*np.exp(zeta*edges)[None,:]
            valid = loss<1
            safe_loss = np.where(valid,loss,0.)
            initial_edges = np.where(valid,edges[None,:]-np.log1p(-safe_loss)/zeta,np.inf)
        return np.diff(self.cdf(initial_edges),axis=-1)

