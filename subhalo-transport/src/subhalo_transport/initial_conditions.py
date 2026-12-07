"""Positive interpolation and mass-function quadrature on conditional mass grids.

Each family fixes the other initial conditions (density profile, orbit,
environment and global physics). Linear interpolation in PHYSICAL initial mass
preserves both total number and total injected mass. It never extrapolates
outside the calibrated mass interval of a family.
"""
from __future__ import annotations

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse


class ConditionalMassGrid:
    def __init__(self, initial_mass, families):
        self.initial_mass = np.asarray(initial_mass, dtype=float)
        self.families = np.asarray(families, dtype=str)
        if self.initial_mass.ndim != 1 or self.families.shape != self.initial_mass.shape or not self.initial_mass.size:
            raise ValueError("One mass and family label are required per response cell")
        if np.any(~np.isfinite(self.initial_mass)) or np.any(self.initial_mass <= 0):
            raise ValueError("Initial masses must be positive and finite")
        self.groups = {}
        for family in dict.fromkeys(self.families):
            cells = np.flatnonzero(self.families == family)
            cells = cells[np.argsort(self.initial_mass[cells])]
            if np.any(np.diff(self.initial_mass[cells]) <= 0):
                raise ValueError(f"Mass knots must be distinct within family {family}")
            self.groups[str(family)] = cells

    def projection(self, masses, families):
        """Return a CSR map from requested initial masses to native knot weights.

        The two nonzero coefficients of an interior query sum to one and have
        mass-weighted sum equal to the requested physical mass.
        """
        masses = np.asarray(masses, dtype=float)
        families = np.asarray(families, dtype=str)
        if masses.ndim != 1 or families.shape != masses.shape or np.any(~np.isfinite(masses)) or np.any(masses <= 0):
            raise ValueError("Query masses and family labels must be equally sized finite vectors")
        rows, cols, values = [], [], []
        for j, (mass, family) in enumerate(zip(masses, families)):
            if family not in self.groups:
                raise ValueError(f"Unknown conditional family {family!r}")
            cells = self.groups[str(family)]
            knots = self.initial_mass[cells]
            if mass < knots[0] or mass > knots[-1]:
                raise ValueError(f"Mass {mass} outside family {family} range [{knots[0]}, {knots[-1]}]")
            i = int(np.searchsorted(knots, mass, side="left"))
            if i < len(knots) and knots[i] == mass:
                rows.append(int(cells[i])); cols.append(j); values.append(1.)
                continue
            upper = (mass-knots[i-1])/(knots[i]-knots[i-1])
            rows.extend([int(cells[i-1]), int(cells[i])])
            cols.extend([j,j]); values.extend([1-upper, upper])
        return sparse.csr_matrix((values,(rows,cols)),shape=(len(self.initial_mass),len(masses)))

    def project(self, masses, families, weights=None):
        """Project expected numbers, accepting a batch of input measures."""
        projection = self.projection(masses, families)
        weights = np.ones(len(masses)) if weights is None else np.asarray(weights,dtype=float)
        if weights.shape[-1:] != (len(masses),) or np.any(~np.isfinite(weights)) or np.any(weights < 0):
            raise ValueError("Weights must be finite and nonnegative and end in query_cell")
        return (projection @ weights.reshape(-1,len(masses)).T).T.reshape(
            *weights.shape[:-1],len(self.initial_mass))

    def integrate_log_density(self, family, density, lower=None, upper=None, quadrature_order=8):
        """Integrate dN/dln(m) with positive Gauss-Legendre quadrature.

        The density callback receives physical masses and returns density per
        natural-log mass. This quadrature discretization is separate from
        response interpolation; increasing the quadrature order alone cannot
        resolve a coarse physical response grid.
        """
        if family not in self.groups:
            raise ValueError(f"Unknown conditional family {family!r}")
        cells = self.groups[family]
        knots = self.initial_mass[cells]
        lower = knots[0] if lower is None else float(lower)
        upper = knots[-1] if upper is None else float(upper)
        if not np.isfinite(lower+upper) or lower < knots[0] or upper > knots[-1] or lower >= upper:
            raise ValueError("Integration support must lie within a nonempty calibrated mass interval")
        if int(quadrature_order) != quadrature_order or quadrature_order < 1:
            raise ValueError("quadrature_order must be a positive integer")
        nodes, weights = leggauss(quadrature_order)
        boundaries = np.r_[lower,knots[(knots > lower)&(knots < upper)],upper]
        query, measure = [], []
        for left,right in zip(boundaries[:-1],boundaries[1:]):
            a,b = np.log(left),np.log(right)
            m = np.exp((a+b)/2+(b-a)/2*nodes)
            pdf = np.broadcast_to(np.asarray(density(m),dtype=float),m.shape)
            if np.any(~np.isfinite(pdf)) or np.any(pdf < 0):
                raise ValueError("A population density must be finite and nonnegative")
            query.extend(m)
            measure.extend(weights*(b-a)/2*pdf)
        query = np.asarray(query)
        return self.project(query,np.full(len(query),family),np.asarray(measure))

    def power_law(self, family, slope=-0.9, number=1., lower=None, upper=None, quadrature_order=12):
        """Expected counts for dN/dln(m) proportional to (m/m_ref)**slope."""
        if not np.isfinite(slope) or not np.isfinite(number) or number < 0:
            raise ValueError("Power-law slope must be finite and number nonnegative")
        if family not in self.groups:
            raise ValueError(f"Unknown conditional family {family!r}")
        knots = self.initial_mass[self.groups[family]]
        lo = knots[0] if lower is None else float(lower)
        hi = knots[-1] if upper is None else float(upper)
        if not np.isfinite(lo+hi) or lo <= 0 or hi <= lo:
            raise ValueError("Power-law support must be finite, positive and ordered")
        span = np.log(hi/lo)
        norm = span if slope == 0 else np.expm1(slope*span)/slope
        return self.integrate_log_density(
            family,lambda m:number*np.exp(slope*np.log(m/lo))/norm,
            lower=lo,upper=hi,quadrature_order=quadrature_order)

