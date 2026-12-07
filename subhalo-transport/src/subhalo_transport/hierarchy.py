"""Interpolation of explicitly supplied halo-ancestor response tables.

This utility does not generate a hierarchy or calibrate a physical table. It
implements the interpolation convention of SASHIMI-C 7a42a167: linear simplices
in (log10 mass, redshift), applied to log10 tabulated outputs. Values outside
the table's convex hull, and nonfinite interpolated log values, become zero.
That boundary rule is a declared numerical convention, not physical evidence
that a halo outside the table contains no substructure.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay


class AncestorTable:
    """An independently supplied mass/redshift table with positive fields.

    A two-dimensional field has shape (redshift, mass). Its mass grid may be
    a common one-dimensional axis or a two-dimensional array whose endpoints
    vary with redshift. Paired one-dimensional scattered samples are also
    accepted. Masses are in Msun; all returned field units equal their inputs.

    log_floors are *added* before taking the logarithm, matching the upstream
    1e-30 addition to Bsh. Other fields retain exact zeros and use log(0)=-inf.
    """
    def __init__(self, mass_msun, redshift, fields, *, log_floors=None, metadata=None):
        if not fields:
            raise ValueError("At least one ancestor-table field is required")
        values = {name: np.asarray(value, dtype=float) for name, value in fields.items()}
        shape = next(iter(values.values())).shape
        if len(shape) not in (1, 2) or not shape or any(value.shape != shape for value in values.values()):
            raise ValueError("Ancestor fields must share a one- or two-dimensional shape")
        mass, z = np.asarray(mass_msun, dtype=float), np.asarray(redshift, dtype=float)
        if len(shape) == 2:
            if mass.ndim == 1:
                if mass.size != shape[1]:
                    raise ValueError("The mass axis must match the field columns")
                mass = np.broadcast_to(mass[None, :], shape)
            if z.ndim == 1:
                if z.size != shape[0]:
                    raise ValueError("The redshift axis must match the field rows")
                z = np.broadcast_to(z[:, None], shape)
        if mass.shape != shape or z.shape != shape:
            raise ValueError("Mass/redshift coordinates must match the ancestor fields")
        if np.any(~np.isfinite(mass)) or np.any(mass <= 0) or np.any(~np.isfinite(z)) or np.any(z < 0):
            raise ValueError("Ancestor coordinates require positive finite mass and nonnegative finite redshift")
        if any(np.any(~np.isfinite(value)) or np.any(value < 0) for value in values.values()):
            raise ValueError("Ancestor fields must be finite and nonnegative")
        points = np.column_stack((np.log10(mass.ravel()), z.ravel()))
        if len(np.unique(points, axis=0)) != len(points):
            raise ValueError("Ancestor-table coordinates must be distinct")
        self.triangulation = Delaunay(points)
        self.field_names = tuple(values)
        self.metadata = dict(metadata or {})
        self.metadata.update(interpolation="linear log10 field on (log10 Msun, redshift) simplices",
                             exterior="zero outside convex hull or for nonfinite interpolated logarithms")
        self.interpolators = {}
        self.log_floors = dict(log_floors or {})
        for name, value in values.items():
            floor = float(self.log_floors.get(name, 0.))
            if not np.isfinite(floor) or floor < 0:
                raise ValueError("Logarithmic floors must be finite and nonnegative")
            with np.errstate(divide="ignore"):
                logs = np.log10(value.ravel()+floor)
            self.interpolators[name] = LinearNDInterpolator(self.triangulation, logs, fill_value=-np.inf)

    def evaluate(self, mass_msun, redshift, *, return_outside=False):
        """Interpolate each field, optionally returning the exterior mask."""
        mass, z = np.broadcast_arrays(np.asarray(mass_msun, dtype=float), np.asarray(redshift, dtype=float))
        if np.any(~np.isfinite(mass)) or np.any(mass <= 0) or np.any(~np.isfinite(z)) or np.any(z < 0):
            raise ValueError("Queries require positive finite mass and nonnegative finite redshift")
        points = np.column_stack((np.log10(mass.ravel()), z.ravel()))
        result = {}
        for name, interpolator in self.interpolators.items():
            logs = interpolator(points)
            values = np.zeros(logs.shape)
            finite = np.isfinite(logs)
            values[finite] = np.power(10., logs[finite])
            result[name] = values.reshape(mass.shape)
        if return_outside:
            outside = (self.triangulation.find_simplex(points) < 0).reshape(mass.shape)
            return result, outside
        return result

    @classmethod
    def from_directory(cls, directory, *, level=0, f_cusp=1., stripped_survival=1., prompt_cusps=True):
        """Read the native text-table format as a versioned external input.

        The level is the ancestor table's iteration index; evaluating an n=1
        host requires level=0. Prompt-table filenames follow the native
        one-decimal parameter convention. Physics provenance must accompany
        the tables; filenames alone do not encode their numerical resolution.
        """
        directory = Path(directory)
        if int(level) != level or level < 0:
            raise ValueError("Ancestor-table level must be a nonnegative integer")
        suffix = f"{int(level)}_{f_cusp:.1f}_{stripped_survival:.1f}" if prompt_cusps else str(int(level))
        names = {"subhalo_mass_fraction": "fsh.txt", "subhalo_boost": f"Bsh_{suffix}.txt"}
        if prompt_cusps:
            names.update(cusp_dressed_count=f"Ncusp_dressed_{suffix}.txt",
                         cusp_naked_count=f"Ncusp_naked_{suffix}.txt")
        paths = {"mass": directory/"ma.txt", "redshift": directory/"za.txt",
                 **{name: directory/filename for name, filename in names.items()}}
        loaded = {name: np.loadtxt(path) for name, path in paths.items()}
        metadata = {"level": int(level), "directory": str(directory),
                    "file_sha256": {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in paths.items()},
                    "f_cusp": float(f_cusp), "stripped_survival": float(stripped_survival)}
        return cls(loaded["mass"], loaded["redshift"],
                   {name: loaded[name] for name in names},
                   log_floors={"subhalo_boost": 1e-30}, metadata=metadata)
