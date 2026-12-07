# Spatial subhalo transport

`subhalo-transport` 0.5.0 follows accreted subhaloes in a growing spherical NFW
host. It combines an extended Press–Schechter infall population with orbital
responses computed at fixed infall redshift, concentration, mass ratio and
circularity. Each surviving response carries a host-centric radius, bound mass,
`Vmax` and `rmax`. Population weights give expected counts per host.

## Run the archived spatial calculation

From the root of the family repository, using Python 3.10 or later and an active
virtual environment, run

```bash
cd subhalo-transport
python -m pip install -e .
python benchmarks/run_orbit_distribution.py \
  --bank results/orbit_sashimi/banks/refined \
  --interpolation transport --output runs/spatial
```

This uses 1,260 precomputed responses for a host with
`M200(z=0) = 1e12 Msun`. The example has 14,976 infall cells and yields
10,752.859 surviving subhaloes in expectation across all radii.
It runs with NumPy and SciPy.

| Output in `runs/spatial/` | Contents |
| --- | --- |
| `components.npz` | Orbital response components with `radius_kpc`, source weights and final structure |
| `distributions.npz` | Radial counts, joint mass–radius counts, the subhalo mass function and the joint `Vmax`–`rmax` distribution |
| `source.npz`, `observable_operator.npz` | Infall cells and a sparse matrix for reweighting the fixed cells with the same halo, response and bins |
| `operator_metadata.json`, `run_metadata.json` | Output conventions, host parameters, survival and merger counts, conservation checks and timings |

The cosmological population calculation averages over orientation. For
Cartesian positions and velocities along individual representative orbits,
integrate the initial conditions in the separate orbit example. The samples
are written to `runs/tracks/orbital_tracks.json`.

```bash
python -m subhalo_transport orbital examples/independent_orbital.json \
  --output runs/tracks
```

To compute new responses for a different host or tidal model, edit a copy of
`examples/orbit_distribution.json` and pass it to the runner. This example
builds a 360-node grid. Subsequent runs can load its `response_bank/bank.json`.

```bash
python benchmarks/run_orbit_distribution.py --config examples/orbit_distribution.json \
  --workers 6 --output runs/new_model
```

## Tests and SASHIMI-C comparison

```bash
python -m pip install -e '.[comparison,test]'
python -m pytest -q
python benchmarks/orbit_sashimi_reference.py \
  --config results/orbit_sashimi/reference/refined/config.json \
  --common-z-min 0.2 --output runs/reference
python benchmarks/compare_orbit_sashimi.py \
  --bank results/orbit_sashimi/banks/refined/bank.json \
  --no-heating-bank results/orbit_sashimi/banks/refined_no_heating/bank.json \
  --reference runs/reference --interpolation transport --output runs/comparison
```

The comparison uses two native SASHIMI-C source files pinned to commit
`7a42a167fdbb91ad92a32285ce6de97280f34fc5`. The bridge checks their hashes.
The upstream attribution is in the [MIT license](external/sashimi-c-reference/LICENSE).

The archived comparison integrates over all radii. On a separate weighted
validation sample of 24 infall states, direct orbit integration placed 64.1%
of surviving subhaloes inside the host virial radius. Transport interpolation
gave 89.6% on the same sample. The radial bins and aperture counts are sensitive
to how the response grid resolves orbital phase. See the
[direct integration results](results/orbit_sashimi/validation/direct_audit_summary.json).

## Source and numerical records

The package source, tests and four response banks come from
`subhalo_transport_orbit_sashimi_0.5.0.zip` (SHA-256
`cbabd45cae5be4d82b5c50826f6f4f4e972076b6b1ff756f3b7588eec04d29f0`).
The reference configurations and benchmark summaries are in
`results/orbit_sashimi/`. The commands above regenerate the native catalogue
and the population outputs.

- [Distribution settings, units, binning and source reweighting](docs/run_orbit_distribution.md)
- [SASHIMI-C comparison report (Japanese)](REPORT_ORBIT_SASHIMI_JA.md)
- [Mass and circular-speed conventions](docs/orbit_sashimi_conventions.md)
- [Spatial marginalization (Japanese)](docs/orbit_sashimi_marginalization.md)
