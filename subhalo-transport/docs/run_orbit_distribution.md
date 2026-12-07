# Run the independent orbital distribution model

The entry point `benchmarks/run_orbit_distribution.py` generates a cosmological
EPS infall source, applies independent orbital responses, and exports the
population distributions and their reusable sparse operator. Its runtime uses
this package, NumPy and SciPy. SASHIMI and Galacticus serve only as optional
comparison programs elsewhere in the repository.

## Reuse a completed bank

From the repository root:

```bash
python benchmarks/run_orbit_distribution.py \
  --bank results/orbit_sashimi/banks/refined \
  --output results/standalone_orbits
```

The bank argument accepts either a directory containing `bank.json` or the
file itself. The source inherits the loaded bank's host mass, cosmology and
observation redshift. Explicit user overrides of these settings or physical
parameters must agree with the bank. Source resolution and histogram bins
remain configurable.

## Build a bank and run

```bash
python benchmarks/run_orbit_distribution.py \
  --config examples/orbit_distribution.json \
  --output results/standalone_orbits_new \
  --workers 6
```

When `--bank` is omitted, the script builds or resumes
`OUTPUT/response_bank`. The documented default is a coarse response grid:

| Coordinate | Nodes |
|---|---|
| Infall redshift | 0.2, 0.5, 1, 2, 3, 4 |
| Initial virial concentration | 2.3, 5, 10, 20, 45 |
| Initial virial mass ratio to host | 0, 0.001, 0.01, 0.15 |
| Orbital circularity | Three positive quadrature nodes |

This gives 360 representative orbital responses. The grid provides a
starting configuration; response refinement and held-out checks assess its
accuracy for a chosen physical model. The selected circularity distribution
is Beta(2,2), the entry speed is the host virial circular speed, and the radial
component points inward. The host potential grows along its prescribed
cosmological history.

Physical defaults include dynamical friction, tidal stripping, shell-based
tidal heating, central-merger removal, and density/resolution removal. The
full resolved settings are saved in `run_metadata.json`. The `build` section
of the example controls newly generated banks; an existing bank carries its
own response grid and integration settings.

## Response interpolation and physical profile coordinates

The default `--interpolation mixture` retains a positive mixture of corner
responses. An optional `--interpolation transport` takes a log-coordinate
barycenter separately for each source cell, orbital circularity and terminal
state. The same option is available as top-level JSON
`"interpolation": "mixture"` or `"interpolation": "transport"`.

Both modes start from `profile_homology` structural coordinates: each corner
profile retains its enclosed peak-mass fraction
\[
F_{\rm peak}=\frac{V_{\max}^2r_{\max}}{Gm}.
\]
The projector scales its mass and radius to the source cell and derives
\(V_{\max}\) from the preserved fraction. This maintains the finite-profile
bound \(0<F_{\rm peak}\leq1\) across concentration nodes.
The selected method, coordinate convention, component counts and maximum
peak-mass fraction are recorded in `run_metadata.json`.

Transport reduces the width introduced by corner mixing under an assumption
of smooth response variation within each terminal-state group. It preserves
expected terminal counts and changes linear moments such as total retained
mass through geometric averaging. Orbital phase changes and event boundaries
can challenge that smoothness assumption. Held-out independent responses
provide the validation criterion for choosing an interpolation method.
Mixture remains the default.

For the supplied cosmological comparison, held-out direct orbits favor
`transport` for the spatially marginalized internal distributions; the
comparison benchmark selects it explicitly. The mass/redshift-grid checks
and the reduced-source audit are saved under `results/orbit_sashimi`.
Spatial radii have larger interpolation errors because orbital phase varies
rapidly with accretion epoch. Treat inside-Rvir counts as provisional until
that phase dependence is better resolved.

For example:

```bash
python benchmarks/run_orbit_distribution.py \
  --bank results/orbit_sashimi/banks/refined \
  --interpolation transport \
  --output results/standalone_orbits_transport
```

## Source and histogram settings

The default source spans \(0.2\leq z_a\leq4\), with spacing 0.1, and
\(10^6\leq m_{200,a}/M_\odot\leq10^{10}\), with 128 logarithmic mass
nodes. Three Hermite nodes describe a log10 concentration scatter of 0.128.
The infall EPS integral uses 40 Hermite nodes for its host-history integral.

Source arrays contain initial profiles and expected number weights.
Concentration and initial mass ratio must lie within the selected bank's
support. A different source mass range, cosmology, or concentration
quadrature may call for a broader bank.

The `bins` values are triples
`[minimum_log10, maximum_log10, width_dex]`:

| Setting | Physical quantity | Default width |
|---|---|---:|
| `log10_mass` | Final bound mass in \(M_\odot\) | 0.2 dex |
| `log10_vmax` | Maximum circular speed in km/s | 0.12 dex |
| `log10_rmax` | Radius of maximum circular speed in kpc | 0.15 dex |
| `log10_radius` | Host-centric radius in kpc | 0.1 dex |

Counts retain explicit underflow and overflow bins. Differential densities
refer to interior bins. Every bin is left-closed and right-open; a value
exactly at the final edge enters overflow.

A quick projection on a completed bank can use a smaller source grid:

```bash
python benchmarks/run_orbit_distribution.py \
  --bank results/orbit_sashimi/banks/full \
  --output results/standalone_orbits_small \
  --n-mass 16 --dz 0.2
```

## Output files

| File | Content |
|---|---|
| `source.npz` | Initial mass, infall epoch, concentration, NFW profile and expected number weights |
| `components.npz` | Positive response components, source/bank indices, terminal state, final structure and radius |
| `observable_operator.npz` | SciPy CSR matrix mapping source counts to terminal ledgers and distributions |
| `operator_metadata.json` | Matrix row slices, column convention, outcome order and validity conditions |
| `distributions.npz` | SHMF, cumulative counts, \(V_{\max}\)–\(r_{\max}\), radial and mass–radius distributions |
| `run_metadata.json` | Full input/physics provenance, expected counts, retained mass, conservation checks and timings |

The terminal outcome order is surviving, merged, disrupted, unresolved.
The primary distributions sum all surviving post-infall components.
Spatial marginalization gives the SHMF and \(V_{\max}\)–\(r_{\max}\) map;
the radial and mass–radius arrays retain the spatial information.
Orientation is isotropic in the spherical host.

The metadata separately reports counts inside and outside the host virial
radius at the observation epoch. That aperture selection is distinct from
the primary all-radius marginal.

The exported circular-speed peaks are measured from the evolved finite
independent profile. Population counts are deterministic expected numbers;
response components are quadrature contributions.

## Reweight the source without new orbital calculations

For fixed source coordinates, host, physical response, orbital prior and
histogram bins, a new nonnegative source-weight vector needs one sparse
matrix multiplication:

```python
import json
import numpy as np
from scipy import sparse

directory = "results/standalone_orbits"
source = np.load(f"{directory}/source.npz")
operator = sparse.load_npz(f"{directory}/observable_operator.npz")
metadata = json.load(open(f"{directory}/operator_metadata.json"))

new_weight = source["weight"].copy()  # replace by another nonnegative count measure
result = operator @ new_weight
left, right = metadata["slices"]["mass"]
mass_counts_with_tails = result[left:right]
```

The matrix-application timing describes replacement of source weights on
these fixed source coordinates and responses. A new source grid calls for
projection and operator compilation, using the same bank when its support
and physics remain appropriate. Changing the host, cosmology, orbital
prior or physical response parameters calls for a compatible response bank
and its new operator. Bank construction, source generation, projection,
optional transport interpolation, operator compilation and one application
have separate timing entries in the saved metadata.

Run `python benchmarks/run_orbit_distribution.py --help` for the command
options.
