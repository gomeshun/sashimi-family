# Native SASHIMI-C reference for the orbital population comparison

## Scope and provenance

`benchmarks/orbit_sashimi_reference.py` executes the public catalogue API of the
unmodified SASHIMI-C snapshot in `external/sashimi-c-reference`. It provides
shared accretion inputs and a reference output; the independent orbital solver
retains its own dynamical friction, tidal evolution, structural response and
survival rules. In particular, this comparison applies no fit of the orbital
mass-loss law to the SASHIMI average law.

The reference repository is
[shinichiroando/sashimi-c](https://github.com/shinichiroando/sashimi-c), pinned to
commit `7a42a167fdbb91ad92a32285ce6de97280f34fc5`.
The runner checks these SHA-256 values before and after each call:

| File | SHA-256 |
|---|---|
| `sashimi_c.py` | `5bb81da8f92454b0c3436231b599562cd789ac9594da8e82ad4b45c5edad1cd6` |
| `picard_tidal_stripping.py` | `fd184384e324723edd8ddefbe45174c755f307f647c26c36fd2cd4c70fc7cf70` |

The scientific motivation is the population evolution model in
[Hiroshima, Ando & Ishiyama (2018)](https://arxiv.org/abs/1803.07691).
Their later [2022 study](https://arxiv.org/abs/2206.01358) explicitly explores
changes produced by different tidal-evolution models. This is the appropriate
interpretation of the present comparison: shared source distributions make
differences between the two evolution prescriptions measurable.

## Units, initial conditions and source measure

All exported lengths are kpc, masses are solar masses, densities are
solar masses per cubic kpc, and circular speeds are km/s.
All population weights are expected counts per host.

| Quantity | Native reference convention | Export |
|---|---|---|
| Input host mass | \(M_{200}\) at \(z=0\), unless `M0_at_redshift=True` | Configuration `M0_msun` |
| Infall mass coordinate | \(m_{200,a}\) | `m200_acc_msun` |
| Initial bound mass | Native fit converts \(m_{200,a}\) to \(m_{\rm vir,a}\) | `mvir_acc_msun` |
| Final subhalo mass | Mass within the final truncation radius | `mass_msun` |
| Density profile | NFW initially; native tidal tracks update \(r_s,\rho_s\) | Initial/final `rs_*`, `rhos_*` |
| Concentration | \(c_{\rm vir}=r_{\rm vir}/r_s\); log10 scatter 0.128 | `concentration_acc` |
| Infall redshift | Native grid starts at `redshift + dz` | `z_acc` |
| Array ordering | Redshift, concentration node, accretion mass | Explicit index arrays |
| Source weights | EPS count measure, multiplied by Hermite concentration weights | `weight` |
| Survival | Boolean selection applied to each evolved cell | `survival` |

The standard configuration used here is
\(M_{200,0}=10^{12}M_\odot\), \(z_0=0\),
\(10^6\leq m_{200,a}/M_\odot\leq10^{10}\), and
\(0.2\leq z_a\leq4\) for the comparison source.
It uses `Na_model=3`, `N_hermNa=40`, `N_herm=3`,
`sigmalogc=0.128`, `ct_th=0`, and `profile_change=True`.
The explicit `prompt_cusps=False` selects the ordinary analytic variance model.
Prompt-cusp and boost calculations are outside this benchmark.

The cosmological parameters in the pinned source are
\(\Omega_m=0.315\), \(\Omega_b=0.049\), \(h=0.674\).
The host mass history is `Mzzi(M0,z,0)`. The stripping solver converts that
history to a virial mass at each redshift. Its concentration prescription is
`conc200`, followed by the radius conversion
\(c_{\rm vir}=c_{200}r_{\rm vir}/r_{200}\).
The benchmark exports host grids as well as the complete initial subhalo
structure, so the orbital calculation can use equivalent physical inputs.

Let \(N_a(m_{200},z_a)\) denote the two-dimensional `Na_calc` output.
The exact native discrete weight construction is

\[
N_{\rm acc}={\cal S}_{\ln(1+z)}
 {\cal S}_{\ln m_{200}}[N_a],
\qquad
b_{ij}=\frac{N_a(m_j,z_i)}{1+z_i},
\]

\[
w_{ikj}=
\frac{b_{ij}}{\sum_{ij}b_{ij}}\,
N_{\rm acc}\,\frac{w^{\rm H}_k}{\sqrt{\pi}},
\]

where \({\cal S}\) is SciPy Simpson integration and \(w^{\rm H}_k\) are
Gauss-Hermite weights. Concentrations use Hermite coordinates
\(\sqrt{2}\,x^{\rm H}_k\) in units of the log10 scatter.
These cells describe a deterministic quadrature measure.

The Simpson operation normalizes the total count; the exported individual
cell weights follow the \(b_{ij}\) expression above. Consequently, weighted
moments and histograms can converge more slowly than the integrated count.
This distinction matters when assessing source-resolution effects.

### A common redshift domain across source resolutions

The native grid is `np.arange(redshift+dz, zmax+dz, dz)`.
Changing `dz` from 0.2 to 0.1 adds an infall interval at the young end.
The optional `common_domain_source` helper separates a domain change from a
quadrature-resolution change:

```python
from orbit_sashimi_reference import run_reference, common_domain_source

arrays, metadata = run_reference(
    config, repeats=7, output_dir="results/orbit_sashimi/reference",
    common_z_min=0.2,
)
# For an already generated catalogue:
weights, mask, support = common_domain_source(arrays, z_min=0.2, z_max=4.0)
```

The helper selects source redshift nodes in the requested interval, recomputes
the same native weight rule on that interval, and returns weights in the
original flattened order. Excluded cells have zero comparison weight.
The original native `weight`, all evolved properties, and all cells remain
available. `run_reference(..., common_z_min=0.2)` adds
`comparison_source_weight`, `comparison_source_mask`, and JSON
`common_support` metadata to the output.

This common source is applied independently to each physical evolution
model. Each model retains its own mass-loss law.

## Native tidal evolution and survival

The pinned native solver uses the population-average law

\[
\frac{dm}{dt}=-A(M,z)\frac{m}{t_{\rm dyn}(z)}
             \left(\frac{m}{M}\right)^{\zeta(M,z)},
\]

with \(M=M_{\rm vir,host}(z)\) and masses inside logarithms expressed in
solar masses:

\[
\log_{10}A=
(-0.0003\log_{10}M+0.02)z
 +0.011\log_{10}M-0.354,
\]

\[
\zeta=
(0.00012\log_{10}M-0.0033)z
 -0.0011\log_{10}M+0.026,
\]

\[
t_{\rm dyn}=
\frac{1.628}{h}
\left(\frac{\Delta_{\rm vir}(z)}{178}\right)^{-1/2}
\frac{1}{E(z)}\ {\rm Gyr}.
\]

The current public default is `method="picard_table"` in the pinned source.
This benchmark calls that native method. The model creates its own stripping
solver during each catalogue call. Comparison timings therefore include
building the native interpolation/table state.

For \(x=m/m_{\rm vir,a}\), the structural tracks are

\[
\frac{V_{\max,\mathrm{par}}}{V_{\max,a,\mathrm{par}}}
=2^{0.4}x^{0.3}(1+x)^{-0.4},
\qquad
\frac{r_{\max,\mathrm{par}}}{r_{\max,a,\mathrm{par}}}
=2^{-0.3}x^{0.4}(1+x)^{0.3}.
\]

The reference then obtains \(r_s,\rho_s\) from these parameter values.
Concentration scatter changes the initial and final profile parameters;
the native stripping fraction for fixed \(m_{200,a},z_a\) is the same at
each concentration node.

Native \(c_t=r_t/r_s\) uses a linear interpolation table that inverts
\[
f(c_t)=\frac{m}{4\pi\rho_s r_s^3},
\qquad
f(x)=\ln(1+x)-\frac{x}{1+x}.
\]
The table has 1000 points with \(c\) uniformly spaced from 0 to 100 and
allows extrapolation. `survival` is the strict selection \(c_t>c_{t,\rm th}\).
The pinned v1.2 default is \(c_{t,\rm th}=0\); the older default was 0.77.
The runner also exports `survival_ct077` for an explicit sensitivity check.

The native reference supplies an average tidal law and a truncation-threshold
selection. The orbital model additionally resolves dynamical friction and
central mergers. Their effects should be reported separately when they
materially change the result.

## Two distinct \(V_{\max},r_{\max}\) conventions

The native observable API uses NFW parameter peaks:

\[
r_{\max,\mathrm{par}}=2.163\,r_s,
\qquad
V_{\max,\mathrm{par}}
=r_s\sqrt{\frac{4\pi G\rho_s}{4.625}}.
\]

These expressions also apply in the native output when the retained
truncation radius is smaller than the parameter peak.
The runner preserves these values under `rmax_parameter_kpc` and
`vmax_parameter_km_s`, with corresponding `_acc` arrays.

For a sharp, finite NFW sphere with the same retained mass and profile
parameters, the actual circular-speed maximum is instead

\[
x_*=\min(2.16258158706461,c_t),
\quad r_{\max,\mathrm{phys}}=r_s x_*,
\quad V_{\max,\mathrm{phys}}^2
=\frac{4\pi G\rho_s r_s^3 f(x_*)}{r_s x_*}.
\]

The bridge derives these values by solving the mass equation for
`ct_exact` with bisection. They are exported as `vmax_physical_km_s`
and `rmax_physical_kpc`. This derived convention provides exact retained-mass
closure and avoids the small interpolation error in native `ct`.
Native `ct` and its original survival decision remain available.

The independent orbit code defines its peak from its own evolved, finite
profile. It is therefore appropriate to use the native *physical* peaks for
the main physical comparison, and retain a native-parameter map as a
definition check. A change in structural response can alter the map even when
the two mass functions agree.

There is also a small units-constant difference:

| Normalization | \(G\) in kpc (km/s)\(^2/M_\odot\) |
|---|---:|
| Native SASHIMI and matching standalone source | \(4.299517044718082\times10^{-6}\) |
| Independent orbital profiles | \(4.3010473293148015\times10^{-6}\) |

At fixed density structure the velocity ratio from this difference alone is
1.0001779442249286, or 0.0178%. The difference between 2.163 and the exact
NFW peak position is approximately 0.0193% in radius. These are recorded
normalization effects, far smaller than order-unity model differences.

## Spatial marginalization and aperture selection

The native catalogue contains no radius coordinate. The direct marginal
comparison uses all selected post-infall orbit states, with spatial variables
integrated out. Restricting the orbital output to its present virial sphere
adds an aperture selection. Such an aperture-dependent result is useful but
needs its own label and survival/count accounting.

Spatial marginalization of a joint transport equation preserves a
conditional expectation of its local tidal and structural evolution.
Agreement with a separately calibrated population-average model therefore
depends on those conditional dynamics and the orbital infall distribution.
Matching cosmology, source measure and observable definitions gives a
controlled comparison while retaining scientifically meaningful differences
between the two dynamical prescriptions. See
`docs/orbit_sashimi_marginalization.md` for the explicit marginal equation.

## Recorded native benchmark and source checks

The benchmark runs each timing repeat with a fresh native model. Repeated
samples reuse the Python process and imported dependencies. The timing fields
separate reference-module import, the first fresh model, and subsequent fresh
models. Import plus first excludes Python startup and the bridge's NumPy
import. Export, common-domain reweighting, histogramming, and file IO are
outside the native calculation samples.

For the two primary grids, the recorded values are:

| Quantity | Production | Refined |
|---|---:|---:|
| Native `dz`, `N_ma`, `N_herm` | 0.2, 64, 3 | 0.1, 128, 3 |
| All native cells | 3,840 | 15,360 |
| Common-domain cells | 3,840 | 14,976 |
| Native import plus first calculation (s) | 0.533082 | 0.510021 |
| Subsequent fresh-model median (s) | 0.0285013 | 0.0423435 |
| Common-source count | 11,381.9961834 | 11,380.3223423 |
| Common-source accreted \(M_{\rm vir}\) sum (\(M_\odot\)) | \(2.15682718781\times10^{11}\) | \(2.19754489857\times10^{11}\) |
| Common-source final bound mass sum (\(M_\odot\)) | \(3.55590906126\times10^{10}\) | \(3.35797170819\times10^{10}\) |

The common-domain integrated count changes by approximately 0.0147%, while
the accreted mass moment changes by 1.89% and the final mass moment by 5.57%.
The source moment/histogram resolution thus merits its own assessment even
when total-count convergence appears excellent.

Two additional reference grids are available under
`results/orbit_sashimi/reference/mass_refined` and `twice_refined`:

| `dz`, `N_ma` | Common-domain count | Accreted mass sum (\(M_\odot\)) | Final bound mass sum (\(M_\odot\)) |
|---|---:|---:|---:|
| 0.1, 256 | 11,380.3213461 | \(2.21975691028\times10^{11}\) | \(3.39275785644\times10^{10}\) |
| 0.05, 256 | 11,381.0013567 | \(2.21844595536\times10^{11}\) | \(3.26062656477\times10^{10}\) |

At fixed `dz=0.1`, doubling the mass-grid resolution from 128 to 256
changes the final mass moment by about 1.04%; reducing `dz` to 0.05 at 256
mass points changes it by about 3.90%. These values give the scale of the
remaining quadrature sensitivity for this source-weight convention.

On the production native grid, 0.0435% of the count weight has
`ct_exact` smaller than the NFW peak position; the legacy 0.77 threshold
removes zero count weight. The maximum relative retained-mass error from
using native interpolated `ct` is \(1.15\times10^{-4}\). Accordingly, large
differences in the main comparison require physical or transport causes
beyond these definition corrections.

The independent `CosmologicalModel` was used only to validate the source
bridge and initial units. Maximum relative differences are:

| Input/measure | Production | Refined |
|---|---:|---:|
| Source weights | \(3.45\times10^{-15}\) | \(3.41\times10^{-15}\) |
| EPS `Na` values | \(3.09\times10^{-15}\) | \(3.17\times10^{-15}\) |
| Infall virial mass | \(1.85\times10^{-15}\) | \(2.02\times10^{-15}\) |
| Infall scale radius | \(2.55\times10^{-15}\) | \(2.60\times10^{-15}\) |
| Infall scale density | \(5.99\times10^{-15}\) | \(6.52\times10^{-15}\) |

These checks establish equivalent source inputs. The physical orbital
results are computed by the separate orbital solver.

### Native distribution convergence on the saved grids

The saved four grids were compared using the common source support and
physical finite-NFW peaks. The complete result is in
`results/orbit_sashimi/reference/convergence_summary.json`.
All cumulative thresholds below use final bound mass. Ratios place the
coarser grid in the numerator and the twice-refined grid in the denominator:

| Final mass threshold (\(M_\odot\)) | Production / twice refined | Refined / twice refined |
|---|---:|---:|
| \(10^4\) | 0.99687 | 0.99961 |
| \(10^5\) | 0.99089 | 0.99837 |
| \(10^6\) | 1.03933 | 1.02149 |
| \(10^7\) | 1.03463 | 1.02012 |
| \(10^8\) | 1.04937 | 1.03113 |
| \(10^9\) | 1.22846 | 1.06776 |

The expected count above \(10^9M_\odot\) is 4.5488 on the production grid
and 3.70284 on the twice-refined grid. Its relatively large change reflects
quadrature sensitivity in the young, high-mass tail. It should be carried
into any conclusion concerning that tail.

Joint-distribution shape total variation uses bins of 0.12 dex in
\(V_{\max}\) and 0.15 dex in \(r_{\max}\), retaining all overflow and
underflow counts:

| Grid pair | All final masses | Final mass \(\geq10^6M_\odot\) |
|---|---:|---:|
| Production versus refined | 0.03252 | 0.04562 |
| Refined versus mass refined | 0.00989 | 0.01498 |
| Mass refined versus twice refined | 0.00908 | 0.02099 |
| Production versus twice refined | 0.04038 | 0.05463 |
| Refined versus twice refined | 0.01106 | 0.02281 |

These are conditional number-normalized shape distances; the cumulative
count table separately records abundance changes. They are properties of
the specified finite bins and deterministic quadrature.

Conditional structural quantiles use 0.5 dex final-mass bins. Considering
populated bins at \(m\geq10^6M_\odot\), production versus twice refined
changes the median \(V_{\max}\) by at most 0.01309 dex and median
\(r_{\max}\) by at most 0.00846 dex. The respective maxima for refined
versus twice refined are 0.00533 dex and 0.00216 dex.
The JSON retains all 16th, 50th and 84th percentiles and their ratios.
All four grids use the same three concentration nodes; concentration-order
convergence is a separate control.

### Read-only audit of the orbital source conversion

`results/orbit_sashimi/reference/source_bank_convention_review.json`
records the audited source-module hash and full-bank fingerprint.
Both bank generation and source projection use
\(c=R_{\rm vir}(m_{\rm vir,a},z_a)/r_{s,a}\) and
\(\mu=m_{\rm vir,a}/M_{\rm vir,host}(z_a)\).
Across the positive-weight source:

- Concentration spans 2.57752 to 37.72233, inside the bank interval 2.3 to 45.
- The virial mass ratio spans \(1.06648\times10^{-6}\) to 0.118010, inside
  the bank interval 0 to 0.15.
- Recomputed concentrations agree with the reference export to
  \(6.7\times10^{-16}\) relative precision.
- Initial profile masses close to approximately \(1.2\times10^{-15}\).

The source projection consumes the initial masses and profiles and applies
independently computed orbital response ratios. Native evolved masses and
structural parameters play no role in this projection. Its positive
interpolation and orbital prior remain separate approximations to evaluate
with the orbital response controls.

## Reproduction and saved outputs

```bash
python benchmarks/orbit_sashimi_reference.py \
  --config results/orbit_sashimi/reference/config.json \
  --output results/orbit_sashimi/reference \
  --repeats 7 --common-z-min 0.2

python benchmarks/orbit_sashimi_reference.py \
  --config results/orbit_sashimi/reference/refined/config.json \
  --output results/orbit_sashimi/reference/refined \
  --repeats 7 --common-z-min 0.2

python -m pytest tests/test_orbit_sashimi_reference.py -q

# Reuse the four saved catalogues; this performs no physical integrations.
python benchmarks/orbit_sashimi_reference.py --convergence-only
```

Each output directory contains `reference_catalogue.npz` and
`reference_metadata.json`. The primary directories also contain
`source_bridge_validation.json`. The tests check exact finite-NFW peak/mass
closure, equality of shared source/initial structure, common-domain
reweighting, and native disruption selection. All three targeted tests pass.
