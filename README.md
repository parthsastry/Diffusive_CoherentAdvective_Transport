# Diffusive and Coherent Advective Transport via Mesoscale Eddies in the Global Ocean

Code accompanying

> P. Sastry and A. Tandon, *Diffusive and Coherent Advective Transport via Mesoscale
> Eddies in the Global Ocean*.

This repository holds the complete pipeline from public datasets to every figure in the
manuscript (Figs. 1–5 and S1–S15):

1. **Eddy diffusivities.** Along-isopycnal eddy diffusivities κ<sub>ρ</sub> estimated
   from Argo salinity anomalies. The new estimate (κ<sub>ρ,eddy</sub>) removes the part
   of the anomaly caused by eddy translation. A re-implementation of Cole et al. (2015)
   (κ<sub>ρ,Cole</sub>) is included for comparison.
2. **Diffusive deposition.** Heat and salt deposited by eddy stirring, taken as the
   divergence of the down-gradient flux ρκ∇C.
3. **Coherent advective deposition.** Heat and salt deposited where coherent (Lagrangian)
   eddies lose coherence, from the Global Lagrangian Eddy Dataset.
4. **Idealised simulation.** A single eddy drifting on a β-plane (Oceananigans.jl),
   showing the non-local tracer transport by trapping.

Archived diffusivities: <https://doi.org/10.62791/rep7410>.

---

## Contents

- [Diffusive and Coherent Advective Transport via Mesoscale Eddies in the Global Ocean](#diffusive-and-coherent-advective-transport-via-mesoscale-eddies-in-the-global-ocean)
  - [Contents](#contents)
  - [Scientific overview](#scientific-overview)
    - [Eddy diffusivity (analysis steps a03–a05)](#eddy-diffusivity-analysis-steps-a03a05)
    - [Diffusive deposition (step a06)](#diffusive-deposition-step-a06)
    - [Coherent advective deposition (step a07)](#coherent-advective-deposition-step-a07)
    - [Idealised eddy (Fig. 5)](#idealised-eddy-fig-5)
  - [Repository layout](#repository-layout)
  - [Software environment](#software-environment)
  - [Input data](#input-data)
  - [Pipeline](#pipeline)
  - [Script reference](#script-reference)
    - [Processing (`src/processing`)](#processing-srcprocessing)
    - [Analysis (`src/analysis`)](#analysis-srcanalysis)
    - [Figures (`src/figures`)](#figures-srcfigures)
    - [Simulation (`src/simulation`)](#simulation-srcsimulation)
  - [Final products](#final-products)
  - [Figures](#figures)
  - [Running on a SLURM cluster](#running-on-a-slurm-cluster)
  - [References](#references)

---

## Scientific overview

Mesoscale eddies move tracers along density surfaces in two ways:

- **Stirring at their edges.** This is down-gradient and is parameterised in climate
  models as an eddy diffusivity.
- **Coherent transport of water trapped in their cores.** This is non-local. Trapped
  water is carried with the translating eddy and released only where the eddy loses
  coherence.

### Eddy diffusivity (analysis steps a03–a05)

We follow the mixing-length approach of Cole et al. (2015) on potential-density
(σ<sub>0</sub>) surfaces:

```
L   = ⟨S′S′⟩^½ / ⟨|∇{S}|⟩                      (S1)  mixing length
κ_ρ = Γ · L · u′_rms,   Γ = 0.16                 (S2)
```

- **S′** is the Absolute Salinity anomaly of an Argo profile on a σ<sub>0</sub> surface,
  after the mixed layer is removed. The mixed layer is defined by a 0.03 kg m⁻³ threshold
  relative to 10 m (de Boyer Montégut et al. 2004).
- **{S}** is the background salinity, built two ways:
  - ***Local* background (κ<sub>ρ,Cole</sub>).** The Roemmich–Gilson climatology at the
    cast position, smoothed with a 1-year running mean. Uses all casts outside eddies.
  - ***Eddy-track* background (κ<sub>ρ,eddy</sub>).** For casts inside a META3.2 eddy, the
    monthly climatology is sampled at every observation of the eddy centre up to the cast
    time. At each σ<sub>0</sub>, the track value closest to the observed salinity is kept
    (Eqs. S3–S6). This removes the anomaly caused by water advected with the eddy, so the
    residual reflects stirring only.
- **|∇{S}|** is the magnitude of the time-mean climatological gradient on σ<sub>0</sub>,
  averaged from forward and backward differences.
- **u′<sub>rms</sub>** is the time-RMS of the ECCO2 velocity anomaly relative to a
  12-month running mean, on σ<sub>0</sub>.
- **Binning.** Statistics are binned in 2.5° × 2.5° cells on σ<sub>0</sub> = 20.00–30.00
  kg m⁻³ (step 0.02).
- **Error.** The standard error of κ is propagated from the sampling error of the RMS
  anomaly with the delta method (Eqs. S7–S15):
  SE(κ) = κ · sqrt(var(S′²) / (4 n ⟨S′²⟩)).
- **Depth gridding.** κ(σ<sub>0</sub>) is then remapped to depth using each bin's
  time-mean σ<sub>0</sub>(z) profile.

### Diffusive deposition (step a06)

The stirring tendency in each 2.5° cell is integrated from the surface to the eddy depth
H (500 m in the main text, 1000 m in Figs. S13–S14) (Eq. S17):

```
D_diff = ∫_{-H}^{0} ρ ∇·(κ ∇C) dz · ΔxΔy,   C = S_A (salt) or c_p Θ (heat)
```

Fluxes −ρκ∇C are evaluated on cell faces, zonally periodic, with no meridional flux
through the domain edges. Inputs are the time-mean Roemmich–Gilson SA, CT and gradients,
interpolated to the 2.5° grid.

### Coherent advective deposition (step a07)

For every 30-, 90- and 180-day GLED eddy born on or after 2004-01-01, matching the
Argo-era climatology (p12 subsets: 734,893 eddies born 2004-01-01 to 2019-06-01;
Eqs. S18–S23):

1. Take the climatological column at the eddy's birth (start position and month) and at
   its death (final position and month).
2. Re-map the destination tracers onto the source column's σ<sub>0</sub> levels.
3. Compute the tracer excess carried by the trapped water:
   πR² Σ<sub>z≤H</sub> (C<sub>source</sub> − C<sub>dest</sub>) ρ Δz.
4. Add it to the 2.5° cell where the eddy dies and remove it from the cell where it was
   born.

The sum over all eddies is divided by the record length, 15.5 yr (first birth
2004-01-01 to last 30-day death 2019-07-01), to give rates in kg s⁻¹ and W.

### Idealised eddy (Fig. 5)

An isolated anticyclone drifts on a continuously stratified β-plane, run in Oceananigans
on a GPU. The grid is 512 × 256 × 64 over 2560 km × 1280 km × 2 km. Two passive tracers
are initialised as the x and y coordinates (θ, φ). Their depth-integrated change,
coarse-grained to 80 km, shows the non-local deposition by the trapped core.

---

## Repository layout

```
README.md                    this file
environment.yml              Python environment (conda)
Diffusive_CoherentAdvective_Transport_Science.pdf   manuscript (git-ignored)
data/                        data (layout below); only the final products are tracked:
                             diffData{Cole,Eddy}-{density,depth}Gridded.nc and
                             transportEstimates/*Deposition-*m.nc (the rest is git-ignored)
fig/paper/                   main-text figures (Fig1 ... Fig5)
fig/paper/supplementary/     supplementary figures (FigS01 ... FigS15)
logs/                        SLURM logs
src/
  eddydiff/                  shared library
    paths.py                 canonical location of every file (single source of truth)
    grid.py                  spherical-grid geometry, staggered gradients, interpolation
    mld.py                   threshold mixed-layer depth (de Boyer Montégut et al. 2004)
    teos10.py                SA, CT, σ0 with GSW for profiles / climatology / ECCO2
    regions.py               subsetting helpers, longitude wrapping, Fig. 4 regions
    plotting.py              shared map / histogram / profile plotting
  processing/  p01–p12       raw downloads → processed intermediates
  analysis/    a01–a07       intermediates → diffusivities and deposition estimates
  figures/                   one script per figure (+ make_all_figures.py)
  simulation/                Oceananigans experiment (eddyDrift.jl, Project/Manifest.toml)
  slurm/                     one job per pipeline stage + run_pipeline.sh
  check_scripts.py           import/--help smoke test of all scripts
```

All scripts locate files through `src/eddydiff/paths.py`, so they can be run from any
directory with `PYTHONPATH=src`. The data and figure roots can be redirected with the
environment variables `EDDYDIFF_DATA` and `EDDYDIFF_FIG`.
`python -m eddydiff.paths --check` lists every canonical file and whether it exists.

---

## Software environment

**Python 3.13.** Create the environment from `environment.yml`:

```bash
conda env create -f environment.yml
conda activate FloatAnalysis
export PYTHONPATH=$PWD/src
```

Main packages: xarray, numpy, scipy, pandas, dask, netCDF4/h5netcdf, h5py, numba, gsw,
gsw-xarray, xhistogram, matplotlib, cartopy, cmocean, scienceplots.

**Julia 1.12** (Fig. 5 only). The environment is pinned in `src/simulation/Project.toml`
and `src/simulation/Manifest.toml`: Oceananigans 0.114, CairoMakie 0.15, CUDA 6.4,
JLD2 0.6.

```bash
julia --project=src/simulation -e 'using Pkg; Pkg.instantiate()'
```

---

## Input data

Place the downloads under `data/` as follows. Files marked † are produced by the
pipeline.

```
data/
  Argo_profileData/
    {background,matched}_pfl_{Temperature,Salinity}.nc      Simoes-Sousa et al. (2025)
    FullGlobe_profiles.nc †  FullGlobe_profiles_densityMapped.nc †  minimalProfileDataset.nc †
    FullGlobe_profileAnomalies_v2.nc †
  Argo_RG_Climatology/
    RG_ArgoClim_{Temperature,Salinity}_2019.nc, RG_ArgoClim_20*.nc   Roemmich & Gilson (2009)
    RG_ArgoClim_FullGlobe_2019.nc †  ArgoClim_Monthly-{depth,sigma}Gridded.nc †
    ArgoClim_1YearSmoothed-{depth,sigma}Gridded.nc †  ArgoClim_Avgd-gradients{Depth,Sigma}Gridded.nc †
  ECCO2_StateEstimate/
    <SALT,THETA,UVEL,VVEL folders>/  ECCO2 cube92 0.25° monthly (2003–2022)
    originalResolution/FullGlobe_YYYYMM.nc †   downsampled/FullGlobe_YYYYMM_downsampled.nc †
    downsampled/FullGlobe_velAnomalies.nc †    downsampled/FullGlobe_rmsVelAnomalies.nc †
  META3.2_DT_allsat/META3.2_DT_allsat_{Cyclonic,Anticyclonic}_long_19930101_20220209.nc
  GLEDv1.0_LagrangianEddies/eddyinfo/eddy_info_{30,90,180}d.json   (+ …Subset.json †)
  externalDiffusivityData/
    diffData-Cole2015/ArgoTS_eddydiffusivity_20052015_3deg.nc
    diffData-Groeskamp2020/WOA18_K.mat
  diffData{Cole,Eddy}-{density,depth}Gridded.nc †            final diffusivities
  transportEstimates/{diffusive,advective}Deposition-{500.0,1000.0}m.nc †
  simulation/fields.jld2 †  turbulentFields.jld2 †          (~1.5 TB)
```

| Dataset | Use | Source |
|---|---|---|
| Argo profiles co-located with META3.2 eddies (Simoes-Sousa et al. 2025) | salinity anomalies | <https://zenodo.org/records/17425853> |
| Roemmich–Gilson Argo climatology (2004–, monthly extensions) | backgrounds, gradients, deposition | <https://sio-argo.ucsd.edu/RG_Climatology.html> |
| META3.2 DT all-satellite eddy trajectories (AVISO) | eddy tracks for {S}<sub>eddy</sub> | <https://www.aviso.altimetry.fr/en/data/products/value-added-products/global-mesoscale-eddy-trajectory-product/meta3-2-dt.html> |
| ECCO2 cube92 state estimate | u′<sub>rms</sub> | <https://ecco-group.org/> (PO.DAAC) |
| GLED v1.0 (Liu & Abernathey 2023) | coherent eddies for advective deposition, Fig. 4, S9–S12 | <https://zenodo.org/records/7349753> |
| Cole et al. (2015) diffusivities | Fig. S1 comparison | [dataset of Cole et al. (2015)](https://darchive.mblwhoilibrary.org/entities/publication/c7540695-d38a-5142-95a9-5a3ca84a7f42) |
| Groeskamp et al. (2020) diffusivities | Fig. S1 comparison | [dataset of Groeskamp et al. (2020)](https://figshare.com/articles/dataset/Groeskamp_et_al_2020_-_mixing_diffusivities/12554555) |

---

## Pipeline

```
 Simoes-Sousa profiles ─p01─► FullGlobe_profiles ─p02─► …_densityMapped ─p03─► minimalProfileDataset ─┐
 RG climatology ─p04─► RG_ArgoClim_FullGlobe_2019 ─p05─► Monthly-depthGridded ─┬─p06─► Monthly-sigmaGridded ─┤
                                                                               └─p07─► 1YearSmoothed-{depth,sigma}┤
 META3.2 eddy atlas ──────────────────────────────────────────────────────────────────────────────────────┤
                                                                                          a03 ◄────────────┘
                                                                                           │ FullGlobe_profileAnomalies_v2
 Monthly-depthGridded ─a01─► Avgd-gradientsDepthGridded ─a02─► Avgd-gradientsSigmaGridded  │
 ECCO2 ─p08─► originalResolution ─p09─► downsampled ─p10─► velAnomalies ─p11─► rmsVelAnomalies
                                                                    │                      │
                                                    a04 ◄───────────┴──────────────────────┘
                                                     │ diffData{Cole,Eddy}-densityGridded      ──► Fig. 1
                                            a05 ◄────┘ (+ Avgd-gradientsDepthGridded)
                                             │ diffData{Cole,Eddy}-depthGridded               ──► Fig. S1
                           ┌─────────────────┴───────────────┐
 Avgd-gradientsDepth ─────►a06                               a07◄── Monthly-depthGridded + GLED Subset
                           │ diffusiveDeposition-{H}m        │ advectiveDeposition-{H}m
                           └──────────────► Figs. 2, 3, S2–S5, S13, S14 ◄──────┘
 GLED eddy_info ─p12─► eddy_info_*Subset ──► a07, Figs. 4, S9–S12
 FullGlobe_profileAnomalies_v2 ──► Figs. S6–S8, S15        eddyDrift.jl ──► fields.jld2 ──► Fig. 5
```

---

## Script reference

Each script has its inputs, outputs and method in its docstring, and `--help` lists its
options. The resources are those of the SLURM jobs in `src/slurm/`, which were used to
produce the archived files.

### Processing (`src/processing`)

| Step | Script | Purpose | Main inputs → outputs | Resources |
|---|---|---|---|---|
| p01 | `p01_merge_argo_profiles.py` | merge background/matched T & S profiles; background casts get `eddy_rotation = 0` | `*_pfl_{Temperature,Salinity}.nc` → `FullGlobe_profiles.nc` | 500 GB, 12 h |
| p02 | `p02_profiles_teos10.py` | SA, CT, σ0 (TEOS-10) | → `FullGlobe_profiles_densityMapped.nc` | 200 GB |
| p03 | `p03_minimal_profile_dataset.py` | keep SA, σ0, z, lat, lon, time, eddy ids | → `minimalProfileDataset.nc` | (with p02) |
| p04 | `p04_merge_rg_climatology.py` | merge RG 2004–18 base with monthly extensions | → `RG_ArgoClim_FullGlobe_2019.nc` | 500 GB |
| p05 | `p05_rg_monthly_depth.py` | SA/CT/σ0 on pressure; lon → 0–360; 2004-01 – 2022-12 | → `ArgoClim_Monthly-depthGridded.nc` | (with p04) |
| p06 | `p06_rg_monthly_sigma.py` | monthly SA, CT, pressure on σ0 = 20.00–29.98 | → `ArgoClim_Monthly-sigmaGridded.nc` | (with p04) |
| p07 | `p07_smooth_climatology.py` | centred 12-month running mean | → `ArgoClim_1YearSmoothed-{depth,sigma}Gridded.nc` | (with p04) |
| p08 | `p08_ecco2_merge.py` | merge monthly SALT/THETA/UVEL/VVEL, add SA/CT/σ0 | → `originalResolution/FullGlobe_YYYYMM.nc` | 500 GB, 24 h |
| p09 | `p09_ecco2_downsample.py` | coarsen 0.25° → 1° | → `downsampled/FullGlobe_YYYYMM_downsampled.nc` | (with p08) |
| p10 | `p10_ecco2_vel_anomalies.py` | u′, v′ relative to 12-month running background | → `FullGlobe_velAnomalies.nc` | 500 GB, 48 h |
| p11 | `p11_ecco2_rms_vel_sigma.py` | time-RMS of (u′² + v′²) on σ0 (step 0.01) | → `FullGlobe_rmsVelAnomalies.nc` | (with p10) |
| p12 | `p12_gled_subset.py` | GLED eddies starting ≥ 2004-01-01 | → `eddy_info_{30,90,180}dSubset.json` | 16 GB, minutes |

### Analysis (`src/analysis`)

| Step | Script | Purpose | Main inputs → outputs | Resources |
|---|---|---|---|---|
| a01 | `a01_gradients_depth.py` | time-mean SA/CT, staggered gradients and σ0 on pressure | Monthly-depthGridded → `ArgoClim_Avgd-gradientsDepthGridded.nc` | 250 GB |
| a02 | `a02_gradients_sigma.py` | same on σ0 surfaces | → `ArgoClim_Avgd-gradientsSigmaGridded.nc` | (with a01) |
| a03 | `a03_salinity_anomalies.py` | MLD removal; local S′ and eddy-track S′<sub>eddy</sub> on σ0 | minimal profiles + climatologies + META3.2 → `FullGlobe_profileAnomalies_v2.nc` | 1 TB, ~72 h, serial |
| a04 | `a04_diffusivities_sigma.py` | κ<sub>ρ,Cole</sub> (outside eddies, S′) and κ<sub>ρ,eddy</sub> (inside eddies, S′<sub>eddy</sub>) with errors | anomalies + gradients + u′<sub>rms</sub> → `diffData{Cole,Eddy}-densityGridded.nc` | 500 GB |
| a05 | `a05_diffusivities_depth.py` | κ(σ0) → κ(z) via time-mean σ0(z) | → `diffData{Cole,Eddy}-depthGridded.nc` | (with a04) |
| a06 | `a06_diffusive_deposition.py --eddy-depth H` | diffusive deposition of salt and heat | κ<sub>eddy</sub>(z) + gradients → `diffusiveDeposition-{H}m.nc` | 64 GB, < 1 h |
| a07 | `a07_advective_deposition.py --eddy-depth H` | coherent advective deposition (parallel over eddies) | Monthly-depthGridded + GLED Subset → `advectiveDeposition-{H}m.nc` | 16 CPUs, 500 GB |

### Figures (`src/figures`)

See [Figures](#figures).

### Simulation (`src/simulation`)

| Script | Purpose |
|---|---|
| `eddyDrift.jl` | Oceananigans β-plane eddy, 360 days, output every 2 h → `data/simulation/fields.jld2`, `turbulentFields.jld2` (GPU, ~24 h; `src/slurm/eddy_drift_sim.sbatch`) |

---

## Final products

**`data/diffData{Cole,Eddy}-densityGridded.nc`** (a04): κ on σ<sub>0</sub>
- `kappaH(lat, lon, sigma0)` and `kappaH_error(lat, lon, sigma0)`, in m² s⁻¹.
- Grid: 2.5° cells (lat −63.75…63.75, lon 1.25…358.75 E), σ<sub>0</sub> = 20.00…30.00
  kg m⁻³ (501 levels).
- `Cole` uses profiles outside eddies with the local background. `Eddy` uses profiles
  inside eddies with the eddy-track background.

**`data/diffData{Cole,Eddy}-depthGridded.nc`** (a05): κ on depth
- `kappaH(lat, lon, depth)` and `kappaH_error(lat, lon, depth)`, in m² s⁻¹.
- `depth`: the 58 Roemmich–Gilson pressure levels, 2.5–1975 dbar, used as metres.

**`data/transportEstimates/diffusiveDeposition-{500.0,1000.0}m.nc`** (a06), on (lat, lon):
- `salt_deposition` and `heat_deposition`: per unit area (g kg⁻¹ · kg m⁻² s⁻¹; W m⁻²).
- `salt_transport` (kg s⁻¹) and `heat_transport` (W): per 2.5° cell.

**`data/transportEstimates/advectiveDeposition-{500.0,1000.0}m.nc`** (a07), on (lat, lon):
- `adv_salt_transport` (kg s⁻¹) and `adv_heat_transport` (W): per 2.5° cell, averaged
  over 15.5 yr.
- Positive values mean net deposition.

---

## Figures

Run `PYTHONPATH=src python src/figures/make_all_figures.py` (or submit
`src/slurm/make_figures.sbatch`) to remake every Python figure from the final products.
Fig. 5: `julia --project=src/simulation src/figures/fig5_eddy_drift.jl`
(`src/slurm/fig5_eddy_drift.sbatch`).

| Figure | Content | Script | Data |
|---|---|---|---|
| 1 | κ<sub>ρ,eddy</sub> at σθ = 27.0, inset κ<sub>eddy</sub>/κ<sub>Cole</sub> | `fig1_kappa_sigma27.py` (`--sigma` for other levels) | diffData*-densityGridded |
| 2 | salt deposition per area, H = 500 m: (A) diffusive, (B) coherent advective | `fig2_fig3_deposition_maps.py --eddy-depth 500` | transportEstimates |
| 3 | same for heat | (as Fig. 2) | transportEstimates |
| 4 | origins of GLED eddies ending in four regions | `fig4_eddy_origins.py` | GLED subsets |
| 5 | idealised drifting eddy at t = 300 d | `fig5_eddy_drift.jl` | simulation/fields.jld2 |
| S1 | κ profile in the NATRE region (23–29° N, 15.5–36.5° W): this study as the NaN-aware median and interquartile range of the 2.5° bins; Cole 2015 and Groeskamp 2020 as NaN-aware mean ± s.d.; tracer and float estimates | `figS01_natre_profile.py` | diffDataEddy-depthGridded, external |
| S2–S5 | adv/diff deposition ratio maps and log-normal fits (salt, heat; 500 m) | `figS02_S05_deposition_ratios.py` | transportEstimates |
| S6–S8 | worked example for Argo cast 19209065 (track, backgrounds, anomalies) | `figS06_S08_cast19209065.py` | anomalies, profiles, climatology, META3.2 |
| S9–S12 | example 180-day Lagrangian eddy: track; SA, CT, σ0 at origin and end | `figS09_S12_lagrangian_eddy.py` | GLED, climatology |
| S13–S14 | as Figs. 2–3 with H = 1000 m | `fig2_fig3_deposition_maps.py --eddy-depth 1000` | transportEstimates |
| S15 | \|S′\|, \|S′<sub>eddy</sub>\| vs distance from eddy centre (σθ = 27.0), with exponential fits; y-axis limited to 0–0.045 g kg⁻¹ (hides one first-bin point that is still used in the fit) | `figS15_anomaly_vs_distance.py` | anomalies |

Statistics quoted in the text are printed by the scripts. With the products in `data/`:

| Quantity | Value |
|---|---|
| S3: log-normal fit of \|advective\|/\|diffusive\| salt deposition, 500 m | μ = −0.98, σ = 0.80, fraction > 1 = 0.10 (n = 3014) |
| S5: same for heat | μ = −1.17, σ = 0.86, fraction > 1 = 0.09 (n = 3003) |
| S15: fit a·exp(−c·x) + d, local anomaly | a = 0.0140, c = 2.87, d = 0.0271 |
| S15: same, eddy anomaly | a = 6.1×10⁻⁶, c = −5.16, d = 0.0140 |
| Fig. 4: eddies ending in each region (NA, SA, SIO, NEP) | 93,859; 96,435; 96,019; 80,436 |

---

## Running on a SLURM cluster

Submit jobs **from the repository root**. Every job sources `src/slurm/common.sh`, which
activates the conda environment (override the name with `EDDYDIFF_CONDA_ENV`), sets
`PYTHONPATH`, ties thread counts to the allocation, and logs to `logs/`. Edit the
`--account` and `--partition` lines for your cluster.

```bash
sbatch src/slurm/check_scripts.sbatch          # import/--help check, no data processed
sbatch src/slurm/make_figures.sbatch           # all Python figures from final products
sbatch src/slurm/fig5_eddy_drift.sbatch        # Fig. 5 (Julia, reads fields.jld2)

bash src/slurm/run_pipeline.sh --dry-run       # show the job chain
bash src/slurm/run_pipeline.sh --skip-a03      # recompute from the archived intermediates,
                                               # reusing the archived salinity anomalies
bash src/slurm/run_pipeline.sh --from-raw      # everything from the raw downloads
```

`run_pipeline.sh` chains the jobs with `--dependency=afterok`. Run-time and memory
figures are in the script tables above. a03 (1 TB, about 3 days) and a07 (500 GB) are
the expensive steps.

---

## References

- Cole, S. T., Wortham, C., Kunze, E., & Owens, W. B. (2015). Eddy stirring and horizontal
  diffusivity from Argo float observations: Geographic and depth variability. *GRL*, 42.
- de Boyer Montégut, C., et al. (2004). Mixed layer depth over the global ocean.
  *JGR Oceans*, 109.
- Groeskamp, S., LaCasce, J. H., McDougall, T. J., & Rogé, M. (2020). Full-depth global
  estimates of ocean mesoscale eddy mixing from observations and theory. *GRL*, 47.
- Liu, T., & Abernathey, R. (2023). A global Lagrangian eddy dataset based on satellite
  altimetry (GLED v1.0). *ESSD*, 15.
- Menemenlis, D., et al. (2008). ECCO2: High resolution global ocean and sea ice data
  synthesis. *Mercator Ocean Quarterly Newsletter*, 31.
- Pegliasco, C., et al. (2022). META3.1exp: a new global mesoscale eddy trajectory atlas
  derived from altimetry. *ESSD*, 14.
- Roemmich, D., & Gilson, J. (2009). The 2004–2008 mean and annual cycle of temperature,
  salinity, and steric height in the global ocean from the Argo Program. *Prog. Oceanogr.*,
  82, 81–100.
- Simoes-Sousa, I. T., Rocha, C., Tandon, A., & Schmidt, A. Integrating global ocean
  profiles data with altimetry-derived eddies (2025), <https://zenodo.org/records/17425853>.

---

## License and citation

The code is released under the [MIT License](LICENSE). To cite it, use GitHub's
"Cite this repository" button or the metadata in [CITATION.cff](CITATION.cff).
