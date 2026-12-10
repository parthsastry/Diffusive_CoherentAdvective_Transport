#!/usr/bin/env python3
"""
Canonical file locations for the whole pipeline.

Every script locates its inputs and outputs through this module, so the
pipeline does not depend on the current working directory. Data live in
``<repo>/data`` and figures in ``<repo>/fig/paper``. Both roots can be
overridden with the environment variables ``EDDYDIFF_DATA`` and
``EDDYDIFF_FIG``.

Run ``python -m eddydiff.paths --check`` to list every canonical file and
whether it exists.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DATA = Path(os.environ.get("EDDYDIFF_DATA", REPO / "data"))
FIG = Path(os.environ.get("EDDYDIFF_FIG", REPO / "fig" / "paper"))
FIG_SUPP = FIG / "supplementary"


def data_path(*parts: str) -> Path:
    """Return a path inside the data directory."""
    return DATA.joinpath(*parts)


def fig_path(name: str, supplementary: bool = False) -> Path:
    """Return the output path of a figure, creating its directory."""
    directory = FIG_SUPP if supplementary else FIG
    directory.mkdir(parents=True, exist_ok=True)
    return directory / name


# --------------------------------------------------------------------------
# Directories
# --------------------------------------------------------------------------
ARGO_PROFILES_DIR = data_path("Argo_profileData")
RG_CLIM_DIR = data_path("Argo_RG_Climatology")
ECCO2_DIR = data_path("ECCO2_StateEstimate")
ECCO2_ORIGINAL_DIR = ECCO2_DIR / "originalResolution"
ECCO2_DOWNSAMPLED_DIR = ECCO2_DIR / "downsampled"
GLED_INFO_DIR = data_path("GLEDv1.0_LagrangianEddies", "eddyinfo")
META_DIR = data_path("META3.2_DT_allsat")
EXTERNAL_DIR = data_path("externalDiffusivityData")
TRANSPORT_DIR = data_path("transportEstimates")
SIMULATION_DIR = data_path("simulation")

# --------------------------------------------------------------------------
# Raw downloads (not modified by the pipeline)
# --------------------------------------------------------------------------
# Simoes-Sousa et al. (2025) Argo profiles co-located with META3.2 eddies
RAW_PROFILES = {
    (kind, var): ARGO_PROFILES_DIR / f"{kind}_pfl_{var}.nc"
    for kind in ("background", "matched")
    for var in ("Temperature", "Salinity")
}
# Roemmich & Gilson (2009) Argo climatology: 2004-2018 base + monthly files
RG_BASE_TEMPERATURE = RG_CLIM_DIR / "RG_ArgoClim_Temperature_2019.nc"
RG_BASE_SALINITY = RG_CLIM_DIR / "RG_ArgoClim_Salinity_2019.nc"
RG_EXTENSION_GLOB = "RG_ArgoClim_20*.nc"
# META3.2 DT all-satellite eddy atlas (AVISO)
META_CYCLONIC = META_DIR / "META3.2_DT_allsat_Cyclonic_long_19930101_20220209.nc"
META_ANTICYCLONIC = (
    META_DIR / "META3.2_DT_allsat_Anticyclonic_long_19930101_20220209.nc"
)
# GLED v1.0 (Liu & Abernathey, 2023) Lagrangian eddies
GLED_DURATIONS_DAYS = (30, 90, 180)
GLED_INFO = {d: GLED_INFO_DIR / f"eddy_info_{d}d.json" for d in GLED_DURATIONS_DAYS}
# External diffusivity estimates used for comparison (Fig. S1)
COLE2015_3DEG = (
    EXTERNAL_DIR / "diffData-Cole2015" / "ArgoTS_eddydiffusivity_20052015_3deg.nc"
)
GROESKAMP2020 = EXTERNAL_DIR / "diffData-Groeskamp2020" / "WOA18_K.mat"

# --------------------------------------------------------------------------
# Processing products (src/processing)
# --------------------------------------------------------------------------
PROFILES_MERGED = ARGO_PROFILES_DIR / "FullGlobe_profiles.nc"                    # p01
PROFILES_TEOS10 = ARGO_PROFILES_DIR / "FullGlobe_profiles_densityMapped.nc"      # p02
PROFILES_MINIMAL = ARGO_PROFILES_DIR / "minimalProfileDataset.nc"                # p03
RG_MERGED = RG_CLIM_DIR / "RG_ArgoClim_FullGlobe_2019.nc"                        # p04
RG_MONTHLY_DEPTH = RG_CLIM_DIR / "ArgoClim_Monthly-depthGridded.nc"              # p05
RG_MONTHLY_SIGMA = RG_CLIM_DIR / "ArgoClim_Monthly-sigmaGridded.nc"              # p06
RG_SMOOTHED_DEPTH = RG_CLIM_DIR / "ArgoClim_1YearSmoothed-depthGridded.nc"       # p07
RG_SMOOTHED_SIGMA = RG_CLIM_DIR / "ArgoClim_1YearSmoothed-sigmaGridded.nc"       # p07
ECCO2_VEL_ANOMALIES = ECCO2_DOWNSAMPLED_DIR / "FullGlobe_velAnomalies.nc"        # p10
ECCO2_RMS_VEL = ECCO2_DOWNSAMPLED_DIR / "FullGlobe_rmsVelAnomalies.nc"           # p11
GLED_INFO_SUBSET = {                                                             # p12
    d: GLED_INFO_DIR / f"eddy_info_{d}dSubset.json" for d in GLED_DURATIONS_DAYS
}

# --------------------------------------------------------------------------
# Analysis products (src/analysis)
# --------------------------------------------------------------------------
RG_GRADIENTS_DEPTH = RG_CLIM_DIR / "ArgoClim_Avgd-gradientsDepthGridded.nc"      # a01
RG_GRADIENTS_SIGMA = RG_CLIM_DIR / "ArgoClim_Avgd-gradientsSigmaGridded.nc"      # a02
PROFILE_ANOMALIES = ARGO_PROFILES_DIR / "FullGlobe_profileAnomalies_v2.nc"       # a03

KAPPA_METHODS = ("Cole", "Eddy")


def kappa_sigma(method: str) -> Path:                                            # a04
    """Final kappa_H on sigma0 surfaces; method is 'Cole' or 'Eddy'."""
    return data_path(f"diffData{method}-densityGridded.nc")


def kappa_depth(method: str) -> Path:                                            # a05
    """Final kappa_H on depth levels; method is 'Cole' or 'Eddy'."""
    return data_path(f"diffData{method}-depthGridded.nc")


def diffusive_deposition(eddy_depth: float) -> Path:                             # a06
    return TRANSPORT_DIR / f"diffusiveDeposition-{float(eddy_depth)}m.nc"


def advective_deposition(eddy_depth: float) -> Path:                             # a07
    return TRANSPORT_DIR / f"advectiveDeposition-{float(eddy_depth)}m.nc"


EDDY_DEPTHS_M = (500.0, 1000.0)

# Idealised eddy simulation (src/simulation, Fig. 5)
SIMULATION_FIELDS = SIMULATION_DIR / "fields.jld2"


def canonical_files() -> dict[str, list[Path]]:
    """All canonical files grouped by pipeline stage."""
    return {
        "raw (download)": [
            *RAW_PROFILES.values(), RG_BASE_TEMPERATURE, RG_BASE_SALINITY,
            META_CYCLONIC, META_ANTICYCLONIC, *GLED_INFO.values(),
            COLE2015_3DEG, GROESKAMP2020,
        ],
        "processing": [
            PROFILES_MERGED, PROFILES_TEOS10, PROFILES_MINIMAL, RG_MERGED,
            RG_MONTHLY_DEPTH, RG_MONTHLY_SIGMA, RG_SMOOTHED_DEPTH,
            RG_SMOOTHED_SIGMA, ECCO2_VEL_ANOMALIES, ECCO2_RMS_VEL,
            *GLED_INFO_SUBSET.values(),
        ],
        "analysis": [
            RG_GRADIENTS_DEPTH, RG_GRADIENTS_SIGMA, PROFILE_ANOMALIES,
            *(kappa_sigma(m) for m in KAPPA_METHODS),
            *(kappa_depth(m) for m in KAPPA_METHODS),
            *(diffusive_deposition(d) for d in EDDY_DEPTHS_M),
            *(advective_deposition(d) for d in EDDY_DEPTHS_M),
        ],
        "simulation": [SIMULATION_FIELDS],
    }


def _check() -> int:
    missing = 0
    for stage, files in canonical_files().items():
        print(f"\n[{stage}]")
        for path in files:
            exists = path.exists()
            missing += (not exists) and stage != "raw (download)"
            flag = "ok     " if exists else "MISSING"
            print(f"  {flag} {path.relative_to(REPO) if path.is_relative_to(REPO) else path}")
    print(f"\nData root:   {DATA}\nFigure root: {FIG}")
    return missing


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--check", action="store_true",
        help="List canonical files and whether they exist on disk.",
    )
    args = parser.parse_args()
    if args.check:
        n = _check()
        print(f"{n} non-raw file(s) missing.")
    else:
        parser.print_help()
