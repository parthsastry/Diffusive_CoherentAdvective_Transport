#!/usr/bin/env python3
"""
Step a07 - coherent advective deposition of salt and heat by Lagrangian eddies.

Inputs: data/Argo_RG_Climatology/ArgoClim_Monthly-depthGridded.nc        (p05)
        data/diffDataEddy-depthGridded.nc         (a05; only its 2.5-degree grid)
        data/GLEDv1.0_LagrangianEddies/eddyinfo/eddy_info_{30,90,180}dSubset.json  (p12; eddies born >= 2004-01-01)
Output: data/transportEstimates/advectiveDeposition-{EDDY_DEPTH}m.nc

Parallel computation of mesoscale eddy advective transports using GLED tracks.
For each coherent eddy, the climatological column at its birth (place and
month) is compared with the column at its death, on the source column's
density levels. The tracer excess carried by the trapped water,
    pi R^2 * sum_z (C_source - C_destination(sigma0)) rho dz   (z <= EDDY_DEPTH),
is added to the 2.5-degree cell where the eddy dies and removed from the
cell where it was born (C = SA for salt, c_p CT for heat). The sum over all
eddies is divided by the 15.5-year record length.

Usage: python a07_advective_deposition.py --eddy-depth 500
Workers: SLURM_CPUS_PER_TASK if set, else os.cpu_count().
"""
from __future__ import annotations

import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from multiprocessing import get_context
from typing import Iterable, Tuple

import numpy as np
import pandas as pd
import xarray as xr

from eddydiff import paths
from eddydiff.grid import (
    fill_profile_edges,
    interpolate_profile,
    layer_thickness,
)

DATASET = paths.RG_MONTHLY_DEPTH
TARGET_GRID = paths.kappa_depth("Eddy")
# GLED eddies starting on/after 2004-01-01 (p12), matching the Argo-era
# climatology. (The first archived run used the full 1993-2019 catalogues.)
EDDY_FILES = [paths.GLED_INFO_SUBSET[d] for d in paths.GLED_DURATIONS_DAYS]
EDDY_DURATIONS_DAYS = (30.0, 90.0, 180.0)

EDDY_DEPTH = 1000.0  # m; default, set with --eddy-depth (global so that
# forked worker processes inherit it)
CP_SEAWATER = 3992.0
SECONDS_PER_YEAR = 365.0 * 24.0 * 3600.0
DATASET_DURATION_YEARS = 15.5

PROFILE_LON_VALUES: np.ndarray | None = None
PROFILE_LAT_VALUES: np.ndarray | None = None
OUTPUT_LON_VALUES: np.ndarray | None = None
OUTPUT_LAT_VALUES: np.ndarray | None = None
TIME_VALUES: np.ndarray | None = None
DEPTH_VALUES: np.ndarray | None = None
SA_PROFILES: np.ndarray | None = None
CT_PROFILES: np.ndarray | None = None
SIGMA_PROFILES: np.ndarray | None = None


def nearest_index(values: np.ndarray, target: float | np.datetime64) -> int:
    return int(np.abs(values - target).argmin())


def precompute_profiles(
    ds: xr.Dataset,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Prepare time-resolved depth profiles for density-surface transport."""
    profile_dims = ("TIME", "lat", "lon", "depth")
    salinity = ds["SA"].transpose(*profile_dims).values
    temperature = ds["CT"].transpose(*profile_dims).values
    sigma = ds["sigma0"].transpose(*profile_dims).values

    return (
        fill_profile_edges(salinity),
        fill_profile_edges(temperature),
        fill_profile_edges(sigma),
    )


def interpolate_on_density(
    source_sigma: np.ndarray,
    destination_sigma: np.ndarray,
    destination_values: np.ndarray,
) -> np.ndarray:
    """Sample destination tracers at source densities.

    Water lighter than the destination's lightest water is treated as
    surface water above the destination column. Water denser than the
    destination's deepest water is left invalid because it cannot be
    represented in the destination profile.
    """
    return interpolate_profile(
        destination_values,
        destination_sigma,
        source_sigma,
        extrapolate_surface=True,
    )


def process_chunk(
    records: Iterable[dict], duration_seconds: float
) -> Tuple[np.ndarray, np.ndarray]:
    assert PROFILE_LON_VALUES is not None
    assert PROFILE_LAT_VALUES is not None
    assert OUTPUT_LON_VALUES is not None
    assert OUTPUT_LAT_VALUES is not None
    assert TIME_VALUES is not None
    assert DEPTH_VALUES is not None
    assert SA_PROFILES is not None
    assert CT_PROFILES is not None
    assert SIGMA_PROFILES is not None

    profile_lon_vals = PROFILE_LON_VALUES
    profile_lat_vals = PROFILE_LAT_VALUES
    output_lon_vals = OUTPUT_LON_VALUES
    output_lat_vals = OUTPUT_LAT_VALUES
    time_vals = TIME_VALUES
    depth = DEPTH_VALUES
    salinity = SA_PROFILES
    temperature = CT_PROFILES
    sigma = SIGMA_PROFILES
    dz = layer_thickness(depth)
    shallow = depth <= EDDY_DEPTH

    local_salt = np.zeros(
        (output_lat_vals.size, output_lon_vals.size), dtype=float
    )
    local_heat = np.zeros_like(local_salt)

    for row in records:
        lon_track = np.mod(row["center_lon"], 360.0)
        lat_track = row["center_lat"]
        radius_km = float(row["radius"])
        area = np.pi * (radius_km * 1_000.0) ** 2

        i_start_profile = nearest_index(profile_lon_vals, lon_track[0])
        j_start_profile = nearest_index(profile_lat_vals, lat_track[0])
        i_end_profile = nearest_index(profile_lon_vals, lon_track[-1])
        j_end_profile = nearest_index(profile_lat_vals, lat_track[-1])

        i_start_output = nearest_index(output_lon_vals, lon_track[0])
        j_start_output = nearest_index(output_lat_vals, lat_track[0])
        i_end_output = nearest_index(output_lon_vals, lon_track[-1])
        j_end_output = nearest_index(output_lat_vals, lat_track[-1])

        start_time = pd.Timestamp(row["date_start"])
        end_time = start_time + pd.to_timedelta(
            duration_seconds, unit="s"
        )
        start_time_index = nearest_index(
            time_vals, np.datetime64(start_time)
        )
        end_time_index = nearest_index(time_vals, np.datetime64(end_time))

        source_sigma = sigma[
            start_time_index, j_start_profile, i_start_profile
        ]
        source_salt = salinity[
            start_time_index, j_start_profile, i_start_profile
        ]
        source_heat = temperature[
            start_time_index, j_start_profile, i_start_profile
        ]
        destination_sigma = sigma[
            end_time_index, j_end_profile, i_end_profile
        ]
        destination_salt = salinity[
            end_time_index, j_end_profile, i_end_profile
        ]
        destination_heat = temperature[
            end_time_index, j_end_profile, i_end_profile
        ]

        destination_salt_on_sigma = interpolate_on_density(
            source_sigma, destination_sigma, destination_salt
        )
        destination_heat_on_sigma = interpolate_on_density(
            source_sigma, destination_sigma, destination_heat
        )

        valid = (
            shallow
            & np.isfinite(source_sigma)
            & np.isfinite(source_salt)
            & np.isfinite(source_heat)
            & np.isfinite(destination_salt_on_sigma)
            & np.isfinite(destination_heat_on_sigma)
        )
        density = source_sigma + 1000.0
        source_mass = density * dz
        area = np.pi * (radius_km * 1_000.0) ** 2

        delta_salt = np.sum(
            (source_salt - destination_salt_on_sigma)[valid]
            * source_mass[valid]
        ) * area
        delta_heat = np.sum(
            (source_heat - destination_heat_on_sigma)[valid]
            * source_mass[valid]
            * CP_SEAWATER
        ) * area

        local_salt[j_end_output, i_end_output] += delta_salt
        local_salt[j_start_output, i_start_output] -= delta_salt
        local_heat[j_end_output, i_end_output] += delta_heat
        local_heat[j_start_output, i_start_output] -= delta_heat

    return local_salt, local_heat


def split_records(records: list[dict], chunk_size: int) -> list[list[dict]]:
    return [
        records[i:i + chunk_size]
        for i in range(0, len(records), chunk_size)
    ]


def worker_count_available() -> int:
    """CPUs allocated by SLURM, else all CPUs visible to the process."""
    slurm_cpus = os.environ.get("SLURM_CPUS_PER_TASK")
    if slurm_cpus:
        return int(slurm_cpus)
    return os.cpu_count() or 1


def main():
    global EDDY_DEPTH
    global PROFILE_LON_VALUES, PROFILE_LAT_VALUES
    global OUTPUT_LON_VALUES, OUTPUT_LAT_VALUES
    global TIME_VALUES, DEPTH_VALUES
    global SA_PROFILES, CT_PROFILES, SIGMA_PROFILES

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--eddy-depth", type=float, default=EDDY_DEPTH,
        help="Integration depth in m (paper: 500; sensitivity: 1000).",
    )
    args = parser.parse_args()
    EDDY_DEPTH = args.eddy_depth

    ds = xr.open_dataset(DATASET).rename(
        {"PRESSURE": "depth", "LATITUDE": "lat", "LONGITUDE": "lon"}
    )
    ds = ds.assign_coords(lon=np.mod(ds["lon"].values, 360.0)).sortby("lon")

    PROFILE_LON_VALUES = ds["lon"].values
    PROFILE_LAT_VALUES = ds["lat"].values
    TIME_VALUES = ds["TIME"].values
    DEPTH_VALUES = ds["depth"].values
    SA_PROFILES, CT_PROFILES, SIGMA_PROFILES = precompute_profiles(ds)

    target_grid = xr.open_dataset(TARGET_GRID)
    OUTPUT_LON_VALUES = np.mod(target_grid["lon"].values, 360.0)
    OUTPUT_LAT_VALUES = target_grid["lat"].values
    target_grid.close()

    total_salt = np.zeros(
        (OUTPUT_LAT_VALUES.size, OUTPUT_LON_VALUES.size), dtype=float
    )
    total_heat = np.zeros_like(total_salt)

    for fname, duration_days in zip(EDDY_FILES, EDDY_DURATIONS_DAYS):
        df = pd.read_json(fname)
        records = df.to_dict("records")
        if not records:
            continue
        starts = pd.to_datetime(df["date_start"])
        ends = starts + pd.to_timedelta(duration_days, unit="D")
        span_years = (ends.max() - starts.min()).days / 365.25
        print(f"{fname.name}: {len(df)} eddies, born {starts.min().date()} to "
              f"{starts.max().date()}, last death {ends.max().date()} "
              f"(span {span_years:.2f} yr)", flush=True)

        available_workers = worker_count_available()
        worker_count = min(available_workers, len(records))
        chunk_size = max(1, len(records) // (4 * worker_count))
        chunks = split_records(records, chunk_size)
        duration_seconds = duration_days * 86400.0

        with ProcessPoolExecutor(max_workers=worker_count,
                                 mp_context=get_context("fork")) as pool:
            for salt_part, heat_part in pool.map(
                process_chunk,
                chunks,
                repeat(duration_seconds),
                chunksize=1,
            ):
                total_salt += salt_part
                total_heat += heat_part

    ds_out = xr.Dataset(
        {
            "adv_salt_transport": (
                ("lat", "lon"),
                total_salt * 1e-3 / (
                    DATASET_DURATION_YEARS * SECONDS_PER_YEAR
                ),
            ),
            "adv_heat_transport": (
                ("lat", "lon"),
                total_heat / (DATASET_DURATION_YEARS * SECONDS_PER_YEAR),
            ),
        },
        coords={"lat": OUTPUT_LAT_VALUES, "lon": OUTPUT_LON_VALUES},
        attrs={
            "description": (
                "Net mesoscale eddy advective transports (salt, heat) "
                "inferred from GLED trajectories and averaged over the "
                "dataset duration. Salt transports in kg s⁻¹, heat in W."
            ),
            "eddy_depth_m": EDDY_DEPTH,
            "dataset_duration_years": DATASET_DURATION_YEARS,
            "gled_catalogues": ", ".join(f.name for f in EDDY_FILES),
            "cp_J_per_kgK": CP_SEAWATER,
            "salt_units": "kg s^-1",
            "heat_units": "W",
        },
    )
    paths.TRANSPORT_DIR.mkdir(parents=True, exist_ok=True)
    ds_out.to_netcdf(paths.advective_deposition(EDDY_DEPTH))


if __name__ == "__main__":
    main()
