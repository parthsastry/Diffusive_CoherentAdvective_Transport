#!/usr/bin/env python3
"""
Step p07 - apply a one-year running mean to the monthly Argo climatologies.

Input : data/Argo_RG_Climatology/ArgoClim_Monthly-{depth,sigma}Gridded.nc  (p05, p06)
Output: data/Argo_RG_Climatology/ArgoClim_1YearSmoothed-{depth,sigma}Gridded.nc

The smoothed sigma-gridded climatology is the "local" background {S} used
for the Cole et al. (2015)-style salinity anomalies in a03.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import xarray as xr

from eddydiff import paths


WINDOW_MONTHS = 12


def smooth_one_year(dataset: xr.Dataset) -> xr.Dataset:
    """Smooth variables with TIME over a centered 12-month window.

    At the time-series edges, the window uses only months on the available
    side.
    """
    if "TIME" not in dataset.dims:
        raise ValueError("The input dataset must have a TIME dimension.")
    if dataset.sizes["TIME"] < WINDOW_MONTHS:
        raise ValueError("The input dataset must contain at least 12 months.")

    return dataset.rolling(
        TIME=WINDOW_MONTHS, center=True, min_periods=1
    ).mean()


def smooth_file(
    input_path: Path,
    output_path: Path,
    time_chunk: int
) -> None:
    """Smooth one NetCDF file and write the result to ``output_path``."""
    with xr.open_dataset(input_path, chunks={"TIME": time_chunk}) as dataset:
        smoothed = smooth_one_year(dataset)
        smoothed.attrs = dict(dataset.attrs)
        smoothed.attrs["temporal_smoothing"] = (
            "Centered 12-month running mean; partial windows at record edges"
        )
        smoothed.to_netcdf(output_path, mode="w", format="NETCDF4")


def main() -> None:

    default_directory = paths.RG_CLIM_DIR
    parser = argparse.ArgumentParser(
        description="Smooth monthly Argo climatologies over one year."
    )
    parser.add_argument(
        "--input-dir", type=Path, default=default_directory,
        help="Directory containing the input climatology files.",
    )
    parser.add_argument(
        "--time-chunk", type=int, default=12,
        help="Number of months per dask chunk (default: 12).",
    )
    args = parser.parse_args()
    if args.time_chunk < 1:
        parser.error("--time-chunk must be positive")

    for suffix in ("depth", "sigma"):
        input_path = args.input_dir / f"ArgoClim_Monthly-{suffix}Gridded.nc"
        output_path = (
            args.input_dir / f"ArgoClim_1YearSmoothed-{suffix}Gridded.nc"
        )
        print(f"Smoothing {input_path.name} -> {output_path.name}")
        smooth_file(input_path, output_path, args.time_chunk)


if __name__ == "__main__":
    main()
