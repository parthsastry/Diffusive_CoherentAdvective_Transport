#!/usr/bin/env python3
"""
Step p03 - reduce the TEOS-10 profile dataset to the variables needed by the
salinity-anomaly calculation (analysis step a03).

Input : data/Argo_profileData/FullGlobe_profiles_densityMapped.nc   (p02)
Output: data/Argo_profileData/minimalProfileDataset.nc

Kept: SA, sigma0, z (per cast and level) and lat, lon, time, eddy_rotation,
eddy_track (per cast). Dropped: in-situ temperature, practical salinity and CT.

NOTE: this step was originally done interactively; this script reproduces
the variable set and dtypes of the archived minimalProfileDataset.nc.

AUTHOR: Parth Sastry
"""

import argparse
from pathlib import Path

import xarray as xr

from eddydiff import paths

KEEP = ["SA", "sigma0", "z", "lat", "lon", "time", "eddy_rotation", "eddy_track"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--input", type=Path, default=paths.PROFILES_TEOS10)
    parser.add_argument("--output", type=Path, default=paths.PROFILES_MINIMAL)
    args = parser.parse_args()

    with xr.open_dataset(args.input) as ds:
        minimal = ds[[v for v in KEEP if v in ds.data_vars]]
        minimal = minimal.set_coords([v for v in KEEP if v in ds.coords])
        minimal.to_netcdf(args.output, mode="w", format="NETCDF4")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
