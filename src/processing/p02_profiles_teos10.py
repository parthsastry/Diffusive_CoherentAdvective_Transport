#!/usr/bin/env python3
"""
Step p02 - add TEOS-10 variables (SA, CT, sigma0) to the merged Argo profiles.

Input : data/Argo_profileData/FullGlobe_profiles.nc            (p01)
Output: data/Argo_profileData/FullGlobe_profiles_densityMapped.nc

Uses eddydiff.teos10.addPotDensity (formerly processing/densityMap.py). The
same function in 'climatology' mode is used by p05, and in 'stateEstimate'
mode by p08. A generic input/type can be given on the command line.

AUTHOR: Parth Sastry
"""

import argparse
from pathlib import Path

import xarray as xr

from eddydiff import paths
from eddydiff.teos10 import addPotDensity


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--input", type=Path, default=paths.PROFILES_MERGED)
    parser.add_argument("--output", type=Path, default=paths.PROFILES_TEOS10)
    parser.add_argument(
        "--type", default="profile",
        choices=["profile", "climatology", "stateEstimate"],
        help="Dataset type; selects variable names (default: profile).",
    )
    args = parser.parse_args()

    with xr.open_dataset(args.input) as ds:
        ds = addPotDensity(dataset=ds, type=args.type)
        ds.to_netcdf(args.output, mode="w", format="NETCDF4")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
