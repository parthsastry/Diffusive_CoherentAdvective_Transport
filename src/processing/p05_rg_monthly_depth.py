#!/usr/bin/env python3
"""
Step p05 - monthly Roemmich-Gilson climatology on pressure levels (TEOS-10).

Input : data/Argo_RG_Climatology/RG_ArgoClim_FullGlobe_2019.nc         (p04)
Output: data/Argo_RG_Climatology/ArgoClim_Monthly-depthGridded.nc

Adds SA, CT and sigma0 with eddydiff.teos10.addPotDensity ('climatology'
mode: mean + anomaly fields), keeps only those three variables, wraps the
native RG longitudes (20.5-379.5 E) onto 0-360 E, and orders dimensions as
(PRESSURE, LATITUDE, LONGITUDE, TIME). The archived product covers
2004-01 to 2022-12 (228 months), which is the default time window.

Pressure (dbar) is used as the vertical coordinate and treated as depth (m)
downstream; the difference is < 1 % over the upper 2000 m.

NOTE: this step was originally done interactively; this script reproduces
the variables, dimension order and coordinate ranges of the archived file.

AUTHOR: Parth Sastry
"""

import argparse
from pathlib import Path

import numpy as np
import xarray as xr

from eddydiff import paths
from eddydiff.teos10 import addPotDensity


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--input", type=Path, default=paths.RG_MERGED)
    parser.add_argument("--output", type=Path, default=paths.RG_MONTHLY_DEPTH)
    parser.add_argument("--start", default="2004-01", help="First month (YYYY-MM).")
    parser.add_argument("--end", default="2022-12", help="Last month (YYYY-MM).")
    args = parser.parse_args()

    with xr.open_dataset(args.input) as ds:
        ds = ds.sel(TIME=slice(args.start, args.end))
        ds = addPotDensity(ds, type="climatology")
        out = ds[["SA", "CT", "sigma0"]]
        out = out.assign_coords(LONGITUDE=np.mod(out["LONGITUDE"], 360.0))
        out = out.sortby("LONGITUDE")
        out = out.transpose("PRESSURE", "LATITUDE", "LONGITUDE", "TIME")
        out.load().to_netcdf(args.output, mode="w", format="NETCDF4")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
