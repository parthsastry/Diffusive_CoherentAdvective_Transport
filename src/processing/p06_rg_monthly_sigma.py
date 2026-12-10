#!/usr/bin/env python3
"""
Step p06 - monthly Roemmich-Gilson climatology on sigma0 surfaces.

Input : data/Argo_RG_Climatology/ArgoClim_Monthly-depthGridded.nc      (p05)
Output: data/Argo_RG_Climatology/ArgoClim_Monthly-sigmaGridded.nc

Every monthly SA and CT profile is linearly interpolated from pressure onto
uniform sigma0 levels 20.00, 20.02, ..., 29.98 kg m^-3 (500 levels); the
pressure of each sigma0 surface is stored as 'pres'. Targets outside the
profile's density range are NaN. The result is ordered
(sigma0, LATITUDE, LONGITUDE, TIME) with longitudes on 0-360 E.

The interpolation kernel is the one in the former processing/densityGrid.py
(applied per month instead of to the time mean), and the final reordering
is the former processing/dsSort.py.

AUTHOR: Parth Sastry
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import xarray as xr

from eddydiff import paths

SIGMA0_GRID = np.arange(20.0, 30.0, 0.02)


def _interp_profile_to_density(
    values: np.ndarray,
    sigma_source: np.ndarray,
    sigma_target: np.ndarray,
) -> np.ndarray:
    """1D interpolation of one profile from source sigma to target sigma."""
    mask = np.isfinite(values) & np.isfinite(sigma_source)
    if mask.sum() < 2:
        return np.full(sigma_target.shape, np.nan, dtype=float)

    x = sigma_source[mask]
    y = values[mask]

    order = np.argsort(x)
    x = x[order]
    y = y[order]

    x_unique, uniq_idx = np.unique(x, return_index=True)
    y_unique = y[uniq_idx]
    if x_unique.size < 2:
        return np.full(sigma_target.shape, np.nan, dtype=float)

    return np.interp(sigma_target, x_unique, y_unique, left=np.nan, right=np.nan)


def to_sigma(da: xr.DataArray, sigma: xr.DataArray) -> xr.DataArray:
    return xr.apply_ufunc(
        _interp_profile_to_density,
        da,
        sigma,
        SIGMA0_GRID,
        input_core_dims=[["PRESSURE"], ["PRESSURE"], ["sigma0"]],
        output_core_dims=[["sigma0"]],
        vectorize=True,
        dask="parallelized",
        output_dtypes=[float],
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--input", type=Path, default=paths.RG_MONTHLY_DEPTH)
    parser.add_argument("--output", type=Path, default=paths.RG_MONTHLY_SIGMA)
    args = parser.parse_args()

    with xr.open_dataset(args.input) as ds:
        ds = ds.load()
        pressure = ds["PRESSURE"].astype(float).broadcast_like(ds["sigma0"])
        out = xr.Dataset(
            {
                "SA": to_sigma(ds["SA"], ds["sigma0"]),
                "CT": to_sigma(ds["CT"], ds["sigma0"]),
                "pres": to_sigma(pressure, ds["sigma0"]),
            },
            coords={"sigma0": SIGMA0_GRID},
        )
        out["pres"].attrs["long_name"] = "Pressure corresponding to potential density"
        out["sigma0"].attrs["long_name"] = "Potential density"

    # Former processing/dsSort.py
    out = out.transpose("sigma0", "LATITUDE", "LONGITUDE", "TIME")
    out = out.assign_coords(LONGITUDE=out.LONGITUDE % 360)
    out = out.sortby("LONGITUDE")
    out.to_netcdf(args.output)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
