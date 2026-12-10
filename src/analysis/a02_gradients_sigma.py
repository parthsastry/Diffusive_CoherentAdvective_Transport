#!/usr/bin/env python3
"""
Step a02 - time-mean climatology and its horizontal gradients on sigma0 surfaces.

Input : data/Argo_RG_Climatology/ArgoClim_Avgd-gradientsDepthGridded.nc  (a01)
Output: data/Argo_RG_Climatology/ArgoClim_Avgd-gradientsSigmaGridded.nc

Interpolate SA/CT onto uniform σ₀ levels (20.00-29.98, step 0.02), then
compute horizontal gradients on those σ-surfaces using the same face
staggering as the depth-level workflow. |grad SA| on sigma0 is the gradient
in the mixing length L = S'_rms / |grad S| (a04).
"""
from __future__ import annotations

import numpy as np
import xarray as xr
from numba import guvectorize, float64  # pyright: ignore # noqa: F401

from eddydiff import paths
from eddydiff.grid import (
    lat_faces,
    lon_faces,
    staggered_gradients,
)

DATA_IN = paths.RG_GRADIENTS_DEPTH
DATA_OUT = paths.RG_GRADIENTS_SIGMA

SIGMA_LEVELS = np.arange(20.0, 30.0, 0.02)


@guvectorize("(float64[:], float64[:], float64[:], float64[:])",
             "(n),(n),(m)->(m)", nopython=True)
def interp_sigma(profile, sigma_src, sigma_tgt, out):
    """
    1-D interpolation profile(σ_src) -> profile(σ_tgt)
    """
    mask = np.isfinite(profile) & np.isfinite(sigma_src)
    if mask.sum() < 2:
        out[:] = np.nan
        return

    x = sigma_src[mask]
    y = profile[mask]
    order = np.argsort(x)
    x_sorted = x[order]
    y_sorted = y[order]

    n = x_sorted.size
    x_clean = np.empty(n, dtype=np.float64)
    y_clean = np.empty(n, dtype=np.float64)
    unique_count = 0

    for i in range(n):
        if i == 0 or x_sorted[i] != x_sorted[i - 1]:
            x_clean[unique_count] = x_sorted[i]
            y_clean[unique_count] = y_sorted[i]
            unique_count += 1

    if unique_count < 2:
        out[:] = np.nan
        return

    x_unique = x_clean[:unique_count]
    y_unique = y_clean[:unique_count]

    for k in range(sigma_tgt.size):
        val = sigma_tgt[k]
        if val < x_unique[0] or val > x_unique[-1]:
            out[k] = np.nan
        else:
            out[k] = np.interp(val, x_unique, y_unique)


def main() -> None:

    ds = xr.open_dataset(DATA_IN).load()
    lat = ds["LATITUDE"].values
    lon = ds["LONGITUDE"].values

    sigma_target = xr.DataArray(SIGMA_LEVELS, dims=("sigma0",))

    dlat_deg = np.diff(lat)[0]
    dlon_deg = np.diff(lon)[0]

    lon_u = lon_faces(lon)
    lat_v = lat_faces(lat)

    SA_sigma = xr.apply_ufunc(
        interp_sigma,
        ds["SA"],
        ds["sigma0"],
        sigma_target,
        input_core_dims=[["PRESSURE"], ["PRESSURE"], ["sigma0"]],
        output_core_dims=[["sigma0"]],
        dask="parallelized",
        output_dtypes=[float],
    )
    CT_sigma = xr.apply_ufunc(
        interp_sigma,
        ds["CT"],
        ds["sigma0"],
        sigma_target,
        input_core_dims=[["PRESSURE"], ["PRESSURE"], ["sigma0"]],
        output_core_dims=[["sigma0"]],
        dask="parallelized",
        output_dtypes=[float],
    )

    print("Interpolated SA/CT onto σ-surfaces")

    SA_sigma = SA_sigma.transpose("sigma0", "LATITUDE", "LONGITUDE").values
    CT_sigma = CT_sigma.transpose("sigma0", "LATITUDE", "LONGITUDE").values

    dSA_dx, dSA_dy = staggered_gradients(
        SA_sigma, lat, dlat_deg, dlon_deg
    )
    dCT_dx, dCT_dy = staggered_gradients(
        CT_sigma, lat, dlat_deg, dlon_deg
    )

    print("Writing output to netCDF")

    out = xr.Dataset(
        {
            "SA": (("sigma0", "LATITUDE", "LONGITUDE"), SA_sigma),
            "CT": (("sigma0", "LATITUDE", "LONGITUDE"), CT_sigma),
            "dSA_dx": (("sigma0", "LATITUDE", "LONGITUDE_U"), dSA_dx),
            "dCT_dx": (("sigma0", "LATITUDE", "LONGITUDE_U"), dCT_dx),
            "dSA_dy": (("sigma0", "LATITUDE_V", "LONGITUDE"), dSA_dy),
            "dCT_dy": (("sigma0", "LATITUDE_V", "LONGITUDE"), dCT_dy),
        },
        coords={
            "sigma0": sigma_target,
            "LATITUDE": ("LATITUDE", lat),
            "LONGITUDE": ("LONGITUDE", lon),
            "LATITUDE_V": ("LATITUDE_V", lat_v),
            "LONGITUDE_U": ("LONGITUDE_U", lon_u),
        },
    )
    out.attrs["description"] = (
        "SA/CT and edge-centred gradients on σ-surfaces, "
        "interpolated from depth-level climatology."
    )
    out.attrs["units"] = (
        "SA: g/kg, CT: degC, dSA_d(x/y): g/kg/m, "
        "dCT_d(x/y): g/kg/m, sigma0: kg/m³"
    )
    out = out.sortby("LONGITUDE")
    out = out.sortby("LONGITUDE_U")
    out.to_netcdf(DATA_OUT)


if __name__ == "__main__":
    main()
