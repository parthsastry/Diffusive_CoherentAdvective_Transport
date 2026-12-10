#!/usr/bin/env python3
"""
Step a05 - remap kappa_H from sigma0 surfaces to depth levels.

Inputs: data/diffData{Cole,Eddy}-densityGridded.nc                      (a04)
        data/Argo_RG_Climatology/ArgoClim_Avgd-gradientsDepthGridded.nc (a01)
Output: data/diffData{Cole,Eddy}-depthGridded.nc

In every 2.5-degree bin, kappa_H(sigma0) and its error are linearly
interpolated to the time-mean sigma0(p) profile of the nearest 1-degree
climatology column (pressure in dbar is used as depth in m). Values outside
the bin's sampled density range are NaN.

Output schema: kappaH, kappaH_error (lat, lon, depth) with depth a proper
dimension coordinate (58 levels, 2.5-1975 m).
"""
from __future__ import annotations
from tqdm import tqdm
import xarray as xr
import numpy as np

from eddydiff import paths


def remap_file(
    kappa_path: str,
    clim_path: str,
    output_path: str
) -> None:
    """
    Remap κₕ from σ₀ surfaces to the climatology depth grid.
    """
    clim = xr.open_dataset(clim_path)
    sigma_depth = clim["sigma0"]
    kappa = xr.open_dataset(kappa_path)
    # sigma0 levels of kappa_H as written by a04 (20.00, 20.02, ..., 30.00)
    SIGMA_LEVELS = kappa["sigma0"].values

    kappaH_depth = np.full(
        (kappa["lat"].size, kappa["lon"].size, clim["PRESSURE"].size),
        np.nan
    )
    kappaH_error_depth = np.full_like(kappaH_depth, np.nan)

    for lat in tqdm(range(kappa["lat"].size), desc="Remapping"):
        for lon in range(kappa["lon"].size):
            kappaH_depth[lat, lon, :] = np.interp(
                sigma_depth.interp(
                    LATITUDE=kappa["lat"].values[lat],
                    LONGITUDE=kappa["lon"].values[lon],
                    method="nearest"
                ),
                SIGMA_LEVELS,
                kappa["kappaH"].isel(lat=lat, lon=lon).values,
                left=np.nan,
                right=np.nan
            )
            kappaH_error_depth[lat, lon, :] = np.interp(
                sigma_depth.interp(
                    LATITUDE=kappa["lat"].values[lat],
                    LONGITUDE=kappa["lon"].values[lon],
                    method="nearest"
                ),
                SIGMA_LEVELS,
                kappa["kappaH_error"].isel(lat=lat, lon=lon).values,
                left=np.nan,
                right=np.nan
            )

    remapped = xr.Dataset(
        {
            "kappaH": (
                ("lat", "lon", "depth"),
                kappaH_depth
            ),
            "kappaH_error": (
                ("lat", "lon", "depth"),
                kappaH_error_depth
            ),
        },
        coords={
            "lat": kappa["lat"],
            "lon": kappa["lon"],
            # depth as its own dimension coordinate (values = PRESSURE)
            "depth": (
                "depth", clim["PRESSURE"].values, clim["PRESSURE"].attrs
            ),
        },
    )
    remapped.attrs["units"] = "m² s⁻¹"
    remapped.to_netcdf(output_path)


def main():
    for method in paths.KAPPA_METHODS:
        remap_file(
            str(paths.kappa_sigma(method)),
            str(paths.RG_GRADIENTS_DEPTH),
            str(paths.kappa_depth(method)),
        )


if __name__ == "__main__":
    main()
