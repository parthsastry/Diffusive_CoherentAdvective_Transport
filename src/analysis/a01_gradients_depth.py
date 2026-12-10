#!/usr/bin/env python3
"""
Step a01 - time-mean climatology and its horizontal gradients on pressure levels.

Input : data/Argo_RG_Climatology/ArgoClim_Monthly-depthGridded.nc      (p05)
Output: data/Argo_RG_Climatology/ArgoClim_Avgd-gradientsDepthGridded.nc

Compute horizontal gradients of Absolute Salinity (SA)
and Conservative Temperature (CT) on pressure surfaces using
forward differences so the gradients live on grid faces
(see eddydiff.grid.staggered_gradients). sigma0 of the time-mean SA/CT is
added for the sigma0 -> depth remapping in a05.
"""

from __future__ import annotations

import numpy as np
import xarray as xr
import gsw_xarray as gsw

from eddydiff import paths
from eddydiff.grid import (
    lat_faces,
    lon_faces,
    staggered_gradients,
)

DATA_IN = paths.RG_MONTHLY_DEPTH
DATA_OUT = paths.RG_GRADIENTS_DEPTH


def main():

    ds = xr.open_dataset(DATA_IN).load()
    ds = ds.mean("TIME") if "TIME" in ds.dims else ds
    ds = ds.sortby("LONGITUDE")

    lat = ds["LATITUDE"].values
    lon = ds["LONGITUDE"].values

    dlat_deg = np.diff(lat)[0]
    dlon_deg = np.diff(lon)[0]

    lon_u = lon_faces(lon)
    lat_v = lat_faces(lat)

    SA = ds["SA"].transpose("PRESSURE", "LATITUDE", "LONGITUDE").values
    CT = ds["CT"].transpose("PRESSURE", "LATITUDE", "LONGITUDE").values

    dSA_dx, dSA_dy = staggered_gradients(SA, lat, dlat_deg, dlon_deg)
    dCT_dx, dCT_dy = staggered_gradients(CT, lat, dlat_deg, dlon_deg)

    out = xr.Dataset(
        {
            "SA": (("PRESSURE", "LATITUDE", "LONGITUDE"), SA),
            "CT": (("PRESSURE", "LATITUDE", "LONGITUDE"), CT),
            "dSA_dx": (("PRESSURE", "LATITUDE", "LONGITUDE_U"), dSA_dx),
            "dCT_dx": (("PRESSURE", "LATITUDE", "LONGITUDE_U"), dCT_dx),
            "dSA_dy": (("PRESSURE", "LATITUDE_V", "LONGITUDE"), dSA_dy),
            "dCT_dy": (("PRESSURE", "LATITUDE_V", "LONGITUDE"), dCT_dy),
        },
        coords={
            "PRESSURE": ds["PRESSURE"],
            "LATITUDE": ("LATITUDE", lat),
            "LONGITUDE": ("LONGITUDE", lon),
            "LATITUDE_V": ("LATITUDE_V", lat_v),
            "LONGITUDE_U": ("LONGITUDE_U", lon_u),
        },
    )
    out["sigma0"] = gsw.sigma0(out["SA"], out["CT"])
    out.attrs["description"] = (
        "SA/CT and edge-centred gradients on pressure surfaces."
    )
    out.attrs["units"] = (
        "SA: g/kg, CT: degC, dSA_d(x/y): g/kg/m, "
        "dCT_d(x/y): g/kg/m, sigma0: kg/m³"
    )
    out = out.sortby("LONGITUDE_U")
    out.to_netcdf(DATA_OUT)


if __name__ == "__main__":
    main()
