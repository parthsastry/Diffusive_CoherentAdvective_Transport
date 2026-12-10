#!/usr/bin/env python3
"""
Step a06 - diffusive deposition of salt and heat by eddy stirring.

Inputs: data/Argo_RG_Climatology/ArgoClim_Avgd-gradientsDepthGridded.nc (a01)
        data/diffDataEddy-depthGridded.nc                                (a05)
Output: data/transportEstimates/diffusiveDeposition-{EDDY_DEPTH}m.nc

Deposition = -div(-rho kappa_H grad S) integrated from the surface to the
eddy depth (likewise heat with rho c_p kappa_H grad Theta). Fluxes are
computed on the faces of the 2.5-degree kappa grid (zonally periodic, zero
meridional flux through the domain edges); climatological SA, CT and their
gradients are interpolated to that grid and missing values at the top and
bottom of each column are filled from the nearest valid level.

Variables: salt_deposition [(g/kg) kg m^-2 s^-1], heat_deposition [W m^-2],
salt_transport [kg s^-1 per cell], heat_transport [W per cell].

Usage: python a06_diffusive_deposition.py --eddy-depth 500
"""
from __future__ import annotations

import numpy as np
import xarray as xr
import argparse

import gsw

from eddydiff import paths
from eddydiff.grid import (
    cell_area,
    fill_profile_edges,
    lat_faces,
    lat_spacing_m,
    layer_thickness,
    lon_faces,
    lon_spacing_m,
)

EDDY_DEPTH = 500.0  # default; set with --eddy-depth
CP_SEAWATER = 3992.0


def fill_vertical(data: xr.DataArray) -> xr.DataArray:
    """Fill leading and trailing pressure gaps from the nearest valid depth."""
    return data.copy(data=fill_profile_edges(data.values, axis=0))


def zonal_divergence(
    flux_x: xr.DataArray,
    dx: xr.DataArray,
    lon: np.ndarray,
) -> xr.DataArray:
    """
    Compute the zonal divergence of a flux.
    flux_x is defined on east-west cell faces.
    """
    flux_x = flux_x.rename({"LONGITUDE_U": "LONGITUDE_FACE"})
    divergence = (
        flux_x - flux_x.roll(LONGITUDE_FACE=1, roll_coords=False)
    ) / dx
    return divergence.rename({"LONGITUDE_FACE": "LONGITUDE"}).assign_coords(
        LONGITUDE=lon
    )


def meridional_divergence(
    flux_y: xr.DataArray,
    dy: float,
    lat: np.ndarray,
) -> xr.DataArray:
    """
    Compute the meridional divergence of a flux.
    flux_y is defined on north-south cell faces.
    """
    flux_y = flux_y.rename({"LATITUDE_V": "LATITUDE_FACE"})
    boundary = flux_y.isel(LATITUDE_FACE=0, drop=True) * 0.0
    boundary = boundary.expand_dims(LATITUDE_FACE=[0.0])
    all_faces = xr.concat([boundary, flux_y, boundary], "LATITUDE_FACE")
    divergence = all_faces.diff("LATITUDE_FACE") / dy
    return divergence.rename({"LATITUDE_FACE": "LATITUDE"}).assign_coords(
        LATITUDE=lat
    )


def compute_deposition(
    clim: xr.Dataset,
    kappa_depth: xr.DataArray,
    eddy_depth: float = EDDY_DEPTH,
) -> xr.Dataset:
    """
    Compute the divergence of κₕ ∇S and κₕ ∇Θ over eddy depth.
    """
    lat = kappa_depth["lat"].values
    lon = kappa_depth["lon"].values
    depth = kappa_depth["depth"].values

    dlat = np.diff(lat)[0]
    dlon = np.diff(lon)[0]

    dx = lon_spacing_m(lat, dlon)
    dy = lat_spacing_m(dlat)
    dz = layer_thickness(depth)
    dz_da = xr.DataArray(dz, dims=("depth",), coords={"depth": depth})
    mask_da = xr.DataArray(
        depth <= eddy_depth, dims=("depth",), coords={"depth": depth}
    )

    pressure = xr.DataArray(
        np.broadcast_to(
            gsw.p_from_z(-depth[:, None], lat[None, :])[:, :, None],
            (depth.size, lat.size, lon.size),
        ),
        dims=("depth", "lat", "lon"),
        coords={"depth": depth, "lat": lat, "lon": lon},
    )

    clim = clim.rename({"PRESSURE": "depth"})
    target = {"LATITUDE": lat, "LONGITUDE": lon}
    sa = fill_vertical(clim["SA"].interp(target))
    ct = fill_vertical(clim["CT"].interp(target))
    rho = xr.DataArray(
        gsw.rho(sa.values, ct.values, pressure.values),
        dims=("depth", "lat", "lon"),
        coords={"depth": depth, "lat": lat, "lon": lon},
    )
    lon_face = lon_faces(lon)
    lat_face = lat_faces(lat)[1:-1]
    zonal_face_target = {"LATITUDE": lat, "LONGITUDE_U": lon_face}
    grad_SA_x = fill_vertical(clim["dSA_dx"].interp(zonal_face_target))
    grad_CT_x = fill_vertical(clim["dCT_dx"].interp(zonal_face_target))

    face_target = {"LATITUDE_V": lat_face, "LONGITUDE": lon}
    grad_SA_y = fill_vertical(clim["dSA_dy"].interp(face_target))
    grad_CT_y = fill_vertical(clim["dCT_dy"].interp(face_target))

    kappa = fill_vertical(
        kappa_depth.transpose("depth", "lat", "lon")
    )

    rho_x = xr.DataArray(
        0.5 * (rho.values + np.roll(rho.values, -1, axis=2)),
        dims=("depth", "LATITUDE", "LONGITUDE_U"),
        coords={
            "depth": depth,
            "LATITUDE": lat,
            "LONGITUDE_U": lon_face,
        },
    )
    kappa_x = xr.DataArray(
        0.5 * (kappa.values + np.roll(kappa.values, -1, axis=2)),
        dims=("depth", "LATITUDE", "LONGITUDE_U"),
        coords={
            "depth": depth,
            "LATITUDE": lat,
            "LONGITUDE_U": lon_face,
        },
    )

    rho_y = xr.DataArray(
        0.5 * (
            rho.isel(lat=slice(None, -1)).values
            + rho.isel(lat=slice(1, None)).values
        ),
        dims=("depth", "LATITUDE_V", "LONGITUDE"),
        coords={
            "depth": depth,
            "LATITUDE_V": lat_face,
            "LONGITUDE": lon,
        },
    )
    kappa_y = xr.DataArray(
        0.5 * (
            kappa.isel(lat=slice(None, -1)).values
            + kappa.isel(lat=slice(1, None)).values
        ),
        dims=("depth", "LATITUDE_V", "LONGITUDE"),
        coords={
            "depth": depth,
            "LATITUDE_V": lat_face,
            "LONGITUDE": lon,
        },
    )

    salt_flux_x = -rho_x * kappa_x * grad_SA_x
    salt_flux_y = -rho_y * kappa_y * grad_SA_y
    heat_flux_x = -rho_x * CP_SEAWATER * kappa_x * grad_CT_x
    heat_flux_y = -rho_y * CP_SEAWATER * kappa_y * grad_CT_y

    dx_da = xr.DataArray(
        dx, dims=("LATITUDE",), coords={"LATITUDE": lat}
    )
    div_salt = zonal_divergence(
        salt_flux_x, dx_da, lon
    ) + meridional_divergence(
        salt_flux_y, dy, lat
    )
    div_heat = zonal_divergence(
        heat_flux_x, dx_da, lon
    ) + meridional_divergence(
        heat_flux_y, dy, lat
    )

    salt_dep = -(div_salt * dz_da).where(mask_da).sum("depth")
    # (g/kg) per s per m² per cell
    heat_dep = -(div_heat * dz_da).where(mask_da).sum("depth")
    # (W per m² per cell)

    area = cell_area(lat, dlat, dlon)
    area_da = xr.DataArray(
        area, dims=("LATITUDE",), coords={"LATITUDE": lat}
    )
    salt_transport = salt_dep * area_da * 1e-3   # kg/s per cell
    heat_transport = heat_dep * area_da          # W per cell

    result = xr.Dataset(
        {
            "salt_deposition": salt_dep,
            "heat_deposition": heat_dep,
            "salt_transport": salt_transport,
            "heat_transport": heat_transport,
        },
        coords={"LATITUDE": lat, "LONGITUDE": lon},
        attrs={"eddy_depth": eddy_depth, "units": "kg/s, W",
               "description": "Diffusive deposition of salt and heat"},
    )
    return result.rename({"LATITUDE": "lat", "LONGITUDE": "lon"})


def main():

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--eddy-depth", type=float, default=EDDY_DEPTH,
        help="Integration depth in m (paper: 500; sensitivity: 1000).",
    )
    args = parser.parse_args()

    clim = xr.open_dataset(paths.RG_GRADIENTS_DEPTH)
    kappa = xr.open_dataset(paths.kappa_depth("Eddy"))
    kappa_h = kappa["kappaH"]
    dep = compute_deposition(clim, kappa_h, args.eddy_depth)
    paths.TRANSPORT_DIR.mkdir(parents=True, exist_ok=True)
    dep.to_netcdf(paths.diffusive_deposition(args.eddy_depth))


if __name__ == "__main__":
    main()
