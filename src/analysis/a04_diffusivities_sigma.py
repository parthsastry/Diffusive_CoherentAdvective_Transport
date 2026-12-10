#!/usr/bin/env python3
"""
Step a04 - eddy diffusivity kappa_H on sigma0 surfaces, inside and outside eddies.

Inputs: data/Argo_profileData/FullGlobe_profileAnomalies_v2.nc            (a03)
        data/Argo_RG_Climatology/ArgoClim_Avgd-gradientsSigmaGridded.nc   (a02)
        data/ECCO2_StateEstimate/downsampled/FullGlobe_rmsVelAnomalies.nc (p11)
Output: data/diffDataCole-densityGridded.nc  (outside eddies, local anomaly S')
        data/diffDataEddy-densityGridded.nc  (inside eddies, eddy-track anomaly S'_eddy)

    kappa_H = Gamma * L * u'_rms,   L = S'_rms / |grad S|,   Gamma = 0.16

Compute κₕ using RMS salinity anomalies and averaged staggered gradients,
following Cole et al. (2015).

We compute κₕ separately for anomalies inside and outside of eddies, utilizing
the separately computed salinity anomalies in each case.

RMS anomalies are binned in 2.5° latitude and longitude bins, and the
horizontal gradient is averaged over the same bins. The RMS anomaly and
averaged gradient are then used to compute a mixing length, which is multiplied
by the RMS velocity anomaly to compute κₕ.

Errors in κₕ are computed using the error in the RMS anomaly, which is
derived from the variance of the squared anomalies in each bin.
"""

from __future__ import annotations

import numpy as np
import xarray as xr
from xhistogram.xarray import histogram
from tqdm import tqdm

from eddydiff import paths

from xarray.ufuncs import abs, sqrt

# NOTE: 501 levels (20.00-30.00); the anomalies and gradients have 500
# (20.00-29.98), so the 30.00 level is filled from 29.98 by the nearest-
# neighbour selection below. Kept as is to reproduce the archived product.
SIGMA_LEVELS = np.arange(20, 30.01, 0.02)
LAT_BINS = np.arange(-65, 67.5, 2.5)
LON_BINS = np.arange(0, 360 + 2.5, 2.5)


def gradient_magnitude(
    grad_ds: xr.Dataset,
    var: str
) -> xr.DataArray:
    """
    Compute the magnitude of the horizontal gradient of a variable
    from its staggered components in a dataset.
    """
    abs_gx = abs(grad_ds[f"d{var}_dx"])
    abs_gy = abs(grad_ds[f"d{var}_dy"])

    gx_centres = 0.5 * (
        abs_gx +
        abs_gx.roll(LONGITUDE_U=-1, roll_coords=False)
    ).rename({"LONGITUDE_U": "LONGITUDE"}).assign_coords(
        {"LONGITUDE": grad_ds["LONGITUDE"]}
    )

    gy_north = abs_gy.isel(
        LATITUDE_V=slice(1, None)
    ).rename({"LATITUDE_V": "LATITUDE"}).assign_coords(
        {"LATITUDE": grad_ds["LATITUDE"]}
    )
    gy_south = abs_gy.isel(
        LATITUDE_V=slice(0, -1)
    ).rename({"LATITUDE_V": "LATITUDE"}).assign_coords(
        {"LATITUDE": grad_ds["LATITUDE"]}
    )
    gy_centres = 0.5 * (gy_north + gy_south)

    return sqrt(gx_centres**2 + gy_centres**2)


def rms_anomaly_with_error(
    anomaly_field: xr.DataArray,
    sigma: np.floating,
) -> tuple[xr.DataArray, xr.DataArray]:

    sel = anomaly_field.sel(sigma0=sigma, method="nearest")
    valid = np.isfinite(sel)
    squared = sel.where(valid, 0.0) ** 2
    fourth_power = sel.where(valid, 0.0) ** 4

    counts = histogram(
        sel["lat"],
        sel["lon"],
        bins=[LAT_BINS, LON_BINS],
        weights=valid.astype(float),
    )

    sum_squared = histogram(
        sel["lat"],
        sel["lon"],
        bins=[LAT_BINS, LON_BINS],
        weights=squared,
    )

    sum_fourth_power = histogram(
        sel["lat"],
        sel["lon"],
        bins=[LAT_BINS, LON_BINS],
        weights=fourth_power,
    )

    mean_squared = sum_squared / counts
    mean_fourth_power = sum_fourth_power / counts

    # Variance of the squared anomalies, using an unbiased correction.
    variance_squared = (
        (mean_fourth_power - mean_squared**2)
        * counts / (counts - 1)
    )

    rms = sqrt(mean_squared)
    rms_error = sqrt(
        variance_squared / (4.0 * counts * mean_squared)
    )

    valid_bins = (counts > 1) & (mean_squared > 0)

    return (
        rms.where(valid_bins),
        rms_error.where(valid_bins),
    )


def compute_kappa(
    anomalies: xr.DataArray,
    gradients: xr.Dataset,
    vel_anoms: xr.Dataset,
    output_name: str
) -> xr.Dataset:
    """
    Compute κₕ for a given set of salinity anomalies, horizontal gradients, and
    RMS velocity anomalies, returning a dataset with κₕ and Δκₕ values for
    each latitude, longitude, and sigma level.
    """
    kappa_vals = np.full(
        (LAT_BINS.size - 1, LON_BINS.size - 1, SIGMA_LEVELS.size),
        np.nan
    )
    kappa_err_vals = np.full_like(kappa_vals, np.nan)

    grad_mag = gradient_magnitude(gradients, "SA")

    for i, sigma in enumerate(tqdm(SIGMA_LEVELS, desc=output_name)):
        rms, rms_error = rms_anomaly_with_error(anomalies, sigma)
        if rms is None:
            continue

        g = grad_mag.sel(sigma0=sigma, method="nearest").interp(
            LATITUDE=rms.lat_bin, LONGITUDE=rms.lon_bin, method="nearest"
        )
        if g.isnull().all():
            continue

        vel = vel_anoms.sel(sigma0=sigma, method="nearest").interp(
            LATITUDE_T=rms.lat_bin, LONGITUDE_T=rms.lon_bin, method="nearest"
        )
        mixing_length = rms / g
        mixing_length_m = mixing_length
        kappa = mixing_length_m * vel["rmsVelAnom"] * 0.16
        kappa_err = kappa * rms_error / rms

        kappa_vals[:, :, i] = kappa.values
        kappa_err_vals[:, :, i] = kappa_err.values

    return xr.Dataset(
        {output_name: (("lat", "lon", "sigma0"), kappa_vals),
         f"{output_name}_error": (("lat", "lon", "sigma0"), kappa_err_vals)},
        coords={
            "lat": (LAT_BINS[:-1] + LAT_BINS[1:]) / 2,
            "lon": (LON_BINS[:-1] + LON_BINS[1:]) / 2,
            "sigma0": SIGMA_LEVELS,
        },
        attrs={"units": "m² s⁻¹"},
    )


def main():

    gradients = xr.open_dataset(paths.RG_GRADIENTS_SIGMA)
    vel_anoms = xr.open_dataset(paths.ECCO2_RMS_VEL)
    anomalies = xr.open_dataset(paths.PROFILE_ANOMALIES)
    anomalies = anomalies.assign_coords(lon=(lambda ds: np.mod(ds.lon, 360.0)))

    outside = anomalies["localAnomaly"].where(
        anomalies["eddy_rotation"] == 0, drop=True)
    inside = anomalies["eddyAnomaly"].where(
        anomalies["eddy_rotation"] != 0, drop=True)

    kappa_cole = compute_kappa(outside, gradients, vel_anoms, "kappaH")
    kappa_eddy = compute_kappa(inside, gradients, vel_anoms, "kappaH")

    kappa_cole.to_netcdf(paths.kappa_sigma("Cole"))
    kappa_eddy.to_netcdf(paths.kappa_sigma("Eddy"))


if __name__ == "__main__":
    main()
