#!/usr/bin/env python3
"""
Figs. S6-S8 - worked example of the eddy-track anomaly for Argo cast
19209065 (eastern tropical Pacific, inside a META3.2 anticyclone).

S6  cast position and the eddy track before / after the cast time
S7a local climatology: monthly profiles within +/- 6 months of the cast
    and the local background {S} (1-year-smoothed climatology, a03)
S7b eddy-track climatology: monthly profiles sampled along the track up to
    the cast time and the merged eddy-track background {S}_eddy (a03)
S8  |S'| = |S - {S}| and |S'_eddy| = |S - {S}_eddy| versus sigma_theta

Inputs: data/Argo_profileData/FullGlobe_profileAnomalies_v2.nc       (a03)
        data/Argo_profileData/minimalProfileDataset.nc               (p03)
        data/Argo_RG_Climatology/ArgoClim_Monthly-sigmaGridded.nc     (p06)
        data/META3.2_DT_allsat/META3.2_DT_allsat_{Cyclonic,Anticyclonic}_long_19930101_20220209.nc
Output: fig/paper/supplementary/FigS06_cast19209065_track.png,
        FigS07a_local_climatology.png, FigS07b_eddy_climatology.png,
        FigS08_anomaly_comparison.png
"""

from __future__ import annotations

import argparse

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from eddydiff import paths
from eddydiff.plotting import use_style

CAST = 19209065


def style_profile_axes(ax, xlabel: str, xlim) -> None:
    ax.set_ylim([25, 27.8])
    ax.set_xlim(xlim)
    ax.yaxis.set_inverted(True)
    ax.set_ylabel(r"$\sigma_\theta$ (kg m$^{-3}$)", fontsize=24)
    ax.set_xlabel(xlabel, fontsize=24)
    ax.tick_params(axis="both", which="major", length=10, width=2.5, labelsize=20)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--cast", type=int, default=CAST)
    args = parser.parse_args()

    with xr.open_dataset(paths.PROFILE_ANOMALIES) as ds:
        sample = ds.sel(casts=args.cast).load()
    with xr.open_dataset(paths.PROFILES_MINIMAL) as ds:
        raw = ds[["SA", "sigma0"]].sel(casts=args.cast).load()

    cast_time = sample["time"].values
    cast_lat = float(sample["lat"])
    cast_lon = float(sample["lon"]) % 360.0
    track_id = float(sample["eddy_track"])
    atlas = paths.META_CYCLONIC if float(sample["eddy_rotation"]) > 0 else paths.META_ANTICYCLONIC
    with xr.open_dataset(atlas) as meta:
        obs = np.flatnonzero(meta["track"].values == track_id)
        eddy = meta[["longitude", "latitude", "time"]].isel(obs=obs).load()
    pre = eddy.where(eddy["time"] <= cast_time, drop=True)
    post = eddy.where(eddy["time"] > cast_time, drop=True)

    use_style()

    # --- S6: track map -----------------------------------------------------
    fig, ax = plt.subplots(figsize=(10, 10), subplot_kw={"projection": ccrs.PlateCarree()})
    lon180 = lambda lon: ((np.asarray(lon) + 180) % 360) - 180  # noqa: E731
    ax.scatter(lon180(cast_lon), cast_lat, s=300, marker="*", c="blue", label="Argo cast location")
    ax.scatter(lon180(pre["longitude"]), pre["latitude"], s=20, c="green",
               label="Eddy observations before cast time")
    ax.scatter(lon180(post["longitude"]), post["latitude"], s=20, c="red",
               label="Eddy observations after cast time")
    ax.coastlines()
    ax.add_feature(cfeature.LAND, facecolor="lightgray")
    gl = ax.gridlines(draw_labels=True)
    gl.top_labels = False
    gl.xlabel_style = {"size": 20}
    gl.ylabel_style = {"size": 20}
    ax.set_ylim([7, 22])
    ax.set_xlim([-115, -100])
    ax.legend(loc="lower center", fontsize=24)
    fig.savefig(paths.fig_path("FigS06_cast19209065_track.png", supplementary=True))
    plt.close(fig)

    # Monthly sigma-gridded climatology, cropped to the cast/track area before
    # loading (the full variable is ~47 GB)
    track_lon = np.mod(pre["longitude"].values, 360.0)
    track_lat = pre["latitude"].values
    lon_min = min(track_lon.min(), cast_lon) - 2
    lon_max = max(track_lon.max(), cast_lon) + 2
    lat_min = min(track_lat.min(), cast_lat) - 2
    lat_max = max(track_lat.max(), cast_lat) + 2
    with xr.open_dataset(paths.RG_MONTHLY_SIGMA) as clim:
        box = clim["SA"].sel(LATITUDE=slice(lat_min, lat_max),
                             LONGITUDE=slice(lon_min, lon_max)).load()
        local_clim = box.interp(LATITUDE=cast_lat, LONGITUDE=cast_lon)
        track_clim = box.interp(
            LONGITUDE=("obs", track_lon),
            LATITUDE=("obs", track_lat),
            TIME=("obs", pre["time"].values),
        ).transpose("obs", "sigma0")
    sigma = local_clim["sigma0"].values
    month = cast_time.astype("datetime64[M]")
    window = (local_clim["TIME"] > month - np.timedelta64(6, "M")) & \
             (local_clim["TIME"] <= month + np.timedelta64(6, "M"))
    local_window = local_clim.where(window, drop=True).transpose("TIME", "sigma0")

    # --- S7a: local climatology -------------------------------------------
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.plot(raw["SA"], raw["sigma0"], marker="o", c="b", label="Observed salinity profile")
    for i in range(local_window.sizes["TIME"]):
        ax.plot(local_window[i], sigma, c="gray", alpha=0.5,
                label="Climatological profiles" if i == 0 else None)
    ax.plot(sample["localBkg"], sample["sigma0"], c="red",
            label=r"Mean climatological profile - $\{S\}$")
    style_profile_axes(ax, r"Absolute Salinity $S_A$ (g/kg)", [34.6, 35.1])
    ax.legend(loc=(0.02, 0.5), fontsize=20)
    fig.savefig(paths.fig_path("FigS07a_local_climatology.png", supplementary=True))
    plt.close(fig)

    # --- S7b: eddy-track climatology --------------------------------------
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.plot(raw["SA"], raw["sigma0"], marker="o", c="b", label="Observed salinity profile")
    for i in range(track_clim.sizes["obs"]):
        ax.plot(track_clim[i], sigma, c="gray", alpha=0.5,
                label="Climatological profiles along eddy track" if i == 0 else None)
    ax.plot(sample["eddyBkg"], sample["sigma0"], c="red",
            label=r"Merged eddy track salinity profile - $\{S\}_\text{eddy}$")
    style_profile_axes(ax, r"Absolute Salinity $S_A$ (g/kg)", [34.6, 35.1])
    ax.legend(loc=(0.01, 0.49), fontsize=16)
    fig.savefig(paths.fig_path("FigS07b_eddy_climatology.png", supplementary=True))
    plt.close(fig)

    # --- S8: anomaly comparison --------------------------------------------
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.plot(np.abs(sample["localAnomaly"]), sample["sigma0"], c="r",
            label=r"Cole et al. $S' = S - \{S\}$")
    ax.plot(np.abs(sample["eddyAnomaly"]), sample["sigma0"], c="g",
            label=r"$S'_\text{eddy} = S - \{S\}_\text{eddy}$")
    style_profile_axes(ax, r"Absolute Salinity Anomaly $|S_A'|$ (g/kg)", [-0.05, 0.2])
    ax.legend(loc="lower right", fontsize=20)
    fig.savefig(paths.fig_path("FigS08_anomaly_comparison.png", supplementary=True))
    plt.close(fig)
    print("Wrote Figs. S6-S8")


if __name__ == "__main__":
    main()
