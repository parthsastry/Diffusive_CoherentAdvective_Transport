#!/usr/bin/env python3
"""
Figs. S9-S12 - example 180-day GLED Lagrangian eddy (Leeuwin Current region).

S9   eddy-centre track coloured by days since formation
S10  salinity (SA), S11 temperature (CT), S12 sigma_theta profiles of the
     monthly climatology at the eddy's origin (formation month) and end point
     (formation + 180 days), down to 1000 m

Inputs: data/GLEDv1.0_LagrangianEddies/eddyinfo/eddy_info_180dSubset.json (p12)
        data/Argo_RG_Climatology/ArgoClim_Monthly-depthGridded.nc          (p05)
Output: fig/paper/supplementary/FigS09_lagrangian_eddy_track.png,
        FigS10_lagrangian_eddy_SA.png, FigS11_lagrangian_eddy_CT.png,
        FigS12_lagrangian_eddy_sigma0.png
"""

from __future__ import annotations

import argparse

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from eddydiff import paths
from eddydiff.plotting import plot_profile_pair, use_style

EDDY_ID = "2005-11-01_180day_000003"
DURATION_DAYS = 180
MAX_DEPTH = 1000.0


def nearest_index(values, target) -> int:
    return int(np.abs(values - target).argmin())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--eddy-id", default=EDDY_ID)
    args = parser.parse_args()

    df = pd.read_json(paths.GLED_INFO_SUBSET[DURATION_DAYS])
    row = df.loc[df["id"] == args.eddy_id].iloc[0]

    ds = xr.open_dataset(paths.RG_MONTHLY_DEPTH)   # read lazily: two columns only
    ds = ds.sel(PRESSURE=ds["PRESSURE"].values[ds["PRESSURE"].values <= MAX_DEPTH])
    lon_values = ds["LONGITUDE"].values      # 0-360 E
    lat_values = ds["LATITUDE"].values
    time_values = ds["TIME"].values
    depth_grid = ds["PRESSURE"].values

    start_time = np.datetime64(pd.Timestamp(row["date_start"]))
    end_time = start_time + np.timedelta64(DURATION_DAYS, "D")

    def column(lon, lat, time):
        sel = dict(
            LONGITUDE=nearest_index(lon_values, lon % 360.0),
            LATITUDE=nearest_index(lat_values, lat),
            TIME=nearest_index(time_values, time),
        )
        return {v: ds[v].isel(sel).values for v in ("SA", "CT", "sigma0")}

    start = column(row["center_lon"][0], row["center_lat"][0], start_time)
    end = column(row["center_lon"][-1], row["center_lat"][-1], end_time)
    ds.close()

    # --- S9: track ----------------------------------------------------------
    use_style()
    obs_days = [10 * i for i in range(len(row["center_lat"]))]
    eddy_lat = row["center_lat"]
    eddy_lon = [(lon + 180) % 360 - 180 for lon in row["center_lon"]]
    fig, ax = plt.subplots(figsize=(10, 10), subplot_kw={"projection": ccrs.PlateCarree()})
    sc = ax.scatter(eddy_lon, eddy_lat, s=30, c=obs_days, cmap="magma_r",
                    transform=ccrs.PlateCarree())
    cbar = plt.colorbar(sc, pad=0.02, shrink=0.6)
    cbar.ax.tick_params(width=0.4, labelsize=24)
    cbar.set_label("Days since " + str(row["date_start"])[:10], fontsize=24, labelpad=10)
    ax.coastlines()
    ax.add_feature(cfeature.LAND, facecolor="lightgray")
    gl = ax.gridlines(draw_labels=True)
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": 20}
    gl.ylabel_style = {"size": 20}
    mean_lat = np.mean(eddy_lat)
    centre_lon = eddy_lon[9]
    ax.set_ylim([mean_lat - 10, mean_lat + 10])
    ax.set_xlim([centre_lon - 10, centre_lon + 10])
    fig.savefig(paths.fig_path("FigS09_lagrangian_eddy_track.png", supplementary=True))
    plt.close(fig)

    # --- S10-S12: profiles at origin and end ---------------------------------
    plot_profile_pair(start["SA"], end["SA"], depth_grid, "Absolute Salinity (g/kg)",
                      "Salinity", paths.fig_path("FigS10_lagrangian_eddy_SA.png", True))
    plot_profile_pair(start["CT"], end["CT"], depth_grid,
                      r"Conservative Temperature ($^\circ C$)", "Temperature",
                      paths.fig_path("FigS11_lagrangian_eddy_CT.png", True))
    plot_profile_pair(start["sigma0"], end["sigma0"], depth_grid,
                      r"Potential Density ($\sigma_\theta$)", "Density",
                      paths.fig_path("FigS12_lagrangian_eddy_sigma0.png", True))
    print("Wrote Figs. S9-S12")


if __name__ == "__main__":
    main()
