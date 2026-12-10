#!/usr/bin/env python3
"""
Fig. S15 - mean |S'| (local anomaly) and |S'_eddy| (eddy-track anomaly) at
sigma_theta = 27.0 as a function of the cast's distance from the eddy centre
(in units of the eddy effective radius), with exponential fits
a exp(-c x) + d. Only casts inside eddies are used.

Input : data/Argo_profileData/FullGlobe_profileAnomalies_v2.nc            (a03)
Output: fig/paper/supplementary/FigS15_anomaly_vs_distance.png
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.patches import Rectangle
from scipy.optimize import curve_fit

from eddydiff import paths
from eddydiff.plotting import use_style

SIGMA = 27.0
DIST_BINS = np.arange(0, 1.4, 0.01)
Y_TOP = 0.045          # top of the shaded inside/outside-eddy boxes (g/kg)


def func(x, a, c, d):
    return a * np.exp(-c * x) + d


def main() -> None:
    # Read only one sigma0 level and the per-cast variables (the file is ~50 GB)
    with xr.open_dataset(paths.PROFILE_ANOMALIES) as ds:
        level = ds[["localAnomaly", "eddyAnomaly"]].sel(sigma0=SIGMA, method="nearest")
        level = level.reset_coords(drop=True).load()
        rotation = ds["eddy_rotation"].load()
        dist = ds["distEddyCenter"].load()

    inside = (rotation != 0).values
    anomalies = abs(level.isel(casts=inside))
    dist = dist.isel(casts=inside)
    centres = (DIST_BINS[:-1] + DIST_BINS[1:]) / 2
    binned = anomalies.groupby_bins(dist, DIST_BINS, labels=centres).mean()
    binned = binned.reindex({"distEddyCenter_bins": centres})
    local = binned["localAnomaly"].values
    eddy = binned["eddyAnomaly"].values
    ok = np.isfinite(local) & np.isfinite(eddy)

    popt_local, _ = curve_fit(func, centres[ok], local[ok], p0=(1, 2, 0.03), maxfev=20000)
    popt_eddy, _ = curve_fit(func, centres[ok], eddy[ok], p0=(1, -1, 0.012), maxfev=20000)
    print(f"local fit a, c, d = {popt_local}")
    print(f"eddy  fit a, c, d = {popt_eddy}")

    x = np.arange(0, 1.4, 0.0001)
    use_style()
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.scatter(centres, local, s=50, color="palegreen", label=r"$|S'| = |S - \{S\}|$")
    ax.scatter(centres, eddy, s=50, color="salmon",
               label=r"$|S'_\text{eddy}| = |S - \{S\}_\text{eddy}|$")
    ax.plot(x, func(x, *popt_local), color="green", label="Local salinity anomaly trend")
    ax.plot(x, func(x, *popt_eddy), color="red", label="Eddy salinity anomaly trend")
    ax.set_xlabel("Normalized distance from eddy center", fontsize=24)
    ax.set_ylabel(r"$|S^\prime|$ (g kg$^{-1}$)", fontsize=24)
    ax.tick_params(axis="both", labelsize=24)
    # x: frozen on the data so the shaded boxes do not stretch it.
    # y: the extent of the shaded boxes (0 to Y_TOP). This clips one point: the
    # first local-anomaly bin (d < 0.01 R, about 0.057 g/kg). It is still used in the fit.
    ax.set_xlim(ax.get_xlim())
    ax.set_ylim(0, Y_TOP)
    ax.add_patch(Rectangle((0, 0), 1, Y_TOP, alpha=0.2, color="red"))
    ax.add_patch(Rectangle((1, 0), 1, Y_TOP, alpha=0.2, color="green"))
    ax.legend(fontsize=22)

    out = paths.fig_path("FigS15_anomaly_vs_distance.png", supplementary=True)
    fig.savefig(out)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
