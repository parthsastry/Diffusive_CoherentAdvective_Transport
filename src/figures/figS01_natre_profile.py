#!/usr/bin/env python3
"""
Fig. S1 - diffusivity profile in the NATRE region (~25 N, 28 W) compared with
Cole et al. (2015), Groeskamp et al. (2020) and tracer-release / float
estimates from earlier experiments.

Inputs: data/diffDataEddy-depthGridded.nc                                 (a05)
        data/externalDiffusivityData/diffData-Cole2015/ArgoTS_eddydiffusivity_20052015_3deg.nc
        data/externalDiffusivityData/diffData-Groeskamp2020/WOA18_K.mat
Output: fig/paper/supplementary/FigS01_NATRE_profile.png

Shading:
All three estimates are taken over the NATRE study region, NaN-aware so that
missing bins/levels are skipped:
* this study    median of the 2.5-degree bins in 23-29 N, 323.5-344.5 E (3 x 9 bins),
                shaded over the interquartile range (robust to a few very large bins)
* Cole 2015     mean +/- standard deviation of the 3-degree bins in the same box
* Groeskamp     mean +/- standard deviation of the WOA18 points in 20.5-29.5 N,
                320.5-344.5 E
"""

from __future__ import annotations

import warnings

import h5py
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from eddydiff import paths
from eddydiff.plotting import use_style

NATRE_BOX = {"lat": (23.0, 29.0), "lon": (323.5, 344.5)}       # this study
COLE_BOX = NATRE_BOX
GROESKAMP_BOX = {"lat": (20.5, 29.5), "lon": (320.5, 344.5)}

# Earlier NATRE-region estimates: (kappa, depth, xerr, marker, label, colour)
POINT_ESTIMATES = [
    (1100, 250, 300, "X", "Joyce et al. 1998", None),
    (1000, 300, 500, "v", "Ledwell et al. 1998", None),
    (500, 350, [[250], [300]], "o", "Jenkins 1987", None),
    (850, 500, 350, "s", "Jenkins 1998", None),
    (500, 800, [[200], [300]], "p", "Armi and Stommel 1983", "magenta"),
    (350, 1100, [[20], [30]], "+", "Spall et al. 1983", "cyan"),
]


def box_mean_std(box: np.ndarray, axis) -> tuple[np.ndarray, np.ndarray]:
    """NaN-aware mean and standard deviation (all-NaN levels stay NaN)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmean(box, axis=axis), np.nanstd(box, axis=axis)


def this_study():
    with xr.open_dataset(paths.kappa_depth("Eddy")) as ds:
        lon = np.mod(ds["lon"], 360.0)
        inside = ((ds["lat"] >= NATRE_BOX["lat"][0]) & (ds["lat"] <= NATRE_BOX["lat"][1]),
                  (lon >= NATRE_BOX["lon"][0]) & (lon <= NATRE_BOX["lon"][1]))
        box = ds["kappaH"].isel(lat=inside[0].values, lon=inside[1].values)
        box = box.transpose("depth", "lat", "lon").load()
        depth = ds["depth"].values
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        q25, median, q75 = np.nanpercentile(box.values, [25, 50, 75], axis=(1, 2))
    return depth, median, q25, q75


def cole2015():
    with xr.open_dataset(paths.COLE2015_3DEG, decode_timedelta=False) as ds:
        lat = ds["latitude"].values
        lon = ds["longitude"].values
        ilat = np.flatnonzero((lat >= COLE_BOX["lat"][0]) & (lat <= COLE_BOX["lat"][1]))
        ilon = np.flatnonzero((lon >= COLE_BOX["lon"][0]) & (lon <= COLE_BOX["lon"][1]))
        box = ds["diffusivity"].isel(lat=ilat, lon=ilon).values   # (lat, lon, depth)
        depth = ds["depth"].values
    return (depth, *box_mean_std(box, axis=(0, 1)))


def groeskamp2020():
    with h5py.File(paths.GROESKAMP2020, "r") as f:
        g = f["WOA18_K"]
        K = g["K_WOA"][()]                       # (z, y, x)
        z = g["z"][()].ravel()
        y = g["y"][()].ravel()
        x = g["x"][()].ravel()
    iy = (y >= GROESKAMP_BOX["lat"][0]) & (y <= GROESKAMP_BOX["lat"][1])
    ix = (x >= GROESKAMP_BOX["lon"][0]) & (x <= GROESKAMP_BOX["lon"][1])
    box = K[:, iy][:, :, ix]
    return (z, *box_mean_std(box, axis=(1, 2)))


def main() -> None:
    depth, kappa, kappa_q25, kappa_q75 = this_study()
    cole_z, cole_k, cole_sd = cole2015()
    gk_z, gk_k, gk_sd = groeskamp2020()

    use_style()
    fig, ax = plt.subplots(1, 1, figsize=(10, 10))
    ax.plot(kappa, depth, linewidth=2, label="This study", color="blue")
    ax.plot(cole_k, cole_z, label="Cole et al. 2015", color="green")
    ax.plot(gk_k, gk_z, label="Groeskamp et al. 2020", color="orange")
    for k, z, xerr, marker, label, colour in POINT_ESTIMATES:
        kw = {"color": colour} if colour else {}
        ax.errorbar([k], [z], xerr=np.array(xerr) if isinstance(xerr, list) else xerr,
                    fmt=marker, label=label, **kw)

    ax.fill_betweenx(depth, kappa_q25, kappa_q75, color="blue", alpha=0.2)   # IQR
    ax.fill_betweenx(cole_z, cole_k - cole_sd, cole_k + cole_sd, color="green", alpha=0.2)
    ax.fill_betweenx(gk_z, gk_k - gk_sd, gk_k + gk_sd, color="orange", alpha=0.2)

    ax.legend(fontsize=20, loc="lower right")
    ax.tick_params(axis="both", labelsize=20)
    ax.set_xlabel(r"$\kappa_\rho$ (m$^2$ s$^{-1}$)", fontsize=24)
    ax.set_ylabel("Depth (m)", fontsize=24)
    ax.set_xlim([-200, 5000])
    ax.set_ylim([-50, 2000])
    ax.invert_yaxis()
    ax.set_title("NATRE", fontsize=32)

    out = paths.fig_path("FigS01_NATRE_profile.png", supplementary=True)
    fig.savefig(out)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
