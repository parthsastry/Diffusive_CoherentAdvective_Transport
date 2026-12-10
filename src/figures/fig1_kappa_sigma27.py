#!/usr/bin/env python3
"""
Fig. 1 - global map of the in-eddy diffusivity kappa_rho,eddy on a density
surface, with an inset of the ratio kappa_rho,eddy / kappa_rho,Cole.

Inputs: data/diffDataEddy-densityGridded.nc, data/diffDataCole-densityGridded.nc (a04)
Output: fig/paper/Fig1_kappa_sigma27.0.png  (other levels: --sigma 25.0 26.5 ...)
"""

from __future__ import annotations

import argparse

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib import colors

from eddydiff import paths
from eddydiff.plotting import PC, style_geoaxes, use_style


def load_level(method: str, sigma: float) -> xr.DataArray:
    with xr.open_dataset(paths.kappa_sigma(method)) as ds:
        da = ds["kappaH"].sel(sigma0=sigma, method="nearest").load()
    # Plot on -180..180 so the map is continuous across the dateline
    da = da.assign_coords(lon=((da.lon + 180) % 360) - 180).sortby("lon")
    return da


def plot(sigma: float) -> None:
    eddy = load_level("Eddy", sigma)
    cole = load_level("Cole", sigma)
    ratio = (eddy / cole).transpose("lat", "lon")   # identical 2.5-degree grids

    use_style()
    fig, axm = plt.subplots(figsize=(16, 12), subplot_kw={"projection": PC})
    axi = axm.inset_axes([.45, .65, .45, .35], projection=PC)

    mesh = axm.pcolormesh(eddy.lon, eddy.lat, eddy.transpose("lat", "lon"),
                          cmap="plasma", norm=colors.LogNorm(vmin=1e2, vmax=1e4),
                          transform=PC, shading="nearest")
    cbarm = fig.colorbar(mesh, ax=axm, orientation="horizontal", pad=0.05,
                         fraction=0.04, shrink=0.7, extend="both")
    cbarm.set_label(r"$\kappa_{\rho ,\, \text{eddy}}$ (m$^2$ s$^{-1}$)", fontsize=24)
    cbarm.ax.tick_params(width=0.4, labelsize=24, pad=10)

    rmesh = axi.pcolormesh(ratio.lon, ratio.lat, ratio, cmap="coolwarm",
                           norm=colors.LogNorm(vmin=1e-1, vmax=1e1),
                           transform=PC, shading="nearest")
    cbari = fig.colorbar(rmesh, ax=axi, orientation="horizontal", extend="both",
                         location="top", shrink=0.7, pad=0.01, fraction=0.65)
    cbari.set_label(r"$\kappa_{\rho ,\, \text{eddy}} / \kappa_{\rho ,\, \text{Cole}}$",
                    fontsize=16, labelpad=10)

    for ax in (axm, axi):
        gl = style_geoaxes(ax, labelsize=20, global_extent=False)
        ax.set_extent([-180, 180, -90, 90], crs=ccrs.PlateCarree())
        if ax is axi:
            gl.right_labels = gl.bottom_labels = gl.left_labels = False

    axm.text(0, 1.1, r"$\sigma_\theta = $" + f"{sigma:.1f}" + r" kg m$^{-3}$",
             transform=axm.transAxes, fontsize=32, fontweight="bold", va="top")
    out = paths.fig_path(f"Fig1_kappa_sigma{sigma:.1f}.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"Wrote {out}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sigma", type=float, nargs="+", default=[27.0],
                        help="Density surface(s) in kg m^-3 (paper: 27.0).")
    args = parser.parse_args()
    for sigma in args.sigma:
        plot(float(np.round(sigma, 2)))


if __name__ == "__main__":
    main()
