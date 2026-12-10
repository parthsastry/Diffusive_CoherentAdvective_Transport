#!/usr/bin/env python3
"""
Figs. 2 & 3 (eddy depth 500 m) and Figs. S13 & S14 (eddy depth 1000 m) -
salt and heat deposition per unit area: (A) diffusive, (B) coherent advective.

Inputs: data/transportEstimates/{diffusive,advective}Deposition-{D}m.nc  (a06, a07)
Output: --eddy-depth 500  -> fig/paper/Fig2_salt_deposition_500m.png,
                             fig/paper/Fig3_heat_deposition_500m.png
        --eddy-depth 1000 -> fig/paper/supplementary/FigS13_salt_deposition_1000m.png,
                             fig/paper/supplementary/FigS14_heat_deposition_1000m.png
"""

from __future__ import annotations

import argparse

import xarray as xr
from matplotlib import colors

from eddydiff import paths
from eddydiff.grid import cell_area
from eddydiff.plotting import SECONDS_PER_YEAR, plot_deposition_pair

GRID_DEG = 2.5


def load(eddy_depth: float) -> tuple[xr.Dataset, xr.Dataset]:
    diff = xr.open_dataset(paths.diffusive_deposition(eddy_depth)).load()
    adv = xr.open_dataset(paths.advective_deposition(eddy_depth)).load()
    return diff, adv


def per_area(transport: xr.DataArray) -> xr.DataArray:
    """Per-cell transport (kg/s or W) -> per unit area; zero cells -> NaN."""
    area = cell_area(transport["lat"].values, GRID_DEG, GRID_DEG)
    return transport.where(transport != 0) / area[:, None]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--eddy-depth", type=float, default=500.0,
                        help="500 for Figs. 2-3 (default), 1000 for Figs. S13-S14.")
    args = parser.parse_args()
    depth = args.eddy_depth
    diff, adv = load(depth)
    main_text = depth == 500.0
    tag = f"{int(depth)}m"
    names = (
        (f"Fig2_salt_deposition_{tag}.png", f"Fig3_heat_deposition_{tag}.png")
        if main_text else
        (f"FigS13_salt_deposition_{tag}.png", f"FigS14_heat_deposition_{tag}.png")
    )

    # Salt (kg yr^-1 m^-2)
    salt_diff = per_area(diff["salt_transport"]) * SECONDS_PER_YEAR
    salt_adv = per_area(adv["adv_salt_transport"]) * SECONDS_PER_YEAR
    out = paths.fig_path(names[0], supplementary=not main_text)
    plot_deposition_pair(
        diff["lon"], diff["lat"], salt_diff, adv["lon"], adv["lat"], salt_adv,
        norm_diff=colors.AsinhNorm(linear_width=2e2, vmin=-2e3, vmax=2e3),
        norm_adv=colors.AsinhNorm(linear_width=2e1, vmin=-2e2, vmax=2e2),
        cmap="BrBG",
        cbar_label=r"Salt Deposition per unit Area (kg $\text{yr}^{-1} \, \text{m}^{-2}$)",
        quantity="Salt", out=out,
    )
    print(f"Wrote {out}")

    # Heat (W m^-2)
    ticks = [-1e4, -5e3, -1e3, -5e2, 0, 5e2, 1e3, 5e3, 1e4]
    out = paths.fig_path(names[1], supplementary=not main_text)
    plot_deposition_pair(
        diff["lon"], diff["lat"], per_area(diff["heat_transport"]),
        adv["lon"], adv["lat"], per_area(adv["adv_heat_transport"]),
        norm_diff=colors.AsinhNorm(linear_width=500, vmin=-1000, vmax=1000),
        norm_adv=colors.AsinhNorm(linear_width=50, vmin=-100, vmax=100),
        cmap="bwr",
        cbar_label=r"Heat Deposition per Unit Area (W $\text{m}^{-2}$)",
        quantity="Heat", out=out,
        ticks_diff=ticks, ticks_adv=[t / 10 for t in ticks],
    )
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
