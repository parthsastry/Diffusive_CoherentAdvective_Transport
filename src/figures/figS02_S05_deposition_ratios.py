#!/usr/bin/env python3
"""
Figs. S2-S5 - ratio of coherent advective to diffusive deposition
(eddy depth 500 m): maps (S2 salt, S4 heat) and log-normal fits of the
ratio distribution (S3 salt, S5 heat).

Inputs: data/transportEstimates/{diffusive,advective}Deposition-500.0m.nc
Output: fig/paper/supplementary/FigS02_salt_ratio_map.png,
        FigS03_salt_ratio_pdf.png, FigS04_heat_ratio_map.png,
        FigS05_heat_ratio_pdf.png
The fitted mu, sigma and the fraction of cells with ratio > 1 are printed
(quoted in the supplementary text).
"""

from __future__ import annotations

import argparse

import xarray as xr

from eddydiff import paths
from eddydiff.plotting import plot_lognormal_fit, plot_ratio_map


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--eddy-depth", type=float, default=500.0)
    args = parser.parse_args()

    diff = xr.open_dataset(paths.diffusive_deposition(args.eddy_depth)).load()
    adv = xr.open_dataset(paths.advective_deposition(args.eddy_depth)).load()

    cases = [
        ("Salt", "salt_transport", "adv_salt_transport", "FigS02_salt_ratio_map.png",
         "FigS03_salt_ratio_pdf.png"),
        ("Heat", "heat_transport", "adv_heat_transport", "FigS04_heat_ratio_map.png",
         "FigS05_heat_ratio_pdf.png"),
    ]
    for name, dvar, avar, map_name, pdf_name in cases:
        ratio = (abs(adv[avar]) / abs(diff[dvar])).where(diff[dvar] != 0)
        plot_ratio_map(ratio, f"{name} Deposition Ratio",
                       paths.fig_path(map_name, supplementary=True))
        stats = plot_lognormal_fit(ratio.values, f"{name} Deposition Ratio Distribution Fitting",
                                   paths.fig_path(pdf_name, supplementary=True))
        print(f"{name}: mu = {stats['mu']:.2f}, sigma = {stats['sigma']:.2f}, "
              f"fraction > 1 = {stats['fraction_above_1']:.2f} (n = {stats['n']})")


if __name__ == "__main__":
    main()
