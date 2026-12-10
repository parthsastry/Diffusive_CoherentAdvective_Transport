"""
Shared plotting helpers for the paper figures.

All figures use the SciencePlots 'science' style, cartopy PlateCarree maps
with dashed grey gridlines, coastlines and light-grey land.
"""

from __future__ import annotations

from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import scienceplots  # noqa: E402,F401  (registers the 'science' style)
from scipy.stats import norm  # noqa: E402

PC = ccrs.PlateCarree(central_longitude=0)
SECONDS_PER_YEAR = 365 * 24 * 3600


def use_style() -> None:
    plt.style.use("science")


def style_geoaxes(
    ax,
    labelsize: int = 20,
    global_extent: bool = True,
    land_zorder: int | None = None,
    land_alpha: float = 1.0,
    coast_alpha: float = 1.0,
    show_labels: bool = True,
):
    """Apply the common map styling; returns the gridliner."""
    if global_extent:
        ax.set_extent([-179.9, 179.9, 90, -90], crs=ccrs.PlateCarree())
    gl = ax.gridlines(
        crs=PC, draw_labels=show_labels,
        linewidth=2, color="gray", alpha=0.5, linestyle="--",
    )
    ax.coastlines(alpha=coast_alpha)
    land_kw = {"facecolor": "lightgray", "alpha": land_alpha}
    if land_zorder is not None:
        land_kw["zorder"] = land_zorder
    ax.add_feature(cfeature.LAND, **land_kw)
    if show_labels:
        gl.top_labels = False
        gl.xlabel_style = {"size": labelsize}
        gl.ylabel_style = {"size": labelsize}
    return gl


def panel_label(ax, letter: str) -> None:
    ax.text(-0.1, 1.1, letter, transform=ax.transAxes,
            fontsize=32, fontweight="bold", va="top")


def plot_deposition_pair(
    lon_diff, lat_diff, field_diff,
    lon_adv, lat_adv, field_adv,
    norm_diff, norm_adv,
    cmap: str,
    cbar_label: str,
    quantity: str,
    out: Path,
    ticks_diff=None,
    ticks_adv=None,
) -> None:
    """Two-panel map: (A) diffusive and (B) coherent advective deposition."""
    use_style()
    fig, axs = plt.subplots(2, 1, figsize=(16, 12), subplot_kw={"projection": PC})
    panels = [
        (axs[0], lon_diff, lat_diff, field_diff, norm_diff, ticks_diff,
         f"Diffusive {quantity} Deposition", "A"),
        (axs[1], lon_adv, lat_adv, field_adv, norm_adv, ticks_adv,
         f"Coherent Advective {quantity} Deposition", "B"),
    ]
    for ax, lon, lat, field, nrm, ticks, title, letter in panels:
        mesh = ax.pcolormesh(lon, lat, field, cmap=cmap, norm=nrm,
                             transform=PC, shading="nearest")
        cbar = fig.colorbar(mesh, ax=ax, ticks=ticks)
        cbar.set_label(cbar_label, fontsize=18)
        cbar.ax.tick_params(width=0.4, labelsize=18)
        style_geoaxes(ax, labelsize=18, land_zorder=5)
        ax.set_title(title, fontsize=24, fontweight="bold")
        panel_label(ax, letter)
    fig.savefig(out)
    plt.close(fig)


def plot_ratio_map(ratio, title: str, out: Path) -> None:
    """Map of |advective| / |diffusive| deposition with the ratio = 1 contour."""
    import cmocean
    from matplotlib import colors

    use_style()
    fig, ax = plt.subplots(figsize=(12, 8), subplot_kw={"projection": PC})
    mesh = ax.pcolormesh(ratio.lon, ratio.lat, ratio, cmap=cmocean.cm.balance,
                         norm=colors.LogNorm(vmin=1e-3, vmax=1e3),
                         transform=PC, shading="nearest")
    ax.contour(ratio.lon, ratio.lat, np.log(ratio), levels=[0],
               transform=PC, zorder=4)
    cbar = fig.colorbar(mesh, ax=ax, aspect=15, fraction=0.04, pad=0.1)
    cbar.set_label(
        r"$|\text{Deposition}_{\text{coh. adv.}}| / "
        r"|\text{Deposition}_{\text{diff.}}|$", fontsize=18)
    cbar.ax.tick_params(width=0.4, labelsize=18)
    style_geoaxes(ax, labelsize=18, land_zorder=5)
    ax.set_title(title, fontsize=20)
    fig.savefig(out)
    plt.close(fig)


def plot_lognormal_fit(values, title: str, out: Path) -> dict:
    """
    Histogram of positive ratios on log bins with a fitted log-normal
    (normal fit to log10 of the values). Returns the fit statistics.
    """
    use_style()
    bins = np.logspace(-4, 4, num=100)
    data = np.asarray(values).ravel()
    data = data[~np.isnan(data)]
    data = data[(data >= 1e-4) & (data <= 1e4)]
    mu, std = norm.fit(np.log10(data))
    bin_width = np.diff(np.log10(bins))[0]

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.hist(data, bins=bins, alpha=0.6, color="skyblue", edgecolor="black")
    pdf_fitted = data.size * bin_width * norm.pdf(np.log10(bins), loc=mu, scale=std)
    ax.plot(bins, pdf_fitted, "r-", linewidth=2,
            label=f"Fitted Lognormal PDF\n($\\mu = ${mu:.2f}, $\\sigma = ${std:.2f})")
    ax.axvline(x=1, color="green", linestyle="--")
    frac = np.sum(data >= 1) / data.size
    ax.text(1e1, 60, f"Fraction of Points\nabove ratio = 1 -\n{frac:.2f}", fontsize=18)
    ax.set_title(title, fontsize=20)
    ax.set_xlabel("Values", fontsize=18)
    ax.set_ylabel("Density", fontsize=18)
    ax.legend(fontsize=18)
    ax.grid(True, alpha=0.3)
    ax.set_xscale("log")
    ax.tick_params(axis="both", which="major", labelsize=16)
    fig.savefig(out)
    plt.close(fig)
    return {"mu": mu, "sigma": std, "fraction_above_1": frac, "n": data.size}


def plot_profile_pair(x_start, x_end, depth, xlabel: str, what: str, out: Path) -> None:
    """Start vs end profile of a Lagrangian eddy against depth (Figs. S10-S12)."""
    use_style()
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.plot(x_start, depth, color="red", label=f"{what} Profile at Eddy Origin")
    ax.plot(x_end, depth, color="green", label=f"{what} Profile at End")
    ax.set_xlabel(xlabel, fontsize=24)
    ax.set_ylabel("Depth (m)", fontsize=24)
    ax.tick_params(axis="both", labelsize=24)
    ax.yaxis.set_inverted(True)
    ax.legend(fontsize=22)
    fig.savefig(out)
    plt.close(fig)
