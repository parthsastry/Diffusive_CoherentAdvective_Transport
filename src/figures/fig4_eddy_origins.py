#!/usr/bin/env python3
"""
Fig. 4 - origins of the GLED Lagrangian eddies (30-, 90- and 180-day
lifetimes, 2004 onwards) that end in four regions: North Atlantic (red),
South Atlantic and Southern Indian Ocean (blue boxes), North Equatorial
Pacific (black). Shading: number of eddy origins per 2.5-degree cell.

Inputs: data/GLEDv1.0_LagrangianEddies/eddyinfo/eddy_info_{30,90,180}dSubset.json (p12)
Output: fig/paper/Fig4_eddy_origins.png
"""

from __future__ import annotations

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import numpy as np
import pandas as pd

from eddydiff import paths
from eddydiff.plotting import PC, style_geoaxes, use_style
from eddydiff.regions import EDDY_ORIGIN_REGIONS, eddy_origins_ending_in

# region -> (colormap, colorbar axes [left, bottom, width, height], ticks on top)
STYLE = {
    "North Atlantic": ("YlOrRd", [0.35, 0.68, 0.16, 0.01], True),
    "South Atlantic": ("BuPu", [0.39, 0.3, 0.16, 0.01], False),
    "Southern Indian Ocean": ("YlGn", [0.6, 0.3, 0.16, 0.01], False),
    "North Equatorial Pacific": ("Greys", [0.14, 0.48, 0.16, 0.01], False),
}
# Region outlines drawn in -180..180 longitudes: (x, y, width, height, colour)
BOXES = [
    (-80, 0, 80, 60, "red"),       # North Atlantic   280-360 E, 0-60 N
    (-60, -60, 80, 60, "blue"),    # South Atlantic   300-20 E, 60 S-0
    (40, -60, 80, 60, "blue"),     # S. Indian Ocean  40-120 E, 60 S-0
    (120, 0, 150, 30, "black"),    # N. Eq. Pacific   120-270 E, 0-30 N (part 1)
    (-180, 0, 90, 30, "black"),    # N. Eq. Pacific   (part 2, across dateline)
]


def main() -> None:
    catalogues = [pd.read_json(paths.GLED_INFO_SUBSET[d]) for d in (180, 90, 30)]

    lon_edges = np.linspace(0, 360, 145)
    lat_edges = np.linspace(-60, 60, 73)

    use_style()
    fig, ax = plt.subplots(figsize=(16, 12), subplot_kw={"projection": PC})
    for region, box in EDDY_ORIGIN_REGIONS.items():
        origins = [eddy_origins_ending_in(df, box) for df in catalogues]
        lon = pd.concat([o[0] for o in origins], ignore_index=True)
        lat = pd.concat([o[1] for o in origins], ignore_index=True)
        cmap, cax_rect, top = STYLE[region]
        hist = ax.hist2d(lon, lat, bins=[lon_edges, lat_edges], cmin=1, cmap=cmap)
        cax = fig.add_axes(cax_rect)
        kw = {"ticklocation": "top"} if top else {}
        cbar = fig.colorbar(hist[3], cax=cax, orientation="horizontal", **kw)
        cbar.ax.tick_params(width=0.4, labelsize=16)
        print(f"{region}: {len(lon)} eddies")

    ax.set_extent([-180, 180, 90, -90], crs=ccrs.PlateCarree())
    style_geoaxes(ax, labelsize=20, global_extent=False, land_alpha=0.4, coast_alpha=0.4)
    for x, y, w, h, colour in BOXES:
        ax.add_patch(mpatches.Rectangle((x, y), w, h, linewidth=2,
                                        edgecolor=colour, facecolor="none"))

    out = paths.fig_path("Fig4_eddy_origins.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
