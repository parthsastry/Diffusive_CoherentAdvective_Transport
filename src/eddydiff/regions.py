"""
Spatial helpers: dataset subsetting/cropping, longitude wrapping, and the
ocean regions used for the Lagrangian eddy-origin analysis (Fig. 4).

``subset`` and ``crop`` are restored unchanged from the original
``helperLibrary.py`` used by the processing scripts.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import xarray as xr


def subset(
    datasets: dict[str, xr.Dataset] | xr.Dataset,
    var_names: list[str],
    lat_range: tuple[float, float] | None = None,
    lon_range: tuple[float, float] | None = None,
    time_range: tuple[np.datetime64, np.datetime64] | None = None
) -> dict[str, xr.Dataset] | xr.Dataset:
    """
    Subset xarray Dataset(s) based on latitude and longitude ranges.

    Parameters:
        datasets (dict[str, xr.Dataset] | xr.Dataset): Dataset(s) to subset.
        lat_range (tuple[float, float] | None, optional):
            Latitude range (min, max).
        lon_range (tuple[float, float] | None, optional):
            Longitude range (min, max).

    Returns:
        dict[str, xr.Dataset] | xr.Dataset: Dictionary of subsetted datasets.
        Note: dict key will be 'dataset' if a single xr.Dataset is provided.
    """
    subsetted_datasets = {}
    singleItem = False
    if isinstance(datasets, xr.Dataset):
        singleItem = True
        datasets = {'dataset': datasets}

    # Create dummy ranges if not provided
    ranges = {
        var_names[0]: lat_range if lat_range is not None else (-90, 90),
        var_names[1]: lon_range if lon_range is not None else (-180, 180),
        var_names[2]: time_range if time_range is not None else
        (np.datetime64('1970-01-01'), np.datetime64('2026-01-01'))
    }

    if lat_range is None and lon_range is None and time_range is None:
        # If no ranges are provided, return the original datasets
        return datasets

    for key, ds in datasets.items():
        subsetted_datasets[key] = ds.where(
            (ds[var_names[0]] >= ranges[var_names[0]][0]) &
            (ds[var_names[0]] <= ranges[var_names[0]][1]) &
            (ds[var_names[1]] >= ranges[var_names[1]][0]) &
            (ds[var_names[1]] <= ranges[var_names[1]][1]) &
            (ds[var_names[2]] >= ranges[var_names[2]][0]) &
            (ds[var_names[2]] <= ranges[var_names[2]][1]),
            drop=True
        )

    if singleItem:
        # If a single dataset was provided, return it directly
        return subsetted_datasets['dataset']

    return subsetted_datasets


def crop(
        datasets: dict[str, xr.Dataset] | xr.Dataset,
        var_names: list[str],
        lat_range: tuple[float, float] | None = None,
        lon_range: tuple[float, float] | None = None,
        time_range: tuple[np.datetime64, np.datetime64] | None = None
) -> dict[str, xr.Dataset] | xr.Dataset:
    """
    Crop xarray Dataset(s) based on
    latitude, longitude and time ranges.

    Parameters:
        datasets (dict[str, xr.Dataset] | xr.Dataset): Dataset(s) to crop
        lat_range (tuple[float, float] | None): Latitude range (min, max)
        lon_range (tuple[float, float] | None): Longitude range (min, max)
        time_range (tuple[np.datetime64, np.datetime64] | None)
            : Time range (min, max)
    Returns:
        dict[str, xr.Dataset] | xr.Dataset: Dictionary of dataset(s) with
        subset removed
        Note: dict key will be 'dataset' if a single xr.Dataset is provided
    """
    cropped_datasets = {}
    singleItem = False
    if isinstance(datasets, xr.Dataset):
        singleItem = True
        datasets = {'dataset': datasets}

    # Create dummy ranges if not provided
    ranges = {
        var_names[0]: lat_range if lat_range is not None else (0, 0),
        var_names[1]: lon_range if lon_range is not None else (0, 0),
        var_names[2]: time_range if time_range is not None else
        (np.datetime64('2026-01-01'), np.datetime64('2026-01-01'))
    }

    if lat_range is None and lon_range is None and time_range is None:
        # If no ranges are provided, return the original datasets
        return datasets

    if time_range is not None:
        for key, ds in datasets.items():
            cropped_datasets[key] = ds.where(
                (ds[var_names[0]] <= ranges[var_names[0]][0]) |
                (ds[var_names[0]] >= ranges[var_names[0]][1]) |
                (ds[var_names[1]] <= ranges[var_names[1]][0]) |
                (ds[var_names[1]] >= ranges[var_names[1]][1]) |
                (ds[var_names[2]] <= ranges[var_names[2]][0]) |
                (ds[var_names[2]] >= ranges[var_names[2]][1]),
                drop=True
            )
    else:
        for key, ds in datasets.items():
            cropped_datasets[key] = ds.where(
                (ds[var_names[0]] <= ranges[var_names[0]][0]) |
                (ds[var_names[0]] >= ranges[var_names[0]][1]) |
                (ds[var_names[1]] <= ranges[var_names[1]][0]) |
                (ds[var_names[1]] >= ranges[var_names[1]][1]),
                drop=True
            )

    if singleItem:
        # If a single dataset was provided, return it directly
        return cropped_datasets['dataset']

    return cropped_datasets


def wrap_lon_360(lon):
    """Wrap longitudes to [0, 360)."""
    return np.mod(lon, 360.0)


def wrap_lon_180(lon):
    """Wrap longitudes to [-180, 180)."""
    return (np.asarray(lon) + 180.0) % 360.0 - 180.0


# Regions where GLED eddies END (their origins are mapped in Fig. 4).
# Longitudes in degrees east on [0, 360); lon_min > lon_max means the box
# crosses the prime meridian.
EDDY_ORIGIN_REGIONS = {
    "North Atlantic": {"lon_min": 280, "lon_max": 360, "lat_min": 0, "lat_max": 60},
    "South Atlantic": {"lon_min": 300, "lon_max": 20, "lat_min": -60, "lat_max": 0},
    "Southern Indian Ocean": {"lon_min": 40, "lon_max": 120, "lat_min": -60, "lat_max": 0},
    "North Equatorial Pacific": {"lon_min": 120, "lon_max": 270, "lat_min": 0, "lat_max": 30},
}


def in_box(lon, lat, box: dict) -> np.ndarray:
    """Boolean mask of points inside a lon/lat box (handles 0/360 crossing)."""
    lon = wrap_lon_360(np.asarray(lon, dtype=float))
    lat = np.asarray(lat, dtype=float)
    lon_min, lon_max = box["lon_min"], box["lon_max"]
    if lon_min <= lon_max:
        in_lon = (lon >= lon_min) & (lon <= lon_max)
    else:
        in_lon = (lon >= lon_min) | (lon <= lon_max)
    return in_lon & (lat >= box["lat_min"]) & (lat <= box["lat_max"])


def eddy_origins_ending_in(df: pd.DataFrame, box: dict) -> tuple[pd.Series, pd.Series]:
    """Origin (first) lon/lat of GLED eddies whose final position is in box."""
    final_lon = df["center_lon"].apply(lambda x: x[-1])
    final_lat = df["center_lat"].apply(lambda x: x[-1])
    selected = df[in_box(final_lon, final_lat, box)]
    return (
        selected["center_lon"].apply(lambda x: x[0]),
        selected["center_lat"].apply(lambda x: x[0]),
    )
