#!/usr/bin/env python3
"""
Grid geometry and profile utilities shared by the analysis scripts.

Longitudes are in degrees east on [0, 360); latitudes in degrees north.
Horizontal gradients are forward differences located on cell faces
("staggered"): zonal gradients on LONGITUDE_U faces (east face of each cell,
periodic in longitude) and meridional gradients on LATITUDE_V faces
(n_lat + 1 faces, with the two boundary faces copied from their neighbours).
"""

from __future__ import annotations

import numpy as np

EARTH_RADIUS = 6_371_000.0  # metres
DEG2RAD = np.pi / 180.0


def lon_faces(lon: np.ndarray) -> np.ndarray:
    """East faces of uniformly spaced, periodic longitude cells."""
    dlon = np.diff(lon)[0]
    faces = lon + dlon / 2.0
    faces[-1] = (faces[-1] + 360.0) % 360.0
    return faces


def lat_faces(lat: np.ndarray) -> np.ndarray:
    """All n + 1 faces of uniformly spaced latitude cells."""
    dlat = np.diff(lat)[0]
    faces = np.empty(lat.size + 1)
    faces[1:-1] = 0.5 * (lat[:-1] + lat[1:])
    faces[0] = lat[0] - dlat / 2.0
    faces[-1] = lat[-1] + dlat / 2.0
    return faces


def lon_spacing_m(lat_deg: np.ndarray, dlon_deg: float) -> np.ndarray:
    """Zonal width (m) of a cell of dlon_deg degrees at each latitude."""
    lat_rad = np.deg2rad(lat_deg)
    dlon_rad = dlon_deg * DEG2RAD
    return EARTH_RADIUS * np.cos(lat_rad) * dlon_rad


def lat_spacing_m(dlat_deg: float) -> float:
    """Meridional height (m) of a cell of dlat_deg degrees."""
    return EARTH_RADIUS * dlat_deg * DEG2RAD


def layer_thickness(depth: np.ndarray) -> np.ndarray:
    """Layer thickness (m) for each level: dz[0] = depth[0], then diff."""
    dz = np.empty_like(depth)
    dz[0] = depth[0]
    dz[1:] = np.diff(depth)
    return dz


def cell_area(
        lat_deg: np.ndarray, dlat_deg: float, dlon_deg: float
) -> np.ndarray:
    """Cell area (m²) at each latitude: zonal width x meridional height."""
    dy = lat_spacing_m(dlat_deg)
    dx = lon_spacing_m(lat_deg, dlon_deg)
    return dx * dy  # m²


def staggered_gradients(
        field: np.ndarray,
        lat_deg: np.ndarray,
        dlat_deg: float,
        dlon_deg: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute forward gradients on longitude and latitude cell faces."""
    dx = lon_spacing_m(lat_deg, dlon_deg).reshape(1, lat_deg.size, 1)
    dy = lat_spacing_m(dlat_deg)

    gradient_x = (np.roll(field, -1, axis=-1) - field) / dx
    gradient_y = np.empty(
        (*field.shape[:-2], field.shape[-2] + 1, field.shape[-1])
    )
    gradient_y[..., 1:-1, :] = (
        field[..., 1:, :] - field[..., :-1, :]
    ) / dy
    gradient_y[..., 0, :] = gradient_y[..., 1, :]
    gradient_y[..., -1, :] = gradient_y[..., -2, :]
    return gradient_x, gradient_y


def interpolate_profile(
        profile: np.ndarray,
        coordinate: np.ndarray,
        targets: np.ndarray,
        extrapolate_surface: bool = False,
) -> np.ndarray:
    """
    Interpolate one profile after removing invalid and duplicate coordinates.
    """
    valid = np.isfinite(profile) & np.isfinite(coordinate)
    if valid.sum() < 2:
        return np.full(targets.shape, np.nan, dtype=float)

    source_coordinate = coordinate[valid]
    source_profile = profile[valid]
    order = np.argsort(source_coordinate)
    source_coordinate = source_coordinate[order]
    source_profile = source_profile[order]
    source_coordinate, unique_indices = np.unique(
        source_coordinate, return_index=True
    )
    source_profile = source_profile[unique_indices]
    if source_coordinate.size < 2:
        return np.full(targets.shape, np.nan, dtype=float)

    result = np.interp(
        targets,
        source_coordinate,
        source_profile,
        left=source_profile[0] if extrapolate_surface else np.nan,
        right=np.nan,
    )
    return result


def fill_profile_edges(values: np.ndarray, axis: int = -1) -> np.ndarray:
    """Fill leading and trailing missing values along one profile axis."""
    moved = np.moveaxis(values, axis, -1).copy()
    for index in np.ndindex(moved.shape[:-1]):
        profile = moved[index]
        valid = np.flatnonzero(np.isfinite(profile))
        if valid.size:
            profile[:valid[0]] = profile[valid[0]]
            profile[valid[-1] + 1:] = profile[valid[-1]]
    return np.moveaxis(moved, -1, axis)
