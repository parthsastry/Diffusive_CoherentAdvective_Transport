#!/usr/bin/env python3
"""
Step a03 - local and eddy-track salinity anomalies on sigma0 levels.

Inputs: data/Argo_profileData/minimalProfileDataset.nc                  (p03)
        data/Argo_RG_Climatology/ArgoClim_1YearSmoothed-sigmaGridded.nc   (p07)
        data/Argo_RG_Climatology/ArgoClim_Monthly-sigmaGridded.nc         (p06)
        data/META3.2_DT_allsat/META3.2_DT_allsat_{Cyclonic,Anticyclonic}_long_19930101_20220209.nc
Output: data/Argo_profileData/FullGlobe_profileAnomalies_v2.nc

For every Argo profile from 2004 onwards:
1. remove the mixed layer (density threshold 0.03 kg m^-3 relative to 10 m,
   de Boyer Montegut et al. 2004; eddydiff.mld);
2. interpolate SA onto sigma0 = 20.00, 20.02, ..., 29.98;
3. local anomaly  S' = S - {S}, with {S} the 1-year-smoothed climatology at
   the cast position and month (Cole et al. 2015);
4. for casts inside a META3.2 eddy, eddy-track anomaly S'_eddy = S - {S}_eddy,
   where {S}_eddy is, at each sigma0, the monthly-climatology value sampled
   along the eddy's track (up to the cast time) that is closest to S.
Also stores the distance to the matched track point and the cast's distance
from the eddy centre in units of the eddy's effective radius.

This is the most expensive step (~1 TB memory, ~3 days, serial); the
archived output is the product used in the paper.
"""

from __future__ import annotations

import numpy as np
import xarray as xr
from tqdm import tqdm
from eddydiff import paths
from eddydiff.grid import interpolate_profile
from eddydiff.mld import threshold_mld_fixedcoord


SIGMA_LEVELS = np.arange(20.0, 30.0, 0.02)
EARTH_RADIUS_KM = 6371.0088


def interpolate_sigma(
    profile: np.ndarray,
    sigma_source: np.ndarray,
    sigma_target: np.ndarray = SIGMA_LEVELS,
) -> np.ndarray:
    """
    Interpolate a profile to sigma0,
    handling unsorted values
    """
    return interpolate_profile(
        np.asarray(profile, dtype=float),
        np.asarray(sigma_source, dtype=float),
        sigma_target,
    )


def great_circle_km(
    latitude: float,
    longitude: float,
    other_latitude: np.ndarray,
    other_longitude: np.ndarray,
) -> np.ndarray:
    """Vectorized haversine distance from one point to many points."""
    lat1 = np.deg2rad(latitude)
    lon1 = np.deg2rad(longitude)
    lat2 = np.deg2rad(other_latitude)
    lon2 = np.deg2rad(other_longitude)
    a = (
        np.sin((lat2 - lat1) / 2.0) ** 2
        + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2.0) ** 2
    )
    return 2.0 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def _select_eddy(
    dataset: xr.Dataset,
    track_id: float,
) -> xr.Dataset | None:
    """Return one eddy track with observations on a compact track dimension."""
    variables = ["longitude", "latitude", "time", "effective_radius"]
    track = dataset[variables].where(dataset["track"] == track_id, drop=True)
    if "obs" not in track.dims or track.sizes["obs"] == 0:
        return None
    return track


def _track_climatology(
    climatology: xr.Dataset,
    eddy: xr.Dataset,
) -> np.ndarray:
    """Interpolate climatology along an eddy track once, as (obs, sigma)."""
    longitude = np.mod(eddy["longitude"].values.astype(float), 360.0)
    latitude = eddy["latitude"].values.astype(float)
    time = eddy["time"].values
    sampled = climatology[["SA"]].interp(
        LONGITUDE=("obs", longitude),
        LATITUDE=("obs", latitude),
        TIME=("obs", time),
    )

    return sampled["SA"].transpose("obs", "sigma0").values


def main() -> None:

    smoothedClim = xr.open_dataset(paths.RG_SMOOTHED_SIGMA)
    monthlyClim = xr.open_dataset(paths.RG_MONTHLY_SIGMA)
    cyclones = xr.open_dataset(paths.META_CYCLONIC)
    anticyclones = xr.open_dataset(paths.META_ANTICYCLONIC)
    profiles = xr.open_dataset(paths.PROFILES_MINIMAL)

    ncasts = profiles.sizes["casts"]
    interpolated_profiles = np.full((ncasts, SIGMA_LEVELS.size), np.nan)
    local_background = np.full_like(interpolated_profiles, np.nan)
    local_anomaly = np.full_like(interpolated_profiles, np.nan)
    eddy_background = np.full_like(interpolated_profiles, np.nan)
    eddy_anomaly = np.full_like(interpolated_profiles, np.nan)
    adv_distance = np.full_like(interpolated_profiles, np.nan)
    center_radius_distance = np.full(ncasts, np.nan)

    latitudes = profiles["lat"].values.astype(float)
    longitudes = np.mod(profiles["lon"].values.astype(float), 360.0)
    times = profiles["time"].values
    eddy_tracks = profiles["eddy_track"].values
    eddy_rotations = profiles["eddy_rotation"].values
    depth = profiles["z"].values
    salinity = profiles["SA"].values
    sigma0 = profiles["sigma0"].values
    track_cache: dict[tuple[float, float], tuple[xr.Dataset, np.ndarray]] = {}

    for index in tqdm(range(ncasts), desc="Profiles", mininterval=120):

        if times[index] < np.datetime64("2004-01-01"):
            continue

        valid = (
            np.isfinite(depth[index])
            & np.isfinite(salinity[index])
            & np.isfinite(sigma0[index])
        )
        if valid.sum() < 2:
            continue

        profile_depth = depth[index, valid]
        profile_salinity = salinity[index, valid]
        profile_sigma0 = sigma0[index, valid]
        order = np.argsort(profile_depth)
        profile_depth = profile_depth[order]
        profile_salinity = profile_salinity[order]
        profile_sigma0 = profile_sigma0[order]
        mld_depth = threshold_mld_fixedcoord(
            profile_depth,
            profile_sigma0,
            delta=0.03,
            reference=10,
            mask_val=np.nan,
            interp=True,
            interpsurf=True,
            absdiff=True
        )

        mld_depth = np.asarray(mld_depth, dtype=float)
        if not np.isfinite(mld_depth):
            continue

        remaining = profile_depth >= mld_depth
        if remaining.sum() < 2:
            continue

        profile_sigma = interpolate_sigma(
            profile_salinity[remaining], profile_sigma0[remaining]
        )
        interpolated_profiles[index] = profile_sigma

        local_profile = smoothedClim[["SA"]].sel(
            TIME=times[index], method="nearest"
        ).interp(
            LATITUDE=latitudes[index],
            LONGITUDE=longitudes[index]
        )
        local_background[index] = local_profile["SA"].values
        local_anomaly[index] = profile_sigma - local_profile["SA"].values

        track_id = eddy_tracks[index]
        rotation = eddy_rotations[index]

        if not np.isfinite(track_id) or not np.isfinite(rotation):
            continue

        eddy_dataset = cyclones if rotation > 0 else anticyclones
        cache_key = (float(rotation), float(track_id))
        if cache_key not in track_cache:
            eddy = _select_eddy(eddy_dataset, track_id)
            if eddy is None:
                continue
            track_cache[cache_key] = (
                eddy,
                _track_climatology(monthlyClim, eddy),
            )
        eddy, all_background = track_cache[cache_key]
        available = eddy["time"].values <= times[index]
        if not np.any(available):
            continue
        eddy = eddy.isel(obs=available)
        backgrounds = all_background[available]
        difference = np.abs(backgrounds - profile_sigma[None, :])
        valid_difference = np.isfinite(difference)
        has_match = valid_difference.any(axis=0)
        if not np.any(has_match):
            continue
        difference = np.where(valid_difference, difference, np.inf)
        best = np.argmin(difference, axis=0)
        best_background = backgrounds[best, np.arange(SIGMA_LEVELS.size)]
        best_background[~has_match] = np.nan
        eddy_background[index] = best_background
        eddy_anomaly[index] = profile_sigma - best_background

        matched_sigma = np.flatnonzero(has_match)
        track_lat = eddy["latitude"].values[best[matched_sigma]]
        track_lon = np.mod(
            eddy["longitude"].values[best[matched_sigma]], 360.0
        )
        adv_distance[index, matched_sigma] = great_circle_km(
            latitudes[index], longitudes[index], track_lat, track_lon
        )
        final_radius = float(eddy["effective_radius"].values[-1])
        if np.isfinite(final_radius) and final_radius > 0:
            center_radius_distance[index] = great_circle_km(
                latitudes[index],
                longitudes[index],
                np.asarray([eddy["latitude"].values[-1]]),
                np.asarray([np.mod(eddy["longitude"].values[-1], 360.0)]),
            )[0] * 1000.0 / final_radius

    anomalies = xr.Dataset(
        {
            "SA": (("casts", "sigma0"), interpolated_profiles),
            "localBkg": (("casts", "sigma0"), local_background),
            "localAnomaly": (("casts", "sigma0"), local_anomaly),
            "eddyBkg": (("casts", "sigma0"), eddy_background),
            "eddyAnomaly": (("casts", "sigma0"), eddy_anomaly),
            "eddyAdvDist": (("casts", "sigma0"), adv_distance),
            "distEddyCenter": (("casts",), center_radius_distance),
        },
        coords={
            "casts": profiles["casts"],
            "sigma0": SIGMA_LEVELS,
            "lat": ("casts", latitudes),
            "lon": ("casts", longitudes),
            "time": ("casts", times),
            "eddy_rotation": ("casts", eddy_rotations),
            "eddy_track": ("casts", eddy_tracks)
        },
        attrs={
            "description": (
                "Salinity anomalies computed for Argo profiles. "
                "local_anomaly uses local climatology; eddy_anomaly uses a "
                "constructed background along the eddy track."
            ),
            "units": (
                "Absolute Salinity and anomalies in g/kg, "
                "distances in km or non-dimensional effective radius units"
            ),
            "variables": (
                "SA: Absolute Salinity for each profile interpolated"
                " to density levels, localAnomaly: local salinity anomaly, "
                "localBkg: local background salinity, eddyAnomaly:"
                " eddy track salinity anomaly, eddyBkg: constructed eddy "
                "track background salinity, eddyAdvDist: distance from "
                "profile of minimum anomaly along eddy track, "
                "distEddyCenter: distance from eddy center in effective"
                "radius units"
            )
        },
    )
    anomalies.to_netcdf(paths.PROFILE_ANOMALIES)


if __name__ == "__main__":
    main()
