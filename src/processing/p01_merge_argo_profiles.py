"""
Step p01 - merge the Simoes-Sousa et al. (2025) Argo profile datasets.

Reads the background (outside-eddy) and matched (inside-eddy) temperature and
salinity profile files, adds dummy eddy_rotation = 0 / eddy_track = NaN to the
background profiles, and merges everything into one profile dataset.

Input : data/Argo_profileData/{background,matched}_pfl_{Temperature,Salinity}.nc
Output: data/Argo_profileData/FullGlobe_profiles.nc

This script cleans and subsets datasets from Simoes-Sousa et al. (2025)'s
background and matched profiles data.

It processes temperature and salinity profiles, removes unnecessary variables,
and subsets the data based on specified latitude and longitude ranges.

Defaults to the full globe.

AUTHOR: Parth Sastry
"""

import xarray as xr
import numpy as np
import argparse
import tqdm

from eddydiff import paths
from eddydiff.regions import subset, crop


def cleanProfiles(
        dataset: xr.Dataset,
        type: str = 'background',
        variable: str = 'temperature'
) -> xr.Dataset:
    """
    Clean the profile dataset by removing unnecessary variables
    and adding in dummy variables (if needed).

    Parameters:
        dataset (xr.Dataset): The input dataset.
        type (str): The type of profile dataset, 'matched' or 'background'.
        variable (str): Variable in dataset, 'temperature' or 'salinity'.

    Returns:
        xr.Dataset: The cleaned profile dataset.
    """
    # Add dummy variable to background dataset
    if type == 'background':
        dataset['eddy_rotation'] = xr.DataArray(
            np.zeros_like(dataset['lat']),
            dims=dataset['lat'].dims,
            coords=dataset['lat'].coords
        )
        dataset['eddy_track'] = xr.DataArray(
            np.full_like(dataset['lat'], fill_value=np.nan),
            dims=dataset['lat'].dims,
            coords=dataset['lat'].coords
        )

    # Remove unnecessary variables
    dataset = dataset[[variable, 'eddy_rotation', 'eddy_track']]

    return dataset


if __name__ == '__main__':

    parser = argparse.ArgumentParser(
        description='Clean and subset Vortex Profiles data.'
    )
    parser.add_argument(
        '--region', type=str,
        default='FullGlobe',
        help='Region to subset the data for.'
    )
    parser.add_argument(
        '--lat_range', type=float, nargs=2,
        default=None,
        help='Latitude range for subsetting (min, max).'
    )
    parser.add_argument(
        '--lon_range', type=float, nargs=2,
        default=None,
        help='Longitude range for subsetting (min, max).'
    )
    parser.add_argument(
        '--crop_lat_range', type=float, nargs=2,
        default=None,
        help='Latitude range for cropping (min, max).'
    )
    parser.add_argument(
        '--crop_lon_range', type=float, nargs=2,
        default=None,
        help='Longitude range for cropping (min, max).'
    )

    args = parser.parse_args()

    path = paths.ARGO_PROFILES_DIR
    idx = ['background', 'matched']
    vars = ['temperature', 'salinity']

    profiles = {var: {} for var in vars}

    for var in tqdm.tqdm(vars):
        for id in tqdm.tqdm(idx):

            with xr.open_dataset(
                f'{path}/{id}_pfl_{var.capitalize()}.nc'
            ) as ds:
                ds = cleanProfiles(ds, type=id, variable=var)
                profiles[var][id] = ds

        # Subset data to region
        if args.lat_range is not None and args.lon_range is not None:
            profiles[var] = subset(  # type: ignore
                profiles[var],
                var_names=['lat', 'lon', 'time'],
                lat_range=args.lat_range,
                lon_range=args.lon_range,
                # Set time range to after 2004 to use RG Climatology
                time_range=(
                    np.datetime64('2004-01-01'), np.datetime64('2023-12-31')
                )
            )

        # Crop data (if needed)
        if args.crop_lat_range is not None and args.crop_lon_range is not None:
            profiles[var] = crop(  # type: ignore
                profiles[var],
                var_names=['lat', 'lon', 'time'],
                lat_range=args.crop_lat_range,
                lon_range=args.crop_lon_range
            )  # type: ignore

        # Merge background and matched datasets
        profiles[var] = profiles[var]['background'].merge(
            profiles[var]['matched']
        ).sortby('time')

    # Merge temperature and salinity datasets
    print("Merging Temp and Salinity Datasets")
    profiles = xr.merge(
        [profiles['temperature'], profiles['salinity']], join='inner'
    ).sortby('time')

    # Save (if not already saved)
    print("Saving to file")
    profiles.to_netcdf(
        path / f'{args.region}_profiles.nc', mode='w', format='NETCDF4'
    )
