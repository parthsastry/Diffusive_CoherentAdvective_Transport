"""
Step p08 - merge monthly ECCO2 state-estimate fields and add TEOS-10 variables.

Input : <ECCO2 folder>/{SALT,THETA,UVEL,VVEL}*/*YYYYMM.nc
        (ECCO2 cube92 0.25-degree monthly means, 2003-01 .. 2022-12)
Output: data/ECCO2_StateEstimate/originalResolution/FullGlobe_YYYYMM.nc

Download: https://ecco.jpl.nasa.gov/drive/files/ECCO2/cube92_latlon_quart_90S90N

This script reads in the ECCO2 state estimate outputs,
subsets them to a specific region and crops (if necessary).
It then computes the associated density grid and maps UVEL and VVEL
to the density grid.

It saves the processed datasets for each month to NetCDF files

This region can be adjusted by changing the lat/lon ranges in the script.

AUTHOR: Parth Sastry
"""

import xarray as xr
import glob as glob
import numpy as np
import argparse
from eddydiff import paths
from eddydiff.teos10 import addPotDensity
import tqdm as tqdm


if __name__ == '__main__':

    parser = argparse.ArgumentParser(
        description='Process ECCO2 state estimate datasets'
    )

    parser.add_argument(
        '--ECCO2DatasetFolder',
        type=str,
        default=str(paths.ECCO2_DIR),
        help='Folder containing one sub-folder per ECCO2 variable'
    )
    parser.add_argument(
        '--region',
        type=str,
        default='FullGlobe',
        help='Region to process'
    )

    parser.add_argument(
        '--output-dir',
        type=str,
        default=str(paths.ECCO2_ORIGINAL_DIR),
        help='Folder for the merged monthly files'
    )
    parser.add_argument(
        '--months',
        type=str,
        default='[12][0-9][0-9][0-9][01][0-9]',
        help="Glob for the YYYYMM file suffix (default: all months; e.g. '2003??')"
    )

    args = parser.parse_args()

    lat_range = (-90, 90)
    lon_range = (0, 360)

    datasetLocations = [
        loc for var in ('SALT', 'THETA', 'UVEL', 'VVEL')
        for loc in glob.glob(
            f"{args.ECCO2DatasetFolder}/{var}*/*{args.months}.nc"
        )
    ]
    # Sort by year-month
    datasetLocations = sorted(
        datasetLocations, key=lambda x: x[-9:-3]
    )
    yearMonths = np.unique([loc[-9:-3] for loc in datasetLocations])

    for yearMonth in tqdm.tqdm(yearMonths):

        print(f"Processing time: {yearMonth}")
        datasets = [loc for loc in datasetLocations if loc[-9:-3] == yearMonth]

        for datasetLocation in datasets:

            if 'SALT' in datasetLocation:
                salt_ds_location = datasetLocation
            elif 'THETA' in datasetLocation:
                theta_ds_location = datasetLocation
            elif 'UVEL' in datasetLocation:
                uvel_ds_location = datasetLocation
            elif 'VVEL' in datasetLocation:
                vvel_ds_location = datasetLocation

        with xr.open_dataset(
          salt_ds_location, engine='netcdf4') as saltDS:  # type: ignore
            with xr.open_dataset(
              theta_ds_location, engine='netcdf4') as thetaDS:  # type: ignore
                with xr.open_dataset(
                  uvel_ds_location, engine='netcdf4'  # type: ignore
                ) as uvelDS:
                    with xr.open_dataset(
                      vvel_ds_location, engine='netcdf4'  # type: ignore
                    ) as vvelDS:
                        saltDS = saltDS.sel(
                            LATITUDE_T=slice(*lat_range),
                            LONGITUDE_T=slice(*lon_range),
                            drop=True
                        )
                        thetaDS = thetaDS.sel(
                            LATITUDE_T=slice(*lat_range),
                            LONGITUDE_T=slice(*lon_range),
                            drop=True
                        )
                        uvelDS = uvelDS.sel(
                            LATITUDE_T=slice(*lat_range),
                            LONGITUDE_T=slice(*lon_range),
                            drop=True
                        )
                        vvelDS = vvelDS.sel(
                            LATITUDE_T=slice(*lat_range),
                            LONGITUDE_T=slice(*lon_range),
                            drop=True
                        )
                        oceanState = xr.merge([
                            saltDS, thetaDS, uvelDS, vvelDS])
                        oceanState = addPotDensity(
                            oceanState, type='stateEstimate')

                        # Save the processed dataset to a NetCDF file
                        output_file = f"{args.output_dir}/" + \
                            f"{args.region}_{yearMonth}.nc"
                        print(output_file)
                        oceanState.to_netcdf(output_file)
