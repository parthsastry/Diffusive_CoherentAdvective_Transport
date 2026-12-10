"""
Step p09 - coarsen the merged ECCO2 fields from 0.25 to 1 degree (4 x 4 mean).

Input : data/ECCO2_StateEstimate/originalResolution/FullGlobe_YYYYMM.nc   (p08)
Output: data/ECCO2_StateEstimate/downsampled/FullGlobe_YYYYMM_downsampled.nc

Keeps UVEL, VVEL, SA, CT, sigma0.

AUTHOR: Parth Sastry
"""

import xarray as xr
import glob as glob
import numpy as np
import argparse
import tqdm as tqdm
import os

from eddydiff import paths


if __name__ == '__main__':

    parser = argparse.ArgumentParser(
        description='Process ECCO2 state estimate datasets to downsample'
                    ' the state estimate data to a coarser lat/lon grid'
                    ' for each month in our analysis'
    )

    parser.add_argument(
        '--ECCO2DatasetFolder',
        type=str,
        default=str(paths.ECCO2_ORIGINAL_DIR),
        help='Folder containing the merged monthly ECCO2 files (p08)'
    )
    parser.add_argument(
        '--output-dir',
        type=str,
        default=str(paths.ECCO2_DOWNSAMPLED_DIR),
        help='Folder for the downsampled files'
    )

    args = parser.parse_args()

    datasetLocations = glob.glob(
        f"{args.ECCO2DatasetFolder}/FullGlobe_??????.nc"
    )

    # Sort by year-month
    datasetLocations = sorted(
        datasetLocations, key=lambda x: x[-9:-3]
    )
    print(f"Found {len(datasetLocations)} datasets to process.")
    print("--------------------------------------------------")

    for i in tqdm.tqdm(range(len(datasetLocations))):

        with xr.open_dataset(
            datasetLocations[i],
        ) as ds:

            print(f"Processing dataset: {datasetLocations[i]}")

            ds = ds[['UVEL', 'VVEL', 'SA', 'CT', 'sigma0']]

            # Downsample lat/lon grid
            outputDS = ds.coarsen(
                LATITUDE_T=4).mean().coarsen(  # type: ignore
                LONGITUDE_T=4).mean()  # type: ignore

            # Save processed dataset as <name>_downsampled.nc
            output_file = os.path.join(
                args.output_dir,
                os.path.basename(datasetLocations[i]).replace(
                    '.nc', '_downsampled.nc')
            )
            outputDS['UVEL'].encoding['missing_value'] = np.float32(np.nan)
            outputDS['VVEL'].encoding['missing_value'] = np.float32(np.nan)
            outputDS['SA'].encoding['missing_value'] = np.float32(np.nan)
            outputDS['CT'].encoding['missing_value'] = np.float32(np.nan)
            outputDS['sigma0'].encoding['missing_value'] = np.float32(np.nan)
            outputDS.to_netcdf(output_file, mode='w')
            print("Processed data saved")
            print("--------------------------------------------------")
