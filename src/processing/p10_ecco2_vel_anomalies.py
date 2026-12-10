"""
Step p10 - ECCO2 velocity anomalies relative to a 12-month running background.

Input : data/ECCO2_StateEstimate/downsampled/FullGlobe_YYYYMM_downsampled.nc (p09)
Output: data/ECCO2_StateEstimate/downsampled/FullGlobe_velAnomalies.nc

The background U, V and sigma0 are centred 12-month running means
(min_periods = 5). Before subtraction the background velocity profile is
remapped in density, column by column, with
np.interp(sigma0_bkg, sigma0_month, U_bkg), so that
u' = U - U_bkg remapped (likewise v'). Output contains u', v',
u'^2 + v'^2 and the monthly sigma0.

AUTHOR: Parth Sastry
"""

import xarray as xr
import glob as glob
import numpy as np
from numba import float64, guvectorize
import argparse

from eddydiff import paths


@guvectorize(
    "(float64[:], float64[:], float64[:], float64[:])",
    "(n), (n), (m) -> (m)",
    nopython=True,
)
def interp1d_np_gufunc(data, x, xi, out):
    """
    1D linear interpolation using Numba gufunc for use with xarray apply_ufunc.
    """
    out[:] = np.interp(xi, x, data)


if __name__ == '__main__':

    parser = argparse.ArgumentParser(
        description='Process ECCO2 state estimate datasets to add'
                    ' velocity anomalies for each month in our analysis'
    )

    parser.add_argument(
        '--ECCO2DatasetFolder',
        type=str,
        default=str(paths.ECCO2_DOWNSAMPLED_DIR) + '/',
        help='Folder containing the ECCO2 state estimate datasets'
    )

    args = parser.parse_args()

    datasetLocations = glob.glob(
        f"{args.ECCO2DatasetFolder}/FullGlobe_??????_downsampled.nc"
    )

    # Sort by year-month
    datasetLocations = sorted(
        datasetLocations, key=lambda x: x[-9:-3]
    )
    print(f"Found {len(datasetLocations)} datasets to process.")
    print("Datasets - ")
    for dataset in datasetLocations:
        print(dataset)
    print("--------------------------------------------------")

    fullDatasets = xr.open_mfdataset(
        datasetLocations,
        combine='nested', concat_dim='TIME'
    ).load()
    print("Datasets loaded into memory")

    bkgU = fullDatasets['UVEL'].rolling(
        TIME=12, center=True, min_periods=5).mean().compute()
    bkgV = fullDatasets['VVEL'].rolling(
        TIME=12, center=True, min_periods=5).mean().compute()
    bkgSigma0 = fullDatasets['sigma0'].rolling(
        TIME=12, center=True, min_periods=5).mean().compute()
    print("Background fields computed")

    Uprime = fullDatasets['UVEL'] - xr.apply_ufunc(
        interp1d_np_gufunc,
        bkgU,
        fullDatasets['sigma0'],
        bkgSigma0,
        input_core_dims=[['DEPTH_T'], ['DEPTH_T'], ['DEPTH_T']],
        output_core_dims=[['DEPTH_T']],
        vectorize=True,
    ).compute()
    print("Uprime computed")
    Vprime = fullDatasets['VVEL'] - xr.apply_ufunc(
        interp1d_np_gufunc,
        bkgV,
        fullDatasets['sigma0'],
        bkgSigma0,
        input_core_dims=[['DEPTH_T'], ['DEPTH_T'], ['DEPTH_T']],
        output_core_dims=[['DEPTH_T']],
        vectorize=True,
    ).compute()
    print("Vprime computed")
    squaredVelAnomaly = Uprime**2 + Vprime**2
    print("squaredVelAnomaly computed")

    outputDS = xr.Dataset(
        {
            'sigma0': fullDatasets['sigma0'],
            'Uprime': Uprime,
            'Vprime': Vprime,
            'squaredVelAnomaly': squaredVelAnomaly
        },
        coords={
            'TIME': fullDatasets['TIME'],
            'LATITUDE_T': fullDatasets['LATITUDE_T'],
            'LONGITUDE_T': fullDatasets['LONGITUDE_T'],
            'DEPTH_T': fullDatasets['DEPTH_T']
        }
    )

    # Save the processed dataset to a NetCDF file
    output_file = f"{args.ECCO2DatasetFolder}" + \
        "FullGlobe_velAnomalies.nc"
    outputDS.to_netcdf(output_file)
    print(f"Processed data saved to {output_file}")
    print("--------------------------------------------------")
