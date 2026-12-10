"""
Step p11 - time-RMS ECCO2 velocity anomaly on sigma0 surfaces.

Input : data/ECCO2_StateEstimate/downsampled/FullGlobe_velAnomalies.nc    (p10)
Output: data/ECCO2_StateEstimate/downsampled/FullGlobe_rmsVelAnomalies.nc

u'_rms(lat, lon, sigma0) = sqrt( < u'^2 + v'^2 >_time ) on sigma0 levels
20.00, 20.01, ..., 29.99. This is the eddy velocity scale in
kappa = 0.16 * L * u'_rms (analysis step a04).

This script loads the velocity anomalies from the ECCO2 state estimate,
interpolates them to a regular potential density grid,
and saves the resulting RMS velocity anomalies to a new NetCDF file.

The interpolation is done using numpy's interp function,
and the RMS velocity anomaly is calculated by taking the square root of the
average of the squared velocity anomalies over time.

Zeros are replaced with NaNs for better visualization in subsequent analyses.

AUTHOR: Parth Sastry
"""

import xarray as xr
import numpy as np
from tqdm import tqdm
from numba import float64, guvectorize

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


if __name__ == "__main__":

    # Load the dataset
    ds = xr.open_dataset(paths.ECCO2_VEL_ANOMALIES)
    print("Dataset loaded successfully.")

    # Interpolate the velocity anomalies to a regular potential density grid
    sigmaLevels = np.arange(20, 30, 0.01)

    # Create a new dataset to store the interpolated velocity anomalies
    ds_interp = xr.Dataset(
        {'rmsVelAnom': (('LATITUDE_T', 'LONGITUDE_T', 'sigma0'),
                        np.full((
                            len(ds.LATITUDE_T), len(ds.LONGITUDE_T),
                            len(sigmaLevels)), 0.0
                        ))},
        coords={
            'LATITUDE_T': ds.LATITUDE_T,
            'LONGITUDE_T': ds.LONGITUDE_T,
            'sigma0': sigmaLevels
        }
    )

    # Iterate over time, lat and lon
    for time in tqdm(ds.TIME, desc="Time"):
        Uprime = ds['Uprime'].sel(TIME=time)
        Vprime = ds['Vprime'].sel(TIME=time)
        sigma0 = ds['sigma0'].sel(TIME=time)

        interpUAnom = xr.apply_ufunc(
            interp1d_np_gufunc, Uprime, sigma0, sigmaLevels,
            input_core_dims=[['DEPTH_T'], ['DEPTH_T'], ["sigma0"]],
            output_core_dims=[['sigma0']],
            vectorize=True
        )
        interpUAnom["sigma0"] = sigmaLevels
        interpUAnom = interpUAnom.where(
            (interpUAnom["sigma0"] >= sigma0.min(dim=["DEPTH_T"])) &
            (interpUAnom["sigma0"] <= sigma0.max(dim=["DEPTH_T"]))
        )

        interpVAnom = xr.apply_ufunc(
            interp1d_np_gufunc, Vprime, sigma0, sigmaLevels,
            input_core_dims=[['DEPTH_T'], ['DEPTH_T'], ["sigma0"]],
            output_core_dims=[['sigma0']],
            vectorize=True
        )
        interpVAnom["sigma0"] = sigmaLevels
        interpVAnom = interpVAnom.where(
            (interpVAnom["sigma0"] >= sigma0.min(dim=["DEPTH_T"])) &
            (interpVAnom["sigma0"] <= sigma0.max(dim=["DEPTH_T"]))
        )

        ds_interp['rmsVelAnom'] += interpUAnom**2 + interpVAnom**2

    # Take the average and square root to get the RMS velocity anomaly
    ds_interp['rmsVelAnom'] = np.sqrt(ds_interp['rmsVelAnom'] / len(ds.TIME))

    # Fill zeros with NaNs for better visualization
    ds_interp['rmsVelAnom'] = ds_interp['rmsVelAnom'].where(
        ds_interp['rmsVelAnom'] > 0)

    # Save the interpolated dataset
    ds_interp.to_netcdf(paths.ECCO2_RMS_VEL)
