"""
TEOS-10 conversions with the Gibbs SeaWater toolbox (gsw-xarray).

Adds Absolute Salinity (SA, g/kg), Conservative Temperature (CT, degC) and
potential density anomaly referenced to 0 dbar (sigma0, kg/m^3) to the three
dataset types used in this project:

* ``profile``       Argo profiles (variables temperature, salinity, z)
* ``climatology``   Roemmich-Gilson climatology (mean + anomaly fields)
* ``stateEstimate`` ECCO2 (THETA is potential temperature, SALT is treated as
                    Absolute Salinity, depth DEPTH_T)

sigma0 is used instead of e.g. sigma1 because the analysis is confined to the
upper ~2000 m (see TEOS-10 documentation).
"""

import xarray as xr
import gsw_xarray as gsw_xr


def addPotDensity(
        dataset: xr.Dataset,
        type: str = 'Profile'
) -> xr.Dataset:
    """
    Add Potential Density to the dataset.

    Parameters:
        dataset (xr.Dataset): Input dataset containing temperature data.
        type (str): Type of dataset
                    ('Profile' or 'Climatology' or 'stateEstimate').

    Returns:
        xr.Dataset: Dataset with Potential Density added.
    """

    if type.lower() == 'profile':
        # For profile data, use following variable names
        lat = dataset['lat']
        lon = dataset['lon']
        temp = dataset['temperature']
        salt = dataset['salinity']
        pres = gsw_xr.p_from_z(
            z=-dataset['z'],
            lat=lat
        )

    elif type.lower() == 'climatology':
        # For climatology data, add anomaly to mean values
        lat = dataset['LATITUDE']
        lon = dataset['LONGITUDE']
        temp = dataset['ARGO_TEMPERATURE_MEAN'] + \
            dataset['ARGO_TEMPERATURE_ANOMALY']
        salt = dataset['ARGO_SALINITY_MEAN'] + \
            dataset['ARGO_SALINITY_ANOMALY']
        pres = dataset['PRESSURE']

    elif type.lower() == 'stateestimate':
        lat = dataset['LATITUDE_T']
        lon = dataset['LONGITUDE_T']
        temp = dataset['THETA']
        salt = dataset['SALT']
        pres = gsw_xr.p_from_z(
            z=-dataset['DEPTH_T'],
            lat=lat
        )

    # July 9, 2025 Discussion: Refer TEOS-10 documentation and slides
    # for justification of using sigma_0 instead of other density
    # conversions.
    # We're using Conservative Temperature (CT) and Absolute Salinity (SA)
    # for density calculations

    # An alternate choice could be to use sigma_1, referenced to 1000 dbar,
    # but we should be fine with sigma_0, which is referenced to 0 dbar.

    # Calculate Absolute Salinity
    if type.lower() == 'stateestimate':
        SA = salt  # type: ignore
        dataset['SA'] = SA
    else:
        SA = gsw_xr.SA_from_SP(
            SP=salt,  # type: ignore
            p=pres,  # type: ignore
            lat=lat,  # type: ignore
            lon=lon  # type: ignore
        )
        dataset['SA'] = SA

    # Calculate Conservative Temperature
    if type.lower() == 'stateestimate':
        CT = gsw_xr.CT_from_pt(SA=SA, pt=temp)  # type: ignore
    else:
        CT = gsw_xr.CT_from_t(SA=SA, t=temp, p=pres)  # type: ignore
    dataset['CT'] = CT

    # Calculate Potential Density
    dataset['sigma0'] = gsw_xr.sigma0(SA=SA, CT=CT)

    return dataset
