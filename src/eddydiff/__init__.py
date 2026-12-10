"""
Shared library for the eddy-diffusivity / eddy-deposition pipeline.

Modules
-------
paths     Canonical locations of every input, intermediate and final product.
grid      Spherical-grid geometry, staggered gradients, profile interpolation.
mld       Threshold mixed-layer depth (de Boyer Montegut et al., 2004).
teos10    TEOS-10 conversions (SA, CT, sigma0) for profiles, climatology, ECCO2.
regions   Lat/lon/time subsetting helpers, longitude wrapping, analysis regions.
plotting  Shared matplotlib/cartopy helpers used by the figure scripts.
"""
