"""
Threshold MLD algorithm according to de Boyer Montegut et al. (2004).
Implementation edited from the python-oceanmixedlayers package,
loops are replaced with vectorized operations for speed and efficiency.
"""

import numpy as np


def threshold_mld_fixedcoord(
    coordinate: np.ndarray,
    value: np.ndarray,
    delta=0.0,
    reference=0.0,
    mask_val=np.nan,
    interp=True,
    interpsurf=True,
    absdiff=False
):
    """
    Compute threshold MLD with a fixed vertical coordinate.

    The first axis is the vertical coordinate and all remaining axes are
    independent profiles. Missing values terminate a profile, matching the
    original iterative implementation.

    Parameters
    ----------
    coordinate : np.ndarray
        Vertical coordinate array, e.g. depth or pressure.
    value : np.ndarray
        Value array, e.g. temperature or density.
    delta : float, optional
        Threshold value for the MLD calculation. Same units as value.
        Default is 0.0.
    reference : float, optional
        The coordinate value at which the reference is set.
        Same units as coordinate. Default is 0.0.
    mask_val : float, optional
        Value to use for masked MLD values. Default is np.nan.
    interp : bool, optional
        Whether to interpolate the MLD to the exact threshold crossing.
        Default is True.
    interpsurf : bool, optional
        Whether to interpolate the MLD to the exact threshold crossing
        if it occurs at the surface. Default is True.
    absdiff : bool, optional
        Whether to use the absolute difference between the value and
        the reference value for the threshold calculation. Default is False.

    Returns
    -------
    mld : np.ndarray
        Mixed layer depth array with the same shape as the input value array,
        except for the first axis which is removed.
    """

    if (coordinate.shape != value.shape):
        raise ValueError(
            "The vertical coordinate and value arrays must have the same shape"
        )

    num_coord = value.shape[0]
    shape_profs = value.shape[1:]
    output_shape = shape_profs if shape_profs else (1,)

    value_2d = value.reshape(num_coord, -1)
    coordinate_2d = coordinate.reshape(num_coord, -1)
    valid = ~update_mask(value_2d, mask_val)
    contiguous = np.logical_and.accumulate(valid, axis=0)
    initially_masked = ~contiguous[0]
    last_valid = contiguous.sum(axis=0) - 1

    def gather(array: np.ndarray, indices: np.ndarray) -> np.ndarray:
        """Gather one vertical value for every flattened profile."""
        safe_indices = np.clip(indices, 0, num_coord - 1)
        return np.take_along_axis(array, safe_indices[None, :], axis=0)[0]

    reference_crossing = contiguous & (coordinate_2d > reference)
    reference_crossing[0] = False
    has_reference_crossing = reference_crossing.any(axis=0)
    reference_index = reference_crossing.argmax(axis=0)
    value_ref = gather(value_2d, last_valid)

    if np.any(has_reference_crossing):
        reference_previous = np.maximum(reference_index - 1, 0)
        value_ref_at_previous = gather(value_2d, reference_previous)
        use_surface_interpolation = (
            interpsurf & has_reference_crossing & (reference_index > 1)
        )
        if np.any(use_surface_interpolation):
            previous_coordinate = gather(coordinate_2d, reference_previous)
            crossing_coordinate = gather(coordinate_2d, reference_index)
            previous_value = value_ref_at_previous
            crossing_value = gather(value_2d, reference_index)
            interpolated = previous_value + (
                (reference - previous_coordinate)
                * (crossing_value - previous_value)
                / (crossing_coordinate - previous_coordinate)
            )
            value_ref = np.where(
                use_surface_interpolation, interpolated, value_ref)
        value_ref = np.where(
            has_reference_crossing & ~use_surface_interpolation,
            value_ref_at_previous,
            value_ref,
        )
    value_threshold = value_ref + delta

    if absdiff:
        threshold_crossing = contiguous & (
            np.abs(value_2d - value_ref[None, :]) > delta
        )
    else:
        threshold_crossing = contiguous & (
            (value_2d > value_threshold[None, :])
            & (coordinate_2d > reference)
        )
    threshold_crossing[0] = False

    has_threshold_crossing = threshold_crossing.any(axis=0)
    threshold_index = threshold_crossing.argmax(axis=0)
    mld = gather(coordinate_2d, last_valid)
    mld[initially_masked] = mask_val

    if np.any(has_threshold_crossing):
        crossing_previous = np.maximum(threshold_index - 1, 0)
        crossing_coordinate = gather(coordinate_2d, threshold_index)
        if interp:
            previous_coordinate = gather(coordinate_2d, crossing_previous)
            previous_value = gather(value_2d, crossing_previous)
            crossing_value = gather(value_2d, threshold_index)
            if absdiff:
                difference = np.abs(value_threshold - previous_value)
                slope_denominator = np.abs(crossing_value - previous_value)
            else:
                difference = value_threshold - previous_value
                slope_denominator = crossing_value - previous_value
            interpolated_mld = previous_coordinate + (
                (crossing_coordinate - previous_coordinate)
                * difference
                / slope_denominator
            )
            mld = np.where(has_threshold_crossing, interpolated_mld, mld)
        else:
            mld = np.where(has_threshold_crossing, crossing_coordinate, mld)

    return mld.reshape(output_shape)


def update_mask(val, mask_val):
    """Updates the mask"""
    return (np.isnan(val) | (val == mask_val))
