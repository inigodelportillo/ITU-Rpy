# -*- coding: utf-8 -*-
"""
Interpolation methods for the geophysical properties used to compute
propagation effects. These methods are based on those in Recommendation
ITU-R P.1144-7.

References
----------
[1] Guide to the application of the propagation methods of Radiocommunication
Study Group 3: https://www.itu.int/rec/R-REC-P.1144/en
"""
from __future__ import absolute_import
from __future__ import division
from __future__ import print_function

import numpy as np
from scipy.interpolate import griddata, RegularGridInterpolator


def is_regular_grid(lats_o, lons_o):
    """
    Determine whether the grids in lats_o and lons_o are both regular grids
    or not.

    A grid is regular if the difference (column-wise or row-wise)
    between consecutive values is constant across the grid and the axes are
    orthogonal.

    Parameters
    ----------
    lats_o : numpy.ndarray
        Grid of latitude coordinates.
    lons_o : numpy.ndarray
        Grid of longitude coordinates.

    Returns
    -------
    is_regular : bool
        True if both grids are regular and orthogonal, False otherwise.
    """
    lats_o = np.asarray(lats_o)
    lons_o = np.asarray(lons_o)
    if lats_o.ndim != 2 or lons_o.ndim != 2 or lats_o.shape != lons_o.shape:
        return False
    if lats_o.shape[0] < 2 or lats_o.shape[1] < 2:
        return False

    # Orthogonality check: latitudes constant along rows, longitudes along cols
    if not (np.allclose(np.diff(lats_o, axis=1), 0, atol=1e-7) and
            np.allclose(np.diff(lons_o, axis=0), 0, atol=1e-7)):
        return False

    Delta_lons = np.unique(np.diff(lons_o, axis=1))
    Delta_lats = np.unique(np.diff(lats_o, axis=0))

    return (
        np.allclose(Delta_lons, Delta_lons[0], rtol=1e-5, atol=0)
        and np.allclose(Delta_lats, Delta_lats[0], rtol=1e-5, atol=0)
        and (Delta_lons != 0).all()
        and (Delta_lats != 0).all()
    )


def _check_regular_grid(lats_o, lons_o):
    return is_regular_grid(lats_o, lons_o)


###############################################################################
#                       Nearest Neighbour Interpolation                       #
###############################################################################


def nearest_2D_interpolator(lats_o, lons_o, values):
    """
    Produce a 2D interpolator function using nearest-neighbour interpolation.

    If the grids are regular, this uses
    ``scipy.interpolate.RegularGridInterpolator``; otherwise, it uses
    ``scipy.interpolate.griddata``.

    Values can be interpolated from the returned function as follows:

    .. code-block:: python

      f = nearest_2D_interpolator(lat_origin, lon_origin, values_origin)
      interp_values = f(points)

    Parameters
    ----------
    lats_o : numpy.ndarray
        Latitude coordinates of the values used by the interpolator.
    lons_o : numpy.ndarray
        Longitude coordinates of the values used by the interpolator.
    values : numpy.ndarray
        Values used by the interpolator.

    Returns
    -------
    interpolator : callable
        Nearest-neighbour interpolator function.
    """
    # Determine if we are dealing with a regular grid
    if _check_regular_grid(lats_o, lons_o):
        return _nearest_2D_interpolator_reg(lats_o, lons_o, values)
    else:
        return _nearest_2D_interpolator_arb(lats_o, lons_o, values)


def _nearest_2D_interpolator_reg(lats_o, lons_o, values):
    f = RegularGridInterpolator(
        (
            np.ascontiguousarray(np.flipud(lats_o[:, 0])),
            np.ascontiguousarray(lons_o[0, :]),
        ),
        np.ascontiguousarray(np.flipud(values)),
        method="nearest",
        bounds_error=False,
    )
    return f


def _nearest_2D_interpolator_arb(lats_o, lons_o, values):
    return lambda x: griddata(
        (
            np.ascontiguousarray(lats_o.ravel()),
            np.ascontiguousarray(lons_o.ravel())
        ),
        np.ascontiguousarray(values.ravel()),
        (x[:, 0], x[:, 1]),
        "nearest",
    )


###############################################################################
#                            Bilinear Interpolation                           #
###############################################################################


def bilinear_2D_interpolator(lats_o, lons_o, values):
    """
    Produce a 2D interpolator function using bilinear interpolation.

    If the grids are regular, this uses
    ``scipy.interpolate.RegularGridInterpolator``; otherwise, it uses
    ``scipy.interpolate.griddata``.

    Values can be interpolated from the returned function as follows:

    .. code-block:: python

      f = bilinear_2D_interpolator(lat_origin, lon_origin, values_origin)
      interp_values = f(points)

    Parameters
    ----------
    lats_o : numpy.ndarray
        Latitude coordinates of the values used by the interpolator.
    lons_o : numpy.ndarray
        Longitude coordinates of the values used by the interpolator.
    values : numpy.ndarray
        Values used by the interpolator.

    Returns
    -------
    interpolator : callable
        Bilinear interpolator function.
    """
    if _check_regular_grid(lats_o, lons_o):
        return _bilinear_2D_interpolator_reg(lats_o, lons_o, values)
    else:
        return _bilinear_2D_interpolator_arb(lats_o, lons_o, values)


def _bilinear_2D_interpolator_reg(lats_o, lons_o, values):
    f = RegularGridInterpolator(
        (
            np.ascontiguousarray(np.flipud(lats_o[:, 0])),
            np.ascontiguousarray(lons_o[0, :]),
        ),
        np.ascontiguousarray(np.flipud(values)),
        method="linear",
        bounds_error=False,
    )
    return f


def _bilinear_2D_interpolator_arb(lats_o, lons_o, values):
    return lambda x: griddata(
        (
            np.ascontiguousarray(lats_o.ravel()),
            np.ascontiguousarray(lons_o.ravel())
        ),
        np.ascontiguousarray(values.ravel()),
        (x[:, 0], x[:, 1]),
        "linear",
    )


###############################################################################
#                            Bicubic Interpolation                            #
###############################################################################


def bicubic_2D_interpolator(lats_o, lons_o, values):
    """
    Produce a 2D interpolator function using bicubic interpolation.

    Values can be interpolated from the returned function as follows:

    .. code-block:: python

      f = bicubic_2D_interpolator(lat_origin, lon_origin, values_origin)
      interp_values = f(points)

    Parameters
    ----------
    lats_o : numpy.ndarray
        Latitude coordinates of the values used by the interpolator.
    lons_o : numpy.ndarray
        Longitude coordinates of the values used by the interpolator.
    values : numpy.ndarray
        Values used by the interpolator.

    Returns
    -------
    interpolator : callable
        Bicubic interpolator function.
    """
    if _check_regular_grid(lats_o, lons_o) and lats_o.shape[0] >= 4 and lats_o.shape[1] >= 4:
        return _bicubic_2D_interpolator_reg(lats_o, lons_o, values)
    else:
        return _bicubic_2D_interpolator_arb(lats_o, lons_o, values)


def _bicubic_2D_interpolator_arb(lats_o, lons_o, values):
    return lambda x: griddata(
        (
            np.ascontiguousarray(lats_o.ravel()),
            np.ascontiguousarray(lons_o.ravel())
        ),
        np.ascontiguousarray(values.ravel()),
        (x[:, 0], x[:, 1]),
        "cubic",
    )


def _bicubic_2D_interpolator_reg(lats_o, lons_o, values):
    # Ensure strictly ascending latitude and longitude axes for searchsorted
    if lats_o[-1, 0] < lats_o[0, 0]:
        lats_o = lats_o[::-1, :]
        lons_o = lons_o[::-1, :]
        values = values[::-1, :]
    if lons_o[0, -1] < lons_o[0, 0]:
        lats_o = lats_o[:, ::-1]
        lons_o = lons_o[:, ::-1]
        values = values[:, ::-1]

    lat_row = lats_o[1:-1, 1]
    lon_row = lons_o[1, 1:-1]
    lat_min = lats_o[0, 0]
    lat_max = lats_o[-1, 0]
    lon_min = lons_o[0, 0]
    lon_max = lons_o[0, -1]
    I = values

    diff_lats = (lat_row[-1] - lat_row[0]) / (len(lat_row) - 1)
    diff_lons = (lon_row[-1] - lon_row[0]) / (len(lon_row) - 1)

    def K(d):
        d = np.abs(d)
        return np.where(
            np.logical_and(d >= 0, d <= 1),
            1.5 * d**3 - 2.5 * d**2 + 1,
            np.where(
                np.logical_and(d >= 1, d <= 2),
                -0.5 * d**3 + 2.5 * d**2 - 4 * d + 2,
                0,
            ),
        )

    def interpolator(vect):
        vect_arr = np.atleast_2d(vect)
        lat = vect_arr[:, 0]
        lon = vect_arr[:, 1]

        out_of_bounds = (
            ~np.isfinite(lat) | ~np.isfinite(lon) |
            (lat < lat_min) | (lat > lat_max) |
            (lon < lon_min) | (lon > lon_max)
        )

        # Make sure that we do not hit out-of-bounds or negative wrap indices
        R = (
            (np.searchsorted(lat_row, lat, "right") - 1)
            + (np.searchsorted(lat_row, lat, "left") - 1)
        ) // 2
        C = (
            (np.searchsorted(lon_row, lon, "right") - 1)
            + (np.searchsorted(lon_row, lon, "left") - 1)
        ) // 2

        R = np.clip(R, 0, I.shape[0] - 4)
        C = np.clip(C, 0, I.shape[1] - 4)

        r = (lat - lat_row[0]) / diff_lats + 1
        c = (lon - lon_row[0]) / diff_lons + 1

        wc0 = K(c - C)
        wc1 = K(c - (C + 1))
        wc2 = K(c - (C + 2))
        wc3 = K(c - (C + 3))
        wc_sum = wc0 + wc1 + wc2 + wc3

        wr0 = K(r - R)
        wr1 = K(r - (R + 1))
        wr2 = K(r - (R + 2))
        wr3 = K(r - (R + 3))
        wr_sum = wr0 + wr1 + wr2 + wr3

        RI_Rc = (
            I[R, C] * wc0
            + I[R, C + 1] * wc1
            + I[R, C + 2] * wc2
            + I[R, C + 3] * wc3
        )
        RI_R1c = (
            I[R + 1, C] * wc0
            + I[R + 1, C + 1] * wc1
            + I[R + 1, C + 2] * wc2
            + I[R + 1, C + 3] * wc3
        )
        RI_R2_c = (
            I[R + 2, C] * wc0
            + I[R + 2, C + 1] * wc1
            + I[R + 2, C + 2] * wc2
            + I[R + 2, C + 3] * wc3
        )
        RI_R3_c = (
            I[R + 3, C] * wc0
            + I[R + 3, C + 1] * wc1
            + I[R + 3, C + 2] * wc2
            + I[R + 3, C + 3] * wc3
        )

        # Normalize by weight sum (identically 1.0 in interior, >= 1.0 in outer ring)
        # so partition of unity holds even in the unpadded outer 1-cell ring.
        with np.errstate(divide="ignore", invalid="ignore"):
            res = (
                RI_Rc * wr0
                + RI_R1c * wr1
                + RI_R2_c * wr2
                + RI_R3_c * wr3
            ) / (wc_sum * wr_sum)
        res = np.where(out_of_bounds, np.nan, res)
        return res

    return interpolator
