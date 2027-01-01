"""
Numerical methods (spatial interpolation and Gaussian quadrature integration)
for the geophysical properties used to compute propagation effects. These
methods are based on Recommendation ITU-R P.1144 (default P.1144-13, 2025-11).

References
----------
[1] Guidelines for the application of numerical methods used in propagation
methods of Radiocommunication Study Group 3:
https://www.itu.int/rec/R-REC-P.1144/en
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
from scipy.interpolate import RegularGridInterpolator, griddata

from itur._typing import NumberLike, ScalarLike


class __ITU1144__:
    """Class to model the ITU-R P.1144 recommendation.

    Guidelines for the application of numerical methods used in propagation
    methods of Radiocommunication Study Group 3.

    Available versions:

       * P.1144-13 (2025-11) (Current version)
       * P.1144-12 (2023-08) (Superseded)
       * P.1144-11 (2021-09) (Superseded)
       * P.1144-10 (2019-08) (Superseded)
       * P.1144-9 (2017-12) (Superseded)
       * P.1144-8 (2017-06) (Superseded)
       * P.1144-7 (2015-07) (Superseded)
       * P.1144-6 (2012-02) (Superseded)
       * P.1144-5 (2009-10) (Superseded)
       * P.1144-4 (2007-02) (Superseded)
       * P.1144-3 (2001-11) (Superseded)

    Not available versions:

       * P.1144-2 (2001-02) (Superseded; Table 1 guide only, no Annex 1 numerical methods)
       * P.1144-1 (1999-10) (Superseded; Table 1 guide only, no Annex 1 numerical methods)
       * P.1144-0 (1995-10) (Superseded; Table 1 guide only, no Annex 1 numerical methods)
    """

    def __init__(self, version=13):
        if version == 13:
            self.instance = _ITU1144_13_()
        elif version == 12:
            self.instance = _ITU1144_12_()
        elif version == 11:
            self.instance = _ITU1144_11_()
        elif version == 10:
            self.instance = _ITU1144_10_()
        elif version == 9:
            self.instance = _ITU1144_9_()
        elif version == 8:
            self.instance = _ITU1144_8_()
        elif version == 7:
            self.instance = _ITU1144_7_()
        elif version == 6:
            self.instance = _ITU1144_6_()
        elif version == 5:
            self.instance = _ITU1144_5_()
        elif version == 4:
            self.instance = _ITU1144_4_()
        elif version == 3:
            self.instance = _ITU1144_3_()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.1144 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def nearest_2D_interpolator(self, lats_o, lons_o, values):
        return self.instance.nearest_2D_interpolator(lats_o, lons_o, values)

    def bilinear_2D_interpolator(self, lats_o, lons_o, values):
        return self.instance.bilinear_2D_interpolator(lats_o, lons_o, values)

    def bicubic_2D_interpolator(self, lats_o, lons_o, values):
        return self.instance.bicubic_2D_interpolator(lats_o, lons_o, values)

    def bilinear_trapezoidal_interpolation(self, lat, lon, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d):
        return self.instance.bilinear_trapezoidal_interpolation(
            lat, lon, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d
        )

    def gaussian_quadrature_nodes_weights(self, n):
        return self.instance.gaussian_quadrature_nodes_weights(n)

    def gaussian_quadrature_1d(self, func, a, b, n=32):
        return self.instance.gaussian_quadrature_1d(func, a, b, n=n)

    def gaussian_quadrature_2d(self, func, a, b, c, d, n=32):
        return self.instance.gaussian_quadrature_2d(func, a, b, c, d, n=n)


def is_regular_grid(lats_o: NumberLike, lons_o: NumberLike) -> bool:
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

    # Orthogonality check: latitudes constant along rows, longitudes along cols.
    # Scale the tolerance with the grid spacing so skewed tiny-step grids are
    # not misclassified as regular.
    lat_step = float(np.max(np.abs(np.diff(lats_o, axis=0))))
    lon_step = float(np.max(np.abs(np.diff(lons_o, axis=1))))
    lat_tol = min(1e-7, 1e-5 * max(lat_step, 1e-15))
    lon_tol = min(1e-7, 1e-5 * max(lon_step, 1e-15))
    if not (np.allclose(np.diff(lats_o, axis=1), 0, atol=lat_tol) and np.allclose(np.diff(lons_o, axis=0), 0, atol=lon_tol)):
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


def _prepare_ascending_regular_grid(lats_o, lons_o, values):
    """Ensure strictly ascending 1D latitude/longitude axes for RegularGridInterpolator."""
    lat_axis = lats_o[:, 0]
    lon_axis = lons_o[0, :]
    vals = values
    if lat_axis[-1] < lat_axis[0]:
        lat_axis = lat_axis[::-1]
        vals = vals[::-1, :]
    if lon_axis[-1] < lon_axis[0]:
        lon_axis = lon_axis[::-1]
        vals = vals[:, ::-1]
    return np.ascontiguousarray(lat_axis), np.ascontiguousarray(lon_axis), np.ascontiguousarray(vals)


def _masked_mul(values, weights):
    """Multiply ``values * weights`` while treating zero weights as exact 0.0."""
    zero = 0.0 * values.unit if hasattr(values, "unit") else 0.0
    with np.errstate(invalid="ignore"):
        return np.where(weights == 0, zero, values * weights)


def masked_bilinear_combine(corners, weights):
    """Combine corner values with bilinear weights without ``0.0 * NaN``/``inf`` poisoning."""
    total = _masked_mul(corners[0], weights[0])
    for corner, weight in zip(corners[1:], weights[1:], strict=True):
        total = total + _masked_mul(corner, weight)
    return total


def bilinear_interp_2d_regular(lat_axis, lon_axis, vals, lat, lon):
    """Evaluate bilinear interpolation on strictly ascending 1D axes with zero-weight masking.

    Points outside ``[lat_axis[0], lat_axis[-1]] x [lon_axis[0], lon_axis[-1]]``
    or with non-finite coordinates return ``np.nan``. Exact grid nodes and edges
    adjacent to ``NaN``/``inf`` cells remain exact because zero-weight corners
    are masked before multiplication.
    """
    lat_arr, lon_arr = np.broadcast_arrays(np.asarray(lat, dtype=float), np.asarray(lon, dtype=float))
    out_shape = lat_arr.shape + vals.shape[2:]
    lat_f = lat_arr.ravel()
    lon_f = lon_arr.ravel()

    lat_min, lat_max = lat_axis[0], lat_axis[-1]
    lon_min, lon_max = lon_axis[0], lon_axis[-1]
    n_lat, n_lon = lat_axis.shape[0], lon_axis.shape[0]

    oob = (
        ~np.isfinite(lat_f)
        | ~np.isfinite(lon_f)
        | (lat_f < lat_min)
        | (lat_f > lat_max)
        | (lon_f < lon_min)
        | (lon_f > lon_max)
    )
    i = np.clip(np.searchsorted(lat_axis, lat_f, side="right") - 1, 0, n_lat - 2)
    j = np.clip(np.searchsorted(lon_axis, lon_f, side="right") - 1, 0, n_lon - 2)
    lat0, lat1 = lat_axis[i], lat_axis[i + 1]
    lon0, lon1 = lon_axis[j], lon_axis[j + 1]
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(oob, 0.0, (lat_f - lat0) / (lat1 - lat0))
        s = np.where(oob, 0.0, (lon_f - lon0) / (lon1 - lon0))
    if vals.ndim > 2:
        extra = (1,) * (vals.ndim - 2)
        t = t.reshape((-1, *extra))
        s = s.reshape((-1, *extra))
        oob_mask = oob.reshape((-1, *extra))
    else:
        oob_mask = oob

    res = masked_bilinear_combine(
        (vals[i, j], vals[i + 1, j], vals[i, j + 1], vals[i + 1, j + 1]),
        ((1.0 - t) * (1.0 - s), t * (1.0 - s), (1.0 - t) * s, t * s),
    )
    res = np.where(oob_mask, np.nan, res)
    return res.reshape(out_shape)


def _nearest_2D_interpolator_reg(lats_o, lons_o, values):
    lat_axis, lon_axis, vals = _prepare_ascending_regular_grid(lats_o, lons_o, values)
    f = RegularGridInterpolator(
        (lat_axis, lon_axis),
        vals,
        method="nearest",
        bounds_error=False,
    )
    return f


def _nearest_2D_interpolator_arb(lats_o, lons_o, values):
    pts = (np.ascontiguousarray(lats_o.ravel()), np.ascontiguousarray(lons_o.ravel()))
    vals = np.ascontiguousarray(values.ravel())

    def interpolator(x):
        x_arr = np.atleast_2d(x)
        return griddata(pts, vals, (x_arr[..., 0], x_arr[..., 1]), "nearest")

    return interpolator


def _bilinear_2D_interpolator_reg(lats_o, lons_o, values):
    lat_axis, lon_axis, vals = _prepare_ascending_regular_grid(lats_o, lons_o, values)
    if vals.shape[0] != lat_axis.shape[0] or vals.shape[1] != lon_axis.shape[0]:
        raise ValueError(f"values shape {vals.shape[:2]} does not match grid shape ({lat_axis.shape[0]}, {lon_axis.shape[0]})")
    if np.all(np.isfinite(vals)):
        return RegularGridInterpolator(
            (lat_axis, lon_axis),
            vals,
            method="linear",
            bounds_error=False,
        )

    def interpolator(xi):
        xi_arr = np.asarray(xi, dtype=float)
        squeeze_scalar = xi_arr.ndim == 1
        if squeeze_scalar:
            xi_arr = xi_arr[np.newaxis, :]
        out_shape = xi_arr.shape[:-1] + vals.shape[2:]
        flat = xi_arr.reshape(-1, 2)
        res = bilinear_interp_2d_regular(lat_axis, lon_axis, vals, flat[:, 0], flat[:, 1])
        if squeeze_scalar:
            return res[0]
        return res.reshape(out_shape)

    return interpolator


def _arb_griddata_interpolator(lats_o, lons_o, values, method):
    pts_lat = np.ascontiguousarray(lats_o.ravel())
    pts_lon = np.ascontiguousarray(lons_o.ravel())
    vals = np.ascontiguousarray(values.ravel())
    has_nonfinite = not np.all(np.isfinite(vals))

    def interpolator(x):
        x_arr = np.atleast_2d(x)
        q_lat = x_arr[..., 0]
        q_lon = x_arr[..., 1]
        res = griddata((pts_lat, pts_lon), vals, (q_lat, q_lon), method)
        if has_nonfinite:
            flat_lat = np.asarray(q_lat).ravel()
            flat_lon = np.asarray(q_lon).ravel()
            flat_res = np.asarray(res).ravel().copy()
            for idx in range(flat_lat.size):
                if np.isnan(flat_res[idx]):
                    match = np.where((pts_lat == flat_lat[idx]) & (pts_lon == flat_lon[idx]) & np.isfinite(vals))[0]
                    if match.size > 0:
                        flat_res[idx] = vals[match[0]]
            res = flat_res.reshape(np.shape(res))
        return res

    return interpolator


def _bilinear_2D_interpolator_arb(lats_o, lons_o, values):
    return _arb_griddata_interpolator(lats_o, lons_o, values, "linear")


def _bicubic_2D_interpolator_arb(lats_o, lons_o, values):
    return _arb_griddata_interpolator(lats_o, lons_o, values, "cubic")


def _bicubic_2D_interpolator_reg(lats_o, lons_o, values):
    if values.shape[:2] != lats_o.shape:
        raise ValueError(f"values shape {values.shape[:2]} does not match grid shape {lats_o.shape}")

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
        out_shape = vect_arr.shape[:-1]
        flat = vect_arr.reshape(-1, 2)
        lat = flat[:, 0]
        lon = flat[:, 1]

        out_of_bounds = (
            ~np.isfinite(lat) | ~np.isfinite(lon) | (lat < lat_min) | (lat > lat_max) | (lon < lon_min) | (lon > lon_max)
        )

        # Make sure that we do not hit out-of-bounds or negative wrap indices
        R = ((np.searchsorted(lat_row, lat, "right") - 1) + (np.searchsorted(lat_row, lat, "left") - 1)) // 2
        C = ((np.searchsorted(lon_row, lon, "right") - 1) + (np.searchsorted(lon_row, lon, "left") - 1)) // 2

        R = np.clip(R, 0, values.shape[0] - 4)
        C = np.clip(C, 0, values.shape[1] - 4)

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

        wc = (wc0, wc1, wc2, wc3)
        RI_Rc = masked_bilinear_combine((values[R, C], values[R, C + 1], values[R, C + 2], values[R, C + 3]), wc)
        RI_R1c = masked_bilinear_combine(
            (values[R + 1, C], values[R + 1, C + 1], values[R + 1, C + 2], values[R + 1, C + 3]), wc
        )
        RI_R2_c = masked_bilinear_combine(
            (values[R + 2, C], values[R + 2, C + 1], values[R + 2, C + 2], values[R + 2, C + 3]), wc
        )
        RI_R3_c = masked_bilinear_combine(
            (values[R + 3, C], values[R + 3, C + 1], values[R + 3, C + 2], values[R + 3, C + 3]), wc
        )

        # Normalize by weight sum (identically 1.0 in interior, >= 1.0 in outer ring)
        # so partition of unity holds even in the unpadded outer 1-cell ring.
        with np.errstate(divide="ignore", invalid="ignore"):
            res = masked_bilinear_combine((RI_Rc, RI_R1c, RI_R2_c, RI_R3_c), (wr0, wr1, wr2, wr3)) / (wc_sum * wr_sum)
        res = np.where(out_of_bounds, np.nan, res)
        if vect_arr.ndim == 2:
            return res
        return res.reshape(out_shape + values.shape[2:])

    return interpolator


class _ITU1144_13_:
    """Implementation of Recommendation ITU-R P.1144-13 (2025-11)."""

    def __init__(self):
        self.__version__ = 13
        self.year = 2025
        self.month = 11
        self.link = "https://www.itu.int/rec/R-REC-P.1144-13-202511-I/en"

    @staticmethod
    def nearest_2D_interpolator(lats_o, lons_o, values):
        if _check_regular_grid(lats_o, lons_o):
            return _nearest_2D_interpolator_reg(lats_o, lons_o, values)
        return _nearest_2D_interpolator_arb(lats_o, lons_o, values)

    @staticmethod
    def bilinear_2D_interpolator(lats_o, lons_o, values):
        if _check_regular_grid(lats_o, lons_o):
            return _bilinear_2D_interpolator_reg(lats_o, lons_o, values)
        return _bilinear_2D_interpolator_arb(lats_o, lons_o, values)

    @staticmethod
    def bicubic_2D_interpolator(lats_o, lons_o, values):
        if _check_regular_grid(lats_o, lons_o) and lats_o.shape[0] >= 4 and lats_o.shape[1] >= 4:
            return _bicubic_2D_interpolator_reg(lats_o, lons_o, values)
        return _bicubic_2D_interpolator_arb(lats_o, lons_o, values)

    @staticmethod
    def bilinear_trapezoidal_interpolation(lat, lon, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d):
        # Unwrap longitudes across the antimeridian (+/-180 deg) when the cell wraps.
        raw_span = np.maximum(
            np.maximum(np.abs(lon_b - lon_a), np.abs(lon_c - lon_a)),
            np.maximum(np.abs(lon_d - lon_a), np.abs(lon - lon_a)),
        )
        if hasattr(raw_span, "unit"):
            from astropy import units as u

            half_turn = (180.0 * u.deg).to(raw_span.unit)
            full_turn = (360.0 * u.deg).to(raw_span.unit)
        else:
            half_turn = 180.0
            full_turn = 360.0
        wraps = raw_span > half_turn
        if np.any(wraps):
            lon_ref = lon_a
            lon_b = np.where(wraps, lon_ref + (lon_b - lon_ref + half_turn) % full_turn - half_turn, lon_b)
            lon_c = np.where(wraps, lon_ref + (lon_c - lon_ref + half_turn) % full_turn - half_turn, lon_c)
            lon_d = np.where(wraps, lon_ref + (lon_d - lon_ref + half_turn) % full_turn - half_turn, lon_d)
            lon = np.where(wraps, lon_ref + (lon - lon_ref + half_turn) % full_turn - half_turn, lon)

        t = (lat - lat0) / (lat1 - lat0)
        s = (lon - lon_a + t * (lon_a - lon_c)) / (lon_b - lon_a + t * (lon_a - lon_c + lon_d - lon_b))
        return masked_bilinear_combine(
            (x_a, x_c, x_b, x_d),
            ((1.0 - s) * (1.0 - t), (1.0 - s) * t, s * (1.0 - t), t * s),
        )

    def gaussian_quadrature_nodes_weights(self, n):
        if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or int(n) < 1:
            raise ValueError("Number of Gaussian quadrature nodes 'n' must be an integer >= 1.")
        n = int(n)
        if n == 1:
            return np.array([0.0], dtype=float), np.array([2.0], dtype=float)

        eps = np.finfo(float).eps
        m = (n + 1) // 2
        X = np.empty(n, dtype=float)
        W = np.empty(n, dtype=float)

        for i in range(1, m + 1):
            xi = np.cos((4 * i - 1) / (4 * n + 2) * np.pi)
            while True:
                pm1 = 1.0
                p = xi
                pm2 = 0.0
                for j in range(2, n + 1):
                    pm2 = pm1
                    pm1 = p
                    p = (2.0 - 1.0 / j) * xi * pm1 - (1.0 - 1.0 / j) * pm2
                dp = n * (xi * p - pm1) / (xi * xi - 1.0)
                delta = p / dp
                xi = xi - delta
                if abs(delta) <= eps:
                    break
            xlast = xi + delta
            dpm1 = (n - 1) * (xlast * pm1 - pm2) / (xlast * xlast - 1.0)
            pm1 = pm1 - delta * dpm1
            wi = 2.0 * (1.0 - xi * xi) / ((n * pm1) ** 2)
            X[i - 1] = xi
            W[i - 1] = wi

        for i in range(m + 1, n + 1):
            idx = (n // 2) + m + 1 - i
            X[i - 1] = -X[idx - 1]
            W[i - 1] = W[idx - 1]

        order = np.argsort(X)
        return X[order], W[order]

    def gaussian_quadrature_1d(self, func, a, b, n=32):
        X, W = self.gaussian_quadrature_nodes_weights(n)
        half_len = 0.5 * (b - a)
        mid = 0.5 * (a + b)
        if hasattr(half_len, "unit") and hasattr(mid, "to"):
            mid = mid.to(half_len.unit)
        X_prime = mid + half_len * X
        W_prime = half_len * W
        try:
            values = func(X_prime)
        except (TypeError, ValueError):
            elems = [func(xi) for xi in X_prime]
            if hasattr(elems[0], "unit"):
                unit = elems[0].unit
                values = np.array([e.to_value(unit) for e in elems]) * unit
            else:
                values = np.asarray(elems)
        val_unit = getattr(values, "unit", None)
        w_unit = getattr(W_prime, "unit", None)
        val_arr = np.asarray(values.value if val_unit is not None else values)
        w_arr = np.asarray(W_prime.value if w_unit is not None else W_prime)
        if val_arr.ndim == 0:
            val_arr = np.broadcast_to(val_arr, w_arr.shape)
        result = np.tensordot(w_arr, val_arr, axes=([0], [0]))
        if w_unit is not None and val_unit is not None:
            return result * (w_unit * val_unit)
        if w_unit is not None:
            return result * w_unit
        if val_unit is not None:
            return result * val_unit
        return result

    def gaussian_quadrature_2d(self, func, a, b, c, d, n=32):
        X, W = self.gaussian_quadrature_nodes_weights(n)
        half_x = 0.5 * (b - a)
        mid_x = 0.5 * (a + b)
        if hasattr(half_x, "unit") and hasattr(mid_x, "to"):
            mid_x = mid_x.to(half_x.unit)
        half_z = 0.5 * (d - c)
        mid_z = 0.5 * (c + d)
        if hasattr(half_z, "unit") and hasattr(mid_z, "to"):
            mid_z = mid_z.to(half_z.unit)
        W_prime = half_x * W
        X_prime = mid_x + half_x * X
        Y_prime = half_z * W
        Z_prime = mid_z + half_z * X
        xx, zz = np.meshgrid(X_prime, Z_prime, indexing="ij")
        try:
            values = func(xx, zz)
        except (TypeError, ValueError):
            rows = [[func(X_prime[i], Z_prime[j]) for j in range(len(Z_prime))] for i in range(len(X_prime))]
            if hasattr(rows[0][0], "unit"):
                unit = rows[0][0].unit
                values = np.array([[e.to_value(unit) for e in row] for row in rows]) * unit
            else:
                values = np.asarray(rows)
        val_unit = getattr(values, "unit", None)
        wx_unit = getattr(W_prime, "unit", None)
        wy_unit = getattr(Y_prime, "unit", None)
        val_arr = np.asarray(values.value if val_unit is not None else values)
        wx_arr = np.asarray(W_prime.value if wx_unit is not None else W_prime)
        wy_arr = np.asarray(Y_prime.value if wy_unit is not None else Y_prime)
        if val_arr.ndim == 0:
            val_arr = np.broadcast_to(val_arr, (wx_arr.shape[0], wy_arr.shape[0]))
        weights_2d = np.outer(wx_arr, wy_arr)
        result = np.tensordot(weights_2d, val_arr, axes=([0, 1], [0, 1]))
        total_unit = None
        for u_part in (wx_unit, wy_unit, val_unit):
            if u_part is not None:
                total_unit = u_part if total_unit is None else total_unit * u_part
        return result * total_unit if total_unit is not None else result


class _ITU1144_12_(_ITU1144_13_):
    """Implementation of Recommendation ITU-R P.1144-12 (2023-08).

    Annex 1 numerical methods (§1a trapezoidal bi-linear, §1b square bi-linear,
    §2 bi-cubic, §3.1–§3.3 Gaussian quadrature integration) are identical to
    ITU-R P.1144-13.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 12
        self.year = 2023
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.1144-12-202308-S/en"


class _ITU1144_11_(_ITU1144_12_):
    """Implementation of Recommendation ITU-R P.1144-11 (2021-09).

    Introduced Annex 1 §3.3 (14-step algorithm to calculate Gaussian quadrature
    points and weights for arbitrary ``n >= 1``). Annex 1 numerical methods are
    identical to ITU-R P.1144-12 and P.1144-13.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 11
        self.year = 2021
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.1144-11-202109-S/en"


class _ITU1144_10_(_ITU1144_11_):
    """Implementation of Recommendation ITU-R P.1144-10 (2019-08).

    Introduced Annex 1 §3 Gaussian quadrature integration (§3.1 single integral,
    §3.2 double integral) with nodes and weights defined via supplemental tables
    only for ``n`` in ``{16, 32, 64, 128, 256}`` (the general §3.3 algorithm
    for arbitrary ``n >= 1`` was added in ITU-R P.1144-11).
    """

    _SUPPORTED_NODE_COUNTS = (16, 32, 64, 128, 256)

    def __init__(self):
        super().__init__()
        self.__version__ = 10
        self.year = 2019
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.1144-10-201908-S/en"

    def gaussian_quadrature_nodes_weights(self, n):
        if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or int(n) not in self._SUPPORTED_NODE_COUNTS:
            raise ValueError(
                "Recommendation ITU-R P.1144-10 only defines Gaussian quadrature nodes and weights "
                "for n in {16, 32, 64, 128, 256}."
            )
        return super().gaussian_quadrature_nodes_weights(n)


class _ITU1144_9_(_ITU1144_10_):
    """Implementation of Recommendation ITU-R P.1144-9 (2017-12).

    Defines Annex 1 §1a (trapezoidal bi-linear), §1b (square bi-linear), and
    §2 (bi-cubic) spatial interpolation. Gaussian quadrature integration (§3)
    was introduced in ITU-R P.1144-10.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 9
        self.year = 2017
        self.month = 12
        self.link = "https://www.itu.int/rec/R-REC-P.1144-9-201712-S/en"

    def gaussian_quadrature_nodes_weights(self, n):
        raise NotImplementedError("Gaussian quadrature nodes and weights are only defined in ITU-R P.1144-10 and later.")

    def gaussian_quadrature_1d(self, func, a, b, n=32):
        raise NotImplementedError("Gaussian quadrature integration is only defined in ITU-R P.1144-10 and later.")

    def gaussian_quadrature_2d(self, func, a, b, c, d, n=32):
        raise NotImplementedError("Gaussian quadrature integration is only defined in ITU-R P.1144-10 and later.")


class _ITU1144_8_(_ITU1144_9_):
    """Implementation of Recommendation ITU-R P.1144-8 (2017-06).

    Annex 1 numerical methods (§1a, §1b, §2) are identical to ITU-R P.1144-9.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 8
        self.year = 2017
        self.month = 6
        self.link = "https://www.itu.int/rec/R-REC-P.1144-8-201706-S/en"


class _ITU1144_7_(_ITU1144_8_):
    """Implementation of Recommendation ITU-R P.1144-7 (2015-07).

    Introduced Annex 1 §1a bi-linear interpolation on a trapezoidal grid
    alongside §1b square bi-linear and §2 bi-cubic interpolation.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 7
        self.year = 2015
        self.month = 7
        self.link = "https://www.itu.int/rec/R-REC-P.1144-7-201507-S/en"


class _ITU1144_6_(_ITU1144_7_):
    """Implementation of Recommendation ITU-R P.1144-6 (2012-02).

    Defines Annex 1 §1 bi-linear (square grid) and §2 bi-cubic interpolation.
    Trapezoidal bi-linear interpolation (§1a) was introduced in ITU-R P.1144-7.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 6
        self.year = 2012
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.1144-6-201202-S/en"

    def bilinear_trapezoidal_interpolation(self, lat, lon, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d):
        raise NotImplementedError("Bi-linear interpolation on a trapezoidal grid is only defined in ITU-R P.1144-7 and later.")


class _ITU1144_5_(_ITU1144_6_):
    """Implementation of Recommendation ITU-R P.1144-5 (2009-10).

    Annex 1 numerical methods (§1 bi-linear, §2 bi-cubic) are identical to
    ITU-R P.1144-6.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 5
        self.year = 2009
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.1144-5-200910-S/en"


class _ITU1144_4_(_ITU1144_5_):
    """Implementation of Recommendation ITU-R P.1144-4 (2007-02).

    Annex 1 numerical methods (§1 bi-linear, §2 bi-cubic) are identical to
    ITU-R P.1144-5 and P.1144-6.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 4
        self.year = 2007
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.1144-4-200702-S/en"


class _ITU1144_3_(_ITU1144_4_):
    """Implementation of Recommendation ITU-R P.1144-3 (2001-11).

    First revision to introduce Annex 1 numerical methods (§1 bi-linear and
    §2 bi-cubic interpolation over geophysical digital maps).
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 3
        self.year = 2001
        self.month = 11
        self.link = "https://www.itu.int/rec/R-REC-P.1144-3-200111-S/en"


__model = __ITU1144__()


def change_version(new_version: int) -> None:
    """Change the version of the ITU-R P.1144 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 13: Activates Recommendation ITU-R P.1144-13 (2025-11) (Current version)
          * 12: Activates Recommendation ITU-R P.1144-12 (2023-08) (Superseded)
          * 11: Activates Recommendation ITU-R P.1144-11 (2021-09) (Superseded)
          * 10: Activates Recommendation ITU-R P.1144-10 (2019-08) (Superseded)
          * 9: Activates Recommendation ITU-R P.1144-9 (2017-12) (Superseded)
          * 8: Activates Recommendation ITU-R P.1144-8 (2017-06) (Superseded)
          * 7: Activates Recommendation ITU-R P.1144-7 (2015-07) (Superseded)
          * 6: Activates Recommendation ITU-R P.1144-6 (2012-02) (Superseded)
          * 5: Activates Recommendation ITU-R P.1144-5 (2009-10) (Superseded)
          * 4: Activates Recommendation ITU-R P.1144-4 (2007-02) (Superseded)
          * 3: Activates Recommendation ITU-R P.1144-3 (2001-11) (Superseded)
    """
    global __model
    __model = __ITU1144__(new_version)


def get_version() -> int:
    """Obtain the version of the ITU-R P.1144 recommendation currently being used.

    Returns
    -------
    version : int
        The version of the ITU-R P.1144 recommendation being used.
    """
    return __model.__version__


###############################################################################
#                       Nearest Neighbour Interpolation                       #
###############################################################################


def nearest_2D_interpolator(
    lats_o: np.ndarray[Any, Any], lons_o: np.ndarray[Any, Any], values: np.ndarray[Any, Any]
) -> Callable[[Any], np.ndarray[Any, Any]]:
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
    return __model.nearest_2D_interpolator(lats_o, lons_o, values)


###############################################################################
#                            Bilinear Interpolation                           #
###############################################################################


def bilinear_2D_interpolator(
    lats_o: np.ndarray[Any, Any], lons_o: np.ndarray[Any, Any], values: np.ndarray[Any, Any]
) -> Callable[[Any], np.ndarray[Any, Any]]:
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
    return __model.bilinear_2D_interpolator(lats_o, lons_o, values)


###############################################################################
#                            Bicubic Interpolation                            #
###############################################################################


def bicubic_2D_interpolator(
    lats_o: np.ndarray[Any, Any], lons_o: np.ndarray[Any, Any], values: np.ndarray[Any, Any]
) -> Callable[[Any], np.ndarray[Any, Any]]:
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
    return __model.bicubic_2D_interpolator(lats_o, lons_o, values)


###############################################################################
#              Bilinear Interpolation on a Trapezoidal Grid (§1a)             #
###############################################################################


def bilinear_trapezoidal_interpolation(
    lat: ScalarLike | np.ndarray[Any, Any],
    lon: ScalarLike | np.ndarray[Any, Any],
    lat0: ScalarLike | np.ndarray[Any, Any],
    lat1: ScalarLike | np.ndarray[Any, Any],
    lon_a: ScalarLike | np.ndarray[Any, Any],
    lon_b: ScalarLike | np.ndarray[Any, Any],
    lon_c: ScalarLike | np.ndarray[Any, Any],
    lon_d: ScalarLike | np.ndarray[Any, Any],
    x_a: ScalarLike | np.ndarray[Any, Any],
    x_b: ScalarLike | np.ndarray[Any, Any],
    x_c: ScalarLike | np.ndarray[Any, Any],
    x_d: ScalarLike | np.ndarray[Any, Any],
) -> Any:
    """Bi-linear interpolation on a trapezoidal grid (ITU-R P.1144 Annex §1a).

    Given values at four surrounding grid points ``(lat0, lon_a)``,
    ``(lat0, lon_b)``, ``(lat1, lon_c)``, and ``(lat1, lon_d)``, computes
    the interpolated value at ``(lat, lon)``. Available in ITU-R P.1144-7
    and later.

    Parameters
    ----------
    lat : number or numpy.ndarray
        Target latitude(s).
    lon : number or numpy.ndarray
        Target longitude(s).
    lat0, lat1 : number or numpy.ndarray
        Lower and upper surrounding latitude rows.
    lon_a, lon_b : number or numpy.ndarray
        Left and right longitudes on row ``lat0``.
    lon_c, lon_d : number or numpy.ndarray
        Left and right longitudes on row ``lat1``.
    x_a, x_b, x_c, x_d : number or numpy.ndarray
        Values at ``(lat0, lon_a)``, ``(lat0, lon_b)``, ``(lat1, lon_c)``,
        and ``(lat1, lon_d)``, respectively.

    Returns
    -------
    val : float or numpy.ndarray
        Bi-linearly interpolated value(s) at ``(lat, lon)``.
    """
    return __model.bilinear_trapezoidal_interpolation(lat, lon, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d)


###############################################################################
#                   Gaussian Quadrature Integration (§3)                      #
###############################################################################


def gaussian_quadrature_nodes_weights(n: int) -> tuple[np.ndarray[Any, Any], np.ndarray[Any, Any]]:
    """Compute Gauss-Legendre quadrature nodes and weights (ITU-R P.1144 §3.3).

    Implements the 14-step algorithm in Annex §3.3 of Recommendation
    ITU-R P.1144-11 through P.1144-13 to compute the ``n`` quadrature points
    ``X_i`` in ``[-1, 1]`` and corresponding weights ``W_i``, sorted in
    ascending order of ``X_i`` (matching the official ITU-R supplemental
    tables). For ITU-R P.1144-10, only ``n`` in ``{16, 32, 64, 128, 256}`` is
    supported (matching its supplemental tables); versions P.1144-9 and earlier
    raise ``NotImplementedError``.

    Parameters
    ----------
    n : int
        Number of Gaussian quadrature points (nodes), must be >= 1 (or in
        ``{16, 32, 64, 128, 256}`` for ITU-R P.1144-10).

    Returns
    -------
    X : numpy.ndarray
        1D array of ``n`` quadrature nodes in ``(-1, 1)``, sorted ascending.
    W : numpy.ndarray
        1D array of ``n`` corresponding quadrature weights.
    """
    return __model.gaussian_quadrature_nodes_weights(n)


def gaussian_quadrature_1d(func: Callable[[np.ndarray[Any, Any]], Any], a: float, b: float, n: int = 32) -> Any:
    """Approximate a definite single integral using Gaussian quadrature (§3.1).

    Computes ``integral_a^b func(x) dx`` using ``n``-point Gauss-Legendre
    quadrature per Recommendation ITU-R P.1144 Annex §3.1.

    Parameters
    ----------
    func : callable
        Integrand ``func(x)``. May accept either a 1D numpy array or a scalar.
    a : float
        Lower limit of integration.
    b : float
        Upper limit of integration.
    n : int, optional
        Number of quadrature nodes. Default is 32.

    Returns
    -------
    integral : float or numpy.ndarray
        Approximation of the definite integral.
    """
    return __model.gaussian_quadrature_1d(func, a, b, n=n)


def gaussian_quadrature_2d(
    func: Callable[[np.ndarray[Any, Any], np.ndarray[Any, Any]], Any], a: float, b: float, c: float, d: float, n: int = 32
) -> Any:
    """Approximate a definite double integral using Gaussian quadrature (§3.2).

    Computes ``integral_c^d integral_a^b func(x, y) dx dy`` using ``n``-point
    Gauss-Legendre quadrature in each dimension per Recommendation
    ITU-R P.1144 Annex §3.2.

    Parameters
    ----------
    func : callable
        Integrand ``func(x, y)`` accepting 2D arrays of matching shape.
    a, b : float
        Lower and upper limits of integration for ``x``.
    c, d : float
        Lower and upper limits of integration for ``y``.
    n : int, optional
        Number of quadrature nodes per dimension. Default is 32.

    Returns
    -------
    integral : float or numpy.ndarray
        Approximation of the definite double integral.
    """
    return __model.gaussian_quadrature_2d(func, a, b, c, d, n=n)
