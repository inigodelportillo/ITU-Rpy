# -*- coding: utf-8 -*-
from __future__ import absolute_import
from __future__ import division
from __future__ import print_function


import numpy as np
from astropy import units as u
from scipy.optimize import bisect
import scipy.stats as stats

from itur.models.itu1510 import surface_month_mean_temperature
from itur.models.itu1144 import bilinear_2D_interpolator
from itur.utils import (prepare_input_array, prepare_output_array,
                        load_data_interpolator, prepare_quantity,
                        get_input_type)


class __ITU837():
    """Characteristics of precipitation for propagation modelling.

    Available versions include:

       * P.837-6 (02/12) (Superseded)
       * P.837-7 (06/17) (Superseded)

    Not available versions:

       * P.837-1 (08/94) (Superseded)
       * P.837-2 (10/99) (Superseded)
       * P.837-3 (02/01) (Superseded)
       * P.837-4 (04/03) (Superseded)
       * P.837-5 (08/07) (Superseded)
    """
    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.837 recommendation.

    def __init__(self, version=7):
        if version == 7:
            self.instance = _ITU837_7()
        elif version == 6:
            self.instance = _ITU837_6()
#        elif version == 5:
#            self.instance = _ITU837_5()
#        elif version == 4:
#            self.instance = _ITU837_4()
#        elif version == 3:
#            self.instance = _ITU837_3()
#        elif version == 2:
#            self.instance = _ITU837_2()
#        elif version == 1:
#            self.instance = _ITU837_1()
        else:
            raise ValueError(
                f"Version {version} is not implemented for the ITU-R P.837 model."
            )

        self._Pr6 = {}
        self._Mt = {}
        self._Beta = {}
        self._R001 = {}

    @property
    def __version__(self):
        return self.instance.__version__

    def rainfall_probability(self, lat, lon):
        # Abstract method to compute the rainfall probability
        return self.instance.rainfall_probability(lat, lon)

    def rainfall_rate(self, lat, lon, p, mode='approx'):
        # Abstract method to compute the rainfall rate
        fcn = np.vectorize(
            self.instance.rainfall_rate,
            excluded=[0, 1, 3],
            otypes=[np.ndarray]
        )
        return np.array(fcn(lat, lon, p, mode).tolist())

    def unavailability_from_rainfall_rate(self, lat, lon, R):
        # Abstract method to compute unavailability from rainfall rate
        return self.instance.unavailability_from_rainfall_rate(lat, lon, R)


class _ITU837_7():

    def __init__(self):
        self.__version__ = 7
        self.year = 2017
        self.month = 6
        self.link = 'https://www.itu.int/rec/R-REC-P.837-7-201706-S/en'

        self.months = np.array([
            1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12
        ])
        self._Mt = {}
        self._R001 = {}

    def Mt(self, lat, lon, m):
        if not self._Mt:
            for _m in self.months:
                self._Mt[_m] = load_data_interpolator(
                    "837/v7_lat_mt.npz",
                    "837/v7_lon_mt.npz",
                    f"837/v7_mt_month{_m:02d}.npz",
                    bilinear_2D_interpolator,
                )

        # In this recommendation the longitude is encoded with format -180 to
        # 180 whereas we always use 0 - 360 encoding
        lon = np.array(lon)
        lon[lon > 180] = lon[lon > 180] - 360
        return self._Mt[m](
            np.array([lat.ravel(), lon.ravel()]).T
        ).reshape(lat.shape)

    def R001(self, lat, lon):
        if not self._R001:
            self._R001 = load_data_interpolator(
                '837/v7_lat_r001.npz',
                '837/v7_lon_r001.npz',
                '837/v7_r001.npz',
                bilinear_2D_interpolator
            )

        # In this recommendation the longitude is encoded with format -180 to
        # 180 whereas we always use 0 - 360 encoding
        lon = np.array(lon)
        lon[lon > 180] = lon[lon > 180] - 360
        return self._R001(
            np.array([lat.ravel(), lon.ravel()]).T
        ).reshape(lat.shape)

    def _monthly_rain_params(self, lat_d, lon_d):
        lat_f = lat_d.flatten()
        lon_f = lon_d.flatten()

        Nii = np.array([[
            31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31
        ]])

        # Step 2: For each month, determine the monthly mean surface
        # temperature (K)
        Tii = np.atleast_2d(
            surface_month_mean_temperature(lat_f, lon_f, self.months).value.T
        )

        # Step 3: For each month, determine the monthly mean total rainfall
        MTii = np.array([
            self.Mt(lat_f, lon_f, m) for m in self.months
        ]).T

        # Step 4: Convert monthly mean surface temperature from K to deg C
        tii = Tii - 273.15

        # Step 5: For each month number, calculate rii
        rii = np.where(
            np.isnan(tii),
            np.nan,
            np.where(
                tii >= 0,
                0.5874 * np.exp(0.0883 * tii),
                0.5874
            ),
        )  # Eq. 1

        # Step 6a: For each month number, calculate the probability of rain
        P0ii = 100 * MTii / (24 * Nii * rii)  # Eq. 2

        # Step 6b: Cap monthly rain probability at 70%
        rii = np.where(
            P0ii > 70,
            100 / 70. * MTii / (24 * Nii),
            rii
        )
        P0ii = np.where(P0ii > 70, 70, P0ii)

        # Step 7: Calculate the annual probability of rain, P0anual
        P0anual = np.sum(Nii * P0ii, axis=-1) / 365.25  # Eq. 3

        return Nii, P0ii, rii, P0anual

    def rainfall_probability(self, lat_d, lon_d):
        """

        """
        _, _, _, P0anual = self._monthly_rain_params(lat_d, lon_d)
        return P0anual.reshape(lat_d.shape)

    def rainfall_rate(self, lat_d, lon_d, p, mode='approx'):
        """
        """
        if mode not in ('approx', 'exact'):
            raise ValueError(
                f"Invalid mode '{mode}'. Valid values are 'approx' and 'exact'."
            )
        if p == 0.01 and mode == 'approx':
            return self.R001(lat_d, lon_d)

        Nii, P0ii, rii, P0anual = self._monthly_rain_params(lat_d, lon_d)
        Nii_1d = Nii[0]

        # Step 8: Compute the rainfall rate exceeded for p independently for
        # each location
        out = np.empty(len(P0anual), dtype=float)
        for i, P0_i in enumerate(P0anual):
            if np.isnan(P0_i) or np.isnan(p) or p <= 0:
                out[i] = np.nan
            elif p >= P0_i or P0_i == 0:
                out[i] = 0.0
            else:
                P0ii_i = P0ii[i]
                log_rii_i = np.log(rii[i])

                def f_Rp(Rref):
                    P_r_ge_Rii = P0ii_i * stats.norm.sf(
                        (np.log(Rref) + 0.7938 - log_rii_i) / 1.26
                    )
                    P_r_ge_R = np.sum(Nii_1d * P_r_ge_Rii) / 365.25
                    return 100.0 * (P_r_ge_R / p - 1.0)

                lo = 1e-10
                hi = 1000.0
                while f_Rp(hi) > 0:
                    hi *= 2.0
                while f_Rp(lo) < 0 and lo > 1e-300:
                    lo *= 1e-3
                if f_Rp(lo) < 0:
                    out[i] = 0.0
                else:
                    out[i] = bisect(f_Rp, lo, hi, xtol=1e-12, rtol=1e-7)

        return out.reshape(lat_d.shape)

    def unavailability_from_rainfall_rate(self, lat_d, lon_d, R):
        """Closed-form exceedance probability p(R) from P.837-7 Annex 1."""
        lat_b, lon_b, R_b = np.broadcast_arrays(
            lat_d, lon_d, np.asarray(R, dtype=float)
        )
        Nii, P0ii, rii, P0anual = self._monthly_rain_params(lat_b, lon_b)
        R_f = R_b.ravel()[:, np.newaxis]

        with np.errstate(divide='ignore', invalid='ignore'):
            log_R = np.where(R_f > 0, np.log(R_f), -np.inf)
            P_r_ge_Rii = P0ii * stats.norm.sf(
                (log_R + 0.7938 - np.log(rii)) / 1.26
            )
            p_exceed = np.sum(Nii * P_r_ge_Rii, axis=-1) / 365.25

        p_exceed = np.where(R_b.ravel() <= 0, P0anual, p_exceed)
        p_exceed = np.where(np.isnan(P0anual) | np.isnan(R_b.ravel()),
                            np.nan, p_exceed)
        return p_exceed.reshape(lat_b.shape)


class _ITU837_6():

    def __init__(self):
        self.__version__ = 6
        self.year = 2012
        self.month = 2
        self.link = 'https://www.itu.int/rec/R-REC-P.837-6-201202-S/en'

        self._Pr6 = {}
        self._Mt = {}
        self._Beta = {}

    def Pr6(self, lat, lon):
        if not self._Pr6:
            self._Pr6 = load_data_interpolator(
                '837/esarain_lat_v5.npz', '837/esarain_lon_v5.npz',
                '837/esarain_pr6_v5.npz', bilinear_2D_interpolator,
                flip_ud=False)

        return self._Pr6(
            np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def Mt(self, lat, lon):
        if not self._Mt:
            self._Mt = load_data_interpolator(
                '837/esarain_lat_v5.npz', '837/esarain_lon_v5.npz',
                '837/esarain_mt_v5.npz', bilinear_2D_interpolator,
                flip_ud=False)

        return self._Mt(
            np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def Beta(self, lat, lon):
        if not self._Beta:
            self._Beta = load_data_interpolator(
                '837/esarain_lat_v5.npz', '837/esarain_lon_v5.npz',
                '837/esarain_beta_v5.npz', bilinear_2D_interpolator,
                flip_ud=False)

        return self._Beta(
            np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def rainfall_probability(self, lat_d, lon_d):
        """

        """
        Pr6 = self.Pr6(lat_d, lon_d)
        Mt = self.Mt(lat_d, lon_d)
        Beta = self.Beta(lat_d, lon_d)

        # Step 3: Convert MT and β to Mc and Ms as follows:
        Ms = (1 - Beta) * Mt

        # Step 4: Derive the percentage probability of rain in an average year,
        # P0:
        with np.errstate(divide='ignore', invalid='ignore'):
            P0 = np.where(Pr6 > 0,
                          Pr6 * (1 - np.exp(-0.0079 * (Ms / Pr6))),
                          0.0)  # Eq. 1
        P0 = np.where(np.isnan(Pr6) | np.isnan(Ms), np.nan, P0)

        return P0

    def rainfall_rate(self, lat_d, lon_d, p, mode=None):
        """
        """
        if mode is not None and mode not in ('approx', 'exact'):
            raise ValueError(
                f"Invalid mode '{mode}'. Valid values are 'approx' and 'exact'."
            )
        Pr6 = self.Pr6(lat_d, lon_d)
        Mt = self.Mt(lat_d, lon_d)
        Beta = self.Beta(lat_d, lon_d)

        # Step 3: Convert MT and β to Mc and Ms as follows:
        Mc = Beta * Mt
        Ms = (1 - Beta) * Mt

        # Step 4: Derive the percentage probability of rain in an average year,
        # P0:
        with np.errstate(divide='ignore', invalid='ignore'):
            P0 = np.where(Pr6 > 0,
                          Pr6 * (1 - np.exp(-0.0079 * (Ms / Pr6))),
                          0.0)  # Eq. 1
            P0 = np.where(np.isnan(Pr6) | np.isnan(Ms), np.nan, P0)

            # Step 5: Derive the rainfall rate, Rp, exceeded for p% of the
            # average year, where p <= P0, from:
            def computeRp(P0, Mc, Ms):
                a = 1.09                        # Eq. 2d
                b = (Mc + Ms) / (21797 * P0)    # Eq. 2e
                c = 26.02 * b                   # Eq. 2f

                A = a * b                       # Eq. 2a
                B = a + c * np.log(p / P0)      # Eq. 2b
                C = np.log(p / P0)              # Eq. 2c

                Rp = (-B + np.sqrt(B**2 - 4 * A * C)) / (2 * A)  # Eq. 2

                return Rp

            # Return NaN for invalid inputs/OOB, 0 where p >= P0 or P0 <= 0
            Rp = np.where(
                np.isnan(P0) | np.isnan(p) | (p <= 0),
                np.nan,
                np.where((p >= P0) | (P0 <= 0), 0.0, computeRp(P0, Mc, Ms)),
            )
        return Rp

    def unavailability_from_rainfall_rate(self, lat_d, lon_d, R):
        """Closed-form exceedance probability p(R) from P.837-6 Eq. (2)."""
        lat_b, lon_b, R_b = np.broadcast_arrays(
            lat_d, lon_d, np.asarray(R, dtype=float)
        )
        Pr6 = self.Pr6(lat_b, lon_b)
        Mt = self.Mt(lat_b, lon_b)
        Beta = self.Beta(lat_b, lon_b)
        Mc = Beta * Mt
        Ms = (1 - Beta) * Mt

        with np.errstate(divide='ignore', invalid='ignore'):
            P0 = np.where(Pr6 > 0,
                          Pr6 * (1 - np.exp(-0.0079 * (Ms / Pr6))),
                          0.0)
            P0 = np.where(np.isnan(Pr6) | np.isnan(Ms), np.nan, P0)
            a = 1.09
            b = (Mc + Ms) / (21797 * P0)
            c = 26.02 * b
            R_pos = np.maximum(R_b, 0.0)
            p_exceed = np.where(
                P0 > 0,
                np.where(
                    np.isposinf(R_pos),
                    0.0,
                    P0 * np.exp(-a * R_pos * (1 + b * R_pos) / (1 + c * R_pos)),
                ),
                0.0,
            )

        p_exceed = np.where(np.isnan(P0) | np.isnan(R_b), np.nan, p_exceed)
        return p_exceed.reshape(lat_b.shape)


global __model  # noqa: F824
__model = __ITU837()


def change_version(new_version):
    """
    Change the version of the ITU-R P.837 recommendation currently being used.

    This function changes the model used for the ITU-R P.837 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 7: Activates Recommendation ITU-R P.837-7 (06/17) (Superseded)
          * 6: Activates Recommendation ITU-R P.837-6 (02/12) (Superseded)
    """
    global __model
    __model = __ITU837(new_version)


def get_version():
    """
    Obtain the version of the ITU-R P.837 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def rainfall_probability(lat, lon):
    """
    Compute the percentage probability of rain in an average year, P0, at a
    given location.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).

    Returns
    -------
    P0 : Quantity
        Percentage probability of rain in an average year (%).

    References
    ----------
    [1] Characteristics of precipitation for propagation modelling:
    https://www.itu.int/rec/R-REC-P.837/en
    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, 'Latitude')
    lon_val = prepare_quantity(lon, u.deg, 'Longitude')
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(
        prepare_input_array(lat_val), prepare_input_array(lon_val)
    )
    lon_arr = np.mod(lon_arr, 360)
    val = __model.rainfall_probability(lat_arr, lon_arr)
    return prepare_output_array(val, type_output) * u.pct


def rainfall_rate(lat, lon, p, mode='approx'):
    """
    Compute the rainfall rate exceeded for p% of the average year at a
    given location.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    p : number or Quantity
        Percentage of time of the average year exceeded (%).
    mode : string, optional
        Mode for determining the rainfall rate when the percentage of time
        exceeded ``p`` is 0.01 in ITU-R P.837-7. Valid values are ``'approx'``
        (uses the precomputed R001 data table from ITU-R P.837 Annex 1 Note 1)
        or ``'exact'`` (uses the iterative procedure described in ITU-R P.837
        Annex 1). Default is ``'approx'``.

    Returns
    -------
    Rp : Quantity
        Rainfall rate exceeded for p% of the average year (mm/h).

    References
    ----------
    [1] Characteristics of precipitation for propagation modelling:
    https://www.itu.int/rec/R-REC-P.837/en
    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, 'Latitude')
    lon_val = prepare_quantity(lon, u.deg, 'Longitude')
    p = prepare_quantity(p, u.pct, 'Percentage of time')
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(
        prepare_input_array(lat_val), prepare_input_array(lon_val)
    )
    lon_arr = np.mod(lon_arr, 360)
    val = __model.rainfall_rate(lat_arr, lon_arr, p, mode=mode)
    return prepare_output_array(val, type_output) * u.mm / u.hr


def unavailability_from_rainfall_rate(lat, lon, R):
    """Compute the percentage of time of the average year that a given rainfall
    rate (R) is exceeded at a given location.

    Uses the exact closed-form exceedance probability expression from
    ITU-R P.837-7 (Annex 1 Eqs. 4-5) or ITU-R P.837-6 (Eq. 2).

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitude of the receiver point (deg).
    lon : number, sequence, or numpy.ndarray
        Longitude of the receiver point (deg).
    R : number, sequence, or numpy.ndarray
        Rainfall rate (mm/h).

    Returns
    -------
    p : Quantity
        Percentage of time of the average year that rainfall rate R is
        exceeded (%).

    References
    ----------
    [1] Characteristics of precipitation for propagation modelling:
    https://www.itu.int/rec/R-REC-P.837/en
    """
    R_val = prepare_quantity(R, u.mm / u.hr, 'Rain rate')
    lat_val = prepare_quantity(lat, u.deg, 'Latitude')
    lon_val = prepare_quantity(lon, u.deg, 'Longitude')
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    elif np.ndim(lat_val) == 0 and np.ndim(R_val) > 0:
        type_output = get_input_type(R)
    else:
        type_output = get_input_type(lat)
    lat_arr, lon_arr = np.broadcast_arrays(
        prepare_input_array(lat_val), prepare_input_array(lon_val)
    )
    lon_arr = np.mod(lon_arr, 360)
    val = __model.unavailability_from_rainfall_rate(lat_arr, lon_arr, R_val)
    return prepare_output_array(val, type_output) * u.pct
