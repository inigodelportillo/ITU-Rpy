from __future__ import annotations

import numpy as np
from astropy import units as u
from scipy import stats
from scipy.optimize import bisect

from itur._typing import ApproximationMode, NumberLike
from itur.models.itu1144 import bilinear_2D_interpolator
from itur.models.itu1510 import surface_month_mean_temperature
from itur.utils import get_input_type, load_data_interpolator, prepare_input_array, prepare_output_array, prepare_quantity


def _validate_month(m):
    """Validate that a month index is an integer in 1..12 (rejecting booleans)."""
    if isinstance(m, (bool, np.bool_)) or not isinstance(m, (int, np.integer)):
        raise TypeError(f"Month index must be an integer between 1 and 12, got {m!r}.")
    m_int = int(m)
    if not 1 <= m_int <= 12:
        raise ValueError(f"Month index must be between 1 and 12, got {m_int}.")
    return m_int


class __ITU837:
    """Characteristics of precipitation for propagation modelling.

    Available versions include:

       * P.837-8 (2025-09) (Current version)
       * P.837-7 (2017-06) (Superseded)
       * P.837-6 (2012-02) (Superseded)
       * P.837-5 (2007-08) (Superseded)

    Not available versions:

       * P.837-4 (2003-04) (Superseded; requires unavailable ITU ECMWF ERA-15 1.5° ESARAIN maps)
       * P.837-3 (2001-02) (Superseded; requires unavailable ITU ECMWF ERA-15 1.5° ESARAIN maps)
       * P.837-2 (1999-10) (Superseded; requires unavailable ITU ECMWF ERA-15 1.5° ESARAIN maps)
       * P.837-1 (1994-08) (Superseded; rain-climate zone contours require unavailable ITU RAINZONE data)
       * P.837-0 (1992) (Superseded; CCIR text and rain-climate zone data unavailable on ITU)
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.837 recommendation.

    def __init__(self, version=8):
        if version == 8:
            self.instance = _ITU837_8()
        elif version == 7:
            self.instance = _ITU837_7()
        elif version == 6:
            self.instance = _ITU837_6()
        elif version == 5:
            self.instance = _ITU837_5()
        #        elif version == 4:
        #            self.instance = _ITU837_4()
        #        elif version == 3:
        #            self.instance = _ITU837_3()
        #        elif version == 2:
        #            self.instance = _ITU837_2()
        #        elif version == 1:
        #            self.instance = _ITU837_1()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.837 model.")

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

    def rainfall_rate(self, lat, lon, p, mode="approx"):
        # Abstract method to compute the rainfall rate
        fcn = np.vectorize(self.instance.rainfall_rate, excluded=[0, 1, 3], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, p, mode).tolist())

    def unavailability_from_rainfall_rate(self, lat, lon, R):
        # Abstract method to compute unavailability from rainfall rate
        return self.instance.unavailability_from_rainfall_rate(lat, lon, R)

    def monthly_rainfall_probability(self, lat, lon, m):
        if np.ndim(m) == 0:
            return self.instance.monthly_rainfall_probability(lat, lon, m)
        fcn = np.vectorize(self.instance.monthly_rainfall_probability, excluded=[0, 1], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, m).tolist())

    def monthly_rainfall_rate(self, lat, lon, p, m):
        if np.ndim(p) == 0 and np.ndim(m) == 0:
            return self.instance.monthly_rainfall_rate(lat, lon, p, m)
        fcn = np.vectorize(self.instance.monthly_rainfall_rate, excluded=[0, 1], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, p, m).tolist())

    def monthly_unavailability_from_rainfall_rate(self, lat, lon, R, m):
        if np.ndim(m) == 0:
            return self.instance.monthly_unavailability_from_rainfall_rate(lat, lon, R, m)
        fcn = np.vectorize(self.instance.monthly_unavailability_from_rainfall_rate, excluded=[0, 1, 2], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, R, m).tolist())


class _ITU837_7:
    def __init__(self):
        self.__version__ = 7
        self.year = 2017
        self.month = 6
        self.link = "https://www.itu.int/rec/R-REC-P.837-7-201706-S/en"

        self.months = np.array([1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12])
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
        return self._Mt[m](np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def R001(self, lat, lon):
        if not self._R001:
            self._R001 = load_data_interpolator(
                "837/v7_lat_r001.npz", "837/v7_lon_r001.npz", "837/v7_r001.npz", bilinear_2D_interpolator
            )

        # In this recommendation the longitude is encoded with format -180 to
        # 180 whereas we always use 0 - 360 encoding
        lon = np.array(lon)
        lon[lon > 180] = lon[lon > 180] - 360
        return self._R001(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def _monthly_rain_params(self, lat_d, lon_d):
        lat_f = lat_d.flatten()
        lon_f = lon_d.flatten()

        Nii = np.array([[31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]])

        # Step 2: For each month, determine the monthly mean surface
        # temperature (K)
        Tii = np.atleast_2d(surface_month_mean_temperature(lat_f, lon_f, self.months).value.T)

        # Step 3: For each month, determine the monthly mean total rainfall
        MTii = np.array([self.Mt(lat_f, lon_f, m) for m in self.months]).T

        # Step 4: Convert monthly mean surface temperature from K to deg C
        tii = Tii - 273.15

        # Step 5: For each month number, calculate rii
        rii = np.where(
            np.isnan(tii),
            np.nan,
            np.where(tii >= 0, 0.5874 * np.exp(0.0883 * tii), 0.5874),
        )  # Eq. 1

        # Step 6a: For each month number, calculate the probability of rain
        P0ii = 100 * MTii / (24 * Nii * rii)  # Eq. 2

        # Step 6b: Cap monthly rain probability at 70%
        rii = np.where(P0ii > 70, 100 / 70.0 * MTii / (24 * Nii), rii)
        P0ii = np.where(P0ii > 70, 70, P0ii)

        # Step 7: Calculate the annual probability of rain, P0anual
        P0anual = np.sum(Nii * P0ii, axis=-1) / 365.25  # Eq. 3

        return Nii, P0ii, rii, P0anual

    def rainfall_probability(self, lat_d, lon_d):
        """ """
        _, _, _, P0anual = self._monthly_rain_params(lat_d, lon_d)
        return P0anual.reshape(lat_d.shape)

    def rainfall_rate(self, lat_d, lon_d, p, mode="approx"):
        """ """
        if mode not in ("approx", "exact"):
            raise ValueError(f"Invalid mode '{mode}'. Valid values are 'approx' and 'exact'.")
        if p == 0.01 and mode == "approx":
            return self.R001(lat_d, lon_d)

        Nii, P0ii, rii, P0anual = self._monthly_rain_params(lat_d, lon_d)
        Nii_1d = Nii[0]

        # Step 8: Compute the rainfall rate exceeded for p independently for
        # each location
        out = np.empty(len(P0anual), dtype=float)
        for i, P0_i in enumerate(P0anual):
            if np.isnan(P0_i) or np.isnan(p) or p <= 0 or p > 100:
                out[i] = np.nan
            elif p >= P0_i or P0_i == 0:
                out[i] = 0.0
            else:
                P0ii_i = P0ii[i]
                log_rii_i = np.log(rii[i])

                def f_Rp(Rref, P0ii_i=P0ii_i, log_rii_i=log_rii_i):
                    P_r_ge_Rii = P0ii_i * stats.norm.sf((np.log(Rref) + 0.7938 - log_rii_i) / 1.26)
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
        lat_b, lon_b, R_b = np.broadcast_arrays(lat_d, lon_d, np.asarray(R, dtype=float))
        Nii, P0ii, rii, P0anual = self._monthly_rain_params(lat_b, lon_b)
        R_f = R_b.ravel()[:, np.newaxis]

        with np.errstate(divide="ignore", invalid="ignore"):
            log_R = np.where(R_f > 0, np.log(R_f), -np.inf)
            P_r_ge_Rii = P0ii * stats.norm.sf((log_R + 0.7938 - np.log(rii)) / 1.26)
            p_exceed = np.sum(Nii * P_r_ge_Rii, axis=-1) / 365.25

        R_flat = R_b.ravel()
        p_exceed = np.where(R_flat == 0, P0anual, p_exceed)
        p_exceed = np.where(np.isnan(P0anual) | np.isnan(R_flat) | (R_flat < 0), np.nan, p_exceed)
        return p_exceed.reshape(lat_b.shape)

    def monthly_rainfall_probability(self, lat_d, lon_d, m):
        raise NotImplementedError(
            f"Monthly rainfall statistics are not implemented in Recommendation ITU-R P.837-{self.__version__}."
        )

    def monthly_rainfall_rate(self, lat_d, lon_d, p, m):
        raise NotImplementedError(
            f"Monthly rainfall statistics are not implemented in Recommendation ITU-R P.837-{self.__version__}."
        )

    def monthly_unavailability_from_rainfall_rate(self, lat_d, lon_d, R, m):
        raise NotImplementedError(
            f"Monthly rainfall statistics are not implemented in Recommendation ITU-R P.837-{self.__version__}."
        )


class _ITU837_8(_ITU837_7):
    """Implementation of Recommendation ITU-R P.837-8 (2025-09)."""

    _DAYS_PER_MONTH = (31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)

    def __init__(self):
        super().__init__()
        self.__version__ = 8
        self.year = 2025
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.837-8-202509-I/en"

    def _single_month_rain_params(self, lat_d, lon_d, m):
        """Compute monthly rain probability P0ii (%) and mean rain rate rii (mm/h) for month m."""
        m_int = _validate_month(m)
        lat_f = lat_d.flatten()
        lon_f = lon_d.flatten()
        N_m = self._DAYS_PER_MONTH[m_int - 1]

        # Steps 2-4: Monthly mean surface temperature (deg C) and monthly total rainfall (mm)
        T_m = np.asarray(surface_month_mean_temperature(lat_f, lon_f, m_int).value, dtype=float)
        MT_m = np.asarray(self.Mt(lat_f, lon_f, m_int), dtype=float)
        t_m = T_m - 273.15

        # Step 5: Eq. (1)
        r_m = np.where(np.isnan(t_m), np.nan, np.where(t_m >= 0, 0.5874 * np.exp(0.0883 * t_m), 0.5874))

        # Step 6a: Eq. (2)
        P0_m = 100.0 * MT_m / (24.0 * N_m * r_m)

        # Step 6b: Cap monthly rain probability at 70%
        r_m = np.where(P0_m > 70.0, (100.0 / 70.0) * MT_m / (24.0 * N_m), r_m)
        P0_m = np.where(P0_m > 70.0, 70.0, P0_m)

        return P0_m, r_m

    def monthly_rainfall_probability(self, lat_d, lon_d, m):
        """Monthly probability of rain P0ii (%) per ITU-R P.837-8 Annex 1 Step 6."""
        P0_m, _ = self._single_month_rain_params(lat_d, lon_d, m)
        return P0_m.reshape(lat_d.shape)

    def monthly_rainfall_rate(self, lat_d, lon_d, p, m):
        """Monthly rainfall rate Rp_ii (mm/h) exceeded for p% of month m per ITU-R P.837-8 Annex 1 Step 8a.

        Solves Eq. (4) analytically:
            P_ii(R > R_ref) = P0_ii * Q((ln(R_ref) + 0.7938 - ln(r_ii)) / 1.26) = p
            => R_p_ii = r_ii * exp(1.26 * Q^{-1}(p / P0_ii) - 0.7938)
        """
        P0_m, r_m = self._single_month_rain_params(lat_d, lon_d, m)
        p_val = float(p)
        if np.isnan(p_val) or p_val <= 0 or p_val > 100:
            return np.full(lat_d.shape, np.nan, dtype=float)

        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = p_val / P0_m
            valid = (P0_m > 0) & (p_val < P0_m)
            # Use safe ratio inside isf to avoid RuntimeWarning on out-of-range entries
            safe_ratio = np.where(valid, ratio, 0.5)
            rp = r_m * np.exp(1.26 * stats.norm.isf(safe_ratio) - 0.7938)
            out = np.where(np.isnan(P0_m), np.nan, np.where(valid, rp, 0.0))
        return out.reshape(lat_d.shape)

    def monthly_unavailability_from_rainfall_rate(self, lat_d, lon_d, R, m):
        """Closed-form monthly exceedance probability P_ii(R) (%) from P.837-8 Annex 1 Eq. (4)."""
        lat_b, lon_b, R_b = np.broadcast_arrays(lat_d, lon_d, np.asarray(R, dtype=float))
        P0_m, r_m = self._single_month_rain_params(lat_b, lon_b, m)
        R_f = R_b.ravel()

        with np.errstate(divide="ignore", invalid="ignore"):
            log_R = np.where(R_f > 0, np.log(R_f), -np.inf)
            p_exceed = P0_m * stats.norm.sf((log_R + 0.7938 - np.log(r_m)) / 1.26)

        p_exceed = np.where(R_f == 0, P0_m, p_exceed)
        p_exceed = np.where(np.isnan(P0_m) | np.isnan(R_f) | (R_f < 0), np.nan, p_exceed)
        return p_exceed.reshape(lat_b.shape)


class _ITU837_6:
    def __init__(self):
        self.__version__ = 6
        self.year = 2012
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.837-6-201202-S/en"

        self._Pr6 = {}
        self._Mt = {}
        self._Beta = {}

    def Pr6(self, lat, lon):
        if not self._Pr6:
            self._Pr6 = load_data_interpolator(
                "837/esarain_lat_v5.npz",
                "837/esarain_lon_v5.npz",
                "837/esarain_pr6_v5.npz",
                bilinear_2D_interpolator,
                flip_ud=False,
            )

        return self._Pr6(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def Mt(self, lat, lon):
        if not self._Mt:
            self._Mt = load_data_interpolator(
                "837/esarain_lat_v5.npz",
                "837/esarain_lon_v5.npz",
                "837/esarain_mt_v5.npz",
                bilinear_2D_interpolator,
                flip_ud=False,
            )

        return self._Mt(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def Beta(self, lat, lon):
        if not self._Beta:
            self._Beta = load_data_interpolator(
                "837/esarain_lat_v5.npz",
                "837/esarain_lon_v5.npz",
                "837/esarain_beta_v5.npz",
                bilinear_2D_interpolator,
                flip_ud=False,
            )

        return self._Beta(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def rainfall_probability(self, lat_d, lon_d):
        """ """
        Pr6 = self.Pr6(lat_d, lon_d)
        Mt = self.Mt(lat_d, lon_d)
        Beta = self.Beta(lat_d, lon_d)

        # Step 3: Convert MT and β to Mc and Ms as follows:
        Ms = (1 - Beta) * Mt

        # Step 4: Derive the percentage probability of rain in an average year,
        # P0:
        with np.errstate(divide="ignore", invalid="ignore"):
            P0 = np.where(Pr6 > 0, Pr6 * (1 - np.exp(-0.0079 * (Ms / Pr6))), 0.0)  # Eq. 1
        P0 = np.where(np.isnan(Pr6) | np.isnan(Ms), np.nan, P0)

        return P0

    def rainfall_rate(self, lat_d, lon_d, p, mode=None):
        """ """
        if mode is not None and mode not in ("approx", "exact"):
            raise ValueError(f"Invalid mode '{mode}'. Valid values are 'approx' and 'exact'.")
        Pr6 = self.Pr6(lat_d, lon_d)
        Mt = self.Mt(lat_d, lon_d)
        Beta = self.Beta(lat_d, lon_d)

        # Step 3: Convert MT and β to Mc and Ms as follows:
        Mc = Beta * Mt
        Ms = (1 - Beta) * Mt

        # Step 4: Derive the percentage probability of rain in an average year,
        # P0:
        with np.errstate(divide="ignore", invalid="ignore"):
            P0 = np.where(Pr6 > 0, Pr6 * (1 - np.exp(-0.0079 * (Ms / Pr6))), 0.0)  # Eq. 1
            P0 = np.where(np.isnan(Pr6) | np.isnan(Ms), np.nan, P0)

            # Step 5: Derive the rainfall rate, Rp, exceeded for p% of the
            # average year, where p <= P0, from:
            def computeRp(P0, Mc, Ms):
                a = 1.09  # Eq. 2d
                b = (Mc + Ms) / (21797 * P0)  # Eq. 2e
                c = 26.02 * b  # Eq. 2f

                A = a * b  # Eq. 2a
                B = a + c * np.log(p / P0)  # Eq. 2b
                C = np.log(p / P0)  # Eq. 2c

                Rp = (-B + np.sqrt(B**2 - 4 * A * C)) / (2 * A)  # Eq. 2

                return Rp

            # Return NaN for invalid inputs/OOB, 0 where p >= P0 or P0 <= 0
            Rp = np.where(
                np.isnan(P0) | np.isnan(p) | (p <= 0) | (p > 100),
                np.nan,
                np.where((p >= P0) | (P0 <= 0), 0.0, computeRp(P0, Mc, Ms)),
            )
        return Rp

    def unavailability_from_rainfall_rate(self, lat_d, lon_d, R):
        """Closed-form exceedance probability p(R) from P.837-6 Eq. (2)."""
        lat_b, lon_b, R_b = np.broadcast_arrays(lat_d, lon_d, np.asarray(R, dtype=float))
        Pr6 = self.Pr6(lat_b, lon_b)
        Mt = self.Mt(lat_b, lon_b)
        Beta = self.Beta(lat_b, lon_b)
        Mc = Beta * Mt
        Ms = (1 - Beta) * Mt

        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            P0 = np.where(Pr6 > 0, Pr6 * (1 - np.exp(-0.0079 * (Ms / Pr6))), 0.0)
            P0 = np.where(np.isnan(Pr6) | np.isnan(Ms), np.nan, P0)
            a = 1.09
            b = (Mc + Ms) / (21797 * P0)
            c = 26.02 * b
            # Since c = 26.02 * b >= b >= 0, (1 + b * R) / (1 + c * R) >= 1 / 26.02.
            # For R >= 2e4 mm/h (or +inf), a * R / 26.02 > 837 so P0 * exp(-exponent)
            # underflows to 0.0 in float64 without risking inf / inf -> NaN overflow.
            underflows_to_zero = (R_b >= 2e4) | np.isposinf(R_b)
            R_safe = np.where(underflows_to_zero | (R_b <= 0), 0.0, R_b)
            b_R = b * R_safe
            c_R = c * R_safe
            ratio = np.where(
                np.isinf(b_R) | np.isinf(c_R),
                1.0 / 26.02,
                (1.0 + b_R) / (1.0 + c_R),
            )
            p_exceed = np.where(
                P0 > 0,
                np.where(
                    R_b == 0,
                    P0,
                    np.where(underflows_to_zero, 0.0, P0 * np.exp(-a * R_safe * ratio)),
                ),
                0.0,
            )

        p_exceed = np.where(np.isnan(P0) | np.isnan(R_b) | (R_b < 0), np.nan, p_exceed)
        return p_exceed.reshape(lat_b.shape)

    def monthly_rainfall_probability(self, lat_d, lon_d, m):
        raise NotImplementedError(
            f"Monthly rainfall statistics are not implemented in Recommendation ITU-R P.837-{self.__version__}."
        )

    def monthly_rainfall_rate(self, lat_d, lon_d, p, m):
        raise NotImplementedError(
            f"Monthly rainfall statistics are not implemented in Recommendation ITU-R P.837-{self.__version__}."
        )

    def monthly_unavailability_from_rainfall_rate(self, lat_d, lon_d, R, m):
        raise NotImplementedError(
            f"Monthly rainfall statistics are not implemented in Recommendation ITU-R P.837-{self.__version__}."
        )


class _ITU837_5(_ITU837_6):
    """Implementation of Recommendation ITU-R P.837-5 (2007-08).

    Annex 1 (global rainfall probability and rainfall rate exceedance model) is
    mathematically and data-identical to ITU-R P.837-6, using the same ECMWF
    ERA-40 1.125° ``ESARAIN_*_v5`` digital maps and Eqs. (1)-(2). The only
    technical change between P.837-5 and P.837-6 was Annex 3 (integration-time
    conversion of local measurements), which is outside the Annex 1 API scope.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 5
        self.year = 2007
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.837-5-200708-S/en"


__model = __ITU837()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.837 recommendation currently being used.

    This function changes the model used for the ITU-R P.837 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 8: Activates Recommendation ITU-R P.837-8 (2025-09) (Current version)
          * 7: Activates Recommendation ITU-R P.837-7 (2017-06) (Superseded)
          * 6: Activates Recommendation ITU-R P.837-6 (2012-02) (Superseded)
          * 5: Activates Recommendation ITU-R P.837-5 (2007-08) (Superseded)
    """
    global __model
    __model = __ITU837(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.837 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def rainfall_probability(lat: NumberLike, lon: NumberLike) -> u.Quantity:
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
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.rainfall_probability(lat_arr, lon_arr)
    return prepare_output_array(val, type_output) * u.pct


def rainfall_rate(lat: NumberLike, lon: NumberLike, p: NumberLike, mode: ApproximationMode = "approx") -> u.Quantity:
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
        exceeded ``p`` is 0.01 in ITU-R P.837-7 and P.837-8. Valid values are
        ``'approx'`` (uses the precomputed R001 data table from ITU-R P.837
        Annex 1 Note 1) or ``'exact'`` (uses the iterative procedure described
        in ITU-R P.837 Annex 1). Default is ``'approx'``.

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
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    p = prepare_quantity(p, u.pct, "Percentage of time")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.rainfall_rate(lat_arr, lon_arr, p, mode=mode)
    return prepare_output_array(val, type_output) * u.mm / u.hr


def unavailability_from_rainfall_rate(lat: NumberLike, lon: NumberLike, R: NumberLike) -> u.Quantity:
    """Compute the percentage of time of the average year that a given rainfall
    rate (R) is exceeded at a given location.

    Uses the exact closed-form exceedance probability expression from
    ITU-R P.837-8 (Annex 1 Eqs. 6-7), ITU-R P.837-7 (Annex 1 Eqs. 4-5),
    or ITU-R P.837-5 / P.837-6 (Annex 1 Eq. 2).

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
    R_val = prepare_quantity(R, u.mm / u.hr, "Rain rate")
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    elif np.ndim(lat_val) == 0 and np.ndim(R_val) > 0:
        type_output = get_input_type(R)
    else:
        type_output = get_input_type(lat)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.unavailability_from_rainfall_rate(lat_arr, lon_arr, R_val)
    return prepare_output_array(val, type_output) * u.pct


def monthly_rainfall_probability(lat: NumberLike, lon: NumberLike, m: NumberLike) -> u.Quantity:
    """Compute the monthly percentage probability of rain, P0ii, for month ``m``.

    Implements Recommendation ITU-R P.837-8 Annex 1 Step 6.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    m : int or sequence of int
        Index of the month (1=Jan, 2=Feb, ..., 12=Dec).

    Returns
    -------
    P0ii : Quantity
        Monthly probability of rain (%).

    References
    ----------
    [1] Characteristics of precipitation for propagation modelling:
    https://www.itu.int/rec/R-REC-P.837/en
    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    elif np.ndim(lat_val) == 0 and np.ndim(m) > 0:
        type_output = get_input_type(m)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.monthly_rainfall_probability(lat_arr, lon_arr, m)
    return prepare_output_array(val, type_output) * u.pct


def monthly_rainfall_rate(lat: NumberLike, lon: NumberLike, p: NumberLike, m: NumberLike) -> u.Quantity:
    """Compute the rainfall rate exceeded for ``p``% of an average month ``m``.

    Implements Recommendation ITU-R P.837-8 Annex 1 Step 8a.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    p : number, sequence, or Quantity
        Percentage of time of the average month exceeded (%).
    m : int or sequence of int
        Index of the month (1=Jan, 2=Feb, ..., 12=Dec).

    Returns
    -------
    Rp_ii : Quantity
        Monthly rainfall rate exceeded for ``p``% of month ``m`` (mm/h).

    References
    ----------
    [1] Characteristics of precipitation for propagation modelling:
    https://www.itu.int/rec/R-REC-P.837/en
    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    p_val = prepare_quantity(p, u.pct, "Percentage of time")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    elif np.ndim(lat_val) == 0 and np.ndim(p_val) > 0:
        type_output = get_input_type(p)
    elif np.ndim(lat_val) == 0 and np.ndim(m) > 0:
        type_output = get_input_type(m)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.monthly_rainfall_rate(lat_arr, lon_arr, p_val, m)
    return prepare_output_array(val, type_output) * u.mm / u.hr


def monthly_unavailability_from_rainfall_rate(lat: NumberLike, lon: NumberLike, R: NumberLike, m: NumberLike) -> u.Quantity:
    """Compute the monthly percentage of time that rainfall rate ``R`` is exceeded.

    Implements Recommendation ITU-R P.837-8 Annex 1 Eq. (4).

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    R : number, sequence, or Quantity
        Rainfall rate (mm/h).
    m : int or sequence of int
        Index of the month (1=Jan, 2=Feb, ..., 12=Dec).

    Returns
    -------
    p_ii : Quantity
        Percentage of time of month ``m`` that rainfall rate ``R`` is exceeded (%).

    References
    ----------
    [1] Characteristics of precipitation for propagation modelling:
    https://www.itu.int/rec/R-REC-P.837/en
    """
    R_val = prepare_quantity(R, u.mm / u.hr, "Rain rate")
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    elif np.ndim(lat_val) == 0 and np.ndim(R_val) > 0:
        type_output = get_input_type(R)
    elif np.ndim(lat_val) == 0 and np.ndim(m) > 0:
        type_output = get_input_type(m)
    else:
        type_output = get_input_type(lat)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.monthly_unavailability_from_rainfall_rate(lat_arr, lon_arr, R_val, m)
    return prepare_output_array(val, type_output) * u.pct
