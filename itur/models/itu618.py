from __future__ import annotations

import warnings
from typing import Any

import numpy as np
from astropy import units as u
from scipy import stats

from itur._typing import ApproximationMode, NumberLike
from itur.models.itu453 import map_wet_term_radio_refractivity, water_vapour_pressure, wet_term_radio_refractivity
from itur.models.itu837 import rainfall_probability, rainfall_rate
from itur.models.itu838 import rain_specific_attenuation
from itur.models.itu839 import isoterm_0, rain_height
from itur.models.itu1511 import topographic_altitude
from itur.utils import (
    EPSILON,
    compute_distance_earth_to_earth,
    get_input_type,
    prepare_input_array,
    prepare_output_array,
    prepare_quantity,
)

_PLACKETT_NODES, _PLACKETT_WEIGHTS = np.polynomial.legendre.leggauss(64)


def _bvn_excess_sym(alpha, rho):
    """Compute P(X > alpha, Y > alpha) - P(X > alpha)^2 without cancellation."""
    if np.isnan(alpha) or np.isnan(rho):
        return np.nan
    theta_max = np.arcsin(np.clip(float(rho), -1.0, 1.0))
    if theta_max == 0.0:
        return 0.0
    half = 0.5 * theta_max
    t = half * (_PLACKETT_NODES + 1.0)
    integrand = np.exp(-(float(alpha) ** 2) / (1.0 + np.sin(t)))
    return float(half * np.dot(_PLACKETT_WEIGHTS, integrand) / (2.0 * np.pi))


def __CDF_bivariate_normal__(alpha_x, alpha_y, rho):
    # Complementary bivariate standard normal distribution
    # P(X > alpha_x, Y > alpha_y) with correlation rho = P(X < -alpha_x, Y < -alpha_y).
    if np.isnan(alpha_x) or np.isnan(alpha_y) or np.isnan(rho):
        return np.nan
    if np.inf in (alpha_x, alpha_y):
        return 0.0
    if alpha_x == -np.inf:
        return float(stats.norm.sf(alpha_y))
    if alpha_y == -np.inf:
        return float(stats.norm.sf(alpha_x))
    if rho >= 1.0 - 1e-11:
        return float(stats.norm.sf(max(alpha_x, alpha_y)))
    if rho <= -1.0 + 1e-11:
        return float(max(0.0, stats.norm.sf(alpha_x) + stats.norm.sf(alpha_y) - 1.0))

    return float(
        stats.multivariate_normal.cdf(
            [-float(alpha_x), -float(alpha_y)],
            mean=[0.0, 0.0],
            cov=[[1.0, float(rho)], [float(rho), 1.0]],
        )
    )


class _ITU618:
    """
    Propagation data and prediction methods required for the design of
    Earth-space telecommunication systems.

    Available versions include:

    * P.618-14 (2023-08) (Current version)
    * P.618-13 (2017-12) (Superseded)
    * P.618-12 (2015-07) (Superseded)
    * P.618-11 (2013-09) (Superseded)
    * P.618-10 (2009-10) (Superseded)
    * P.618-09 (2007-08) (Superseded)
    * P.618-08 (2003-04) (Superseded)
    * P.618-07 (2001-02) (Superseded)
    * P.618-06 (1999-10) (Superseded)
    * P.618-05 (1997-05) (Superseded)
    * P.618-04 (1995-10) (Superseded)
    * P.618-03 (1994-08) (Superseded)

    Versions not implemented (pre-online CCIR revisions):

    * P.618-02 (1992)
    * P.618-01 (1990)
    * P.618-00 (1986)

    Recommendation ITU-R P.618 provides methods to estimate the propagation
    loss on an Earth-space path, relative to the free-space loss. This value
    is the sum of different contributions as follows:

    * attenuation by atmospheric gases;
    * attenuation by rain, other precipitation and clouds;
    * focusing and defocusing;
    * decrease in antenna gain due to wave-front incoherence;
    * scintillation and multipath effects;
    * attenuation by sand and dust storms.

    Each of these contributions has its own characteristics as a function of
    frequency, geographic location, and elevation angle. As a rule, at
    elevation angles above 10°, only gaseous attenuation, rain and cloud
    attenuation, and possibly scintillation will be significant, depending on
    propagation conditions.
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.618 recommendation.

    def __init__(self, version=14):
        if version == 14:
            self.instance = _ITU618_14()
        elif version == 13:
            self.instance = _ITU618_13()
        elif version == 12:
            self.instance = _ITU618_12()
        elif version == 11:
            self.instance = _ITU618_11()
        elif version == 10:
            self.instance = _ITU618_10()
        elif version == 9:
            self.instance = _ITU618_9()
        elif version == 8:
            self.instance = _ITU618_8()
        elif version == 7:
            self.instance = _ITU618_7()
        elif version == 6:
            self.instance = _ITU618_6()
        elif version == 5:
            self.instance = _ITU618_5()
        elif version == 4:
            self.instance = _ITU618_4()
        elif version == 3:
            self.instance = _ITU618_3()
        #        elif version == 2:
        #            self.instance = _ITU618_2()
        #        elif version == 1:
        #            self.instance = _ITU618_1()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.618 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def rain_attenuation(self, lat, lon, f, el, hs=None, p=0.01, R001=None, tau=45, Ls=None, rain_rate_mode="approx"):
        fcn = np.vectorize(self.instance.rain_attenuation, excluded=[0, 1, 3, 4, 6, 9], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, f, el, hs, p, R001, tau, Ls, rain_rate_mode).tolist())

    def rain_attenuation_probability(self, lat, lon, el, hs, Ls, P0=None):
        fcn = np.vectorize(self.instance.rain_attenuation_probability, excluded=[0, 1, 2], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, el, hs, Ls, P0).tolist())

    def rain_cross_polarization_discrimination(self, Ap, f, el, p, tau):
        fcn = np.vectorize(self.instance.rain_cross_polarization_discrimination)
        return fcn(Ap, f, el, p, tau)

    def scintillation_attenuation(self, lat, lon, f, el, p, D, eta, T, H, P, hL):
        fcn = np.vectorize(self.instance.scintillation_attenuation, excluded=[0, 1, 3, 7, 8, 9], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, f, el, p, D, eta, T, H, P, hL).tolist())

    def scintillation_attenuation_sigma(self, lat, lon, f, el, p, D, eta, T, H, P, hL):
        fcn = np.vectorize(self.instance.scintillation_attenuation_sigma, excluded=[0, 1, 3, 7, 8, 9], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, f, el, p, D, eta, T, H, P, hL).tolist())

    def fit_rain_attenuation_to_lognormal(self, lat, lon, f, el, hs, P_k, tau):
        fcn = np.vectorize(self.instance.fit_rain_attenuation_to_lognormal)
        return fcn(lat, lon, f, el, hs, P_k, tau)

    def site_diversity_rain_outage_probability(self, lat1, lon1, a1, el1, lat2, lon2, a2, el2, f, tau=45, hs1=None, hs2=None):
        fcn = np.vectorize(self.instance.site_diversity_rain_outage_probability)
        return np.array(fcn(lat1, lon1, a1, el1, lat2, lon2, a2, el2, f, tau, hs1, hs2).tolist())


class _ITU618_14:
    def __init__(self):
        self.__version__ = 14
        self.year = 2023
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.618-14-202308-I/en"

    @classmethod
    def rain_attenuation(cls, *args, **kwargs):
        return _ITU618_13.rain_attenuation(*args, **kwargs)

    @classmethod
    def rain_attenuation_probability(cls, *args, **kwargs):
        return _ITU618_13.rain_attenuation_probability(*args, **kwargs)

    @classmethod
    def fit_rain_attenuation_to_lognormal(cls, *args, **kwargs):
        return _ITU618_13.fit_rain_attenuation_to_lognormal(*args, **kwargs)

    @classmethod
    def site_diversity_rain_outage_probability(cls, *args, **kwargs):
        return _ITU618_13.site_diversity_rain_outage_probability(*args, **kwargs)

    @classmethod
    def rain_cross_polarization_discrimination(cls, *args, **kwargs):
        return _ITU618_13.rain_cross_polarization_discrimination(*args, **kwargs)

    @classmethod
    def scintillation_attenuation(cls, *args, **kwargs):
        return _ITU618_13.scintillation_attenuation(*args, **kwargs)

    @classmethod
    def scintillation_attenuation_sigma(cls, *args, **kwargs):
        return _ITU618_13.scintillation_attenuation_sigma(*args, **kwargs)


class _ITU618_13:
    def __init__(self):
        self.__version__ = 13

    @classmethod
    def _rain_height(cls, lat, lon):
        return rain_height(lat, lon).value

    @classmethod
    def rain_attenuation(cls, lat, lon, f, el, hs=None, p=0.01, R001=None, tau=45, Ls=None, rain_rate_mode="approx"):
        if np.logical_or(p < 0.001, p > 5).any():
            warnings.warn(
                "The method to compute the rain attenuation in "
                "Recommendation ITU-R P.618 is only valid for "
                "unavailability values between 0.001% and 5%",
                RuntimeWarning,
                stacklevel=2,
            )

        Re = 8500  # Effective radius of the Earth (8500 km)

        if hs is None:
            hs = topographic_altitude(lat, lon).to(u.km).value

        # Step 1: Compute the rain height (hr) based on ITU - R P.839
        hr = cls._rain_height(lat, lon)

        # Step 2: Compute the slant path length
        dh = hr - hs
        dh_pos = np.maximum(dh, 0.0)
        if Ls is None:
            Ls = np.where(
                el >= 5,
                dh_pos / (np.sin(np.deg2rad(el))),  # Eq. 1
                2 * dh_pos / (((np.sin(np.deg2rad(el))) ** 2 + 2 * dh_pos / Re) ** 0.5 + (np.sin(np.deg2rad(el)))),
            )  # Eq. 2

        # Step 3: Calculate the horizontal projection, LG, of the
        # slant-path length
        Lg = np.abs(Ls * np.cos(np.deg2rad(el)))

        # Obtain the rainfall rate, exceeded for 0.01% of an average year,
        # if not provided, as described in ITU-R P.837.
        if R001 is None:
            R001 = rainfall_rate(lat, lon, 0.01, mode=rain_rate_mode).to(u.mm / u.hr).value

        # Step 5: Obtain the specific attenuation gammar using the frequency
        # dependent coefficients as given in ITU-R P.838
        # https://www.itu.int/rec/R-REC-P.838-3-200503-I/en
        gammar = rain_specific_attenuation(np.maximum(R001, 0.0), f, el, tau).to(u.dB / u.km).value

        # Step 6: Calculate the horizontal reduction factor, r0.01,
        # for 0.01% of the time:
        r001 = 1.0 / (1 + 0.78 * np.sqrt(Lg * gammar / f) - 0.38 * (1 - np.exp(-2 * Lg)))

        # Step 7: Calculate the vertical adjustment factor, v0.01,
        # for 0.01% of the time:
        eta = np.rad2deg(np.arctan2(dh_pos, Lg * r001))

        Delta_h = np.where(dh <= 0, EPSILON, dh)
        Lr = np.where(
            np.isnan(eta),
            np.nan,
            np.where(eta > el, Lg * r001 / np.cos(np.deg2rad(el)), Delta_h / np.sin(np.deg2rad(el))),
        )

        xi = np.where(np.abs(lat) < 36, 36 - np.abs(lat), 0)

        v001 = 1.0 / (
            1 + np.sqrt(np.sin(np.deg2rad(el))) * (31 * (1 - np.exp(-(el / (1 + xi)))) * np.sqrt(Lr * gammar) / f**2 - 0.45)
        )

        # Step 8: calculate the effective path length:
        Le = Lr * v001  # (km)

        # Step 9: The predicted attenuation exceeded for 0.01% of an average
        # year
        A001 = gammar * Le  # (dB)

        # Step 10: The estimated attenuation to be exceeded for other
        # percentages of an average year
        if p >= 1:
            beta = np.zeros_like(A001)
        else:
            beta = np.where(
                np.abs(lat) >= 36,
                np.zeros_like(A001),
                np.where(
                    (np.abs(lat) < 36) & (el >= 25),
                    -0.005 * (np.abs(lat) - 36),
                    -0.005 * (np.abs(lat) - 36) + 1.8 - 4.25 * np.sin(np.deg2rad(el)),
                ),
            )

        with np.errstate(divide="ignore", invalid="ignore"):
            A = A001 * (p / 0.01) ** (
                -(0.655 + 0.033 * np.log(p) - 0.045 * np.log(A001) - beta * (1 - p) * np.sin(np.deg2rad(el)))
            )
            A = np.where((dh <= 0) | (R001 <= 0) | (A001 <= 0), 0.0, A)

        return A

    @classmethod
    def rain_attenuation_probability(cls, lat, lon, el, hs=None, Ls=None, P0=None):

        Re = 8500
        if hs is None:
            hs = topographic_altitude(lat, lon).to(u.km).value

        # Step 1: Estimate the probability of rain, at the earth station either
        # from Recommendation ITU-R P.837 or from local measured rainfall
        # rate data
        if P0 is None:
            P0 = rainfall_probability(lat, lon).to(u.dimensionless_unscaled).value
        else:
            P0_arr = np.asarray(P0, dtype=float)
            invalid_p0 = (~np.isnan(P0_arr)) & ((P0_arr < 0.0) | (P0_arr > 1.0) | ~np.isfinite(P0_arr))
            if np.any(invalid_p0):
                raise ValueError("P0 must be between 0 and 1.")

        # Step 2: Calculate the parameter alpha using the inverse of the
        # Q-function alpha = Q^{-1}(P0)  -> Q(alpha) = P0
        with np.errstate(divide="ignore", invalid="ignore"):
            alpha = stats.norm.ppf(1 - np.clip(P0, 0.0, 1.0))

        # Step 3: Calculate the spatial correlation function, rho:
        hr = rain_height(lat, lon).value
        dh_pos = np.maximum(hr - hs, 0.0)

        if Ls is None:
            Ls = np.where(
                el >= 5,
                dh_pos / (np.sin(np.deg2rad(el))),  # Eq. 1
                2 * dh_pos / (((np.sin(np.deg2rad(el))) ** 2 + 2 * dh_pos / Re) ** 0.5 + (np.sin(np.deg2rad(el)))),
            )  # Eq. 2

        d = Ls * np.cos(np.deg2rad(el))
        rho = 0.59 * np.exp(-abs(d) / 31) + 0.41 * np.exp(-abs(d) / 800)

        # Step 4: Calculate c_B - P0**2 directly via Plackett's integral to
        # avoid catastrophic cancellation and far-tail underflow for small P0.
        excess_fcn = np.vectorize(_bvn_excess_sym)
        c_B_minus_p0_sq = excess_fcn(alpha, rho)

        # Step 5: Calculate the probability of rain attenuation on the slant
        # path (for el == 90 deg, P(A > 0) = P0 per P.618-14 Section 2.2.1.2):
        with np.errstate(divide="ignore", invalid="ignore"):
            P_calc = 1 - (1 - P0) * (c_B_minus_p0_sq / (P0 * (1 - P0))) ** P0
            P = np.where(
                np.isnan(P0) | np.isnan(hr - hs) | np.isnan(el),
                np.nan,
                np.where((P0 <= 0) | (hr - hs <= 0), 0.0, np.where(P0 >= 1, 1.0, np.where(el >= 90, P0, P_calc))),
            )
        return P

    @classmethod
    def fit_rain_attenuation_to_lognormal(cls, lat, lon, f, el, hs, P_k, tau):
        # Performs the log-normal fit of rain attenuation vs. probability of
        # occurrence for a particular path
        if any(np.isnan(np.asarray(v, dtype=float)).any() for v in (lat, lon, f, el, P_k, tau) if v is not None) or (
            hs is not None and np.isnan(np.asarray(hs, dtype=float)).any()
        ):
            return np.nan, np.nan

        # Step 1: Construct the set of pairs [Pi, Ai] where Pi (% of time) is
        # the probability the attenuation Ai (dB) is exceeded where Pi < P_k
        p_i = np.array([0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10])
        Pi = np.array([p for p in p_i if p < P_k], dtype=float)
        if len(Pi) < 2:
            return 0.0, 0.0

        Ai = np.array([0 for p in p_i if p < P_k], dtype=float)

        for i, p in enumerate(Pi):
            Ai[i] = cls.rain_attenuation(lat, lon, f, el, hs, p, tau=tau)

        if np.any(np.isnan(Ai)):
            return np.nan, np.nan

        valid = np.isfinite(Ai) & (Ai > 0)
        if np.count_nonzero(valid) < 2:
            return 0.0, 0.0

        Pi = Pi[valid]
        Ai = Ai[valid]

        # Step 2: Transform the set of pairs [Pi, Ai] to [Q^{-1}(Pi/P_k),
        # ln(Ai)]
        Q = stats.norm.ppf(1 - (Pi / P_k))
        lnA = np.log(Ai)

        # Step 3: Determine the variables sigma_lna, m_lna by performing a
        # least-squares fit to lnAi = sigma_lna Q^{-1}(Pi/P_k) + m_lna
        m_lna, sigma_lna = np.linalg.lstsq(np.vstack([np.ones(len(Q)), Q]).T, lnA, rcond=None)[0]

        return sigma_lna, m_lna

    @classmethod
    def site_diversity_rain_outage_probability(cls, lat1, lon1, a1, el1, lat2, lon2, a2, el2, f, tau=45, hs1=None, hs2=None):
        # The diversity prediction method assumes a log-normal distribution of
        # rain intensity and rain attenuation. This method predicts
        # Pr(A1 > a1, A2 > a2), the joint probability (%) that the attenuation
        # on the path to the first site is greater than a1 and the attenuation
        # on the path to the second site is greater than a2.
        d = compute_distance_earth_to_earth(lat1, lon1, lat2, lon2)
        rho_r = 0.7 * np.exp(-d / 60) + 0.3 * np.exp(-((d / 700) ** 2))

        P_1 = rainfall_probability(lat1, lon1).to(u.dimensionless_unscaled).value

        P_2 = rainfall_probability(lat2, lon2).to(u.dimensionless_unscaled).value

        if np.isnan(P_1) or np.isnan(P_2) or np.isnan(el1) or np.isnan(el2) or np.isnan(f):
            return np.nan

        if P_1 <= 0 or P_2 <= 0:
            return 0.0

        R_1 = stats.norm.ppf(1 - P_1)
        R_2 = stats.norm.ppf(1 - P_2)
        biva_fcn = np.vectorize(__CDF_bivariate_normal__)
        P_r = biva_fcn(R_1, R_2, rho_r)

        sigma_lna1, m_lna1 = cls.fit_rain_attenuation_to_lognormal(lat1, lon1, f, el1, hs1, P_1 * 100, tau)

        sigma_lna2, m_lna2 = cls.fit_rain_attenuation_to_lognormal(lat2, lon2, f, el2, hs2, P_2 * 100, tau)

        if np.isnan(sigma_lna1) or np.isnan(sigma_lna2) or np.isnan(m_lna1) or np.isnan(m_lna2):
            return np.nan

        if sigma_lna1 <= 0 or sigma_lna2 <= 0:
            return 0.0

        rho_a = 0.94 * np.exp(-d / 30) + 0.06 * np.exp(-((d / 500) ** 2))
        with np.errstate(divide="ignore"):
            lim_1 = (np.log(a1) - m_lna1) / sigma_lna1
            lim_2 = (np.log(a2) - m_lna2) / sigma_lna2

        P_a = biva_fcn(lim_1, lim_2, rho_a)

        return 100 * P_r * P_a

    @classmethod
    def rain_cross_polarization_discrimination(cls, Ap, f, el, p, tau):
        # Frequency reuse by means of orthogonal polarizations is often used to
        # increase the capacity of space telecommunication systems. This
        # technique is restricted, however, by depolarization on atmospheric
        # propagation paths. Various depolarization mechanisms, especially
        # hydrometeor effects, are important in the troposphere

        # The method described below to calculate cross-polarization
        # discrimination (XPD) statistics from rain attenuation statistics for
        # the same path is valid for 6 < f < 55 GHz and el < 60°.
        if np.isnan(f):
            return np.nan
        if f < 4 or f > 55:
            warnings.warn(
                "The method to compute the cross "
                "polarization discrimination in recommendation "
                "ITU-R P.618 is only valid for frequency values between"
                " 4 and 55 GHz",
                RuntimeWarning,
                stacklevel=2,
            )
            return np.nan

        if el > 60:
            warnings.warn(
                "The method to compute the cross "
                "polarization discrimination in recommendation ITU-R "
                "P.618 is only valid for elevation angle values below "
                "60 degrees",
                RuntimeWarning,
                stacklevel=2,
            )

        if Ap <= 0:
            return np.inf

        # In case that the frequency is comprised between 4 and 6 GHz, scaling
        # is necessary
        scale_to_orig_f = False
        if 4 <= f < 6:
            f_orig = f
            f = 6
            scale_to_orig_f = True

        # Step 1: Calculate the frequency-dependent term:
        if 6 <= f < 9:
            C_f = 60 * np.log10(f) - 28.3
        elif 9 <= f < 36:
            C_f = 26 * np.log10(f) + 4.1
        elif 36 <= f <= 55:
            C_f = 35.9 * np.log10(f) - 11.3

        # Step 2: Calculate the rain attenuation dependent term:
        if 6 <= f < 9:
            V = 30.8 * f**-0.21
        elif 9 <= f < 20:
            V = 12.8 * f**0.19
        elif 20 <= f < 40:
            V = 22.6
        elif 40 <= f <= 55:
            V = 13.0 * f**0.15

        C_a = V * np.log10(Ap)

        # Step 3: Calculate the polarization improvement factor:
        C_tau = -10 * np.log10(1 - 0.484 * (1 + np.cos(np.deg2rad(4 * tau))))

        # Step 4: Calculate the elevation angle-dependent term:
        C_theta = -40 * np.log10(np.cos(np.deg2rad(el)))

        # Step 5: Calculate the canting angle dependent term:
        if p <= 0.001:
            C_sigma = 0.0053 * 15**2
        elif p <= 0.01:
            C_sigma = 0.0053 * 10**2
        elif p <= 0.1:
            C_sigma = 0.0053 * 5**2
        else:
            C_sigma = 0

        # Step 6: Calculate rain XPD not exceeded for p% of the time:
        XPD_rain = C_f - C_a + C_tau + C_theta + C_sigma

        # Step 7: Calculate the ice crystal dependent term:
        C_ice = XPD_rain * (0.3 + 0.1 * np.log10(p)) / 2

        # Step 8: Calculate the XPD not exceeded for p% of the time,
        # including the effects of ice:
        XPD_p = XPD_rain - C_ice

        if scale_to_orig_f:
            # Long-term XPD statistics obtained at one frequency and
            # polarization tilt angle can be scaled to another frequency and
            # polarization tilt angle using the semi-empirical formula:
            XPD_p = XPD_p - 20 * np.log10(
                f_orig
                * np.sqrt(1 - 0.484 * (1 + np.cos(np.deg2rad(4 * tau))))
                / (f * np.sqrt(1 - 0.484 * (1 + np.cos(np.deg2rad(4 * tau)))))
            )
        return XPD_p

    @classmethod
    def scintillation_attenuation_sigma(cls, lat, lon, f, el, p, D, eta=0.5, T=None, H=None, P=None, hL=1000):
        # Step 1: For the value of t, calculate the saturation water vapour
        # pressure, es, (hPa), as specified in Recommendation ITU-R P.453.
        if T is not None and H is not None and P is not None:
            e = water_vapour_pressure(T, P, H).value

            # Step 2: Compute the wet term of the radio refractivity, Nwet,
            # corresponding to es, t and H as given in Recommendation ITU-R
            # P.453.
            N_wet = wet_term_radio_refractivity(e, T + 273.15).value
        else:
            N_wet = map_wet_term_radio_refractivity(lat, lon, 50).value

        # Step 3: Calculate the standard deviation of the reference signal
        # amplitude:
        sigma_ref = 3.6e-3 + 1e-4 * N_wet  # Eq. 43   [dB]

        # Step 4: Calculate the effective path length L:
        L = 2 * hL / (np.sqrt(np.sin(np.deg2rad(el)) ** 2 + 2.35e-4) + np.sin(np.deg2rad(el)))  # Eq. 44   [m]

        # Step 5: Estimate the effective antenna diameter, Deff
        D_eff = np.sqrt(eta) * D  # Eq. 45   [m]

        # Step 6: Calculate the antenna averaging factor
        x = 1.22 * D_eff**2 * f / L
        g = np.where(
            x >= 7.0,
            0,
            np.sqrt(3.86 * (x**2 + 1) ** (11.0 / 12) * np.sin(11.0 / 6 * np.arctan2(1, x)) - 7.08 * x ** (5.0 / 6)),
        )  # Eq. 46    [-]

        # Step 7: Calculate the standard deviation of the signal for the
        # applicable period and propagation path:
        sigma = sigma_ref * f ** (7.0 / 12) * g / np.sin(np.deg2rad(el)) ** 1.2
        return sigma

    @classmethod
    def scintillation_attenuation(cls, lat, lon, f, el, p, D, eta=0.5, T=None, H=None, P=None, hL=1000):
        # Step 1 - 7: Calculate the standard deviation of the signal for the
        # applicable period and propagation path:
        sigma = cls.scintillation_attenuation_sigma(lat, lon, f, el, p, D, eta, T, H, P, hL)
        # Step 8: Calculate the time percentage factor, a(p), for the time
        # percentage, p, in the range between 0.01% < p < 50%:
        a = -0.061 * np.log10(p) ** 3 + 0.072 * np.log10(p) ** 2 - 1.71 * np.log10(p) + 3

        # Step 9: Calculate the fade depth, A(p), exceeded for p% of the time:
        A_s = a * sigma  # Eq. 49   [dB]

        return A_s


class _ITU618_12:
    def __init__(self):
        self.__version__ = 12

    @classmethod
    def rain_attenuation(cls, lat, lon, f, el, hs=None, p=0.01, R001=None, tau=45, Ls=None, rain_rate_mode="approx"):

        if p < 0.001 or p > 5:
            warnings.warn(
                "The method to compute the rain attenuation in "
                "Recommendation ITU-R P.618-12 is only valid for "
                "unavailability values between 0.001% and 5%",
                RuntimeWarning,
                stacklevel=2,
            )

        Re = 8500  # Effective radius of the Earth (8500 km)

        if hs is None:
            hs = topographic_altitude(lat, lon).to(u.km).value

        # Step 1: Compute the rain height (hr) based on ITU - R P.839
        hr = rain_height(lat, lon).value

        # Step 2: Compute the slant path length
        dh = hr - hs
        dh_pos = np.maximum(dh, 0.0)
        if Ls is None:
            Ls = np.where(
                el >= 5,
                dh_pos / (np.sin(np.deg2rad(el))),  # Eq. 1
                2 * dh_pos / (((np.sin(np.deg2rad(el))) ** 2 + 2 * dh_pos / Re) ** 0.5 + (np.sin(np.deg2rad(el)))),
            )  # Eq. 2

        # Step 3: Calculate the horizontal projection, LG, of the
        # slant-path length
        Lg = np.abs(Ls * np.cos(np.deg2rad(el)))

        # Obtain the rainfall rate, exceeded for 0.01% of an average year,
        # if not provided, as described in ITU-R P.837.
        if R001 is None:
            R001 = rainfall_rate(lat, lon, 0.01, mode=rain_rate_mode).to(u.mm / u.hr).value

        # Step 5: Obtain the specific attenuation gammar using the frequency
        # dependent coefficients as given in ITU-R P.838
        gammar = rain_specific_attenuation(R001, f, el, tau).to(u.dB / u.km).value

        # Step 6: Calculate the horizontal reduction factor, r0.01,
        # for 0.01% of the time:
        r001 = 1.0 / (1 + 0.78 * np.sqrt(Lg * gammar / f) - 0.38 * (1 - np.exp(-2 * Lg)))

        # Step 7: Calculate the vertical adjustment factor, v0.01,
        # for 0.01% of the time:
        eta = np.rad2deg(np.arctan2(hr - hs, Lg * r001))

        Delta_h = np.where(hr - hs <= 0, EPSILON, (hr - hs))
        Lr = np.where(
            np.isnan(eta),
            np.nan,
            np.where(eta > el, Lg * r001 / np.cos(np.deg2rad(el)), Delta_h / np.sin(np.deg2rad(el))),
        )

        xi = np.where(np.abs(lat) < 36, 36 - np.abs(lat), 0)

        v001 = 1.0 / (
            1 + np.sqrt(np.sin(np.deg2rad(el))) * (31 * (1 - np.exp(-(el / (1 + xi)))) * np.sqrt(Lr * gammar) / f**2 - 0.45)
        )

        # Step 8: calculate the effective path length:
        Le = Lr * v001  # (km)

        # Step 9: The predicted attenuation exceeded for 0.01% of an average
        # year
        A001 = gammar * Le  # (dB)

        # Step 10: The estimated attenuation to be exceeded for other
        # percentages of an average year
        if p >= 1:
            beta = np.zeros_like(A001)
        else:
            beta = np.where(
                np.abs(lat) >= 36,
                np.zeros_like(A001),
                np.where(
                    (np.abs(lat) < 36) & (el >= 25),
                    -0.005 * (np.abs(lat) - 36),
                    -0.005 * (np.abs(lat) - 36) + 1.8 - 4.25 * np.sin(np.deg2rad(el)),
                ),
            )

        with np.errstate(divide="ignore", invalid="ignore"):
            A = A001 * (p / 0.01) ** (
                -(0.655 + 0.033 * np.log(p) - 0.045 * np.log(A001) - beta * (1 - p) * np.sin(np.deg2rad(el)))
            )
            A = np.where((hr - hs <= 0) | (R001 <= 0) | (A001 <= 0), 0.0, A)

        return A

    @classmethod
    def rain_attenuation_probability(cls, *args, **kwargs):
        return _ITU618_13.rain_attenuation_probability(*args, **kwargs)

    @classmethod
    def fit_rain_attenuation_to_lognormal(cls, *args, **kwargs):
        return _ITU618_13.fit_rain_attenuation_to_lognormal(*args, **kwargs)

    @classmethod
    def site_diversity_rain_outage_probability(cls, *args, **kwargs):
        return _ITU618_13.site_diversity_rain_outage_probability(*args, **kwargs)

    @classmethod
    def rain_cross_polarization_discrimination(cls, *args, **kwargs):
        return _ITU618_13.rain_cross_polarization_discrimination(*args, **kwargs)

    @classmethod
    def scintillation_attenuation_sigma(cls, *args, **kwargs):
        return _ITU618_13.scintillation_attenuation_sigma(*args, **kwargs)

    @classmethod
    def scintillation_attenuation(cls, *args, **kwargs):
        return _ITU618_13.scintillation_attenuation(*args, **kwargs)


class _ITU618_11(_ITU618_13):
    def __init__(self):
        self.__version__ = 11
        self.year = 2013
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.618-11-201309-S/en"

    @classmethod
    def rain_attenuation_probability(cls, lat, lon, el, hs=None, Ls=None, P0=None):
        raise NotImplementedError(
            "The probability of rain attenuation on a slant path (§2.2.1.2) is only available in ITU-R P.618-12 and later."
        )


class _ITU618_10(_ITU618_11):
    def __init__(self):
        self.__version__ = 10
        self.year = 2009
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.618-10-200910-S/en"


class _ITU618_9(_ITU618_10):
    def __init__(self):
        self.__version__ = 9
        self.year = 2007
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.618-9-200708-S/en"

    @classmethod
    def rain_cross_polarization_discrimination(cls, Ap, f, el, p, tau):
        # Recommendation ITU-R P.618-3 through P.618-9 §4.1:
        # Valid for 8 <= f <= 35 GHz and el <= 60 deg, with frequency scaling
        # via §4.3 down to 4 GHz.
        if f < 4 or f > 35:
            warnings.warn(
                "The method to compute the cross polarization discrimination in "
                "Recommendation ITU-R P.618-3 through P.618-9 is only valid for "
                "frequency values between 4 and 35 GHz",
                RuntimeWarning,
                stacklevel=2,
            )
            return np.nan

        if el > 60:
            warnings.warn(
                "The method to compute the cross polarization discrimination in "
                "Recommendation ITU-R P.618 is only valid for elevation angle "
                "values below 60 degrees",
                RuntimeWarning,
                stacklevel=2,
            )

        if Ap <= 0:
            return np.inf

        scale_to_orig_f = False
        if 4 <= f < 8:
            f_orig = f
            f = 8
            scale_to_orig_f = True

        # Step 1: Frequency-dependent term (Eq. 56)
        C_f = 30.0 * np.log10(f)

        # Step 2: Rain attenuation-dependent term (Eq. 57)
        V = 12.8 * f**0.19 if f <= 20 else 22.6
        C_a = V * np.log10(Ap)

        # Step 3: Polarization improvement factor (Eq. 58)
        C_tau = -10.0 * np.log10(1.0 - 0.484 * (1.0 + np.cos(np.deg2rad(4.0 * tau))))

        # Step 4: Elevation angle-dependent term (Eq. 59)
        C_theta = -40.0 * np.log10(np.cos(np.deg2rad(el)))

        # Step 5: Canting angle-dependent term (Eq. 60: 0.0052 * sigma^2)
        if p <= 0.001:
            C_sigma = 0.0052 * 15**2
        elif p <= 0.01:
            C_sigma = 0.0052 * 10**2
        elif p <= 0.1:
            C_sigma = 0.0052 * 5**2
        else:
            C_sigma = 0.0

        # Step 6: Rain XPD not exceeded for p% of the time (Eq. 61)
        XPD_rain = C_f - C_a + C_tau + C_theta + C_sigma

        # Step 7: Ice crystal-dependent term (Eq. 62)
        C_ice = XPD_rain * (0.3 + 0.1 * np.log10(p)) / 2.0

        # Step 8: XPD not exceeded for p% of the time including ice (Eq. 63)
        XPD_p = XPD_rain - C_ice

        if scale_to_orig_f:
            # Scale from 8 GHz down to 4 <= f_orig < 8 GHz via §4.3 (Eq. 64)
            XPD_p = XPD_p - 20.0 * np.log10(f_orig / f)

        return XPD_p


class _ITU618_8(_ITU618_9):
    def __init__(self):
        self.__version__ = 8
        self.year = 2003
        self.month = 4
        self.link = "https://www.itu.int/rec/R-REC-P.618-8-200304-S/en"

    @classmethod
    def fit_rain_attenuation_to_lognormal(cls, lat, lon, f, el, hs, P_k, tau):
        raise NotImplementedError(
            "The log-normal site diversity outage probability method (§2.2.4.1) is only available in ITU-R P.618-9 and later."
        )

    @classmethod
    def site_diversity_rain_outage_probability(cls, lat1, lon1, a1, el1, lat2, lon2, a2, el2, f, tau=45, hs1=None, hs2=None):
        raise NotImplementedError(
            "The log-normal site diversity outage probability method (§2.2.4.1) is only available in ITU-R P.618-9 and later."
        )


class _ITU618_7(_ITU618_8):
    def __init__(self):
        self.__version__ = 7
        self.year = 2001
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.618-7-200102-S/en"


class _ITU618_6(_ITU618_7):
    def __init__(self):
        self.__version__ = 6
        self.year = 1999
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.618-6-199910-S/en"

    @classmethod
    def _rain_height(cls, lat, lon):
        # P.618-6 §2.2.1.1 Step 1: rain height h'R is equivalent to h0 from P.839
        return isoterm_0(lat, lon).value


class _ITU618_5(_ITU618_6):
    def __init__(self):
        self.__version__ = 5
        self.year = 1997
        self.month = 5
        self.link = "https://www.itu.int/rec/R-REC-P.618-5-199705-S/en"

    @classmethod
    def _rain_height(cls, lat, lon):
        # P.618-5 §2.2.1.1 Step 1 Eq. (4): latitude-dependent effective rain height (km)
        lat_arr = np.asarray(lat, dtype=float)
        return np.where(
            np.isnan(lat_arr),
            np.nan,
            np.where(
                lat_arr > 23.0,
                5.0 - 0.075 * (lat_arr - 23.0),
                np.where(
                    lat_arr >= -21.0,
                    5.0,
                    np.where(lat_arr >= -71.0, 5.0 + 0.1 * (lat_arr + 21.0), 0.0),
                ),
            ),
        )

    @classmethod
    def rain_attenuation(cls, lat, lon, f, el, hs=None, p=0.01, R001=None, tau=45, Ls=None, rain_rate_mode="approx"):
        # Recommendation ITU-R P.618-3 through P.618-5 §2.2.1.1:
        # Valid for frequencies up to 30 GHz and 0.001% <= p <= 1%.
        if np.logical_or(p < 0.001, p > 1.0).any():
            warnings.warn(
                "The method to compute the rain attenuation in "
                "Recommendation ITU-R P.618-3 through P.618-5 is only valid for "
                "unavailability values between 0.001% and 1%",
                RuntimeWarning,
                stacklevel=2,
            )

        Re = 8500  # Effective radius of the Earth (8500 km)

        if hs is None:
            hs = topographic_altitude(lat, lon).to(u.km).value

        # Step 1: Effective rain height h_R (km)
        hr = cls._rain_height(lat, lon)

        # Step 2: Slant-path length L_s below rain height (Eqs. 5 & 6)
        dh = hr - hs
        dh_pos = np.maximum(dh, 0.0)
        if Ls is None:
            Ls = np.where(
                el >= 5,
                dh_pos / np.sin(np.deg2rad(el)),
                2.0 * dh_pos / (np.sqrt(np.sin(np.deg2rad(el)) ** 2 + 2.0 * dh_pos / Re) + np.sin(np.deg2rad(el))),
            )

        # Step 3: Horizontal projection L_G (Eq. 7)
        Lg = np.abs(Ls * np.cos(np.deg2rad(el)))

        # Step 4: Rainfall rate R_0.01 (mm/h) exceeded for 0.01% of an average year
        if R001 is None:
            R001 = rainfall_rate(lat, lon, 0.01, mode=rain_rate_mode).to(u.mm / u.hr).value

        # Step 5: Reduction factor r_0.01 (Eq. 8; cap R_0.01 at 100 mm/h)
        R001_eff = np.minimum(np.maximum(R001, 0.0), 100.0)
        L0 = 35.0 * np.exp(-0.015 * R001_eff)
        r001 = 1.0 / (1.0 + Lg / L0)

        # Step 6: Specific attenuation gamma_R (Eq. 9)
        gammar = rain_specific_attenuation(np.maximum(R001, 0.0), f, el, tau).to(u.dB / u.km).value

        # Step 7: Predicted attenuation exceeded for 0.01% of an average year (Eq. 10)
        A001 = gammar * Ls * r001

        # Step 8: Attenuation for other percentages 0.001% <= p <= 1% (Eq. 11)
        with np.errstate(divide="ignore", invalid="ignore"):
            p_arr = np.asarray(p, dtype=float)
            A = np.where(
                p_arr == 0.01,
                A001,
                A001 * 0.12 * p_arr ** (-(0.546 + 0.043 * np.log10(p_arr))),
            )
            A = np.where((dh <= 0) | (R001 <= 0) | (A001 <= 0), 0.0, A)

        return A


class _ITU618_4(_ITU618_5):
    def __init__(self):
        self.__version__ = 4
        self.year = 1995
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.618-4-199510-S/en"

    @classmethod
    def _rain_height(cls, lat, lon):
        # P.618-3 and P.618-4 §2.2.1.1 Step 1 Eq. (4):
        # h_R(km) = 3.0 + 0.028 * |lat| for 0 <= |lat| < 36°
        #         = 4.0 - 0.075 * (|lat| - 36) for |lat| >= 36°
        abs_lat = np.abs(np.asarray(lat, dtype=float))
        return np.where(abs_lat < 36.0, 3.0 + 0.028 * abs_lat, 4.0 - 0.075 * (abs_lat - 36.0))


class _ITU618_3(_ITU618_4):
    def __init__(self):
        self.__version__ = 3
        self.year = 1994
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.618-3-199408-S/en"


__model = _ITU618()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.618 recommendation currently being used.

    This function changes the model used for the ITU-R P.618 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use. Valid values are:

        * 14: Activates recommendation ITU-R P.618-14 (2023-08) (Current version)
        * 13: Activates recommendation ITU-R P.618-13 (2017-12) (Superseded)
        * 12: Activates recommendation ITU-R P.618-12 (2015-07) (Superseded)
        * 11: Activates recommendation ITU-R P.618-11 (2013-09) (Superseded)
        * 10: Activates recommendation ITU-R P.618-10 (2009-10) (Superseded)
        * 9: Activates recommendation ITU-R P.618-9 (2007-08) (Superseded)
        * 8: Activates recommendation ITU-R P.618-8 (2003-04) (Superseded)
        * 7: Activates recommendation ITU-R P.618-7 (2001-02) (Superseded)
        * 6: Activates recommendation ITU-R P.618-6 (1999-10) (Superseded)
        * 5: Activates recommendation ITU-R P.618-5 (1997-05) (Superseded)
        * 4: Activates recommendation ITU-R P.618-4 (1995-10) (Superseded)
        * 3: Activates recommendation ITU-R P.618-3 (1994-08) (Superseded)
    """
    global __model
    __model = _ITU618(new_version)


def get_version() -> int:
    """Obtain the version of the ITU-R P.618 recommendation currently in use.

    Returns
    -------
    version : int
        The version of the ITU-R P.618 recommendation being used.
    """
    return __model.__version__


def rain_attenuation(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    hs: NumberLike | None = None,
    p: NumberLike = 0.01,
    R001: NumberLike | None = None,
    tau: NumberLike = 45,
    Ls: NumberLike | None = None,
    rain_rate_mode: ApproximationMode = "approx",
) -> u.Quantity:
    """Calculate long-term rain attenuation statistics from point rainfall rate.

    Provides estimates of the long-term statistics of the slant-path rain
    attenuation at a given location for frequencies up to 55 GHz.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    f : number or Quantity
        Frequency (GHz).
    el : sequence, number, or Quantity
        Elevation angle (degrees).
    hs : number, sequence, or numpy.ndarray, optional
        Height above mean sea level of the earth station (km). If local data
        for the earth station height above mean sea level are not available, an
        estimate is obtained from the maps of topographic altitude
        given in Recommendation ITU-R P.1511.
    p : number, optional
        Percentage of the time the rain attenuation value is exceeded (%).
        Default value is 0.01.
    R001 : number or Quantity, optional
        Point rainfall rate for the location for 0.01% of an average year
        (mm/h). If not provided, an estimate is obtained from Recommendation
        ITU-R P.837. Some useful values:

        * 0.25 mm/h : Drizzle
        * 2.5 mm/h : Light rain
        * 12.5 mm/h : Medium rain
        * 25.0 mm/h : Heavy rain
        * 50.0 mm/h : Downpour
        * 100 mm/h : Tropical
        * 150 mm/h : Monsoon
    tau : number or Quantity, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
    Ls : number or Quantity, optional
        Slant path length (km). If not provided, it is computed using the
        rain height and the elevation angle. The ITU model does not require
        this parameter as an input.
    rain_rate_mode : string, optional
        Mode for calculating the rainfall rate R001 if not provided. Valid
        values are ``'approx'`` (precomputed R001 table from ITU-R P.837
        Annex 1 Note 1) or ``'exact'`` (iterative procedure from ITU-R P.837
        Annex 1). Default is ``'approx'``.

    Returns
    -------
    attenuation : Quantity
        Attenuation due to rain (dB).

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    Earth-space telecommunication systems:
    https://www.itu.int/rec/R-REC-P.618/en
    """
    type_output = get_input_type(lat)

    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))

    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(prepare_input_array(el), u.deg, "Elevation angle")
    hs = prepare_quantity(hs, u.km, "Height above mean sea level of the earth station")
    R001 = prepare_quantity(R001, u.mm / u.hr, "Point rainfall rate")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    Ls = prepare_quantity(Ls, u.km, "Slant path length")

    val = __model.rain_attenuation(lat, lon, f, el, hs=hs, p=p, R001=R001, tau=tau, Ls=Ls, rain_rate_mode=rain_rate_mode)

    # The values of attenuation cannot be negative. The ITU models end up
    # giving out negative values for certain inputs
    val = np.where(val < 0, 0.0, val)

    return prepare_output_array(val, type_output) * u.dB


def rain_attenuation_probability(
    lat: NumberLike,
    lon: NumberLike,
    el: NumberLike,
    hs: NumberLike | None = None,
    Ls: NumberLike | None = None,
    P0: NumberLike | None = None,
) -> u.Quantity:
    """Compute the probability of non-zero rain attenuation on a slant path.

    Computes ``Pr(Ar > 0)``, the probability of non-zero rain attenuation on
    a given slant path. Available in Recommendation ITU-R P.618-12 and later.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    el : sequence, number, or Quantity
        Elevation angle (degrees).
    hs : number, sequence, or numpy.ndarray, optional
        Height above mean sea level of the earth station (km). If local data
        for the earth station height above mean sea level are not available, an
        estimate is obtained from the maps of topographic altitude
        given in Recommendation ITU-R P.1511.
    Ls : number, sequence, or numpy.ndarray, optional
        Slant path length from the earth station to the rain height (km). If
        data about the rain height are not available, this value is estimated
        automatically using Recommendation ITU-R P.839.
    P0 : number, sequence, or numpy.ndarray, optional
        Probability of rain at the earth station (0 ≤ P0 ≤ 1).

    Returns
    -------
    p : Quantity
        Probability of rain attenuation on the slant path (%).

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    Earth-space telecommunication systems:
    https://www.itu.int/rec/R-REC-P.618/en
    """
    type_output = get_input_type(lat)

    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))

    lon = np.mod(lon, 360)
    el = prepare_quantity(prepare_input_array(el), u.deg, "Elevation angle")
    hs = prepare_quantity(hs, u.km, "Height above mean sea level of the earth station")
    Ls = prepare_quantity(Ls, u.km, "Slant path length")
    P0 = prepare_quantity(P0, u.dimensionless_unscaled, "Probability of rain")

    val = __model.rain_attenuation_probability(lat, lon, el, hs, Ls, P0)

    return prepare_output_array(val, type_output) * 100 * u.pct


def site_diversity_rain_outage_probability(
    lat1: NumberLike,
    lon1: NumberLike,
    a1: NumberLike,
    el1: NumberLike,
    lat2: NumberLike,
    lon2: NumberLike,
    a2: NumberLike,
    el2: NumberLike,
    f: NumberLike,
    tau: NumberLike = 45,
    hs1: NumberLike | None = None,
    hs2: NumberLike | None = None,
) -> u.Quantity:
    """Calculate the two-site diversity rain outage probability.

    Calculates the link outage probability in a two-ground-station diversity
    scenario due to rain attenuation. This method is valid for frequencies
    below 20 GHz, as at higher frequencies other impairments might affect
    site diversity performance. Available in Recommendation ITU-R P.618-9
    and later.

    This method predicts ``Pr(A1 > a1, A2 > a2)``, the joint probability (%)
    that the attenuation on the path to the first site is greater than ``a1``
    and the attenuation on the path to the second site is greater than ``a2``.

    Parameters
    ----------
    lat1 : number or Quantity
        Latitude of the first ground station (deg).
    lon1 : number or Quantity
        Longitude of the first ground station (deg).
    a1 : number or Quantity
        Maximum admissible attenuation of the first ground station (dB).
    el1 : number or Quantity
        Elevation angle to the first ground station (deg).
    lat2 : number or Quantity
        Latitude of the second ground station (deg).
    lon2 : number or Quantity
        Longitude of the second ground station (deg).
    a2 : number or Quantity
        Maximum admissible attenuation of the second ground station (dB).
    el2 : number or Quantity
        Elevation angle to the second ground station (deg).
    f : number or Quantity
        Frequency (GHz).
    tau : number or Quantity, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
    hs1 : number or Quantity, optional
        Altitude above mean sea level of the first ground station (km). If not
        provided, uses Recommendation ITU-R P.1511 to compute the topographic
        altitude.
    hs2 : number or Quantity, optional
        Altitude above mean sea level of the second ground station (km). If not
        provided, uses Recommendation ITU-R P.1511 to compute the topographic
        altitude.

    Returns
    -------
    probability : Quantity
        Joint probability (%) that the attenuation on the path to the first
        site is greater than ``a1`` and the attenuation on the path to the
        second site is greater than ``a2``.

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    Earth-space telecommunication systems:
    https://www.itu.int/rec/R-REC-P.618/en
    """
    type_output = get_input_type(lat1)
    lat1 = prepare_quantity(lat1, u.deg, "Latitude in ground station 1")
    lon1 = prepare_quantity(lon1, u.deg, "Longitude in ground station 1")
    lon1 = np.mod(lon1, 360)
    a1 = prepare_quantity(a1, u.dB, "Attenuation margin in ground station 1")

    lat2 = prepare_quantity(lat2, u.deg, "Latitude in ground station 2")
    lon2 = prepare_quantity(lon2, u.deg, "Longitude in ground station 2")
    lon2 = np.mod(lon2, 360)
    a2 = prepare_quantity(a2, u.dB, "Attenuation margin in ground station 2")

    f = prepare_quantity(f, u.GHz, "Frequency")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    el1 = prepare_quantity(el1, u.deg, "Elevation angle in ground station 1")
    el2 = prepare_quantity(el2, u.deg, "Elevation angle in ground station 2")
    hs1 = prepare_quantity(hs1, u.km, "Altitude above sea level for ground station 1")
    hs2 = prepare_quantity(hs2, u.km, "Altitude above sea level for ground station 2")

    val = __model.site_diversity_rain_outage_probability(
        lat1, lon1, a1, el1, lat2, lon2, a2, el2, f, tau=tau, hs1=hs1, hs2=hs2
    )

    return prepare_output_array(val, type_output) * u.pct


def scintillation_attenuation(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    eta: NumberLike = 0.5,
    T: NumberLike | None = None,
    H: NumberLike | None = None,
    P: NumberLike | None = None,
    hL: NumberLike = 1000,
) -> u.Quantity:
    """Calculate monthly and long-term statistics of amplitude scintillations.

    Valid at elevation angles greater than 5° and frequencies up to 55 GHz.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    f : number or Quantity
        Frequency (GHz).
    el : sequence, number, or Quantity
        Elevation angle (degrees).
    p : number
        Percentage of the time the scintillation attenuation value is
        exceeded (%).
    D : number or Quantity
        Physical diameter of the earth-station antenna (m).
    eta : number, optional
        Antenna efficiency. Default value is 0.5 (conservative estimate).
    T : number, sequence, or numpy.ndarray, optional
        Average surface ambient temperature (°C) at the site. If None, uses
        Recommendation ITU-R P.453 to estimate the wet term of the radio
        refractivity.
    H : number, sequence, or numpy.ndarray, optional
        Average surface relative humidity (%) at the site. If None, uses
        Recommendation ITU-R P.453 to estimate the wet term of the radio
        refractivity.
    P : number, sequence, or numpy.ndarray, optional
        Average surface pressure (hPa) at the site. If None, uses
        Recommendation ITU-R P.453 to estimate the wet term of the radio
        refractivity.
    hL : number or Quantity, optional
        Height of the turbulent layer (m). Default value is 1000 m.

    Returns
    -------
    attenuation : Quantity
        Attenuation due to scintillation (dB).

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    Earth-space telecommunication systems:
    https://www.itu.int/rec/R-REC-P.618/en
    """
    type_output = get_input_type(lat)

    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))

    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(prepare_input_array(el), u.deg, "Elevation angle")
    D = prepare_quantity(D, u.m, "Antenna diameter")
    eta = prepare_quantity(eta, u.one, "Antenna efficiency")
    T = prepare_quantity(T, u.deg_C, "Average surface temperature")
    H = prepare_quantity(H, u.percent, "Average surface relative humidity")
    P = prepare_quantity(P, u.hPa, "Average surface pressure")
    hL = prepare_quantity(hL, u.m, "Height of the turbulent layer")

    val = __model.scintillation_attenuation(lat, lon, f, el, p, D, eta=eta, T=T, H=H, P=P, hL=hL)

    # The values of attenuation cannot be negative. The ITU models end up
    # giving out negative values for certain inputs
    val = np.where(val < 0, 0.0, val)

    return prepare_output_array(val, type_output) * u.dB


def scintillation_attenuation_sigma(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    eta: NumberLike = 0.5,
    T: NumberLike | None = None,
    H: NumberLike | None = None,
    P: NumberLike | None = None,
    hL: NumberLike = 1000,
) -> u.Quantity:
    """Calculate the standard deviation of scintillation signal amplitude.

    Computes the standard deviation of the scintillation signal amplitude at
    elevation angles greater than 5° and frequencies up to 55 GHz.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    f : number or Quantity
        Frequency (GHz).
    el : sequence, number, or Quantity
        Elevation angle (degrees).
    p : number
        Percentage of time (%).
    D : number or Quantity
        Physical diameter of the earth-station antenna (m).
    eta : number, optional
        Antenna efficiency. Default value is 0.5 (conservative estimate).
    T : number, sequence, or numpy.ndarray, optional
        Average surface ambient temperature (°C) at the site. If None, uses
        Recommendation ITU-R P.453 to estimate the wet term of the radio
        refractivity.
    H : number, sequence, or numpy.ndarray, optional
        Average surface relative humidity (%) at the site. If None, uses
        Recommendation ITU-R P.453 to estimate the wet term of the radio
        refractivity.
    P : number, sequence, or numpy.ndarray, optional
        Average surface pressure (hPa) at the site. If None, uses
        Recommendation ITU-R P.453 to estimate the wet term of the radio
        refractivity.
    hL : number or Quantity, optional
        Height of the turbulent layer (m). Default value is 1000 m.

    Returns
    -------
    sigma : Quantity
        Standard deviation of scintillation signal amplitude (dB).

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    Earth-space telecommunication systems:
    https://www.itu.int/rec/R-REC-P.618/en
    """
    type_output = get_input_type(lat)

    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))

    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(prepare_input_array(el), u.deg, "Elevation angle")
    D = prepare_quantity(D, u.m, "Antenna diameter")
    eta = prepare_quantity(eta, u.one, "Antenna efficiency")
    T = prepare_quantity(T, u.deg_C, "Average surface temperature")
    H = prepare_quantity(H, u.percent, "Average surface relative humidity")
    P = prepare_quantity(P, u.hPa, "Average surface pressure")
    hL = prepare_quantity(hL, u.m, "Height of the turbulent layer")

    val = __model.scintillation_attenuation_sigma(lat, lon, f, el, p, D, eta=eta, T=T, H=H, P=P, hL=hL)

    return prepare_output_array(val, type_output) * u.dB


def rain_cross_polarization_discrimination(
    Ap: NumberLike, f: NumberLike, el: NumberLike, p: NumberLike, tau: NumberLike = 45
) -> u.Quantity:
    """Calculate cross-polarization discrimination (XPD) from rain attenuation.

    Provides estimates of the long-term statistics of cross-polarization
    discrimination (XPD) for frequencies up to 55 GHz (P.618-10 and later) or
    35 GHz (P.618-3 through P.618-9) and elevation angles lower than 60 degrees.

    Parameters
    ----------
    Ap : number, sequence, or numpy.ndarray
        Rain attenuation (dB) exceeded for the required percentage of time,
        ``p``, for the path in question, commonly called co-polar attenuation
        (CPA).
    f : number or Quantity
        Frequency (GHz).
    el : number, sequence, or numpy.ndarray
        Elevation angle (degrees).
    p : number
        Percentage of time the XPD value is not exceeded (%).
    tau : number or Quantity, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.

    Returns
    -------
    XPD : Quantity
        Cross-polarization discrimination (dB).

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    Earth-space telecommunication systems:
    https://www.itu.int/rec/R-REC-P.618/en
    """
    type_output = get_input_type(Ap)
    Ap = prepare_quantity(Ap, u.dB, "Rain attenuation")
    Ap = prepare_input_array(Ap)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    val = __model.rain_cross_polarization_discrimination(Ap, f, el, p, tau=tau)
    return prepare_output_array(val, type_output) * u.dB


def fit_rain_attenuation_to_lognormal(
    lat: NumberLike, lon: NumberLike, f: NumberLike, el: NumberLike, hs: NumberLike, P_k: NumberLike, tau: NumberLike
) -> tuple[Any, Any]:
    """Compute the log-normal fit of rain attenuation vs. probability.

    Computes the log-normal distribution parameters of rain attenuation vs.
    probability of occurrence. Available in Recommendation ITU-R P.618-9
    and later.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    f : number or Quantity
        Frequency (GHz).
    el : sequence, number, or Quantity
        Elevation angle (degrees).
    hs : number, sequence, or numpy.ndarray
        Height above mean sea level of the earth station (km). If None, an
        estimate is obtained from the maps of topographic altitude
        given in Recommendation ITU-R P.1511.
    P_k : number
        Rain probability (%).
    tau : number or Quantity
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization).

    Returns
    -------
    sigma_lna : float or numpy.ndarray
        Standard deviation of the log-normal distribution.
    m_lna : float or numpy.ndarray
        Mean of the log-normal distribution.

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    Earth-space telecommunication systems:
    https://www.itu.int/rec/R-REC-P.618/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(prepare_input_array(el), u.deg, "Elevation angle")
    hs = prepare_quantity(hs, u.km, "Height above mean sea level of the earth station")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    sigma_lna, m_lna = __model.fit_rain_attenuation_to_lognormal(lat, lon, f, el, hs, P_k, tau)
    return (prepare_output_array(sigma_lna, type_output), prepare_output_array(m_lna, type_output))
