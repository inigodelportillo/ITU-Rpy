from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from astropy import units as u
from scipy import optimize, stats

from itur._typing import NumberLike, ScalarLike
from itur.models.itu618 import rain_attenuation
from itur.models.itu837 import rainfall_probability
from itur.models.itu841 import annual_to_worst_month
from itur.models.itu1511 import topographic_altitude
from itur.utils import compute_distance_earth_to_earth, get_input_type, prepare_output_array, prepare_quantity

# Annex 2 Step 2 suggested probability grid (%)
_ANNEX2_P_GRID = np.array([0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0], dtype=np.float64)


def _bvn_ccdf(h1, h2, rho):
    """Complementary bivariate normal integral Pr(X1 >= h1, X2 >= h2; rho).

    Uses symmetry of the zero-mean bivariate standard normal distribution:
    Pr(X1 >= h1, X2 >= h2; rho) == Pr(X1 <= -h1, X2 <= -h2; rho).
    Handles +/-inf limits cleanly and supports vectorized arrays.
    """
    h1_arr, h2_arr = np.broadcast_arrays(np.asarray(h1, dtype=np.float64), np.asarray(h2, dtype=np.float64))
    rho_f = float(np.clip(rho, -1.0, 1.0))
    if np.isnan(rho_f):
        return np.full(h1_arr.shape, np.nan, dtype=np.float64)

    if rho_f >= 1.0 - 1e-9:
        return stats.norm.sf(np.maximum(h1_arr, h2_arr))
    if rho_f <= -1.0 + 1e-9:
        return np.maximum(stats.norm.sf(h1_arr) - stats.norm.cdf(h2_arr), 0.0)

    out = np.zeros(h1_arr.shape, dtype=np.float64)
    # Boundary cases where either threshold is +/-inf or NaN
    both_fin = np.isfinite(h1_arr) & np.isfinite(h2_arr)
    out = np.where(np.isneginf(h1_arr) & np.isneginf(h2_arr), 1.0, out)
    out = np.where(np.isneginf(h1_arr) & np.isfinite(h2_arr), stats.norm.sf(h2_arr), out)
    out = np.where(np.isfinite(h1_arr) & np.isneginf(h2_arr), stats.norm.sf(h1_arr), out)

    if np.any(both_fin):
        pts = np.column_stack([-h1_arr[both_fin], -h2_arr[both_fin]])
        rv = stats.multivariate_normal(mean=[0.0, 0.0], cov=[[1.0, rho_f], [rho_f, 1.0]])
        vals = rv.cdf(pts)
        out[both_fin] = np.clip(np.asarray(vals, dtype=np.float64), 0.0, 1.0)
    out = np.where(np.isnan(h1_arr) | np.isnan(h2_arr), np.nan, out)
    return out


class __ITU1815__:
    """Class to model the ITU-R P.1815 recommendation.

    Differential rain attenuation between satellite paths from a single
    satellite to two Earth stations.

    Available versions:

       * P.1815-1 (2009-10) (Current version)
    """

    def __init__(self, version=1):
        if version == 1:
            self.instance = _ITU1815_1()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.1815 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def rain_correlation(self, d):
        return self.instance.rain_correlation(d)

    def attenuation_correlation(self, d):
        return self.instance.attenuation_correlation(d)

    def lognormal_rain_parameters(
        self,
        lat=None,
        lon=None,
        f=None,
        el=None,
        hs=None,
        tau=45,
        P_rain=None,
        P_dist=None,
        A_dist=None,
        worst_month=False,
    ):
        return self.instance.lognormal_rain_parameters(
            lat=lat,
            lon=lon,
            f=f,
            el=el,
            hs=hs,
            tau=tau,
            P_rain=P_rain,
            P_dist=P_dist,
            A_dist=A_dist,
            worst_month=worst_month,
        )

    def joint_rain_attenuation_probability(
        self,
        a1,
        a2,
        d=None,
        lat1=None,
        lon1=None,
        el1=None,
        hs1=None,
        lat2=None,
        lon2=None,
        el2=None,
        hs2=None,
        f=None,
        tau1=45,
        tau2=45,
        params1=None,
        params2=None,
        worst_month=False,
    ):
        return self.instance.joint_rain_attenuation_probability(
            a1,
            a2,
            d=d,
            lat1=lat1,
            lon1=lon1,
            el1=el1,
            hs1=hs1,
            lat2=lat2,
            lon2=lon2,
            el2=el2,
            hs2=hs2,
            f=f,
            tau1=tau1,
            tau2=tau2,
            params1=params1,
            params2=params2,
            worst_month=worst_month,
        )

    def differential_rain_attenuation_probability(
        self,
        a,
        b,
        c=None,
        d_threshold=None,
        d=None,
        lat1=None,
        lon1=None,
        el1=None,
        hs1=None,
        lat2=None,
        lon2=None,
        el2=None,
        hs2=None,
        f=None,
        tau1=45,
        tau2=45,
        params1=None,
        params2=None,
        P_dist1=None,
        A_dist1=None,
        P_dist2=None,
        A_dist2=None,
        P0_1=None,
        P0_2=None,
        Pr_a=None,
        Pr_b=None,
        delta=0.01,
        worst_month=False,
    ):
        return self.instance.differential_rain_attenuation_probability(
            a,
            b,
            c=c,
            d_threshold=d_threshold,
            d=d,
            lat1=lat1,
            lon1=lon1,
            el1=el1,
            hs1=hs1,
            lat2=lat2,
            lon2=lon2,
            el2=el2,
            hs2=hs2,
            f=f,
            tau1=tau1,
            tau2=tau2,
            params1=params1,
            params2=params2,
            P_dist1=P_dist1,
            A_dist1=A_dist1,
            P_dist2=P_dist2,
            A_dist2=A_dist2,
            P0_1=P0_1,
            P0_2=P0_2,
            Pr_a=Pr_a,
            Pr_b=Pr_b,
            delta=delta,
            worst_month=worst_month,
        )


class _ITU1815_1:
    """Implementation of Recommendation ITU-R P.1815-1 (2009-10)."""

    def __init__(self):
        self.__version__ = 1
        self.year = 2009
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.1815-1-200910-I/en"

    @staticmethod
    def rain_correlation(d):
        """Spatial correlation coefficient of rain intensity rho_r (Annex 2 Eq. 3)."""
        d_arr = np.asarray(d, dtype=np.float64)
        if np.any(d_arr < 0):
            raise ValueError("Site separation d must be non-negative.")
        return 0.7 * np.exp(-d_arr / 60.0) + 0.3 * np.exp(-((d_arr / 700.0) ** 2))

    @staticmethod
    def attenuation_correlation(d):
        """Spatial correlation coefficient of rain attenuation rho_a (Annex 2 Eq. 5)."""
        d_arr = np.asarray(d, dtype=np.float64)
        if np.any(d_arr < 0):
            raise ValueError("Site separation d must be non-negative.")
        return 0.94 * np.exp(-d_arr / 30.0) + 0.06 * np.exp(-((d_arr / 500.0) ** 2))

    @staticmethod
    def _fit_lognormal(P_dist, A_dist, P_rain):
        """Fit (m_lnA, sigma_lnA) per Annex 2 Steps 2-4 (Eq. 8)."""
        p_arr = np.asarray(P_dist, dtype=np.float64)
        a_arr = np.asarray(A_dist, dtype=np.float64)
        if p_arr.shape != a_arr.shape:
            raise ValueError("P_dist and A_dist must have the same shape.")

        # Annex 2 Step 2: filter to Pi < P_rain and Ai > 0
        mask = (p_arr < P_rain) & (p_arr > 0.0) & (a_arr > 0.0)
        if np.count_nonzero(mask) < 2:
            raise ValueError(
                f"At least 2 positive attenuation samples with Pi < P_rain ({P_rain:.4f}%) are required "
                "for the Annex 2 log-normal fit."
            )
        q_inv = stats.norm.isf(p_arr[mask] / P_rain)
        ln_a = np.log(a_arr[mask])
        sigma_lnA, m_lnA = np.polyfit(q_inv, ln_a, 1)
        return float(m_lnA), float(sigma_lnA)

    @classmethod
    def lognormal_rain_parameters(
        cls,
        lat=None,
        lon=None,
        f=None,
        el=None,
        hs=None,
        tau=45,
        P_rain=None,
        P_dist=None,
        A_dist=None,
        worst_month=False,
    ):
        """Compute (m_lnA, sigma_lnA, P_rain, R_k) per Annex 2 Steps 1-4 & Eq. (7)."""
        if P_rain is None:
            if lat is None or lon is None:
                raise ValueError("Provide either P_rain or site coordinates (lat, lon).")
            P_rain = float(rainfall_probability(lat, lon).value)
            if worst_month:
                P_rain = float(annual_to_worst_month(P_rain).value)
        else:
            P_rain = float(P_rain)

        if P_rain < 0.0:
            raise ValueError(f"Rain probability P_rain must be in [0, 100) %, got {P_rain}.")
        if P_rain == 0.0:
            return np.nan, np.nan, 0.0, np.inf
        if P_rain >= 100.0:
            raise ValueError(f"Rain probability P_rain must be in (0, 100) %, got {P_rain}.")

        R_k = float(stats.norm.isf(P_rain / 100.0))

        if P_dist is not None and A_dist is not None:
            p_arr = np.asarray(P_dist, dtype=np.float64)
            a_arr = np.asarray(A_dist, dtype=np.float64)
            # When using the standard ITU-R distribution table (which may include p < 0.01%),
            # Annex 2 Step 2 specifies the suggested range starting at 0.01% when sufficient points exist.
            mask_std = (p_arr >= 0.01) & (p_arr < P_rain) & (a_arr > 0.0)
            if np.count_nonzero(mask_std) >= 2:
                m_lnA, sigma_lnA = cls._fit_lognormal(p_arr[mask_std], a_arr[mask_std], P_rain)
            else:
                m_lnA, sigma_lnA = cls._fit_lognormal(p_arr, a_arr, P_rain)
            return m_lnA, sigma_lnA, P_rain, R_k

        if lat is None or lon is None or f is None or el is None:
            raise ValueError("Provide either (P_dist, A_dist) or (lat, lon, f, el) to compute P.618 attenuation.")

        if hs is None:
            hs = float(topographic_altitude(lat, lon).to(u.km).value)

        # ITU-R P.618 rain_attenuation is defined for 0.001% <= p <= 5%
        p_annual = _ANNEX2_P_GRID[_ANNEX2_P_GRID <= 5.0]
        if worst_month:
            p_eff = np.array([float(annual_to_worst_month(pi).value) for pi in p_annual], dtype=np.float64)
        else:
            p_eff = p_annual
        valid_p = p_eff < P_rain
        if np.count_nonzero(valid_p) < 2:
            p_low = np.array([0.001, 0.002, 0.003, 0.005, 0.01], dtype=np.float64)
            p_eff = (
                np.array([float(annual_to_worst_month(pi).value) for pi in p_low], dtype=np.float64) if worst_month else p_low
            )
            p_annual = p_low
            valid_p = p_eff < P_rain

        p_annual = p_annual[valid_p]
        p_eff = p_eff[valid_p]
        a_vals = np.array(
            [float(rain_attenuation(lat, lon, f, el, hs, pi, tau=tau).value) for pi in p_annual],
            dtype=np.float64,
        )
        m_lnA, sigma_lnA = cls._fit_lognormal(p_eff, a_vals, P_rain)
        return m_lnA, sigma_lnA, P_rain, R_k

    @classmethod
    def _resolve_site_params(cls, params, lat, lon, f, el, hs, tau, P_dist, A_dist, P0, worst_month):
        if params is not None:
            if len(params) == 3:
                m_lnA, sigma_lnA, P_rain = params
                R_k = float(stats.norm.isf(P_rain / 100.0)) if P_rain > 0 else np.inf
            elif len(params) == 4:
                m_lnA, sigma_lnA, P_rain, R_k = params
            else:
                raise ValueError("params must be a 3-tuple (m_lnA, sigma_lnA, P_rain) or 4-tuple with R_k.")
            return float(m_lnA), float(sigma_lnA), float(P_rain), float(R_k)
        return cls.lognormal_rain_parameters(
            lat=lat,
            lon=lon,
            f=f,
            el=el,
            hs=hs,
            tau=tau,
            P_rain=P0,
            P_dist=P_dist,
            A_dist=A_dist,
            worst_month=worst_month,
        )

    @staticmethod
    def _resolve_separation(d, lat1, lon1, lat2, lon2):
        if d is not None:
            return float(d)
        if None in (lat1, lon1, lat2, lon2):
            raise ValueError("Provide either site separation d (km) or coordinates (lat1, lon1, lat2, lon2).")
        return float(compute_distance_earth_to_earth(lat1, lon1, lat2, lon2, method="WGS84"))

    @classmethod
    def _joint_prob_from_params(cls, a1, a2, d, params1, params2):
        m1, s1, p0_1, R1 = params1
        m2, s2, p0_2, R2 = params2
        a1_arr, a2_arr = np.broadcast_arrays(np.asarray(a1, dtype=np.float64), np.asarray(a2, dtype=np.float64))
        if p0_1 <= 0.0 or p0_2 <= 0.0 or np.isnan(m1) or np.isnan(m2):
            return np.zeros(a1_arr.shape, dtype=np.float64)

        rho_r = float(cls.rain_correlation(d))
        rho_a = float(cls.attenuation_correlation(d))
        Pr = float(_bvn_ccdf(R1, R2, rho_r))

        with np.errstate(divide="ignore", invalid="ignore"):
            z1 = np.where(a1_arr > 0.0, (np.log(np.where(a1_arr > 0.0, a1_arr, 1.0)) - m1) / s1, -np.inf)
            z2 = np.where(a2_arr > 0.0, (np.log(np.where(a2_arr > 0.0, a2_arr, 1.0)) - m2) / s2, -np.inf)
            z1 = np.where(np.isnan(a1_arr), np.nan, z1)
            z2 = np.where(np.isnan(a2_arr), np.nan, z2)
        Pa = _bvn_ccdf(z1, z2, rho_a)
        res = 100.0 * Pr * Pa
        # Strictly negative threshold {A >= a_neg} has probability 1 even when dry.
        neg1 = a1_arr < 0.0
        neg2 = a2_arr < 0.0
        if np.any(neg1 | neg2):
            m_prob1 = p0_1 * stats.norm.sf(z1)
            m_prob2 = p0_2 * stats.norm.sf(z2)
            res = np.where(neg1 & neg2, 100.0, np.where(neg1, m_prob2, np.where(neg2, m_prob1, res)))
        return np.where(np.isnan(a1_arr) | np.isnan(a2_arr), np.nan, res)

    @classmethod
    def joint_rain_attenuation_probability(
        cls,
        a1,
        a2,
        d=None,
        lat1=None,
        lon1=None,
        el1=None,
        hs1=None,
        lat2=None,
        lon2=None,
        el2=None,
        hs2=None,
        f=None,
        tau1=45,
        tau2=45,
        params1=None,
        params2=None,
        worst_month=False,
    ):
        """Joint probability Pr(A1 >= a1, A2 >= a2) (%) per Annex 2 Eqs. (1)-(8)."""
        d_km = cls._resolve_separation(d, lat1, lon1, lat2, lon2)
        p1 = cls._resolve_site_params(params1, lat1, lon1, f, el1, hs1, tau1, None, None, None, worst_month)
        p2 = cls._resolve_site_params(params2, lat2, lon2, f, el2, hs2, tau2, None, None, None, worst_month)
        return cls._joint_prob_from_params(a1, a2, d_km, p1, p2)

    @staticmethod
    def _single_site_exceedance(threshold, params1, lat1, lon1, f, el1, hs1, tau1, P_dist1, A_dist1, worst_month):
        """Compute Pr(A1 >= threshold) (%) from P.618 inversion, supplied distribution, or log-normal fit."""
        thr = float(threshold)
        if thr <= 0.0:
            return float(params1[2])

        if P_dist1 is not None and A_dist1 is not None:
            p_arr = np.asarray(P_dist1, dtype=np.float64)
            a_arr = np.asarray(A_dist1, dtype=np.float64)
            # If A0.01 (at p=0.01%) and site (lat1, el1) are available, use exact P.618 Step 8 inversion
            idx_001 = np.where(np.isclose(p_arr, 0.01, rtol=0.0, atol=1e-9))[0]
            if len(idx_001) > 0 and lat1 is not None and el1 is not None and not worst_month:
                A001 = float(a_arr[idx_001[0]])
                lat_abs = abs(float(lat1))
                sin_el = np.sin(np.deg2rad(float(el1)))

                def p618_a(p_val):
                    if p_val >= 1.0 or lat_abs >= 36.0:
                        beta = 0.0
                    elif float(el1) >= 25.0:
                        beta = -0.005 * (lat_abs - 36.0)
                    else:
                        beta = -0.005 * (lat_abs - 36.0) + 1.8 - 4.25 * sin_el
                    exp_term = -(0.655 + 0.033 * np.log(p_val) - 0.045 * np.log(A001) - beta * (1.0 - p_val) * sin_el)
                    return A001 * ((p_val / 0.01) ** exp_term)

                if p618_a(5.0) <= thr <= p618_a(0.001):
                    return float(optimize.brentq(lambda pv: p618_a(pv) - thr, 0.001, 5.0, xtol=1e-12, rtol=1e-12))
            # Fallback: log-log interpolation over supplied (A_dist1, P_dist1)
            order = np.argsort(a_arr)
            a_sorted, p_sorted = a_arr[order], p_arr[order]
            if a_sorted[0] <= thr <= a_sorted[-1]:
                return float(np.exp(np.interp(np.log(thr), np.log(a_sorted), np.log(p_sorted))))

        if lat1 is not None and lon1 is not None and f is not None and el1 is not None:
            hs_val = float(topographic_altitude(lat1, lon1).to(u.km).value) if hs1 is None else float(hs1)

            def eval_a(p_ann):
                return float(rain_attenuation(lat1, lon1, f, el1, hs_val, p_ann, tau=tau1).value)

            a_hi = eval_a(0.001)
            a_lo = eval_a(5.0)
            if a_lo <= thr <= a_hi:
                p_ann = float(optimize.brentq(lambda pv: eval_a(pv) - thr, 0.001, 5.0, xtol=1e-10, rtol=1e-10))
                return float(annual_to_worst_month(p_ann).value) if worst_month else p_ann

        # Log-normal fallback (Annex 2 Eq. 8)
        m1, s1, p0_1, _ = params1
        if p0_1 <= 0.0 or np.isnan(m1):
            return 0.0
        return float(p0_1 * stats.norm.sf((np.log(thr) - m1) / s1))

    @classmethod
    def differential_rain_attenuation_probability(
        cls,
        a,
        b,
        c=None,
        d_threshold=None,
        d=None,
        lat1=None,
        lon1=None,
        el1=None,
        hs1=None,
        lat2=None,
        lon2=None,
        el2=None,
        hs2=None,
        f=None,
        tau1=45,
        tau2=45,
        params1=None,
        params2=None,
        P_dist1=None,
        A_dist1=None,
        P_dist2=None,
        A_dist2=None,
        P0_1=None,
        P0_2=None,
        Pr_a=None,
        Pr_b=None,
        delta=0.01,
        worst_month=False,
    ):
        """Differential rain attenuation joint probability (%) per Annex 1 §§1-3."""
        a_f = float(a)
        b_f = float(b)
        if np.isnan(a_f) or np.isnan(b_f):
            return np.nan
        if b_f < a_f:
            raise ValueError(f"Upper threshold b ({b_f} dB) must be >= lower threshold a ({a_f} dB).")
        if (c is None) == (d_threshold is None):
            raise ValueError("Specify exactly one of 'c' (for A2 <= A1 - c) or 'd_threshold' (for A2 <= d_threshold).")
        if b_f == a_f:
            return 0.0

        d_km = cls._resolve_separation(d, lat1, lon1, lat2, lon2)
        p1 = cls._resolve_site_params(params1, lat1, lon1, f, el1, hs1, tau1, P_dist1, A_dist1, P0_1, worst_month)
        p2 = cls._resolve_site_params(params2, lat2, lon2, f, el2, hs2, tau2, P_dist2, A_dist2, P0_2, worst_month)

        pr_a_val = (
            float(Pr_a)
            if Pr_a is not None
            else cls._single_site_exceedance(a_f, p1, lat1, lon1, f, el1, hs1, tau1, P_dist1, A_dist1, worst_month)
        )
        pr_b_val = (
            float(Pr_b)
            if Pr_b is not None
            else cls._single_site_exceedance(b_f, p1, lat1, lon1, f, el1, hs1, tau1, P_dist1, A_dist1, worst_month)
        )

        # Case B: Fig. 6 — Pr(a < A1 <= b, A2 <= d_threshold)
        if d_threshold is not None:
            dt_f = float(d_threshold)
            if np.isnan(dt_f):
                return np.nan
            if dt_f < 0.0:
                return 0.0
            j_ad = float(cls._joint_prob_from_params(a_f, dt_f, d_km, p1, p2))
            j_bd = float(cls._joint_prob_from_params(b_f, dt_f, d_km, p1, p2))
            return max(0.0, (pr_a_val - pr_b_val) - (j_ad - j_bd))

        # Case A: Figs. 2-5 — Pr(a < A1 <= b, A2 <= A1 - c)
        c_f = float(c)
        delta_f = float(delta)
        if np.isnan(c_f) or np.isnan(delta_f):
            return np.nan
        if delta_f <= 0.0:
            raise ValueError(f"Integration step size delta must be strictly positive, got {delta_f}.")
        n = max(1, int(round((b_f - a_f) / delta_f)))
        step = (b_f - a_f) / n
        i_idx = np.arange(1, n + 1, dtype=np.float64)
        centers = a_f + (i_idx - 1.0) * step
        a1_left = centers - 0.5 * step
        a1_right = centers + 0.5 * step
        a2_thr = centers - c_f

        j_left = cls._joint_prob_from_params(a1_left, a2_thr, d_km, p1, p2)
        j_right = cls._joint_prob_from_params(a1_right, a2_thr, d_km, p1, p2)
        sub_prob = float(np.sum(j_left - j_right))
        return max(0.0, (pr_a_val - pr_b_val) - sub_prob)


__model = __ITU1815__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.1815 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 1: Activates Recommendation ITU-R P.1815-1 (2009-10) (Current version)
    """
    global __model
    __model = __ITU1815__(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.1815 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def rain_correlation(d: NumberLike) -> u.Quantity:
    """Compute spatial correlation coefficient of rain intensity ``rho_r``.

    Implements Equation (3) of Recommendation ITU-R P.1815-1 Annex 2:
    ``rho_r = 0.7 * exp(-d / 60) + 0.3 * exp(-(d / 700)^2)``.

    Parameters
    ----------
    d : number, sequence, numpy.ndarray, or Quantity
        Separation distance between the two Earth stations (km).

    Returns
    -------
    rho_r : Quantity
        Rain intensity spatial correlation coefficient (dimensionless).

    References
    ----------
    [1] Differential rain attenuation (Recommendation ITU-R P.1815-1):
    https://www.itu.int/rec/R-REC-P.1815/en
    """
    type_output = get_input_type(d)
    d_km = prepare_quantity(d, u.km, "Site separation distance")
    val = __model.rain_correlation(d_km)
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def attenuation_correlation(d: NumberLike) -> u.Quantity:
    """Compute spatial correlation coefficient of rain attenuation ``rho_a``.

    Implements Equation (5) of Recommendation ITU-R P.1815-1 Annex 2:
    ``rho_a = 0.94 * exp(-d / 30) + 0.06 * exp(-(d / 500)^2)``.

    Parameters
    ----------
    d : number, sequence, numpy.ndarray, or Quantity
        Separation distance between the two Earth stations (km).

    Returns
    -------
    rho_a : Quantity
        Rain attenuation spatial correlation coefficient (dimensionless).

    References
    ----------
    [1] Differential rain attenuation (Recommendation ITU-R P.1815-1):
    https://www.itu.int/rec/R-REC-P.1815/en
    """
    type_output = get_input_type(d)
    d_km = prepare_quantity(d, u.km, "Site separation distance")
    val = __model.attenuation_correlation(d_km)
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def lognormal_rain_parameters(
    lat: ScalarLike | None = None,
    lon: ScalarLike | None = None,
    f: ScalarLike | None = None,
    el: ScalarLike | None = None,
    hs: ScalarLike | None = None,
    tau: ScalarLike = 45,
    P_rain: ScalarLike | None = None,
    P_dist: NumberLike | None = None,
    A_dist: NumberLike | None = None,
    worst_month: bool = False,
) -> tuple[float, float, u.Quantity, float]:
    """Fit conditioned log-normal single-site rain attenuation parameters.

    Implements Steps 1 to 4 and Equations (7)-(8) of Recommendation
    ITU-R P.1815-1 Annex 2.

    Parameters
    ----------
    lat : number or Quantity, optional
        Latitude of the Earth station (deg).
    lon : number or Quantity, optional
        Longitude of the Earth station (deg).
    f : number or Quantity, optional
        Frequency (GHz).
    el : number or Quantity, optional
        Elevation angle (deg).
    hs : number or Quantity, optional
        Height above mean sea level of the Earth station (km). If None,
        obtained from Recommendation ITU-R P.1511.
    tau : number or Quantity, optional
        Polarization tilt angle (deg). Default is 45 deg.
    P_rain : number or Quantity, optional
        Probability of rain on the path (%). If None, obtained from
        Recommendation ITU-R P.837 (and converted via ITU-R P.841 when
        ``worst_month=True``).
    P_dist : sequence or numpy.ndarray, optional
        Optional exceedance probability samples (%) for fitting a custom or
        measured distribution instead of querying ITU-R P.618.
    A_dist : sequence or numpy.ndarray, optional
        Optional rain attenuation samples (dB) matching ``P_dist``.
    worst_month : bool, optional
        If True, convert annual rain statistics to worst-month statistics
        using Recommendation ITU-R P.841 (Annex 1, Section 3). Default False.

    Returns
    -------
    m_lnA : float
        Mean of ``ln(A)`` in the conditioned log-normal fit.
    sigma_lnA : float
        Standard deviation of ``ln(A)`` in the conditioned log-normal fit.
    P_rain : Quantity
        Probability of rain on the path (%).
    R_k : float
        Normal rain threshold ``Q^-1(P_rain / 100)``.

    References
    ----------
    [1] Differential rain attenuation (Recommendation ITU-R P.1815-1):
    https://www.itu.int/rec/R-REC-P.1815/en
    """
    lat_v = prepare_quantity(lat, u.deg, "Latitude")
    lon_v = prepare_quantity(lon, u.deg, "Longitude")
    f_v = prepare_quantity(f, u.GHz, "Frequency")
    el_v = prepare_quantity(el, u.deg, "Elevation angle")
    hs_v = prepare_quantity(hs, u.km, "Station height")
    tau_v = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    pr_v = prepare_quantity(P_rain, u.percent, "Probability of rain")
    p_dist_v = prepare_quantity(P_dist, u.percent, "Exceedance probabilities")
    a_dist_v = prepare_quantity(A_dist, u.dB, "Rain attenuation distribution")

    m_lnA, sigma_lnA, p_rain_out, R_k = __model.lognormal_rain_parameters(
        lat=lat_v,
        lon=lon_v,
        f=f_v,
        el=el_v,
        hs=hs_v,
        tau=tau_v,
        P_rain=pr_v,
        P_dist=p_dist_v,
        A_dist=a_dist_v,
        worst_month=worst_month,
    )
    return m_lnA, sigma_lnA, p_rain_out * u.percent, R_k


def joint_rain_attenuation_probability(
    a1: NumberLike,
    a2: NumberLike,
    d: ScalarLike | None = None,
    lat1: ScalarLike | None = None,
    lon1: ScalarLike | None = None,
    el1: ScalarLike | None = None,
    hs1: ScalarLike | None = None,
    lat2: ScalarLike | None = None,
    lon2: ScalarLike | None = None,
    el2: ScalarLike | None = None,
    hs2: ScalarLike | None = None,
    f: ScalarLike | None = None,
    tau1: ScalarLike = 45,
    tau2: ScalarLike = 45,
    params1: Sequence[ScalarLike] | None = None,
    params2: Sequence[ScalarLike] | None = None,
    worst_month: bool = False,
) -> u.Quantity:
    """Compute the joint exceedance probability ``Pr(A1 >= a1, A2 >= a2)``.

    Implements Equations (1) to (8) of Recommendation ITU-R P.1815-1 Annex 2.

    Parameters
    ----------
    a1 : number, sequence, numpy.ndarray, or Quantity
        Rain attenuation threshold on path 1 (dB).
    a2 : number, sequence, numpy.ndarray, or Quantity
        Rain attenuation threshold on path 2 (dB).
    d : number or Quantity, optional
        Site separation distance (km). If None, computed from
        ``(lat1, lon1)`` and ``(lat2, lon2)`` on the WGS-84 ellipsoid.
    lat1, lon1, el1, hs1 : number or Quantity, optional
        Geometry of Earth station 1 (deg, deg, deg, km).
    lat2, lon2, el2, hs2 : number or Quantity, optional
        Geometry of Earth station 2 (deg, deg, deg, km).
    f : number or Quantity, optional
        Frequency (GHz).
    tau1, tau2 : number or Quantity, optional
        Polarization tilt angles for paths 1 and 2 (deg). Default is 45 deg.
    params1, params2 : tuple, optional
        Precomputed ``(m_lnA, sigma_lnA, P_rain)`` or
        ``(m_lnA, sigma_lnA, P_rain, R_k)`` tuples from
        ``lognormal_rain_parameters``.
    worst_month : bool, optional
        If True, use worst-month statistics via ITU-R P.841. Default False.

    Returns
    -------
    Pr : Quantity
        Joint exceedance probability ``Pr(A1 >= a1, A2 >= a2)`` (%).

    References
    ----------
    [1] Differential rain attenuation (Recommendation ITU-R P.1815-1):
    https://www.itu.int/rec/R-REC-P.1815/en
    """
    type_output = get_input_type(a1 if np.ndim(a1) > 0 else a2)
    a1_v = prepare_quantity(a1, u.dB, "Path 1 attenuation threshold")
    a2_v = prepare_quantity(a2, u.dB, "Path 2 attenuation threshold")
    d_v = prepare_quantity(d, u.km, "Site separation distance")
    lat1_v = prepare_quantity(lat1, u.deg, "Latitude 1")
    lon1_v = prepare_quantity(lon1, u.deg, "Longitude 1")
    el1_v = prepare_quantity(el1, u.deg, "Elevation angle 1")
    hs1_v = prepare_quantity(hs1, u.km, "Station height 1")
    lat2_v = prepare_quantity(lat2, u.deg, "Latitude 2")
    lon2_v = prepare_quantity(lon2, u.deg, "Longitude 2")
    el2_v = prepare_quantity(el2, u.deg, "Elevation angle 2")
    hs2_v = prepare_quantity(hs2, u.km, "Station height 2")
    f_v = prepare_quantity(f, u.GHz, "Frequency")
    tau1_v = prepare_quantity(tau1, u.deg, "Polarization tilt angle 1")
    tau2_v = prepare_quantity(tau2, u.deg, "Polarization tilt angle 2")

    def _normalize_params(params):
        items = list(params)
        out = []
        for idx, x in enumerate(items):
            if idx == 2:
                out.append(float(prepare_quantity(x, u.percent, "Rain probability")))
            else:
                out.append(float(getattr(x, "value", x)))
        return tuple(out)

    p1 = _normalize_params(params1) if params1 is not None else None
    p2 = _normalize_params(params2) if params2 is not None else None

    val = __model.joint_rain_attenuation_probability(
        a1_v,
        a2_v,
        d=d_v,
        lat1=lat1_v,
        lon1=lon1_v,
        el1=el1_v,
        hs1=hs1_v,
        lat2=lat2_v,
        lon2=lon2_v,
        el2=el2_v,
        hs2=hs2_v,
        f=f_v,
        tau1=tau1_v,
        tau2=tau2_v,
        params1=p1,
        params2=p2,
        worst_month=worst_month,
    )
    return prepare_output_array(val, type_output) * u.percent


def differential_rain_attenuation_probability(
    a: ScalarLike,
    b: ScalarLike,
    c: ScalarLike | None = None,
    d_threshold: ScalarLike | None = None,
    d: ScalarLike | None = None,
    lat1: ScalarLike | None = None,
    lon1: ScalarLike | None = None,
    el1: ScalarLike | None = None,
    hs1: ScalarLike | None = None,
    lat2: ScalarLike | None = None,
    lon2: ScalarLike | None = None,
    el2: ScalarLike | None = None,
    hs2: ScalarLike | None = None,
    f: ScalarLike | None = None,
    tau1: ScalarLike = 45,
    tau2: ScalarLike = 45,
    params1: Sequence[ScalarLike] | None = None,
    params2: Sequence[ScalarLike] | None = None,
    P_dist1: NumberLike | None = None,
    A_dist1: NumberLike | None = None,
    P_dist2: NumberLike | None = None,
    A_dist2: NumberLike | None = None,
    P0_1: ScalarLike | None = None,
    P0_2: ScalarLike | None = None,
    Pr_a: ScalarLike | None = None,
    Pr_b: ScalarLike | None = None,
    delta: ScalarLike = 0.01,
    worst_month: bool = False,
) -> u.Quantity:
    """Compute differential rain attenuation joint probability between two satellite paths.

    Implements Annex 1 of Recommendation ITU-R P.1815-1:

    * When ``c`` is provided: computes ``Pr(a < A1 <= b, A2 <= A1 - c)``
      (Annex 1, Figures 2-5).
    * When ``d_threshold`` is provided: computes
      ``Pr(a < A1 <= b, A2 <= d_threshold)`` (Annex 1, Figure 6).

    Parameters
    ----------
    a : number or Quantity
        Lower attenuation threshold on path 1 (dB).
    b : number or Quantity
        Upper attenuation threshold on path 1 (dB).
    c : number or Quantity, optional
        Differential attenuation margin (dB) for ``Pr(a < A1 <= b, A2 <= A1 - c)``.
        Mutually exclusive with ``d_threshold``.
    d_threshold : number or Quantity, optional
        Fixed upper attenuation threshold on path 2 (dB) for
        ``Pr(a < A1 <= b, A2 <= d_threshold)``. Mutually exclusive with ``c``.
    d : number or Quantity, optional
        Site separation distance (km). If None, computed from site coordinates.
    lat1, lon1, el1, hs1 : number or Quantity, optional
        Geometry of Earth station 1 (deg, deg, deg, km).
    lat2, lon2, el2, hs2 : number or Quantity, optional
        Geometry of Earth station 2 (deg, deg, deg, km).
    f : number or Quantity, optional
        Frequency (GHz).
    tau1, tau2 : number or Quantity, optional
        Polarization tilt angles for paths 1 and 2 (deg). Default is 45 deg.
    params1, params2 : tuple, optional
        Precomputed log-normal fit tuples from ``lognormal_rain_parameters``.
    P_dist1, A_dist1, P_dist2, A_dist2 : sequence or numpy.ndarray, optional
        Optional single-site exceedance probability (%) and attenuation (dB)
        distributions.
    P0_1, P0_2 : number or Quantity, optional
        Optional single-site rain probabilities (%).
    Pr_a, Pr_b : number or Quantity, optional
        Optional precomputed single-site exceedance probabilities ``Pr(A1 >= a)``
        and ``Pr(A1 >= b)`` (%).
    delta : number or Quantity, optional
        Integration step size (dB) for ``Pr(a < A1 <= b, A2 <= A1 - c)``.
        Default is 0.01 dB per Annex 1 Section 1.
    worst_month : bool, optional
        If True, compute worst-month differential attenuation statistics using
        Recommendation ITU-R P.841 (Annex 1, Section 3). Default False.

    Returns
    -------
    Pr : Quantity
        Differential rain attenuation joint probability (%).

    References
    ----------
    [1] Differential rain attenuation (Recommendation ITU-R P.1815-1):
    https://www.itu.int/rec/R-REC-P.1815/en
    """
    a_v = prepare_quantity(a, u.dB, "Lower attenuation threshold a")
    b_v = prepare_quantity(b, u.dB, "Upper attenuation threshold b")
    c_v = prepare_quantity(c, u.dB, "Differential margin c")
    dt_v = prepare_quantity(d_threshold, u.dB, "Path 2 attenuation threshold")
    d_v = prepare_quantity(d, u.km, "Site separation distance")
    lat1_v = prepare_quantity(lat1, u.deg, "Latitude 1")
    lon1_v = prepare_quantity(lon1, u.deg, "Longitude 1")
    el1_v = prepare_quantity(el1, u.deg, "Elevation angle 1")
    hs1_v = prepare_quantity(hs1, u.km, "Station height 1")
    lat2_v = prepare_quantity(lat2, u.deg, "Latitude 2")
    lon2_v = prepare_quantity(lon2, u.deg, "Longitude 2")
    el2_v = prepare_quantity(el2, u.deg, "Elevation angle 2")
    hs2_v = prepare_quantity(hs2, u.km, "Station height 2")
    f_v = prepare_quantity(f, u.GHz, "Frequency")
    tau1_v = prepare_quantity(tau1, u.deg, "Polarization tilt angle 1")
    tau2_v = prepare_quantity(tau2, u.deg, "Polarization tilt angle 2")
    p0_1_v = prepare_quantity(P0_1, u.percent, "Site 1 rain probability")
    p0_2_v = prepare_quantity(P0_2, u.percent, "Site 2 rain probability")
    pr_a_v = prepare_quantity(Pr_a, u.percent, "Single-site exceedance Pr(A1 >= a)")
    pr_b_v = prepare_quantity(Pr_b, u.percent, "Single-site exceedance Pr(A1 >= b)")
    delta_v = prepare_quantity(delta, u.dB, "Integration step size delta")

    def _normalize_params(params):
        items = list(params)
        out = []
        for idx, x in enumerate(items):
            if idx == 2:
                out.append(float(prepare_quantity(x, u.percent, "Rain probability")))
            else:
                out.append(float(getattr(x, "value", x)))
        return tuple(out)

    p1 = _normalize_params(params1) if params1 is not None else None
    p2 = _normalize_params(params2) if params2 is not None else None

    val = __model.differential_rain_attenuation_probability(
        a_v,
        b_v,
        c=c_v,
        d_threshold=dt_v,
        d=d_v,
        lat1=lat1_v,
        lon1=lon1_v,
        el1=el1_v,
        hs1=hs1_v,
        lat2=lat2_v,
        lon2=lon2_v,
        el2=el2_v,
        hs2=hs2_v,
        f=f_v,
        tau1=tau1_v,
        tau2=tau2_v,
        params1=p1,
        params2=p2,
        P_dist1=prepare_quantity(P_dist1, u.percent, "P_dist1"),
        A_dist1=prepare_quantity(A_dist1, u.dB, "A_dist1"),
        P_dist2=prepare_quantity(P_dist2, u.percent, "P_dist2"),
        A_dist2=prepare_quantity(A_dist2, u.dB, "A_dist2"),
        P0_1=p0_1_v,
        P0_2=p0_2_v,
        Pr_a=pr_a_v,
        Pr_b=pr_b_v,
        delta=delta_v,
        worst_month=worst_month,
    )
    return val * u.percent
