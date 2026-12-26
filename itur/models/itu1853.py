from __future__ import annotations

from typing import Any, Literal, overload

import numpy as np
from astropy import units as u
from scipy import stats
from scipy.signal import lfilter

from itur._typing import NumberLike, ScalarLike
from itur.models.itu530 import rain_attenuation as terrestrial_rain_attenuation
from itur.models.itu618 import rain_attenuation, rain_attenuation_probability, scintillation_attenuation_sigma
from itur.models.itu676 import gamma0_exact, slant_inclined_path_equivalent_height, zenit_water_vapour_attenuation
from itur.models.itu835 import standard_pressure, standard_water_vapour_density
from itur.models.itu836 import total_water_vapour_content
from itur.models.itu837 import rainfall_probability
from itur.models.itu840 import (
    cloud_attenuation,
    lognormal_approximation_coefficient,
    specific_attenuation_coefficients,
)
from itur.models.itu1144 import bilinear_2D_interpolator
from itur.models.itu1510 import surface_mean_temperature
from itur.models.itu1511 import topographic_altitude
from itur.utils import get_input_type, load_data_interpolator, prepare_input_array, prepare_output_array, prepare_quantity

_rng = np.random.default_rng()


def _prepare_sample_count(value, name_val, units=None):
    """Coerce a sample count or sampling interval to a Python ``int``.

    ``Ns`` and ``Ts`` end up as array sizes and slice steps, so they have to be
    integral. Every other argument in this module accepts plain numbers and
    astropy Quantities alike, and a Quantity always stores its value as a
    float, so ``Ts=1 * u.s`` would otherwise reach numpy as ``1.0`` and fail
    with an opaque ``TypeError: slice indices must be integers``.
    """
    if isinstance(value, bool | np.bool_):
        raise TypeError(f"{name_val} must be a positive whole number, got {type(value).__name__}: {value}")
    if units is not None:
        value = prepare_quantity(value, units, name_val)
    elif isinstance(value, u.Quantity):
        value = prepare_quantity(value, u.dimensionless_unscaled, name_val)

    if np.ndim(value) != 0:
        raise ValueError(f"{name_val} must be a scalar, got shape {np.shape(value)}")
    scalar = value.item() if isinstance(value, np.generic | np.ndarray) else value
    if isinstance(scalar, bool) or not isinstance(scalar, int | float):
        raise TypeError(f"{name_val} must be a positive whole number, got {type(value).__name__}: {value}")
    if isinstance(scalar, float) and (not np.isfinite(scalar) or scalar != int(scalar)):
        raise ValueError(f"{name_val} must be a positive whole number, got {value}")
    if scalar <= 0:
        raise ValueError(f"{name_val} must be a positive whole number, got {value}")
    return int(scalar)


def _validate_slant_elevation(el):
    """Validate that a slant-path elevation angle lies in (0, 90] degrees."""
    el_arr = np.asarray(el, dtype=float)
    if np.any(~np.isfinite(el_arr) | (el_arr <= 0.0) | (el_arr > 90.0)):
        raise ValueError(f"Elevation angle must be in (0, 90] degrees, got {el}")


class __ITU1853:
    """Tropospheric attenuation time series synthesis.

    Available versions include:

       * P.1853-2 (2019-08) (Current version)
       * P.1853-1 (2012-02) (Superseded)
       * P.1853-0 (2009-10) (Superseded)
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.1853 recommendation.

    def __init__(self, version=2):
        if version == 2:
            self.instance = _ITU1853_2()
        elif version == 1:
            self.instance = _ITU1853_1()
        elif version == 0:
            self.instance = _ITU1853_0()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.1853 model.")

    @staticmethod
    def set_seed(seed):
        global _rng
        _rng = np.random.default_rng(seed)

    @property
    def __version__(self):
        return self.instance.__version__

    def annual_mean_surface_pressure(self, lat, lon):
        return self.instance.annual_mean_surface_pressure(lat, lon)

    def annual_mean_water_vapour_density(self, lat, lon):
        return self.instance.annual_mean_water_vapour_density(lat, lon)

    def oxygen_attenuation(self, lat, lon, f, el, hs=None, T=None, P=None, rho=None):
        return self.instance.oxygen_attenuation(lat, lon, f, el, hs=hs, T=T, P=P, rho=rho)

    def water_vapour_attenuation_synthesis(self, lat, lon, f, el, Ns, Ts=1, hs=None, n=None):
        return self.instance.water_vapour_attenuation_synthesis(lat, lon, f, el, Ns, Ts=Ts, hs=hs, n=n)

    def cloud_attenuation_synthesis(self, lat, lon, f, el, Ns, Ts=1, n=None):
        return self.instance.cloud_attenuation_synthesis(lat, lon, f, el, Ns, Ts=Ts, n=n)

    def rain_attenuation_synthesis(self, lat, lon, f, el, hs, Ns, Ts=1, tau=45, n=None):
        return self.instance.rain_attenuation_synthesis(lat, lon, f, el, hs, Ns, Ts=Ts, tau=tau, n=n)

    def terrestrial_rain_attenuation_synthesis(self, lat, lon, d, f, el, Ns, Ts=1, tau=45, R001=None, n=None):
        return self.instance.terrestrial_rain_attenuation_synthesis(lat, lon, d, f, el, Ns, Ts=Ts, tau=tau, R001=R001, n=n)

    def multi_site_correlation_matrix(self, D_km, component="rain", Ts=1):
        return self.instance.multi_site_correlation_matrix(D_km, component=component, Ts=Ts)

    def total_attenuation_synthesis(
        self,
        lat,
        lon,
        f,
        el,
        p,
        D,
        Ns,
        Ts=1,
        tau=45,
        hs=None,
        eta=0.65,
        rho=None,
        H=None,
        P=None,
        hL=1000,
        return_contributions=False,
    ):
        return self.instance.total_attenuation_synthesis(
            lat,
            lon,
            f,
            el,
            p,
            D,
            Ns,
            Ts=Ts,
            tau=tau,
            hs=hs,
            eta=eta,
            rho=rho,
            H=H,
            P=P,
            hL=hL,
            return_contributions=return_contributions,
        )

    def scintillation_attenuation_synthesis(self, Ns, f_c=0.1, Ts=1):
        return self.instance.scintillation_attenuation_synthesis(Ns, f_c=f_c, Ts=Ts)

    def cloud_liquid_water_synthesis(self, lat, lon, Ns, Ts=1, n=None):
        return self.instance.cloud_liquid_water_synthesis(lat, lon, Ns, Ts=Ts, n=n)

    def integrated_water_vapour_synthesis(self, lat, lon, Ns, Ts=1, n=None):
        return self.instance.integrated_water_vapour_synthesis(lat, lon, Ns, Ts=Ts, n=n)


class _ITU1853_2:
    """Implementation of Recommendation ITU-R P.1853-2 (2019-08)."""

    _p_annual_interp = None
    _wv_annual_interp = None

    # Filter parameters (Annex 1 §§3.1.2, 4.1.2, 5.1.2)
    _BETA_WV = 3.65e-6
    _BETA_C1 = 5.7643e-4
    _BETA_C2 = 1.7663e-5
    _GAMMA_C1 = 0.4394
    _GAMMA_C2 = 0.7613
    _BETA_R1 = 9.0186e-4
    _BETA_R2 = 5.0990e-5
    _GAMMA_R1 = 0.3746
    _GAMMA_R2 = 0.7738

    def __init__(self):
        self.__version__ = 2
        self.year = 2019
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.1853-2-201908-I/en"

    @classmethod
    def annual_mean_surface_pressure(cls, lat, lon):
        """Annual mean surface pressure P_annual (hPa) from P.1853-2 Annex 1 §2.1."""
        if _ITU1853_2._p_annual_interp is None:
            _ITU1853_2._p_annual_interp = load_data_interpolator(
                "1853/v2_lat.npz", "1853/v2_lon.npz", "1853/v2_p_annual.npz", bilinear_2D_interpolator, flip_ud=False
            )
        lon_180 = np.where(lon > 180.0, lon - 360.0, lon)
        return _ITU1853_2._p_annual_interp(np.array([lat.ravel(), lon_180.ravel()]).T).reshape(lat.shape)

    @classmethod
    def annual_mean_water_vapour_density(cls, lat, lon):
        """Annual mean surface water vapour density WV_annual (g/m^3) from P.1853-2 Annex 1 §2.1."""
        if _ITU1853_2._wv_annual_interp is None:
            _ITU1853_2._wv_annual_interp = load_data_interpolator(
                "1853/v2_lat.npz", "1853/v2_lon.npz", "1853/v2_wv_annual.npz", bilinear_2D_interpolator, flip_ud=False
            )
        lon_180 = np.where(lon > 180.0, lon - 360.0, lon)
        return _ITU1853_2._wv_annual_interp(np.array([lat.ravel(), lon_180.ravel()]).T).reshape(lat.shape)

    @classmethod
    def oxygen_attenuation(cls, lat, lon, f, el, hs=None, T=None, P=None, rho=None):
        """Annual mean oxygen slant-path attenuation A_O (dB) per Annex 1 §2.2."""
        _validate_slant_elevation(el)
        lat_arr = prepare_input_array(lat)
        lon_arr = prepare_input_array(lon)
        Tm = surface_mean_temperature(lat, lon).value if T is None else float(T)
        P_val = float(np.ravel(cls.annual_mean_surface_pressure(lat_arr, lon_arr))[0]) if P is None else float(P)
        rho_val = float(np.ravel(cls.annual_mean_water_vapour_density(lat_arr, lon_arr))[0]) if rho is None else float(rho)
        e = Tm * rho_val / 216.7
        Pd = max(P_val - e, 0.0)
        go = gamma0_exact(f, Pd, rho_val, Tm).value
        ho, _ = slant_inclined_path_equivalent_height(f, Pd, rho_val, Tm).value
        if hs is not None:
            hs_val = float(hs)
            if not np.isfinite(hs_val):
                raise ValueError(f"Station height hs must be finite, got {hs}")
            # P_Annual is already at the local topographic surface altitude, so
            # shift relative to it when P is inferred from the digital map.
            if P is None:
                h_ref = float(topographic_altitude(lat, lon).to(u.km).value)
                dh = hs_val - h_ref
            else:
                dh = hs_val
            if ho > 0.0:
                ho = ho * np.exp(-dh / ho)
        return float(max(ho * go / np.sin(np.deg2rad(el)), 0.0))

    @classmethod
    def _water_vapour_attenuation_coefficients(cls, lat, lon, f, el, hs=None):
        """Weibull parameters (k_WV, lambda_WV) per Annex 1 §3.1.2 Steps SS_WV_1..4."""
        _validate_slant_elevation(el)
        ps = np.array([0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50], dtype=float)
        lat_arr = prepare_input_array(lat)
        lon_arr = prepare_input_array(lon)
        Tm = surface_mean_temperature(lat, lon).value
        P_val = float(np.ravel(cls.annual_mean_surface_pressure(lat_arr, lon_arr))[0])
        rho_val = float(np.ravel(cls.annual_mean_water_vapour_density(lat_arr, lon_arr))[0])
        Pd = P_val - Tm * rho_val / 216.7
        sin_el = np.sin(np.deg2rad(el))
        awv = np.array(
            [zenit_water_vapour_attenuation(lat, lon, p_i, f, h=hs, P=Pd, rho=rho_val, T=Tm).value / sin_el for p_i in ps],
            dtype=float,
        )
        valid = awv > 0
        x = np.log(-np.log(ps[valid] / 100.0))
        y = np.log(awv[valid])
        a, b = np.linalg.lstsq(np.vstack([x, np.ones(len(x))]).T, y, rcond=None)[0]
        k_wv = 1.0 / a
        lam_wv = np.exp(b)
        return float(k_wv), float(lam_wv)

    @classmethod
    def _dual_pole_filter(cls, n, beta1, beta2, gamma1, gamma2, Ts):
        rho1 = np.exp(-beta1 * Ts)
        rho2 = np.exp(-beta2 * Ts)
        x1 = lfilter([np.sqrt(1.0 - rho1**2)], [1.0, -rho1], n, 0)
        x2 = lfilter([np.sqrt(1.0 - rho2**2)], [1.0, -rho2], n, 0)
        return gamma1 * x1 + gamma2 * x2

    @classmethod
    def _conditioned_lognormal_synthesis(
        cls, m, sigma, prob_frac, beta1, beta2, gamma1, gamma2, Ns, Ts=1, n=None, discard_count=0
    ):
        """Synthesize a conditioned log-normal time series (Annex 1 §§4.1.2 & 5.1.2)."""
        if prob_frac <= 0 or np.isnan(m) or np.isnan(sigma):
            n_out = Ns if n is None else max(len(n) - discard_count, 0)
            return np.zeros(n_out, dtype=float)

        prob_frac = min(float(prob_frac), 1.0)
        alpha = stats.norm.isf(prob_frac)
        if n is None:
            n_disc = int(np.ceil(5_000_000 / Ts))
            n_in = _rng.normal(0.0, 1.0, int(Ns) + n_disc)
        else:
            n_disc = int(discard_count)
            n_in = np.asarray(n, dtype=float)

        G = cls._dual_pole_filter(n_in, beta1, beta2, gamma1, gamma2, Ts)
        if n_disc > 0:
            G = G[n_disc:]
        above = G > alpha
        tail_prob = np.where(above, np.clip(stats.norm.sf(G) / prob_frac, 1e-15, 1.0 - 1e-15), 0.5)
        out = np.where(above, np.exp(m + sigma * stats.norm.isf(tail_prob)), 0.0)
        return out.flatten()

    @classmethod
    def water_vapour_attenuation_synthesis(
        cls, lat, lon, f, el, Ns, Ts=1, hs=None, n=None, return_gaussian=False, discard_count=0
    ):
        """Synthesize slant-path water vapour attenuation A_WV(kTs) (dB) per Annex 1 §3.1."""
        k_wv, lam_wv = cls._water_vapour_attenuation_coefficients(lat, lon, f, el, hs=hs)
        if n is None:
            n_disc = int(np.ceil(5_000_000 / Ts))
            n_in = _rng.normal(0.0, 1.0, int(Ns) + n_disc)
        else:
            n_disc = int(discard_count)
            n_in = np.asarray(n, dtype=float)

        rho = np.exp(-cls._BETA_WV * Ts)
        G_wv = lfilter([np.sqrt(1.0 - rho**2)], [1.0, -rho], n_in, 0)
        if n_disc > 0:
            G_wv = G_wv[n_disc:]
        A_wv = lam_wv * (-stats.norm.logsf(G_wv)) ** (1.0 / k_wv)
        if return_gaussian:
            return A_wv.flatten(), G_wv.flatten()
        return A_wv.flatten()

    @classmethod
    def integrated_water_vapour_synthesis(cls, lat, lon, Ns, Ts=1, n=None, hs=None, coeffs=None):
        """Synthesize integrated water vapour content V(kTs) (kg/m^2) using P.1853-2 beta_WV."""
        if coeffs is None:
            kappa, lambd = _ITU1853_1.integrated_water_vapour_coefficients(lat, lon, hs=hs)
        else:
            kappa, lambd = coeffs
        if n is None:
            n_disc = int(np.ceil(5_000_000 / Ts))
            n_in = _rng.normal(0.0, 1.0, int(Ns) + n_disc)
        else:
            n_disc = 0
            n_in = np.asarray(n, dtype=float)
        rho = np.exp(-cls._BETA_WV * Ts)
        G_v = lfilter([np.sqrt(1.0 - rho**2)], [1.0, -rho], n_in, 0)
        if n_disc > 0:
            G_v = G_v[n_disc:]
        V = lambd * (-stats.norm.logsf(G_v)) ** (1.0 / kappa)
        return V.flatten()

    @classmethod
    def cloud_liquid_water_synthesis(cls, lat, lon, Ns, Ts=1, n=None):
        """Synthesize cloud liquid water content L(kTs) (kg/m^2) with P.1853-2 filter parameters."""
        m, sigma, Pcwl = lognormal_approximation_coefficient(lat, lon)
        return cls._conditioned_lognormal_synthesis(
            m.value,
            sigma.value,
            Pcwl.value / 100.0,
            cls._BETA_C1,
            cls._BETA_C2,
            cls._GAMMA_C1,
            cls._GAMMA_C2,
            Ns,
            Ts=Ts,
            n=n,
        )

    @classmethod
    def cloud_attenuation_synthesis(cls, lat, lon, f, el, Ns, Ts=1, n=None, filter_params=None, discard_count=0):
        """Synthesize slant-path cloud attenuation A_C(kTs) (dB) per Annex 1 §4.1."""
        _validate_slant_elevation(el)
        m_ilwc, sigma_ilwc, P_ilwc = lognormal_approximation_coefficient(lat, lon)
        Kl = float(specific_attenuation_coefficients(f, 273.15))
        sin_el = np.sin(np.deg2rad(el))
        m_c = m_ilwc.value + np.log(Kl / sin_el)
        if filter_params is None:
            b1, b2, g1, g2 = cls._BETA_C1, cls._BETA_C2, cls._GAMMA_C1, cls._GAMMA_C2
        else:
            b1, b2, g1, g2 = filter_params
        return cls._conditioned_lognormal_synthesis(
            m_c, sigma_ilwc.value, P_ilwc.value / 100.0, b1, b2, g1, g2, Ns, Ts=Ts, n=n, discard_count=discard_count
        )

    @classmethod
    def _fit_conditioned_lognormal_rain(cls, P_R_pct, Pi_candidates, eval_rain_fn):
        """Fit conditioned log-normal (m_R, sigma_R) to [Q^{-1}(Pi / P_R), ln(A_Ri)]."""
        Pi = Pi_candidates[Pi_candidates <= P_R_pct]
        if len(Pi) < 2:
            p_low = np.array([0.001, 0.002, 0.003, 0.005, 0.01])
            Pi = p_low[p_low <= P_R_pct]
        if len(Pi) < 2:
            return None, None
        Ai = np.array([eval_rain_fn(p_i) for p_i in Pi], dtype=float)
        valid = (Ai > 0) & (Pi < P_R_pct)
        Pi = Pi[valid]
        Ai = Ai[valid]
        if len(Pi) < 2:
            return None, None
        Q_inv = stats.norm.isf(Pi / P_R_pct)
        lnA = np.log(Ai)
        m_R, sigma_R = np.linalg.lstsq(np.vstack([np.ones(len(Q_inv)), Q_inv]).T, lnA, rcond=None)[0]
        return float(m_R), float(sigma_R)

    @classmethod
    def rain_attenuation_synthesis(cls, lat, lon, f, el, hs, Ns, tau=45, Ts=1, n=None, discard_count=0):
        """Synthesize slant-path rain attenuation A_R(kTs) (dB) per Annex 1 §5.1."""
        if hs is None:
            hs = topographic_altitude(lat, lon).to(u.km).value
        P_R_pct = float(rain_attenuation_probability(lat, lon, el, hs=hs).value)
        if P_R_pct <= 0:
            n_out = Ns if n is None else max(len(n) - discard_count, 0)
            return np.zeros(n_out, dtype=float)

        # P.618 rain_attenuation is valid up to p = 5%
        p_grid = np.array([0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 3.0, 5.0])
        m_R, sigma_R = cls._fit_conditioned_lognormal_rain(
            P_R_pct,
            p_grid,
            lambda p_i: rain_attenuation(lat, lon, f, el, hs, p_i, tau=tau).value,
        )
        if m_R is None:
            n_out = Ns if n is None else max(len(n) - discard_count, 0)
            return np.zeros(n_out, dtype=float)

        return cls._conditioned_lognormal_synthesis(
            m_R,
            sigma_R,
            P_R_pct / 100.0,
            cls._BETA_R1,
            cls._BETA_R2,
            cls._GAMMA_R1,
            cls._GAMMA_R2,
            Ns,
            Ts=Ts,
            n=n,
            discard_count=discard_count,
        )

    @classmethod
    def terrestrial_rain_attenuation_synthesis(cls, lat, lon, d, f, el, Ns, Ts=1, tau=45, R001=None, n=None):
        """Synthesize terrestrial single-link rain attenuation A_R(kTs) (dB) per Annex 3."""
        P_R_pct = float(rainfall_probability(lat, lon).value)
        if P_R_pct <= 0:
            return np.zeros(Ns if n is None else len(n), dtype=float)

        # P.530 §2.4.1 rain attenuation is valid for 0.001% <= p <= 1%
        p_grid = np.array([0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0])
        m_R, sigma_R = cls._fit_conditioned_lognormal_rain(
            P_R_pct,
            p_grid,
            lambda p_i: terrestrial_rain_attenuation(lat, lon, d, f, el, p_i, tau=tau, R001=R001).value,
        )
        if m_R is None:
            return np.zeros(Ns if n is None else len(n), dtype=float)

        return cls._conditioned_lognormal_synthesis(
            m_R,
            sigma_R,
            P_R_pct / 100.0,
            cls._BETA_R1,
            cls._BETA_R2,
            cls._GAMMA_R1,
            cls._GAMMA_R2,
            Ns,
            Ts=Ts,
            n=n,
        )

    @classmethod
    def multi_site_correlation_matrix(cls, D_km, component="rain", Ts=1):
        """Compute multi-site noise correlation matrix R_n and Cholesky factor C (Annex 1 §§3.2, 4.2, 5.2)."""
        D = np.asarray(D_km, dtype=float)
        if D.ndim != 2 or D.shape[0] != D.shape[1]:
            raise ValueError(f"Distance matrix D_km must be square (M x M), got shape {D.shape}")
        if not np.all(np.isfinite(D)):
            raise ValueError("Distance matrix D_km must contain only finite values.")
        if np.any(D < 0.0):
            raise ValueError("Distance matrix D_km must be non-negative.")
        if not np.allclose(D, D.T, rtol=1e-9, atol=1e-12):
            raise ValueError("Distance matrix D_km must be symmetric.")
        comp = component.strip().lower().replace("-", "_").replace(" ", "_")
        if comp in ("water_vapour", "water_vapor", "wv"):
            r_g = 0.29 * np.exp(-D / 38.0) + 0.71 * np.exp(-D / 900.0)
            rho = np.exp(-cls._BETA_WV * Ts)
            scale = (1.0 - rho**2) / (1.0 - rho**2)  # Eq. (8) for identical beta_WV
            rn = scale * r_g
        elif comp in ("cloud", "cl"):
            r_g = 0.55 * np.exp(-D / 24.0) + 0.45 * np.exp(-D / 700.0)
            rho1 = np.exp(-cls._BETA_C1 * Ts)
            rho2 = np.exp(-cls._BETA_C2 * Ts)
            g1, g2 = cls._GAMMA_C1, cls._GAMMA_C2
            denom = (
                g1**2 * (1.0 - rho1**2) / (1.0 - rho1**2)
                + g2**2 * (1.0 - rho2**2) / (1.0 - rho2**2)
                + 2.0 * g1 * g2 * np.sqrt((1.0 - rho1**2) * (1.0 - rho2**2)) / (1.0 - rho1 * rho2)
            )
            # P.1853-2 Eq. (20) uses 4-digit rounded weights, giving denom < 1 at short Ts;
            # clamping to >= 1 preserves positive definiteness as a convex combination of r_g and I.
            denom = max(float(denom), 1.0)
            rn = r_g / denom
        elif comp in ("rain", "ra", "total"):
            r_g = 0.59 * np.exp(-D / 31.0) + 0.41 * np.exp(-D / 800.0)
            rho1 = np.exp(-cls._BETA_R1 * Ts)
            rho2 = np.exp(-cls._BETA_R2 * Ts)
            g1, g2 = cls._GAMMA_R1, cls._GAMMA_R2
            denom = g1**2 + g2**2 + 2.0 * g1 * g2 * np.sqrt((1.0 - rho1**2) * (1.0 - rho2**2)) / (1.0 - rho1 * rho2)
            denom = max(float(denom), 1.0)
            rn = r_g / denom
        else:
            raise ValueError(f"Unknown component {component!r}; expected 'water_vapour', 'cloud', or 'rain'.")
        np.fill_diagonal(rn, 1.0)
        C = np.linalg.cholesky(rn)
        return rn, C

    @staticmethod
    def scintillation_attenuation_synthesis(Ns, f_c=0.1, Ts=1):
        return _ITU1853_1.scintillation_attenuation_synthesis(Ns, f_c=f_c, Ts=Ts)

    def total_attenuation_synthesis(
        self,
        lat,
        lon,
        f,
        el,
        p,
        D,
        Ns,
        Ts=1,
        hs=None,
        tau=45,
        eta=0.65,
        rho=None,
        H=None,
        P=None,
        hL=1000,
        return_contributions=False,
    ):
        """Synthesize single-site total tropospheric impairments per ITU-R P.1853-2 Annex 2 §2."""
        t_disc = 5_000_000

        def a_Fade(P_pct):
            lp = np.log10(P_pct)
            return -0.061 * lp**3 + 0.072 * lp**2 - 1.71 * lp + 3.0

        def a_Enhanc(P_pct):
            lp = np.log10(P_pct)
            return -0.0597 * lp**3 - 0.0835 * lp**2 - 1.258 * lp + 2.672

        # Step SS_TOT_1: Single white Gaussian noise process at Ts = 1 s
        n_total = int(Ns * Ts + t_disc)
        n = _rng.normal(0.0, 1.0, n_total)

        hs_user = hs
        if hs is None:
            hs = topographic_altitude(lat, lon).to(u.km).value

        # Step SS_TOT_2: Constant annual mean oxygen attenuation A_O
        Ao_scalar = self.oxygen_attenuation(lat, lon, f, el, hs=hs_user, P=P, rho=rho)

        # Step SS_TOT_3: Water vapour attenuation time series A_WV and Gaussian process G_WV
        Av, G_wv = self.water_vapour_attenuation_synthesis(
            lat, lon, f, el, Ns, Ts=1, hs=hs, n=n, return_gaussian=True, discard_count=t_disc
        )
        Ao = np.full_like(Av, Ao_scalar, dtype=float)

        # Step SS_TOT_4: Cloud attenuation using shared rain/cloud filter parameters
        rc_params = (self._BETA_R1, self._BETA_R2, self._GAMMA_R1, self._GAMMA_R2)
        Ac = self.cloud_attenuation_synthesis(lat, lon, f, el, Ns, Ts=1, n=n, filter_params=rc_params, discard_count=t_disc)

        # Step SS_TOT_5: Rain attenuation
        Ar = self.rain_attenuation_synthesis(lat, lon, f, el, hs, Ns, Ts=1, tau=tau, n=n, discard_count=t_disc)

        # Step SS_TOT_6: Cap A_C at Kl / sin(el) during rain events
        Kl = float(specific_attenuation_coefficients(f, 273.15))
        Ac_thresh = Kl / np.sin(np.deg2rad(el))
        Ac = np.where((Ar > 0.0) & (Ac > Ac_thresh), Ac_thresh, Ac)

        # Step SS_TOT_8..10: Unit-variance scintillation & fade/enhancement correction C_x
        sci_0 = self.scintillation_attenuation_synthesis(Ns * Ts, Ts=1)
        Q_sci_pct = 100.0 * stats.norm.sf(sci_0)
        Q_pos = np.where(sci_0 > 0.0, np.maximum(Q_sci_pct, 1e-12), 1.0)
        C_x = np.where(sci_0 > 0.0, a_Fade(Q_pos) / a_Enhanc(Q_pos), 1.0)
        C_x = np.where((C_x < 1.0) | (Q_sci_pct > 45.0), 1.0, C_x)

        # Step SS_TOT_11..13: Scintillation sigma_S, Gamma transform Z (Eq. 36), and Sci (Eq. 38)
        Tm = surface_mean_temperature(lat, lon).value
        lat_arr = prepare_input_array(lat)
        lon_arr = prepare_input_array(lon)
        P_val = float(np.ravel(self.annual_mean_surface_pressure(lat_arr, lon_arr))[0]) if P is None else float(P)
        sigma_S = float(scintillation_attenuation_sigma(lat, lon, f, el, p, D, eta, Tm - 273.15, H, P_val, hL).value)
        Z = stats.gamma.isf(stats.norm.sf(G_wv), 10.0, scale=sigma_S / 10.0)
        As = np.where(Ar > 1.0, sci_0 * C_x * Z * (Ar ** (5.0 / 12.0)), sci_0 * C_x * Z)

        # Step SS_TOT_14: Total tropospheric impairments
        A = Ar + Ac + Av + Ao + As
        if return_contributions:
            return (Ao + Av)[::Ts], Ac[::Ts], Ar[::Ts], As[::Ts], A[::Ts]
        return A[::Ts]


class _ITU1853_1:
    def __init__(self):
        self.__version__ = 1
        self.year = 2012
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.1853-1-201202-S/en"

    @staticmethod
    def rain_attenuation_synthesis(lat, lon, f, el, hs, Ns, tau=45, Ts=1, n=None):
        """
        For Earth-space paths, the time series synthesis method is valid for
        frequencies between 4 GHz and 55 GHz and elevation angles between
        5 deg and 90 deg.
        """

        # Step A1: Determine Prain (% of time), the probability of rain on the
        # path. Prain can be well approximated as P0(lat, lon)
        P_rain = rainfall_probability(lat, lon).to(u.dimensionless_unscaled).value
        if P_rain <= 0:
            return np.zeros(Ns if n is None else len(n), dtype=float)

        # Step A2: Construct the set of pairs [Pi, Ai] where Pi (% of time) is
        # the probability the attenuation Ai (dB) is exceeded where Pi < P_rain
        # (capped at 5%, the valid upper bound of ITU-R P.618).
        p_i = np.array([0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5])
        Pi = p_i[p_i < P_rain * 100]
        if len(Pi) < 2:
            p_low = np.array([0.001, 0.002, 0.003, 0.005, 0.01])
            Pi = p_low[p_low < P_rain * 100]
        Ai = np.zeros(len(Pi), dtype=float)

        for i, p in enumerate(Pi):
            Ai[i] = rain_attenuation(lat, lon, f, el, hs, p, tau=tau).value

        valid = Ai > 0
        Pi = Pi[valid]
        Ai = Ai[valid]
        if len(Pi) < 2:
            return np.zeros(Ns if n is None else len(n), dtype=float)

        # Step A3: Transform the set of pairs [Pi, Ai] to [Q^{-1}(Pi/100),
        # ln(Ai)]. Q^{-1}(p) = -Phi^{-1}(p) = -stats.norm.ppf(p)
        Q = -stats.norm.ppf(Pi / 100)
        lnA = np.log(Ai)

        # Step A4: Determine the variables sigma_lna, m_lna by performing a
        # least-squares fit to lnAi = sigma_lna Q^{-1}(Pi/100) + m_lna
        m, sigma = np.linalg.lstsq(np.vstack([np.ones(len(Q)), Q]).T, lnA, rcond=None)[0]

        # Step B: Set the low-pass filter parameter
        beta = 2e-4
        # Step C: compute the attenuation offset
        A_offset = np.exp(m + sigma * (-stats.norm.ppf(P_rain)))
        # Step D: Time series synthesis
        # D1: Synthesize a white Gaussian noise time series
        if n is None:
            n_disc = int(np.ceil(200000 / Ts))
            n = _rng.normal(0, 1, int(Ns) + n_disc)
            discard_samples = True
        else:
            discard_samples = False

        # D2, D3 : Filter the noise time series with a recursive low-pass
        # filter
        rho = np.exp(-beta * Ts)
        X = lfilter([np.sqrt(1 - rho**2)], [1, -rho], n, 0)
        # D4: Compute Y_rain (cap exponent below log(float64.max) to prevent overflow on extreme inputs)
        Y_rain = np.exp(np.minimum(m + sigma * X, 700.0))
        # D5: Compute Arain
        A_rain = np.maximum(Y_rain - A_offset, 0)

        # D6: Discard the first 200 000 s of samples from the synthesized series
        if discard_samples:
            A_rain = A_rain[n_disc:]

        return A_rain.flatten()

    @staticmethod
    def scintillation_attenuation_synthesis(Ns, f_c=0.1, Ts=1):
        """
        Synthesize a zero-mean, unit-variance normalized scintillation time
        series per Recommendation ITU-R P.1853-1 Section 2.2.
        """
        if not np.isfinite(f_c) or f_c <= 0:
            raise ValueError(f"Cut-off frequency must be finite and positive, got {f_c}")
        n_discard = 200000
        n_total = int(Ns) + n_discard
        noise = _rng.normal(0, 1, n_total)
        freqs = np.fft.rfftfreq(n_total, d=Ts)

        # ITU-R P.1853-1 §2.2: flat PSD for 0 < f <= f_c, rolling off as
        # f^(-8/3) for f > f_c -> amplitude response |H(f)| ~ (f / f_c)^(-4/3)
        H_f = np.ones_like(freqs)
        H_f[0] = 0.0
        above = freqs > f_c
        H_f[above] = (freqs[above] / f_c) ** (-4.0 / 3.0)

        # Normalize filter energy via Parseval's theorem so output has unit
        # variance (zero mean, std = 1)
        weights = np.full(len(H_f), 2.0)
        weights[0] = 1.0
        if n_total % 2 == 0:
            weights[-1] = 1.0
        rms_gain = np.sqrt(np.sum(weights * H_f**2) / n_total)
        H_f = H_f / rms_gain

        sci = np.fft.irfft(np.fft.rfft(noise) * H_f, n=n_total)
        return sci[n_discard:].flatten()

    @staticmethod
    def cloud_liquid_water_synthesis(lat, lon, Ns, Ts=1, n=None):
        """ """

        # Step A: Estimation of m, sigma and Pcwl
        m, sigma, Pcwl = lognormal_approximation_coefficient(lat, lon)
        m = m.value
        sigma = sigma.value
        Pcwl = Pcwl.value / 100

        if Pcwl <= 0 or np.isnan(m) or np.isnan(sigma):
            return np.zeros(Ns if n is None else len(n), dtype=float)

        # Step B: Low pass filter parameters
        beta_1 = 7.17e-4
        beta_2 = 2.01e-5
        gamma_1 = 0.349
        gamma_2 = 0.830

        # Step C: Truncation threshold
        alpha = stats.norm.ppf(1 - Pcwl)

        # Step D: Time series synthesis
        # Step D1: Synthesize a white Gaussian noise time series
        if n is None:
            n_disc = int(np.ceil(500000 / Ts))
            n = _rng.normal(0, 1, int(Ns) + n_disc)
            discard_samples = True
        else:
            discard_samples = False

        # Step D3: Filter the noise time series, with two recursive low-pass
        # filters
        rho_1 = np.exp(-beta_1 * Ts)
        X_1 = lfilter([np.sqrt(1 - rho_1**2)], [1, -rho_1], n, 0)
        rho_2 = np.exp(-beta_2 * Ts)
        X_2 = lfilter([np.sqrt(1 - rho_2**2)], [1, -rho_2], n, 0)
        # Step D4: Compute Gc(kTs),
        G_c = gamma_1 * X_1 + gamma_2 * X_2
        # Step D5: Compute L(kTs) (kg/m^2) using tail-safe isf(Q(Gc)/Pcwl)
        above = G_c > alpha
        tail_prob = np.where(above, np.clip(stats.norm.sf(G_c) / Pcwl, 1e-15, 1.0 - 1e-15), 0.5)
        L = np.where(above, np.exp(m + sigma * stats.norm.isf(tail_prob)), 0.0)

        # D6: Discard the first 500 000 s of samples from the synthesized series
        if discard_samples:
            L = L[n_disc:]

        return L.flatten()

    @staticmethod
    def integrated_water_vapour_coefficients(lat, lon, hs=None):
        # A Estimation of κ and λ
        ps = np.array([0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50])
        Vi = np.array([total_water_vapour_content(lat, lon, p_i, alt=hs).value for p_i in ps])

        ln_lnPi = np.log(-np.log(ps / 100))
        ln_Vi = np.log(Vi)

        a, b = np.linalg.lstsq(np.vstack([ln_Vi, np.ones(len(ln_Vi))]).T, ln_lnPi, rcond=None)[0]
        kappa = a
        lambd = np.exp(-b / a)
        return kappa, lambd

    def integrated_water_vapour_synthesis(self, lat, lon, Ns, Ts=1, n=None, hs=None, coeffs=None):
        # A Estimation of κ and λ
        if coeffs is None:
            kappa, lambd = self.integrated_water_vapour_coefficients(lat, lon, hs=hs)
        else:
            kappa, lambd = coeffs

        # B Low-pass filter parameter
        beta_V = 3.24e-6

        # Step C: Time series synthesis
        # Step C1: Synthesize a white Gaussian noise time series
        if n is None:
            n_disc = int(np.ceil(5000000 / Ts))
            n = _rng.normal(0, 1, int(Ns) + n_disc)
            discard_samples = True
        else:
            discard_samples = False

        # Step C3: Filter the noise time series with a recursive low-pass filter
        rho = np.exp(-beta_V * Ts)
        G_v = lfilter([np.sqrt(1 - rho**2)], [1, -rho], n, 0)
        # Step C4: Compute V(kTs) = lambda * (-ln(Q(G_v)))^(1 / kappa)
        V = lambd * (-stats.norm.logsf(G_v)) ** (1.0 / kappa)
        # Step C5: Discard the first 5 000 000 s of samples from the series
        if discard_samples:
            V = V[n_disc:]

        return V.flatten()

    def total_attenuation_synthesis(
        self,
        lat,
        lon,
        f,
        el,
        p,
        D,
        Ns,
        Ts=1,
        hs=None,
        tau=45,
        eta=0.65,
        rho=None,
        H=None,
        P=None,
        hL=1000,
        return_contributions=False,
    ):
        t_disc = int(5e6)
        # Step A Correlation coefficients:
        C_RC = 1
        C_CV = 0.8

        # Step B Scintillation polynomials
        def a_Fade(p):
            return -0.061 * np.log10(p) ** 3 + 0.072 * np.log10(p) ** 2 - 1.71 * np.log10(p) + 3

        def a_Enhanc(p):
            return -0.0597 * np.log10(p) ** 3 - 0.0835 * np.log10(p) ** 2 - 1.258 * np.log10(p) + 2.672

        # Step C1-C5:
        n_total = int(Ns * Ts + t_disc)
        n_R = _rng.normal(0, 1, n_total)
        n_V0 = _rng.normal(0, 1, n_total)
        if C_RC == 1:
            n_L = n_R
        else:
            n_L0 = _rng.normal(0, 1, n_total)
            n_L = C_RC * n_R + np.sqrt(1 - C_RC**2) * n_L0
        n_V = C_CV * n_L + np.sqrt(1 - C_CV**2) * n_V0

        # Step C6: Compute the rain attenuation time series
        if hs is None:
            hs = topographic_altitude(lat, lon).to(u.km).value
        Ar = self.rain_attenuation_synthesis(lat, lon, f, el, hs, Ns, Ts=1, tau=tau, n=n_R)
        Ar = Ar[t_disc:]

        # Step C7: Compute the cloud integrated liquid water content time
        # series and convert to slant-path cloud attenuation
        L = self.cloud_liquid_water_synthesis(lat, lon, Ns, Ts=1, n=n_L)
        L = L[t_disc:]
        Ac = np.ravel(cloud_attenuation(lat, lon, el, f, p, Lred=L).value)

        # Step C9: Identify time stamps where A_R > 0 and L > 1
        idx = np.where(np.logical_and(Ar > 0, L > 1))[0]
        idx_no = np.where(np.logical_not(np.logical_and(Ar > 0, L > 1)))[0]

        # Step C10: Discard the previous values of Ac and re-compute them by
        # linear interpolation vs. time starting from the non-discarded cloud
        # attenuations values
        if len(idx) > 0 and len(idx_no) > 0:
            Ac[idx] = np.interp(idx, idx_no, Ac[idx_no])

        # Step C11: Compute the integrated water vapour content time series
        kappa, lambd = self.integrated_water_vapour_coefficients(lat, lon, hs=hs)
        V = self.integrated_water_vapour_synthesis(lat, lon, Ns, Ts=1, n=n_V, hs=hs, coeffs=(kappa, lambd))
        V = V[t_disc:]

        # Step C13: Compute the mean annual temperature Tm for the location of
        # interest using experimental values if available.
        Tm = surface_mean_temperature(lat, lon).value

        if P is None:
            P = standard_pressure(hs).value

        if rho is None:
            rho = standard_water_vapour_density(hs).value

        e = Tm * rho / 216.7
        Pd = P - e

        # Step C12: Convert the integrated water vapour content time series
        # V into slant-path water vapour attenuation time series AV(kTs)
        sin_el = np.sin(np.deg2rad(el))
        Av = zenit_water_vapour_attenuation(lat, lon, p, f, V_t=V, h=hs, P=Pd, rho=rho, T=Tm).value / sin_el

        # Step C14: Convert the mean annual temperature Tm into mean annual
        # oxygen attenuation AO following the method recommended in
        # Recommendation ITU-R P.676.
        go = gamma0_exact(f, Pd, rho, Tm).value
        ho, _ = slant_inclined_path_equivalent_height(f, Pd, rho, Tm).value
        Ao = (ho * go / sin_el) * np.ones_like(Ar, dtype=float)

        # Step C15: Synthesize unit variance scintillation time series
        sci_0 = self.scintillation_attenuation_synthesis(Ns * Ts, Ts=1)

        # Step C16: Compute the correction coefficient time series Cx(kTs) in
        # order to distinguish between scintillation fades and enhancements:
        Q_sci = 100 * stats.norm.sf(sci_0)
        Q_pos = np.where(sci_0 > 0, np.maximum(Q_sci, 1e-12), 1.0)
        C_x = np.where(sci_0 > 0, a_Fade(Q_pos) / a_Enhanc(Q_pos), 1.0)

        # Step C17: Transform the integrated water vapour content time series
        # V(kTs) into the Gamma distributed time series Z(kTs) (alpha=10, beta=0.1)
        Z = stats.gamma.isf(np.exp(-((V / lambd) ** kappa)), 10, scale=0.1)

        # Step C18: Compute the scintillation standard deviation σ following
        # the method recommended in Recommendation ITU-R P.618 (T in °C).
        sigma = scintillation_attenuation_sigma(lat, lon, f, el, p, D, eta, Tm - 273.15, H, P, hL).value

        # Step C19: Compute the scintillation time series sci:
        As = np.where(Ar > 1, sigma * sci_0 * C_x * Z * Ar ** (5 / 12), sigma * sci_0 * C_x * Z)

        # Step C20: Compute total tropospheric attenuation time series A(kTs)
        # as follows:
        A = Ar + Ac + Av + Ao + As

        if return_contributions:
            return (Ao + Av)[::Ts], Ac[::Ts], Ar[::Ts], As[::Ts], A[::Ts]
        return A[::Ts]

    @staticmethod
    def annual_mean_surface_pressure(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-1 does not provide integral digital maps of annual mean surface pressure."
        )

    @staticmethod
    def annual_mean_water_vapour_density(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-1 does not provide integral digital maps of annual mean water vapour density."
        )

    @staticmethod
    def oxygen_attenuation(*args, **kwargs):
        raise NotImplementedError("Recommendation ITU-R P.1853-1 does not specify a standalone oxygen attenuation method.")

    @staticmethod
    def water_vapour_attenuation_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-1 does not specify direct water vapour attenuation time series synthesis."
        )

    @staticmethod
    def cloud_attenuation_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-1 does not specify direct cloud attenuation time series synthesis."
        )

    @staticmethod
    def terrestrial_rain_attenuation_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-1 does not specify terrestrial rain attenuation time series synthesis."
        )

    @staticmethod
    def multi_site_correlation_matrix(*args, **kwargs):
        raise NotImplementedError("Recommendation ITU-R P.1853-1 does not specify multi-site correlation matrices.")


class _ITU1853_0:
    def __init__(self):
        self.__version__ = 0
        self.year = 2009
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.1853-0-200910-S/en"

    @staticmethod
    def rain_attenuation_synthesis(*args, **kwargs):
        return _ITU1853_1.rain_attenuation_synthesis(*args, **kwargs)

    @staticmethod
    def scintillation_attenuation_synthesis(*args, **kwargs):
        return _ITU1853_1.scintillation_attenuation_synthesis(*args, **kwargs)

    @staticmethod
    def cloud_liquid_water_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not specify a method to "
            "compute time series for the cloud liquid water content."
        )

    @staticmethod
    def integrated_water_vapour_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not specify a method to compute time series for the water vapour content."
        )

    @staticmethod
    def total_attenuation_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not specify a method to "
            "compute time series for the total atmospheric attenuation."
        )

    @staticmethod
    def annual_mean_surface_pressure(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not provide integral digital maps of annual mean surface pressure."
        )

    @staticmethod
    def annual_mean_water_vapour_density(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not provide integral digital maps of annual mean water vapour density."
        )

    @staticmethod
    def oxygen_attenuation(*args, **kwargs):
        raise NotImplementedError("Recommendation ITU-R P.1853-0 does not specify a standalone oxygen attenuation method.")

    @staticmethod
    def water_vapour_attenuation_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not specify direct water vapour attenuation time series synthesis."
        )

    @staticmethod
    def cloud_attenuation_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not specify direct cloud attenuation time series synthesis."
        )

    @staticmethod
    def terrestrial_rain_attenuation_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not specify terrestrial rain attenuation time series synthesis."
        )

    @staticmethod
    def multi_site_correlation_matrix(*args, **kwargs):
        raise NotImplementedError("Recommendation ITU-R P.1853-0 does not specify multi-site correlation matrices.")


__model = __ITU1853()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.1853 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 2: Activates Recommendation ITU-R P.1853-2 (2019-08) (Current version)
          * 1: Activates Recommendation ITU-R P.1853-1 (2012-02) (Superseded)
          * 0: Activates Recommendation ITU-R P.1853-0 (2009-10) (Superseded)
    """
    global __model
    __model = __ITU1853(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.1853 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def set_seed(seed: int | np.random.SeedSequence | np.random.BitGenerator | np.random.Generator | None) -> None:
    """
    Set the seed used to generate random numbers.

    Initializes the module-local ``numpy.random.Generator`` via
    ``numpy.random.default_rng(seed)`` without mutating NumPy's global
    legacy RNG state.

    Parameters
    ----------
    seed : int, SeedSequence, BitGenerator, Generator, or None
        Seed or generator passed to ``numpy.random.default_rng``.
    """
    __model.set_seed(seed)


def rain_attenuation_synthesis(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    hs: NumberLike,
    Ns: ScalarLike,
    Ts: ScalarLike = 1,
    tau: NumberLike = 45,
    n: NumberLike | None = None,
) -> u.Quantity:
    """
    A method to generate a synthetic time series of rain attenuation values.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    f : number or Quantity
        Frequency (GHz).
    el : sequence or number
        Elevation angle (degrees).
    hs : number, sequence, numpy.ndarray, or None
        Height above mean sea level of the earth station (km). If None, an
        estimate is obtained from the maps of topographic altitude
        given in Recommendation ITU-R P.1511.
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (seconds). Must be a
        whole number of seconds. Default is 1 s.
    tau : number, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
    n : list or numpy.ndarray, optional
        Additive white Gaussian noise sequence used as input for the
        time series synthesis. If None, a sequence is generated internally.

    Returns
    -------
    rain_att : Quantity
        Synthesized rain attenuation time series (dB).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """

    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    hs = prepare_quantity(hs, u.km, "Height above mean sea level of the earth station")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.rain_attenuation_synthesis(lat, lon, f, el, hs, Ns, Ts=Ts, tau=tau, n=n)
    return val * u.dB


def scintillation_attenuation_synthesis(Ns: ScalarLike, f_c: NumberLike = 0.1, Ts: ScalarLike = 1) -> u.Quantity:
    """
    A method to generate a synthetic zero-mean, unit-variance normalized
    scintillation time series.

    Parameters
    ----------
    Ns : int
        Number of samples. Must be a whole number.
    f_c : float or Quantity, optional
        Cut-off frequency for the low-pass filter (Hz). Default is 0.1 Hz.
    Ts : int or Quantity, optional
        Time step between consecutive samples (seconds). Must be a
        whole number of seconds. Default is 1 s.

    Returns
    -------
    sci_att : Quantity
        Synthesized zero-mean, unit-variance normalized scintillation time
        series (dimensionless).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """

    f_c = prepare_quantity(f_c, u.Hz, "Cut-off frequency")
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.scintillation_attenuation_synthesis(Ns, f_c, Ts)
    return val * u.dimensionless_unscaled


def integrated_water_vapour_synthesis(
    lat: NumberLike, lon: NumberLike, Ns: ScalarLike, Ts: ScalarLike = 1, n: NumberLike | None = None
) -> u.Quantity:
    """The time series synthesis method generates a time series that
    reproduces the spectral characteristics and the distribution of water
    vapour content.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (seconds). Must be a
        whole number of seconds. Default is 1 s.
    n : list or numpy.ndarray, optional
        Additive white Gaussian noise sequence used as input for the
        time series synthesis. If None, a sequence is generated internally.

    Returns
    -------
    V : Quantity
        Synthesized water vapour content time series (kg/m^2).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """

    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.integrated_water_vapour_synthesis(lat, lon, Ns, Ts, n)
    return val * u.kg / u.m**2


def cloud_liquid_water_synthesis(
    lat: NumberLike, lon: NumberLike, Ns: ScalarLike, Ts: ScalarLike = 1, n: NumberLike | None = None
) -> u.Quantity:
    """The time series synthesis method generates a time series that
    reproduces the spectral characteristics, rate of change and duration
    statistics of cloud liquid content events.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (seconds). Must be a
        whole number of seconds. Default is 1 s.
    n : list or numpy.ndarray, optional
        Additive white Gaussian noise sequence used as input for the
        time series synthesis. If None, a sequence is generated internally.

    Returns
    -------
    L : Quantity
        Synthesized cloud liquid water time series (kg/m^2).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """

    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.cloud_liquid_water_synthesis(lat, lon, Ns, Ts, n)
    return val * u.kg / u.m**2


@overload
def total_attenuation_synthesis(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    Ns: ScalarLike,
    Ts: ScalarLike = 1,
    hs: NumberLike | None = None,
    tau: NumberLike = 45,
    eta: NumberLike = 0.65,
    rho: NumberLike | None = None,
    H: NumberLike | None = None,
    P: NumberLike | None = None,
    hL: NumberLike = 1000,
    return_contributions: Literal[False] = False,
) -> u.Quantity: ...


@overload
def total_attenuation_synthesis(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    Ns: ScalarLike,
    Ts: ScalarLike = 1,
    hs: NumberLike | None = None,
    tau: NumberLike = 45,
    eta: NumberLike = 0.65,
    rho: NumberLike | None = None,
    H: NumberLike | None = None,
    P: NumberLike | None = None,
    hL: NumberLike = 1000,
    *,
    return_contributions: Literal[True],
) -> tuple[u.Quantity, u.Quantity, u.Quantity, u.Quantity, u.Quantity]: ...


@overload
def total_attenuation_synthesis(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    Ns: ScalarLike,
    Ts: ScalarLike,
    hs: NumberLike | None,
    tau: NumberLike,
    eta: NumberLike,
    rho: NumberLike | None,
    H: NumberLike | None,
    P: NumberLike | None,
    hL: NumberLike,
    return_contributions: Literal[True],
) -> tuple[u.Quantity, u.Quantity, u.Quantity, u.Quantity, u.Quantity]: ...


@overload
def total_attenuation_synthesis(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    Ns: ScalarLike,
    Ts: ScalarLike = 1,
    hs: NumberLike | None = None,
    tau: NumberLike = 45,
    eta: NumberLike = 0.65,
    rho: NumberLike | None = None,
    H: NumberLike | None = None,
    P: NumberLike | None = None,
    hL: NumberLike = 1000,
    return_contributions: bool = False,
) -> u.Quantity | tuple[u.Quantity, u.Quantity, u.Quantity, u.Quantity, u.Quantity]: ...


def total_attenuation_synthesis(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    Ns: ScalarLike,
    Ts: ScalarLike = 1,
    hs: NumberLike | None = None,
    tau: NumberLike = 45,
    eta: NumberLike = 0.65,
    rho: NumberLike | None = None,
    H: NumberLike | None = None,
    P: NumberLike | None = None,
    hL: NumberLike = 1000,
    return_contributions: bool = False,
) -> u.Quantity | tuple[u.Quantity, u.Quantity, u.Quantity, u.Quantity, u.Quantity]:
    """The time series synthesis method generates a time series that
    reproduces the spectral characteristics, rate of change and duration
    statistics of the total atmospheric attenuation events.

    The time series is obtained considering the contributions of gaseous,
    cloud, rain, and scintillation attenuation.

    Parameters
    ----------
    lat : number
        Latitude of the receiver point (deg).
    lon : number
        Longitude of the receiver point (deg).
    f : number or Quantity
        Frequency (GHz).
    el : number or Quantity
        Elevation angle (degrees).
    p : number or Quantity
        Percentage of time the rain attenuation value is exceeded (%).
    D : number or Quantity
        Physical diameter of the earth-station antenna (m).
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (seconds). Must be a
        whole number of seconds. Default is 1 s.
    hs : number or Quantity, optional
        Height above mean sea level of the earth station (km). If local data
        for the earth station height above mean sea level are not available,
        an estimate is obtained from the maps of topographic altitude given
        in Recommendation ITU-R P.1511.
    tau : number or Quantity, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
    eta : number, optional
        Antenna efficiency. Default value is 0.65.
    rho : number or Quantity, optional
        Water vapour density (g/m^3). If not provided, an estimate is obtained
        from the reference standard atmosphere in Recommendation ITU-R P.835.
    H : number or Quantity, optional
        Average surface relative humidity (%) at the site. If None, uses
        Recommendation ITU-R P.453 to estimate the wet term of the radio
        refractivity.
    P : number or Quantity, optional
        Average surface pressure (hPa) at the site. If None, uses the
        reference standard atmosphere in Recommendation ITU-R P.835.
    hL : number or Quantity, optional
        Height of the turbulent layer (m). Default value is 1000 m.
    return_contributions : bool, optional
        Determines whether individual contributions from gases, clouds, rain,
        and scintillation are returned in addition to the total attenuation
        (True), or just the total atmospheric attenuation (False).
        Default is False.

    Returns
    -------
    A : Quantity
        Synthesized total atmospheric attenuation time series (dB), returned
        when ``return_contributions`` is False.
    Ag, Ac, Ar, As, A : tuple of Quantity
        Synthesized gaseous, cloud, rain, and scintillation contributions to
        total attenuation time series, and synthesized total attenuation time
        series (dB), returned when ``return_contributions`` is True.

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """

    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    p = prepare_quantity(p, u.percent, "Exceedance probability")
    D = prepare_quantity(D, u.m, "Antenna diameter")
    hs = prepare_quantity(hs, u.km, "Height above mean sea level of the earth station")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    eta = prepare_quantity(eta, u.one, "Antenna efficiency")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapor density")
    H = prepare_quantity(H, u.percent, "Average surface relative humidity")
    P = prepare_quantity(P, u.hPa, "Average surface pressure")
    hL = prepare_quantity(hL, u.m, "Height of the turbulent layer")
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)

    val = __model.total_attenuation_synthesis(
        lat,
        lon,
        f,
        el,
        p,
        D,
        Ns,
        Ts=Ts,
        tau=tau,
        hs=hs,
        eta=eta,
        rho=rho,
        H=H,
        P=P,
        hL=hL,
        return_contributions=return_contributions,
    )
    if return_contributions:
        return tuple([v * u.dB for v in val])
    return val * u.dB


def annual_mean_surface_pressure(lat: NumberLike, lon: NumberLike) -> u.Quantity:
    """
    Annual mean surface pressure from the integral digital map in
    Recommendation ITU-R P.1853-2 (Annex 1, Section 2.1).

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).

    Returns
    -------
    P : Quantity
        Annual mean surface pressure (hPa).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lon = np.mod(lon, 360)
    val = __model.annual_mean_surface_pressure(lat, lon)
    return prepare_output_array(val, type_output) * u.hPa


def annual_mean_water_vapour_density(lat: NumberLike, lon: NumberLike) -> u.Quantity:
    """
    Annual mean surface water vapour density from the integral digital map in
    Recommendation ITU-R P.1853-2 (Annex 1, Section 2.1).

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).

    Returns
    -------
    rho : Quantity
        Annual mean surface water vapour density (g/m^3).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lon = np.mod(lon, 360)
    val = __model.annual_mean_water_vapour_density(lat, lon)
    return prepare_output_array(val, type_output) * u.g / u.m**3


def oxygen_attenuation(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    hs: NumberLike | None = None,
    T: NumberLike | None = None,
    P: NumberLike | None = None,
    rho: NumberLike | None = None,
) -> u.Quantity:
    """
    Annual mean slant-path oxygen attenuation computed from the annual mean
    surface temperature, pressure, and water vapour density maps per
    Recommendation ITU-R P.1853-2 (Annex 1, Section 2.2).

    Parameters
    ----------
    lat : number
        Latitude of the receiver point (deg).
    lon : number
        Longitude of the receiver point (deg).
    f : number or Quantity
        Frequency (GHz).
    el : number or Quantity
        Elevation angle (deg).
    hs : number or Quantity, optional
        Height above mean sea level of the earth station (km).
    T : number or Quantity, optional
        Annual mean surface temperature (K). If None, obtained from ITU-R P.1510.
    P : number or Quantity, optional
        Annual mean surface pressure (hPa). If None, obtained from the P.1853-2
        ``P_Annual`` digital map.
    rho : number or Quantity, optional
        Annual mean surface water vapour density (g/m^3). If None, obtained from
        the P.1853-2 ``WV_Annual`` digital map.

    Returns
    -------
    A_O : Quantity
        Annual mean slant-path oxygen attenuation (dB).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    hs = prepare_quantity(hs, u.km, "Height above mean sea level of the earth station")
    T = prepare_quantity(T, u.K, "Surface temperature")
    P = prepare_quantity(P, u.hPa, "Surface pressure")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    val = __model.oxygen_attenuation(lat, lon, f, el, hs=hs, T=T, P=P, rho=rho)
    return val * u.dB


def water_vapour_attenuation_synthesis(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    Ns: ScalarLike,
    Ts: ScalarLike = 1,
    hs: NumberLike | None = None,
    n: NumberLike | None = None,
) -> u.Quantity:
    """
    Synthesize a single-site slant-path water vapour attenuation time series
    using the Weibull-transformed AR(1) method in Recommendation ITU-R P.1853-2
    (Annex 1, Section 3.1).

    Parameters
    ----------
    lat : number
        Latitude of the receiver point (deg).
    lon : number
        Longitude of the receiver point (deg).
    f : number or Quantity
        Frequency (GHz).
    el : number or Quantity
        Elevation angle (deg).
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (s). Default is 1 s.
    hs : number or Quantity, optional
        Height above mean sea level of the earth station (km).
    n : list or numpy.ndarray, optional
        Additive white Gaussian noise sequence used as input. If None, generated
        internally with a 5,000,000 s warm-up transient discarded.

    Returns
    -------
    A_WV : Quantity
        Synthesized slant-path water vapour attenuation time series (dB).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    hs = prepare_quantity(hs, u.km, "Height above mean sea level of the earth station")
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.water_vapour_attenuation_synthesis(lat, lon, f, el, Ns, Ts=Ts, hs=hs, n=n)
    return val * u.dB


def cloud_attenuation_synthesis(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    Ns: ScalarLike,
    Ts: ScalarLike = 1,
    n: NumberLike | None = None,
) -> u.Quantity:
    """
    Synthesize a single-site slant-path cloud attenuation time series using the
    conditioned log-normal dual-pole filter method in Recommendation ITU-R
    P.1853-2 (Annex 1, Section 4.1).

    Parameters
    ----------
    lat : number
        Latitude of the receiver point (deg).
    lon : number
        Longitude of the receiver point (deg).
    f : number or Quantity
        Frequency (GHz).
    el : number or Quantity
        Elevation angle (deg).
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (s). Default is 1 s.
    n : list or numpy.ndarray, optional
        Additive white Gaussian noise sequence used as input. If None, generated
        internally with a 5,000,000 s warm-up transient discarded.

    Returns
    -------
    A_C : Quantity
        Synthesized slant-path cloud attenuation time series (dB).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.cloud_attenuation_synthesis(lat, lon, f, el, Ns, Ts=Ts, n=n)
    return val * u.dB


def terrestrial_rain_attenuation_synthesis(
    lat: NumberLike,
    lon: NumberLike,
    d: NumberLike,
    f: NumberLike,
    el: NumberLike,
    Ns: ScalarLike,
    Ts: ScalarLike = 1,
    tau: NumberLike = 45,
    R001: NumberLike | None = None,
    n: NumberLike | None = None,
) -> u.Quantity:
    """
    Synthesize a terrestrial single-link rain attenuation time series per
    Recommendation ITU-R P.1853-2 (Annex 3).

    Parameters
    ----------
    lat : number
        Latitude of the receiver point (deg).
    lon : number
        Longitude of the receiver point (deg).
    d : number or Quantity
        Terrestrial path length (km).
    f : number or Quantity
        Frequency (GHz).
    el : number or Quantity
        Path elevation angle (deg).
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (s). Default is 1 s.
    tau : number or Quantity, optional
        Polarization tilt angle relative to the horizontal (deg). Default is 45.
    R001 : number or Quantity, optional
        Rainfall rate exceeded for 0.01 % of an average year (mm/h). If None,
        obtained from Recommendation ITU-R P.837.
    n : list or numpy.ndarray, optional
        Additive white Gaussian noise sequence used as input. If None, generated
        internally with a 5,000,000 s warm-up transient discarded.

    Returns
    -------
    A_R : Quantity
        Synthesized terrestrial rain attenuation time series (dB).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    d = prepare_quantity(d, u.km, "Path length")
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    R001 = prepare_quantity(R001, u.mm / u.hr, "Rainfall rate exceeded for 0.01% of the time")
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.terrestrial_rain_attenuation_synthesis(lat, lon, d, f, el, Ns, Ts=Ts, tau=tau, R001=R001, n=n)
    return val * u.dB


def multi_site_correlation_matrix(
    D: NumberLike, component: str = "rain", Ts: ScalarLike = 1
) -> tuple[np.ndarray[Any, Any], np.ndarray[Any, Any]]:
    """
    Compute the spatial noise correlation matrix ``R_n`` and its lower-triangular
    Cholesky factor ``C`` (``R_n = C @ C.T``) for multi-site time series
    synthesis per Recommendation ITU-R P.1853-2 (Annex 1, Sections 3.2, 4.2,
    and 5.2).

    Parameters
    ----------
    D : numpy.ndarray or Quantity
        Symmetric ``M x M`` inter-site distance matrix (km).
    component : {'water_vapour', 'cloud', 'rain'}, optional
        Tropospheric impairment component. Default is ``'rain'``.
    Ts : int or Quantity, optional
        Time step between consecutive samples (s). Default is 1 s.

    Returns
    -------
    R_n : numpy.ndarray
        ``M x M`` driving white-noise spatial correlation matrix.
    C : numpy.ndarray
        ``M x M`` lower-triangular Cholesky factor such that ``R_n = C @ C.T``.

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    D_km = prepare_quantity(D, u.km, "Inter-site distance matrix")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    return __model.multi_site_correlation_matrix(D_km, component=component, Ts=Ts)
