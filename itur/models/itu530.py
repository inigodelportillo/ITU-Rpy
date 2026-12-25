from __future__ import annotations

import lzma
from typing import Any

import numpy as np
from astropy import units as u

from itur._typing import NumberLike
from itur.data_manager import resolve_data_path
from itur.models.itu453 import DN65
from itur.models.itu837 import rainfall_rate
from itur.models.itu838 import rain_specific_attenuation, rain_specific_attenuation_coefficients
from itur.models.itu1144 import bilinear_2D_interpolator
from itur.utils import get_input_type, load_data_interpolator, prepare_input_array, prepare_output_array, prepare_quantity


def _load_lzma_d2_grid(rel_path):
    """Decompress a lossless 2D-delta LZMA-encoded map stored inside an ``.npz`` file."""
    path = resolve_data_path(rel_path)
    with np.load(path) as data:
        raw = lzma.decompress(data["lzma_d2"].tobytes())
        d2 = np.frombuffer(raw, dtype="<i4").reshape(tuple(data["shape"])).astype(np.int64)
        scale = float(data["scale"])
    return np.cumsum(np.cumsum(d2, axis=0), axis=1).astype(np.float64) / scale


class __ITU530__:
    """Private class to model the ITU-R P.530 recommendations.

    Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems.

    Available versions:

       * P.530-19 (2025-09) (Current version)
       * P.530-18 (2021-09) (Superseded)
       * P.530-17 (2017-12) (Superseded)
       * P.530-16 (2015-07) (Superseded)
       * P.530-15 (2013-09) (Superseded)
       * P.530-14 (2012-02) (Superseded)
       * P.530-13 (2009-10) (Superseded)
       * P.530-12 (2007-02) (Superseded)
       * P.530-11 (2005-03) (Superseded)
       * P.530-10 (2001-11) (Superseded)
       * P.530-9 (2001-02) (Superseded)
       * P.530-8 (1999-10) (Superseded)
       * P.530-7 (1997-08) (Superseded)
       * P.530-6 (1995-10) (Superseded)
       * P.530-5 (1994-08) (Superseded)

    This recommendation includes prediction methods for the propagation effects
    that should be taken into account in the design of digital fixed
    line-of-sight links, both in clear-air and rainfall conditions. It also
    provides link design guidance in clear step-by-step procedures including
    the use of mitigation techniques to minimize propagation impairments. The
    final outage predicted is the base for other Recommendations addressing
    error performance and availability.
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.530 recommendation.

    def __init__(self, version=19):
        if version == 19:
            self.instance = _ITU530_19()
        elif version == 18:
            self.instance = _ITU530_18()
        elif version == 17:
            self.instance = _ITU530_17_()
        elif version == 16:
            self.instance = _ITU530_16()
        elif version == 15:
            self.instance = _ITU530_15()
        elif version == 14:
            self.instance = _ITU530_14()
        elif version == 13:
            self.instance = _ITU530_13()
        elif version == 12:
            self.instance = _ITU530_12()
        elif version == 11:
            self.instance = _ITU530_11()
        elif version == 10:
            self.instance = _ITU530_10()
        elif version == 9:
            self.instance = _ITU530_9()
        elif version == 8:
            self.instance = _ITU530_8()
        elif version == 7:
            self.instance = _ITU530_7()
        elif version == 6:
            self.instance = _ITU530_6()
        elif version == 5:
            self.instance = _ITU530_5()
        else:
            raise ValueError("Version " + str(version) + " is not implemented" + " for the ITU-R P.530 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def fresnel_ellipse_radius(self, d1, d2, f):
        return self.instance.fresnel_ellipse_radius(d1, d2, f)

    def diffraction_loss(self, d1, d2, h, f):
        return self.instance.diffraction_loss(d1, d2, h, f)

    def geoclimatic_factor(self, lat, lon):
        return self.instance.geoclimatic_factor(lat, lon)

    def refractivity_increase_75m(self, lat, lon):
        return self.instance.refractivity_increase_75m(lat, lon)

    def multipath_loss_for_A(self, lat, lon, h_e, h_r, d, f, A, h_t=0):
        return self.instance.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A, h_t=h_t)

    def multipath_loss(self, lat, lon, h_e, h_r, d, f, A, h_t=0):
        return self.instance.multipath_loss(lat, lon, h_e, h_r, d, f, A, h_t=h_t)

    def multipath_enhancement(self, lat, lon, h_e, h_r, d, f, E, h_t=0):
        return self.instance.multipath_enhancement(lat, lon, h_e, h_r, d, f, E, h_t=h_t)

    def rain_attenuation(self, lat, lon, d, f, el, p, tau=45, R001=None):
        return self.instance.rain_attenuation(lat, lon, d, f, el, p, tau, R001)

    def inverse_rain_attenuation(self, lat, lon, d, f, el, Ap, tau=45, R001=None):
        return self.instance.inverse_rain_attenuation(lat, lon, d, f, el, Ap, tau, R001)

    def rain_event_count(self, lat, lon, d, f, el, A, tau=45, R001=None):
        return self.instance.rain_event_count(lat, lon, d, f, el, A, tau, R001)

    def XPD_outage_clear_air(self, lat, lon, h_e, h_r, d, f, XPD_g, C0_I, XPIF=0, h_t=0):
        return self.instance.XPD_outage_clear_air(lat, lon, h_e, h_r, d, f, XPD_g, C0_I, XPIF, h_t=h_t)

    def XPD_outage_precipitation(self, lat, lon, d, f, el, C0_I, tau=45, U0=15, XPIF=0, R001=None):
        return self.instance.XPD_outage_precipitation(lat, lon, d, f, el, C0_I, tau, U0, XPIF, R001=R001)


class _ITU530_18:
    """Implementation of Recommendation ITU-R P.530-18 (2021-09)."""

    _logk_interp = None
    _dn75_interp = None

    def __init__(self):
        self.__version__ = 18
        self.year = 2021
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.530-18-202109-S/en"

    @classmethod
    def _build_quarter_degree_interpolator(cls, rel_path):
        vals = _load_lzma_d2_grid(rel_path)
        lat_1d = np.linspace(90.0, -90.0, 721)
        lon_1d = np.linspace(-180.0, 180.0, 1441)
        lon_grid, lat_grid = np.meshgrid(lon_1d, lat_1d)
        return bilinear_2D_interpolator(lat_grid, lon_grid, vals)

    @classmethod
    def _logk(cls, lat, lon):
        if _ITU530_18._logk_interp is None:
            _ITU530_18._logk_interp = cls._build_quarter_degree_interpolator("530/v18_logk.npz")
        lon_180 = np.where(lon > 180.0, lon - 360.0, lon)
        return _ITU530_18._logk_interp(np.array([lat.ravel(), lon_180.ravel()]).T).reshape(lat.shape)

    @classmethod
    def geoclimatic_factor(cls, lat, lon):
        """Geoclimatic factor K (%) for the average worst month (§2.3.1 Step 1)."""
        return 10.0 ** cls._logk(lat, lon)

    @classmethod
    def refractivity_increase_75m(cls, lat, lon):
        """Refractivity increase dN75 (N-units) in lowest 75 m (§2.3.1 Step 3)."""
        if _ITU530_18._dn75_interp is None:
            _ITU530_18._dn75_interp = cls._build_quarter_degree_interpolator("530/v18_dn75.npz")
        lon_180 = np.where(lon > 180.0, lon - 360.0, lon)
        return _ITU530_18._dn75_interp(np.array([lat.ravel(), lon_180.ravel()]).T).reshape(lat.shape)

    @classmethod
    def fresnel_ellipse_radius(cls, d1, d2, f):
        return _ITU530_17_.fresnel_ellipse_radius(d1, d2, f)

    @classmethod
    def diffraction_loss(cls, d1, d2, h, f):
        return _ITU530_17_.diffraction_loss(d1, d2, h, f)

    @classmethod
    def multipath_loss_for_A(cls, lat, lon, h_e, h_r, d, f, A, h_t=0):
        """Deep-fading exceedance percentage pw (%) per ITU-R P.530-18/19 §2.3.1 Eqs. (5)-(9)."""
        # Step 1: Geoclimatic factor K from integral LogK.csv
        K = cls.geoclimatic_factor(lat, lon)

        # Step 2: Path inclination |e_p| (Eq. 5) and mean path terrain clearance h_c (Eq. 6)
        with np.errstate(divide="ignore", invalid="ignore"):
            e_p = np.where(d > 0, np.abs(h_r - h_e) / d, 0.0)
        h_c = 0.5 * (h_r + h_e) - (d**2) / 102.0 - h_t

        # Step 3: Subrefractive parameter v_sr (Eqs. 8-9) and pw (Eq. 7)
        h_L = np.minimum(h_e, h_r)
        dN75 = np.maximum(cls.refractivity_increase_75m(lat, lon), 0.0)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            vsr_limit = dN75 * (d**1.5) * (f**0.5) / 24730.0
            vsr_exp = np.where(d > 0, ((dN75 / 50.0) ** 1.8) * np.exp(-h_c / (2.5 * np.sqrt(np.maximum(d, 1e-12)))), 0.0)
            vsr = np.minimum(vsr_exp, vsr_limit)
            exponent = -0.376 * np.tanh((h_c - 147.0) / 125.0) - 0.334 * (e_p**0.39) - 0.00027 * h_L + 17.85 * vsr - A / 10.0
            log10_p_w = np.log10(K) + 3.51 * np.log10(d) + 0.447 * np.log10(f**2 + 13.0) + exponent
            p_W = np.where((d > 0) & (K > 0), 10.0 ** np.minimum(log10_p_w, 300.0), 0.0)
        return p_W

    @classmethod
    def multipath_loss(cls, lat, lon, h_e, h_r, d, f, A, h_t=0):
        """All-percentage fading distribution pw (%) per ITU-R P.530-18/19 §2.3.2 Eqs. (11)-(18)."""
        p0 = cls.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, 0.0, h_t=h_t)
        with np.errstate(divide="ignore", invalid="ignore"):
            At = 25.0 + 1.2 * np.log10(p0)

        def step_3b(p_0, At_val, A_val):
            with np.errstate(divide="ignore", invalid="ignore"):
                p_t = np.minimum(p_0 * 10.0 ** (-At_val / 10.0), 99.9999)
                qa_p = -20.0 * np.log10(-np.log1p(-p_t / 100.0)) / At_val
                q_t = (qa_p - 2.0) / ((1.0 + 0.3 * 10.0 ** (-At_val / 20.0)) * 10.0 ** (-0.016 * At_val)) - 4.3 * (
                    10.0 ** (-At_val / 20.0) + At_val / 800.0
                )
                q_a = 2.0 + (1.0 + 0.3 * 10.0 ** (-A_val / 20.0)) * (10.0 ** (-0.016 * A_val)) * (
                    q_t + 4.3 * (10.0 ** (-A_val / 20.0) + A_val / 800.0)
                )
                return -100.0 * np.expm1(-(10.0 ** (-q_a * A_val / 20.0)))

        p_W = np.where(
            p0 <= 0,
            0.0,
            np.where(
                np.isposinf(p0),
                100.0,
                np.where(A >= At, p0 * 10.0 ** (-A / 10.0), step_3b(p0, At, A)),
            ),
        )
        return np.clip(p_W, 0.0, 100.0)

    @classmethod
    def multipath_enhancement(cls, lat, lon, h_e, h_r, d, f, E, h_t=0):
        """Percentage of time pw (%) enhancement E (dB) is not exceeded (§2.3.3 Eqs. 19-23)."""
        p0 = cls.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, 0.0, h_t=h_t)
        with np.errstate(divide="ignore", invalid="ignore"):
            # A_0.01: fade depth exceeded for p_w = 0.01% from Eq. (7): 0.01 = p0 * 10^(-A_0.01/10)
            A001 = np.where(p0 > 0, 10.0 * np.log10(p0 / 0.01), 0.0)

            # Eq. (19) for E > 10 dB
            pw_gt10 = 100.0 - 10.0 ** ((-1.7 + 0.2 * A001 - E) / 3.5)

            # Steps 1-5 (Eqs. 20-23) for 0 <= E <= 10 dB
            E_p = 10.0
            pw_p = 100.0 - 10.0 ** ((-1.7 + 0.2 * A001 - E_p) / 3.5)
            # Clamp ratio strictly inside (0, 1) for numerical safety
            frac = np.clip((100.0 - pw_p) / 58.21, 1e-12, 1.0 - 1e-12)
            qe_p = -20.0 / E_p * np.log10(-np.log1p(-frac))
            qs = 2.05 * qe_p - 20.3
            qe = 8.0 + (1.0 + 0.3 * 10.0 ** (-E / 20.0)) * (10.0 ** (-0.7 * E / 20.0)) * (
                qs + 12.0 * (10.0 ** (-E / 20.0) + E / 800.0)
            )
            pw_le10 = 100.0 - 58.21 * (-np.expm1(-(10.0 ** (-qe * E / 20.0))))

        pw = np.where(p0 <= 0, 100.0, np.where(E > 10.0, pw_gt10, pw_le10))
        return np.clip(pw, 0.0, 100.0)

    @classmethod
    def _rain_attenuation_001(cls, lat, lon, d, f, el, tau=45, R001=None):
        """Compute A_0.01 (dB) per ITU-R P.530-18 §2.4.1 Steps 1-4."""
        return _ITU530_17_._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)

    @staticmethod
    def _rain_C_params(f):
        """Compute C0, C1, C2, C3 per ITU-R P.530-18/19 Eqs. (35a)-(36)."""
        f_safe = np.maximum(f, 10.0)
        C0 = np.where(f >= 10.0, 0.12 + 0.4 * np.log10((f_safe / 10.0) ** 0.8), 0.12)
        C1 = (0.07**C0) * (0.12 ** (1.0 - C0))
        C2 = 0.855 * C0 + 0.546 * (1.0 - C0)
        C3 = 0.139 * C0 + 0.043 * (1.0 - C0)
        return C1, C2, C3

    @classmethod
    def rain_attenuation(cls, lat, lon, d, f, el, p, tau=45, R001=None):
        """Long-term rain attenuation Ap (dB) per ITU-R P.530-18/19 §2.4.1 Eqs. (32)-(36)."""
        A001 = cls._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)
        C1, C2, C3 = cls._rain_C_params(f)
        with np.errstate(divide="ignore", invalid="ignore"):
            Ap = A001 * C1 * p ** (-(C2 + C3 * np.log10(p)))
        Ap = np.where(p == 0, np.where(A001 > 0, np.inf, 0.0), Ap)
        # Step 4 gives A_0.01 directly; Step 5 Eq. (34) applies for p other than 0.01%
        return np.where(np.isclose(p, 0.01, rtol=0.0, atol=1e-12), A001, Ap)

    @classmethod
    def inverse_rain_attenuation(cls, lat, lon, d, f, el, Ap, tau=45, R001=None):
        """Closed-form inversion of Eq. (34) for ITU-R P.530-18/19."""
        A001 = cls._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)
        C1, C2, C3 = cls._rain_C_params(f)
        with np.errstate(divide="ignore", invalid="ignore"):
            log_ratio = np.log10(Ap / (A001 * C1))
            disc = C2**2 - 4.0 * C3 * log_ratio
            x = (-C2 + np.sqrt(np.maximum(disc, 0.0))) / (2.0 * C3)
            p_val = np.clip(10.0**x, 0.0, 100.0)
            p_val = np.where((A001 > 0) & np.isclose(Ap, A001, rtol=1e-12, atol=0.0), 0.01, p_val)
            p_val = np.where((A001 <= 0) | (disc < 0), 0.0, p_val)
            p_val = np.where(Ap <= 0, 100.0, p_val)
        return p_val

    @classmethod
    def rain_event_count(cls, lat, lon, d, f, el, A, tau=45, R001=None):
        p_A = cls.inverse_rain_attenuation(lat, lon, d, f, el, Ap=A, tau=tau, R001=R001)
        return 1.0 + 1313.0 * (p_A**0.945)

    @classmethod
    def XPD_outage_clear_air(cls, lat, lon, h_e, h_r, d, f, XPD_g, C0_I, XPIF=0, h_t=0):
        XPD_0 = np.where(XPD_g <= 35, XPD_g + 5, 40)
        P0 = cls.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, 0, h_t=h_t) / 100.0
        eta = 1.0 - np.exp(-0.2 * (P0**0.75))
        kXP = 0.7
        P_XP = kXP * eta * 10.0 ** (-(XPD_0 - C0_I + XPIF) / 10.0)
        return np.clip(P_XP, 0.0, 1.0)

    @classmethod
    def XPD_outage_precipitation(cls, lat, lon, d, f, el, C0_I, tau=45, U0=15, XPIF=0, R001=None):
        A001 = cls._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)
        U = U0 + 30.0 * np.log10(f)
        V = np.where(f <= 20.0, 12.8 * (f**0.19), 22.6)
        Ap = 10.0 ** ((U - C0_I + XPIF) / V)
        with np.errstate(divide="ignore", invalid="ignore"):
            m = np.minimum(23.26 * np.log10(Ap / (0.12 * A001)), 40.0)
            n = (-12.7 + np.sqrt(161.23 - 4.0 * m)) / 2.0
            P_XPR = np.where(A001 <= 0, 0.0, 10.0 ** (n - 2.0))
        return np.clip(P_XPR, 0.0, 1.0)


class _ITU530_19(_ITU530_18):
    """Implementation of Recommendation ITU-R P.530-19 (2025-09)."""

    def __init__(self):
        self.__version__ = 19
        self.year = 2025
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.530-19-202509-I/en"

    @classmethod
    def _rain_attenuation_001(cls, lat, lon, d, f, el, tau=45, R001=None):
        """Compute A_0.01 (dB) per ITU-R P.530-19 §2.4.1 Steps 1-4.

        In Eq. (32), ``f`` is clamped to ``>= 6 GHz``, ``d`` to ``<= 30 km``,
        and ``R001`` to ``>= 3 mm/hr`` while the unclamped values are still used
        for specific attenuation ``gamma_R`` and ``d_eff = r * d``.
        """
        R001_val = rainfall_rate(lat, lon, 0.01).value if R001 is None else R001 + np.zeros_like(lat, dtype=float)
        gammar = rain_specific_attenuation(R001_val, f, el, tau).value
        _, alpha = rain_specific_attenuation_coefficients(f, el, tau)

        f_32 = np.maximum(f, 6.0)
        d_32 = np.minimum(d, 30.0)
        R_32 = np.maximum(R001_val, 3.0)
        denom = 0.477 * (d_32**0.633) * (R_32 ** (0.073 * alpha)) * (f_32**0.123) - 10.579 * (1.0 - np.exp(-0.024 * d_32))
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.where(d > 0, 1.0 / denom, 0.0)
        return gammar * r * d


class _ITU530_17_:
    _s_a: Any = {}

    def __init__(self):
        self.__version__ = 17
        self.year = 2017
        self.month = 12
        self.link = "https://www.itu.int/rec/R-REC-P.530-17-201712-S/en"

    @classmethod
    def s_a(cls, lat, lon):
        """
        Standard deviation of terrain heights.

        Computes the Standard deviation of terrain heights (m) within a
        110 km × 110 km area with a 30 s resolution (e.g. the Globe "gtopo30"
        data).

        The value for the mid-path may be obtained from an area roughness
        with 0.5 × 0.5 degree resolution of geographical coordinates
        using bi-linear interpolation.
        """
        if not _ITU530_17_._s_a:
            _ITU530_17_._s_a = load_data_interpolator(
                "530/v16_lat.npz", "530/v16_lon.npz", "530/v16_gtopo_30.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return _ITU530_17_._s_a(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    ###########################################################################
    #                               Section 2.2                               #
    ###########################################################################
    @classmethod
    def fresnel_ellipse_radius(cls, d1, d2, f):
        """
        Compute the Fresnel ellipse radius at a given frequency.

        Implementation of 'fresnel_ellipse_radius' method for Recommendation
        ITU-R P.530-17. See documentation for function
        'itu530.fresnel_ellipse_radius'.
        """
        return 17.3 * np.sqrt(d1 * d2 / (f * (d1 + d2)))

    @classmethod
    def diffraction_loss(cls, d1, d2, h, f):
        """
        Compute the diffraction losses at a given frequency.

        Implementation of 'diffraction_loss' method for Recommendation
        ITU-R P.530-17. See documentation for function
        'itu530.diffraction_loss'.
        """
        F1 = cls.fresnel_ellipse_radius(d1, d2, f)  # Eq. 2 [m]
        Ad = -20 * h / F1 + 10  # Eq. 3 [dB]
        return Ad

    ###########################################################################
    #                               Section 2.3                               #
    ###########################################################################
    @classmethod
    def geoclimatic_factor(cls, lat, lon):
        """Geoclimatic factor K per ITU-R P.530-17 Eq. (4)."""
        s_a = np.maximum(cls.s_a(lat, lon), 1.0)
        dN1 = DN65(lat, lon, 1).value
        return 10 ** (-4.4 - 0.0027 * dN1) * (10 + s_a) ** (-0.46)

    @classmethod
    def refractivity_increase_75m(cls, lat, lon):
        raise NotImplementedError("Refractivity increase dN75 is only defined in ITU-R P.530-18 and later.")

    @classmethod
    def multipath_loss_for_A(cls, lat, lon, h_e, h_r, d, f, A, h_t=0):
        """
        Computes the percentage of time that a fade depth A is exceeded
        due to multi-path losses.

        Implementation of 'multipath_loss_for_A' method for Recommendation
        ITU-R P.530-17. See documentation for function
        'itu530.multipath_loss_for_A'.
        """
        # Step 1: Estimate the geoclimatic factor K
        K = cls.geoclimatic_factor(lat, lon)

        # Step 2: Calculate the magnitude of the path inclination
        # Eq. 6 [mrad]
        with np.errstate(divide="ignore", invalid="ignore"):
            e_p = np.where(d > 0, np.abs(h_r - h_e) / d, 0.0)

        # Step 3: For detailed link design applications calculate the
        # percentage of time (p_W) that fade depth A (dB) is exceeded in the
        # average worst month
        h_L = np.minimum(h_e, h_r)
        p_W = np.where(
            d > 0,
            K * d**3.4 * (1 + e_p) ** -1.03 * f**0.8 * 10 ** (-0.00076 * h_L - A / 10),
            0.0,
        )
        # Eq. 7 [%]
        return p_W

    @classmethod
    def multipath_loss(cls, lat, lon, h_e, h_r, d, f, A, h_t=0):
        """
        Estimate the percentage of time that any fade depth A is exceeded
        in the average worst month.

        Implementation of 'multipath_loss' method for Recommendation
        ITU-R P.530-17. See documentation for function
        'itu530.multipath_loss'.
        """
        # Step 1: Using the method multipath_loss_for_A calculate the
        # multi-path occurrence factor, p0
        p0 = cls.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, 0)  # Eq. 10 [%]

        # Step 2: Calculate the value of fade depth, At, at which the
        # transition occurs between the deep-fading distribution and the
        # shallow-fading distribution
        with np.errstate(divide="ignore", invalid="ignore"):
            At = 25 + 1.2 * np.log10(p0)  # Eq. 12 [dB]

        # Step 3: Calculate the percentage of time that A is exceeded in the
        # average worst month:
        def step_3b(p_0, At, A):
            with np.errstate(divide="ignore", invalid="ignore"):
                p_t = np.minimum(p_0 * 10 ** (-At / 10), 99.9999)
                qa_p = -20 * np.log10(-np.log1p(-p_t / 100.0)) / At
                q_t = (qa_p - 2) / ((1 + 0.3 * 10 ** (-At / 20)) * 10 ** (-0.016 * At)) - 4.3 * (10 ** (-At / 20) + At / 800)
                q_a = 2 + (1 + 0.3 * 10 ** (-A / 20)) * (10 ** (-0.016 * A)) * (q_t + 4.3 * (10 ** (-A / 20) + A / 800))
                p_W = -100.0 * np.expm1(-(10 ** (-q_a * A / 20)))
            return p_W

        p_W = np.where(
            p0 <= 0,
            0.0,
            np.where(A >= At, p0 * 10 ** (-A / 10), step_3b(p0, At, A)),
        )
        p_W = np.clip(p_W, 0.0, 100.0)
        # Eq. 13 and Eq. 18 [%]
        return p_W

    ###########################################################################
    #                               Section 2.4                               #
    ###########################################################################
    @classmethod
    def _rain_attenuation_001(cls, lat, lon, d, f, el, tau=45, R001=None):
        """Compute A_0.01 (dB) per ITU-R P.530-17 Section 2.4.1 Steps 1-4."""
        R001 = rainfall_rate(lat, lon, 0.01).value if R001 is None else R001 + np.zeros_like(lat, dtype=float)

        gammar = rain_specific_attenuation(R001, f, el, tau).value
        _, alpha = rain_specific_attenuation_coefficients(f, el, tau)

        # Step 3 (Eq. 32): if denominator < 0.4, use r = 2.5
        denom = 0.477 * d**0.633 * R001 ** (0.073 * alpha) * f**0.123 - 10.579 * (1 - np.exp(-0.024 * d))
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.where(denom < 0.4, 2.5, 1.0 / denom)
        deff = r * d

        # Step 4 (Eq. 33)
        return gammar * deff

    @classmethod
    def rain_attenuation(cls, lat, lon, d, f, el, p, tau=45, R001=None):
        """
        Estimate long-term statistics of rain attenuation.

        Implementation of 'rain_attenuation' method for Recommendation
        ITU-R P.530-17. See documentation for function
        'itu530.rain_attenuation'.
        """
        A001 = cls._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)

        # Step 5: Attenuation exceeded for other percentages of time p (Eq. 36)
        f_safe = np.maximum(f, 10.0)
        C0 = np.where(f >= 10, 0.12 + 0.4 * np.log10((f_safe / 10.0) ** 0.8), 0.12)
        C1 = (0.07**C0) * (0.12 ** (1 - C0))
        C2 = 0.855 * C0 + 0.546 * (1 - C0)
        C3 = 0.139 * C0 + 0.043 * (1 - C0)
        with np.errstate(divide="ignore", invalid="ignore"):
            Ap = A001 * C1 * p ** (-(C2 + C3 * np.log10(p)))  # Eq. 34 [dB]
        Ap = np.where(p == 0, np.where(A001 > 0, np.inf, 0.0), Ap)
        return np.where(np.isclose(p, 0.01, rtol=0.0, atol=1e-12), A001, Ap)

    @classmethod
    def inverse_rain_attenuation(cls, lat, lon, d, f, el, Ap, tau=45, R001=None):
        """
        Estimate the percentage of time a given attenuation is exceeded due to
        rain events using the closed-form inversion of Eq. (34).

        Implementation of 'inverse_rain_attenuation' method for
        Recommendation ITU-R P.530-17. See documentation for function
        'itu530.inverse_rain_attenuation'.
        """
        A001 = cls._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)

        f_safe = np.maximum(f, 10.0)
        C0 = np.where(f >= 10, 0.12 + 0.4 * np.log10((f_safe / 10.0) ** 0.8), 0.12)
        C1 = (0.07**C0) * (0.12 ** (1 - C0))
        C2 = 0.855 * C0 + 0.546 * (1 - C0)
        C3 = 0.139 * C0 + 0.043 * (1 - C0)

        # Eq. (34): C3 * x^2 + C2 * x + log10(Ap / (A001 * C1)) = 0, x = log10(p)
        # Physical decreasing branch corresponds to the positive root
        with np.errstate(divide="ignore", invalid="ignore"):
            log_ratio = np.log10(Ap / (A001 * C1))
            disc = C2**2 - 4.0 * C3 * log_ratio
            x = (-C2 + np.sqrt(np.maximum(disc, 0.0))) / (2.0 * C3)
            p_val = np.clip(10.0**x, 0.0, 100.0)
            p_val = np.where((A001 > 0) & np.isclose(Ap, A001, rtol=1e-12, atol=0.0), 0.01, p_val)
            p_val = np.where((A001 <= 0) | (disc < 0), 0.0, p_val)
            p_val = np.where(Ap <= 0, 100.0, p_val)

        return p_val

    @classmethod
    def rain_event_count(cls, lat, lon, d, f, el, A, tau=45, R001=None):
        """
        Estimate the number of fade events exceeding attenuation 'A'
        for 10 seconds or longer.

        Implementation of 'rain_event_count' method for Recommendation
        ITU-R P.530-17. See documentation for function
        'itu530.rain_event_count'.
        """
        # Compute the percentage of time that the rain attenuation A(dB)
        # is exceeded in the average year.
        p_A = cls.inverse_rain_attenuation(lat, lon, d, f, el, Ap=A, tau=tau, R001=R001)

        # The number of fade events exceeding attenuation A for 10 s or longer
        N10s = 1 + 1313 * p_A**0.945  # Eq. 78 [-]

        return N10s

    ###########################################################################
    #                                Section 4                                #
    ###########################################################################
    @classmethod
    def multipath_enhancement(cls, lat, lon, h_e, h_r, d, f, E, h_t=0):
        return _ITU530_18.multipath_enhancement.__func__(cls, lat, lon, h_e, h_r, d, f, E, h_t=h_t)

    @classmethod
    def XPD_outage_clear_air(cls, lat, lon, h_e, h_r, d, f, XPD_g, C0_I, XPIF=0, h_t=0):
        """
        Estimate the probability of outage due to cross-polar discrimination
        reduction due to clear-air effects, assuming that a target C0_I is
        required.

        Implementation of 'XPD_outage_clear_air' method for Recommendation
        ITU-R P.530-17. See documentation for function
        'itu530.XPD_outage_clear_air'.
        """
        # Step 1
        XPD_0 = np.where(XPD_g <= 35, XPD_g + 5, 40)  # Eq. 101

        # Step 2: Evaluate the multi-path activity parameter
        # P0 = p_w(0) / 100 is a probability in [0, 1] per Section 4.1 Step 2
        P0 = cls.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, 0) / 100.0
        eta = 1 - np.exp(-0.2 * P0**0.75)  # Eq. 102

        # Steps 3-5: Substituting Q = -10*log10(kXP * eta / P0) into Eq. (106)
        # cancels P0 algebraically and avoids 0/0 when P0 == 0 (e.g., d == 0).
        kXP = 0.7  # Eq. 104
        P_XP = kXP * eta * 10 ** (-(XPD_0 - C0_I + XPIF) / 10)  # Eq. 106 [-]
        return np.clip(P_XP, 0.0, 1.0)

    @classmethod
    def XPD_outage_precipitation(cls, lat, lon, d, f, el, C0_I, tau=45, U0=15, XPIF=0, R001=None):
        """
        Estimate the probability of outage due to cross-polar discrimination
        reduction due to precipitation effects, assuming that a target C0_I is
        required.

        Implementation of 'XPD_outage_precipitation' method for Recommendation
        ITU-R P.530-17. See documentation for function
        'itu530.XPD_outage_precipitation'.
        """
        # Step 1: Determine the path attenuation, A0.01 (dB), exceeded
        # for 0.01% of the time (Eq. 33)
        A001 = cls._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)

        # Step 2: Determine the equivalent path attenuation, Ap
        U = U0 + 30 * np.log10(f)
        V = np.where(f <= 20, 12.8 * f**0.19, 22.6)
        Ap = 10 ** ((U - C0_I + XPIF) / V)  # Eq. 112

        # Step 3-4: Determine parameters m, n and outage probability
        with np.errstate(divide="ignore", invalid="ignore"):
            m = np.minimum(23.26 * np.log10(Ap / (0.12 * A001)), 40.0)  # Eq. 113
            n = (-12.7 + np.sqrt(161.23 - 4 * m)) / 2  # Eq. 114
            P_XPR = np.where(A001 <= 0, 0.0, 10 ** (n - 2))  # Eq. 115 [-]
        return np.clip(P_XPR, 0.0, 1.0)


class _ITU530_16:
    def __init__(self):
        self.__version__ = 16
        self.year = 2015
        self.month = 7
        self.link = "https://www.itu.int/rec/R-REC-P.530-16-201507-S/en"

        self._s_a = {}

    @staticmethod
    def s_a(*args, **kwargs):
        return _ITU530_17_.s_a(*args, **kwargs)

    ###########################################################################
    #                               Section 2.2                               #
    ###########################################################################
    @staticmethod
    def fresnel_ellipse_radius(*args, **kwargs):
        return _ITU530_17_.fresnel_ellipse_radius(*args, **kwargs)

    @staticmethod
    def diffraction_loss(*args, **kwargs):
        return _ITU530_17_.diffraction_loss(*args, **kwargs)

    ###########################################################################
    #                               Section 2.3                               #
    ###########################################################################
    @staticmethod
    def geoclimatic_factor(*args, **kwargs):
        return _ITU530_17_.geoclimatic_factor(*args, **kwargs)

    @staticmethod
    def refractivity_increase_75m(*args, **kwargs):
        return _ITU530_17_.refractivity_increase_75m(*args, **kwargs)

    @staticmethod
    def multipath_loss_for_A(*args, **kwargs):
        return _ITU530_17_.multipath_loss_for_A(*args, **kwargs)

    @staticmethod
    def multipath_loss(*args, **kwargs):
        return _ITU530_17_.multipath_loss(*args, **kwargs)

    @staticmethod
    def multipath_enhancement(*args, **kwargs):
        return _ITU530_17_.multipath_enhancement(*args, **kwargs)

    ###########################################################################
    #                               Section 2.4                               #
    ###########################################################################
    @staticmethod
    def rain_attenuation(*args, **kwargs):
        return _ITU530_17_.rain_attenuation(*args, **kwargs)

    @staticmethod
    def inverse_rain_attenuation(*args, **kwargs):
        return _ITU530_17_.inverse_rain_attenuation(*args, **kwargs)

    @staticmethod
    def rain_event_count(*args, **kwargs):
        return _ITU530_17_.rain_event_count(*args, **kwargs)

    ###########################################################################
    #                                Section 4                                #
    ###########################################################################
    @staticmethod
    def XPD_outage_clear_air(*args, **kwargs):
        return _ITU530_17_.XPD_outage_clear_air(*args, **kwargs)

    @staticmethod
    def XPD_outage_precipitation(*args, **kwargs):
        return _ITU530_17_.XPD_outage_precipitation(*args, **kwargs)


class _ITU530_15(_ITU530_17_):
    """Implementation of Recommendation ITU-R P.530-15 (2013-09)."""

    def __init__(self):
        self.__version__ = 15
        self.year = 2013
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.530-15-201309-S/en"

    @classmethod
    def rain_attenuation(cls, lat, lon, d, f, el, p, tau=45, R001=None):
        """Long-term rain attenuation Ap (dB) per ITU-R P.530-14/15 §2.4.1 Eqs. (32)-(36)."""
        A001 = cls._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)
        C1, C2, C3 = _ITU530_18._rain_C_params(f)
        with np.errstate(divide="ignore", invalid="ignore"):
            Ap = A001 * C1 * p ** (-(C2 + C3 * np.log10(p)))
        Ap = np.where(p == 0, np.where(A001 > 0, np.inf, 0.0), Ap)
        # Step 4 gives A_0.01 directly; Step 5 Eq. (34) applies for p other than 0.01%
        return np.where(np.isclose(p, 0.01, rtol=0.0, atol=1e-12), A001, Ap)

    @classmethod
    def inverse_rain_attenuation(cls, lat, lon, d, f, el, Ap, tau=45, R001=None):
        """Closed-form inversion of Eq. (34) for ITU-R P.530-14/15."""
        A001 = cls._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)
        C1, C2, C3 = _ITU530_18._rain_C_params(f)
        with np.errstate(divide="ignore", invalid="ignore"):
            log_ratio = np.log10(Ap / (A001 * C1))
            disc = C2**2 - 4.0 * C3 * log_ratio
            x = (-C2 + np.sqrt(np.maximum(disc, 0.0))) / (2.0 * C3)
            p_val = np.clip(10.0**x, 0.0, 100.0)
            p_val = np.where((A001 > 0) & np.isclose(Ap, A001, rtol=1e-12, atol=0.0), 0.01, p_val)
            p_val = np.where((A001 <= 0) | (disc < 0), 0.0, p_val)
            p_val = np.where(Ap <= 0, 100.0, p_val)
        return p_val


class _ITU530_14(_ITU530_15):
    """Implementation of Recommendation ITU-R P.530-14 (2012-02)."""

    def __init__(self):
        self.__version__ = 14
        self.year = 2012
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.530-14-201202-S/en"


class _ITU530_13(_ITU530_14):
    """Implementation of Recommendation ITU-R P.530-13 (2009-10)."""

    def __init__(self):
        self.__version__ = 13
        self.year = 2009
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.530-13-200910-S/en"

    @classmethod
    def _rain_attenuation_001(cls, lat, lon, d, f, el, tau=45, R001=None):
        """Compute A_0.01 (dB) per ITU-R P.530-5..13 §2.4.1 Steps 1-4 (d0 distance factor)."""
        R001_val = rainfall_rate(lat, lon, 0.01).value if R001 is None else R001 + np.zeros_like(lat, dtype=float)
        gammar = rain_specific_attenuation(R001_val, f, el, tau).value
        d0 = 35.0 * np.exp(-0.015 * np.minimum(R001_val, 100.0))
        r = 1.0 / (1.0 + d / d0)
        return gammar * r * d

    @classmethod
    def _rain_scaling_params(cls, lat):
        """Return (C1, C2, C3) rain time-percentage scaling parameters per P.530-8..13 Steps 5-6."""
        low_lat = np.abs(lat) < 30.0
        C1 = np.where(low_lat, 0.07, 0.12)
        C2 = np.where(low_lat, 0.855, 0.546)
        C3 = np.where(low_lat, 0.139, 0.043)
        return C1, C2, C3

    @classmethod
    def rain_attenuation(cls, lat, lon, d, f, el, p, tau=45, R001=None):
        """Long-term rain attenuation Ap (dB) per ITU-R P.530-5..13 §2.4.1."""
        A001 = cls._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)
        C1, C2, C3 = cls._rain_scaling_params(lat)
        with np.errstate(divide="ignore", invalid="ignore"):
            Ap = A001 * C1 * p ** (-(C2 + C3 * np.log10(p)))
        Ap = np.where(p == 0, np.where(A001 > 0, np.inf, 0.0), Ap)
        return np.where(np.isclose(p, 0.01, rtol=0.0, atol=1e-12), A001, Ap)

    @classmethod
    def inverse_rain_attenuation(cls, lat, lon, d, f, el, Ap, tau=45, R001=None):
        """Closed-form inversion of §2.4.1 rain attenuation scaling for ITU-R P.530-5..13."""
        A001 = cls._rain_attenuation_001(lat, lon, d, f, el, tau=tau, R001=R001)
        C1, C2, C3 = cls._rain_scaling_params(lat)
        with np.errstate(divide="ignore", invalid="ignore"):
            log_ratio = np.log10(Ap / (A001 * C1))
            disc = C2**2 - 4.0 * C3 * log_ratio
            x = (-C2 + np.sqrt(np.maximum(disc, 0.0))) / (2.0 * C3)
            p_val = np.clip(10.0**x, 0.0, 100.0)
            p_val = np.where((A001 > 0) & np.isclose(Ap, A001, rtol=1e-12, atol=0.0), 0.01, p_val)
            p_val = np.where((A001 <= 0) | (disc < 0), 0.0, p_val)
            p_val = np.where(Ap <= 0, 100.0, p_val)
        return p_val

    @classmethod
    def rain_event_count(cls, lat, lon, d, f, el, A, tau=45, R001=None):
        raise NotImplementedError("Rain fade event count N_10s is only defined in ITU-R P.530-14 and later.")


class _ITU530_12(_ITU530_13):
    """Implementation of Recommendation ITU-R P.530-12 (2007-02)."""

    def __init__(self):
        self.__version__ = 12
        self.year = 2007
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.530-12-200702-S/en"

    @classmethod
    def geoclimatic_factor(cls, lat, lon):
        """Geoclimatic factor K per ITU-R P.530-9..12 Eq. (4)."""
        s_a = np.maximum(cls.s_a(lat, lon), 1.0)
        dN1 = DN65(lat, lon, 1).value
        return 10 ** (-3.9 - 0.003 * dN1) * s_a ** (-0.42)

    @classmethod
    def multipath_loss_for_A(cls, lat, lon, h_e, h_r, d, f, A, h_t=0):
        """Deep-fading exceedance percentage pw (%) per ITU-R P.530-9..12 §2.3.1 Eq. (7)."""
        K = cls.geoclimatic_factor(lat, lon)
        with np.errstate(divide="ignore", invalid="ignore"):
            e_p = np.where(d > 0, np.abs(h_r - h_e) / d, 0.0)
        h_L = np.minimum(h_e, h_r)
        return np.where(
            d > 0,
            K * d**3.2 * (1 + e_p) ** -0.97 * 10 ** (0.032 * f - 0.00085 * h_L - A / 10),
            0.0,
        )


class _ITU530_11(_ITU530_12):
    """Implementation of Recommendation ITU-R P.530-11 (2005-03)."""

    def __init__(self):
        self.__version__ = 11
        self.year = 2005
        self.month = 3
        self.link = "https://www.itu.int/rec/R-REC-P.530-11-200503-S/en"


class _ITU530_10(_ITU530_11):
    """Implementation of Recommendation ITU-R P.530-10 (2001-11)."""

    def __init__(self):
        self.__version__ = 10
        self.year = 2001
        self.month = 11
        self.link = "https://www.itu.int/rec/R-REC-P.530-10-200111-S/en"


class _ITU530_9(_ITU530_10):
    """Implementation of Recommendation ITU-R P.530-9 (2001-02)."""

    def __init__(self):
        self.__version__ = 9
        self.year = 2001
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.530-9-200102-S/en"


class _ITU530_8(_ITU530_9):
    """Implementation of Recommendation ITU-R P.530-8 (1999-10)."""

    _PL_BLOCKED_MSG = (
        "Multipath fading and clear-air XPD in ITU-R P.530-5 through P.530-8 require the "
        "discontinued ITU-R P.453 Figs. 7-10 seasonal contour maps (p_L) and terrain/coastal "
        "link classification."
    )

    def __init__(self):
        self.__version__ = 8
        self.year = 1999
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.530-8-199910-S/en"

    @classmethod
    def geoclimatic_factor(cls, lat, lon):
        raise NotImplementedError(cls._PL_BLOCKED_MSG)

    @classmethod
    def multipath_loss_for_A(cls, lat, lon, h_e, h_r, d, f, A, h_t=0):
        raise NotImplementedError(cls._PL_BLOCKED_MSG)

    @classmethod
    def multipath_loss(cls, lat, lon, h_e, h_r, d, f, A, h_t=0):
        raise NotImplementedError(cls._PL_BLOCKED_MSG)

    @classmethod
    def multipath_enhancement(cls, lat, lon, h_e, h_r, d, f, E, h_t=0):
        raise NotImplementedError(cls._PL_BLOCKED_MSG)

    @classmethod
    def XPD_outage_clear_air(cls, lat, lon, h_e, h_r, d, f, XPD_g, C0_I, XPIF=0, h_t=0):
        raise NotImplementedError(cls._PL_BLOCKED_MSG)


class _ITU530_7(_ITU530_8):
    """Implementation of Recommendation ITU-R P.530-7 (1997-08)."""

    def __init__(self):
        self.__version__ = 7
        self.year = 1997
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.530-7-199708-S/en"

    @classmethod
    def _rain_scaling_params(cls, lat):
        """Return single all-latitude (C1, C2, C3) scaling parameters per P.530-5..7 Step 5."""
        return (
            np.full_like(lat, 0.12, dtype=float),
            np.full_like(lat, 0.546, dtype=float),
            np.full_like(lat, 0.043, dtype=float),
        )


class _ITU530_6(_ITU530_7):
    """Implementation of Recommendation ITU-R P.530-6 (1995-10)."""

    def __init__(self):
        self.__version__ = 6
        self.year = 1995
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.530-6-199510-S/en"

    @classmethod
    def XPD_outage_clear_air(cls, lat, lon, h_e, h_r, d, f, XPD_g, C0_I, XPIF=0, h_t=0):
        raise NotImplementedError("Clear-air XPD outage probability is only defined in ITU-R P.530-7 and later.")

    @classmethod
    def XPD_outage_precipitation(cls, lat, lon, d, f, el, C0_I, tau=45, U0=15, XPIF=0, R001=None):
        raise NotImplementedError("Precipitation XPD outage probability is only defined in ITU-R P.530-7 and later.")


class _ITU530_5(_ITU530_6):
    """Implementation of Recommendation ITU-R P.530-5 (1994-08)."""

    def __init__(self):
        self.__version__ = 5
        self.year = 1994
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.530-5-199408-S/en"


__model = __ITU530__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.530 recommendation currently being used.

    This function changes the model used for the ITU-R P.530 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use. Valid values are:

          * 19: Activates Recommendation ITU-R P.530-19 (2025-09) (Current version)
          * 18: Activates Recommendation ITU-R P.530-18 (2021-09) (Superseded)
          * 17: Activates Recommendation ITU-R P.530-17 (2017-12) (Superseded)
          * 16: Activates Recommendation ITU-R P.530-16 (2015-07) (Superseded)
          * 15: Activates Recommendation ITU-R P.530-15 (2013-09) (Superseded)
          * 14: Activates Recommendation ITU-R P.530-14 (2012-02) (Superseded)
          * 13: Activates Recommendation ITU-R P.530-13 (2009-10) (Superseded)
          * 12: Activates Recommendation ITU-R P.530-12 (2007-02) (Superseded)
          * 11: Activates Recommendation ITU-R P.530-11 (2005-03) (Superseded)
          * 10: Activates Recommendation ITU-R P.530-10 (2001-11) (Superseded)
          * 9: Activates Recommendation ITU-R P.530-9 (2001-02) (Superseded)
          * 8: Activates Recommendation ITU-R P.530-8 (1999-10) (Superseded)
          * 7: Activates Recommendation ITU-R P.530-7 (1997-08) (Superseded)
          * 6: Activates Recommendation ITU-R P.530-6 (1995-10) (Superseded)
          * 5: Activates Recommendation ITU-R P.530-5 (1994-08) (Superseded)
    """
    global __model
    __model = __ITU530__(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.530 recommendation currently being used.

    Returns
    -------
    version : int
        The version of the ITU-R P.530 recommendation being used.
    """
    return __model.__version__


def fresnel_ellipse_radius(d1: NumberLike, d2: NumberLike, f: NumberLike) -> u.Quantity:
    """Compute the radius of the first Fresnel ellipsoid.

    Parameters
    ----------
    d1 : number, sequence, or numpy.ndarray
        Distances from the first terminal to the path obstruction [km].
    d2 : number, sequence, or numpy.ndarray
        Distances from the second terminal to the path obstruction [km].
    f : number or Quantity
        Frequency of the link [GHz].

    Returns
    -------
    F1 : Quantity
        Radius of the first Fresnel ellipsoid [m].

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(d1)
    d1 = prepare_quantity(d1, u.km, "Distance to the first terminal")
    d2 = prepare_quantity(d2, u.km, "Distance to the second terminal")
    f = prepare_quantity(f, u.GHz, "Frequency")

    val = __model.fresnel_ellipse_radius(d1, d2, f)
    return prepare_output_array(val, type_output) * u.m


def diffraction_loss(d1: NumberLike, d2: NumberLike, h: NumberLike, f: NumberLike) -> u.Quantity:
    """Estimate the diffraction loss over average terrain.

    Computes the diffraction loss over average terrain. This value is valid
    for losses greater than 15 dB.

    Parameters
    ----------
    d1 : number, sequence, or numpy.ndarray
        Distances from the first terminal to the path obstruction [km].
    d2 : number, sequence, or numpy.ndarray
        Distances from the second terminal to the path obstruction [km].
    h : number, sequence, or numpy.ndarray
        Height difference between the most significant path blockage
        and the path trajectory. ``h`` is negative if the top of the
        obstruction of interest is above the virtual line-of-sight [m].
    f : number or Quantity
        Frequency of the link [GHz].

    Returns
    -------
    A_d : Quantity
        Diffraction loss over average terrain [dB].

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(d1)
    d1 = prepare_quantity(d1, u.km, "Distance to the first terminal")
    d2 = prepare_quantity(d2, u.km, "Distance to the second terminal")
    h = prepare_quantity(h, u.m, "Height difference")
    f = prepare_quantity(f, u.GHz, "Frequency")

    val = __model.diffraction_loss(d1, d2, h, f)
    return prepare_output_array(val, type_output) * u.dB


def geoclimatic_factor(lat: NumberLike, lon: NumberLike) -> u.Quantity:
    """Return the geoclimatic factor ``K`` for the average worst month.

    In ITU-R P.530-18 and P.530-19 (§2.3.1 Step 1), ``K`` is obtained as the
    antilog (base 10) of bilinearly interpolated values from the integral
    ``LogK.csv`` (0.25° x 0.25°) digital map. In ITU-R P.530-13 through
    P.530-17 and P.530-9 through P.530-12, ``K`` is computed from ``dN1``
    (ITU-R P.453) and terrain roughness ``s_a`` (Eq. 4). In ITU-R P.530-5
    through P.530-8, ``NotImplementedError`` is raised because the discontinued
    ITU-R P.453 Figs. 7-10 ``p_L`` contour maps are unavailable.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the path-centre points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the path-centre points (deg).

    Returns
    -------
    K : Quantity
        Geoclimatic factor ``K`` (dimensionless / %).

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lat, lon = np.broadcast_arrays(lat, lon)
    lon = np.mod(lon, 360)

    val = __model.geoclimatic_factor(lat, lon)
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def refractivity_increase_75m(lat: NumberLike, lon: NumberLike) -> u.Quantity:
    """Return the 0.1 % worst-month refractivity increase ``dN75`` over the lowest 75 m.

    Available in ITU-R P.530-18 and P.530-19 (§2.3.1 Step 3) via bilinear
    interpolation of the integral ``dN75.csv`` (0.25° x 0.25°) digital map.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the path-centre points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the path-centre points (deg).

    Returns
    -------
    dN75 : Quantity
        Refractivity increase with height over the lowest 75 m of the
        atmosphere (N-units, dimensionless).

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lat, lon = np.broadcast_arrays(lat, lon)
    lon = np.mod(lon, 360)

    val = __model.refractivity_increase_75m(lat, lon)
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def multipath_loss_for_A(
    lat: NumberLike,
    lon: NumberLike,
    h_e: NumberLike,
    h_r: NumberLike,
    d: NumberLike,
    f: NumberLike,
    A: NumberLike,
    h_t: NumberLike = 0,
) -> u.Quantity:
    """Estimate the single-frequency (or narrow-band) fading distribution.

    Method for predicting the single-frequency (or narrow-band) fading
    distribution at large fade depths in the average worst month in any part
    of the world. Given a fade depth value ``A``, determines the percentage of
    time it will be exceeded in the average worst month.

    This method does not make use of the path profile and can be used for
    initial planning, licensing, or design purposes.

    This method is only valid for small percentages of time.

    Multipath fading and enhancement only need to be calculated for path
    lengths longer than 5 km, and can be set to zero for shorter paths.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    h_e : number or Quantity
        Emitter antenna height (above sea level) [m].
    h_r : number or Quantity
        Receiver antenna height (above sea level) [m].
    d : number, sequence, or numpy.ndarray
        Distances between antennas [km].
    f : number or Quantity
        Frequency of the link [GHz].
    A : number or Quantity
        Fade depth [dB].
    h_t : number or Quantity, optional
        Mean terrain elevation along the path above sea level, excluding
        trees [m]. Used in ITU-R P.530-18 and P.530-19 (Eq. 6). Default is 0 m.

    Returns
    -------
    p_w : Quantity
        Percentage of time that fade depth ``A`` is exceeded in the average
        worst month [%].

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lat, lon = np.broadcast_arrays(lat, lon)
    lon = np.mod(lon, 360)
    h_e = prepare_quantity(h_e, u.m, "Emitter antenna height (above sea level)")
    h_r = prepare_quantity(h_r, u.m, "Receiver antenna height (above sea level)")
    d = prepare_quantity(d, u.km, "Distance between antennas")
    f = prepare_quantity(f, u.GHz, "Frequency")
    A = prepare_quantity(A, u.dB, "Fade depth")
    h_t = prepare_quantity(h_t, u.m, "Mean terrain elevation along the path")

    val = __model.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A, h_t=h_t)
    return prepare_output_array(val, type_output) * u.percent


def multipath_loss(
    lat: NumberLike,
    lon: NumberLike,
    h_e: NumberLike,
    h_r: NumberLike,
    d: NumberLike,
    f: NumberLike,
    A: NumberLike,
    h_t: NumberLike = 0,
) -> u.Quantity:
    """Estimate the percentage of time that any fade depth is exceeded.

    Method for predicting the percentage of time that any fade depth is
    exceeded. This method combines the deep fading distribution given by
    ``multipath_loss_for_A`` and an empirical interpolation procedure for
    shallow fading down to 0 dB.

    This method does not make use of the path profile and can be used for
    initial planning, licensing, or design purposes.

    Multipath fading and enhancement only need to be calculated for path
    lengths longer than 5 km, and can be set to zero for shorter paths.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    h_e : number or Quantity
        Emitter antenna height (above sea level) [m].
    h_r : number or Quantity
        Receiver antenna height (above sea level) [m].
    d : number, sequence, or numpy.ndarray
        Distances between antennas [km].
    f : number or Quantity
        Frequency of the link [GHz].
    A : number or Quantity
        Fade depth [dB].
    h_t : number or Quantity, optional
        Mean terrain elevation along the path above sea level, excluding
        trees [m]. Used in ITU-R P.530-18 and P.530-19 (Eq. 6). Default is 0 m.

    Returns
    -------
    p_w : Quantity
        Percentage of time that fade depth ``A`` is exceeded in the average
        worst month [%].

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lat, lon = np.broadcast_arrays(lat, lon)
    lon = np.mod(lon, 360)
    h_e = prepare_quantity(h_e, u.m, "Emitter antenna height (above sea level)")
    h_r = prepare_quantity(h_r, u.m, "Receiver antenna height (above sea level)")
    d = prepare_quantity(d, u.km, "Distance between antennas")
    f = prepare_quantity(f, u.GHz, "Frequency")
    A = prepare_quantity(A, u.dB, "Fade depth")
    h_t = prepare_quantity(h_t, u.m, "Mean terrain elevation along the path")

    val = __model.multipath_loss(lat, lon, h_e, h_r, d, f, A, h_t=h_t)
    return prepare_output_array(val, type_output) * u.percent


def multipath_enhancement(
    lat: NumberLike,
    lon: NumberLike,
    h_e: NumberLike,
    h_r: NumberLike,
    d: NumberLike,
    f: NumberLike,
    E: NumberLike,
    h_t: NumberLike = 0,
) -> u.Quantity:
    """Estimate the percentage of time that enhancement ``E`` is not exceeded.

    Implements Section 2.3.3 (Eqs. 19-23) of Recommendation ITU-R P.530 for
    predicting signal enhancement in the average worst month. Note that the
    percentage of time for which enhancement ``E`` is *exceeded* is
    ``100 - p_w``.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    h_e : number or Quantity
        Emitter antenna height (above sea level) [m].
    h_r : number or Quantity
        Receiver antenna height (above sea level) [m].
    d : number, sequence, or numpy.ndarray
        Distances between antennas [km].
    f : number or Quantity
        Frequency of the link [GHz].
    E : number or Quantity
        Signal enhancement [dB] (non-negative).
    h_t : number or Quantity, optional
        Mean terrain elevation along the path above sea level, excluding
        trees [m]. Used in ITU-R P.530-18 and P.530-19 (Eq. 6). Default is 0 m.

    Returns
    -------
    p_w : Quantity
        Percentage of time that enhancement ``E`` is not exceeded in the
        average worst month [%].

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lat, lon = np.broadcast_arrays(lat, lon)
    lon = np.mod(lon, 360)
    h_e = prepare_quantity(h_e, u.m, "Emitter antenna height (above sea level)")
    h_r = prepare_quantity(h_r, u.m, "Receiver antenna height (above sea level)")
    d = prepare_quantity(d, u.km, "Distance between antennas")
    f = prepare_quantity(f, u.GHz, "Frequency")
    E = prepare_quantity(E, u.dB, "Signal enhancement")
    h_t = prepare_quantity(h_t, u.m, "Mean terrain elevation along the path")

    val = __model.multipath_enhancement(lat, lon, h_e, h_r, d, f, E, h_t=h_t)
    return prepare_output_array(val, type_output) * u.percent


def rain_attenuation(
    lat: NumberLike,
    lon: NumberLike,
    d: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    tau: NumberLike = 45,
    R001: NumberLike | None = None,
) -> u.Quantity:
    """Estimate long-term statistics of rain attenuation.

    Attenuation occurs as a result of absorption and scattering by hydrometeors
    such as rain, snow, hail, and fog. Although rain attenuation can be ignored
    at frequencies below about 5 GHz, it must be included in design
    calculations at higher frequencies, where its importance increases rapidly.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    d : number, sequence, or numpy.ndarray
        Path length [km].
    f : number or Quantity
        Frequency of the link [GHz].
    el : sequence, number, or Quantity
        Elevation angle (degrees).
    p : number or Quantity
        Percentage of the time the rain attenuation value is exceeded [%].
    tau : number or Quantity, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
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

    Returns
    -------
    A_r : Quantity
        Attenuation exceeded during ``p`` percent of the time [dB].

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lat, lon = np.broadcast_arrays(lat, lon)
    lon = np.mod(lon, 360)
    d = prepare_quantity(d, u.km, "Distance between antennas")
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation Angle")
    p = prepare_quantity(p, u.percent, "Percentage of time")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    R001 = prepare_quantity(R001, u.mm / u.hr, "Rainfall Rate")

    val = __model.rain_attenuation(lat, lon, d, f, el, p, tau, R001)
    return prepare_output_array(val, type_output) * u.dB


def inverse_rain_attenuation(
    lat: NumberLike,
    lon: NumberLike,
    d: NumberLike,
    f: NumberLike,
    el: NumberLike,
    Ap: NumberLike,
    tau: NumberLike = 45,
    R001: NumberLike | None = None,
) -> u.Quantity:
    """Estimate the percentage of time a given attenuation is exceeded.

    Estimates the percentage of time a given attenuation ``Ap`` is exceeded
    due to rain events.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    d : number, sequence, or numpy.ndarray
        Path length [km].
    f : number or Quantity
        Frequency of the link [GHz].
    el : sequence, number, or Quantity
        Elevation angle (degrees).
    Ap : number or Quantity
        Fade depth [dB].
    tau : number or Quantity, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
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

    Returns
    -------
    p : Quantity
        Percentage of time that the attenuation ``Ap`` is exceeded [%].

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lat, lon = np.broadcast_arrays(lat, lon)
    lon = np.mod(lon, 360)
    d = prepare_quantity(d, u.km, "Distance between antennas")
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation Angle")
    Ap = prepare_quantity(Ap, u.dB, "Fade depth")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    R001 = prepare_quantity(R001, u.mm / u.hr, "Rainfall Rate")

    val = __model.inverse_rain_attenuation(lat, lon, d, f, el, Ap, tau, R001)
    return prepare_output_array(val, type_output) * u.percent


def rain_event_count(
    lat: NumberLike,
    lon: NumberLike,
    d: NumberLike,
    f: NumberLike,
    el: NumberLike,
    A: NumberLike,
    tau: NumberLike = 45,
    R001: NumberLike | None = None,
) -> u.Quantity:
    """Estimate the number of fade events exceeding attenuation ``A``.

    Estimates the number of fade events exceeding attenuation ``A``
    for 10 seconds or longer in an average year. Available in Recommendation
    ITU-R P.530-14 and later.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    d : number, sequence, or numpy.ndarray
        Path length [km].
    f : number or Quantity
        Frequency of the link [GHz].
    el : sequence, number, or Quantity
        Elevation angle (degrees).
    A : number or Quantity
        Fade depth [dB].
    tau : number or Quantity, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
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

    Returns
    -------
    N10s : Quantity
        Number of fade events exceeding attenuation ``A`` for 10 seconds or
        longer in an average year (dimensionless).

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lat, lon = np.broadcast_arrays(lat, lon)
    lon = np.mod(lon, 360)
    d = prepare_quantity(d, u.km, "Distance between antennas")
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation Angle")
    A = prepare_quantity(A, u.dB, "Fade depth")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    R001 = prepare_quantity(R001, u.mm / u.hr, "Rainfall Rate")

    val = __model.rain_event_count(lat, lon, d, f, el, A, tau, R001)
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def XPD_outage_clear_air(
    lat: NumberLike,
    lon: NumberLike,
    h_e: NumberLike,
    h_r: NumberLike,
    d: NumberLike,
    f: NumberLike,
    XPD_g: NumberLike,
    C0_I: NumberLike,
    XPIF: NumberLike = 0,
    h_t: NumberLike = 0,
) -> u.Quantity:
    """Estimate the probability of outage due to clear-air XPD reduction.

    Estimates the probability of outage caused by cross-polar discrimination
    reduction under clear-air conditions, assuming that a target ``C0_I`` is
    required. Available in Recommendation ITU-R P.530-9 and later (the
    step-by-step outage procedure was introduced in P.530-7, and P.530-7/8
    require the unavailable P.453 ``p_L`` contour maps).

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    h_e : number or Quantity
        Emitter antenna height (above sea level) [m].
    h_r : number or Quantity
        Receiver antenna height (above sea level) [m].
    d : number, sequence, or numpy.ndarray
        Distances between antennas [km].
    f : number or Quantity
        Frequency of the link [GHz].
    XPD_g : number or Quantity
        Manufacturer's guaranteed minimum XPD at boresight for both the
        transmitting and receiving antennas [dB].
    C0_I : number or Quantity
        Carrier-to-interference ratio for a reference BER [dB].
    XPIF : number or Quantity, optional
        Laboratory-measured cross-polarization improvement factor that gives
        the difference in cross-polar isolation (XPI) at sufficiently large
        carrier-to-noise ratio (typically 35 dB) and at a specific BER for
        systems with and without a cross-polar interference canceller (XPIC).
        A typical value of XPIF is about 20 dB. Default value is 0 dB
        (no XPIC).
    h_t : number or Quantity, optional
        Mean terrain elevation along the path above sea level, excluding
        trees [m]. Used in ITU-R P.530-18 and P.530-19 (Eq. 6). Default is 0 m.

    Returns
    -------
    p_XP : Quantity
        Probability of outage due to clear-air cross-polarization [%].

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lat, lon = np.broadcast_arrays(lat, lon)
    lon = np.mod(lon, 360)
    h_e = prepare_quantity(h_e, u.m, "Emitter antenna height (above sea level)")
    h_r = prepare_quantity(h_r, u.m, "Receiver antenna height (above sea level)")
    d = prepare_quantity(d, u.km, "Distance between antennas")
    f = prepare_quantity(f, u.GHz, "Frequency")
    XPD_g = prepare_quantity(XPD_g, u.dB, "Manufacturers minimum XPD")
    C0_I = prepare_quantity(C0_I, u.dB, "Carrier-to-interference ratio")
    XPIF = prepare_quantity(XPIF, u.dB, "Cross-polarization improvement factor")
    h_t = prepare_quantity(h_t, u.m, "Mean terrain elevation along the path")

    val = __model.XPD_outage_clear_air(lat, lon, h_e, h_r, d, f, XPD_g, C0_I, XPIF, h_t=h_t)
    return prepare_output_array(val * 100.0, type_output) * u.percent


def XPD_outage_precipitation(
    lat: NumberLike,
    lon: NumberLike,
    d: NumberLike,
    f: NumberLike,
    el: NumberLike,
    C0_I: NumberLike,
    tau: NumberLike = 45,
    U0: NumberLike = 15,
    XPIF: NumberLike = 0,
    R001: NumberLike | None = None,
) -> u.Quantity:
    """Estimate the probability of outage due to precipitation XPD reduction.

    Estimates the probability of outage caused by cross-polar discrimination
    reduction under precipitation effects, assuming that a target ``C0_I`` is
    required. Available in Recommendation ITU-R P.530-7 and later.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    d : number, sequence, or numpy.ndarray
        Distances between antennas [km].
    f : number or Quantity
        Frequency of the link [GHz].
    el : sequence, number, or Quantity
        Elevation angle (degrees).
    C0_I : number or Quantity
        Carrier-to-interference ratio for a reference BER [dB].
    tau : number or Quantity, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
    U0 : number or Quantity, optional
        Coefficient for the cumulative distribution of the co-polar attenuation
        (CPA) for rain [dB]. Default is 15 dB.
    XPIF : number or Quantity, optional
        Laboratory-measured cross-polarization improvement factor that gives
        the difference in cross-polar isolation (XPI) at sufficiently large
        carrier-to-noise ratio (typically 35 dB) and at a specific BER for
        systems with and without a cross-polar interference canceller (XPIC).
        A typical value of XPIF is about 20 dB. Default value is 0 dB
        (no XPIC).
    R001 : number or Quantity, optional
        Point rainfall rate for the location for 0.01% of an average year
        (mm/h). If not provided, an estimate is obtained from Recommendation
        ITU-R P.837.

    Returns
    -------
    p_XP : Quantity
        Probability of outage due to precipitation cross-polarization [%].

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    terrestrial line-of-sight systems: https://www.itu.int/rec/R-REC-P.530/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    lon = prepare_input_array(prepare_quantity(lon, u.deg, "Longitude"))
    lat, lon = np.broadcast_arrays(lat, lon)
    lon = np.mod(lon, 360)
    d = prepare_quantity(d, u.km, "Distance between antennas")
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation Angle")
    C0_I = prepare_quantity(C0_I, u.dB, "Carrier-to-interference ratio")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    U0 = prepare_quantity(U0, u.dB, "Coefficient for the CPA")
    XPIF = prepare_quantity(XPIF, u.dB, "Cross-polarization improvement factor")
    R001 = prepare_quantity(R001, u.mm / u.hr, "Rainfall Rate")

    val = __model.XPD_outage_precipitation(lat, lon, d, f, el, C0_I, tau, U0, XPIF, R001=R001)
    return prepare_output_array(val * 100.0, type_output) * u.percent
