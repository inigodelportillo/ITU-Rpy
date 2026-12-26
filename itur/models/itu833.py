from __future__ import annotations

import math
from typing import Any

import numpy as np
from astropy import units as u
from scipy.optimize import brentq
from scipy.special import erf

from itur._typing import NumberLike, ScalarLike, Season
from itur.utils import get_input_type, prepare_output_array, prepare_quantity

# Table 1 of Recommendation ITU-R P.833-10 (St. Petersburg mixed forest, 105.9 - 2117.5 MHz)
WOODLAND_TABLE1_PARAMETERS = {
    105.9: {"polarization": "horizontal", "gamma": 0.04, "A_m": 9.4},
    466.475: {"polarization": "slant", "gamma": 0.12, "A_m": 18.0},
    949.0: {"polarization": "slant", "gamma": 0.17, "A_m": 26.5},
    1852.2: {"polarization": "slant", "gamma": 0.30, "A_m": 29.0},
    2117.5: {"polarization": "slant", "gamma": 0.34, "A_m": 34.1},
}

# Section 2.1 Eq. (2) empirical coefficients: A_m = A1 * f_MHz ** alpha
_AM_ENVIRONMENTS = {
    "rio_de_janeiro": (0.18, 0.752),
    "mulhouse": (1.15, 0.43),
    "st_petersburg": (1.37, 0.42),
}

# Table 2 (Austria pine) and Table 3 (seasonal slant woodland)
_TABLE2_PINE = {"A": 0.25, "B": 0.39, "C": 0.25, "E": 0.0, "G": 0.05}
_TABLE3_SEASONAL = {
    "japan_cedar": {"A": 1.87, "E": 0.01, "G": -0.12},
    "kenya_juniperus": {"A": 1.5, "E": 0.01, "G": -0.12},
}

# Table 4 vegetation structural metadata: (lai_in_leaf, lai_out_of_leaf, leaf_size_m)
_RET_METADATA = {
    "horse_chestnut": (None, None, 0.300),
    "silver_maple": (1.691, None, 0.150),
    "london_plane": (1.930, None, 0.250),
    "common_lime": (1.475, None, 0.100),
    "sycamore_maple": (1.631, 0.483, 0.150),
    "ginkgo": (2.08, None, (0.1, 0.055)),
    "japanese_cherry": (1.45, None, (0.05, 0.08)),
    "trident_maple": (1.95, None, (0.07, 0.085)),
    "korean_pine": (None, None, (0.001, 0.1)),
    "himalayan_cedar": (None, None, (0.001, 0.046)),
    "american_plane": (None, None, (0.22, 0.16)),
    "dawn_redwood": (None, None, (0.035, 0.078)),
}

# Five European species present in ITU-R P.833-5 Tables 1-4 (7 Korean species added in P.833-6)
_RET_SPECIES_V5 = frozenset(
    {
        "horse_chestnut",
        "silver_maple",
        "london_plane",
        "common_lime",
        "sycamore_maple",
    }
)

# Table 1 of ITU-R P.833-3 and P.833-4 (Section 3.2 above 5 GHz): in_leaf -> (a, b, c, k0, Rf, A0)
_DUAL_SLOPE_V3_V4_PARAMS = {
    True: (0.2, 1.27, 0.63, 6.57, 0.0002, 10.0),
    False: (0.16, 2.59, 0.85, 12.6, 2.1, 10.0),
}

# Table 1 of ITU-R P.833-2 (Section 3.2 above 3 GHz): in_leaf -> (a, b, c, k, R0, R_inf)
_DUAL_SLOPE_V2_PARAMS = {
    True: (0.7, 0.81, 0.37, 68.8, 16.7, 8.77),
    False: (0.64, 0.43, 0.97, 114.7, 6.59, 3.89),
}

# Tables 5 to 8 RET fitted parameters: (species, in_leaf) -> {freq_GHz: (alpha, beta_deg, albedo, sigma_tau)}
_RET_TABLES = {
    ("horse_chestnut", True): {
        1.3: (0.90, 21.0, 0.25, 0.772),
        2.0: (0.75, 80.0, 0.55, 0.091),
        11.0: (0.85, 69.0, 0.95, 0.124),
    },
    ("silver_maple", True): {
        1.3: (0.95, 14.0, 0.95, 0.241),
        11.0: (0.90, 58.0, 0.95, 0.321),
        61.5: (0.80, 48.0, 0.80, 0.567),
    },
    ("silver_maple", False): {
        1.3: (0.90, 43.0, 0.25, 0.139),
        2.0: (0.95, 31.0, 0.95, 0.176),
        2.2: (0.95, 25.0, 0.95, 0.377),
    },
    ("london_plane", True): {
        1.3: (0.95, 42.0, 0.95, 0.147),
        2.0: (0.95, 49.0, 0.95, 0.203),
        2.2: (0.50, 13.0, 0.45, 0.244),
        11.0: (0.70, 100.0, 0.95, 0.750),
        37.0: (0.95, 18.0, 0.95, 0.441),
        61.5: (0.25, 2.0, 0.50, 0.498),
    },
    ("london_plane", False): {
        1.3: (0.90, 16.0, 0.95, 0.221),
        11.0: (0.95, 19.0, 0.95, 0.459),
    },
    ("common_lime", True): {
        1.3: (0.90, 76.0, 0.95, 0.22),
        11.0: (0.95, 78.0, 0.75, 0.56),
    },
    ("common_lime", False): {
        1.3: (0.95, 50.0, 0.95, 0.591),
        2.0: (0.95, 60.0, 0.95, 0.692),
        11.0: (0.95, 48.0, 0.95, 0.757),
    },
    ("sycamore_maple", True): {
        61.5: (0.90, 59.0, 0.90, 0.647),
    },
    ("sycamore_maple", False): {
        1.3: (0.95, 70.0, 0.85, 0.360),
        2.0: (0.95, 62.0, 0.95, 0.249),
        11.0: (0.95, 44.0, 0.95, 0.179),
    },
    ("ginkgo", True): {
        1.5: (0.90, 28.65, 0.95, 0.40),
        2.5: (0.90, 36.89, 0.92, 1.10),
        3.5: (0.30, 57.30, 0.10, 0.30),
        4.5: (0.40, 28.65, 0.83, 0.46),
        5.5: (0.40, 28.65, 0.90, 0.48),
        12.5: (0.20, 3.58, 0.97, 0.74),
    },
    ("japanese_cherry", True): {
        1.5: (0.95, 57.30, 0.95, 0.30),
        2.5: (0.93, 57.30, 0.95, 0.49),
        3.5: (0.90, 114.59, 0.95, 0.21),
        4.5: (0.90, 114.59, 0.30, 0.20),
        5.5: (0.95, 229.18, 0.90, 0.24),
        12.5: (0.16, 3.38, 0.90, 0.18),
    },
    ("trident_maple", True): {
        1.5: (0.95, 18.47, 0.96, 0.47),
        2.5: (0.95, 45.34, 0.95, 0.73),
        3.5: (0.95, 13.43, 0.95, 0.73),
        4.5: (0.90, 57.30, 0.95, 0.27),
        5.5: (0.90, 114.59, 0.95, 0.31),
        12.5: (0.25, 4.25, 0.94, 0.47),
    },
    ("korean_pine", True): {
        1.5: (0.70, 70.0, 0.78, 0.215),
        2.5: (0.82, 55.0, 0.92, 0.617),
        3.5: (0.74, 72.0, 0.71, 0.334),
        4.5: (0.72, 71.0, 0.87, 0.545),
        5.5: (0.73, 75.0, 0.75, 0.310),
        12.5: (0.23, 4.37, 0.98, 0.500),
    },
    ("himalayan_cedar", True): {
        1.5: (0.48, 51.5, 0.43, 0.271),
        2.5: (0.74, 77.5, 0.71, 0.402),
        3.5: (0.92, 103.0, 0.87, 0.603),
        4.5: (0.91, 94.0, 0.92, 0.540),
        5.5: (0.96, 100.0, 0.97, 0.502),
        12.5: (0.27, 3.54, 0.98, 0.900),
    },
    ("american_plane", True): {
        1.5: (0.95, 61.0, 0.88, 0.490),
        2.5: (0.74, 23.0, 0.71, 0.486),
        3.5: (0.85, 105.0, 0.84, 0.513),
        4.5: (0.75, 65.0, 0.95, 0.691),
        5.5: (0.70, 77.0, 0.96, 0.558),
        12.5: (0.71, 2.36, 0.25, 0.170),
    },
    ("dawn_redwood", True): {
        1.5: (0.93, 44.0, 0.98, 0.261),
        2.5: (0.82, 71.0, 0.97, 0.350),
        3.5: (0.85, 65.0, 0.93, 0.370),
        4.5: (0.89, 34.0, 0.99, 0.266),
        5.5: (0.82, 77.0, 0.94, 0.200),
        12.5: (0.21, 2.57, 0.99, 0.440),
    },
}

# Table 11: 60.5 GHz Weibull attenuation coefficients (diameter_m, a, b)
_TABLE11_WEIBULL_60GHZ = {
    ("european_nettle", "summer"): (4.5, 27.05, 7.13),
    ("birch", "summer"): (5.5, 27.53, 7.16),
    ("english_oak", "summer"): (12.0, 27.92, 14.91),
    ("southern_magnolia", "summer"): (5.0, 27.34, 7.92),
    ("santa_maria", "summer"): (6.0, 28.37, 6.54),
    ("white_ash", "summer"): (8.0, 24.0, 4.66),
    ("serbian_spruce", "summer"): (5.0, 35.31, 11.8),
    ("european_nettle", "winter"): (4.5, 22.23, 5.9),
    ("birch", "winter"): (5.5, 22.11, 3.41),
    ("english_oak", "winter"): (12.0, 25.77, 5.78),
}

# Table 12: 60.5 GHz Normal scattered angle-of-arrival coefficients (diameter_m, mu_deg, sigma_deg)
_TABLE12_AOA_60GHZ = {
    ("european_nettle", "summer"): (4.5, 0.45, 4.91),
    ("birch", "summer"): (5.5, 0.32, 4.05),
    ("english_oak", "summer"): (12.0, 1.31, 4.37),
    ("southern_magnolia", "summer"): (5.0, 0.45, 3.98),
    ("santa_maria", "summer"): (6.0, -1.18, 4.31),
    ("white_ash", "summer"): (8.0, -1.89, 3.18),
    ("serbian_spruce", "summer"): (5.0, -0.24, 3.7),
    ("european_nettle", "winter"): (4.5, -3.03, 3.49),
    ("birch", "winter"): (5.5, -1.02, 3.91),
    ("english_oak", "winter"): (12.0, -2.61, 4.43),
}

# Table 13: 38 GHz vegetation fade dynamics reference measurements
WIND_FADE_TABLE13 = {
    "dog_rose_bush": {
        "diameter_m": 2.0,
        "no_wind_mean_dB": 8.6,
        "no_wind_std_dB": 2.0,
        "strong_wind_mean_dB": 11.7,
        "strong_wind_std_dB": 4.4,
    },
    "apple_tree": {
        "diameter_m": 2.8,
        "no_wind_mean_dB": 17.4,
        "no_wind_std_dB": 2.8,
        "strong_wind_mean_dB": 17.8,
        "strong_wind_std_dB": 4.2,
    },
    "pine": {
        "diameter_m": 1.5,
        "no_wind_mean_dB": 7.7,
        "no_wind_std_dB": 2.2,
        "strong_wind_mean_dB": 12.1,
        "strong_wind_std_dB": 4.3,
    },
}

# Table 14: Delay-spread characteristics measured at 3.5 GHz (vegetation_depth_m, delay_spread_ns)
_TABLE14_DELAY_SPREAD = {
    "ginkgo": (5.4, 7.27),
    "japanese_cherry": (6.2, 8.23),
    "trident_maple": (4.3, 5.89),
    "korean_pine": (5.2, 6.62),
    "himalayan_cedar": (4.7, 6.39),
    "american_plane": (6.5, 2.56),
    "dawn_redwood": (4.7, 6.56),
}

_SPECIES_ALIASES = {
    "cherry_japanese": "japanese_cherry",
    "cherry, japanese": "japanese_cherry",
    "plane_tree_american": "american_plane",
    "plane tree, american": "american_plane",
    "dawn-redwood": "dawn_redwood",
    "japan_cedar": "japan_cedar",
    "japanese_cedar": "japan_cedar",
    "austria_pine": "austria_pine",
    "kenya_juniperus": "kenya_juniperus",
}


def _normalize_key(name):
    if not isinstance(name, str):
        raise TypeError(f"Expected string identifier, got {type(name).__name__}.")
    raw = name.strip().lower()
    if raw in _SPECIES_ALIASES:
        return _SPECIES_ALIASES[raw]
    norm = raw.replace(",", "").replace("-", "_").replace(" ", "_")
    while "__" in norm:
        norm = norm.replace("__", "_")
    return _SPECIES_ALIASES.get(norm, norm)


class __ITU833__:
    """Class to model the ITU-R P.833 recommendation.

    Attenuation in vegetation.

    Available versions:

       * P.833-10 (2021-09) (Current version)
       * P.833-9 (2016-09) (Superseded)
       * P.833-8 (2013-09) (Superseded)
       * P.833-7 (2012-02) (Superseded)
       * P.833-6 (2007-02) (Superseded)
       * P.833-5 (2005-08) (Superseded)
       * P.833-4 (2003-04) (Superseded)
       * P.833-3 (2001-02) (Superseded)
       * P.833-2 (1999-10) (Superseded)

    Not available versions:

       * P.833-1 (1994-08) (Graphical-only Figure 1; no analytical equations or tables)
    """

    def __init__(self, version=10):
        if version == 10:
            self.instance = _ITU833_10()
        elif version == 9:
            self.instance = _ITU833_9()
        elif version == 8:
            self.instance = _ITU833_8()
        elif version == 7:
            self.instance = _ITU833_7()
        elif version == 6:
            self.instance = _ITU833_6()
        elif version == 5:
            self.instance = _ITU833_5()
        elif version == 4:
            self.instance = _ITU833_4()
        elif version == 3:
            self.instance = _ITU833_3()
        elif version == 2:
            self.instance = _ITU833_2()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.833 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def maximum_woodland_attenuation(self, f_mhz, environment=None, A1=None, alpha=None):
        return self.instance.maximum_woodland_attenuation(f_mhz, environment=environment, A1=A1, alpha=alpha)

    def woodland_attenuation(self, d, gamma, A_m):
        return self.instance.woodland_attenuation(d, gamma, A_m)

    def slant_woodland_attenuation_site_specific(
        self, f_mhz, d, el, tree_type="austria_pine", month=None, hemisphere="north", A=None, B=None, C=None, E=None, G=None
    ):
        return self.instance.slant_woodland_attenuation_site_specific(
            f_mhz, d, el, tree_type=tree_type, month=month, hemisphere=hemisphere, A=A, B=B, C=C, E=E, G=G
        )

    def slant_woodland_attenuation_site_general(self, f_mhz, el, p, tree_type="japan_cedar", A=None, E=None, G=None):
        return self.instance.slant_woodland_attenuation_site_general(f_mhz, el, p, tree_type=tree_type, A=A, E=E, G=G)

    def single_tree_attenuation_below_1ghz(self, d, gamma, A_max=None):
        return self.instance.single_tree_attenuation_below_1ghz(d, gamma, A_max=A_max)

    def single_tree_attenuation_empirical(self, f_ghz, d, in_leaf=True, W=None, A_min=None):
        return self.instance.single_tree_attenuation_empirical(f_ghz, d, in_leaf=in_leaf, W=W, A_min=A_min)

    def illumination_width(self, r1, r2, d, B_tx_deg, B_rx_deg, omega):
        return self.instance.illumination_width(r1, r2, d, B_tx_deg, B_rx_deg, omega)

    def minimum_illumination_area(self, r1, r2, phi_T_deg, phi_R_deg, theta_T_deg, theta_R_deg, h_v, w_v):
        return self.instance.minimum_illumination_area(r1, r2, phi_T_deg, phi_R_deg, theta_T_deg, theta_R_deg, h_v, w_v)

    def ret_vegetation_parameters(self, species, f_ghz, in_leaf=True):
        return self.instance.ret_vegetation_parameters(species, f_ghz, in_leaf=in_leaf)

    def ret_scattered_attenuation(self, d, alpha, beta_deg, albedo, sigma_tau, bw_3db_deg, N=11, M=10):
        return self.instance.ret_scattered_attenuation(d, alpha, beta_deg, albedo, sigma_tau, bw_3db_deg, N=N, M=M)

    def combine_single_tree_losses(self, L_sidea, L_sideb, L_top, L_ground, L_scat):
        return self.instance.combine_single_tree_losses(L_sidea, L_sideb, L_top, L_ground, L_scat)

    def seasonal_60ghz_attenuation_cdf(self, x, tree_type, season="summer"):
        return self.instance.seasonal_60ghz_attenuation_cdf(x, tree_type, season=season)

    def seasonal_60ghz_angle_of_arrival_cdf(self, x, tree_type, season="summer"):
        return self.instance.seasonal_60ghz_angle_of_arrival_cdf(x, tree_type, season=season)

    def wind_fade_std(self, v):
        return self.instance.wind_fade_std(v)

    def vegetation_delay_spread(self, species):
        return self.instance.vegetation_delay_spread(species)


class _ITU833_10:
    """Implementation of Recommendation ITU-R P.833-10 (2021-09)."""

    _AM_VALID_ENVIRONMENTS: tuple[str, ...] = ("rio_de_janeiro", "mulhouse", "st_petersburg")
    _DEFAULT_AM_ENVIRONMENT = "st_petersburg"

    def __init__(self):
        self.__version__ = 10
        self.year = 2021
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.833-10-202109-I/en"

    def maximum_woodland_attenuation(self, f_mhz, environment=None, A1=None, alpha=None):
        f_arr = np.asarray(f_mhz, dtype=np.float64)
        if np.any(~np.isfinite(f_arr)) or np.any(f_arr <= 0):
            raise ValueError("Frequency must be finite and strictly positive.")
        if A1 is None or alpha is None:
            env_key = self._DEFAULT_AM_ENVIRONMENT if environment is None else _normalize_key(environment)
            if env_key not in self._AM_VALID_ENVIRONMENTS:
                raise ValueError(
                    f"Unknown environment {environment!r} for ITU-R P.833-{self.__version__}; "
                    f"expected one of {sorted(self._AM_VALID_ENVIRONMENTS)} or explicit A1 and alpha."
                )
            env_a1, env_alpha = _AM_ENVIRONMENTS[env_key]
            A1 = env_a1 if A1 is None else A1
            alpha = env_alpha if alpha is None else alpha
        a1_arr = np.asarray(A1, dtype=np.float64)
        alpha_arr = np.asarray(alpha, dtype=np.float64)
        if np.any(~np.isfinite(a1_arr)) or np.any(a1_arr < 0):
            raise ValueError("Coefficient A1 must be finite and non-negative.")
        if np.any(~np.isfinite(alpha_arr)):
            raise ValueError("Exponent alpha must be finite.")
        return a1_arr * (f_arr**alpha_arr)

    @staticmethod
    def woodland_attenuation(d, gamma, A_m):
        d_arr = np.asarray(d, dtype=np.float64)
        g_arr = np.asarray(gamma, dtype=np.float64)
        am_arr = np.asarray(A_m, dtype=np.float64)
        if np.any(~np.isfinite(d_arr)) or np.any(d_arr < 0):
            raise ValueError("Vegetation path length d must be finite and non-negative.")
        if np.any(~np.isfinite(g_arr)) or np.any(g_arr < 0):
            raise ValueError("Specific attenuation gamma must be finite and non-negative.")
        if np.any(~np.isfinite(am_arr)) or np.any(am_arr <= 0):
            raise ValueError("Maximum attenuation A_m must be finite and strictly positive.")
        return am_arr * (1.0 - np.exp(-d_arr * g_arr / am_arr))

    @staticmethod
    def _seasonal_exponent_B(f_mhz, k_h):
        return (0.30281 - 0.003624 * k_h) * ((f_mhz / 1000.0) ** (0.0013118 - 0.026236 * k_h))

    @classmethod
    def slant_woodland_attenuation_site_specific(
        cls,
        f_mhz,
        d,
        el,
        tree_type="austria_pine",
        month=None,
        hemisphere="north",
        A=None,
        B=None,
        C=None,
        E=None,
        G=None,
    ):
        f_arr = np.asarray(f_mhz, dtype=np.float64)
        d_arr = np.asarray(d, dtype=np.float64)
        el_arr = np.asarray(el, dtype=np.float64)
        if np.any(~np.isfinite(f_arr)) or np.any(f_arr <= 0):
            raise ValueError("Frequency must be finite and strictly positive.")
        if np.any(~np.isfinite(d_arr)) or np.any(d_arr <= 0):
            raise ValueError("Vegetation depth d must be finite and strictly positive.")
        if np.any(~np.isfinite(el_arr)) or np.any(el_arr < 0):
            raise ValueError("Elevation angle el must be finite and non-negative.")

        key = _normalize_key(tree_type)
        use_seasonal = month is not None or key in _TABLE3_SEASONAL
        if use_seasonal:
            if month is None:
                raise ValueError(f"Tree type {tree_type!r} uses the seasonal model (Eq. 5) and requires 'month' (1..12).")
            m_arr = np.asarray(month, dtype=np.float64)
            if np.any(~np.isfinite(m_arr)) or np.any((m_arr < 1) | (m_arr > 12)):
                raise ValueError("Month must be finite and between 1 and 12.")
            hemi = hemisphere.strip().lower()
            if hemi in ("north", "northern", "n"):
                k_h = np.abs(m_arr - 6.5)
            elif hemi in ("south", "southern", "s"):
                k_h = 6.0 - np.abs(m_arr - 6.5)
            else:
                raise ValueError(f"Invalid hemisphere {hemisphere!r}; expected 'north' or 'south'.")

            defaults = _TABLE3_SEASONAL.get(key)
            if defaults is None and (A is None or E is None or G is None):
                raise ValueError(
                    f"Unknown seasonal tree_type {tree_type!r}; expected one of {sorted(_TABLE3_SEASONAL)} "
                    "or explicit A, E, and G."
                )
            A_v = defaults["A"] if A is None else float(A)
            E_v = defaults["E"] if E is None else float(E)
            G_v = defaults["G"] if G is None else float(G)
            if np.any(el_arr + E_v <= 0):
                raise ValueError("Elevation angle el must satisfy el + E > 0.")
            B_v = cls._seasonal_exponent_B(f_arr, k_h) if B is None else np.asarray(B, dtype=np.float64)
            # Eq. (5) subtracts a constant 4.0 dB; clamp passive excess loss to >= 0 dB
            return np.maximum(A_v * (f_arr**B_v) * np.log10(d_arr) * ((el_arr + E_v) ** G_v) - 4.0, 0.0)

        # Non-seasonal Eq. (3)-(4) (Austria pine Table 2 or explicit A, B, C, E, G)
        if key != "austria_pine" and any(v is None for v in (A, B, C, E, G)):
            raise ValueError(
                f"Unknown tree_type {tree_type!r}; expected 'austria_pine', 'japan_cedar', 'kenya_juniperus', "
                "or explicit A, B, C, E, G."
            )
        A_v = _TABLE2_PINE["A"] if A is None else float(A)
        B_v = _TABLE2_PINE["B"] if B is None else float(B)
        C_v = _TABLE2_PINE["C"] if C is None else float(C)
        E_v = _TABLE2_PINE["E"] if E is None else float(E)
        G_v = _TABLE2_PINE["G"] if G is None else float(G)
        if np.any(el_arr + E_v <= 0):
            raise ValueError("Elevation angle el must satisfy el + E > 0.")
        return A_v * (f_arr**B_v) * (d_arr**C_v) * ((el_arr + E_v) ** G_v)

    @classmethod
    def slant_woodland_attenuation_site_general(cls, f_mhz, el, p, tree_type="japan_cedar", A=None, E=None, G=None):
        f_arr = np.asarray(f_mhz, dtype=np.float64)
        el_arr = np.asarray(el, dtype=np.float64)
        p_arr = np.asarray(p, dtype=np.float64)
        if np.any(~np.isfinite(f_arr)) or np.any(f_arr <= 0):
            raise ValueError("Frequency must be finite and strictly positive.")
        if np.any(~np.isfinite(el_arr)) or np.any(el_arr < 0):
            raise ValueError("Elevation angle el must be finite and non-negative.")
        if np.any(~np.isfinite(p_arr)) or np.any((p_arr <= 0) | (p_arr > 100)):
            raise ValueError("Exceedance percentage p must be finite and in (0, 100].")

        key = _normalize_key(tree_type)
        defaults = _TABLE3_SEASONAL.get(key)
        if defaults is None and (A is None or E is None or G is None):
            raise ValueError(
                f"Unknown tree_type {tree_type!r}; expected one of {sorted(_TABLE3_SEASONAL)} or explicit A, E, G."
            )
        A_v = defaults["A"] if A is None else float(A)
        E_v = defaults["E"] if E is None else float(E)
        G_v = defaults["G"] if G is None else float(G)
        if np.any(el_arr + E_v <= 0):
            raise ValueError("Elevation angle el must satisfy el + E > 0.")

        d = 243.0 * (p_arr / 100.0) * ((el_arr + 1.0) ** -0.93047) + 1.0
        k_h = 5.5 - 5.0 * p_arr / 100.0
        B = cls._seasonal_exponent_B(f_arr, k_h)
        # Eq. (6) subtracts 4*(p/100) dB; clamp passive excess loss to >= 0 dB
        return np.maximum(A_v * (f_arr**B) * np.log10(d) * ((el_arr + E_v) ** G_v) - 4.0 * (p_arr / 100.0) + 0.4, 0.0)

    @staticmethod
    def single_tree_attenuation_below_1ghz(d, gamma, A_max=None):
        d_arr = np.asarray(d, dtype=np.float64)
        g_arr = np.asarray(gamma, dtype=np.float64)
        if np.any(~np.isfinite(d_arr)) or np.any(d_arr < 0):
            raise ValueError("Vegetation path length d must be finite and non-negative.")
        if np.any(~np.isfinite(g_arr)) or np.any(g_arr < 0):
            raise ValueError("Specific attenuation gamma must be finite and non-negative.")
        a_et = d_arr * g_arr
        if A_max is not None:
            amax_arr = np.asarray(A_max, dtype=np.float64)
            if np.any(np.isnan(amax_arr)) or np.any(amax_arr < 0):
                raise ValueError("Maximum excess attenuation A_max must be non-negative and not NaN.")
            a_et = np.minimum(a_et, amax_arr)
        return a_et

    @staticmethod
    def ret_vegetation_parameters(species, f_ghz, in_leaf=True):
        key = _normalize_key(species)
        leaf_flag = bool(in_leaf)
        if (key, leaf_flag) not in _RET_TABLES:
            valid = sorted({k[0] for k in _RET_TABLES})
            raise ValueError(
                f"No RET table entries for species={species!r} with in_leaf={leaf_flag}. Available species: {valid}."
            )
        f_val = float(f_ghz)
        if not math.isfinite(f_val) or f_val <= 0.0:
            raise ValueError(f"Frequency must be finite and strictly positive, got {f_val}.")
        freq_table = _RET_TABLES[(key, leaf_flag)]
        nearest_f = min(freq_table.keys(), key=lambda fk: abs(fk - f_val))
        alpha, beta, albedo, sigma_tau = freq_table[nearest_f]
        lai_in, lai_out, leaf_size = _RET_METADATA[key]
        return {
            "species": key,
            "in_leaf": leaf_flag,
            "frequency_GHz": nearest_f,
            "alpha": alpha,
            "beta": beta,
            "albedo": albedo,
            "sigma_tau": sigma_tau,
            "lai": lai_in if leaf_flag else lai_out,
            "leaf_size_m": leaf_size,
        }

    @staticmethod
    def ret_scattered_attenuation(d, alpha, beta_deg, albedo, sigma_tau, bw_3db_deg, N=11, M=10):
        d_arr = np.asarray(d, dtype=np.float64)
        if np.any(~np.isfinite(d_arr)) or np.any(d_arr < 0):
            raise ValueError("Vegetation depth d must be finite and non-negative.")
        if isinstance(N, bool) or not isinstance(N, (int, np.integer)) or int(N) < 3 or int(N) % 2 == 0:
            raise ValueError(f"N must be an odd integer >= 3 (recommended 11 <= N <= 21), got {N!r}.")
        if isinstance(M, bool) or not isinstance(M, (int, np.integer)) or int(M) < 1:
            raise ValueError(f"M must be a positive integer, got {M!r}.")
        N = int(N)
        M = int(M)

        alpha_f = float(alpha)
        W_f = float(albedo)
        sigma_f = float(sigma_tau)
        if not (0.0 <= alpha_f <= 1.0):
            raise ValueError(f"Forward-scatter ratio alpha must be in [0, 1], got {alpha_f}.")
        if not (0.0 <= W_f < 1.0):
            raise ValueError(f"Albedo W must be in [0, 1), got {W_f}.")
        if not math.isfinite(sigma_f) or sigma_f < 0.0:
            raise ValueError(f"sigma_tau must be finite and non-negative, got {sigma_f}.")

        beta_f = float(beta_deg)
        bw_f = float(bw_3db_deg)
        if not math.isfinite(beta_f) or beta_f < 0.0:
            raise ValueError(f"Phase function beamwidth beta must be finite and non-negative, got {beta_f}.")
        if not math.isfinite(bw_f) or bw_f <= 0.0 or bw_f >= 180.0:
            raise ValueError(f"Receive antenna 3 dB beamwidth must be in (0, 180) degrees, got {bw_f}.")

        dg_R = np.deg2rad(0.6 * bw_f)
        beta_S = np.deg2rad(0.6 * beta_f)

        tau = sigma_f * d_arr
        tau_hat = (1.0 - alpha_f * W_f) * tau
        W_hat = (1.0 - alpha_f) * W_f / (1.0 - alpha_f * W_f)

        # Forward-scattered term I1 (Eq. 12)
        m_arr = np.arange(1, M + 1, dtype=np.float64)
        q_m = 4.0 / (dg_R**2 + m_arr * (beta_S**2))
        q_M = q_m[-1]
        log_fact = np.array([math.lgamma(int(m) + 1) for m in m_arr], dtype=np.float64)

        aw_tau = alpha_f * W_f * tau
        # Compute exp(-tau) * (alpha*W*tau)^m / m! in log space to prevent overflow at large tau
        aw_pos = aw_tau > 0.0
        with np.errstate(divide="ignore", invalid="ignore"):
            log_aw = np.where(aw_pos, np.log(np.where(aw_pos, aw_tau, 1.0)), -np.inf)
        # Broadcast: d_arr shape + (M,)
        exp_terms = np.where(
            aw_pos[..., None],
            np.exp(-tau[..., None] + m_arr * log_aw[..., None] - log_fact),
            0.0,
        )
        term_sum = np.sum(exp_terms * (q_m - q_M), axis=-1)
        I1 = (dg_R**2 / 4.0) * ((np.exp(-tau_hat) - np.exp(-tau)) * q_M + term_sum)

        # Diffuse isotropic scattered term I2 (Eqs. 12-15)
        if W_hat > 0.0:
            n_all = np.arange(0, N + 1, dtype=np.float64)
            mu = -np.cos(n_all * np.pi / N)
            P = np.sin(np.pi / N) * np.sin(n_all * np.pi / N)
            P[0] = P[N] = np.sin(np.pi / (2.0 * N)) ** 2

            def char_eq(s):
                return 0.5 * W_hat * float(np.sum(P / (1.0 - mu / s))) - 1.0

            half = (N + 1) // 2
            pos_mu = mu[half:]
            roots = []
            for i in range(len(pos_mu) - 1):
                a, b = float(pos_mu[i]), float(pos_mu[i + 1])
                eps = 1e-12 * (b - a)
                roots.append(brentq(char_eq, a + eps, b - eps, xtol=1e-14, rtol=1e-14))
            hi = 2.0
            while char_eq(hi) > 0.0:
                hi *= 2.0
            roots.append(brentq(char_eq, 1.0 + 1e-12, hi, xtol=1e-14, rtol=1e-14))
            s_pos = np.asarray(roots, dtype=np.float64)

            # Eq. (15) linear system for amplitude factors A_k
            M_mat = 1.0 / (1.0 - pos_mu[:, None] / s_pos[None, :])
            rhs = np.zeros(len(pos_mu), dtype=np.float64)
            rhs[-1] = 1.0 / P[N]
            A_k = np.linalg.solve(M_mat, rhs)

            denom_N = 1.0 - mu[N] / s_pos
            diffuse_sum = np.sum(
                (A_k / denom_N) * np.exp(-tau_hat[..., None] / s_pos),
                axis=-1,
            )
            I2 = (dg_R**2 / 2.0) * (-np.exp(-tau_hat) / P[N] + diffuse_sum)
        else:
            I2 = 0.0

        # Clamp I_tot to <= 1.0 to avoid unphysical negative loss at wide beamwidths
        # where the small-angle approximation (dg_R = 0.6 * bw_3db) breaks down.
        I_tot = np.maximum(np.exp(-tau) + I1 + I2, 1e-300)
        return np.maximum(-10.0 * np.log10(I_tot), 0.0)

    @staticmethod
    def combine_single_tree_losses(L_sidea, L_sideb, L_top, L_ground, L_scat):
        terms = np.broadcast_arrays(*[np.asarray(x, dtype=np.float64) for x in (L_sidea, L_sideb, L_top, L_ground, L_scat)])
        stacked = np.stack(terms, axis=0)
        min_loss = np.min(stacked, axis=0)
        finite_min = np.isfinite(min_loss)
        safe_min = np.where(finite_min, min_loss, 0.0)
        with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
            shifted_power = np.sum(10.0 ** (-(stacked - safe_min) / 10.0), axis=0)
            return np.where(finite_min, safe_min - 10.0 * np.log10(shifted_power), min_loss)

    @staticmethod
    def seasonal_60ghz_attenuation_cdf(x, tree_type, season="summer"):
        key = _normalize_key(tree_type)
        seas = season.strip().lower()
        if (key, seas) not in _TABLE11_WEIBULL_60GHZ:
            raise ValueError(
                f"No Table 11 entry for tree_type={tree_type!r}, season={season!r}. "
                f"Valid combinations: {sorted(_TABLE11_WEIBULL_60GHZ)}."
            )
        _, a, b = _TABLE11_WEIBULL_60GHZ[(key, seas)]
        x_arr = np.asarray(x, dtype=np.float64)
        with np.errstate(over="ignore"):
            return np.where(x_arr <= 0.0, 0.0, 1.0 - np.exp(-((np.maximum(x_arr, 0.0) / a) ** b)))

    @staticmethod
    def seasonal_60ghz_angle_of_arrival_cdf(x, tree_type, season="summer"):
        key = _normalize_key(tree_type)
        seas = season.strip().lower()
        if (key, seas) not in _TABLE12_AOA_60GHZ:
            raise ValueError(
                f"No Table 12 entry for tree_type={tree_type!r}, season={season!r}. "
                f"Valid combinations: {sorted(_TABLE12_AOA_60GHZ)}."
            )
        _, mu, sigma = _TABLE12_AOA_60GHZ[(key, seas)]
        x_arr = np.asarray(x, dtype=np.float64)
        return 0.5 * (1.0 + erf((x_arr - mu) / (sigma * np.sqrt(2.0))))

    @staticmethod
    def wind_fade_std(v):
        v_arr = np.asarray(v, dtype=np.float64)
        if np.any(~np.isfinite(v_arr)) or np.any(v_arr < 0):
            raise ValueError("Wind speed v must be finite and non-negative.")
        return v_arr / 4.0

    @staticmethod
    def vegetation_delay_spread(species):
        key = _normalize_key(species)
        if key not in _TABLE14_DELAY_SPREAD:
            raise ValueError(f"No Table 14 entry for species={species!r}. Available species: {sorted(_TABLE14_DELAY_SPREAD)}.")
        return _TABLE14_DELAY_SPREAD[key]

    @staticmethod
    def single_tree_attenuation_empirical(f_ghz, d, in_leaf=True, W=None, A_min=None):
        raise NotImplementedError(
            "Empirical dual-slope single-tree attenuation is only available in ITU-R P.833-2 through P.833-4; "
            "use ret_scattered_attenuation() in P.833-5 and later."
        )

    @staticmethod
    def illumination_width(r1, r2, d, B_tx_deg, B_rx_deg, omega):
        raise NotImplementedError("Illumination width W (Eq. 5) is only available in ITU-R P.833-2.")

    @staticmethod
    def minimum_illumination_area(r1, r2, phi_T_deg, phi_R_deg, theta_T_deg, theta_R_deg, h_v, w_v):
        raise NotImplementedError("Minimum illumination area A_min (Eq. 8) is only available in ITU-R P.833-3 and P.833-4.")


class _ITU833_9(_ITU833_10):
    """Implementation of Recommendation ITU-R P.833-9 (2016-09)."""

    def __init__(self):
        self.__version__ = 9
        self.year = 2016
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.833-9-201609-S/en"

    @classmethod
    def slant_woodland_attenuation_site_specific(
        cls,
        f_mhz,
        d,
        el,
        tree_type="austria_pine",
        month=None,
        hemisphere="north",
        A=None,
        B=None,
        C=None,
        E=None,
        G=None,
    ):
        key = _normalize_key(tree_type)
        if month is not None or key in _TABLE3_SEASONAL:
            raise NotImplementedError(
                "Seasonal slant-path woodland attenuation (Eq. 5 / Table 3) is only available in ITU-R P.833-10 and later."
            )
        return super().slant_woodland_attenuation_site_specific(
            f_mhz,
            d,
            el,
            tree_type=tree_type,
            month=None,
            hemisphere=hemisphere,
            A=A,
            B=B,
            C=C,
            E=E,
            G=G,
        )

    @classmethod
    def slant_woodland_attenuation_site_general(cls, f_mhz, el, p, tree_type="japan_cedar", A=None, E=None, G=None):
        raise NotImplementedError(
            "Site-general statistical slant-path woodland attenuation is only available in ITU-R P.833-10 and later."
        )

    @staticmethod
    def seasonal_60ghz_attenuation_cdf(x, tree_type, season="summer"):
        raise NotImplementedError(
            "Seasonal 60.5 GHz single-tree attenuation CDF is only available in ITU-R P.833-10 and later."
        )

    @staticmethod
    def seasonal_60ghz_angle_of_arrival_cdf(x, tree_type, season="summer"):
        raise NotImplementedError(
            "Seasonal 60.5 GHz single-tree angle-of-arrival CDF is only available in ITU-R P.833-10 and later."
        )


class _ITU833_8(_ITU833_9):
    """Implementation of Recommendation ITU-R P.833-8 (2013-09)."""

    def __init__(self):
        self.__version__ = 8
        self.year = 2013
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.833-8-201309-S/en"


class _ITU833_7(_ITU833_8):
    """Implementation of Recommendation ITU-R P.833-7 (2012-02)."""

    def __init__(self):
        self.__version__ = 7
        self.year = 2012
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.833-7-201202-S/en"


class _ITU833_6(_ITU833_7):
    """Implementation of Recommendation ITU-R P.833-6 (2007-02)."""

    _AM_VALID_ENVIRONMENTS: tuple[str, ...] = ("rio_de_janeiro", "mulhouse")
    _DEFAULT_AM_ENVIRONMENT = "mulhouse"

    def __init__(self):
        self.__version__ = 6
        self.year = 2007
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.833-6-200702-S/en"

    @classmethod
    def slant_woodland_attenuation_site_specific(
        cls,
        f_mhz,
        d,
        el,
        tree_type="austria_pine",
        month=None,
        hemisphere="north",
        A=None,
        B=None,
        C=None,
        E=None,
        G=None,
    ):
        raise NotImplementedError(
            "Slant-path woodland attenuation (Section 2.2) is only available in ITU-R P.833-7 and later."
        )


class _ITU833_5(_ITU833_6):
    """Implementation of Recommendation ITU-R P.833-5 (2005-08).

    Note: The published PDF of ITU-R P.833-5 contains a typographical erratum in
    Equation (8) (missing hat on ``tau`` in ``-exp(-tau)/P_N`` and an extra
    summation over ``n=0..N`` instead of evaluating at ``mu_N``), which produces
    unphysical negative attenuation at ``d = 0``. This implementation inherits
    the corrected RET formulation from ITU-R P.833-6 while enforcing the
    5-species RET tables (Tables 1-4) and feature set of P.833-5.
    """

    def __init__(self):
        self.__version__ = 5
        self.year = 2005
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.833-5-200508-S/en"

    @staticmethod
    def ret_vegetation_parameters(species, f_ghz, in_leaf=True):
        key = _normalize_key(species)
        if key not in _RET_SPECIES_V5:
            raise ValueError(
                f"Species {species!r} is not available in ITU-R P.833-5 Tables 1-4. "
                f"Available species: {sorted(_RET_SPECIES_V5)}."
            )
        return _ITU833_6.ret_vegetation_parameters(species, f_ghz, in_leaf=in_leaf)

    @staticmethod
    def vegetation_delay_spread(species):
        raise NotImplementedError(
            "Vegetation delay-spread characteristics (Section 6) are only available in ITU-R P.833-6 and later."
        )


class _ITU833_4(_ITU833_5):
    """Implementation of Recommendation ITU-R P.833-4 (2003-04)."""

    def __init__(self):
        self.__version__ = 4
        self.year = 2003
        self.month = 4
        self.link = "https://www.itu.int/rec/R-REC-P.833-4-200304-S/en"

    @staticmethod
    def ret_vegetation_parameters(species, f_ghz, in_leaf=True):
        raise NotImplementedError("RET vegetation parameter tables are only available in ITU-R P.833-5 and later.")

    @staticmethod
    def ret_scattered_attenuation(d, alpha, beta_deg, albedo, sigma_tau, bw_3db_deg, N=11, M=10):
        raise NotImplementedError(
            "RET scattered attenuation is only available in ITU-R P.833-5 and later; "
            "use single_tree_attenuation_empirical() in P.833-2 through P.833-4."
        )

    @staticmethod
    def combine_single_tree_losses(L_sidea, L_sideb, L_top, L_ground, L_scat):
        raise NotImplementedError("Single-tree power combination is only available in ITU-R P.833-5 and later.")

    @staticmethod
    def wind_fade_std(v):
        raise NotImplementedError("Wind-induced dynamic fading (Section 5) is only available in ITU-R P.833-5 and later.")

    @staticmethod
    def single_tree_attenuation_empirical(f_ghz, d, in_leaf=True, W=None, A_min=None):
        if W is not None:
            raise ValueError("Illumination width W is only used in ITU-R P.833-2; pass A_min for P.833-3 and P.833-4.")
        if A_min is None:
            raise ValueError("Minimum illumination area A_min is required for ITU-R P.833-3 and P.833-4.")
        f_arr = np.asarray(f_ghz, dtype=np.float64)
        d_arr = np.asarray(d, dtype=np.float64)
        amin_arr = np.asarray(A_min, dtype=np.float64)
        if np.any(~np.isfinite(f_arr)) or np.any(f_arr <= 0):
            raise ValueError("Frequency must be finite and strictly positive.")
        if np.any(~np.isfinite(d_arr)) or np.any(d_arr < 0):
            raise ValueError("Vegetation depth d must be finite and non-negative.")
        if np.any(~np.isfinite(amin_arr)) or np.any(amin_arr <= 0):
            raise ValueError("Minimum illumination area A_min must be finite and strictly positive.")

        a, b, c, k0, r_f, a0 = _DUAL_SLOPE_V3_V4_PARAMS[bool(in_leaf)]
        r0 = a * f_arr
        r_inf = b / (f_arr**c)
        if np.any(r0 <= r_inf):
            raise ValueError(
                "Empirical dual-slope model (ITU-R P.833-3/4) is outside its valid frequency domain "
                "(initial slope R0 <= final slope R_inf; valid above 5 GHz)."
            )
        arg = a0 * (-np.expm1(-amin_arr / a0)) * (-np.expm1(-r_f * f_arr))
        with np.errstate(divide="ignore"):
            k = k0 - 10.0 * np.log10(arg)
        if np.any(~np.isfinite(k)) or np.any(k <= 0):
            raise ValueError(
                "Empirical dual-slope model (ITU-R P.833-3/4) turnover constant k is non-positive or non-finite "
                "for the given frequency and A_min."
            )
        return r_inf * d_arr + k * (1.0 - np.exp(-(r0 - r_inf) * d_arr / k))

    @staticmethod
    def minimum_illumination_area(r1, r2, phi_T_deg, phi_R_deg, theta_T_deg, theta_R_deg, h_v, w_v):
        r1_arr = np.asarray(r1, dtype=np.float64)
        r2_arr = np.asarray(r2, dtype=np.float64)
        phi_t = np.asarray(phi_T_deg, dtype=np.float64)
        phi_r = np.asarray(phi_R_deg, dtype=np.float64)
        theta_t = np.asarray(theta_T_deg, dtype=np.float64)
        theta_r = np.asarray(theta_R_deg, dtype=np.float64)
        hv_arr = np.asarray(h_v, dtype=np.float64)
        wv_arr = np.asarray(w_v, dtype=np.float64)
        if (
            np.any(~np.isfinite(r1_arr))
            or np.any(~np.isfinite(r2_arr))
            or np.any(~np.isfinite(hv_arr))
            or np.any(~np.isfinite(wv_arr))
            or np.any(r1_arr <= 0)
            or np.any(r2_arr <= 0)
            or np.any(hv_arr <= 0)
            or np.any(wv_arr <= 0)
        ):
            raise ValueError("Distances r1, r2 and vegetation dimensions h_v, w_v must be finite and strictly positive.")
        for ang in (phi_t, phi_r, theta_t, theta_r):
            if np.any(~np.isfinite(ang)) or np.any((ang <= 0) | (ang >= 180)):
                raise ValueError("Antenna 3 dB beamwidths must be finite and in (0, 180) degrees.")

        h1 = 2.0 * r1_arr * np.tan(np.deg2rad(phi_t) / 2.0)
        h2 = 2.0 * r2_arr * np.tan(np.deg2rad(phi_r) / 2.0)
        w1 = 2.0 * r1_arr * np.tan(np.deg2rad(theta_t) / 2.0)
        w2 = 2.0 * r2_arr * np.tan(np.deg2rad(theta_r) / 2.0)
        return np.minimum(np.minimum(h1, h2), hv_arr) * np.minimum(np.minimum(w1, w2), wv_arr)


class _ITU833_3(_ITU833_4):
    """Implementation of Recommendation ITU-R P.833-3 (2001-02)."""

    _AM_VALID_ENVIRONMENTS: tuple[str, ...] = ("rio_de_janeiro",)
    _DEFAULT_AM_ENVIRONMENT = "rio_de_janeiro"

    def __init__(self):
        self.__version__ = 3
        self.year = 2001
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.833-3-200102-S/en"


class _ITU833_2(_ITU833_3):
    """Implementation of Recommendation ITU-R P.833-2 (1999-10)."""

    def __init__(self):
        self.__version__ = 2
        self.year = 1999
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.833-2-199910-S/en"

    @staticmethod
    def minimum_illumination_area(r1, r2, phi_T_deg, phi_R_deg, theta_T_deg, theta_R_deg, h_v, w_v):
        raise NotImplementedError("Minimum illumination area A_min (Eq. 8) is only available in ITU-R P.833-3 and P.833-4.")

    @staticmethod
    def single_tree_attenuation_empirical(f_ghz, d, in_leaf=True, W=None, A_min=None):
        if A_min is not None:
            raise ValueError("Minimum illumination area A_min is only used in ITU-R P.833-3 and P.833-4; pass W for P.833-2.")
        if W is None:
            raise ValueError("Illumination width W is required for ITU-R P.833-2.")
        f_arr = np.asarray(f_ghz, dtype=np.float64)
        d_arr = np.asarray(d, dtype=np.float64)
        w_arr = np.asarray(W, dtype=np.float64)
        if np.any(~np.isfinite(f_arr)) or np.any(f_arr <= 0):
            raise ValueError("Frequency must be finite and strictly positive.")
        if np.any(~np.isfinite(d_arr)) or np.any(d_arr < 0):
            raise ValueError("Vegetation depth d must be finite and non-negative.")
        if np.any(~np.isfinite(w_arr)) or np.any(w_arr <= 0):
            raise ValueError("Illumination width W must be finite and strictly positive.")

        a, b, c, k, r0, r_inf = _DUAL_SLOPE_V2_PARAMS[bool(in_leaf)]
        w_c = w_arr**c
        return (r_inf / ((f_arr**a) * (w_arr**b))) * d_arr + (k / w_c) * (1.0 - np.exp(-((r0 - r_inf) * w_c / k) * d_arr))

    @staticmethod
    def illumination_width(r1, r2, d, B_tx_deg, B_rx_deg, omega):
        r1_arr = np.asarray(r1, dtype=np.float64)
        r2_arr = np.asarray(r2, dtype=np.float64)
        d_arr = np.asarray(d, dtype=np.float64)
        b_tx = np.asarray(B_tx_deg, dtype=np.float64)
        b_rx = np.asarray(B_rx_deg, dtype=np.float64)
        omega_arr = np.asarray(omega, dtype=np.float64)
        if (
            np.any(~np.isfinite(r1_arr))
            or np.any(~np.isfinite(r2_arr))
            or np.any(~np.isfinite(d_arr))
            or np.any(r1_arr < 0)
            or np.any(r2_arr < 0)
            or np.any(d_arr < 0)
        ):
            raise ValueError("Distances r1, r2 and vegetation depth d must be finite and non-negative.")
        if np.any(~np.isfinite(omega_arr)) or np.any(omega_arr <= 0):
            raise ValueError("Physical vegetation width omega must be finite and strictly positive.")
        if (
            np.any(~np.isfinite(b_tx))
            or np.any(~np.isfinite(b_rx))
            or np.any((b_tx <= 0) | (b_tx >= 90))
            or np.any((b_rx <= 0) | (b_rx >= 90))
        ):
            raise ValueError("Antenna 3 dB beamwidths B_tx and B_rx must be finite and in (0, 90) degrees.")

        tan_tx = np.tan(np.deg2rad(b_tx))
        tan_rx = np.tan(np.deg2rad(b_rx))
        w_joint = (r1_arr + d_arr + r2_arr) * tan_tx * tan_rx / (tan_tx + tan_rx)
        w_tx = (r1_arr + d_arr) * tan_tx
        w_rx = (d_arr + r2_arr) * tan_rx
        return np.minimum(np.minimum(w_joint, w_tx), np.minimum(w_rx, omega_arr))


__model = __ITU833__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.833 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 10: Activates Recommendation ITU-R P.833-10 (2021-09) (Current version)
          * 9: Activates Recommendation ITU-R P.833-9 (2016-09) (Superseded)
          * 8: Activates Recommendation ITU-R P.833-8 (2013-09) (Superseded)
          * 7: Activates Recommendation ITU-R P.833-7 (2012-02) (Superseded)
          * 6: Activates Recommendation ITU-R P.833-6 (2007-02) (Superseded)
          * 5: Activates Recommendation ITU-R P.833-5 (2005-08) (Superseded)
          * 4: Activates Recommendation ITU-R P.833-4 (2003-04) (Superseded)
          * 3: Activates Recommendation ITU-R P.833-3 (2001-02) (Superseded)
          * 2: Activates Recommendation ITU-R P.833-2 (1999-10) (Superseded)
    """
    global __model
    __model = __ITU833__(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.833 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def maximum_woodland_attenuation(
    f: NumberLike, environment: str | None = None, A1: NumberLike | None = None, alpha: NumberLike | None = None
) -> u.Quantity:
    """Compute maximum woodland attenuation ``A_m`` per ITU-R P.833 Section 2.1, Eq. (2).

    Evaluates ``A_m = A1 * f ** alpha`` with frequency ``f`` in MHz. Built-in
    empirical presets depend on the active Recommendation version: Rio de
    Janeiro (900-1800 MHz, P.833-2+), Mulhouse (900-2200 MHz, P.833-4+), and
    St. Petersburg (105.9-2117.5 MHz, P.833-7+).

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz if plain number, or astropy Quantity with frequency units).
    environment : {'st_petersburg', 'mulhouse', 'rio_de_janeiro'}, optional
        Empirical woodland preset from Section 2.1. When ``None`` (default),
        selects ``'st_petersburg'`` for P.833-7+, ``'mulhouse'`` for
        P.833-4..6, and ``'rio_de_janeiro'`` for P.833-2..3.
    A1 : float, optional
        Override for coefficient ``A1`` (dB).
    alpha : float, optional
        Override for frequency exponent ``alpha``.

    Returns
    -------
    A_m : Quantity
        Maximum additional attenuation due to woodland (dB).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    ref_arg = f
    if np.ndim(ref_arg) == 0:
        for cand in (A1, alpha):
            if cand is not None and np.ndim(cand) > 0:
                ref_arg = cand
                break
    type_output = get_input_type(ref_arg)
    f_ghz = prepare_quantity(f, u.GHz, "Frequency")
    f_mhz = np.asarray(f_ghz, dtype=np.float64) * 1000.0
    a1_db = prepare_quantity(A1, u.dB, "A1")
    alpha_val = prepare_quantity(alpha, u.dimensionless_unscaled, "alpha")
    val = __model.maximum_woodland_attenuation(f_mhz, environment=environment, A1=a1_db, alpha=alpha_val)
    return prepare_output_array(val, type_output) * u.dB


def woodland_attenuation(d: NumberLike, gamma: NumberLike, A_m: NumberLike) -> u.Quantity:
    """Compute excess attenuation for a terrestrial path with one terminal in woodland.

    Implements Equation (1) of Recommendation ITU-R P.833 (P.833-2 and later):
    ``A_ev = A_m * (1 - exp(-d * gamma / A_m))``.

    Parameters
    ----------
    d : number, sequence, numpy.ndarray, or Quantity
        Length of path within woodland (m).
    gamma : number, sequence, numpy.ndarray, or Quantity
        Specific attenuation for very short vegetative paths (dB/m).
    A_m : number, sequence, numpy.ndarray, or Quantity
        Maximum attenuation for one terminal within the woodland (dB).

    Returns
    -------
    A_ev : Quantity
        Excess attenuation due to woodland (dB).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    type_output = get_input_type(d)
    d_m = prepare_quantity(d, u.m, "Vegetation path length")
    g_dbm = prepare_quantity(gamma, u.dB / u.m, "Specific attenuation")
    am_db = prepare_quantity(A_m, u.dB, "Maximum attenuation")
    val = __model.woodland_attenuation(d_m, g_dbm, am_db)
    return prepare_output_array(val, type_output) * u.dB


def slant_woodland_attenuation_site_specific(
    f: NumberLike,
    d: NumberLike,
    el: NumberLike,
    tree_type: str = "austria_pine",
    month: NumberLike | None = None,
    hemisphere: str = "north",
    A: NumberLike | None = None,
    B: NumberLike | None = None,
    C: NumberLike | None = None,
    E: NumberLike | None = None,
    G: NumberLike | None = None,
) -> u.Quantity:
    """Compute site-specific slant-path woodland attenuation per ITU-R P.833 Section 2.2.

    Implements Equations (3)-(4) (Austria pine, available in P.833-7 and later)
    when ``month`` is omitted, or the seasonal model Equation (5) with Table 3
    (Japan cedar or Kenya juniperus, available in P.833-10 and later) when
    ``month`` is specified.

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz if plain number, or astropy Quantity).
    d : number, sequence, numpy.ndarray, or Quantity
        Vegetation depth (m).
    el : number, sequence, numpy.ndarray, or Quantity
        Path elevation angle (deg).
    tree_type : {'austria_pine', 'japan_cedar', 'kenya_juniperus'}, optional
        Species preset (``'austria_pine'`` in P.833-7+; ``'japan_cedar'`` and
        ``'kenya_juniperus'`` in P.833-10+). Default is ``'austria_pine'``.
    month : int, sequence, or numpy.ndarray, optional
        Month of the year in ``1..12`` for the seasonal model (Eq. 5, P.833-10+).
    hemisphere : {'north', 'south'}, optional
        Hemisphere for seasonal ``k_h`` computation. Default is ``'north'``.
    A, B, C, E, G : float, optional
        Optional overrides for empirical model parameters.

    Returns
    -------
    L : Quantity
        Vegetation attenuation loss (dB).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    type_output = get_input_type(d if np.ndim(d) > 0 else (el if np.ndim(el) > 0 else f))
    f_ghz = prepare_quantity(f, u.GHz, "Frequency")
    f_mhz = np.asarray(f_ghz, dtype=np.float64) * 1000.0
    d_m = prepare_quantity(d, u.m, "Vegetation depth")
    el_deg = prepare_quantity(el, u.deg, "Elevation angle")
    val = __model.slant_woodland_attenuation_site_specific(
        f_mhz,
        d_m,
        el_deg,
        tree_type=tree_type,
        month=month,
        hemisphere=hemisphere,
        A=A,
        B=B,
        C=C,
        E=E,
        G=G,
    )
    return prepare_output_array(val, type_output) * u.dB


def slant_woodland_attenuation_site_general(
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    tree_type: str = "japan_cedar",
    A: NumberLike | None = None,
    E: NumberLike | None = None,
    G: NumberLike | None = None,
) -> u.Quantity:
    """Compute site-general statistical slant-path woodland attenuation per ITU-R P.833-10 Section 2.2.2.

    Implements Equation (6) using Table 3 empirical parameters (available in
    ITU-R P.833-10 and later).

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz if plain number, or astropy Quantity).
    el : number, sequence, numpy.ndarray, or Quantity
        Path elevation angle (deg).
    p : number, sequence, numpy.ndarray, or Quantity
        Percentage of locations or time (%), in ``(0, 100]``.
    tree_type : {'japan_cedar', 'kenya_juniperus'}, optional
        Species preset from Table 3. Default is ``'japan_cedar'``.
    A, E, G : float, optional
        Optional overrides for empirical model parameters.

    Returns
    -------
    L : Quantity
        Statistical vegetation attenuation loss (dB).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833-10):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    type_output = get_input_type(el if np.ndim(el) > 0 else (p if np.ndim(p) > 0 else f))
    f_ghz = prepare_quantity(f, u.GHz, "Frequency")
    f_mhz = np.asarray(f_ghz, dtype=np.float64) * 1000.0
    el_deg = prepare_quantity(el, u.deg, "Elevation angle")
    p_pct = prepare_quantity(p, u.percent, "Exceedance percentage")
    val = __model.slant_woodland_attenuation_site_general(f_mhz, el_deg, p_pct, tree_type=tree_type, A=A, E=E, G=G)
    return prepare_output_array(val, type_output) * u.dB


def single_tree_attenuation_below_1ghz(d: NumberLike, gamma: NumberLike, A_max: NumberLike | None = None) -> u.Quantity:
    """Compute excess attenuation through a single vegetative obstruction at VHF/UHF.

    Implements Section 3.1 of Recommendation ITU-R P.833 (P.833-2 and later;
    titled at or below 3 GHz in P.833-2..4 and at or below 1 GHz in P.833-5+):
    ``A_et = min(d * gamma, A_max)``.

    Parameters
    ----------
    d : number, sequence, numpy.ndarray, or Quantity
        Length of path within the tree canopy (m).
    gamma : number, sequence, numpy.ndarray, or Quantity
        Specific attenuation for very short vegetative paths (dB/m).
    A_max : number, sequence, numpy.ndarray, or Quantity, optional
        Lowest excess attenuation for alternative diffraction paths around the
        tree (dB), e.g. from ITU-R P.526.

    Returns
    -------
    A_et : Quantity
        Excess attenuation through the single tree canopy (dB).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    type_output = get_input_type(d)
    d_m = prepare_quantity(d, u.m, "Canopy path length")
    g_dbm = prepare_quantity(gamma, u.dB / u.m, "Specific attenuation")
    amax_db = prepare_quantity(A_max, u.dB, "Maximum excess attenuation")
    val = __model.single_tree_attenuation_below_1ghz(d_m, g_dbm, A_max=amax_db)
    return prepare_output_array(val, type_output) * u.dB


def single_tree_attenuation_empirical(
    f: NumberLike,
    d: NumberLike,
    in_leaf: bool = True,
    W: NumberLike | None = None,
    A_min: NumberLike | None = None,
) -> u.Quantity:
    """Compute dual-slope empirical single-tree attenuation per ITU-R P.833-2 through P.833-4.

    Implements Section 3.2 of ITU-R P.833-2 (above 3 GHz, Eq. 4, parameterized
    by illumination width ``W``) and Section 3.2 of ITU-R P.833-3 / P.833-4
    (above 5 GHz, Eqs. 4-7, parameterized by minimum illumination area
    ``A_min``). Replaced by the Radiative Energy Transfer (RET) model in
    ITU-R P.833-5 and later.

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz if plain number, or astropy Quantity with frequency units).
    d : number, sequence, numpy.ndarray, or Quantity
        Vegetation depth (m).
    in_leaf : bool, optional
        Foliage state (``True`` for in leaf, ``False`` for out of leaf).
        Default is ``True``.
    W : number, sequence, numpy.ndarray, or Quantity, optional
        Maximum horizontal illumination width within the vegetation (m),
        required for ITU-R P.833-2 (empirical validity ``1 m < W < 50 m``).
    A_min : number, sequence, numpy.ndarray, or Quantity, optional
        Minimum illuminated vegetation area (m^2), required for ITU-R P.833-3
        and P.833-4.

    Returns
    -------
    A_scat : Quantity
        Excess attenuation through vegetation (dB).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    ref_arg = d
    if np.ndim(ref_arg) == 0:
        for cand in (f, W, A_min):
            if cand is not None and np.ndim(cand) > 0:
                ref_arg = cand
                break
    type_output = get_input_type(ref_arg)
    f_ghz = prepare_quantity(f, u.GHz, "Frequency")
    d_m = prepare_quantity(d, u.m, "Vegetation depth")
    w_m = None if W is None else prepare_quantity(W, u.m, "Illumination width")
    amin_m2 = None if A_min is None else prepare_quantity(A_min, u.m**2, "Minimum illumination area")
    val = __model.single_tree_attenuation_empirical(f_ghz, d_m, in_leaf=in_leaf, W=w_m, A_min=amin_m2)
    return prepare_output_array(val, type_output) * u.dB


def illumination_width(
    r1: NumberLike, r2: NumberLike, d: NumberLike, B_tx: NumberLike, B_rx: NumberLike, omega: NumberLike
) -> u.Quantity:
    """Compute the maximum effective illumination width ``W`` per ITU-R P.833-2.

    Implements Equation (5) of Recommendation ITU-R P.833-2 (Section 3.2):
    ``W = min((r1 + d + r2) * tan(B_tx) * tan(B_rx) / (tan(B_tx) + tan(B_rx)),
    (r1 + d) * tan(B_tx), (d + r2) * tan(B_rx), omega)``.

    Parameters
    ----------
    r1 : number, sequence, numpy.ndarray, or Quantity
        Distance from the transmitter to the vegetation (m).
    r2 : number, sequence, numpy.ndarray, or Quantity
        Distance from the vegetation to the receiver (m).
    d : number, sequence, numpy.ndarray, or Quantity
        Depth of vegetation (m).
    B_tx : number, sequence, numpy.ndarray, or Quantity
        Transmitter antenna 3 dB beamwidth (deg).
    B_rx : number, sequence, numpy.ndarray, or Quantity
        Receiver antenna 3 dB beamwidth (deg).
    omega : number, sequence, numpy.ndarray, or Quantity
        Physical horizontal width of the vegetation (m).

    Returns
    -------
    W : Quantity
        Maximum effective coupling width within the vegetation (m).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833-2):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    ref_arg = r1
    for cand in (r1, r2, d, B_tx, B_rx, omega):
        if np.ndim(cand) > 0:
            ref_arg = cand
            break
    type_output = get_input_type(ref_arg)
    r1_m = prepare_quantity(r1, u.m, "Transmit distance r1")
    r2_m = prepare_quantity(r2, u.m, "Receive distance r2")
    d_m = prepare_quantity(d, u.m, "Vegetation depth")
    b_tx_deg = prepare_quantity(B_tx, u.deg, "Transmit 3 dB beamwidth")
    b_rx_deg = prepare_quantity(B_rx, u.deg, "Receive 3 dB beamwidth")
    omega_m = prepare_quantity(omega, u.m, "Physical vegetation width")
    val = __model.illumination_width(r1_m, r2_m, d_m, b_tx_deg, b_rx_deg, omega_m)
    return prepare_output_array(val, type_output) * u.m


def minimum_illumination_area(
    r1: NumberLike,
    r2: NumberLike,
    phi_T: NumberLike,
    phi_R: NumberLike,
    theta_T: NumberLike,
    theta_R: NumberLike,
    h_v: NumberLike,
    w_v: NumberLike,
) -> u.Quantity:
    """Compute the minimum illuminated vegetation area ``A_min`` per ITU-R P.833-3 and P.833-4.

    Implements Equation (8) of Recommendation ITU-R P.833-3 and P.833-4
    (Section 3.2):
    ``A_min = min(2*r1*tan(phi_T/2), 2*r2*tan(phi_R/2), h_v) * min(2*r1*tan(theta_T/2), 2*r2*tan(theta_R/2), w_v)``.

    Parameters
    ----------
    r1 : number, sequence, numpy.ndarray, or Quantity
        Distance from the transmit antenna to the front face of the vegetation (m).
    r2 : number, sequence, numpy.ndarray, or Quantity
        Distance from the rear face of the vegetation to the receive antenna (m).
    phi_T : number, sequence, numpy.ndarray, or Quantity
        Transmit antenna elevational 3 dB beamwidth (deg).
    phi_R : number, sequence, numpy.ndarray, or Quantity
        Receive antenna elevational 3 dB beamwidth (deg).
    theta_T : number, sequence, numpy.ndarray, or Quantity
        Transmit antenna azimuthal 3 dB beamwidth (deg).
    theta_R : number, sequence, numpy.ndarray, or Quantity
        Receive antenna azimuthal 3 dB beamwidth (deg).
    h_v : number, sequence, numpy.ndarray, or Quantity
        Physical height of the vegetation block (m).
    w_v : number, sequence, numpy.ndarray, or Quantity
        Physical width of the vegetation block (m).

    Returns
    -------
    A_min : Quantity
        Minimum illuminated vegetation area (m^2).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833-3 / P.833-4):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    ref_arg = r1
    for cand in (r1, r2, phi_T, phi_R, theta_T, theta_R, h_v, w_v):
        if np.ndim(cand) > 0:
            ref_arg = cand
            break
    type_output = get_input_type(ref_arg)
    r1_m = prepare_quantity(r1, u.m, "Transmit distance r1")
    r2_m = prepare_quantity(r2, u.m, "Receive distance r2")
    phi_t_deg = prepare_quantity(phi_T, u.deg, "Transmit elevation beamwidth")
    phi_r_deg = prepare_quantity(phi_R, u.deg, "Receive elevation beamwidth")
    theta_t_deg = prepare_quantity(theta_T, u.deg, "Transmit azimuth beamwidth")
    theta_r_deg = prepare_quantity(theta_R, u.deg, "Receive azimuth beamwidth")
    hv_m = prepare_quantity(h_v, u.m, "Vegetation height")
    wv_m = prepare_quantity(w_v, u.m, "Vegetation width")
    val = __model.minimum_illumination_area(r1_m, r2_m, phi_t_deg, phi_r_deg, theta_t_deg, theta_r_deg, hv_m, wv_m)
    return prepare_output_array(val, type_output) * (u.m**2)


def ret_vegetation_parameters(species: str, f: ScalarLike, in_leaf: bool = True) -> dict[str, Any]:
    """Look up Radiative Energy Transfer (RET) parameters from ITU-R P.833 (P.833-5 and later).

    Selects the exact or nearest tabulated frequency for the requested tree
    species and foliage state. Five European species are available in P.833-5,
    and twelve species (adding seven Korean species) in P.833-6 and later.

    Parameters
    ----------
    species : str
        Tree species name (P.833-5+: ``'london_plane'``, ``'silver_maple'``,
        ``'horse_chestnut'``, ``'common_lime'``, ``'sycamore_maple'``;
        P.833-6+: also ``'ginkgo'``, ``'japanese_cherry'``, ``'trident_maple'``,
        ``'korean_pine'``, ``'himalayan_cedar'``, ``'american_plane'``,
        ``'dawn_redwood'``).
    f : number or Quantity
        Frequency (GHz).
    in_leaf : bool, optional
        Foliage state (``True`` for in leaf, ``False`` for out of leaf).
        Default is ``True``.

    Returns
    -------
    params : dict
        Dictionary containing ``species``, ``in_leaf``, ``frequency_GHz``,
        ``alpha``, ``beta`` (deg), ``albedo``, ``sigma_tau``, ``lai``, and
        ``leaf_size_m``.

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    f_ghz = prepare_quantity(f, u.GHz, "Frequency")
    return __model.ret_vegetation_parameters(species, f_ghz, in_leaf=in_leaf)


def ret_scattered_attenuation(
    d: NumberLike,
    alpha: NumberLike,
    beta: NumberLike,
    albedo: NumberLike,
    sigma_tau: NumberLike,
    bw_3db: NumberLike,
    N: int = 11,
    M: int = 10,
) -> u.Quantity:
    """Compute the RET through-vegetation scattered attenuation ``L_scat``.

    Implements the Radiative Energy Transfer (RET) model in Recommendation
    ITU-R P.833 (P.833-5 and later, Section 3.2).

    Parameters
    ----------
    d : number, sequence, numpy.ndarray, or Quantity
        Distance into the vegetation (m).
    alpha : float
        Ratio of forward-scattered power to total scattered power.
    beta : number or Quantity
        Beamwidth of the phase function (deg).
    albedo : float
        Single-scattering albedo ``W`` in ``[0, 1)``.
    sigma_tau : float
        Combined absorption and scatter coefficient ``sigma_tau`` (1/m).
    bw_3db : number or Quantity
        3 dB beamwidth of the receiving antenna (deg).
    N : int, optional
        Odd quadrature order for the characteristic equation (recommended
        ``11 <= N <= 21``). Default is ``11``.
    M : int, optional
        Truncation order for the forward-scattered series. Default is ``10``.

    Returns
    -------
    L_scat : Quantity
        Attenuation due to scattering through vegetation (dB).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    type_output = get_input_type(d)
    d_m = prepare_quantity(d, u.m, "Vegetation depth")
    beta_deg = prepare_quantity(beta, u.deg, "Phase function beamwidth")
    sigma_inv_m = prepare_quantity(sigma_tau, 1 / u.m, "Combined absorption and scatter coefficient")
    bw_deg = prepare_quantity(bw_3db, u.deg, "Receive antenna 3 dB beamwidth")
    val = __model.ret_scattered_attenuation(d_m, alpha, beta_deg, albedo, sigma_inv_m, bw_deg, N=N, M=M)
    return prepare_output_array(val, type_output) * u.dB


def combine_single_tree_losses(
    L_sidea: NumberLike, L_sideb: NumberLike, L_top: NumberLike, L_ground: NumberLike, L_scat: NumberLike
) -> u.Quantity:
    """Combine diffracted, ground-reflected, and RET scattered loss components.

    Implements Section 3.2 of Recommendation ITU-R P.833 (P.833-5 and later).

    Parameters
    ----------
    L_sidea, L_sideb : number, sequence, numpy.ndarray, or Quantity
        Losses diffracted around the two sides of the vegetation (dB).
    L_top : number, sequence, numpy.ndarray, or Quantity
        Loss diffracted over the top of the vegetation (dB).
    L_ground : number, sequence, numpy.ndarray, or Quantity
        Ground-reflected wave loss (dB).
    L_scat : number, sequence, numpy.ndarray, or Quantity
        Through-vegetation scattered loss from RET (dB).

    Returns
    -------
    L_total : Quantity
        Combined total loss through and around the vegetation (dB).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    type_output = get_input_type(L_scat)
    vals = [
        prepare_quantity(L_sidea, u.dB, "Side-a diffraction loss"),
        prepare_quantity(L_sideb, u.dB, "Side-b diffraction loss"),
        prepare_quantity(L_top, u.dB, "Top diffraction loss"),
        prepare_quantity(L_ground, u.dB, "Ground-reflected loss"),
        prepare_quantity(L_scat, u.dB, "Scattered loss"),
    ]
    out = __model.combine_single_tree_losses(*vals)
    return prepare_output_array(out, type_output) * u.dB


def seasonal_60ghz_attenuation_cdf(x: NumberLike, tree_type: str, season: Season = "summer") -> Any:
    """Evaluate the Weibull attenuation CDF for single trees at 60.5 GHz.

    Implements Equation (55) and Table 11 of Recommendation ITU-R P.833-10
    (Section 3.2.3, available in ITU-R P.833-10 and later).

    Parameters
    ----------
    x : number, sequence, numpy.ndarray, or Quantity
        Attenuation threshold (dB).
    tree_type : str
        Tree species from Table 11 (summer: ``'european_nettle'``, ``'birch'``,
        ``'english_oak'``, ``'southern_magnolia'``, ``'santa_maria'``,
        ``'white_ash'``, ``'serbian_spruce'``; winter: ``'european_nettle'``,
        ``'birch'``, ``'english_oak'``).
    season : {'summer', 'winter'}, optional
        Season scenario. Default is ``'summer'``.

    Returns
    -------
    F : numpy.ndarray or float
        Cumulative probability ``F(x | a, b)`` in ``[0, 1]``.

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833-10):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    type_output = get_input_type(x)
    x_db = prepare_quantity(x, u.dB, "Attenuation")
    val = __model.seasonal_60ghz_attenuation_cdf(x_db, tree_type, season=season)
    return prepare_output_array(val, type_output)


def seasonal_60ghz_angle_of_arrival_cdf(x: NumberLike, tree_type: str, season: Season = "summer") -> Any:
    """Evaluate the Normal CDF of scattered angle-of-arrival through single trees at 60.5 GHz.

    Implements Equation (56) and Table 12 of Recommendation ITU-R P.833-10
    (Section 3.2.3, available in ITU-R P.833-10 and later).

    Parameters
    ----------
    x : number, sequence, numpy.ndarray, or Quantity
        Scattered angle-of-arrival threshold (deg).
    tree_type : str
        Tree species from Table 12.
    season : {'summer', 'winter'}, optional
        Season scenario. Default is ``'summer'``.

    Returns
    -------
    F : numpy.ndarray or float
        Cumulative probability ``F(x | mu, sigma)`` in ``[0, 1]``.

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833-10):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    type_output = get_input_type(x)
    x_deg = prepare_quantity(x, u.deg, "Angle of arrival")
    val = __model.seasonal_60ghz_angle_of_arrival_cdf(x_deg, tree_type, season=season)
    return prepare_output_array(val, type_output)


def wind_fade_std(v: NumberLike) -> u.Quantity:
    """Compute standard deviation of wind-induced signal fades through vegetation.

    Implements Section 5 of Recommendation ITU-R P.833 (P.833-5 and later):
    ``sigma = v / 4`` (dB) where ``v`` is the wind speed in m/s.

    Parameters
    ----------
    v : number, sequence, numpy.ndarray, or Quantity
        Wind speed (m/s).

    Returns
    -------
    sigma : Quantity
        Standard deviation of signal amplitude fluctuations (dB).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    type_output = get_input_type(v)
    v_ms = prepare_quantity(v, u.m / u.s, "Wind speed")
    val = __model.wind_fade_std(v_ms)
    return prepare_output_array(val, type_output) * u.dB


def vegetation_delay_spread(species: str) -> tuple[u.Quantity, u.Quantity]:
    """Return measured 3.5 GHz vegetation depth and delay spread from ITU-R P.833 Section 6.

    Available in ITU-R P.833-6 and later (Table 7/8/10/14).

    Parameters
    ----------
    species : str
        Tree species (``'ginkgo'``, ``'japanese_cherry'``, ``'trident_maple'``,
        ``'korean_pine'``, ``'himalayan_cedar'``, ``'american_plane'``,
        ``'dawn_redwood'``).

    Returns
    -------
    depth : Quantity
        Measured vegetation depth (m).
    delay_spread : Quantity
        Measured RMS delay spread (ns).

    References
    ----------
    [1] Attenuation in vegetation (Recommendation ITU-R P.833):
    https://www.itu.int/rec/R-REC-P.833/en
    """
    depth_m, delay_ns = __model.vegetation_delay_spread(species)
    return depth_m * u.m, delay_ns * u.ns
