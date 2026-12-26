from __future__ import annotations

import numpy as np
from astropy import units as u
from scipy.special import erfinv

from itur._typing import NumberLike
from itur.utils import get_input_type, prepare_input_array, prepare_output_array, prepare_quantity

_CLUTTER_TYPE_MAP = {
    1: (1, 10.0),
    2: (2, 10.0),
    3: (3, 10.0),
    4: (4, 15.0),
    5: (5, 20.0),
    "water": (1, 10.0),
    "water/sea": (1, 10.0),
    "sea": (1, 10.0),
    "open": (2, 10.0),
    "rural": (2, 10.0),
    "open/rural": (2, 10.0),
    "suburban": (3, 10.0),
    "urban": (4, 15.0),
    "trees": (4, 15.0),
    "forest": (4, 15.0),
    "urban/trees/forest": (4, 15.0),
    "dense_urban": (5, 20.0),
    "dense urban": (5, 20.0),
}

_HM_SCENARIO_MAP = {
    "low-rise": 5.0,
    "low_rise": 5.0,
    "mid-rise": 15.0,
    "mid_rise": 15.0,
    "high-rise": 25.0,
    "high_rise": 25.0,
}


def _resolve_clutter_type(clutter_type):
    if isinstance(clutter_type, str):
        key = clutter_type.strip().lower()
    elif isinstance(clutter_type, (int, np.integer)) and not isinstance(clutter_type, bool):
        key = int(clutter_type)
    else:
        raise TypeError(
            f"Invalid clutter_type {clutter_type!r}. Expected an integer 1-5 or one of "
            "'water/sea', 'open/rural', 'suburban', 'urban/trees/forest', 'dense urban'."
        )
    if key not in _CLUTTER_TYPE_MAP:
        raise ValueError(
            f"Invalid clutter_type {clutter_type!r}. Expected an integer 1-5 or one of "
            "'water/sea', 'open/rural', 'suburban', 'urban/trees/forest', 'dense urban'."
        )
    return _CLUTTER_TYPE_MAP[key]


def _resolve_median_clutter_height(h_m):
    if isinstance(h_m, str):
        key = h_m.strip().lower()
        if key not in _HM_SCENARIO_MAP:
            raise ValueError(
                f"Invalid clutter scenario {h_m!r}. Expected a height in metres or one of 'low-rise', 'mid-rise', 'high-rise'."
            )
        return _HM_SCENARIO_MAP[key]
    return prepare_quantity(h_m, u.m, "Median clutter height")


class __ITU2108__:
    """Class to model the ITU-R P.2108 recommendation.

    Prediction of clutter loss.

    Available versions:

       * P.2108-2 (2026-11) (Current version)
       * P.2108-1 (2021-09) (Superseded)
       * P.2108-0 (2017-06) (Superseded)
    """

    def __init__(self, version=2):
        if version == 2:
            self.instance = _ITU2108_2()
        elif version == 1:
            self.instance = _ITU2108_1()
        elif version == 0:
            self.instance = _ITU2108_0()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.2108 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def clutter_loss_height_gain(self, f, h, clutter_code, R, w_s):
        return self.instance.clutter_loss_height_gain(f, h, clutter_code, R, w_s)

    def clutter_loss_terrestrial(self, f, d, p):
        return self.instance.clutter_loss_terrestrial(f, d, p)

    def los_probability(self, el, h, h_m):
        return self.instance.los_probability(el, h, h_m)

    def fresnel_clearance_probability(self, f, el, h, h_m):
        return self.instance.fresnel_clearance_probability(f, el, h, h_m)

    def clutter_loss_earth_space(self, f, el, p, h, h_m):
        return self.instance.clutter_loss_earth_space(f, el, p, h, h_m)


class _ITU2108_1:
    """Implementation of Recommendation ITU-R P.2108-1 (2021-09)."""

    def __init__(self):
        self.__version__ = 1
        self.year = 2021
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.2108-1-202109-S/en"

    @staticmethod
    def clutter_loss_height_gain(f, h, clutter_code, R, w_s):
        """Annex 1 §3.1 height gain terminal correction model (Eqs. 1-2)."""
        f = np.asarray(f, dtype=float)
        h = np.asarray(h, dtype=float)
        R = np.asarray(R, dtype=float)
        w_s = np.asarray(w_s, dtype=float)

        h_dif = np.maximum(R - h, 0.0)
        K_nu = 0.342 * np.sqrt(f)
        K_h2 = 21.8 + 6.2 * np.log10(f)
        theta_c = np.rad2deg(np.arctan2(h_dif, w_s))
        nu = K_nu * np.sqrt(h_dif * theta_c)

        with np.errstate(divide="ignore", invalid="ignore"):
            if clutter_code in (1, 2):
                ah_below = -K_h2 * np.log10(h / R)
            else:
                v_term = nu - 0.1
                J_nu = np.where(nu <= -0.78, 0.0, 6.9 + 20.0 * np.log10(np.sqrt(v_term**2 + 1.0) + v_term))
                ah_below = J_nu - 6.03

        return np.where(h >= R, 0.0, ah_below)

    @staticmethod
    def clutter_loss_terrestrial(f, d, p):
        """Annex 1 §3.2 statistical clutter loss model for terrestrial paths (Eqs. 3-6)."""
        f = np.asarray(f, dtype=float)
        d = np.asarray(d, dtype=float)
        p = np.asarray(p, dtype=float)

        ln10 = np.log(10.0)
        sigma_l = 4.0
        sigma_s = 6.0
        q_inv = np.sqrt(2.0) * erfinv(1.0 - 2.0 * p / 100.0)

        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            L_l = -2.0 * np.logaddexp((-5.0 * np.log10(f) - 12.5) * ln10, -16.5 * ln10) / ln10

            def _eval_at_d(d_val):
                L_s = 32.98 + 23.9 * np.log10(d_val) + 3.0 * np.log10(f)
                a = -0.2 * L_l
                b = -0.2 * L_s
                m = np.maximum(a, b)
                u_l = np.where(a == m, 1.0, 10.0 ** (a - m))
                u_s = np.where(b == m, 1.0, 10.0 ** (b - m))
                u_sum = u_l + u_s
                sigma_cb = np.sqrt((sigma_l**2 * u_l + sigma_s**2 * u_s) / u_sum)
                return -5.0 * (m + np.log10(u_sum)) - sigma_cb * q_inv

            L_ctt = _eval_at_d(d)
            L_ctt_max = _eval_at_d(2.0)
            return np.minimum(L_ctt, L_ctt_max)

    @staticmethod
    def los_probability(el, h, h_m):
        raise NotImplementedError("LoS probability is defined starting in ITU-R P.2108-2.")

    @staticmethod
    def fresnel_clearance_probability(f, el, h, h_m):
        raise NotImplementedError("Fresnel clearance probability is defined starting in ITU-R P.2108-2.")

    @staticmethod
    def clutter_loss_earth_space(f, el, p, h, h_m):
        """Annex 1 §3.3 Earth-space statistical clutter loss model (P.2108-0 / P.2108-1)."""
        f = np.asarray(f, dtype=float)
        el = np.asarray(el, dtype=float)
        p = np.asarray(p, dtype=float)

        K_1 = 93.0 * (f**0.175)
        A_1 = 0.05
        angle_rad = A_1 * (1.0 - el / 90.0) + np.pi * el / 180.0
        q_inv = np.sqrt(2.0) * erfinv(1.0 - 2.0 * p / 100.0)
        base = -K_1 * np.log(1.0 - p / 100.0) / np.tan(angle_rad)
        return (base ** (0.5 * (90.0 - el) / 90.0)) - 1.0 - 0.6 * q_inv


class _ITU2108_0(_ITU2108_1):
    """Implementation of Recommendation ITU-R P.2108-0 (2017-06)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 0
        self.year = 2017
        self.month = 6
        self.link = "https://www.itu.int/rec/R-REC-P.2108-0-201706-S/en"

    @staticmethod
    def clutter_loss_terrestrial(f, d, p):
        """Annex 1 §3.2 statistical clutter loss model for terrestrial paths (Eqs. 3-5)."""
        f = np.asarray(f, dtype=float)
        d = np.asarray(d, dtype=float)
        p = np.asarray(p, dtype=float)

        L_l = 23.5 + 9.6 * np.log10(f)
        L_s = 32.98 + 23.9 * np.log10(d) + 3.0 * np.log10(f)
        q_inv = np.sqrt(2.0) * erfinv(1.0 - 2.0 * p / 100.0)
        return -5.0 * np.log10(10.0 ** (-0.2 * L_l) + 10.0 ** (-0.2 * L_s)) - 6.0 * q_inv


class _ITU2108_2(_ITU2108_1):
    """Implementation of Recommendation ITU-R P.2108-2 (2026-11)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 2
        self.year = 2026
        self.month = 11
        self.link = "https://www.itu.int/rec/R-REC-P.2108-2-202611-I/en"

    @staticmethod
    def _table7_params(h_m):
        low = h_m <= 8.0
        mid = (h_m > 8.0) & (h_m <= 20.0)
        is_nan = np.isnan(h_m)

        def _sel(v_low, v_mid, v_high):
            return np.where(is_nan, np.nan, np.where(low, v_low, np.where(mid, v_mid, v_high)))

        ak = _sel(4.9, -2.6, 2.4)
        bk = _sel(6.7, 6.6, 7.0)
        ck = _sel(2.6, 2.0, 1.0)
        aC = _sel(0.19, 0.42, 0.19)
        bC = _sel(0.0, -6.7, -2.7)
        aV = _sel(1.4, 0.15, 0.15)
        bV = _sel(74.0, 97.0, 98.0)
        return ak, bk, ck, aC, bC, aV, bV

    @staticmethod
    def _table8_params(h_m):
        low = h_m <= 8.0
        mid = (h_m > 8.0) & (h_m <= 20.0)
        is_nan = np.isnan(h_m)

        def _sel(v_low, v_mid, v_high):
            return np.where(is_nan, np.nan, np.where(low, v_low, np.where(mid, v_mid, v_high)))

        akp = _sel(6.0, 3.6, 5.0)
        bkp = _sel(0.07, 0.05, 0.003)
        aCp = _sel(0.15, 0.17, 0.17)
        bC1p = _sel(5.4, 13.0, 32.6)
        bC2p = _sel(-0.3, -0.2, 0.012)
        bC3p = _sel(3.2, 3.7, -23.9)
        bC4p = _sel(0.07, 0.05, -0.07)
        cCp = _sel(-27.0, -41.0, -41.0)
        aVp = _sel(1.6, 1.0, 1.0)
        bVp = _sel(-17.0, -21.0, -18.0)
        return akp, bkp, aCp, bC1p, bC2p, bC3p, bC4p, cCp, aVp, bVp

    def los_probability(self, el, h, h_m):
        """Annex 1 §3.3.2 LoS probability p_LoS (%) (Eqs. 7-8, Table 7)."""
        el = np.asarray(el, dtype=float)
        h = np.asarray(h, dtype=float)
        h_m = np.asarray(h_m, dtype=float)

        ak, bk, ck, aC, bC, aV, bV = self._table7_params(h_m)
        V_max = np.minimum(aV * h + bV, 100.0)
        C_e = aC * h + bC
        k = ((h + ak) / bk) ** ck

        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            ratio_exp = (1.0 - np.exp(-k * (el + C_e) / 90.0)) / (1.0 - np.exp(-k * (90.0 + C_e) / 90.0))
            ratio_lin = (el + C_e) / (90.0 + C_e)
            p_los = np.clip(V_max * np.where(np.abs(k) >= 1e-6, ratio_exp, ratio_lin), 0.0, 100.0)
        return p_los

    def _fresnel_clearance_given_los(self, f, el, h, h_m):
        """Annex 1 §3.3.2 conditional Fresnel clearance probability p_{FcLoS|LoS} (%) (Eqs. 9-10)."""
        akp, bkp, aCp, bC1p, bC2p, bC3p, bC4p, cCp, aVp, bVp = self._table8_params(h_m)
        V_max_p = np.minimum(aVp * h + bVp, 0.0) * (f ** (-0.55)) + 100.0

        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            C_e_p = ((f * 1e9) ** aCp) + bC1p * np.exp(bC2p * h) + bC3p * np.exp(bC4p * h) + cCp
            k_p = akp * np.exp(bkp * h)
            ratio_exp = (1.0 - np.exp(-k_p * (el + C_e_p) / 90.0)) / (1.0 - np.exp(-k_p * (90.0 + C_e_p) / 90.0))
            ratio_lin = (el + C_e_p) / (90.0 + C_e_p)
            p_fc_given_los = np.clip(V_max_p * np.where(np.abs(k_p) >= 1e-6, ratio_exp, ratio_lin), 0.0, 100.0)
        return p_fc_given_los

    def fresnel_clearance_probability(self, f, el, h, h_m):
        """Annex 1 §3.3.2 Fresnel zone clearance probability p_FcLoS (%) (Eq. 11)."""
        f = np.asarray(f, dtype=float)
        el = np.asarray(el, dtype=float)
        h = np.asarray(h, dtype=float)
        h_m = np.asarray(h_m, dtype=float)
        p_los = self.los_probability(el, h, h_m)
        p_fc_given_los = self._fresnel_clearance_given_los(f, el, h, h_m)
        return p_los * p_fc_given_los / 100.0

    def clutter_loss_earth_space(self, f, el, p, h, h_m):
        """Annex 1 §3.3 Earth-space and aeronautical clutter loss L_ces (dB) (Eqs. 7-16)."""
        f = np.asarray(f, dtype=float)
        el = np.asarray(el, dtype=float)
        p = np.asarray(p, dtype=float)
        h = np.asarray(h, dtype=float)
        h_m = np.asarray(h_m, dtype=float)

        p_los = self.los_probability(el, h, h_m)
        p_fc_given_los = self._fresnel_clearance_given_los(f, el, h, h_m)
        p_fclos = p_los * p_fc_given_los / 100.0

        # NLoS branch (p > p_LoS), Eqs. (12)-(13), Table 9
        alpha1, alpha2 = 8.54, 0.056
        beta1, beta2 = 17.57, 6.32
        gamma1, gamma2 = 0.63, 0.19
        log_el = np.log(1.0 + (90.0 - el) / 90.0)
        mu = alpha1 + beta1 * log_el + (f**gamma1)
        sigma = alpha2 + beta2 * log_el + (f**gamma2)

        with np.errstate(divide="ignore", invalid="ignore"):
            pp = np.where(p > p_los, (p - p_los) / (100.0 - p_los), 0.5)
            finv = np.sqrt(2.0) * erfinv(2.0 * pp - 1.0)
            l_nlos = np.maximum(mu + sigma * finv, 6.0)

            # FcLoS branch (0 < p <= p_FcLoS), Eq. (15), Table 10
            ratio_fc = np.where((p_fclos > 0.0) & (p >= 0.0), p / p_fclos, 0.0)
            l_fclos = -3.542 * np.exp(-155.1 * ratio_fc) - 1.06 * np.exp(-6.342 * ratio_fc)

            # FoLoS branch (p_FcLoS < p <= p_LoS), Eq. (14)
            l_folos = 6.0 * (p - p_fclos) / (p_los - p_fclos)

        l_ces = np.where(p > p_los, l_nlos, np.where(p <= p_fclos, l_fclos, l_folos))
        return np.where((p < 0.0) | (p > 100.0) | np.isnan(p), np.nan, l_ces)


__model = __ITU2108__()


def change_version(new_version: int) -> None:
    """Change the version of the ITU-R P.2108 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 2: Activates Recommendation ITU-R P.2108-2 (2026-11) (Current version)
          * 1: Activates Recommendation ITU-R P.2108-1 (2021-09) (Superseded)
          * 0: Activates Recommendation ITU-R P.2108-0 (2017-06) (Superseded)
    """
    global __model
    __model = __ITU2108__(new_version)


def get_version() -> int:
    """Obtain the version of the ITU-R P.2108 recommendation currently being used.

    Returns
    -------
    version : int
        The version of the ITU-R P.2108 recommendation being used.
    """
    return __model.__version__


def clutter_loss_height_gain(
    f: NumberLike, h: NumberLike, clutter_type: int | str = "suburban", R: NumberLike | None = None, w_s: NumberLike = 27.0
) -> u.Quantity:
    """Compute height-gain terminal clutter loss (ITU-R P.2108 Annex 1 §3.1).

    Applicable for frequencies from 30 MHz to 3 GHz.

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz).
    h : number, sequence, numpy.ndarray, or Quantity
        Antenna height above ground (m).
    clutter_type : int or str, optional
        Clutter environment category from Table 3:
        ``1`` / ``'water/sea'``, ``2`` / ``'open/rural'``, ``3`` / ``'suburban'``,
        ``4`` / ``'urban/trees/forest'``, or ``5`` / ``'dense urban'``.
        Default is ``'suburban'``.
    R : number, sequence, numpy.ndarray, or Quantity, optional
        Representative clutter height (m). If ``None``, uses the Table 3
        default for ``clutter_type``.
    w_s : number, sequence, numpy.ndarray, or Quantity, optional
        Street width parameter (m). Default is 27 m.

    Returns
    -------
    A_h : Quantity
        Additional clutter loss ``A_h`` (dB).

    References
    ----------
    [1] Prediction of clutter loss:
    https://www.itu.int/rec/R-REC-P.2108/en
    """
    clutter_code, default_R = _resolve_clutter_type(clutter_type)
    type_output = get_input_type(f)
    if type_output in (float, int):
        type_output = get_input_type(h)

    f = prepare_quantity(f, u.GHz, "Frequency")
    h = prepare_quantity(h, u.m, "Antenna height")
    R_val = default_R if R is None else prepare_quantity(R, u.m, "Representative clutter height")
    w_s = prepare_quantity(w_s, u.m, "Street width")
    val = __model.clutter_loss_height_gain(f, h, clutter_code, R_val, w_s)
    return prepare_output_array(val, type_output) * u.dB


def clutter_loss_terrestrial(f: NumberLike, d: NumberLike, p: NumberLike) -> u.Quantity:
    """Compute statistical clutter loss for terrestrial paths (ITU-R P.2108 Annex 1 §3.2).

    For ITU-R P.2108-1 and P.2108-2, applicable for frequencies from 0.5 GHz to
    67 GHz, path lengths ``d >= 0.25 km`` (single-end) or ``d >= 1.0 km`` (both
    ends), and percentage of locations ``0 < p < 100``, with loss capped at
    ``d = 2 km``.

    For ITU-R P.2108-0 (via ``change_version(0)``), applicable for frequencies
    from 2 GHz to 67 GHz using the constant-standard-deviation (6 dB) model
    without the 2 km distance cap (Eqs. 3-5).

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz).
    d : number, sequence, numpy.ndarray, or Quantity
        Path distance (km).
    p : number, sequence, or numpy.ndarray
        Percentage of locations not exceeded (%). Must satisfy ``0 < p < 100``.

    Returns
    -------
    L_ctt : Quantity
        Clutter loss not exceeded for ``p`` % of locations (dB).

    References
    ----------
    [1] Prediction of clutter loss:
    https://www.itu.int/rec/R-REC-P.2108/en
    """
    type_output = get_input_type(f)
    if type_output in (float, int):
        type_output = get_input_type(d)
    if type_output in (float, int):
        type_output = get_input_type(p)

    f = prepare_quantity(f, u.GHz, "Frequency")
    d = prepare_quantity(d, u.km, "Distance")
    p = prepare_input_array(p)
    val = __model.clutter_loss_terrestrial(f, d, p)
    return prepare_output_array(val, type_output) * u.dB


def los_probability(el: NumberLike, h: NumberLike = 1.5, h_m: NumberLike | str = 15.0) -> u.Quantity:
    """Compute Earth-space / aeronautical LoS probability (ITU-R P.2108-2 §3.3.2).

    Parameters
    ----------
    el : number, sequence, numpy.ndarray, or Quantity
        Elevation angle (deg), ``0 <= el <= 90``.
    h : number, sequence, numpy.ndarray, or Quantity, optional
        Ground station antenna height above ground (m), ``h >= 1``. Default is 1.5 m.
    h_m : number, sequence, numpy.ndarray, Quantity, or str, optional
        Median clutter height (m), or scenario name ``'low-rise'`` (<= 8 m),
        ``'mid-rise'`` (8-20 m), or ``'high-rise'`` (> 20 m). Default is 15.0 m.

    Returns
    -------
    p_LoS : Quantity
        Line-of-sight probability (%).

    References
    ----------
    [1] Prediction of clutter loss:
    https://www.itu.int/rec/R-REC-P.2108/en
    """
    type_output = get_input_type(el)
    if type_output in (float, int):
        type_output = get_input_type(h)

    el = prepare_quantity(el, u.deg, "Elevation angle")
    h = prepare_quantity(h, u.m, "Ground station height")
    h_m_val = _resolve_median_clutter_height(h_m)
    val = __model.los_probability(el, h, h_m_val)
    return prepare_output_array(val, type_output) * u.pct


def fresnel_clearance_probability(
    f: NumberLike, el: NumberLike, h: NumberLike = 1.5, h_m: NumberLike | str = 15.0
) -> u.Quantity:
    """Compute Fresnel zone clearance probability (ITU-R P.2108-2 §3.3.2).

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz), ``0.5 <= f <= 100``.
    el : number, sequence, numpy.ndarray, or Quantity
        Elevation angle (deg), ``0 <= el <= 90``.
    h : number, sequence, numpy.ndarray, or Quantity, optional
        Ground station antenna height above ground (m), ``h >= 1``. Default is 1.5 m.
    h_m : number, sequence, numpy.ndarray, Quantity, or str, optional
        Median clutter height (m), or scenario name ``'low-rise'``,
        ``'mid-rise'``, or ``'high-rise'``. Default is 15.0 m.

    Returns
    -------
    p_FcLoS : Quantity
        Probability of Fresnel-clear line-of-sight (%).

    References
    ----------
    [1] Prediction of clutter loss:
    https://www.itu.int/rec/R-REC-P.2108/en
    """
    type_output = get_input_type(f)
    if type_output in (float, int):
        type_output = get_input_type(el)
    if type_output in (float, int):
        type_output = get_input_type(h)

    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    h = prepare_quantity(h, u.m, "Ground station height")
    h_m_val = _resolve_median_clutter_height(h_m)
    val = __model.fresnel_clearance_probability(f, el, h, h_m_val)
    return prepare_output_array(val, type_output) * u.pct


def clutter_loss_earth_space(
    f: NumberLike, el: NumberLike, p: NumberLike, h: NumberLike = 1.5, h_m: NumberLike | str = 15.0
) -> u.Quantity:
    """Compute Earth-space and aeronautical statistical clutter loss (ITU-R P.2108 §3.3).

    For ITU-R P.2108-2 (default), applicable for frequencies from 0.5 GHz to
    100 GHz, elevation angles from 0 to 90 deg, percentage of locations
    ``0 < p < 100``, ground station height ``h >= 1 m``, and clutter scenarios
    low-rise (``h_m <= 8 m``), mid-rise (``8 < h_m <= 20 m``), and high-rise
    (``h_m > 20 m``).

    For ITU-R P.2108-0 and P.2108-1 (via ``change_version(0)`` or
    ``change_version(1)``), ``h`` and ``h_m`` are unused and the
    recommendation's §3.3 closed-form model (10-100 GHz) is evaluated.

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz).
    el : number, sequence, numpy.ndarray, or Quantity
        Elevation angle (deg).
    p : number, sequence, or numpy.ndarray
        Percentage of locations not exceeded (%). Must satisfy ``0 < p < 100``.
    h : number, sequence, numpy.ndarray, or Quantity, optional
        Ground station antenna height above ground (m). Default is 1.5 m.
    h_m : number, sequence, numpy.ndarray, Quantity, or str, optional
        Median clutter height (m), or scenario name ``'low-rise'``,
        ``'mid-rise'``, or ``'high-rise'``. Default is 15.0 m.

    Returns
    -------
    L_ces : Quantity
        Clutter loss not exceeded for ``p`` % of locations (dB).

    References
    ----------
    [1] Prediction of clutter loss:
    https://www.itu.int/rec/R-REC-P.2108/en
    """
    type_output = get_input_type(f)
    if type_output in (float, int):
        type_output = get_input_type(el)
    if type_output in (float, int):
        type_output = get_input_type(p)
    if type_output in (float, int):
        type_output = get_input_type(h)

    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    p = prepare_input_array(p)
    h = prepare_quantity(h, u.m, "Ground station height")
    h_m_val = _resolve_median_clutter_height(h_m)
    val = __model.clutter_loss_earth_space(f, el, p, h, h_m_val)
    return prepare_output_array(val, type_output) * u.dB
