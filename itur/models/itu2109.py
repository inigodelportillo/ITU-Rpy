from __future__ import annotations

import warnings

import numpy as np
from astropy import units as u
from scipy.special import erfinv

from itur._typing import NumberLike
from itur.utils import get_input_type, prepare_output_array, prepare_quantity

_BUILDING_TYPE_ALIASES = {
    "traditional": "traditional",
    "trad": "traditional",
    "thermally-efficient": "thermally-efficient",
    "thermally_efficient": "thermally-efficient",
    "thermally efficient": "thermally-efficient",
    "te": "thermally-efficient",
}

# Table 1 of Recommendation ITU-R P.2109-0/1/2: (r, s, t, u, v, w, x, y, z)
_TABLE_1_COEFFS = {
    "traditional": (12.64, 3.72, 0.96, 9.6, 2.0, 9.1, -3.0, 4.5, -2.0),
    "thermally-efficient": (28.19, -3.00, 8.48, 13.5, 3.8, 27.8, -2.9, 9.4, -2.1),
}


def _resolve_building_type(building_type):
    if not isinstance(building_type, str):
        raise TypeError(f"Invalid building_type {building_type!r}. Expected 'traditional' or 'thermally-efficient'.")
    key = building_type.strip().lower()
    if key not in _BUILDING_TYPE_ALIASES:
        raise ValueError(f"Invalid building_type {building_type!r}. Expected 'traditional' or 'thermally-efficient'.")
    return _BUILDING_TYPE_ALIASES[key]


class __ITU2109__:
    """Class to model the ITU-R P.2109 recommendation.

    Prediction of building entry loss.

    Available versions:

       * P.2109-2 (2023-08) (Current version)
       * P.2109-1 (2019-08) (Superseded)
       * P.2109-0 (2017-06) (Superseded)
    """

    def __init__(self, version=2):
        if isinstance(version, bool) or not isinstance(version, (int, np.integer)):
            raise TypeError(f"Version {version!r} must be an integer (0, 1, or 2).")
        if version == 2:
            self.instance = _ITU2109_2()
        elif version == 1:
            self.instance = _ITU2109_1()
        elif version == 0:
            self.instance = _ITU2109_0()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.2109 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def building_entry_loss(self, f, el, p, building_type):
        return self.instance.building_entry_loss(f, el, p, building_type)


class _ITU2109_2:
    """Implementation of Recommendation ITU-R P.2109-2 (2023-08)."""

    def __init__(self):
        self.__version__ = 2
        self.year = 2023
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.2109-2-202308-I/en"

    @staticmethod
    def building_entry_loss(f, el, p, building_type):
        """Annex 1 §3 building entry loss model (Eqs. 1-10, Table 1)."""
        if f is None:
            raise TypeError("Frequency 'f' must not be None.")
        if el is None:
            raise TypeError("Elevation angle 'el' must not be None.")
        if p is None:
            raise TypeError("Probability 'p' must not be None.")

        f = np.asarray(f, dtype=float)
        el = np.asarray(el, dtype=float)
        p = np.asarray(p, dtype=float)

        if np.any(~np.isfinite(f) | (f <= 0.0)):
            raise ValueError("Frequency 'f' must be finite and strictly positive (GHz).")
        if np.any(~np.isfinite(el)):
            raise ValueError("Elevation angle 'el' must be finite (deg).")
        if np.any(~np.isfinite(p) | (p <= 0.0) | (p >= 100.0)):
            raise ValueError("Probability 'p' must be finite and lie strictly between 0 and 100 (%).")

        r_c, s_c, t_c, u_c, v_c, w_c, x_c, y_c, z_c = _TABLE_1_COEFFS[building_type]
        log_f = np.log10(f)

        L_h = r_c + s_c * log_f + t_c * (log_f**2)  # Eq. (9)
        L_e = 0.212 * np.abs(el)  # Eq. (10)
        mu_1 = L_h + L_e  # Eq. (5)
        mu_2 = w_c + x_c * log_f  # Eq. (6)
        sigma_1 = u_c + v_c * log_f  # Eq. (7)
        sigma_2 = y_c + z_c * log_f  # Eq. (8)

        if np.any((sigma_1 <= 0.0) | (sigma_2 <= 0.0)):
            warnings.warn(
                "Recommendation ITU-R P.2109 is only applicable for frequencies "
                "between about 0.08 GHz and 100 GHz; extrapolated frequency yields "
                "non-positive sigma_1 or sigma_2 in Eqs. (7)-(8), so monotonicity "
                "in probability 'p' is not preserved.",
                RuntimeWarning,
                stacklevel=3,
            )
        elif np.any((f < 0.08) | (f > 100.0)):
            warnings.warn(
                "Recommendation ITU-R P.2109 is only applicable for frequencies between about 0.08 GHz and 100 GHz.",
                RuntimeWarning,
                stacklevel=3,
            )

        P = p / 100.0
        F_inv = np.sqrt(2.0) * erfinv(2.0 * P - 1.0)
        A = F_inv * sigma_1 + mu_1  # Eq. (2)
        B = F_inv * sigma_2 + mu_2  # Eq. (3)
        C = -3.0  # Eq. (4)

        # Overflow-safe evaluation of 10 * log10(10**(0.1*A) + 10**(0.1*B) + 10**(0.1*C))
        a_exp = 0.1 * A
        b_exp = 0.1 * B
        c_exp = 0.1 * C
        m = np.maximum(np.maximum(a_exp, b_exp), c_exp)
        return 10.0 * (m + np.log10(10.0 ** (a_exp - m) + 10.0 ** (b_exp - m) + 10.0 ** (c_exp - m)))


class _ITU2109_1(_ITU2109_2):
    """Implementation of Recommendation ITU-R P.2109-1 (2019-08).

    Annex 1 §3 Eqs. (1)-(10) and Table 1 are identical to ITU-R P.2109-2
    (P.2109-2 only added informative Annex 2 on measurement methodology).
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 1
        self.year = 2019
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.2109-1-201908-S/en"


class _ITU2109_0(_ITU2109_1):
    """Implementation of Recommendation ITU-R P.2109-0 (2017-06).

    Annex 1 §3 Eqs. (1)-(10) and Table 1 are identical to ITU-R P.2109-1 and
    ITU-R P.2109-2 (P.2109-1 only added editorial notes, renamed L_BEL(P) to
    L_BEL^omni(P), and updated Fig. 1 / added Fig. 2).
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 0
        self.year = 2017
        self.month = 6
        self.link = "https://www.itu.int/rec/R-REC-P.2109-0-201706-S/en"


__model = __ITU2109__()


def change_version(new_version: int) -> None:
    """Change the version of the ITU-R P.2109 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 2: Activates Recommendation ITU-R P.2109-2 (2023-08) (Current version)
          * 1: Activates Recommendation ITU-R P.2109-1 (2019-08) (Superseded)
          * 0: Activates Recommendation ITU-R P.2109-0 (2017-06) (Superseded)
    """
    global __model
    __model = __ITU2109__(new_version)


def get_version() -> int:
    """Obtain the version of the ITU-R P.2109 recommendation currently being used.

    Returns
    -------
    version : int
        The version of the ITU-R P.2109 recommendation being used.
    """
    return __model.__version__


def building_entry_loss(
    f: NumberLike, el: NumberLike = 0.0, p: NumberLike = 50.0, building_type: str = "traditional"
) -> u.Quantity:
    """Compute building entry loss not exceeded for probability ``p`` (ITU-R P.2109).

    Applicable for frequencies between about 80 MHz and 100 GHz and
    probabilities ``0 < p < 100`` (%).

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz).
    el : number, sequence, numpy.ndarray, or Quantity, optional
        Elevation angle of the path at the building facade (deg).
        Default is 0.0 deg (horizontal incidence).
    p : number, sequence, numpy.ndarray, or Quantity, optional
        Percentage probability that the building entry loss is not exceeded
        (%, ``0 < p < 100``). Default is 50.0% (median). Dimensionless
        ``Quantity`` values (e.g. ``0.5 * u.one``) are automatically
        converted to percentage.
    building_type : str, optional
        Building thermal classification: ``'traditional'`` or
        ``'thermally-efficient'``. Default is ``'traditional'``.

    Returns
    -------
    L_BEL : Quantity
        Building entry loss not exceeded for probability ``p`` (dB).

    References
    ----------
    [1] Prediction of building entry loss:
    https://www.itu.int/rec/R-REC-P.2109/en
    """
    btype = _resolve_building_type(building_type)
    type_output = get_input_type(f)
    if type_output in (float, int):
        type_output = get_input_type(el)
    if type_output in (float, int):
        type_output = get_input_type(p)

    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    p = prepare_quantity(p, u.pct, "Probability")
    val = __model.building_entry_loss(f, el, p, btype)
    return prepare_output_array(val, type_output) * u.dB
