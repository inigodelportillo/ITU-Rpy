from __future__ import annotations

import numpy as np
from astropy import units as u

from itur._typing import NumberLike, ScalarLike
from itur.utils import get_input_type, prepare_output_array, prepare_quantity

# Table 1 of Recommendation ITU-R P.841-7:
# Mapping of (region_key, effect_key) -> (Q_1, beta)
_TABLE_1 = {
    # Global
    ("global", "rain_terrestrial"): (2.85, 0.13),
    ("global", "rain_slant"): (2.85, 0.13),
    ("global", "multipath"): (2.85, 0.13),
    ("tropical_temperate_frequent_rain", "rain_rate"): (2.82, 0.15),
    ("dry_temperate_polar_desert", "rain_rate"): (4.48, 0.11),
    # Europe
    ("europe_north_west", "rain_terrestrial"): (3.0, 0.13),
    ("europe_north_west", "rain_slant"): (3.1, 0.16),
    ("europe_north_west", "multipath"): (4.0, 0.13),
    ("europe_north_west", "trans_horizon_land"): (3.3, 0.18),
    ("europe_north_west_1.3ghz", "trans_horizon_sea"): (4.9, 0.11),
    ("europe_north_west_11ghz", "trans_horizon_sea"): (3.7, 0.19),
    ("europe_mediterranean", "rain_terrestrial"): (2.6, 0.14),
    ("europe_mediterranean", "rain_slant"): (3.1, 0.16),
    ("europe_nordic", "rain_terrestrial"): (3.0, 0.15),
    ("europe_nordic", "rain_slant"): (3.8, 0.16),
    ("europe_nordic", "multipath"): (5.0, 0.12),
    ("europe_alpine", "rain_terrestrial"): (3.0, 0.15),
    ("europe_alpine", "rain_slant"): (3.8, 0.16),
    ("europe_poland", "rain_terrestrial"): (2.6, 0.18),
    ("europe_russia", "rain_terrestrial"): (3.6, 0.14),
    ("europe_uk_40_50ghz", "rain_slant"): (2.54, 0.13),
    # Africa
    ("congo", "rain_terrestrial"): (1.5, 0.25),
    # North America
    ("canada_prairie_north", "rain_terrestrial"): (4.3, 0.08),
    ("canada_coast_great_lake", "rain_terrestrial"): (2.7, 0.10),
    ("canada_central_mountains", "rain_terrestrial"): (3.0, 0.13),
    ("usa_virginia", "rain_slant"): (2.7, 0.15),
    # Russian Federation (rain rate)
    ("russia_north_european", "rain_rate"): (4.57, 0.10),
    ("russia_central_west_european", "rain_rate"): (2.38, 0.16),
    ("russia_middle_volga_south_ural", "rain_rate"): (4.27, 0.10),
    ("russia_central_steppe_south_european", "rain_rate"): (2.69, 0.15),
    ("russia_west_siberian", "rain_rate"): (3.72, 0.14),
    ("russia_middle_siberian_jakutia", "rain_rate"): (5.04, 0.11),
    ("russia_south_far_east", "rain_rate"): (3.53, 0.13),
    # Australia (rain rate)
    ("australia_temperate_coastal", "rain_rate"): (2.65, 0.17),
    ("australia_subtropical_coastal", "rain_rate"): (3.15, 0.15),
    ("australia_tropical_arid", "rain_rate"): (4.35, 0.12),
    # Brazil (rain rate)
    ("brazil_equatorial", "rain_rate"): (2.85, 0.13),
    ("brazil_tropical_maritime", "rain_rate"): (2.25, 0.21),
    ("brazil_tropical_inland", "rain_rate"): (3.00, 0.13),
    ("brazil_subtropical", "rain_rate"): (2.85, 0.13),
    # Asia
    ("indonesia", "rain_terrestrial"): (1.7, 0.22),
    ("japan_tokyo", "rain_terrestrial"): (3.0, 0.20),
    ("japan_yamaguchi", "rain_slant"): (4.0, 0.15),
    ("japan_kashima", "rain_slant"): (2.7, 0.15),
    ("south_korea", "rain_rate"): (4.6, 0.12),
    ("kyrgyzstan_flat", "rain_rate"): (5.95, 0.09),
    ("kyrgyzstan_mountainous", "rain_rate"): (6.70, 0.10),
    ("kyrgyzstan_ysyk_kol", "rain_rate"): (4.73, 0.14),
    ("china_south", "rain_rate"): (3.12, 0.15),
    ("china_north", "rain_rate"): (4.12, 0.13),
    ("china_desert", "rain_rate"): (5.40, 0.10),
}

# Table 1 of Recommendation ITU-R P.841-4 (2005-03):
# Global trans-horizon land and sea use constant (Q_1=2.85, beta=0.13) rather than N_s.
_TABLE_1_V4 = {
    **_TABLE_1,
    ("global", "trans_horizon_land"): (2.85, 0.13),
    ("global", "trans_horizon_sea"): (2.85, 0.13),
}

_V4_ADDED_KEYS = {
    ("tropical_temperate_frequent_rain", "rain_rate"),
    ("dry_temperate_polar_desert", "rain_rate"),
    ("kyrgyzstan_flat", "rain_rate"),
    ("kyrgyzstan_mountainous", "rain_rate"),
    ("kyrgyzstan_ysyk_kol", "rain_rate"),
    ("china_south", "rain_rate"),
    ("china_north", "rain_rate"),
    ("china_desert", "rain_rate"),
}

# Table 1 of Recommendation ITU-R P.841-3 (2003-04):
# Global rain_rate is (2.85, 0.13); no global rain-rate subregions, Kyrgyzstan, or China.
_TABLE_1_V3 = {
    **{k: v for k, v in _TABLE_1_V4.items() if k not in _V4_ADDED_KEYS},
    ("global", "rain_rate"): (2.85, 0.13),
}

_V3_ADDED_KEYS = {
    ("russia_north_european", "rain_rate"),
    ("russia_central_west_european", "rain_rate"),
    ("russia_middle_volga_south_ural", "rain_rate"),
    ("russia_central_steppe_south_european", "rain_rate"),
    ("russia_west_siberian", "rain_rate"),
    ("russia_middle_siberian_jakutia", "rain_rate"),
    ("russia_south_far_east", "rain_rate"),
    ("brazil_equatorial", "rain_rate"),
    ("brazil_tropical_maritime", "rain_rate"),
    ("brazil_tropical_inland", "rain_rate"),
    ("brazil_subtropical", "rain_rate"),
}

# Table 1 of Recommendation ITU-R P.841-2 (2001-02):
# No Russian Federation or Brazil rain_rate entries; earlier Australian rain_rate values.
_TABLE_1_V2 = {
    **{k: v for k, v in _TABLE_1_V3.items() if k not in _V3_ADDED_KEYS},
    ("australia_temperate_coastal", "rain_rate"): (2.25, 0.21),
    ("australia_subtropical_coastal", "rain_rate"): (3.01, 0.15),
    ("australia_tropical_arid", "rain_rate"): (4.35, 0.11),
}

_V2_ADDED_KEYS = {
    ("europe_uk_40_50ghz", "rain_slant"),
    ("south_korea", "rain_rate"),
}

# Table 1 of Recommendation ITU-R P.841-1 (1999-10):
# Introduces rain_rate column (global + Australia) and splits NW Europe sea trans-horizon into 1.3 GHz / 11 GHz.
_TABLE_1_V1 = {k: v for k, v in _TABLE_1_V2.items() if k not in _V2_ADDED_KEYS}

_V1_ADDED_KEYS = {
    ("global", "rain_rate"),
    ("europe_north_west_1.3ghz", "trans_horizon_sea"),
    ("europe_north_west_11ghz", "trans_horizon_sea"),
    ("australia_temperate_coastal", "rain_rate"),
    ("australia_subtropical_coastal", "rain_rate"),
    ("australia_tropical_arid", "rain_rate"),
}

# Table 1 of CCIR Recommendation 841 / ITU-R P.841-0 (1992-03):
# Five propagation columns (no rain_rate); single unsplit Europe North West trans-horizon sea entry.
_TABLE_1_V0 = {
    **{k: v for k, v in _TABLE_1_V1.items() if k not in _V1_ADDED_KEYS},
    ("europe_north_west", "trans_horizon_sea"): (5.0, 0.11),
}


def _validate_params(Q_1, beta):
    Q_1 = float(Q_1)
    beta = float(beta)
    if not (1.0 <= Q_1 <= 12.0):
        raise ValueError(f"Parameter Q_1 must satisfy 1 <= Q_1 <= 12, got {Q_1}.")
    if not (0.0 < beta < 1.0):
        raise ValueError(f"Parameter beta must satisfy 0 < beta < 1, got {beta}.")
    return Q_1, beta


class __ITU841__:
    """Class to model the ITU-R P.841 recommendation.

    Conversion of annual statistics to worst-month statistics.

    Available versions:

       * P.841-0 (1992-03) (Superseded)
       * P.841-1 (1999-10) (Superseded)
       * P.841-2 (2001-02) (Superseded)
       * P.841-3 (2003-04) (Superseded)
       * P.841-4 (2005-03) (Superseded)
       * P.841-5 (2016-09) (Superseded)
       * P.841-6 (2019-08) (Superseded)
       * P.841-7 (2022-08) (Current version)
    """

    def __init__(self, version=7):
        if version == 7:
            self.instance = _ITU841_7()
        elif version == 6:
            self.instance = _ITU841_6()
        elif version == 5:
            self.instance = _ITU841_5()
        elif version == 4:
            self.instance = _ITU841_4()
        elif version == 3:
            self.instance = _ITU841_3()
        elif version == 2:
            self.instance = _ITU841_2()
        elif version == 1:
            self.instance = _ITU841_1()
        elif version == 0:
            self.instance = _ITU841_0()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.841 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def get_parameters(self, region, effect, N_s):
        return self.instance.get_parameters(region, effect, N_s)

    def conversion_factor(self, p, Q_1, beta):
        return self.instance.conversion_factor(p, Q_1, beta)

    def annual_to_worst_month(self, p, Q_1, beta, cumulative):
        return self.instance.annual_to_worst_month(p, Q_1, beta, cumulative)

    def worst_month_to_annual(self, p_w, Q_1, beta, cumulative):
        return self.instance.worst_month_to_annual(p_w, Q_1, beta, cumulative)


class _ITU841_7:
    """Implementation of Recommendation ITU-R P.841-7 (2022-08)."""

    _table_1 = _TABLE_1
    _global_trans_horizon_ns = True

    def __init__(self):
        self.__version__ = 7
        self.year = 2022
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.841-7-202208-I/en"

    def get_parameters(self, region="global", effect="rain_slant", N_s=None):
        """Look up (Q_1, beta) from Table 1 of ITU-R P.841."""
        reg = region.strip().lower().replace(" ", "_").replace("-", "_")
        eff = effect.strip().lower().replace(" ", "_").replace("-", "_")

        if self._global_trans_horizon_ns and reg == "global" and eff in ("trans_horizon_land", "trans_horizon_sea"):
            if N_s is None:
                raise ValueError("Local surface refractivity N_s is required for global trans-horizon paths.")
            ns = float(N_s)
            if not np.isfinite(ns):
                raise ValueError(f"Local surface refractivity N_s must be finite, got {N_s}.")
            Q_1 = 1.0 if ns >= 75.0 * np.log(160.0) else float(np.clip(5.8 - 0.03 * np.exp(ns / 75.0), 1.0, 12.0))
            return Q_1, 0.13

        key = (reg, eff)
        if key not in self._table_1:
            raise ValueError(f"No Table 1 entry in ITU-R P.841-{self.__version__} for region={region!r}, effect={effect!r}.")
        return self._table_1[key]

    @staticmethod
    def conversion_factor(p, Q_1=2.85, beta=0.13):
        """Compute conversion factor Q(p) per Annex 1 Equation (4)."""
        Q_1, beta = _validate_params(Q_1, beta)
        if p is None:
            raise TypeError("Annual exceedance probability 'p' must not be None.")
        p = np.asarray(p, dtype=float)
        if np.any((p < 0.0) | (p > 100.0)):
            raise ValueError("Annual exceedance probability 'p' must be within [0, 100] (%).")

        p_0 = (Q_1 / 12.0) ** (1.0 / beta)
        Q_3 = Q_1 * (3.0 ** (-beta))
        alpha = np.log(Q_3) / np.log(0.3)

        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            p_pos = np.where(p > 0.0, p, 1.0)
            q_mid = Q_1 * (p_pos ** (-beta))
            q_hi = Q_3 * ((p_pos / 30.0) ** alpha)

        Q = np.where(
            np.isnan(p),
            np.nan,
            np.where(
                p <= p_0,
                12.0,
                np.where(p <= 3.0, q_mid, np.where(p <= 30.0, Q_3, q_hi)),
            ),
        )
        return np.clip(Q, 1.0, 12.0)

    def annual_to_worst_month(self, p, Q_1=2.85, beta=0.13, cumulative=False):
        """Convert annual probability (%) to worst-month probability (%) (Eqs. 1-4)."""
        if p is None:
            raise TypeError("Probability 'p' must not be None.")
        p = np.asarray(p, dtype=float)
        if np.any((p < 0.0) | (p > 100.0)):
            raise ValueError("Probability must be within [0, 100] (%).")
        p_exc = (100.0 - p) if cumulative else p
        Q = self.conversion_factor(p_exc, Q_1=Q_1, beta=beta)
        p_w = np.minimum(Q * p_exc, 100.0)
        return (100.0 - p_w) if cumulative else p_w

    @staticmethod
    def worst_month_to_annual(p_w, Q_1=2.85, beta=0.13, cumulative=False):
        """Convert worst-month probability (%) to annual probability (%) (Eqs. 2-6)."""
        Q_1, beta = _validate_params(Q_1, beta)
        if p_w is None:
            raise TypeError("Probability 'p_w' must not be None.")
        p_w = np.asarray(p_w, dtype=float)
        if np.any((p_w < 0.0) | (p_w > 100.0)):
            raise ValueError("Probability must be within [0, 100] (%).")

        pw_exc = (100.0 - p_w) if cumulative else p_w
        p_0 = (Q_1 / 12.0) ** (1.0 / beta)
        pw_0 = 12.0 * p_0
        Q_3 = Q_1 * (3.0 ** (-beta))

        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            pw_pos = np.where(pw_exc > 0.0, pw_exc, 1.0)
            p_branch1 = pw_exc / 12.0
            p_branch2 = (pw_pos / Q_1) ** (1.0 / (1.0 - beta))

            if Q_3 < 1.0:
                p_1 = min(float(Q_1 ** (1.0 / beta)), 3.0)
                p_exc = np.where(
                    pw_exc <= pw_0,
                    p_branch1,
                    np.where(pw_exc <= p_1, p_branch2, pw_exc),
                )
            else:
                pw_3 = 3.0 * Q_3
                pw_30 = 30.0 * Q_3
                p_branch3 = pw_exc / Q_3
                if pw_30 < 100.0:
                    one_plus_alpha = np.log1p((pw_30 - 100.0) / 100.0) / np.log(0.3)
                    p_branch4 = 100.0 * np.exp(np.log1p((pw_pos - 100.0) / 100.0) / one_plus_alpha)
                else:
                    p_branch4 = p_branch3
                p_exc = np.where(
                    pw_exc <= pw_0,
                    p_branch1,
                    np.where(
                        pw_exc <= pw_3,
                        p_branch2,
                        np.where(pw_exc <= pw_30, p_branch3, p_branch4),
                    ),
                )

        p_exc = np.where(np.isnan(pw_exc), np.nan, np.clip(p_exc, 0.0, 100.0))
        return (100.0 - p_exc) if cumulative else p_exc


class _ITU841_6(_ITU841_7):
    """Implementation of Recommendation ITU-R P.841-6 (2019-08).

    Numerically identical to P.841-7 (P.841-7 codified the cumulative probability
    equations ``q = 100 - p``, ``q_w = 100 - p_w``, which remain supported via
    ``cumulative=True`` across all versions).
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 6
        self.year = 2019
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.841-6-201908-S/en"


class _ITU841_5(_ITU841_6):
    """Implementation of Recommendation ITU-R P.841-5 (2016-09).

    Introduces ``N_s``-dependent global trans-horizon ``Q_1 = 5.8 - 0.03 * exp(N_s / 75)``
    in Table 1 and Section 6. Numerically identical to P.841-6 and P.841-7.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 5
        self.year = 2016
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.841-5-201609-S/en"


class _ITU841_4(_ITU841_5):
    """Implementation of Recommendation ITU-R P.841-4 (2005-03).

    Uses constant global trans-horizon parameters ``(Q_1=2.85, beta=0.13)``
    instead of ``N_s``-dependent ``Q_1``. Introduces global rain-rate subregions,
    Kyrgyzstan, and China entries in Table 1.
    """

    _table_1 = _TABLE_1_V4
    _global_trans_horizon_ns = False

    def __init__(self):
        super().__init__()
        self.__version__ = 4
        self.year = 2005
        self.month = 3
        self.link = "https://www.itu.int/rec/R-REC-P.841-4-200503-S/en"


class _ITU841_3(_ITU841_4):
    """Implementation of Recommendation ITU-R P.841-3 (2003-04).

    Uses single global ``rain_rate`` entry ``(Q_1=2.85, beta=0.13)``; introduces
    Russian Federation (7) and Brazil (4) rain-rate entries and updates the 3
    Australian rain-rate entries in Table 1.
    """

    _table_1 = _TABLE_1_V3

    def __init__(self):
        super().__init__()
        self.__version__ = 3
        self.year = 2003
        self.month = 4
        self.link = "https://www.itu.int/rec/R-REC-P.841-3-200304-S/en"


class _ITU841_2(_ITU841_3):
    """Implementation of Recommendation ITU-R P.841-2 (2001-02).

    Introduces UK 40/50 GHz slant-path and South Korea rain-rate entries in
    Table 1; uses earlier Australian rain-rate parameters and omits Russian
    Federation and Brazil rain-rate entries.
    """

    _table_1 = _TABLE_1_V2

    def __init__(self):
        super().__init__()
        self.__version__ = 2
        self.year = 2001
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.841-2-200102-S/en"


class _ITU841_1(_ITU841_2):
    """Implementation of Recommendation ITU-R P.841-1 (1999-10).

    Introduces the ``rain_rate`` column (global and initial Australian values)
    and splits Europe North West sea trans-horizon into 1.3 GHz and 11 GHz
    entries in Table 1; omits UK 40/50 GHz and South Korea.
    """

    _table_1 = _TABLE_1_V1

    def __init__(self):
        super().__init__()
        self.__version__ = 1
        self.year = 1999
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.841-1-199910-S/en"


class _ITU841_0(_ITU841_1):
    """Implementation of CCIR Recommendation 841 / ITU-R P.841-0 (1992-03).

    Table 1 has 5 columns (no ``rain_rate`` column) and a single unsplit Europe
    North West sea trans-horizon entry ``(Q_1=5.0, beta=0.11)``. Uses the
    mathematically consistent continuous equations matching P.841-0 Figure 1 and
    Equation (5) (the printed P.841-0 PDF contained typesetting typos omitting
    ``3^(-beta)`` in Equation (2) branch 4 and ``/`` in Equation (4)'s exponent
    ``-beta / (1 - beta)``, both corrected in P.841-1).
    """

    _table_1 = _TABLE_1_V0

    def __init__(self):
        super().__init__()
        self.__version__ = 0
        self.year = 1992
        self.month = 3
        self.link = "https://www.itu.int/rec/R-REC-P.841-0-199203-S/en"


__model = __ITU841__()


def change_version(new_version: int) -> None:
    """Change the version of the ITU-R P.841 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 7: Activates Recommendation ITU-R P.841-7 (2022-08) (Current version)
          * 6: Activates Recommendation ITU-R P.841-6 (2019-08) (Superseded)
          * 5: Activates Recommendation ITU-R P.841-5 (2016-09) (Superseded)
          * 4: Activates Recommendation ITU-R P.841-4 (2005-03) (Superseded)
          * 3: Activates Recommendation ITU-R P.841-3 (2003-04) (Superseded)
          * 2: Activates Recommendation ITU-R P.841-2 (2001-02) (Superseded)
          * 1: Activates Recommendation ITU-R P.841-1 (1999-10) (Superseded)
          * 0: Activates Recommendation ITU-R P.841-0 (1992-03) (Superseded)
    """
    global __model
    __model = __ITU841__(new_version)


def get_version() -> int:
    """Obtain the version of the ITU-R P.841 recommendation currently being used.

    Returns
    -------
    version : int
        The version of the ITU-R P.841 recommendation being used.
    """
    return __model.__version__


def get_parameters(region: str = "global", effect: str = "rain_slant", N_s: ScalarLike | None = None) -> tuple[float, float]:
    """Retrieve ``(Q_1, beta)`` parameters from Table 1 of ITU-R P.841.

    Parameters
    ----------
    region : str, optional
        Climatic region or location name from Table 1 (e.g. ``'global'``,
        ``'europe_north_west'``, ``'tropical_temperate_frequent_rain'``,
        ``'dry_temperate_polar_desert'``). Default is ``'global'``.
    effect : str, optional
        Propagation effect from Table 1: ``'rain_terrestrial'``,
        ``'rain_slant'``, ``'rain_rate'``, ``'multipath'``,
        ``'trans_horizon_land'``, or ``'trans_horizon_sea'``.
        Default is ``'rain_slant'``.
    N_s : float, optional
        Local surface refractivity (N-units), required only when
        ``region='global'`` and ``effect`` is a trans-horizon effect in
        P.841-5 and later (P.841-0 through P.841-4 use constant
        ``Q_1=2.85, beta=0.13``).

    Returns
    -------
    Q_1 : float
        Worst-month conversion scale parameter ``Q_1``.
    beta : float
        Worst-month conversion exponent parameter ``beta``.
    """
    return __model.get_parameters(region, effect, N_s)


def conversion_factor(p: NumberLike, Q_1: NumberLike = 2.85, beta: NumberLike = 0.13) -> u.Quantity:
    """Compute the annual-to-worst-month conversion factor ``Q(p)`` (ITU-R P.841).

    Implements the four-regime piecewise conversion factor in Annex 1 of
    Recommendation ITU-R P.841.

    Parameters
    ----------
    p : number, sequence, numpy.ndarray, or Quantity
        Average annual exceedance probability (%, ``0 <= p <= 100``).
    Q_1 : float, optional
        Scale parameter ``Q_1`` (``1 <= Q_1 <= 12``). Default is 2.85 (global).
    beta : float, optional
        Exponent parameter ``beta`` (``0 < beta < 1``). Default is 0.13 (global).

    Returns
    -------
    Q : Quantity
        Dimensionless conversion factor ``Q`` in ``[1, 12]``.

    References
    ----------
    [1] Conversion of annual statistics to worst-month statistics:
    https://www.itu.int/rec/R-REC-P.841/en
    """
    type_output = get_input_type(p)
    p = prepare_quantity(p, u.pct, "Annual exceedance probability")
    val = __model.conversion_factor(p, Q_1=Q_1, beta=beta)
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def annual_to_worst_month(
    p: NumberLike, Q_1: NumberLike = 2.85, beta: NumberLike = 0.13, cumulative: bool = False
) -> u.Quantity:
    """Convert average annual probability to worst-month probability (ITU-R P.841).

    Parameters
    ----------
    p : number, sequence, numpy.ndarray, or Quantity
        Average annual exceedance probability (when ``cumulative=False``) or
        cumulative probability (when ``cumulative=True``), in percent
        (``0 <= p <= 100``).
    Q_1 : float, optional
        Scale parameter ``Q_1``. Default is 2.85 (global planning).
    beta : float, optional
        Exponent parameter ``beta``. Default is 0.13 (global planning).
    cumulative : bool, optional
        If ``True``, convert cumulative probability ``q`` to worst-month
        cumulative probability ``q_w`` via ``q = 100 - p`` and ``q_w = 100 - p_w``
        (codified in P.841-7 Equations 2–3 and supported identically across all
        versions). Default is ``False``.

    Returns
    -------
    p_w : Quantity
        Worst-month exceedance (or cumulative) probability (%).

    References
    ----------
    [1] Conversion of annual statistics to worst-month statistics:
    https://www.itu.int/rec/R-REC-P.841/en
    """
    type_output = get_input_type(p)
    p = prepare_quantity(p, u.pct, "Annual probability")
    val = __model.annual_to_worst_month(p, Q_1=Q_1, beta=beta, cumulative=cumulative)
    return prepare_output_array(val, type_output) * u.pct


def worst_month_to_annual(
    p_w: NumberLike, Q_1: NumberLike = 2.85, beta: NumberLike = 0.13, cumulative: bool = False
) -> u.Quantity:
    """Convert worst-month probability to average annual probability (ITU-R P.841).

    Inverts the Annex 1 conversion factor across all four piecewise regimes of ``Q``.

    Parameters
    ----------
    p_w : number, sequence, numpy.ndarray, or Quantity
        Average annual worst-month exceedance probability (when
        ``cumulative=False``) or cumulative probability (when
        ``cumulative=True``), in percent (``0 <= p_w <= 100``).
    Q_1 : float, optional
        Scale parameter ``Q_1``. Default is 2.85 (global planning).
    beta : float, optional
        Exponent parameter ``beta``. Default is 0.13 (global planning).
    cumulative : bool, optional
        If ``True``, convert worst-month cumulative probability ``q_w`` to
        annual cumulative probability ``q`` via ``p_w = 100 - q_w`` and
        ``q = 100 - p`` (codified in P.841-7 Equations 2–3 and supported
        identically across all versions). Default is ``False``.

    Returns
    -------
    p : Quantity
        Average annual exceedance (or cumulative) probability (%).

    References
    ----------
    [1] Conversion of annual statistics to worst-month statistics:
    https://www.itu.int/rec/R-REC-P.841/en
    """
    type_output = get_input_type(p_w)
    p_w = prepare_quantity(p_w, u.pct, "Worst-month probability")
    val = __model.worst_month_to_annual(p_w, Q_1=Q_1, beta=beta, cumulative=cumulative)
    return prepare_output_array(val, type_output) * u.pct
