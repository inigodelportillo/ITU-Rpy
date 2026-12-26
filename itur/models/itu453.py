from __future__ import annotations

import warnings

import numpy as np
from astropy import units as u

from itur._typing import HydrometeorType, NumberLike
from itur.models.itu1144 import bilinear_2D_interpolator
from itur.utils import dataset_dir, get_input_type, load_data, prepare_input_array, prepare_output_array, prepare_quantity


class __ITU453__:
    """Private class to model the ITU-R P.453 recommendations.

    Implementation of the methods in Recommendation ITU-R P.453:
    "The radio refractive index: its formula and refractivity data".

    Available versions:

    * P.453-14 (2019-08) (Current version)
    * P.453-13 (2017-12) (Superseded)
    * P.453-12 (2016-09) (Superseded)
    * P.453-11 (2015-07) (Superseded)
    * P.453-10 (2012-02) (Superseded)
    * P.453-9 (2003-04) (Superseded)
    * P.453-8 (2001-02) (Superseded)
    * P.453-7 (1999-10) (Superseded)
    * P.453-6 (1997-05) (Superseded)
    * P.453-5 (1995-10) (Superseded)
    * P.453-4 (1994-08) (Superseded)

    Recommendation ITU-R P.453 provides methods to estimate the radio
    refractive index and its behaviour for locations worldwide; describes both
    surface and vertical profile characteristics; and provides global maps for
    the distribution of refractivity parameters and their statistical
    variation.
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.453 recommendation.

    def __init__(self, version=14):
        if version == 14:
            self.instance = _ITU453_14_()
        elif version == 13:
            self.instance = _ITU453_13_()
        elif version == 12:
            self.instance = _ITU453_12_()
        elif version == 11:
            self.instance = _ITU453_11_()
        elif version == 10:
            self.instance = _ITU453_10_()
        elif version == 9:
            self.instance = _ITU453_9_()
        elif version == 8:
            self.instance = _ITU453_8_()
        elif version == 7:
            self.instance = _ITU453_7_()
        elif version == 6:
            self.instance = _ITU453_6_()
        elif version == 5:
            self.instance = _ITU453_5_()
        elif version == 4:
            self.instance = _ITU453_4_()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.453 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def wet_term_radio_refractivity(self, e, T):
        return self.instance.wet_term_radio_refractivity(e, T)

    def dry_term_radio_refractivity(self, Pd, T):
        return self.instance.dry_term_radio_refractivity(Pd, T)

    def radio_refractive_index(self, Pd, e, T):
        return self.instance.radio_refractive_index(Pd, e, T)

    def water_vapour_pressure(self, T, P, H, type_hydrometeor="water"):
        return self.instance.water_vapour_pressure(T, P, H, type_hydrometeor=type_hydrometeor)

    def saturation_vapour_pressure(self, T, P, type_hydrometeor="water"):
        return self.instance.saturation_vapour_pressure(T, P, type_hydrometeor=type_hydrometeor)

    def map_wet_term_radio_refractivity(self, lat, lon, p=50):
        fcn = np.vectorize(self.instance.map_wet_term_radio_refractivity, excluded=[0, 1], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, p).tolist())

    def DN65(self, lat, lon, p):
        fcn = np.vectorize(self.instance.DN65, excluded=[0, 1], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, p).tolist())

    def DN1(self, lat, lon, p):
        fcn = np.vectorize(self.instance.DN1, excluded=[0, 1], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, p).tolist())

    def surface_refractivity(self, hs, N0=315.0, h0=7.35):
        return self.instance.surface_refractivity(hs, N0=N0, h0=h0)

    def modified_refractivity(self, N, h):
        return self.instance.modified_refractivity(N, h)


_DN_AVAILABLE_P = np.array([0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 98, 99, 99.5, 99.8, 99.9])
_NWET_AVAILABLE_P = np.array([0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99])


def _interpolate_log_p(lat, lon, p, available_p, eval_fn, map_name, clamp_nonneg=False, reject_above_100=True):
    if not np.isfinite(p) or p <= 0 or (reject_above_100 and p > 100):
        return np.full(lat.shape, np.nan, dtype=float)

    matches = np.flatnonzero(np.isclose(p, available_p, rtol=1e-7, atol=0.0))
    if matches.size > 0:
        res = eval_fn(lat, lon, float(available_p[matches[0]])).reshape(lat.shape)
    else:
        if p < available_p[0] or p > available_p[-1]:
            warnings.warn(
                f"Recommendation ITU-R P.453 {map_name} digital maps are "
                f"only defined for probabilities p between "
                f"{available_p[0]:g}% and {available_p[-1]:g}%",
                RuntimeWarning,
                stacklevel=2,
            )

        idx = available_p.searchsorted(p, side="right") - 1
        idx = np.clip(idx, 0, len(available_p) - 2)

        p_below = available_p[idx]
        p_above = available_p[idx + 1]

        val_a = eval_fn(lat, lon, float(p_above))
        val_b = eval_fn(lat, lon, float(p_below))
        res = (val_b + (val_a - val_b) * ((np.log(p) - np.log(p_below)) / (np.log(p_above) - np.log(p_below)))).reshape(
            lat.shape
        )

    if clamp_nonneg:
        res = np.where(np.isnan(res), np.nan, np.maximum(res, 0.0))
    return res


class _ITU453_13_:
    def __init__(self):
        self.__version__ = 13
        self.year = 2017
        self.month = 12
        self.link = "https://www.itu.int/rec/R-REC-P.453-13-201712-S/en"

        self._N_wet = {}
        self._DN65 = {}
        self._DN1 = {}

    def _eval_DN65(self, lat, lon, p):
        if not self._DN65:
            lats = load_data(dataset_dir / "453/v12_lat0d75.npz")
            lons = load_data(dataset_dir / "453/v12_lon0d75.npz")
            for p_loads in _DN_AVAILABLE_P:
                int_p = int(p_loads // 1)
                frac_p = round((p_loads % 1.0) * 100)
                vals = load_data(dataset_dir / f"453/v12_dn65m_{int_p:02d}d{frac_p:02d}_v1.npz")
                self._DN65[float(p_loads)] = bilinear_2D_interpolator(lats, lons, vals)

        return self._DN65[float(p)](np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def DN65(self, lat, lon, p):
        return _interpolate_log_p(lat, lon, p, _DN_AVAILABLE_P, self._eval_DN65, "DN65")

    def _eval_DN1(self, lat, lon, p):
        if not self._DN1:
            lats = load_data(dataset_dir / "453/v12_lat0d75.npz")
            lons = load_data(dataset_dir / "453/v12_lon0d75.npz")
            for p_loads in _DN_AVAILABLE_P:
                int_p = int(p_loads // 1)
                frac_p = round((p_loads % 1.0) * 100)
                vals = load_data(dataset_dir / f"453/v12_dn_{int_p:02d}d{frac_p:02d}_v1.npz")
                self._DN1[float(p_loads)] = bilinear_2D_interpolator(lats, lons, vals)

        return self._DN1[float(p)](np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def DN1(self, lat, lon, p):
        return _interpolate_log_p(lat, lon, p, _DN_AVAILABLE_P, self._eval_DN1, "DN1")

    def N_wet(self, lat, lon, p):
        if not self._N_wet:
            ps = [0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99]
            lats = load_data(dataset_dir / "453/v13_lat_n.npz")
            lons = load_data(dataset_dir / "453/v13_lon_n.npz")
            for p_loads in ps:
                p_str = str(p_loads).replace(".", "")
                vals = load_data(dataset_dir / f"453/v13_nwet_annual_{p_str}.npz")
                self._N_wet[float(p_loads)] = bilinear_2D_interpolator(np.flipud(lats), lons, np.flipud(vals))

        lon_wrapped = np.where(lon > 180, lon - 360, lon)
        return self._N_wet[float(p)](np.array([lat.ravel(), lon_wrapped.ravel()]).T).reshape(lat.shape)

    @classmethod
    def wet_term_radio_refractivity(cls, e, T):
        N_wet = 72 * e / T + 3.75e5 * e / T**2
        return N_wet

    @classmethod
    def dry_term_radio_refractivity(cls, Pd, T):
        N_dry = 77.6 * Pd / T  # Eq. 3
        return N_dry

    @classmethod
    def radio_refractive_index(cls, Pd, e, T):
        N = 77.6 * Pd / T + 72 * e / T + 3.75e5 * e / T**2  # Eq. 2 [N-units]
        n = 1 + N * 1e-6  # Eq. 1
        return n

    @classmethod
    def water_vapour_pressure(cls, T, P, H, type_hydrometeor="water"):
        e_s = cls.saturation_vapour_pressure(T, P, type_hydrometeor)
        return H * e_s / 100  # Eq. 8

    @classmethod
    def saturation_vapour_pressure(cls, T, P, type_hydrometeor="water"):
        if type_hydrometeor == "water":
            EF = 1 + 1e-4 * (7.2 + P * (0.0320 + 5.9e-6 * T**2))
            a = 6.1121
            b = 18.678
            c = 257.14
            d = 234.5

        elif type_hydrometeor == "ice":
            EF = 1 + 1e-4 * (2.2 + P * (0.0383 + 6.4e-6 * T**2))
            a = 6.1115
            b = 23.036
            c = 279.82
            d = 333.7
        else:
            raise ValueError(f"Invalid type_hydrometeor '{type_hydrometeor}'. Valid values are 'water' and 'ice'.")

        e_s = EF * a * np.exp(np.divide((b - T / d) * T, T + c))
        return e_s

    def map_wet_term_radio_refractivity(self, lat, lon, p):
        # Preserve existing test/itur_test.py:819-822 contract (p > 100 extrapolated & clamped >= 0).
        return _interpolate_log_p(
            lat, lon, p, _NWET_AVAILABLE_P, self.N_wet, "N_wet", clamp_nonneg=True, reject_above_100=False
        )

    @classmethod
    def surface_refractivity(cls, hs, N0=315.0, h0=7.35):
        """Surface refractivity Ns from sea-level refractivity N0 (Eq. 12)."""
        return N0 * np.exp(-hs / h0)

    @classmethod
    def modified_refractivity(cls, N, h):
        """Modified refractivity M(h) = N(h) + 157 * h (Eq. 17, M-units)."""
        return N + 157.0 * h


class _ITU453_14_(_ITU453_13_):
    """Implementation of Recommendation ITU-R P.453-14 (2019-08)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 14
        self.year = 2019
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.453-14-201908-I/en"


class _ITU453_12_(_ITU453_13_):
    """Implementation of Recommendation ITU-R P.453-12 (2016-09)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 12
        self.year = 2016
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.453-12-201609-S/en"

    def N_wet(self, lat, lon):
        if not self._N_wet:
            vals = load_data(dataset_dir / "453/v12_esanwet.npz")
            lats = load_data(dataset_dir / "453/v12_esalat.npz")
            lons = load_data(dataset_dir / "453/v12_esalon.npz")
            self._N_wet = bilinear_2D_interpolator(lats, lons, vals)

        return self._N_wet(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def map_wet_term_radio_refractivity(self, lat, lon, p):
        if not np.isfinite(p) or p <= 0 or p > 100:
            return np.full(lat.shape, np.nan, dtype=float)
        return self.N_wet(lat, lon)


class _ITU453_11_(_ITU453_12_):
    """Implementation of Recommendation ITU-R P.453-11 (2015-07)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 11
        self.year = 2015
        self.month = 7
        self.link = "https://www.itu.int/rec/R-REC-P.453-11-201507-S/en"

    @classmethod
    def saturation_vapour_pressure(cls, T, P, type_hydrometeor="water"):
        if type_hydrometeor == "water":
            EF = 1 + 1e-4 * (7.2 + P * (0.00320 + 5.9e-7 * T**2))
            a = 6.1121
            b = 18.678
            c = 257.14
            d = 234.5
        elif type_hydrometeor == "ice":
            EF = 1 + 1e-4 * (2.2 + P * (0.00382 + 6.4e-7 * T**2))
            a = 6.1115
            b = 23.036
            c = 279.82
            d = 333.7
        else:
            raise ValueError(f"Invalid type_hydrometeor '{type_hydrometeor}'. Valid values are 'water' and 'ice'.")

        e_s = EF * a * np.exp(np.divide((b - T / d) * T, T + c))
        return e_s


class _ITU453_10_(_ITU453_11_):
    """Implementation of Recommendation ITU-R P.453-10 (2012-02)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 10
        self.year = 2012
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.453-10-201202-S/en"

    @classmethod
    def wet_term_radio_refractivity(cls, e, T):
        return 3.732e5 * e / T**2  # Eq. 4

    @classmethod
    def radio_refractive_index(cls, Pd, e, T):
        P = Pd + e
        N = (77.6 / T) * (P + 4810.0 * e / T)  # Eq. 2 [N-units]
        return 1 + N * 1e-6  # Eq. 1

    def DN65(self, lat, lon, p):
        raise NotImplementedError(
            "Refractivity gradient DN65 digital maps are only available in ITU-R P.453-11 and later "
            "(pre-2015 1.5 deg DNDZ maps are incomplete/unbundled)."
        )

    def DN1(self, lat, lon, p):
        raise NotImplementedError("Refractivity gradient DN1 digital maps are only available in ITU-R P.453-11 and later.")


class _ITU453_9_(_ITU453_10_):
    """Implementation of Recommendation ITU-R P.453-9 (2003-04)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 9
        self.year = 2003
        self.month = 4
        self.link = "https://www.itu.int/rec/R-REC-P.453-9-200304-S/en"

    @classmethod
    def saturation_vapour_pressure(cls, T, P, type_hydrometeor="water"):
        if type_hydrometeor == "water":
            a = 6.1121
            b = 17.502
            c = 240.97
        elif type_hydrometeor == "ice":
            a = 6.1115
            b = 22.452
            c = 272.55
        else:
            raise ValueError(f"Invalid type_hydrometeor '{type_hydrometeor}'. Valid values are 'water' and 'ice'.")

        e_s = a * np.exp(np.divide(b * T, T + c))  # Eq. 6
        if np.ndim(P) > 0:
            e_s = np.broadcast_to(e_s, np.broadcast_shapes(np.shape(T), np.shape(P))).copy()
        return e_s


class _ITU453_8_(_ITU453_9_):
    """Implementation of Recommendation ITU-R P.453-8 (2001-02)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 8
        self.year = 2001
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.453-8-200102-S/en"


class _ITU453_7_(_ITU453_8_):
    """Implementation of Recommendation ITU-R P.453-7 (1999-10)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 7
        self.year = 1999
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.453-7-199910-S/en"

    def map_wet_term_radio_refractivity(self, lat, lon, p):
        raise NotImplementedError("Wet-term radio refractivity digital map is only available in ITU-R P.453-8 and later.")

    def DN65(self, lat, lon, p):
        raise NotImplementedError(
            "Refractivity gradient DN65 is only available in ITU-R P.453-11 and later "
            "(no 65 m gradient data exist in ITU-R P.453-7 and earlier)."
        )

    @classmethod
    def modified_refractivity(cls, N, h):
        raise NotImplementedError("Modified refractivity M(h) is only defined in ITU-R P.453-8 and later.")


class _ITU453_6_(_ITU453_7_):
    """Implementation of Recommendation ITU-R P.453-6 (1997-05)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 6
        self.year = 1997
        self.month = 5
        self.link = "https://www.itu.int/rec/R-REC-P.453-6-199705-S/en"


class _ITU453_5_(_ITU453_6_):
    """Implementation of Recommendation ITU-R P.453-5 (1995-10)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 5
        self.year = 1995
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.453-5-199510-S/en"


class _ITU453_4_(_ITU453_5_):
    """Implementation of Recommendation ITU-R PN.453-4 (1994-08)."""

    def __init__(self):
        super().__init__()
        self.__version__ = 4
        self.year = 1994
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.453-4-199408-S/en"


__model = __ITU453__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.453 recommendation currently being used.

    This function changes the model used for the ITU-R P.453 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use. Valid values are:

        * 14: Activates recommendation ITU-R P.453-14 (2019-08) (Current version)
        * 13: Activates recommendation ITU-R P.453-13 (2017-12) (Superseded)
        * 12: Activates recommendation ITU-R P.453-12 (2016-09) (Superseded)
        * 11: Activates recommendation ITU-R P.453-11 (2015-07) (Superseded)
        * 10: Activates recommendation ITU-R P.453-10 (2012-02) (Superseded)
        * 9: Activates recommendation ITU-R P.453-9 (2003-04) (Superseded)
        * 8: Activates recommendation ITU-R P.453-8 (2001-02) (Superseded)
        * 7: Activates recommendation ITU-R P.453-7 (1999-10) (Superseded)
        * 6: Activates recommendation ITU-R P.453-6 (1997-05) (Superseded)
        * 5: Activates recommendation ITU-R P.453-5 (1995-10) (Superseded)
        * 4: Activates recommendation ITU-R P.453-4 (1994-08) (Superseded)
    """
    global __model
    __model = __ITU453__(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.453 recommendation currently being used.

    Returns
    -------
    version : int
        The version of the ITU-R P.453 recommendation being used.
    """
    return __model.__version__


def wet_term_radio_refractivity(e: NumberLike, T: NumberLike) -> u.Quantity:
    """Determine the wet term of the radio refractivity.

    Parameters
    ----------
    e : number or Quantity
        Water vapour pressure (hPa).
    T : number or Quantity
        Absolute temperature (K).

    Returns
    -------
    N_wet : Quantity
        Wet term of the radio refractivity (-).

    References
    ----------
    [1] The radio refractive index: its formula and refractivity data
    https://www.itu.int/rec/R-REC-P.453/en
    """
    e = prepare_quantity(e, u.hPa, "Water vapour pressure ")
    T = prepare_quantity(T, u.K, "Absolute temperature")
    val = __model.wet_term_radio_refractivity(e, T)
    return val * u.dimensionless_unscaled


def dry_term_radio_refractivity(Pd: NumberLike, T: NumberLike) -> u.Quantity:
    """Determine the dry term of the radio refractivity.

    Parameters
    ----------
    Pd : number or Quantity
        Dry atmospheric pressure (hPa). Note that ITU-R P.453-10 and earlier
        define the dry term using total atmospheric pressure ``P`` instead of
        ``Pd``.
    T : number or Quantity
        Absolute temperature (K).

    Returns
    -------
    N_dry : Quantity
        Dry term of the radio refractivity (-).

    References
    ----------
    [1] The radio refractive index: its formula and refractivity data
    https://www.itu.int/rec/R-REC-P.453/en
    """
    Pd = prepare_quantity(Pd, u.hPa, "Dry atmospheric pressure")
    T = prepare_quantity(T, u.K, "Absolute temperature")
    val = __model.dry_term_radio_refractivity(Pd, T)
    return val * u.dimensionless_unscaled


def radio_refractive_index(Pd: NumberLike, e: NumberLike, T: NumberLike) -> u.Quantity:
    """Compute the radio refractive index.

    Parameters
    ----------
    Pd : number or Quantity
        Dry atmospheric pressure (hPa). For ITU-R P.453-10 and earlier, total
        pressure ``P = Pd + e`` is formed internally to evaluate Eq. (2).
    e : number or Quantity
        Water vapour pressure (hPa).
    T : number or Quantity
        Absolute temperature (K).

    Returns
    -------
    n : Quantity
        Radio refractive index (-).

    References
    ----------
    [1] The radio refractive index: its formula and refractivity data
    https://www.itu.int/rec/R-REC-P.453/en
    """
    Pd = prepare_quantity(Pd, u.hPa, "Dry atmospheric pressure")
    e = prepare_quantity(e, u.hPa, "Water vapour pressure ")
    T = prepare_quantity(T, u.K, "Absolute temperature")
    val = __model.radio_refractive_index(Pd, e, T)
    return val * u.dimensionless_unscaled


def water_vapour_pressure(
    T: NumberLike, P: NumberLike, H: NumberLike, type_hydrometeor: HydrometeorType = "water"
) -> u.Quantity:
    """Determine the water vapour pressure.

    Parameters
    ----------
    T : number or Quantity
        Temperature (°C).
    P : number or Quantity
        Total atmospheric pressure (hPa). Unused in ITU-R P.453-9 and earlier
        (which omit the pressure-dependent enhancement factor).
    H : number or Quantity
        Relative humidity (%).
    type_hydrometeor : string, optional
        Type of hydrometeor. Valid values are ``'water'`` and ``'ice'``.
        Default is ``'water'``.

    Returns
    -------
    e : Quantity
        Water vapour pressure (hPa).

    References
    ----------
    [1] The radio refractive index: its formula and refractivity data
    https://www.itu.int/rec/R-REC-P.453/en
    """
    T = prepare_quantity(T, u.deg_C, "Temperature")
    P = prepare_quantity(P, u.hPa, "Total atmospheric pressure")
    H = prepare_quantity(H, u.percent, "Relative humidity")
    val = __model.water_vapour_pressure(T, P, H, type_hydrometeor)
    return val * u.hPa


def saturation_vapour_pressure(T: NumberLike, P: NumberLike, type_hydrometeor: HydrometeorType = "water") -> u.Quantity:
    """Determine the saturation water vapour pressure.

    Parameters
    ----------
    T : number or Quantity
        Temperature (°C).
    P : number or Quantity
        Total atmospheric pressure (hPa). Unused in ITU-R P.453-9 and earlier
        (which omit the pressure-dependent enhancement factor).
    type_hydrometeor : string, optional
        Type of hydrometeor. Valid values are ``'water'`` and ``'ice'``.
        Default is ``'water'``.

    Returns
    -------
    e_s : Quantity
        Saturation water vapour pressure (hPa).

    References
    ----------
    [1] The radio refractive index: its formula and refractivity data
    https://www.itu.int/rec/R-REC-P.453/en
    """
    T = prepare_quantity(T, u.deg_C, "Temperature")
    P = prepare_quantity(P, u.hPa, "Total atmospheric pressure")
    val = __model.saturation_vapour_pressure(T, P, type_hydrometeor)
    return val * u.hPa


def map_wet_term_radio_refractivity(lat: NumberLike, lon: NumberLike, p: NumberLike = 50) -> u.Quantity:
    """Determine the wet term of the radio refractivity from digital maps.

    Available for ITU-R P.453-8 and later.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    p : number or Quantity, optional
        Percentage of time of the average year (%). Default is 50.

    Returns
    -------
    N_wet : Quantity
        Wet term of the radio refractivity (-).

    References
    ----------
    [1] The radio refractive index: its formula and refractivity data
    https://www.itu.int/rec/R-REC-P.453/en
    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    p = prepare_quantity(p, u.pct, "Percentage of time")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.map_wet_term_radio_refractivity(lat_arr, lon_arr, p)
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def DN65(lat: NumberLike, lon: NumberLike, p: NumberLike) -> u.Quantity:
    """Determine the vertical refractivity gradient in the lowest 65 m.

    Computes the statistics of the vertical gradient of radio refractivity
    in the lowest 65 m from the surface of the Earth. Available for
    ITU-R P.453-11 and later.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    p : number or Quantity
        Percentage of time of the average year that the refractivity gradient
        is not exceeded (%).

    Returns
    -------
    DN65_p : Quantity
        Vertical gradient of radio refractivity in the lowest 65 m from the
        surface of the Earth not exceeded for ``p`` % of the average year
        (N-units/km).

    References
    ----------
    [1] The radio refractive index: its formula and refractivity data
    https://www.itu.int/rec/R-REC-P.453/en
    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    p = prepare_quantity(p, u.pct, "Percentage of time")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.DN65(lat_arr, lon_arr, p)
    return prepare_output_array(val, type_output) * (1 / u.km)


def DN1(lat: NumberLike, lon: NumberLike, p: NumberLike) -> u.Quantity:
    """Determine the vertical refractivity gradient over a 1 km surface layer.

    Computes the statistics of the vertical gradient of radio refractivity
    over a 1 km layer from the surface of the Earth. Available for
    ITU-R P.453-11 and later.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    p : number or Quantity
        Percentage of time of the average year that the refractivity gradient
        is exceeded (%).

    Returns
    -------
    DN1_p : Quantity
        Vertical gradient of radio refractivity over a 1 km layer from the
        surface exceeded for ``p`` % of the average year (N-units/km).

    References
    ----------
    [1] The radio refractive index: its formula and refractivity data
    https://www.itu.int/rec/R-REC-P.453/en
    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    p = prepare_quantity(p, u.pct, "Percentage of time")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.DN1(lat_arr, lon_arr, p)
    return prepare_output_array(val, type_output) * (1 / u.km)


def surface_refractivity(hs: NumberLike, N0: NumberLike = 315.0, h0: NumberLike = 7.35) -> u.Quantity:
    """Compute the surface radio refractivity Ns from sea-level refractivity N0.

    Implements Recommendation ITU-R P.453-14 Annex 1 §2.1 Eq. (12):
    ``Ns = N0 * exp(-hs / h0)``.

    Parameters
    ----------
    hs : number, sequence, or Quantity
        Height of the Earth's surface above mean sea level (km).
    N0 : number, sequence, or Quantity, optional
        Average value of atmospheric refractivity extrapolated to sea level
        (N-units). Default is 315.0.
    h0 : number, sequence, or Quantity, optional
        Scale height (km). Default is 7.35 km.

    Returns
    -------
    Ns : Quantity
        Surface radio refractivity (N-units, dimensionless).

    References
    ----------
    [1] The radio refractive index: its formula and refractivity data
    https://www.itu.int/rec/R-REC-P.453/en
    """
    hs_val = prepare_quantity(hs, u.km, "Surface height")
    N0_val = prepare_quantity(N0, u.dimensionless_unscaled, "Sea-level refractivity")
    h0_val = prepare_quantity(h0, u.km, "Scale height")
    val = __model.surface_refractivity(hs_val, N0=N0_val, h0=h0_val)
    return val * u.dimensionless_unscaled


def modified_refractivity(N: NumberLike, h: NumberLike) -> u.Quantity:
    """Compute the modified refractivity M(h) used to characterize ducts.

    Implements Recommendation ITU-R P.453-14 Annex 1 §5 Eq. (17):
    ``M(h) = N(h) + 157 * h``. Available for ITU-R P.453-8 and later.

    Parameters
    ----------
    N : number, sequence, or Quantity
        Radio refractivity at height ``h`` (N-units).
    h : number, sequence, or Quantity
        Height above the surface (km).

    Returns
    -------
    M : Quantity
        Modified refractivity (M-units, dimensionless).

    References
    ----------
    [1] The radio refractive index: its formula and refractivity data
    https://www.itu.int/rec/R-REC-P.453/en
    """
    N_val = prepare_quantity(N, u.dimensionless_unscaled, "Radio refractivity")
    h_val = prepare_quantity(h, u.km, "Height")
    val = __model.modified_refractivity(N_val, h_val)
    return val * u.dimensionless_unscaled
