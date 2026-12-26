from __future__ import annotations

import warnings
from typing import Literal

import numpy as np
from astropy import units as u

from itur._typing import NumberLike
from itur.models.itu1511 import topographic_altitude
from itur.utils import (
    dataset_dir,
    get_input_type,
    load_data,
    prepare_input_array,
    prepare_output_array,
    prepare_quantity,
)

_AVAILABLE_P = np.array(
    [
        0.01,
        0.02,
        0.03,
        0.05,
        0.1,
        0.2,
        0.3,
        0.5,
        1.0,
        2.0,
        3.0,
        5.0,
        10.0,
        20.0,
        30.0,
        50.0,
        60.0,
        70.0,
        80.0,
        90.0,
        95.0,
        99.0,
    ],
    dtype=float,
)

_P_FILE_SUFFIX = {
    "mean": "mean",
    0.01: "001",
    0.02: "002",
    0.03: "003",
    0.05: "005",
    0.1: "01",
    0.2: "02",
    0.3: "03",
    0.5: "05",
    1.0: "1",
    2.0: "2",
    3.0: "3",
    5.0: "5",
    10.0: "10",
    20.0: "20",
    30.0: "30",
    50.0: "50",
    60.0: "60",
    70.0: "70",
    80.0: "80",
    90.0: "90",
    95.0: "95",
    99.0: "99",
}

_LATLON_STEP = 0.25
_N_LAT = 721  # -90.0 to +90.0 in steps of 0.25 deg
_N_LON = 1441  # -180.0 to +180.0 in steps of 0.25 deg


def _resolve_p_bounds(p):
    """Resolve exceedance probability ``p`` into ``(p_below, p_above, is_exact)``.

    Returns ``(None, None, False)`` for non-finite, non-positive, or ``> 100``
    numeric ``p``.
    """
    if p is None:
        return "mean", "mean", True
    if isinstance(p, str):
        if p == "mean":
            return "mean", "mean", True
        raise ValueError(
            f"Invalid exceedance probability '{p}' for ITU-R P.2145. "
            "Expected 'mean', None, or a numeric percentage in [0.01, 99]."
        )

    p_val = float(p)
    if not np.isfinite(p_val) or p_val <= 0 or p_val > 100:
        return None, None, False

    if p_val < _AVAILABLE_P[0] or p_val > _AVAILABLE_P[-1]:
        warnings.warn(
            "Recommendation ITU-R P.2145 digital maps are only defined for probabilities p between 0.01% and 99%",
            RuntimeWarning,
            stacklevel=2,
        )

    if p_val in _P_FILE_SUFFIX:
        return p_val, p_val, True

    idx = int(_AVAILABLE_P.searchsorted(p_val, side="right")) - 1
    idx = int(np.clip(idx, 0, len(_AVAILABLE_P) - 2))
    return float(_AVAILABLE_P[idx]), float(_AVAILABLE_P[idx + 1]), False


def _scale_grid_values(vals, scale_heights, alt_f, z_ground, mode):
    """Scale values at the 4 surrounding grid points from ``z_ground`` to ``alt_f``."""
    delta_h = alt_f - z_ground
    if mode == "exp":
        return vals * np.exp(-delta_h / scale_heights)
    if mode == "linear":
        return vals + scale_heights * delta_h
    raise ValueError(f"Unknown scaling mode '{mode}'.")


def _sample_four_corners(grid, R, C):
    """Extract values at the 4 surrounding grid points as a ``(4, N)`` array."""
    return np.array(
        [
            grid[R, C],
            grid[R + 1, C],
            grid[R, C + 1],
            grid[R + 1, C + 1],
        ],
        dtype=float,
    )


def _bilinear_combine(corners, w00, w10, w01, w11):
    """Combine 4 surrounding corner values using ITU-R P.1144 bilinear weights."""
    # Skip zero-weight corners so inf * 0.0 does not produce NaN at exact grid
    # nodes when extreme negative altitude overflows exponential scaling.
    result = np.zeros_like(w00, dtype=float)
    for corner, weight in zip(corners, (w00, w10, w01, w11), strict=True):
        active = weight != 0.0
        if np.any(active):
            result[active] += corner[active] * weight[active]
    return result


def __interpolator_2145__(model, map_getter, scale_height_getter, scaling_mode, lat, lon, p, alt=None):
    """Spatial, altitude, and statistical interpolation per ITU-R P.2145-0 Section 2.

    Follows Section 2.1 (CCDF exceedance probability) and Section 2.2 (annual
    mean) of Recommendation ITU-R P.2145-0:
    1. If ``alt`` is ``None``, obtain target height above mean sea level from
       Recommendation ITU-R P.1511.
    2. Retrieve the parameter, scale height, and ``Z_ground`` at the 4
       surrounding 0.25-deg grid points.
    3. Scale the 4 corner values from ``Z_ground`` to ``alt``.
    4. Perform bilinear interpolation per ITU-R P.1144 Annex 1.
    5. For exceedance probabilities not on the tabulated grid, interpolate
       linearly in ``X`` versus ``log10(p)``.
    """
    if alt is None:
        lat_b, lon_b = np.broadcast_arrays(lat, lon)
        alt_b = None
    else:
        lat_b, lon_b, alt_b = np.broadcast_arrays(lat, lon, alt)

    out_shape = lat_b.shape
    lat_f = np.asarray(lat_b, dtype=float).ravel()
    lon_f = np.asarray(lon_b, dtype=float).ravel()

    p_below, p_above, p_exact = _resolve_p_bounds(p)
    if p_below is None:
        return np.full(out_shape, np.nan, dtype=float)

    invalid = ~np.isfinite(lat_f) | ~np.isfinite(lon_f) | (lat_f < -90.0) | (lat_f > 90.0)
    lat_safe = np.where(invalid, 0.0, np.clip(lat_f, -90.0, 90.0))
    lon_safe = np.zeros_like(lon_f, dtype=float)
    valid = ~invalid
    if np.any(valid):
        lon_safe[valid] = np.mod(lon_f[valid] + 180.0, 360.0) - 180.0

    # Grid indices for the 0.25 deg grid: lat in [-90, 90], lon in [-180, 180]
    r = (lat_safe + 90.0) / _LATLON_STEP
    c = (lon_safe + 180.0) / _LATLON_STEP
    R = np.clip(np.floor(r).astype(int), 0, _N_LAT - 2)
    C = np.clip(np.floor(c).astype(int), 0, _N_LON - 2)

    w00 = (R + 1 - r) * (C + 1 - c)
    w10 = (r - R) * (C + 1 - c)
    w01 = (R + 1 - r) * (c - C)
    w11 = (r - R) * (c - C)

    # Target altitude: local data if provided, else ITU-R P.1511 (Section 2.1a / 2.2a)
    if alt_b is None:
        alt_f = topographic_altitude(lat_safe, lon_safe).to(u.km).value.ravel()
    else:
        alt_f = np.asarray(alt_b, dtype=float).ravel()
        invalid = invalid | ~np.isfinite(alt_f)
        alt_f = np.where(invalid, 0.0, alt_f)

    z_corners = _sample_four_corners(model._get_z_ground(), R, C)
    sch_corners = _sample_four_corners(scale_height_getter(), R, C)

    corners_a = _sample_four_corners(map_getter(p_above), R, C)
    scaled_a = _scale_grid_values(corners_a, sch_corners, alt_f, z_corners, scaling_mode)
    val_a = _bilinear_combine(scaled_a, w00, w10, w01, w11)

    if p_exact:
        res = val_a
    else:
        corners_b = _sample_four_corners(map_getter(p_below), R, C)
        scaled_b = _scale_grid_values(corners_b, sch_corners, alt_f, z_corners, scaling_mode)
        val_b = _bilinear_combine(scaled_b, w00, w10, w01, w11)
        p_num = float(p)
        w_p = (np.log(p_num) - np.log(p_below)) / (np.log(p_above) - np.log(p_below))
        both_inf = np.isinf(val_a) & np.isinf(val_b) & (np.sign(val_a) == np.sign(val_b))
        res = np.empty_like(val_a, dtype=float)
        res[both_inf] = val_a[both_inf]
        not_both_inf = ~both_inf
        if np.any(not_both_inf):
            res[not_both_inf] = val_b[not_both_inf] + (val_a[not_both_inf] - val_b[not_both_inf]) * w_p

    res = np.where(invalid | np.isnan(res), np.nan, np.maximum(res, 0.0))
    return res.reshape(out_shape)


class __ITU2145:
    """Private class to model the ITU-R P.2145 recommendations.

    Digital maps related to the calculation of gaseous attenuation and related
    effects (surface total barometric pressure, surface temperature, surface
    water vapour density, and integrated water vapour content).

    Available versions:
       * P.2145-0 (2022-08) (Current version)
    """

    def __init__(self, version=0):
        if version == 0:
            self.instance = _ITU2145_0()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.2145 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def barometric_surface_pressure(self, lat, lon, p, alt):
        fcn = np.vectorize(
            self.instance.barometric_surface_pressure,
            excluded=[0, 1, 3],
            otypes=[np.ndarray],
        )
        return np.array(fcn(lat, lon, p, alt).tolist())

    def surface_temperature(self, lat, lon, p, alt):
        fcn = np.vectorize(
            self.instance.surface_temperature,
            excluded=[0, 1, 3],
            otypes=[np.ndarray],
        )
        return np.array(fcn(lat, lon, p, alt).tolist())

    def surface_water_vapour_density(self, lat, lon, p, alt):
        fcn = np.vectorize(
            self.instance.surface_water_vapour_density,
            excluded=[0, 1, 3],
            otypes=[np.ndarray],
        )
        return np.array(fcn(lat, lon, p, alt).tolist())

    def total_water_vapour_content(self, lat, lon, p, alt):
        fcn = np.vectorize(
            self.instance.total_water_vapour_content,
            excluded=[0, 1, 3],
            otypes=[np.ndarray],
        )
        return np.array(fcn(lat, lon, p, alt).tolist())


class _ITU2145_0:
    """Implementation of Recommendation ITU-R P.2145-0 (2022-08)."""

    def __init__(self):
        self.__version__ = 0
        self.year = 2022
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.2145-0-202208-I/en"

        self._P = {}
        self._T = {}
        self._rho = {}
        self._V = {}

        self._PSCH = None
        self._TSCH = None
        self._VSCH = None
        self._Z_ground = None

    def _load_map(self, cache, prefix, p):
        key = "mean" if p == "mean" else float(p)
        if key not in cache:
            suffix = _P_FILE_SUFFIX[key]
            path = dataset_dir / f"2145/v0_{prefix}_{suffix}.npz"
            cache[key] = load_data(path)
        return cache[key]

    def _get_P_map(self, p):
        return self._load_map(self._P, "P", p)

    def _get_T_map(self, p):
        return self._load_map(self._T, "T", p)

    def _get_rho_map(self, p):
        return self._load_map(self._rho, "RHO", p)

    def _get_V_map(self, p):
        return self._load_map(self._V, "V", p)

    def _get_PSCH(self):
        if self._PSCH is None:
            self._PSCH = load_data(dataset_dir / "2145/v0_PSCH.npz")
        return self._PSCH

    def _get_TSCH(self):
        if self._TSCH is None:
            self._TSCH = load_data(dataset_dir / "2145/v0_TSCH.npz")
        return self._TSCH

    def _get_VSCH(self):
        if self._VSCH is None:
            self._VSCH = load_data(dataset_dir / "2145/v0_VSCH.npz")
        return self._VSCH

    def _get_z_ground(self):
        if self._Z_ground is None:
            self._Z_ground = load_data(dataset_dir / "2145/v0_Z_ground.npz")
        return self._Z_ground

    def barometric_surface_pressure(self, lat, lon, p="mean", alt=None):
        return __interpolator_2145__(
            self,
            map_getter=self._get_P_map,
            scale_height_getter=self._get_PSCH,
            scaling_mode="exp",
            lat=lat,
            lon=lon,
            p=p,
            alt=alt,
        )

    def surface_temperature(self, lat, lon, p="mean", alt=None):
        return __interpolator_2145__(
            self,
            map_getter=self._get_T_map,
            scale_height_getter=self._get_TSCH,
            scaling_mode="linear",
            lat=lat,
            lon=lon,
            p=p,
            alt=alt,
        )

    def surface_water_vapour_density(self, lat, lon, p="mean", alt=None):
        return __interpolator_2145__(
            self,
            map_getter=self._get_rho_map,
            scale_height_getter=self._get_VSCH,
            scaling_mode="exp",
            lat=lat,
            lon=lon,
            p=p,
            alt=alt,
        )

    def total_water_vapour_content(self, lat, lon, p="mean", alt=None):
        return __interpolator_2145__(
            self,
            map_getter=self._get_V_map,
            scale_height_getter=self._get_VSCH,
            scaling_mode="exp",
            lat=lat,
            lon=lon,
            p=p,
            alt=alt,
        )


__model = __ITU2145()


def _prepare_p(p):
    """Normalize exceedance probability ``p`` for ITU-R P.2145 public API."""
    if p is None:
        return "mean"
    if isinstance(p, str):
        if p == "mean":
            return "mean"
        raise ValueError(
            f"Invalid exceedance probability '{p}' for ITU-R P.2145. "
            "Expected 'mean', None, or a numeric percentage in [0.01, 99]."
        )
    return prepare_quantity(p, u.pct, "Percentage of time")


def _prepare_inputs(lat, lon, p, alt):
    """Convert units, determine output type, and broadcast ``(lat, lon, alt)``."""
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    p_val = _prepare_p(p)
    alt_val = prepare_quantity(alt, u.km, "Altitude of the receivers")

    if np.ndim(lat_val) > 0:
        type_output = get_input_type(lat)
    elif np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    elif alt_val is not None and np.ndim(alt_val) > 0:
        type_output = get_input_type(alt)
    elif not isinstance(p_val, str) and np.ndim(p_val) > 0:
        type_output = get_input_type(p)
    else:
        type_output = get_input_type(lat)

    lat_arr = prepare_input_array(lat_val)
    lon_arr = prepare_input_array(lon_val)
    alt_arr = prepare_input_array(alt_val)
    for name, arr in (("Latitude", lat_arr), ("Longitude", lon_arr), ("Altitude", alt_arr)):
        if arr is not None and np.iscomplexobj(arr):
            raise TypeError(f"{name} must be real-valued, not complex.")
    if alt_arr is None:
        lat_arr, lon_arr = np.broadcast_arrays(lat_arr, lon_arr)
    else:
        lat_arr, lon_arr, alt_arr = np.broadcast_arrays(lat_arr, lon_arr, alt_arr)

    return lat_arr, lon_arr, p_val, alt_arr, type_output


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.2145 recommendation currently being used.

    This function changes the model used for the ITU-R P.2145 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 0: Activates Recommendation ITU-R P.2145-0 (2022-08) (Current version)
    """
    global __model
    __model = __ITU2145(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.2145 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def barometric_surface_pressure(
    lat: NumberLike, lon: NumberLike, p: NumberLike | Literal["mean"] | None = None, alt: NumberLike | None = None
) -> u.Quantity:
    """
    Compute the annual surface total (barometric) pressure at a location.

    This method computes the surface total (barometric) pressure exceeded for
    ``p``% of an average year (or the annual mean when ``p`` is ``None`` or
    ``'mean'``) at a desired location on the surface of the Earth, according to
    Recommendation ITU-R P.2145.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg)
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg)
    p : number, Quantity, str, or None, optional
        Percentage of time exceeded for p% of the average year (%). Valid
        numeric range is 0.01% to 99%. If ``None`` or ``'mean'`` (default),
        computes the annual mean surface total pressure.
    alt : number, sequence, or numpy.ndarray, optional
        Altitude of the receivers above mean sea level (km). If ``None``,
        uses the topographical altitude from Recommendation ITU-R P.1511.

    Returns
    -------
    P : Quantity
        Surface total (barometric) pressure (hPa)

    References
    ----------
    [1] Digital maps related to the calculation of gaseous attenuation and
    related effects:
    https://www.itu.int/rec/R-REC-P.2145/en
    """
    lat_arr, lon_arr, p_val, alt_arr, type_output = _prepare_inputs(lat, lon, p, alt)
    val = __model.barometric_surface_pressure(lat_arr, lon_arr, p_val, alt_arr)
    return prepare_output_array(val, type_output) * u.hPa


def surface_temperature(
    lat: NumberLike, lon: NumberLike, p: NumberLike | Literal["mean"] | None = None, alt: NumberLike | None = None
) -> u.Quantity:
    """
    Compute the annual surface temperature at a location.

    This method computes the surface temperature exceeded for ``p``% of an
    average year (or the annual mean when ``p`` is ``None`` or ``'mean'``) at
    a desired location on the surface of the Earth, according to Recommendation
    ITU-R P.2145.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg)
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg)
    p : number, Quantity, str, or None, optional
        Percentage of time exceeded for p% of the average year (%). Valid
        numeric range is 0.01% to 99%. If ``None`` or ``'mean'`` (default),
        computes the annual mean surface temperature.
    alt : number, sequence, or numpy.ndarray, optional
        Altitude of the receivers above mean sea level (km). If ``None``,
        uses the topographical altitude from Recommendation ITU-R P.1511.

    Returns
    -------
    T : Quantity
        Annual surface temperature at the designated location (K)

    References
    ----------
    [1] Digital maps related to the calculation of gaseous attenuation and
    related effects:
    https://www.itu.int/rec/R-REC-P.2145/en
    """
    lat_arr, lon_arr, p_val, alt_arr, type_output = _prepare_inputs(lat, lon, p, alt)
    val = __model.surface_temperature(lat_arr, lon_arr, p_val, alt_arr)
    return prepare_output_array(val, type_output) * u.K


def surface_water_vapour_density(
    lat: NumberLike, lon: NumberLike, p: NumberLike | Literal["mean"] | None = None, alt: NumberLike | None = None
) -> u.Quantity:
    """
    Compute the annual surface water vapour density at a location.

    This method computes the surface water vapour density exceeded for ``p``%
    of an average year (or the annual mean when ``p`` is ``None`` or
    ``'mean'``) at a desired location on the surface of the Earth, according to
    Recommendation ITU-R P.2145.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg)
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg)
    p : number, Quantity, str, or None, optional
        Percentage of time exceeded for p% of the average year (%). Valid
        numeric range is 0.01% to 99%. If ``None`` or ``'mean'`` (default),
        computes the annual mean surface water vapour density.
    alt : number, sequence, or numpy.ndarray, optional
        Altitude of the receivers above mean sea level (km). If ``None``,
        uses the topographical altitude from Recommendation ITU-R P.1511.

    Returns
    -------
    rho : Quantity
        Surface water vapour density (g/m3)

    References
    ----------
    [1] Digital maps related to the calculation of gaseous attenuation and
    related effects:
    https://www.itu.int/rec/R-REC-P.2145/en
    """
    lat_arr, lon_arr, p_val, alt_arr, type_output = _prepare_inputs(lat, lon, p, alt)
    val = __model.surface_water_vapour_density(lat_arr, lon_arr, p_val, alt_arr)
    return prepare_output_array(val, type_output) * u.g / u.m**3


def total_water_vapour_content(
    lat: NumberLike, lon: NumberLike, p: NumberLike | Literal["mean"] | None = None, alt: NumberLike | None = None
) -> u.Quantity:
    """
    Compute the annual integrated (total columnar) water vapour content.

    This method computes the integrated water vapour content exceeded for
    ``p``% of an average year (or the annual mean when ``p`` is ``None`` or
    ``'mean'``) at a desired location on the surface of the Earth, according to
    Recommendation ITU-R P.2145.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg)
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg)
    p : number, Quantity, str, or None, optional
        Percentage of time exceeded for p% of the average year (%). Valid
        numeric range is 0.01% to 99%. If ``None`` or ``'mean'`` (default),
        computes the annual mean integrated water vapour content.
    alt : number, sequence, or numpy.ndarray, optional
        Altitude of the receivers above mean sea level (km). If ``None``,
        uses the topographical altitude from Recommendation ITU-R P.1511.

    Returns
    -------
    V : Quantity
        Integrated water vapour content (kg/m2)

    References
    ----------
    [1] Digital maps related to the calculation of gaseous attenuation and
    related effects:
    https://www.itu.int/rec/R-REC-P.2145/en
    """
    lat_arr, lon_arr, p_val, alt_arr, type_output = _prepare_inputs(lat, lon, p, alt)
    val = __model.total_water_vapour_content(lat_arr, lon_arr, p_val, alt_arr)
    return prepare_output_array(val, type_output) * u.kg / u.m**2
