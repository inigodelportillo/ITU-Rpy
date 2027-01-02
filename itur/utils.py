"""
``itur.utils`` is a utilities library for ITU-Rpy.

This utility library for ITU-Rpy contains methods to:

* Load data and build an interpolator object.
* Prepare the input and output arrays, and handle unit transformations.
* Compute distances and elevation angles between points on Earth or in space.
"""

from __future__ import annotations

import numbers
from collections.abc import Callable
from pathlib import Path
from typing import Any, overload

import numpy as np
import numpy.typing as npt
from astropy import units as u
from pyproj import Geod

from itur._typing import DistanceMethod, NumberLike, PathLike, ScalarLike
from itur.constants import EARTH_RADIUS_KM
from itur.data_manager import resolve_data_path

# Set the basepath for the module and the basepath for the data
dir_path: Path = Path(__file__).resolve().parent
dataset_dir: Path = dir_path / "data"


# Define numeric types including numpy types
__NUMERIC_TYPES__ = (
    numbers.Number,
    np.number,
    int,
    float,
    complex,
    np.float16,
    np.float32,
    np.float64,
    np.int8,
    np.int16,
    np.int32,
    np.int64,
)

# Define the geodetic system using the WGS-84 ellipsoid
__wgs84_geod__ = Geod(ellps="WGS84")

# A very small quantity used to avoid log(0) errors.
EPSILON: float = 1e-9


def load_data_interpolator(
    path_lat: PathLike,
    path_lon: PathLike,
    path_data: PathLike,
    interp_fcn: Callable[[np.ndarray[Any, Any], np.ndarray[Any, Any], np.ndarray[Any, Any]], Any],
    flip_ud: bool = True,
) -> Any:
    """Load a lat-lon tabulated dataset and build an interpolator.

    Parameters
    ----------
    path_lat : string
        Path for the file containing the latitude values.
    path_lon : string
        Path for the file containing the longitude values.
    path_data : string
        Path for the file containing the data values.
    interp_fcn : callable
        The interpolation function to be used.
    flip_ud : bool, optional
        Whether to flip the latitude and data arrays along the first axis. This
        is an artifact of the format that the ITU uses to encode its data,
        which is inconsistent across recommendations (in some recommendations,
        latitudes are sorted in ascending order, while in others they are
        sorted in descending order). Default is True.

    Returns
    -------
    interp : callable
        An interpolator that, given a latitude-longitude pair, returns the
        data value.
    """
    vals = load_data(dataset_dir / path_data)
    lats = load_data(dataset_dir / path_lat)
    lons = load_data(dataset_dir / path_lon)
    if flip_ud:
        return interp_fcn(np.flipud(lats), lons, np.flipud(vals))
    return interp_fcn(lats, lons, vals)


def load_data(path: PathLike, is_text: bool = False, **kwargs: Any) -> np.ndarray[Any, Any]:
    """Load data files from ``./itur/data/`` or the local data cache.

    Loads data from a comma-separated values or numpy file. If the requested
    dataset is not bundled locally and is registered in ``itur.data_registry``,
    it is downloaded on demand via ``itur.data_manager``.

    Parameters
    ----------
    path : string
        Path of the data to load.
    is_text : bool, optional
        Indicates whether the data is text (``True``) or numerical (``False``).
        Default value is ``False``.
    **kwargs : dict
        Additional keyword arguments forwarded to ``numpy.loadtxt`` (when
        ``is_text=True``) or ``numpy.genfromtxt`` (when ``is_text=False``)
        for ``.txt`` files.

    Returns
    -------
    data : numpy.ndarray
        NumPy array with the data. Numerical data is returned as float.
    """
    # TODO: Change method to allow for HDF5 data too
    resolved_path = Path(resolve_data_path(path))
    if not resolved_path.is_file():
        raise RuntimeError(f"The path provided is not a file - {resolved_path}")

    file_extension = resolved_path.suffix

    if file_extension == ".npz":
        with np.load(resolved_path) as npz_data:
            data: np.ndarray[Any, Any] = npz_data["arr_0"]
    elif file_extension == ".npy":
        data = np.load(resolved_path)
    elif file_extension == ".txt":
        if is_text:
            data = np.loadtxt(resolved_path, dtype=np.bytes_, delimiter=",", **kwargs)
        else:
            data = np.genfromtxt(resolved_path, dtype=float, delimiter=",", **kwargs)
    else:
        raise ValueError(f"Unsupported file extension '{file_extension}' for file: {resolved_path}")

    return data


def get_input_type(inpt: Any) -> type[Any]:
    """Return the type of the input.

    If the input is an object of type ``Quantity``, it returns the type of the
    associated value.

    Parameters
    ----------
    inpt : object
        The input object.

    Returns
    -------
    input_type : type
        The type of the input.
    """
    if isinstance(inpt, u.Quantity):
        return type(inpt.value)
    return type(inpt)


@overload
def prepare_input_array(input_array: None) -> None: ...


@overload
def prepare_input_array(input_array: npt.ArrayLike) -> np.ndarray[Any, Any]: ...


def prepare_input_array(input_array: npt.ArrayLike | None) -> np.ndarray[Any, Any] | None:
    """Format an array to be a 2-D NumPy array.

    If the contents of ``input_array`` are 0-D or 1-D, it converts it to an
    array with at least two dimensions.

    Parameters
    ----------
    input_array : numpy.ndarray, sequence, or number
        The input value. It can be a scalar, 1-D array, or 2-D array.

    Returns
    -------
    output_array : numpy.ndarray
        A 2-D NumPy array with the input values.
    """
    if input_array is None:
        return None

    return np.atleast_2d(input_array)


def prepare_output_array(output_array: Any, type_input: type[Any] | None = None) -> Any:
    """Format the output to have the same shape and type as the input.

    This function is a generic wrapper to format the output of a function
    to have the same type as the input. ITU-Rpy makes extensive use of NumPy
    arrays, and uses this function to return outputs having the same type
    that was provided in the input of the function.
    """
    # First, differentiate between the units and the value of the output_array
    # since the rest of the function is mainly focused on casting the value
    # of the output_array to the type in type_input
    if isinstance(output_array, u.Quantity):
        value = output_array.value
        unit = output_array.unit
    else:
        value = output_array
        unit = None

    # Squeeze output array to remove singleton dimensions
    if isinstance(value, (np.ndarray, list)):
        value = np.array(value).squeeze()

    # First, cast the output_array to the same type of the input
    # Check if the output array is a 0-D / size-1 number and cast it to a float
    is_size_one = np.asarray(value).size == 1
    if type_input not in (list, np.ndarray) and is_size_one:
        value = float(np.asarray(value).item())

    # Check if the input array was a list and convert appropriately
    elif type_input is list:
        if isinstance(value, np.ndarray):
            value = value.tolist()
        elif not isinstance(value, list):
            value = [value]

    # Restore units if the input had them
    if unit is not None:
        return value * unit
    return value


@overload
def prepare_quantity(value: None, units: u.UnitBase | None = None, name_val: str | None = None) -> None: ...


@overload
def prepare_quantity(value: NumberLike, units: u.UnitBase | None = None, name_val: str | None = None) -> Any: ...


def prepare_quantity(value: NumberLike | None, units: u.UnitBase | None = None, name_val: str | None = None) -> Any:
    """Convert the input to the required units.

    The function verifies that the input has the right units and converts
    it to the desired units. For example, if a value is provided in km
    but subsequent calculations require this value to be in meters, this
    function would be called with ``units=u.m``.

    Parameters
    ----------
    value : astropy.units.Quantity, number, sequence, or numpy.ndarray
        The input value.
    units : astropy.units.Unit, optional
        Desired units of the output.
    name_val : string, optional
        Name of the variable (for debugging purposes).

    Returns
    -------
    q : numpy.ndarray or number
        A NumPy array (or scalar) with the values converted to the desired
        units.
    """
    if value is None:
        return None

    # If the units of the value are a temperature
    if isinstance(value, u.Quantity):
        if value.unit == units:
            return value.value
        if units in [u.K, u.deg_C, u.Kelvin, u.Celsius, u.imperial.deg_F]:
            return value.to(units, equivalencies=u.temperature()).value
        return value.to(units).value
    # Process numbers and numpy arrays
    if isinstance(value, (numbers.Number, np.number, np.ndarray)) and units is not None:
        return value
    # Process lists and tuples
    if isinstance(value, (list, tuple)) and units is not None:
        return np.array([prepare_quantity(v, units, name_val) for v in value])
    raise ValueError(
        f"{name_val} has not the correct format. It must be a value,sequence, array, or a Quantity with {units} units"
    )


def validate_real_numeric(
    value: Any,
    name: str = "value",
    *,
    reject_bool: bool = True,
    reject_none: bool = True,
) -> None:
    """Reject ``None``, complex, and (optionally) boolean values recursively.

    Handles scalars, :class:`astropy.units.Quantity`, sequences, and NumPy
    arrays (including ``object`` arrays) without stripping units.
    """
    if value is None:
        if reject_none:
            raise TypeError(f"{name} cannot be None.")
        return
    if reject_bool and isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be real numeric values, got boolean {value!r}.")
    if isinstance(value, (complex, np.complexfloating)):
        raise TypeError(f"{name} must be real numeric values, got complex {value!r}.")
    if isinstance(value, u.Quantity):
        validate_real_numeric(value.value, name, reject_bool=reject_bool, reject_none=reject_none)
        return
    if isinstance(value, np.ndarray):
        if reject_bool and value.dtype == np.bool_:
            raise TypeError(f"{name} must be real numeric values, got boolean array.")
        if np.issubdtype(value.dtype, np.complexfloating):
            raise TypeError(f"{name} must be real numeric values, got complex array.")
        if value.dtype == object:
            for item in value.flat:
                validate_real_numeric(item, name, reject_bool=reject_bool, reject_none=reject_none)
        return
    if isinstance(value, (list, tuple)):
        for item in value:
            validate_real_numeric(item, name, reject_bool=reject_bool, reject_none=reject_none)


def as_real_float_array(
    value: Any,
    name: str = "value",
    *,
    reject_bool: bool = False,
    fill_masked_nan: bool = False,
) -> np.ndarray[Any, np.dtype[np.floating[Any]]]:
    """Convert ``value`` to a float64 NumPy array, rejecting ``None`` and complex inputs.

    Parameters
    ----------
    value : array-like or astropy.units.Quantity
        Input numeric value.
    name : str, optional
        Parameter name used in error messages.
    reject_bool : bool, optional
        If True, raise ``TypeError`` for boolean scalars or arrays.
    fill_masked_nan : bool, optional
        If True, replace masked entries in ``numpy.ma.MaskedArray`` inputs (or
        array-likes exposing ``.mask`` and ``.filled``) with ``np.nan``.
    """
    if value is None:
        raise TypeError(f"{name} must be a real number, sequence, array, or Quantity, not None.")
    if fill_masked_nan:
        if np.ma.isMaskedArray(value):
            filled = np.ma.filled(value.astype(float), np.nan)
            validate_real_numeric(filled, name, reject_bool=reject_bool)
            return np.asarray(filled, dtype=float)
        if hasattr(value, "mask") and hasattr(value, "filled"):
            filled = value.astype(float).filled(np.nan)
            validate_real_numeric(filled, name, reject_bool=reject_bool)
            return np.asarray(filled, dtype=float)
    arr = np.asarray(value)
    if arr.dtype == object:
        if any(item is None for item in arr.flat):
            raise TypeError(f"{name} must not contain None values.")
        validate_real_numeric(arr, name, reject_bool=reject_bool)
        try:
            arr = np.asarray(arr, dtype=float)
        except (TypeError, ValueError) as exc:
            raise TypeError(f"{name} must be a real number, sequence, array, or Quantity.") from exc
    else:
        validate_real_numeric(arr, name, reject_bool=reject_bool)
    return np.asarray(arr, dtype=float)


def normalize_longitude(lon: Any, *, signed: bool = False) -> np.ndarray[Any, np.dtype[np.floating[Any]]]:
    """Wrap finite longitudes without emitting warnings on ``NaN`` or ``inf``.

    Parameters
    ----------
    lon : array-like
        Longitude angle(s) in degrees.
    signed : bool, optional
        If False (default), wrap finite values to ``[0, 360)``.
        If True, wrap finite values to ``[-180, 180)``.

    Returns
    -------
    numpy.ndarray
        Float64 array of wrapped longitudes with non-finite entries as ``np.nan``.
    """
    if lon is None:
        raise TypeError("Longitude cannot be None.")
    lon_f = np.asarray(lon, dtype=float)
    finite = np.isfinite(lon_f)
    out = np.full(lon_f.shape, np.nan, dtype=float)
    np.mod(lon_f, 360.0, out=out, where=finite)
    if signed:
        out = np.where(finite & (out >= 180.0), out - 360.0, out)
    return out


def prepare_lat_lon(
    lat: NumberLike,
    lon: NumberLike,
    *,
    signed: bool = False,
    safe_wrap: bool = True,
    broadcast: bool = True,
) -> tuple[np.ndarray[Any, Any], np.ndarray[Any, Any], type[Any]]:
    """Convert latitude/longitude inputs to degree arrays, wrap longitude, and infer output type.

    Parameters
    ----------
    lat : number, sequence, numpy.ndarray, or astropy.units.Quantity
        Latitude(s) in degrees (or angular units convertible to degrees).
    lon : number, sequence, numpy.ndarray, or astropy.units.Quantity
        Longitude(s) in degrees (or angular units convertible to degrees).
    signed : bool, optional
        If ``False`` (default), wrap longitudes to ``[0, 360)``.
        If ``True``, wrap longitudes to ``[-180, 180)``.
    safe_wrap : bool, optional
        If ``True`` (default), wrap longitudes via :func:`normalize_longitude`
        (warning-free on ``NaN``/``inf``). If ``False``, use ``np.mod``.
    broadcast : bool, optional
        If ``True`` (default), broadcast ``lat_arr`` and ``lon_arr`` to a
        common shape via :func:`numpy.broadcast_arrays`.

    Returns
    -------
    lat_arr : numpy.ndarray
        Latitude values in degrees.
    lon_arr : numpy.ndarray
        Wrapped longitude values in degrees.
    type_output : type
        Output container type inferred from ``lon`` when ``lat`` is scalar
        and ``lon`` is non-scalar, otherwise from ``lat``.
    """
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    type_output = get_input_type(lon) if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0 else get_input_type(lat)
    lat_arr = prepare_input_array(lat_val)
    lon_arr = prepare_input_array(lon_val)
    if broadcast:
        lat_arr, lon_arr = np.broadcast_arrays(lat_arr, lon_arr)
    if safe_wrap:
        lon_arr = normalize_longitude(lon_arr, signed=signed)
    elif signed:
        lon_arr = np.mod(lon_arr + 180.0, 360.0) - 180.0
    else:
        lon_arr = np.mod(lon_arr, 360)
    return lat_arr, lon_arr, type_output


def log_linear_interp_p(
    val_below: Any,
    val_above: Any,
    p: Any,
    p_below: Any,
    p_above: Any,
) -> Any:
    """Interpolate linearly in ``log(p)`` between bracketing probability levels.

    Evaluates
    ``val_below + (val_above - val_below) * (np.log(p) - np.log(p_below)) / (np.log(p_above) - np.log(p_below))``.

    Parameters
    ----------
    val_below : float or array_like
        Value(s) evaluated at ``p_below``.
    val_above : float or array_like
        Value(s) evaluated at ``p_above``.
    p : float or array_like
        Target exceedance probability (%).
    p_below : float or array_like
        Lower bracketing probability level (%).
    p_above : float or array_like
        Upper bracketing probability level (%).

    Returns
    -------
    val : float or numpy.ndarray
        Log-linearly interpolated value(s) at ``p``.
    """
    return val_below + (val_above - val_below) * (np.log(p) - np.log(p_below)) / (np.log(p_above) - np.log(p_below))


def require_int(
    value: Any,
    name: str = "value",
    *,
    min_value: int | None = None,
    odd: bool = False,
    allow_integral_float: bool = False,
) -> int:
    """Validate that ``value`` is a scalar integer, rejecting booleans.

    Parameters
    ----------
    value : int, numpy.integer, or float
        Value to validate.
    name : str, optional
        Parameter name used in error messages.
    min_value : int, optional
        Inclusive lower bound.
    odd : bool, optional
        If True, require ``value % 2 == 1``.
    allow_integral_float : bool, optional
        If True, accept finite floating-point numbers representing exact integers.
    """
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be an integer, got boolean {value!r}.")
    if isinstance(value, (int, np.integer)):
        result = int(value)
    elif allow_integral_float and isinstance(value, (float, np.floating)):
        fval = float(value)
        if not np.isfinite(fval) or fval != int(fval):
            raise ValueError(f"{name} must be a whole number, got {value!r}.")
        result = int(fval)
    else:
        raise TypeError(f"{name} must be an integer, got {value!r}.")

    if min_value is not None and result < min_value:
        raise ValueError(f"{name} must be >= {min_value}, got {result}.")
    if odd and result % 2 == 0:
        raise ValueError(f"{name} must be an odd integer, got {result}.")
    return result


def compute_distance_earth_to_earth(
    lat_p: float | int,
    lon_p: float | int,
    lat_grid: npt.ArrayLike,
    lon_grid: npt.ArrayLike,
    method: DistanceMethod | None = None,
) -> np.ndarray[Any, Any]:
    """Compute the distance between a point and a grid of (lat, lon) points.

    If the number of elements in ``lat_grid`` is smaller than 100,000, this
    function uses the WGS84 inverse method; otherwise it uses the Haversine
    formula.

    Parameters
    ----------
    lat_p : number
        Latitude of the point P (degrees).
    lon_p : number
        Longitude of the point P (degrees).
    lat_grid : number, sequence, or numpy.ndarray
        Grid of latitude points to which to compute the distance (degrees).
    lon_grid : number, sequence, or numpy.ndarray
        Grid of longitude points to which to compute the distance (degrees).
    method : str, optional
        Distance calculation method: ``'WGS84'``, ``'Haversine'``, or
        ``None`` (automatic selection based on ``np.size(lat_grid) < 100_000``).

    Returns
    -------
    d : numpy.ndarray
        Distance between the point P and each point in ``(lat_grid, lon_grid)``
        (km).
    """
    if method is None:
        if np.size(lat_grid) < 100_000:
            return compute_distance_earth_to_earth_wgs84(lat_p, lon_p, lat_grid, lon_grid)
        return compute_distance_earth_to_earth_haversine(lat_p, lon_p, lat_grid, lon_grid)

    if isinstance(method, str):
        method_norm = method.lower()
        if method_norm == "wgs84":
            return compute_distance_earth_to_earth_wgs84(lat_p, lon_p, lat_grid, lon_grid)
        if method_norm == "haversine":
            return compute_distance_earth_to_earth_haversine(lat_p, lon_p, lat_grid, lon_grid)

    raise ValueError(f"Unknown distance calculation method '{method}'. Valid methods are 'WGS84', 'Haversine', or None.")


def compute_distance_earth_to_earth_wgs84(
    lat_p: float | int, lon_p: float | int, lat_grid: npt.ArrayLike, lon_grid: npt.ArrayLike
) -> np.ndarray[Any, Any]:
    """Compute the distance between points using the WGS84 inverse method.

    Computes the distance between a point P at ``(lat_p, lon_p)`` and a matrix
    of latitudes and longitudes ``(lat_grid, lon_grid)`` using the WGS84
    inverse method.

    Parameters
    ----------
    lat_p : number
        Latitude of the point P (degrees).
    lon_p : number
        Longitude of the point P (degrees).
    lat_grid : number, sequence, or numpy.ndarray
        Grid of latitude points to which to compute the distance (degrees).
    lon_grid : number, sequence, or numpy.ndarray
        Grid of longitude points to which to compute the distance (degrees).

    Returns
    -------
    d : numpy.ndarray
        Distance between the point P and each point in ``(lat_grid, lon_grid)``
        (km).
    """
    lat_p_arr = lat_p * np.ones_like(lat_grid)
    lon_p_arr = lon_p * np.ones_like(lon_grid)
    _a, _b, d = __wgs84_geod__.inv(lon_p_arr, lat_p_arr, lon_grid, lat_grid)
    return d / 1e3


def compute_distance_earth_to_earth_haversine(
    lat_p: float | int, lon_p: float | int, lat_grid: npt.ArrayLike, lon_grid: npt.ArrayLike
) -> np.ndarray[Any, Any]:
    """Compute the distance between points using the Haversine formula.

    Computes the distance between a point P at ``(lat_p, lon_p)`` and a matrix
    of latitudes and longitudes ``(lat_grid, lon_grid)`` using the Haversine
    formula.

    Parameters
    ----------
    lat_p : number
        Latitude of the point P (degrees).
    lon_p : number
        Longitude of the point P (degrees).
    lat_grid : number, sequence, or numpy.ndarray
        Grid of latitude points to which to compute the distance (degrees).
    lon_grid : number, sequence, or numpy.ndarray
        Grid of longitude points to which to compute the distance (degrees).

    Returns
    -------
    d : numpy.ndarray
        Distance between the point P and each point in ``(lat_grid, lon_grid)``
        (km).

    References
    ----------
    This is based on the Haversine formula.
    """
    RE = EARTH_RADIUS_KM  # Radius of the Earth, km

    lat1 = np.deg2rad(np.asarray(lat_grid, dtype=float))
    lat2 = np.deg2rad(lat_p)
    lon1 = np.deg2rad(np.asarray(lon_grid, dtype=float))
    lon2 = np.deg2rad(lon_p)

    dlat = lat2 - lat1
    dlon = lon2 - lon1

    # Compute the distance
    a = np.clip((np.sin(dlat / 2.0)) ** 2 + np.cos(lat1) * np.cos(lat2) * (np.sin(dlon / 2)) ** 2, 0, 1)
    c = 2 * np.arcsin(np.sqrt(a))
    d: np.ndarray[Any, Any] = RE * c
    return d


def regular_lat_lon_grid(
    resolution_lat: float = 1,
    resolution_lon: float = 1,
    lon_start_0: bool = False,
    lat_min: float = -90,
    lat_max: float = 90,
    lon_min: float = -180,
    lon_max: float = 180,
) -> tuple[np.ndarray[Any, Any], np.ndarray[Any, Any]]:
    """Build regular latitude and longitude matrices.

    Builds latitude and longitude coordinate matrices with resolution
    ``resolution_lat`` and ``resolution_lon``.

    Parameters
    ----------
    resolution_lat : number, optional
        Resolution for the latitude axis (deg). Default is 1.
    resolution_lon : number, optional
        Resolution for the longitude axis (deg). Default is 1.
    lon_start_0 : bool, optional
        Indicates whether the longitude is indexed using a 0 to 360 scale
        (True) or a -180 to 180 scale (False). Default value is False.
    lat_min : number, optional
        Minimum latitude of the grid (deg). Default is -90.
    lat_max : number, optional
        Maximum latitude of the grid (deg). Default is 90.
    lon_min : number, optional
        Minimum longitude of the grid (deg). Default is -180.
    lon_max : number, optional
        Maximum longitude of the grid (deg). Default is 180.

    Returns
    -------
    lat : numpy.ndarray
        Grid of latitude coordinates (deg).
    lon : numpy.ndarray
        Grid of longitude coordinates (deg).
    """
    if lon_start_0:
        lon, lat = np.meshgrid(
            np.arange(lon_min + 180.0, lon_max + 180.0, resolution_lon), np.arange(lat_max, lat_min, -resolution_lat)
        )
    else:
        lon, lat = np.meshgrid(np.arange(lon_min, lon_max, resolution_lon), np.arange(lat_max, lat_min, -resolution_lat))

    return lat, lon


def elevation_angle(
    h: ScalarLike,
    lat_s: float | int,
    lon_s: float | int,
    lat_grid: npt.ArrayLike,
    lon_grid: npt.ArrayLike,
) -> np.ndarray[Any, Any]:
    """Compute the elevation angle between a satellite and a point on Earth.

    Computes the elevation angle between a satellite located in an orbit
    at height ``h`` above coordinates ``(lat_s, lon_s)`` and a matrix
    of latitudes and longitudes ``(lat_grid, lon_grid)``.

    Parameters
    ----------
    h : float or Quantity
        Orbital altitude of the satellite (km).
    lat_s : float
        Latitude of the sub-satellite point (degrees).
    lon_s : float
        Longitude of the sub-satellite point (degrees).
    lat_grid : number, sequence, or numpy.ndarray
        Grid of latitude points to which to compute the elevation angle
        (degrees).
    lon_grid : number, sequence, or numpy.ndarray
        Grid of longitude points to which to compute the elevation angle
        (degrees).

    Returns
    -------
    elevation : numpy.ndarray
        Elevation angle between the satellite and each point in
        ``(lat_grid, lon_grid)`` (degrees). It is negative where the
        satellite is below the horizon.

    References
    ----------
    [1] G. Maral and M. Bousquet, "Satellite Communications Systems: Systems,
    Techniques and Technology," Wiley, 5th ed., 2009.
    """
    h_km = prepare_quantity(h, u.km, name_val="Orbital altitude of the satellite")

    RE = EARTH_RADIUS_KM  # Radius of the Earth (km)
    rs = RE + h_km

    # Transform latitude_longitude values to radians
    lat1 = np.deg2rad(np.asarray(lat_grid, dtype=float))
    lat2 = np.deg2rad(lat_s)
    lon1 = np.deg2rad(np.asarray(lon_grid, dtype=float))
    lon2 = np.deg2rad(lon_s)

    # Compute the elevation angle as described in
    gamma = np.arccos(np.clip(np.sin(lat2) * np.sin(lat1) + np.cos(lat1) * np.cos(lat2) * np.cos(lon2 - lon1), -1, 1))
    # arctan2 keeps the sign: the elevation is negative beyond the horizon (cos(gamma) < RE / rs)
    elevation = np.arctan2(np.cos(gamma) - RE / rs, np.sin(gamma))  # In radians

    return np.rad2deg(elevation)
