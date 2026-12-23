# -*- coding: utf-8 -*-
"""
``itur.utils`` is a utilities library for ITU-Rpy.

This utility library for ITU-Rpy contains methods to:

* Load data and build an interpolator object.
* Prepare the input and output arrays, and handle unit transformations.
* Compute distances and elevation angles between points on Earth or in space.
"""
from __future__ import absolute_import
from __future__ import division
from __future__ import print_function

import os
import numbers
import numpy as np

from pyproj import Geod
from astropy import units as u

from itur.data_manager import resolve_data_path


# Set the basepath for the module and the basepath for the data
dir_path = os.path.dirname(os.path.realpath(__file__))
dataset_dir = os.path.join(dir_path, 'data/')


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
__wgs84_geod__ = Geod(ellps='WGS84')

# A very small quantity used to avoid log(0) errors.
EPSILON = 1e-9


def load_data_interpolator(path_lat, path_lon, path_data, interp_fcn,
                           flip_ud=True):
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
    vals = load_data(os.path.join(dataset_dir, path_data))
    lats = load_data(os.path.join(dataset_dir, path_lat))
    lons = load_data(os.path.join(dataset_dir, path_lon))
    if flip_ud:
        return interp_fcn(np.flipud(lats), lons, np.flipud(vals))
    else:
        return interp_fcn(lats, lons, vals)


def load_data(path, is_text=False, **kwargs):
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

    Returns
    -------
    data : numpy.ndarray
        NumPy array with the data. Numerical data is returned as float.
    """
    # TODO: Change method to allow for HDF5 data too
    resolved_path = resolve_data_path(path)
    if not os.path.isfile(resolved_path):
        raise RuntimeError(f"The path provided is not a file - {resolved_path}")

    _, file_extension = os.path.splitext(resolved_path)

    if file_extension == '.npz':
        with np.load(resolved_path) as npz_data:
            data = npz_data['arr_0']
    elif file_extension == '.npy':
        data = np.load(resolved_path)
    elif file_extension == '.txt':
        if is_text:
            data = np.loadtxt(
                resolved_path, dtype=np.bytes_, delimiter=',', **kwargs
            )
        else:
            data = np.genfromtxt(
                resolved_path, dtype=float, delimiter=',', **kwargs
            )
    else:
        raise ValueError(
            f"Unsupported file extension '{file_extension}' for file: "
            f"{resolved_path}"
        )

    return data


def get_input_type(inpt):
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
    else:
        return type(inpt)


def prepare_input_array(input_array):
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


def prepare_output_array(output_array, type_input=None):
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
    if isinstance(value, np.ndarray) or isinstance(value, list):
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
    else:
        return value


def prepare_quantity(value, units=None, name_val=None):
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
        elif units in [u.K, u.deg_C, u.Kelvin, u.Celsius, u.imperial.deg_F]:
            return value.to(units, equivalencies=u.temperature()).value
        else:
            return value.to(units).value
    # Process numbers and numpy arrays
    elif (
        isinstance(value, (numbers.Number, np.number, np.ndarray))
        and units is not None
    ):
        return value
    # Process lists and tuples
    elif isinstance(value, (list, tuple)) and units is not None:
        return np.array([prepare_quantity(v, units, name_val) for v in value])
    else:
        raise ValueError('%s has not the correct format. It must be a value,'
                         'sequence, array, or a Quantity with %s units' %
                         (name_val, str(units)))


def compute_distance_earth_to_earth(lat_p, lon_p, lat_grid, lon_grid,
                                    method=None):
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
            return compute_distance_earth_to_earth_wgs84(
                lat_p, lon_p, lat_grid, lon_grid
            )
        return compute_distance_earth_to_earth_haversine(
            lat_p, lon_p, lat_grid, lon_grid
        )

    if isinstance(method, str):
        method_norm = method.lower()
        if method_norm == 'wgs84':
            return compute_distance_earth_to_earth_wgs84(
                lat_p, lon_p, lat_grid, lon_grid
            )
        if method_norm == 'haversine':
            return compute_distance_earth_to_earth_haversine(
                lat_p, lon_p, lat_grid, lon_grid
            )

    raise ValueError(
        f"Unknown distance calculation method '{method}'. "
        "Valid methods are 'WGS84', 'Haversine', or None."
    )


def compute_distance_earth_to_earth_wgs84(lat_p, lon_p, lat_grid, lon_grid):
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
    lat_p = lat_p * np.ones_like(lat_grid)
    lon_p = lon_p * np.ones_like(lon_grid)
    _a, _b, d = __wgs84_geod__.inv(lon_p, lat_p, lon_grid, lat_grid)
    return d / 1e3


def compute_distance_earth_to_earth_haversine(lat_p, lon_p,
                                              lat_grid, lon_grid):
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
    RE = 6371.0  # Radius of the Earth, km

    lat1 = np.deg2rad(lat_grid)
    lat2 = np.deg2rad(lat_p)
    lon1 = np.deg2rad(lon_grid)
    lon2 = np.deg2rad(lon_p)

    dlat = lat2 - lat1
    dlon = lon2 - lon1

    # Compute the distance
    a = np.clip((np.sin(dlat / 2.0))**2 + np.cos(lat1) * np.cos(lat2) *
                (np.sin(dlon / 2))**2, 0, 1)
    c = 2 * np.arcsin(np.sqrt(a))
    d = RE * c
    return d


def regular_lat_lon_grid(resolution_lat=1, resolution_lon=1, lon_start_0=False,
                         lat_min=-90, lat_max=90, lon_min=-180, lon_max=180):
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
        lon, lat = np.meshgrid(np.arange(lon_min + 180.0, lon_max + 180.0,
                                         resolution_lon),
                               np.arange(lat_max, lat_min, - resolution_lat))
    else:
        lon, lat = np.meshgrid(np.arange(lon_min, lon_max, resolution_lon),
                               np.arange(lat_max, lat_min, - resolution_lat))

    return lat, lon


def elevation_angle(h, lat_s, lon_s, lat_grid, lon_grid):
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
        ``(lat_grid, lon_grid)`` (degrees).

    References
    ----------
    [1] G. Maral and M. Bousquet, "Satellite Communications Systems: Systems,
    Techniques and Technology," Wiley, 5th ed., 2009.
    """
    h = prepare_quantity(h, u.km, name_val='Orbital altitude of the satellite')

    RE = 6371.0     # Radius of the Earth (km)
    rs = RE + h

    # Transform latitude_longitude values to radians
    lat1 = np.deg2rad(lat_grid)
    lat2 = np.deg2rad(lat_s)
    lon1 = np.deg2rad(lon_grid)
    lon2 = np.deg2rad(lon_s)

    # Compute the elevation angle as described in
    gamma = np.arccos(
        np.clip(np.sin(lat2) * np.sin(lat1) +
                np.cos(lat1) * np.cos(lat2) * np.cos(lon2 - lon1), -1, 1))
    elevation = np.arccos(np.sin(gamma) /
                          np.sqrt(1 + (RE / rs)**2 -
                                  2 * (RE / rs) * np.cos(gamma)))  # In radians

    return np.rad2deg(elevation)
