from __future__ import annotations

from typing import Any

import numpy as np
from astropy import units as u

from itur._typing import IntLike, NumberLike
from itur.models.itu1144 import bilinear_2D_interpolator
from itur.utils import get_input_type, load_data_interpolator, prepare_input_array, prepare_output_array, prepare_quantity


def _validate_coordinate(value: Any, name: str) -> None:
    """Reject None, boolean, and complex coordinates before array coercion."""
    if value is None:
        raise TypeError(f"{name} cannot be None.")
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be real numeric values, got boolean {value!r}.")
    if isinstance(value, (complex, np.complexfloating)):
        raise TypeError(f"{name} must be real numeric values, got complex {value!r}.")
    if isinstance(value, u.Quantity):
        _validate_coordinate(value.value, name)
        return
    if isinstance(value, np.ndarray):
        if value.dtype == np.bool_:
            raise TypeError(f"{name} must be real numeric values, got boolean array.")
        if np.issubdtype(value.dtype, np.complexfloating):
            raise TypeError(f"{name} must be real numeric values, got complex array.")
        if value.dtype == object:
            for item in value.flat:
                _validate_coordinate(item, name)
        return
    if isinstance(value, (list, tuple)):
        for item in value:
            _validate_coordinate(item, name)


class __ITU1510__:
    """Annual mean surface temperature.

    Available versions include:

       * P.1510-1 (2017-06) (Current version)
       * P.1510-0 (2001-02) (Superseded)
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.1510 recommendation.

    def __init__(self, version=1):
        if isinstance(version, (bool, np.bool_)) or not isinstance(version, (int, np.integer)):
            raise TypeError(f"Version must be an integer, got {version!r}.")
        if version == 1:
            self.instance = _ITU1510_1_()
        elif version == 0:
            self.instance = _ITU1510_0_()
        else:
            raise ValueError("Version " + str(version) + " is not implemented for the ITU-R P.1510 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def surface_mean_temperature(self, lat, lon):
        """
        Method to compute the annual mean surface temperature (K).

        The temperature is computed at 2 m above the surface of the Earth.
        """
        return self.instance.temperature(lat, lon)

    def surface_month_mean_temperature(self, lat, lon, m):
        # Abstract method to compute the monthly surface mean temperature
        if isinstance(self.instance, _ITU1510_0_):
            return self.instance.surface_month_mean_temperature(lat, lon, m)
        if isinstance(m, u.Quantity):
            raise TypeError(f"Month index m must be an integer between 1 and 12, got {m!r}.")
        fcn = np.vectorize(self.instance.surface_month_mean_temperature, excluded=[0, 1], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, m).tolist())


class _ITU1510_1_:
    def __init__(self):
        self.__version__ = 1
        self.year = 2017
        self.month = 6
        self.link = "https://www.itu.int/rec/R-REC-P.1510-1-201706-I/en"

        self.__months = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]
        self._temperature = {}
        self._month_temperature = {}

    def temperature(self, lat, lon):
        if not self._temperature:
            self._temperature = load_data_interpolator(
                "1510/v1_lat.npz", "1510/v1_lon.npz", "1510/v1_t_annual.npz", bilinear_2D_interpolator
            )

        lon = np.where(lon > 180, lon - 360, lon)
        return self._temperature(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def month_temperature(self, lat, lon, m):
        if isinstance(m, (bool, np.bool_)) or not isinstance(m, (int, np.integer)):
            raise TypeError(f"Month index m must be an integer between 1 and 12, got {m!r}.")
        m_int = int(m)
        if m_int not in self.__months:
            raise ValueError(f"Month index m must be between 1 and 12, got {m!r}.")
        if not self._month_temperature:
            for _m in self.__months:
                self._month_temperature[_m] = load_data_interpolator(
                    "1510/v1_lat.npz",
                    "1510/v1_lon.npz",
                    f"1510/v1_t_month{_m:02d}.npz",
                    bilinear_2D_interpolator,
                )

        lon = np.where(lon > 180, lon - 360, lon)
        return self._month_temperature[m_int](np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def surface_mean_temperature(self, lat, lon):
        """
        Method to compute the annual mean surface temperature (K) at 2 m
        above the surface of the Earth.
        """
        return self.temperature(lat, lon)

    def surface_month_mean_temperature(self, lat, lon, m):
        return self.month_temperature(lat, lon, m)


class _ITU1510_0_:
    def __init__(self):
        self.__version__ = 0
        self.year = 2001
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.1510-0-200102-S/en"

        self._temperature = {}

    def temperature(self, lat, lon):
        if not self._temperature:
            self._temperature = load_data_interpolator(
                "1510/v0_lat.npz", "1510/v0_lon.npz", "1510/v0_temp.npz", bilinear_2D_interpolator
            )

        return self._temperature(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def surface_month_mean_temperature(self, lat, lon, m):
        raise NotImplementedError(
            f"The monthly mean temperature is not implemented in Recommendation ITU-R P.1510-{self.__version__}."
        )


__model = __ITU1510__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.1510 recommendation currently being used.

    This function changes the model used for the ITU-R P.1510 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

        * 1: Activates Recommendation ITU-R P.1510-1 (2017-06) (Current version)
        * 0: Activates Recommendation ITU-R P.1510-0 (2001-02) (Superseded)
    """
    global __model
    __model = __ITU1510__(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.1510 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def surface_mean_temperature(lat: NumberLike, lon: NumberLike) -> u.Quantity:
    """
    Annual mean surface temperature (K) at 2 m above the surface of the Earth.

    A method to estimate the annual mean surface temperature (K) at 2 m
    above the surface of the Earth.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).

    Returns
    -------
    annual_temperature : Quantity
        Annual mean surface temperature (K). Same dimensions as lat and lon.

    References
    ----------
    [1] Mean surface temperature:
    https://www.itu.int/rec/R-REC-P.1510/en
    """
    _validate_coordinate(lat, "Latitude")
    _validate_coordinate(lon, "Longitude")
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.surface_mean_temperature(lat_arr, lon_arr)
    return prepare_output_array(val, type_output) * u.Kelvin


def surface_month_mean_temperature(lat: NumberLike, lon: NumberLike, m: IntLike) -> u.Quantity:
    """
    Monthly mean surface temperature (K) at 2 m above the surface of the Earth.

    A method to estimate the monthly mean surface temperature (K) at 2 m
    above the surface of the Earth.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    m : int
        Index of the month (1=Jan, 2=Feb, ..., 12=Dec).

    Returns
    -------
    monthly_temperature : Quantity
        Monthly mean surface temperature (K). Same dimensions as lat and lon.

    Raises
    ------
    TypeError
        If ``m`` is not an integer (booleans are rejected).
    ValueError
        If ``m`` is an integer outside the range ``1`` to ``12``.

    References
    ----------
    [1] Mean surface temperature:
    https://www.itu.int/rec/R-REC-P.1510/en
    """
    _validate_coordinate(lat, "Latitude")
    _validate_coordinate(lon, "Longitude")
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.surface_month_mean_temperature(lat_arr, lon_arr, m)
    return prepare_output_array(val, type_output) * u.Kelvin
