from __future__ import annotations

import numpy as np
from astropy import units as u

from itur._typing import NumberLike
from itur.models.itu1144 import bilinear_2D_interpolator
from itur.utils import get_input_type, load_data_interpolator, prepare_input_array, prepare_output_array, prepare_quantity


class __ITU839__:
    """Rain height model for prediction methods.

    Available versions include:

       * P.839-0 (1992-03) (Superseded)
       * P.839-1 (1997-08) (Superseded)
       * P.839-2 (1999-10) (Superseded)
       * P.839-3 (2001-02) (Superseded)
       * P.839-4 (2013-09) (Current version)
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.839 recommendation.

    def __init__(self, version=4):
        if version == 4:
            self.instance = _ITU839_4_()
        elif version == 3:
            self.instance = _ITU839_3_()
        elif version == 2:
            self.instance = _ITU839_2_()
        elif version == 1:
            self.instance = _ITU839_1_()
        elif version == 0:
            self.instance = _ITU839_0_()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.839 model.")

        self._zero_isoterm_data = {}

    @property
    def __version__(self):
        return self.instance.__version__

    def rain_height(self, lat, lon):
        # Abstract method to compute the rain height
        return self.instance.rain_height(lat, lon)

    def isoterm_0(self, lat, lon):
        # Abstract method to compute the zero isotherm height
        return self.instance.isoterm_0(lat, lon)


class _ITU839_4_:
    def __init__(self):
        self.__version__ = 4
        self.year = 2013
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.839-4-201309-I/en"

        self._zero_isoterm_data = {}

    def isoterm_0(self, lat, lon):
        if not self._zero_isoterm_data:
            self._zero_isoterm_data = load_data_interpolator(
                "839/v4_esalat.npz", "839/v4_esalon.npz", "839/v4_esa0height.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._zero_isoterm_data(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def rain_height(self, lat_d, lon_d):
        r"""The rain height is computed as

        .. math::

            h_r = h_0 + 0.36 \quad \text{(km)}
        """
        return self.isoterm_0(lat_d, lon_d) + 0.36


class _ITU839_3_:
    def __init__(self):
        self.__version__ = 3
        self.year = 2001
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.839-3-200102-S/en"

        self._zero_isoterm_data = {}

    def isoterm_0(self, lat, lon):
        if not self._zero_isoterm_data:
            self._zero_isoterm_data = load_data_interpolator(
                "839/v3_esalat.npz", "839/v3_esalon.npz", "839/v3_esa0height.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._zero_isoterm_data(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def rain_height(self, lat_d, lon_d):
        r"""
        The rain height is computed as

        .. math::

            h_r = h_0 + 0.36 \quad \text{(km)}
        """
        return self.isoterm_0(lat_d, lon_d) + 0.36


class _ITU839_2_:
    def __init__(self):
        self.__version__ = 2
        self.year = 1999
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.839-2-199910-S/en"

    @staticmethod
    def isoterm_0(lat_d, lon_d):
        """
        The 0°C mean isotherm height can be approximated as
        per ITU-R P.839-2 Recommends 1.
        """
        h0 = np.where(
            lat_d > 23,
            5.0 - 0.075 * (lat_d - 23.0),
            np.where(
                np.logical_and(-21 <= lat_d, lat_d <= 23),
                5.0,
                np.where(
                    np.logical_and(-71 <= lat_d, lat_d < -21),
                    5.0 + 0.1 * (lat_d + 21.0),
                    0.0,
                ),
            ),
        )
        return np.where(np.isnan(lat_d) | (np.abs(lat_d) > 90), np.nan, h0)

    def rain_height(self, lat_d, lon_d):
        r"""
        For areas of the world where no specific information is available,
        the mean rain height may be approximated by the mean 0°C isotherm
        height, and for North America and for Europe west of 60° E
        longitude the mean rain height is approximated by

        .. math::

            h_r = 3.2 - 0.075 (\phi - 35) \qquad \text{for} \qquad
            35 \le \phi \le 70 \quad \text{(km)}

        Notes
        -----
        ITU-R P.839-1/-2 does not specify a western longitude bound for
        "North America and Europe west of 60° E longitude". This
        implementation wraps longitudes to ``[-180°, 180°)`` and applies the
        regional formula for ``lon < 60°``, producing a 0.9 km step
        discontinuity at both ``60° E`` and the ``±180°`` antimeridian for
        ``35° <= lat <= 70°``.
        """
        h0 = self.isoterm_0(lat_d, lon_d)
        lon_signed = ((lon_d + 180.0) % 360.0) - 180.0
        in_lat_band = np.logical_and(35 <= lat_d, lat_d <= 70)
        hr = np.where(
            np.logical_and(in_lat_band, lon_signed < 60.0),
            3.2 - 0.075 * (lat_d - 35.0),
            h0,
        )
        return np.where(np.logical_and(in_lat_band, ~np.isfinite(lon_d)), np.nan, hr)


class _ITU839_1_(_ITU839_2_):
    """Recommendation ITU-R P.839-1 (1997-08).

    Mathematically identical to ITU-R P.839-2: uses the same global
    piecewise-linear mean 0°C isotherm height ``h_0`` (Recommends 1) and the
    same regional mean 0°C isotherm height during rainy conditions ``h_FR``
    for North America and Europe west of 60° E (Recommends 2–3).
    """

    def __init__(self):
        self.__version__ = 1
        self.year = 1997
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.839-1-199708-S/en"


class _ITU839_0_(_ITU839_2_):
    """Recommendation CCIR / ITU-R P.839-0 (1992-03).

    Defines a single global piecewise-linear latitude model for the mean
    0°C isotherm height during rainy conditions ``h_FR`` (identical to the
    global ``h_0`` formula in ITU-R P.839-1 and P.839-2), with no regional
    override for North America and Europe west of 60° E and no +0.36 km
    offset.
    """

    def __init__(self):
        self.__version__ = 0
        self.year = 1992
        self.month = 3
        self.link = "https://www.itu.int/rec/R-REC-P.839-0-199203-S/en"

    def rain_height(self, lat_d, lon_d):
        """Return the global latitude-only mean 0°C isotherm height ``h_FR``."""
        return self.isoterm_0(lat_d, lon_d)


__model = __ITU839__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.839 recommendation currently being used.

    This function changes the model used for the ITU-R P.839 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 4: Activates Recommendation ITU-R P.839-4 (2013-09) (Current version)
          * 3: Activates Recommendation ITU-R P.839-3 (2001-02) (Superseded)
          * 2: Activates Recommendation ITU-R P.839-2 (1999-10) (Superseded)
          * 1: Activates Recommendation ITU-R P.839-1 (1997-08) (Superseded)
          * 0: Activates Recommendation ITU-R P.839-0 (1992-03) (Superseded)
    """
    global __model
    __model = __ITU839__(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.839 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def isoterm_0(lat: NumberLike, lon: NumberLike) -> u.Quantity:
    """
    Estimate the zero degree Celsius isotherm height for propagation prediction.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).

    Returns
    -------
    h0 : Quantity
        Zero degree Celsius isotherm height (km).

    References
    ----------
    [1] Rain height model for prediction methods:
    https://www.itu.int/rec/R-REC-P.839/en
    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.isoterm_0(lat_arr, lon_arr)
    return prepare_output_array(val, type_output) * u.km


def rain_height(lat: NumberLike, lon: NumberLike) -> u.Quantity:
    r"""
    Estimate the annual mean rain height for propagation prediction.

    For ITU-R P.839-3 and P.839-4, the mean annual rain height above mean
    sea level, :math:`h_R`, is obtained from the 0° C isotherm height as:

    .. math::

      h_R = h_0 + 0.36 \qquad \text{km}

    Earlier versions differ: P.839-0 uses :math:`h_R = h_0` globally, and
    P.839-1/-2 use :math:`h_R = 3.2 - 0.075 (\phi - 35) = h_0 - 0.9` km for
    ``35° <= lat <= 70°`` with wrapped longitudes in ``[-180°, 60°)`` (leaving
    a 0.9 km step at both ``60° E`` and the ``±180°`` antimeridian) and
    :math:`h_R = h_0` elsewhere.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).

    Returns
    -------
    hR : Quantity
        Annual mean rain height (km).

    References
    ----------
    [1] Rain height model for prediction methods:
    https://www.itu.int/rec/R-REC-P.839/en
    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.rain_height(lat_arr, lon_arr)
    return prepare_output_array(val, type_output) * u.km
