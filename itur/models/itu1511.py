# -*- coding: utf-8 -*-
from __future__ import absolute_import
from __future__ import division
from __future__ import print_function


import os
import numpy as np
from astropy import units as u

from itur.models.itu1144 import bicubic_2D_interpolator
from itur.utils import (prepare_input_array, prepare_output_array,
                        prepare_quantity, load_data, load_data_interpolator,
                        dataset_dir, get_input_type)


def _load_topo_interpolator():
    """Build bicubic interpolator for the 1/12-deg Earth2014 topography grid."""
    vals = load_data(os.path.join(dataset_dir, '1511/v2_topo.npz'))
    lat_1d = np.linspace(90.0 + 1.5 / 12.0, -90.0 - 1.5 / 12.0, vals.shape[0])
    lon_1d = np.linspace(-180.0 - 1.5 / 12.0, 180.0 + 1.5 / 12.0, vals.shape[1])
    lon_g, lat_g = np.meshgrid(lon_1d, lat_1d)
    return bicubic_2D_interpolator(np.flipud(lat_g), lon_g, np.flipud(vals))


def _load_egm2008_interpolator():
    """Build bicubic interpolator for the 1/12-deg EGM2008 geoid undulation grid."""
    vals = load_data(os.path.join(dataset_dir, '1511/v2_egm2008.npz'))
    lat_1d = np.linspace(90.0 + 2.0 / 12.0, -90.0 - 2.0 / 12.0, vals.shape[0])
    lon_1d = np.linspace(-180.0 - 2.0 / 12.0, 180.0 + 2.0 / 12.0, vals.shape[1])
    lon_g, lat_g = np.meshgrid(lon_1d, lat_1d)
    return bicubic_2D_interpolator(np.flipud(lat_g), lon_g, np.flipud(vals))


class __ITU1511():
    """Topography for Earth-space propagation modelling. This model shall be
    used to obtain the height above mean sea level when no local data are
    available or when no data with a better spatial resolution is available.

    Available versions include:
    * P.1511-3 (08/24) (Current version)
    * P.1511-2 (08/19) (Superseded)
    * P.1511-1 (07/15) (Superseded)
    * P.1511-0 (02/01) (Superseded)
    """
    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.1511 recommendation.

    def __init__(self, version=3):
        if version == 3:
            self.instance = _ITU1511_3_()
        elif version == 2:
            self.instance = _ITU1511_2_()
        elif version == 1:
            self.instance = _ITU1511_1_()
        elif version == 0:
            self.instance = _ITU1511_0_()
        else:
            raise ValueError(
                'Version ' + str(version) + ' is not implemented'
                ' for the ITU-R P.1511 model.'
            )

    @property
    def __version__(self):
        """
        Version of the model (similar to version of the ITU Recommendation)
        """
        return self.instance.__version__

    def topographic_altitude(self, lat, lon):
        # Abstract method to compute the topographic altitude
        return self.instance.topographic_altitude(lat, lon)

    def wgs84_geoid_undulation(self, lat, lon):
        # Abstract method to compute the WGS 84 / EGM2008 geoid undulation
        return self.instance.wgs84_geoid_undulation(lat, lon)


class _ITU1511_3_():
    """
    The values of topographical height (km) above mean sea level and EGM2008
    geoid undulation are provided on a 1/12° (5 arcmin) grid in both latitude
    and longitude, interpolated using bi-cubic interpolation.
    """

    def __init__(self):
        self.__version__ = 3
        self.year = 2024
        self.month = 8
        self.link = 'https://www.itu.int/rec/R-REC-P.1511-3-202408-I/en'

        self._altitude = None
        self._wgs84_undulation = None

    def altitude(self, lat, lon):
        if not self._altitude:
            self._altitude = _load_topo_interpolator()

        return self._altitude(
            np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def wgs84_geoid_undulation(self, lat, lon):
        if not self._wgs84_undulation:
            self._wgs84_undulation = _load_egm2008_interpolator()

        lon = np.where(lon > 180, lon - 360, lon)
        return self._wgs84_undulation(
            np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape) / 1000

    def topographic_altitude(self, lat_d, lon_d):
        """
        Method to compute the values of topographical height (km) above mean
        sea level of the surface of the Earth.
        """
        # The recommendation provides the output in meters and uses
        # a -180 to 180 longitude reference
        lon_d = np.where(lon_d > 180, lon_d - 360, lon_d)
        return self.altitude(lat_d, lon_d) / 1000


class _ITU1511_2_():
    """
    The values of topographical height (km) above mean sea level of the surface
    of the Earth are provided on a 1/12° (5 arcmin) grid in both latitude and
    longitude. For a location different from the gridpoints, the height above
    mean sea level at the desired location can be obtained by performing a
    bi-cubic interpolation.
    """

    def __init__(self):
        self.__version__ = 2
        self.year = 2019
        self.month = 8
        self.link = 'https://www.itu.int/rec/R-REC-P.1511-2-201908-S/en'

        self._altitude = None
        self._wgs84_undulation = None

    def altitude(self, lat, lon):
        if not self._altitude:
            self._altitude = _load_topo_interpolator()

        return self._altitude(
            np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def wgs84_geoid_undulation(self, lat, lon):
        if not self._wgs84_undulation:
            self._wgs84_undulation = _load_egm2008_interpolator()

        lon = np.where(lon > 180, lon - 360, lon)
        return self._wgs84_undulation(
            np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape) / 1000

    def topographic_altitude(self, lat_d, lon_d):
        """
        Method to compute the values of topographical height (km) above mean
        sea level of the surface of the Earth.
        """

        # The recommendation provides the output in meters and uses
        # a -180 to 180 longitude reference
        lon_d = np.where(lon_d > 180, lon_d - 360, lon_d)
        return self.altitude(lat_d, lon_d) / 1000


class _ITU1511_1_():
    """
    The values of topographical height (km) above mean sea level of the surface
    of the Earth are  provided on a 0.5° grid in both latitude and longitude.
    For a location different from the gridpoints, the height above mean sea
    level at the desired location can be obtained by performing a bi-cubic
    interpolation.
    """

    def __init__(self):
        self.__version__ = 1
        self.year = 2015
        self.month = 7
        self.link = 'https://www.itu.int/rec/R-REC-P.1511/' +\
                    'recommendation.asp?lang=en&parent=R-REC-P.1511-1-201507-I'

        self._altitude = None

    def altitude(self, lat, lon):
        if not self._altitude:
            self._altitude = load_data_interpolator(
                '1511/v1_lat.npz', '1511/v1_lon.npz',
                '1511/v1_topo_0dot5.npz', bicubic_2D_interpolator)

        return self._altitude(
            np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def topographic_altitude(self, lat_d, lon_d):
        """
        Method to compute the values of topographical height (km) above mean
        sea level of the surface of the Earth.
        """
        return self.altitude(lat_d, lon_d)

    def wgs84_geoid_undulation(self, lat, lon):
        raise NotImplementedError(
            'WGS 84 geoid undulation is only available in ITU-R P.1511-2 '
            'and later.'
        )


class _ITU1511_0_():
    """
    The values of topographical height (km) above mean sea level of the surface
    of the Earth are  provided on a 0.5° grid in both latitude and longitude.
    For a location different from the gridpoints, the height above mean sea
    level at the desired location can be obtained by performing a bi-cubic
    interpolation.
    """

    def __init__(self):
        self.__version__ = 0
        self.year = 2001
        self.month = 2
        self.link = 'https://www.itu.int/rec/R-REC-P.1511/' +\
                    'recommendation.asp?lang=en&parent=R-REC-P.1511-0-200102-I'

        self._altitude = None

    def altitude(self, lat, lon):
        if not self._altitude:
            self._altitude = load_data_interpolator(
                '1511/v1_lat.npz', '1511/v1_lon.npz',
                '1511/v1_topo_0dot5.npz', bicubic_2D_interpolator)

        return self._altitude(
            np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def topographic_altitude(self, lat_d, lon_d):
        """
        Method to compute the values of topographical height (km) above mean
        sea level of the surface of the Earth.
        """
        return self.altitude(lat_d, lon_d)

    def wgs84_geoid_undulation(self, lat, lon):
        raise NotImplementedError(
            'WGS 84 geoid undulation is only available in ITU-R P.1511-2 '
            'and later.'
        )


__model = __ITU1511()


def change_version(new_version):
    """
    Change the version of the ITU-R P.1511 recommendation currently being used.


    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:
          * 3:  Activates recommendation ITU-R P.1511-3 (08/24) (Current version)
          * 2:  Activates recommendation ITU-R P.1511-2 (08/19) (Superseded)
          * 1:  Activates recommendation ITU-R P.1511-1 (07/15) (Superseded)
          * 0:  Activates recommendation ITU-R P.1511-0 (02/01) (Superseded)

    """
    global __model  # noqa: F824
    __model = __ITU1511(new_version)


def get_version():
    """
    Obtain the version of the ITU-R P.1511 recommendation currently being used.

    Returns
    -------
    version: int
        Version currently being used.
    """
    return __model.__version__


def topographic_altitude(lat, lon):
    """
    Topographical height (km) above mean sea level of the surface of the Earth.


    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points


    Returns
    -------
    altitude: numpy.ndarray
        Topographic altitude (km)


    References
    ----------
    [1] Topography for Earth-to-space propagation modelling:
    https://www.itu.int/rec/R-REC-P.1511/en

    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, 'Latitude')
    lon_val = prepare_quantity(lon, u.deg, 'Longitude')
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(
        prepare_input_array(lat_val), prepare_input_array(lon_val)
    )
    lon_arr = np.mod(lon_arr, 360)
    val = __model.topographic_altitude(lat_arr, lon_arr)
    val = np.where(np.abs(lat_arr) > 90, np.nan, val)
    return prepare_output_array(val, type_output) * u.km


def wgs84_geoid_undulation(lat, lon):
    """
    WGS 84 geoid undulation (km) between the WGS 84 ellipsoid and the EGM2008
    geoid.


    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points


    Returns
    -------
    undulation: Quantity
        WGS 84 / EGM2008 geoid undulation (km)


    References
    ----------
    [1] Topography for Earth-space propagation modelling:
    https://www.itu.int/rec/R-REC-P.1511/en

    """
    type_output = get_input_type(lat)
    lat_val = prepare_quantity(lat, u.deg, 'Latitude')
    lon_val = prepare_quantity(lon, u.deg, 'Longitude')
    if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    lat_arr, lon_arr = np.broadcast_arrays(
        prepare_input_array(lat_val), prepare_input_array(lon_val)
    )
    lon_arr = np.mod(lon_arr, 360)
    val = __model.wgs84_geoid_undulation(lat_arr, lon_arr)
    val = np.where(np.abs(lat_arr) > 90, np.nan, val)
    return prepare_output_array(val, type_output) * u.km
