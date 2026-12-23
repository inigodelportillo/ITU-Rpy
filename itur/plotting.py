"""``itur.plotting`` provides convenient functions to plot maps in ITU-Rpy.

This submodule uses ``matplotlib`` and ``cartopy`` as the default library to
plot maps. Alternatively, the user can use ``basemap`` (if installed).

The example below shows the use of ``plot_in_map`` to display the mean surface
temperature on the Earth.

.. code-block:: python

    import itur

    # Generate a regular grid of latitudes and longitudes with 0.1-degree
    # resolution.
    lat, lon = itur.utils.regular_lat_lon_grid(resolution_lat=0.1,
                                               resolution_lon=0.1)

    # Compute the surface mean temperature
    T = itur.models.itu1510.surface_mean_temperature(lat, lon)

    # Display the results on a map (using cartopy)
    ax = itur.plotting.plot_in_map(
            T, lat, lon, cmap='jet', vmin=230, vmax=310,
            cbar_text='Annual mean surface temperature [K]')

    # Display the results on a map (using basemap)
    ax = itur.plotting.plot_in_map_basemap(
            T, lat, lon, cmap='jet', vmin=230, vmax=310,
            cbar_text='Annual mean surface temperature [K]')

"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

from itur._typing import NumberLike

if TYPE_CHECKING:
    from cartopy.mpl.geoaxes import GeoAxes
    from matplotlib.axes import Axes

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cpf
    import matplotlib

    plotting_installed: bool = True
except ImportError:
    plotting_installed = False

_PLOT_IN_MAP_INSTALL_MSG = (
    "Both cartopy and matplotlib must be installed to use "
    "plot_in_map. To use this function you need to install "
    "the cartopy and matplotlib libraries."
)


def plot_in_map(
    data: NumberLike,
    lat: NumberLike | None = None,
    lon: NumberLike | None = None,
    lat_min: float | None = None,
    lat_max: float | None = None,
    lon_min: float | None = None,
    lon_max: float | None = None,
    cbar_text: str = "",
    ax: GeoAxes | None = None,
    figsize: tuple[float, float] = (6, 4),
    **kwargs: Any,
) -> GeoAxes:
    """Plot the values in ``data`` on a map using ``cartopy``.

    The map uses a PlateCarree projection. Either
    {``lat``, ``lon``} or {``lat_min``, ``lat_max``, ``lon_min``, ``lon_max``}
    need to be provided as inputs. This function requires that ``cartopy``
    and ``matplotlib`` are installed.

    Parameters
    ----------
    data : np.ndarray
        Data values to be plotted.
    lat : np.ndarray, optional
        Matrix with the latitudes for each point in data (deg N).
    lon : np.ndarray, optional
        Matrix with the longitudes for each point in data (deg E).
    lat_min : float, optional
        Minimum latitude of the data (deg N).
    lat_max : float, optional
        Maximum latitude of the data (deg N).
    lon_min : float, optional
        Minimum longitude of the data (deg E).
    lon_max : float, optional
        Maximum longitude of the data (deg E).
    cbar_text : string, optional
        Colorbar text caption.
    ax : Axes, optional
        Matplotlib axes where the data will be plotted.
    figsize : tuple, optional
        Dimensions of the figure.
    **kwargs : dict
        Key-value arguments passed to the ``contourf`` function.

    Returns
    -------
    ax : Axes
        The matplotlib axes object.
    """
    if not plotting_installed:
        raise RuntimeError(_PLOT_IN_MAP_INSTALL_MSG)

    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError(_PLOT_IN_MAP_INSTALL_MSG) from exc

    if all(el is None for el in [lat, lon, lat_min, lon_min, lat_max, lon_max]):
        raise ValueError("Either {{lat, lon}} or {{lat_min, lon_min, lat_max,lon_max}} need to be provided")

    if lat is not None and lon is not None:
        if not (np.shape(lat) == np.shape(lon) and np.shape(lat) == np.shape(data)):
            raise RuntimeError("Shape of latitude grid must equal the shape of the longitude grid and the shape of data")
        lat_arr = np.asarray(lat)
        lon_arr = np.asarray(lon)
        lat_max = float(np.max(lat_arr))
        lat_min = float(np.min(lat_arr))
        lon_max = float(np.max(lon_arr))
        lon_min = float(np.min(lon_arr))
    elif lat_min is None or lon_min is None or lat_max is None or lon_max is None:
        raise ValueError("Either {{lat, lon}} or {{lat_min, lon_min, lat_max,lon_max}} need to be provided")
    else:
        lon, lat = np.meshgrid(
            np.linspace(lon_min, lon_max, np.shape(data)[1]), np.linspace(lat_max, lat_min, np.shape(data)[0])
        )

    fig: Any
    if ax is None:
        fig = plt.figure(figsize=figsize)
        proj = ccrs.PlateCarree(central_longitude=0.0)
        ax = fig.add_subplot(111, projection=proj)
    else:
        fig = ax.get_figure()

    ax.set_extent([lon_min, lon_max, lat_min, lat_max], crs=ccrs.PlateCarree())
    ax.coastlines(color="grey", linewidth=0.8)
    ax.add_feature(cpf.BORDERS, edgecolor="grey")

    parallels = np.arange(-80, 81, 20)
    meridians = np.arange(-180.0, 181.0, 30.0)

    ax.gridlines(xlocs=meridians, ylocs=parallels, draw_labels=True, color="white", linestyle=":", linewidth=0.2)

    im = ax.contourf(lon, lat, data, 100, transform=ccrs.PlateCarree(), **kwargs)

    cbar = fig.colorbar(im, orientation="horizontal", fraction=0.046, pad=0.08)
    cbar.set_label(cbar_text)
    if matplotlib.is_interactive() and getattr(fig.canvas, "manager", None) is not None:
        fig.show(warn=False)
    return ax


def plot_in_map_basemap(
    data: NumberLike,
    lat: NumberLike | None = None,
    lon: NumberLike | None = None,
    lat_min: float | None = None,
    lat_max: float | None = None,
    lon_min: float | None = None,
    lon_max: float | None = None,
    cbar_text: str = "",
    ax: Axes | None = None,
    figsize: tuple[float, float] = (6, 4),
    **kwargs: Any,
) -> Any:
    """Plot the values in ``data`` on a map using ``basemap``.

    The map uses an equidistant cylindrical projection. Either
    {``lat``, ``lon``} or {``lat_min``, ``lat_max``, ``lon_min``, ``lon_max``}
    need to be provided as inputs. This function requires that ``basemap`` and
    ``matplotlib`` are installed.

    Parameters
    ----------
    data : np.ndarray
        Data values to be plotted.
    lat : np.ndarray, optional
        Matrix with the latitudes for each point in data (deg N).
    lon : np.ndarray, optional
        Matrix with the longitudes for each point in data (deg E).
    lat_min : float, optional
        Minimum latitude of the data (deg N).
    lat_max : float, optional
        Maximum latitude of the data (deg N).
    lon_min : float, optional
        Minimum longitude of the data (deg E).
    lon_max : float, optional
        Maximum longitude of the data (deg E).
    cbar_text : string, optional
        Colorbar text caption.
    ax : Axes, optional
        Matplotlib axes where the data will be plotted.
    figsize : tuple, optional
        Dimensions of the figure.
    **kwargs : dict
        Key-value arguments passed to the ``imshow`` function.

    Returns
    -------
    m : Basemap
        The map object generated by Basemap.
    """
    try:
        import matplotlib.pyplot as plt
        from mpl_toolkits.basemap import Basemap
    except ImportError as exc:
        raise RuntimeError(
            "Basemap is not installed and therefore "
            "plot_in_map_basemap cannot be used. To use this "
            "function you need to install the basemap library"
        ) from exc

    if all(el is None for el in [lat, lon, lat_min, lon_min, lat_max, lon_max]):
        raise ValueError("Either {{lat, lon}} or {{lat_min, lon_min, lat_max,lon_max}} need to be provided")

    if lat is not None and lon is not None:
        if not (np.shape(lat) == np.shape(lon) and np.shape(lat) == np.shape(data)):
            raise RuntimeError("Shape of latitude grid must equal the shape of the longitude grid and the shape of data")
        lat_arr = np.asarray(lat)
        lon_arr = np.asarray(lon)
        lat_max = float(np.max(lat_arr))
        lat_min = float(np.min(lat_arr))
        lon_max = float(np.max(lon_arr))
        lon_min = float(np.min(lon_arr))
    elif lat_min is None or lon_min is None or lat_max is None or lon_max is None:
        raise ValueError("Either {{lat, lon}} or {{lat_min, lon_min, lat_max,lon_max}} need to be provided")

    if ax is None:
        fig = plt.figure(figsize=figsize)
        ax = fig.add_subplot(111)

    m = Basemap(
        ax=ax, projection="cyl", llcrnrlat=lat_min, urcrnrlat=lat_max, llcrnrlon=lon_min, urcrnrlon=lon_max, resolution="l"
    )

    m.drawcoastlines(color="grey", linewidth=0.8)
    m.drawcountries(color="grey", linewidth=0.8)
    parallels = np.arange(-80, 81, 20)
    m.drawparallels(parallels, labels=[1, 0, 0, 1], dashes=[2, 1], linewidth=0.2, color="white")
    meridians = np.arange(0.0, 360.0, 30.0)
    m.drawmeridians(meridians, labels=[1, 0, 0, 1], dashes=[2, 1], linewidth=0.2, color="white")

    im = m.imshow(np.flipud(data), **kwargs)
    cbar = m.colorbar(im, location="bottom", pad="8%")
    cbar.set_label(cbar_text)
    return m
