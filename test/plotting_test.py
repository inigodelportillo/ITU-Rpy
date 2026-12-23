# -*- coding: utf-8 -*-
"""Unit tests for itur.plotting."""
import importlib
import sys
import types
from unittest import mock

import matplotlib
import numpy as np
import pytest

import itur.plotting as plotting

matplotlib.use('agg')
import matplotlib.pyplot as plt  # noqa: E402


def _sample_grid():
    """Return a small 2D (data, lat, lon) grid for fast plotting tests."""
    lat_1d = np.linspace(30.0, -30.0, 6)
    lon_1d = np.linspace(-40.0, 40.0, 8)
    lon, lat = np.meshgrid(lon_1d, lat_1d)
    data = np.linspace(1.0, 10.0, lat.size).reshape(lat.shape)
    return data, lat, lon


@pytest.fixture(autouse=True)
def _close_figures():
    """Close all matplotlib figures after each test to avoid memory leaks."""
    yield
    plt.close('all')


class TestPlotInMap:

    def test_raises_when_plotting_not_installed(self, monkeypatch):
        data, lat, lon = _sample_grid()
        monkeypatch.setattr(plotting, 'plotting_installed', False)
        monkeypatch.setitem(sys.modules, 'matplotlib.pyplot', None)
        with pytest.raises(RuntimeError, match='cartopy'):
            plotting.plot_in_map(data, lat=lat, lon=lon)

    def test_raises_when_matplotlib_not_installed(self, monkeypatch):
        data, lat, lon = _sample_grid()
        monkeypatch.setattr(plotting, 'plotting_installed', True)
        monkeypatch.setitem(sys.modules, 'matplotlib', None)
        monkeypatch.setitem(sys.modules, 'matplotlib.pyplot', None)
        with pytest.raises(RuntimeError, match='matplotlib') as exc_info:
            plotting.plot_in_map(data, lat=lat, lon=lon)
        assert isinstance(exc_info.value.__cause__, ImportError)

    @pytest.mark.skipif(not plotting.plotting_installed,
                        reason='cartopy not installed')
    def test_raises_when_no_coordinates_provided(self):
        data, _, _ = _sample_grid()
        with pytest.raises(ValueError, match='need to be provided'):
            plotting.plot_in_map(data)

    @pytest.mark.skipif(not plotting.plotting_installed,
                        reason='cartopy not installed')
    def test_raises_when_partial_bounds_provided(self):
        data, _, _ = _sample_grid()
        with pytest.raises(ValueError, match='need to be provided'):
            plotting.plot_in_map(data, lat_min=-10, lat_max=10)

    @pytest.mark.skipif(not plotting.plotting_installed,
                        reason='cartopy not installed')
    def test_raises_on_mismatched_lat_lon_data_shapes(self):
        data, lat, lon = _sample_grid()
        with pytest.raises(
            RuntimeError,
            match='Shape of latitude grid.*shape of.*data',
        ):
            plotting.plot_in_map(data, lat=lat[:-1, :], lon=lon)
        with pytest.raises(
            RuntimeError,
            match='Shape of latitude grid.*shape of.*data',
        ):
            plotting.plot_in_map(data[:-1, :], lat=lat, lon=lon)

    @pytest.mark.skipif(not plotting.plotting_installed,
                        reason='cartopy not installed')
    def test_plot_in_map_with_lat_lon_arrays(self):
        data, lat, lon = _sample_grid()
        ax = plotting.plot_in_map(
            data, lat=lat, lon=lon,
            cbar_text='Attenuation [dB]',
            figsize=(8, 5),
            cmap='magma',
        )
        fig = ax.get_figure()
        assert fig is not None
        assert np.allclose(fig.get_size_inches(), (8, 5))
        # Expect map axes plus horizontal colorbar axes
        assert len(fig.axes) == 2
        assert fig.axes[1].get_xlabel() == 'Attenuation [dB]'

    @pytest.mark.skipif(not plotting.plotting_installed,
                        reason='cartopy not installed')
    def test_plot_in_map_with_bounds_only(self):
        data, _, _ = _sample_grid()
        ax = plotting.plot_in_map(
            data,
            lat_min=-30.0, lat_max=30.0,
            lon_min=-40.0, lon_max=40.0,
            cbar_text='Temperature [K]',
        )
        fig = ax.get_figure()
        assert len(fig.axes) == 2
        assert fig.axes[1].get_xlabel() == 'Temperature [K]'

    @pytest.mark.skipif(not plotting.plotting_installed,
                        reason='cartopy not installed')
    def test_plot_in_map_with_existing_ax(self):
        import cartopy.crs as ccrs

        data, lat, lon = _sample_grid()
        fig = plt.figure(figsize=(7, 4))
        existing_ax = fig.add_subplot(
            111, projection=ccrs.PlateCarree(central_longitude=0.0)
        )
        returned_ax = plotting.plot_in_map(
            data, lat=lat, lon=lon, ax=existing_ax, cbar_text='Custom Ax'
        )
        assert returned_ax is existing_ax
        assert len(fig.axes) == 2
        assert fig.axes[1].get_xlabel() == 'Custom Ax'

    @pytest.mark.skipif(not plotting.plotting_installed,
                        reason='cartopy not installed')
    def test_plot_in_map_no_noninteractive_warning_under_agg(self, recwarn):
        assert matplotlib.get_backend().lower() == 'agg'
        data, lat, lon = _sample_grid()

        plotting.plot_in_map(data, lat=lat, lon=lon)
        was_interactive = matplotlib.is_interactive()
        plt.ion()
        try:
            plotting.plot_in_map(data, lat=lat, lon=lon)
        finally:
            if not was_interactive:
                plt.ioff()

        noninteractive_warnings = [
            w for w in recwarn
            if issubclass(w.category, UserWarning)
            and 'non-interactive' in str(w.message)
        ]
        assert noninteractive_warnings == []


class TestPlotInMapBasemap:

    def _make_fake_basemap_module(self):
        fake_basemap_instance = mock.MagicMock()
        fake_cbar = mock.MagicMock()
        fake_basemap_instance.colorbar.return_value = fake_cbar
        fake_basemap_instance.imshow.return_value = 'fake_im'

        fake_basemap_cls = mock.MagicMock(return_value=fake_basemap_instance)
        basemap_mod = types.ModuleType('mpl_toolkits.basemap')
        basemap_mod.Basemap = fake_basemap_cls

        mpl_toolkits_mod = types.ModuleType('mpl_toolkits')
        mpl_toolkits_mod.basemap = basemap_mod
        return mpl_toolkits_mod, basemap_mod, fake_basemap_cls, fake_basemap_instance, fake_cbar

    def test_raises_when_basemap_not_installed(self, monkeypatch):
        data, lat, lon = _sample_grid()
        monkeypatch.setitem(sys.modules, 'mpl_toolkits.basemap', None)
        with pytest.raises(
            RuntimeError, match='Basemap is not installed'
        ) as exc_info:
            plotting.plot_in_map_basemap(data, lat=lat, lon=lon)
        assert isinstance(exc_info.value.__cause__, ImportError)

    def test_raises_when_no_coordinates_provided(self, monkeypatch):
        data, _, _ = _sample_grid()
        mpl_mod, bm_mod, _, _, _ = self._make_fake_basemap_module()
        monkeypatch.setitem(sys.modules, 'mpl_toolkits', mpl_mod)
        monkeypatch.setitem(sys.modules, 'mpl_toolkits.basemap', bm_mod)
        with pytest.raises(ValueError, match='need to be provided'):
            plotting.plot_in_map_basemap(data)

    def test_raises_when_partial_bounds_provided(self, monkeypatch):
        data, lat, _ = _sample_grid()
        mpl_mod, bm_mod, _, _, _ = self._make_fake_basemap_module()
        monkeypatch.setitem(sys.modules, 'mpl_toolkits', mpl_mod)
        monkeypatch.setitem(sys.modules, 'mpl_toolkits.basemap', bm_mod)
        with pytest.raises(ValueError, match='need to be provided'):
            plotting.plot_in_map_basemap(data, lat_min=-10, lat_max=10)
        with pytest.raises(ValueError, match='need to be provided'):
            plotting.plot_in_map_basemap(data, lat=lat)

    def test_raises_on_mismatched_shapes(self, monkeypatch):
        data, lat, lon = _sample_grid()
        mpl_mod, bm_mod, _, _, _ = self._make_fake_basemap_module()
        monkeypatch.setitem(sys.modules, 'mpl_toolkits', mpl_mod)
        monkeypatch.setitem(sys.modules, 'mpl_toolkits.basemap', bm_mod)
        with pytest.raises(
            RuntimeError,
            match='Shape of latitude grid.*shape of.*data',
        ):
            plotting.plot_in_map_basemap(data, lat=lat[:-1, :], lon=lon)
        with pytest.raises(
            RuntimeError,
            match='Shape of latitude grid.*shape of.*data',
        ):
            plotting.plot_in_map_basemap(data[:-1, :], lat=lat, lon=lon)

    def test_plot_in_map_basemap_with_lat_lon(self, monkeypatch):
        data, lat, lon = _sample_grid()
        mpl_mod, bm_mod, bm_cls, bm_inst, fake_cbar = (
            self._make_fake_basemap_module()
        )
        monkeypatch.setitem(sys.modules, 'mpl_toolkits', mpl_mod)
        monkeypatch.setitem(sys.modules, 'mpl_toolkits.basemap', bm_mod)

        m = plotting.plot_in_map_basemap(
            data, lat=lat, lon=lon, cbar_text='Rain [dB]', cmap='viridis'
        )
        assert m is bm_inst
        _, kwargs = bm_cls.call_args
        assert kwargs['projection'] == 'cyl'
        assert kwargs['llcrnrlat'] == -30.0
        assert kwargs['urcrnrlat'] == 30.0
        assert kwargs['llcrnrlon'] == -40.0
        assert kwargs['urcrnrlon'] == 40.0
        bm_inst.drawcoastlines.assert_called_once()
        bm_inst.drawcountries.assert_called_once()
        bm_inst.drawparallels.assert_called_once()
        bm_inst.drawmeridians.assert_called_once()
        imshow_args, imshow_kwargs = bm_inst.imshow.call_args
        np.testing.assert_array_equal(imshow_args[0], np.flipud(data))
        assert imshow_kwargs == {'cmap': 'viridis'}
        bm_inst.colorbar.assert_called_once_with(
            'fake_im', location='bottom', pad='8%'
        )
        fake_cbar.set_label.assert_called_once_with('Rain [dB]')

    def test_plot_in_map_basemap_with_bounds_and_existing_ax(self, monkeypatch):
        data, _, _ = _sample_grid()
        mpl_mod, bm_mod, bm_cls, bm_inst, _ = self._make_fake_basemap_module()
        monkeypatch.setitem(sys.modules, 'mpl_toolkits', mpl_mod)
        monkeypatch.setitem(sys.modules, 'mpl_toolkits.basemap', bm_mod)

        fig, ax = plt.subplots(1, 1)
        m = plotting.plot_in_map_basemap(
            data,
            lat_min=-10.0, lat_max=20.0,
            lon_min=-15.0, lon_max=25.0,
            ax=ax,
        )
        assert m is bm_inst
        _, kwargs = bm_cls.call_args
        assert kwargs['ax'] is ax
        assert kwargs['llcrnrlat'] == -10.0
        assert kwargs['urcrnrlat'] == 20.0
        assert kwargs['llcrnrlon'] == -15.0
        assert kwargs['urcrnrlon'] == 25.0


def test_import_fallback_without_cartopy(monkeypatch):
    """Reloading itur.plotting without cartopy sets plotting_installed=False."""
    monkeypatch.setitem(sys.modules, 'cartopy', None)
    monkeypatch.setitem(sys.modules, 'cartopy.crs', None)
    monkeypatch.setitem(sys.modules, 'cartopy.feature', None)
    try:
        reloaded = importlib.reload(plotting)
        assert reloaded.plotting_installed is False
    finally:
        monkeypatch.undo()
        importlib.reload(plotting)


def test_import_fallback_without_matplotlib(monkeypatch):
    """Reloading itur.plotting without matplotlib sets plotting_installed=False."""
    monkeypatch.setitem(sys.modules, 'matplotlib', None)
    try:
        reloaded = importlib.reload(plotting)
        assert reloaded.plotting_installed is False
    finally:
        monkeypatch.undo()
        importlib.reload(plotting)
