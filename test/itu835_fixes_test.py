"""Regression tests for confirmed fuzz bugs in itur.models.itu835."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from astropy import units as u

from itur.models import itu835


@pytest.mark.parametrize("version", [2, 3, 4, 5, 6, 7])
@pytest.mark.parametrize("season", ["summer", "winter"])
@pytest.mark.parametrize("func_name", ["temperature", "pressure", "water_vapour_density"])
def test_invalid_latitude_returns_nan(version: int, season: str, func_name: str) -> None:
    """Bug 1: v2..v6 (and v7) seasonal functions must return NaN for NaN, +-inf, and |lat| > 90."""
    itu835.change_version(version)
    fn = getattr(itu835, func_name)

    invalid_lats = np.array([-95.0, np.nan, np.inf, -np.inf, 95.0])
    out = fn(invalid_lats, 5.0, season=season)
    assert out.shape == invalid_lats.shape
    assert np.all(np.isnan(out.value))

    # Scalar invalid latitude
    assert np.isnan(fn(np.nan, 5.0, season=season).value)
    assert np.isnan(fn(np.inf, 5.0, season=season).value)
    assert np.isnan(fn(-91.0, 5.0, season=season).value)

    # Valid boundary latitudes stay finite and match N/S symmetry
    valid_lats = np.array([-90.0, -60.0, -30.0, -10.0, 10.0, 30.0, 60.0, 90.0])
    valid_out = fn(valid_lats, 5.0, season=season)
    assert np.all(np.isfinite(valid_out.value))
    np.testing.assert_allclose(valid_out.value[:4], valid_out.value[4:][::-1], rtol=1e-12)


@pytest.mark.parametrize("version", [2, 3, 4, 5, 6])
def test_v2_to_v6_latitude_bands_preserved(version: int) -> None:
    """Verify Bug 1 fix preserves the published |lat| < 22, 22..45, 45..90 band dispatch."""
    itu835.change_version(version)
    # 0 and 21.9 -> low; 22 and 44.9 -> mid; 45 and 90 -> high
    low = itu835.temperature(0.0, 5.0, season="summer").value
    assert itu835.temperature(21.9, 5.0, season="summer").value == pytest.approx(low)
    mid = itu835.temperature(22.0, 5.0, season="summer").value
    assert itu835.temperature(44.9, 5.0, season="summer").value == pytest.approx(mid)
    high = itu835.temperature(45.0, 5.0, season="summer").value
    assert itu835.temperature(90.0, 5.0, season="summer").value == pytest.approx(high)
    assert itu835.temperature(-90.0, 5.0, season="summer").value == pytest.approx(high)


@pytest.mark.parametrize("version", [1, 2, 3, 4, 5])
def test_v1_to_v5_standard_temperature_array_t0(version: int) -> None:
    """Bug 2: v1..v5 standard_temperature must broadcast array-valued T_0."""
    itu835.change_version(version)

    t0_arr = np.array([280.0, 290.0])
    out = itu835.standard_temperature(5.0, T_0=t0_arr)
    assert out.shape == (2,)
    assert out.unit == u.Kelvin
    expected = np.array([itu835.standard_temperature(5.0, T_0=t0).value for t0 in t0_arr])
    np.testing.assert_allclose(out.value, expected, rtol=1e-12)

    # Matching 1D arrays and Quantity units
    h_arr = np.array([0.0, 11.0, 50.0])
    t0_q = np.array([0.0, 15.0, 25.0]) * u.deg_C
    out_q = itu835.standard_temperature(h_arr, T_0=t0_q)
    assert out_q.shape == (3,)
    expected_q = np.array([itu835.standard_temperature(hv, T_0=t0v).value for hv, t0v in zip(h_arr, t0_q, strict=True)])
    np.testing.assert_allclose(out_q.value, expected_q, rtol=1e-12)

    # 2D broadcasting
    out_2d = itu835.standard_temperature(h_arr[:, None], T_0=t0_arr[None, :])
    assert out_2d.shape == (3, 2)
    expected_2d = np.array([[itu835.standard_temperature(hv, T_0=t0).value for t0 in t0_arr] for hv in h_arr])
    np.testing.assert_allclose(out_2d.value, expected_2d, rtol=1e-12)


@pytest.mark.parametrize("version", [1, 2, 3, 4, 5])
def test_v1_to_v5_standard_pressure_array_surface_params(version: int) -> None:
    """Bug 2: v1..v5 standard_pressure must broadcast array-valued T_0 and P_0."""
    itu835.change_version(version)

    t0_arr = np.array([280.0, 290.0])
    p0_arr = np.array([1000.0, 1020.0])
    out = itu835.standard_pressure(5.0, T_0=t0_arr, P_0=p0_arr)
    assert out.shape == (2,)
    assert out.unit == u.hPa
    expected = np.array([itu835.standard_pressure(5.0, T_0=t0, P_0=p0).value for t0, p0 in zip(t0_arr, p0_arr, strict=True)])
    np.testing.assert_allclose(out.value, expected, rtol=1e-12)

    # Only T_0 array, scalar P_0
    out_t0 = itu835.standard_pressure(15.0, T_0=t0_arr, P_0=1013.25)
    assert out_t0.shape == (2,)
    expected_t0 = np.array([itu835.standard_pressure(15.0, T_0=t0, P_0=1013.25).value for t0 in t0_arr])
    np.testing.assert_allclose(out_t0.value, expected_t0, rtol=1e-12)

    # Only P_0 array, scalar T_0
    out_p0 = itu835.standard_pressure(0.0, T_0=288.15, P_0=p0_arr)
    assert out_p0.shape == (2,)
    np.testing.assert_allclose(out_p0.value, p0_arr, rtol=1e-12)

    # 2D broadcasting and empty array
    h_arr = np.array([0.0, 11.0, 40.0])
    out_2d = itu835.standard_pressure(h_arr[:, None], T_0=t0_arr[None, :], P_0=p0_arr[None, :])
    assert out_2d.shape == (3, 2)
    expected_2d = np.array(
        [[itu835.standard_pressure(hv, T_0=t0, P_0=p0).value for t0, p0 in zip(t0_arr, p0_arr, strict=True)] for hv in h_arr]
    )
    np.testing.assert_allclose(out_2d.value, expected_2d, rtol=1e-12)

    empty = itu835.standard_pressure(np.array([], dtype=float), T_0=288.15, P_0=1013.25)
    assert empty.shape == (0,)


@pytest.mark.parametrize("version", [1, 2, 3, 4, 5])
def test_v1_to_v5_standard_pressure_upper_bound_85km(version: int) -> None:
    """Bug 3: v1..v5 standard_pressure must return NaN above 85 km or for non-finite h without warnings."""
    itu835.change_version(version)

    h = np.array([85.0, 85.001, 100.0, 178.325, 200.0, np.inf, -np.inf, np.nan])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out = itu835.standard_pressure(h)
    assert len(caught) == 0
    assert np.isfinite(out[0].value) and out[0].value > 0.0
    assert np.all(np.isnan(out[1:].value))

    # Scalar > 85 km and +inf
    assert np.isnan(itu835.standard_pressure(100.0).value)
    assert np.isnan(itu835.standard_pressure(np.inf).value)

    # Monotone decreasing and finite across [0, 85] km
    h_grid = np.linspace(0.0, 85.0, 86)
    p_grid = itu835.standard_pressure(h_grid).value
    assert np.all(np.isfinite(p_grid))
    assert np.all(p_grid > 0.0)
    assert np.all(np.diff(p_grid) < 0.0)

    # Water vapour density propagates NaN above 85 km rather than inf
    rho_100 = itu835.standard_water_vapour_density(100.0).value
    assert np.isnan(rho_100)


@pytest.mark.parametrize("version", [6, 7])
def test_v6_to_v7_negative_height_pole_guard(version: int) -> None:
    """Bug 4: v6..v7 standard_temperature/pressure must return NaN for h <= -6356.766 km."""
    itu835.change_version(version)

    bad_h = np.array([-np.inf, -7000.0, -6356.766])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        t_out = itu835.standard_temperature(bad_h)
        p_out = itu835.standard_pressure(bad_h)
    assert len(caught) == 0
    assert np.all(np.isnan(t_out.value))
    assert np.all(np.isnan(p_out.value))

    # Scalar pole / wraparound inputs
    assert np.isnan(itu835.standard_temperature(-7000.0).value)
    assert np.isnan(itu835.standard_pressure(-7000.0).value)
    assert np.isnan(itu835.standard_temperature(-6356.766).value)
    assert np.isnan(itu835.standard_pressure(-6356.766).value)
    assert np.isnan(itu835.standard_water_vapour_density(-7000.0).value)

    # Valid below-sea-level altitude still evaluates cleanly
    t_sub = itu835.standard_temperature(-0.5).value
    p_sub = itu835.standard_pressure(-0.5).value
    assert np.isfinite(t_sub) and t_sub > 288.15
    assert np.isfinite(p_sub) and p_sub > 1013.25


@pytest.mark.parametrize("bad_lon", [np.nan, np.inf, -np.inf])
def test_era5_rejects_nonfinite_longitude(bad_lon: float) -> None:
    """Bug 5: _normalize_era5_lat_lon and ERA5 entry points must reject non-finite longitude."""
    itu835.change_version(7)

    with pytest.raises(ValueError, match="Longitude"):
        itu835._normalize_era5_lat_lon(0.0, bad_lon)
    with pytest.raises(ValueError, match="Longitude"):
        itu835.era5_vertical_profile(0.0, bad_lon)
    with pytest.raises(ValueError, match="Longitude"):
        itu835.era5_atmosphere(0.0, bad_lon, 1.0)


def test_era5_normalize_valid_longitudes() -> None:
    """Verify Bug 5 fix preserves valid longitude normalization."""
    assert itu835._normalize_era5_lat_lon(40.0, 180.0) == (40.0, 180.0)
    assert itu835._normalize_era5_lat_lon(40.0, -180.0) == (40.0, -180.0)
    assert itu835._normalize_era5_lat_lon(40.0, 356.25) == (40.0, -3.75)
    assert itu835._normalize_era5_lat_lon(0.0, 0.0) == (0.0, 0.0)
