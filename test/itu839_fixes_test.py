"""Regression tests for confirmed fuzz-testing fixes in itur.models.itu839."""

from __future__ import annotations

import numpy as np
import pytest
from astropy import units as u

from itur.models import itu839


@pytest.fixture(autouse=True)
def _restore_itu839_version():
    original = itu839.get_version()
    try:
        yield
    finally:
        itu839.change_version(original)


@pytest.mark.parametrize("version", [0, 1, 2, 3, 4])
def test_nan_latitude_returns_nan_scalar(version: int) -> None:
    itu839.change_version(version)
    h0 = itu839.isoterm_0(np.nan, 0.0)
    hr = itu839.rain_height(np.nan, 0.0)
    assert h0.unit == u.km
    assert hr.unit == u.km
    assert np.isnan(h0.value)
    assert np.isnan(hr.value)


@pytest.mark.parametrize("version", [0, 1, 2])
def test_nan_latitude_in_mixed_array_v0_to_v2(version: int) -> None:
    itu839.change_version(version)
    lats = np.array([0.0, np.nan, 45.0])

    h0 = itu839.isoterm_0(lats, 0.0)
    assert h0.unit == u.km
    assert h0.shape == (3,)
    np.testing.assert_allclose(h0.value, [5.0, np.nan, 3.35], rtol=0, atol=1e-12, equal_nan=True)

    hr = itu839.rain_height(lats, 0.0)
    assert hr.unit == u.km
    assert hr.shape == (3,)
    expected_45 = 3.35 if version == 0 else 2.45
    np.testing.assert_allclose(hr.value, [5.0, np.nan, expected_45], rtol=0, atol=1e-12, equal_nan=True)


@pytest.mark.parametrize("version", [0, 1, 2, 3, 4])
@pytest.mark.parametrize("bad_lat", [np.nan, np.inf, -np.inf, 95.0, -95.0])
def test_invalid_latitude_returns_nan(version: int, bad_lat: float) -> None:
    itu839.change_version(version)
    assert np.isnan(itu839.isoterm_0(bad_lat, 10.0).value)
    assert np.isnan(itu839.rain_height(bad_lat, 10.0).value)


@pytest.mark.parametrize("version", [1, 2])
@pytest.mark.parametrize("lat", [35.0, 45.0, 70.0])
@pytest.mark.parametrize("bad_lon", [np.nan, np.inf, -np.inf])
def test_non_finite_lon_in_regional_band_returns_nan(version: int, lat: float, bad_lon: float) -> None:
    itu839.change_version(version)
    hr = itu839.rain_height(lat, bad_lon)
    assert hr.unit == u.km
    assert np.isnan(hr.value)

    hr_qty = itu839.rain_height(lat * u.deg, bad_lon * u.deg)
    assert hr_qty.unit == u.km
    assert np.isnan(hr_qty.value)


@pytest.mark.parametrize("version", [1, 2])
def test_non_finite_lon_in_mixed_arrays(version: int) -> None:
    itu839.change_version(version)

    lons = np.array([10.0, np.nan, np.inf, -np.inf, 100.0])
    hr = itu839.rain_height(45.0, lons)
    assert hr.shape == (5,)
    assert hr.unit == u.km
    np.testing.assert_allclose(hr.value, [2.45, np.nan, np.nan, np.nan, 3.35], rtol=0, atol=1e-12, equal_nan=True)

    # Outside 35 <= lat <= 70, v1/v2 rain_height is longitude-independent;
    # inside the band, non-finite longitude yields NaN.
    lats = np.array([0.0, 45.0, 45.0, 95.0])
    lons_2 = np.array([np.nan, np.nan, 10.0, 10.0])
    hr_2 = itu839.rain_height(lats, lons_2)
    assert hr_2.shape == (4,)
    np.testing.assert_allclose(hr_2.value, [5.0, np.nan, 2.45, np.nan], rtol=0, atol=1e-12, equal_nan=True)


@pytest.mark.parametrize("version", [3, 4])
@pytest.mark.parametrize("bad_lon", [np.nan, np.inf, -np.inf])
def test_non_finite_lon_propagates_nan_v3_v4(version: int, bad_lon: float) -> None:
    itu839.change_version(version)
    assert np.isnan(itu839.isoterm_0(45.0, bad_lon).value)
    assert np.isnan(itu839.rain_height(45.0, bad_lon).value)


@pytest.mark.parametrize("version", [0, 1, 2])
def test_preserves_spec_faithful_polar_and_regional_boundaries(version: int) -> None:
    itu839.change_version(version)
    # Documented negative North Pole value from P.839-1/-2 formula (5 - 0.075 * (90 - 23))
    np.testing.assert_allclose(itu839.isoterm_0(90.0, 0.0).value, -0.025, rtol=0, atol=1e-12)
    np.testing.assert_allclose(itu839.rain_height(90.0, 0.0).value, -0.025, rtol=0, atol=1e-12)

    if version in (1, 2):
        # 0.9 km step at lat=35°, lat=70°, and lon=60° E
        np.testing.assert_allclose(itu839.rain_height(34.9999, 10.0).value - 0.9, 3.2, rtol=0, atol=1e-4)
        np.testing.assert_allclose(itu839.rain_height(35.0, 10.0).value, 3.2, rtol=0, atol=1e-12)
        np.testing.assert_allclose(itu839.rain_height(70.0, 10.0).value, 0.575, rtol=0, atol=1e-12)
        np.testing.assert_allclose(itu839.rain_height(70.0001, 10.0).value - 0.9, 0.575, rtol=0, atol=1e-4)
        np.testing.assert_allclose(itu839.rain_height(45.0, 59.9999).value, 2.45, rtol=0, atol=1e-12)
        np.testing.assert_allclose(itu839.rain_height(45.0, 60.0).value, 3.35, rtol=0, atol=1e-12)
        # Documented [-180°, 60°) convention at ±180° antimeridian (deferred policy decision)
        np.testing.assert_allclose(itu839.rain_height(45.0, 179.9999).value, 3.35, rtol=0, atol=1e-12)
        np.testing.assert_allclose(itu839.rain_height(45.0, 180.0).value, 2.45, rtol=0, atol=1e-12)


@pytest.mark.parametrize("version", [0, 1, 2, 3, 4])
def test_empty_arrays_supported(version: int) -> None:
    itu839.change_version(version)
    empty = np.array([], dtype=float)
    h0 = itu839.isoterm_0(empty, empty)
    hr = itu839.rain_height(empty, empty)
    assert h0.shape == (0,)
    assert hr.shape == (0,)
    assert h0.unit == u.km
    assert hr.unit == u.km
