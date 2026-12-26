"""Regression tests for code-level fuzz fixes in itur.models.itu2145."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from astropy import units as u

from itur.models import itu2145

_ALL_FNS = (
    itu2145.barometric_surface_pressure,
    itu2145.surface_temperature,
    itu2145.surface_water_vapour_density,
    itu2145.total_water_vapour_content,
)

_EXP_SCALED_FNS = (
    itu2145.barometric_surface_pressure,
    itu2145.surface_water_vapour_density,
    itu2145.total_water_vapour_content,
)


@pytest.fixture(autouse=True)
def _set_itu2145_version():
    itu2145.change_version(0)


@pytest.mark.parametrize("fn", _ALL_FNS)
@pytest.mark.parametrize("p", [100.1, 150.0, 1000.0, 1e10, np.inf, 150.0 * u.pct])
def test_p_above_100_returns_nan_without_warning(fn, p):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = fn(40.0, -70.0, p=p, alt=0.0)
    assert np.isnan(val.value)
    assert caught == []


@pytest.mark.parametrize("p", [100.1, 150.0, np.inf, -np.inf, np.nan, 0.0, -1.0])
def test_resolve_p_bounds_invalid_returns_none_tuple(p):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        bounds = itu2145._resolve_p_bounds(p)
    assert bounds == (None, None, False)
    assert caught == []


@pytest.mark.parametrize("p", [99.5, 100.0])
def test_p_in_upper_extrapolation_band_still_warns_and_is_finite(p):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = itu2145.barometric_surface_pressure(51.5, -0.14, p=p, alt=0.0)
    assert np.isfinite(val.value)
    assert any(issubclass(w.category, RuntimeWarning) for w in caught)


def test_p_array_mixes_valid_extrapolated_and_above_100():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        vals = itu2145.barometric_surface_pressure(40.0, -70.0, p=[1.0, 99.5, 150.0], alt=0.0)
    assert vals.shape == (3,)
    assert np.isfinite(vals.value[0])
    assert np.isfinite(vals.value[1])
    assert np.isnan(vals.value[2])
    assert any(issubclass(w.category, RuntimeWarning) for w in caught)


@pytest.mark.parametrize("fn", _EXP_SCALED_FNS)
@pytest.mark.parametrize("lat,lon", [(40.0, -70.0), (40.1, -70.1)])
@pytest.mark.parametrize("p", ["mean", 1.0, 1.5])
def test_extreme_negative_alt_returns_posinf_without_invalid_warnings(fn, lat, lon, p):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = fn(lat, lon, p=p, alt=-10000.0)
    assert np.isposinf(val.value)
    invalid_warnings = [w for w in caught if "invalid value encountered" in str(w.message)]
    assert invalid_warnings == []


def test_extreme_negative_alt_mixed_array_preserves_finite_entries():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        vals = itu2145.barometric_surface_pressure([40.0, 40.0], [-70.0, -70.0], p=1.5, alt=[-10000.0, 0.0])
    assert np.isposinf(vals.value[0])
    assert np.isfinite(vals.value[1])
    invalid_warnings = [w for w in caught if "invalid value encountered" in str(w.message)]
    assert invalid_warnings == []


def test_bilinear_combine_skips_zero_weight_inf_corners():
    corners = np.array([[np.inf, 10.0], [np.inf, 20.0], [np.inf, 30.0], [np.inf, 40.0]])
    w00 = np.array([1.0, 0.25])
    w10 = np.array([0.0, 0.25])
    w01 = np.array([0.0, 0.25])
    w11 = np.array([0.0, 0.25])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out = itu2145._bilinear_combine(corners, w00, w10, w01, w11)
    assert np.isposinf(out[0])
    assert out[1] == pytest.approx(25.0)
    assert caught == []


@pytest.mark.parametrize("fn", _ALL_FNS)
@pytest.mark.parametrize("lon", [np.inf, -np.inf, np.nan])
def test_non_finite_lon_returns_nan_without_remainder_warning(fn, lon):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = fn(40.0, lon, p=1.0, alt=None)
    assert np.isnan(val.value)
    assert caught == []


def test_mixed_non_finite_and_finite_lon_has_no_remainder_warning():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        vals = itu2145.surface_temperature(40.0, [np.inf, -np.inf, -70.0], p=1.0, alt=0.0)
    assert np.isnan(vals.value[0])
    assert np.isnan(vals.value[1])
    assert np.isfinite(vals.value[2])
    assert caught == []


@pytest.mark.parametrize("fn", _ALL_FNS)
@pytest.mark.parametrize(
    "lat,lon,alt",
    [
        (None, -70.0, None),
        (40.0, None, None),
        (None, None, None),
        (40.0, None, 0.0),
        (None, -70.0, 0.0),
    ],
)
def test_none_lat_and_lon_handled_consistently(fn, lat, lon, alt):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = fn(lat, lon, p=1.0, alt=alt)
    assert np.isnan(val.value)
    assert caught == []


@pytest.mark.parametrize("lat,lon", [(None, [-70.0, -71.0]), ([40.0, 41.0], None)])
def test_none_broadcast_with_list_returns_nan_list(lat, lon):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        vals = itu2145.surface_temperature(lat, lon, p=1.0, alt=0.0)
    assert vals.shape == (2,)
    assert np.all(np.isnan(vals.value))
    assert caught == []


@pytest.mark.parametrize("fn", _ALL_FNS)
@pytest.mark.parametrize(
    "lat,lon,alt",
    [
        (40.0 + 5j, -70.0, None),
        (40.0, -70.0 + 5j, None),
        (40.0, -70.0, 1.0 + 5j),
        ((40.0 + 5j) * u.deg, -70.0, None),
        (40.0, (-70.0 + 5j) * u.deg, None),
        (40.0, -70.0, (1.0 + 5j) * u.km),
        ([40.0, 40.0 + 1j], [-70.0, -71.0], 0.0),
        (40.0, np.array([-70.0], dtype=complex), 0.0),
    ],
)
def test_complex_coordinates_and_altitude_rejected(fn, lat, lon, alt):
    with pytest.raises(TypeError, match="must be real-valued, not complex"):
        fn(lat, lon, p=1.0, alt=alt)
