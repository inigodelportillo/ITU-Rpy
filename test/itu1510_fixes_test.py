"""Regression tests for confirmed fuzz findings in ``itur.models.itu1510``."""

from __future__ import annotations

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu1510


@pytest.fixture(autouse=True)
def _restore_itu1510_version():
    original_version = itu1510.get_version()
    yield
    itu1510.change_version(original_version)


@pytest.mark.parametrize("version", [0, 1])
@pytest.mark.parametrize(
    ("lat", "lon"),
    [
        (None, 0.0),
        ([40.0, None], [0.0, 10.0]),
        (np.array([None, 40.0], dtype=object), np.array([0.0, 10.0])),
        (40.0, None),
        ([40.0, 50.0], [0.0, None]),
        (np.array([40.0, 50.0]), np.array([None, 0.0], dtype=object)),
        ((None, None), (0.0, 10.0)),
        (40.0, (None, None)),
    ],
)
def test_none_coordinates_raise_type_error(version, lat, lon):
    itu1510.change_version(version)
    with pytest.raises(TypeError):
        itu1510.surface_mean_temperature(lat, lon)


@pytest.mark.parametrize("version", [0, 1])
@pytest.mark.parametrize(
    ("lat", "lon"),
    [
        (None, 0.0),
        ([40.0, None], [0.0, 10.0]),
        (np.array([None, 40.0], dtype=object), 0.0),
        (40.0, None),
        (40.0, [0.0, None]),
    ],
)
def test_monthly_none_coordinates_raise_type_error(version, lat, lon):
    itu1510.change_version(version)
    with pytest.raises(TypeError):
        itu1510.surface_month_mean_temperature(lat, lon, 1)


@pytest.mark.parametrize("empty_m", [[], (), np.array([], dtype=int)])
def test_v0_empty_month_raises_not_implemented(empty_m):
    itu1510.change_version(0)
    with pytest.raises(NotImplementedError):
        itu1510.surface_month_mean_temperature(40.0, -70.0, empty_m)


@pytest.mark.parametrize(
    "month_qty",
    [
        1 * u.one,
        12 * u.dimensionless_unscaled,
        np.array([1, 2]) * u.one,
        [1 * u.one, 2 * u.one],
        [1, 2 * u.one],
    ],
)
def test_v1_month_quantity_raises_clean_type_error(month_qty):
    itu1510.change_version(1)
    with pytest.raises(TypeError, match="Month index m must be an integer between 1 and 12"):
        itu1510.surface_month_mean_temperature(40.0, -70.0, month_qty)


def test_v0_month_quantity_raises_not_implemented():
    itu1510.change_version(0)
    with pytest.raises(NotImplementedError):
        itu1510.surface_month_mean_temperature(40.0, -70.0, 1 * u.one)


@pytest.mark.parametrize("bad_version", [True, False, np.bool_(True), 1.0, 0.0, np.float64(1.0), "1", None])
def test_change_version_rejects_non_integer_types(bad_version):
    with pytest.raises(TypeError):
        itu1510.change_version(bad_version)


@pytest.mark.parametrize("valid_version", [0, 1, np.int64(0), np.int64(1)])
def test_change_version_accepts_integer_types(valid_version):
    itu1510.change_version(valid_version)
    assert itu1510.get_version() == int(valid_version)


def test_change_version_rejects_unknown_integers():
    for bad_version in (-1, 2):
        with pytest.raises(ValueError):
            itu1510.change_version(bad_version)


@pytest.mark.parametrize("version", [0, 1])
@pytest.mark.parametrize(
    ("lat", "lon"),
    [
        (True, 0.0),
        (40.0, False),
        (np.bool_(True), 0.0),
        (np.array([True, False]), np.array([0.0, 10.0])),
        ([40.0, True], [0.0, 10.0]),
        (True * u.deg, 0.0 * u.deg),
        (40.0 + 5j, 0.0),
        (40.0, 10.0 + 0j),
        (np.array([40.0, 40.0 + 5j]), np.array([0.0, 10.0])),
        ((40.0 + 5j) * u.deg, 0.0 * u.deg),
        (np.array([40.0, True], dtype=object), np.array([0.0, 10.0])),
        (np.array([40.0, 1.0 + 2j], dtype=object), np.array([0.0, 10.0])),
        ([[40.0, 50.0], [60.0, True]], [[0.0, 10.0], [20.0, 30.0]]),
    ],
)
def test_bool_and_complex_coordinates_rejected(version, lat, lon):
    itu1510.change_version(version)
    with pytest.raises(TypeError):
        itu1510.surface_mean_temperature(lat, lon)


@pytest.mark.parametrize(
    ("lat", "lon"),
    [
        (True, 0.0),
        (40.0 + 5j, 0.0),
        (40.0, False),
        (40.0, 10.0 + 2j),
    ],
)
def test_monthly_bool_and_complex_coordinates_rejected(lat, lon):
    itu1510.change_version(1)
    with pytest.raises(TypeError):
        itu1510.surface_month_mean_temperature(lat, lon, 1)


def test_valid_coordinates_and_empty_inputs_still_work():
    itu1510.change_version(1)
    res_scalar = itu1510.surface_mean_temperature(40.0, -70.0)
    assert np.isfinite(res_scalar.value)
    assert res_scalar.unit == u.Kelvin

    res_qty = itu1510.surface_mean_temperature(np.array([40.0, 50.0]), np.array([0.0, 10.0]) * u.deg)
    assert res_qty.shape == (2,)
    assert np.all(np.isfinite(res_qty.value))

    res_obj = itu1510.surface_mean_temperature(np.array([40.0, 50.0], dtype=object), np.array([-70.0, -60.0], dtype=object))
    assert res_obj.shape == (2,)
    assert np.all(np.isfinite(res_obj.value))

    res_nan = itu1510.surface_mean_temperature(np.nan, 0.0)
    assert np.isnan(res_nan.value)

    res_empty_m = itu1510.surface_month_mean_temperature(40.0, -70.0, [])
    assert res_empty_m.shape == (0,)
    assert res_empty_m.unit == u.Kelvin

    res_empty_coords = itu1510.surface_month_mean_temperature(np.array([], dtype=float), np.array([], dtype=float), 1)
    assert res_empty_coords.shape == (0,)
    assert res_empty_coords.unit == u.Kelvin
