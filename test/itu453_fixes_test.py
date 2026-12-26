"""Regression tests for confirmed fuzz bugs in ITU-R P.453 (itur.models.itu453)."""

import warnings

import numpy as np
import pytest

from itur.models import itu453


@pytest.mark.parametrize("version", [11, 12, 13, 14])
@pytest.mark.parametrize("fn_name", ["DN65", "DN1"])
@pytest.mark.parametrize("bad_p", [100.01, 150.0, 1000.0])
def test_dn_maps_reject_p_over_100(version, fn_name, bad_p):
    itu453.change_version(version)
    fn = getattr(itu453, fn_name)
    assert np.isnan(fn(40.0, -3.0, bad_p).value)
    # Vectorized over p with (lat, lon) excluded -> shape (len(p), len(lat)).
    arr = fn(np.array([40.0, 51.5]), np.array([-3.0, -0.14]), np.array([bad_p, 1.0])).value
    assert arr.shape == (2, 2)
    assert np.all(np.isnan(arr[0]))
    assert np.all(np.isfinite(arr[1]))


@pytest.mark.parametrize("fn_name", ["DN65", "DN1"])
def test_dn_maps_p_100_still_extrapolates_with_warning(fn_name):
    itu453.change_version(14)
    fn = getattr(itu453, fn_name)
    with pytest.warns(RuntimeWarning, match="only defined for probabilities"):
        val = fn(40.0, -3.0, 100.0).value
    assert np.isfinite(val)


@pytest.mark.parametrize("version", [8, 9, 10, 11, 12])
@pytest.mark.parametrize("bad_p", [100.01, 150.0, 1000.0])
def test_map_wet_term_v8_to_v12_rejects_p_over_100(version, bad_p):
    itu453.change_version(version)
    assert np.isnan(itu453.map_wet_term_radio_refractivity(40.0, -3.0, bad_p).value)
    # Vectorized over p with (lat, lon) excluded -> shape (len(p), len(lat)).
    arr = itu453.map_wet_term_radio_refractivity(
        np.array([40.0, 51.5]), np.array([-3.0, -0.14]), np.array([bad_p, 50.0])
    ).value
    assert arr.shape == (2, 2)
    assert np.all(np.isnan(arr[0]))
    assert np.all(np.isfinite(arr[1]))


@pytest.mark.parametrize("version", [8, 9, 10, 11, 12])
def test_map_wet_term_v8_to_v12_accepts_p_100(version):
    itu453.change_version(version)
    val = itu453.map_wet_term_radio_refractivity(40.0, -3.0, 100.0).value
    assert np.isfinite(val)


@pytest.mark.parametrize("version", [11, 12, 13, 14])
@pytest.mark.parametrize("fn_name", ["DN65", "DN1"])
@pytest.mark.parametrize("knot", [0.1, 0.2, 99.8, 99.9])
def test_dn_maps_float32_knots_exact_match_no_warning(version, fn_name, knot):
    itu453.change_version(version)
    fn = getattr(itu453, fn_name)
    with warnings.catch_warnings(record=True) as w_f64:
        warnings.simplefilter("always")
        val_f64 = fn(40.0, -3.0, np.float64(knot)).value
    with warnings.catch_warnings(record=True) as w_f32:
        warnings.simplefilter("always")
        val_f32 = fn(40.0, -3.0, np.float32(knot)).value
    assert w_f64 == []
    assert w_f32 == []
    assert val_f32 == val_f64


@pytest.mark.parametrize("fn_name", ["DN65", "DN1"])
def test_dn_maps_genuinely_out_of_range_float64_still_warns(fn_name):
    itu453.change_version(14)
    fn = getattr(itu453, fn_name)
    with pytest.warns(RuntimeWarning, match="only defined for probabilities"):
        val = fn(40.0, -3.0, 99.9001).value
    assert np.isfinite(val)


@pytest.mark.parametrize("version", [13, 14])
@pytest.mark.parametrize("knot", [0.1, 0.2, 0.3, 99.0])
def test_map_wet_term_v13_v14_float32_knots_exact_match_no_warning(version, knot):
    itu453.change_version(version)
    with warnings.catch_warnings(record=True) as w_f64:
        warnings.simplefilter("always")
        val_f64 = itu453.map_wet_term_radio_refractivity(40.0, -3.0, np.float64(knot)).value
    with warnings.catch_warnings(record=True) as w_f32:
        warnings.simplefilter("always")
        val_f32 = itu453.map_wet_term_radio_refractivity(40.0, -3.0, np.float32(knot)).value
    assert w_f64 == []
    assert w_f32 == []
    assert val_f32 == val_f64


def test_map_wet_term_v14_float32_99_9_still_warns():
    itu453.change_version(14)
    with pytest.warns(RuntimeWarning, match="only defined for probabilities"):
        val = itu453.map_wet_term_radio_refractivity(40.0, -3.0, np.float32(99.9)).value
    assert np.isfinite(val)


def test_map_wet_term_v13_v14_p_over_100_contract_preserved():
    # Existing contract in test/itur_test.py:819-822 expects clamped >= 0 for p=150%.
    for version in (13, 14):
        itu453.change_version(version)
        with pytest.warns(RuntimeWarning, match="only defined for probabilities"):
            val = itu453.map_wet_term_radio_refractivity(51.5, -0.14, 150.0).value
        assert val >= 0.0


@pytest.mark.parametrize(
    ("version", "hydrometeor", "pole_t"),
    [
        *((v, "water", -257.14) for v in (10, 11, 12, 13, 14)),
        *((v, "ice", -279.82) for v in (10, 11, 12, 13, 14)),
        *((v, "water", -240.97) for v in (4, 5, 6, 7, 8, 9)),
        *((v, "ice", -272.55) for v in (4, 5, 6, 7, 8, 9)),
    ],
)
def test_saturation_vapour_pressure_pole_scalar_matches_array(version, hydrometeor, pole_t):
    itu453.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        es_scalar = itu453.saturation_vapour_pressure(pole_t, 1013.25, hydrometeor).value
        es_array = itu453.saturation_vapour_pressure(np.array([pole_t]), 1013.25, hydrometeor).value
        es_arr_p = itu453.saturation_vapour_pressure(pole_t, np.array([500.0, 1013.25]), hydrometeor).value
        e_scalar = itu453.water_vapour_pressure(pole_t, 1013.25, 60.0, hydrometeor).value

    assert es_scalar == es_array[0] == 0.0
    np.testing.assert_array_equal(es_arr_p, np.array([0.0, 0.0]))
    assert e_scalar == 0.0
