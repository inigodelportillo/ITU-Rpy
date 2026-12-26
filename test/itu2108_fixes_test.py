"""Regression tests for ITU-R P.2108 fuzz-discovered bugs."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from astropy import units as u

from itur.models import itu2108


@pytest.fixture(autouse=True)
def _restore_version():
    prev = itu2108.get_version()
    itu2108.change_version(2)
    try:
        yield
    finally:
        itu2108.change_version(prev)


@pytest.mark.parametrize("bad_hm", [np.nan, None])
def test_v2_hm_nan_and_none_propagate_nan(bad_hm):
    assert np.isnan(itu2108.los_probability(30.0, 1.5, bad_hm).to_value(u.pct))
    assert np.isnan(itu2108.fresnel_clearance_probability(10.0, 30.0, 1.5, bad_hm).to_value(u.pct))
    assert np.isnan(itu2108.clutter_loss_earth_space(10.0, 30.0, 50.0, 1.5, bad_hm).to_value(u.dB))


def test_v2_hm_array_nan_element_propagates_only_nan():
    h_m = np.array([5.0, np.nan, 15.0, 25.0])

    p_los = itu2108.los_probability(30.0, 1.5, h_m).to_value(u.pct)
    assert np.isnan(p_los[1])
    for idx in (0, 2, 3):
        expected = itu2108.los_probability(30.0, 1.5, h_m[idx]).to_value(u.pct)
        np.testing.assert_allclose(p_los[idx], expected, rtol=1e-12, atol=1e-12)

    p_fc = itu2108.fresnel_clearance_probability(10.0, 30.0, 1.5, h_m).to_value(u.pct)
    assert np.isnan(p_fc[1])
    for idx in (0, 2, 3):
        expected = itu2108.fresnel_clearance_probability(10.0, 30.0, 1.5, h_m[idx]).to_value(u.pct)
        np.testing.assert_allclose(p_fc[idx], expected, rtol=1e-12, atol=1e-12)

    l_ces = itu2108.clutter_loss_earth_space(10.0, 30.0, 50.0, 1.5, h_m).to_value(u.dB)
    assert np.isnan(l_ces[1])
    for idx in (0, 2, 3):
        expected = itu2108.clutter_loss_earth_space(10.0, 30.0, 50.0, 1.5, h_m[idx]).to_value(u.dB)
        np.testing.assert_allclose(l_ces[idx], expected, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("p_val", [-10.0, -1.0, -1e-6, -np.inf, 100.0 + 1e-6, 150.0, np.inf, np.nan])
def test_v2_earth_space_out_of_range_p_returns_nan(p_val):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = itu2108.clutter_loss_earth_space(10.0, 30.0, p_val, 1.5, 15.0).to_value(u.dB)
    assert np.isnan(val)
    assert not [w for w in caught if issubclass(w.category, RuntimeWarning)]


def test_v2_earth_space_p_boundaries_and_vector():
    p_arr = np.array([-5.0, 0.0, 20.0, 50.0, 90.0, 105.0, np.nan])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        l_arr = itu2108.clutter_loss_earth_space(10.0, 30.0, p_arr, 1.5, 15.0).to_value(u.dB)
    assert not [w for w in caught if issubclass(w.category, RuntimeWarning)]
    assert np.all(np.isnan(l_arr[[0, 5, 6]]))
    np.testing.assert_allclose(l_arr[1], -4.602, rtol=0.0, atol=1e-12)
    assert np.all(np.isfinite(l_arr[[2, 3, 4]]))

    # When p_FcLoS == p_LoS == 100% at zenith, p == 100% stays finite (no 0/0)
    l_100 = itu2108.clutter_loss_earth_space(10.0, 90.0, 100.0, 100.0, 15.0).to_value(u.dB)
    expected_fclos_1 = -3.542 * np.exp(-155.1) - 1.06 * np.exp(-6.342)
    np.testing.assert_allclose(l_100, expected_fclos_1, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("version", [0, 1, 2])
def test_terrestrial_zero_distance_and_frequency(version):
    itu2108.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val_d0 = itu2108.clutter_loss_terrestrial(10.0, 0.0, 50.0).to_value(u.dB)
        val_f0 = itu2108.clutter_loss_terrestrial(0.0, 1.0, 50.0).to_value(u.dB)
        val_both0 = itu2108.clutter_loss_terrestrial(0.0, 0.0, 50.0).to_value(u.dB)
    if version in (1, 2):
        assert not [w for w in caught if issubclass(w.category, RuntimeWarning)]
    assert val_d0 == -np.inf
    assert val_f0 == -np.inf
    assert val_both0 == -np.inf


@pytest.mark.parametrize("version", [1, 2])
def test_terrestrial_extreme_frequency_and_accuracy(version):
    itu2108.change_version(version)

    # Very small positive frequency must remain finite (no 10**x overflow in L_l)
    val_tiny_f = itu2108.clutter_loss_terrestrial(1e-100, 1.0, 50.0).to_value(u.dB)
    assert np.isfinite(val_tiny_f)
    np.testing.assert_allclose(val_tiny_f, -975.0, rtol=1e-12, atol=1e-12)

    # Negative inputs remain NaN
    assert np.isnan(itu2108.clutter_loss_terrestrial(-1.0, 1.0, 50.0).to_value(u.dB))
    assert np.isnan(itu2108.clutter_loss_terrestrial(10.0, -1.0, 50.0).to_value(u.dB))

    # Vector with d = 0 mixes -inf and finite values accurately
    d_arr = np.array([0.0, 0.5, 2.0, 5.0])
    l_arr = itu2108.clutter_loss_terrestrial(10.0, d_arr, 50.0).to_value(u.dB)
    assert l_arr[0] == -np.inf
    assert np.all(np.isfinite(l_arr[1:]))
    np.testing.assert_allclose(l_arr[2], l_arr[3], rtol=1e-12, atol=1e-12)

    # Direct formula check against P.2108-1 Eqs. 3-6
    from scipy.special import erfinv

    for f, d, p in ((10.0, 0.5, 50.0), (10.0, 2.0, 95.0), (30.0, 1.0, 5.0)):
        l_l = -2.0 * np.log10(10.0 ** (-5.0 * np.log10(f) - 12.5) + 10.0 ** (-16.5))
        l_s = 32.98 + 23.9 * np.log10(d) + 3.0 * np.log10(f)
        w_l = 10.0 ** (-0.2 * l_l)
        w_s = 10.0 ** (-0.2 * l_s)
        sigma_cb = np.sqrt((16.0 * w_l + 36.0 * w_s) / (w_l + w_s))
        q_inv = np.sqrt(2.0) * erfinv(1.0 - 2.0 * p / 100.0)
        expected = -5.0 * np.log10(w_l + w_s) - sigma_cb * q_inv
        got = itu2108.clutter_loss_terrestrial(f, d, p).to_value(u.dB)
        np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("el", [180.0, np.inf])
def test_v2_los_and_fresnel_upper_bound_clamped(el):
    p_los = itu2108.los_probability(el, 1.5, 15.0).to_value(u.pct)
    p_fc = itu2108.fresnel_clearance_probability(10.0, el, 1.5, 15.0).to_value(u.pct)
    assert p_los == 100.0
    assert 0.0 <= p_fc <= p_los <= 100.0

    # With h = 50 m (where V_max_p == 100%), out-of-range elevation also clamps cleanly to 100%
    p_fc_high = itu2108.fresnel_clearance_probability(10.0, el, 50.0, 15.0).to_value(u.pct)
    assert p_fc_high == 100.0


def test_v2_los_and_fresnel_lower_bound_preserved():
    assert itu2108.los_probability(-10.0, 1.5, 15.0).to_value(u.pct) == 0.0
    assert itu2108.fresnel_clearance_probability(10.0, -10.0, 1.5, 15.0).to_value(u.pct) == 0.0


@pytest.mark.parametrize(
    ("h_m", "h"),
    [
        (5.0, 10200.0),
        (5.0, 1e6),
        (15.0, 20000.0),
        (15.0, 1e6),
        (25.0, 60000.0),
        (25.0, 1e6),
    ],
)
def test_v2_fresnel_large_h_no_overflow_warning(h_m, h):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        p_fc = itu2108.fresnel_clearance_probability(10.0, 30.0, h, h_m).to_value(u.pct)
    assert not [w for w in caught if issubclass(w.category, RuntimeWarning)]
    assert p_fc == 100.0
