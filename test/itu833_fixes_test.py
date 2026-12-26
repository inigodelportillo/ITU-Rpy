"""Regression tests for confirmed fuzz defects in itur.models.itu833."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from astropy import units as u

from itur.models import itu833


@pytest.fixture(autouse=True)
def _restore_itu833_version():
    prev = itu833.get_version()
    itu833.change_version(10)
    try:
        yield
    finally:
        itu833.change_version(prev)


# --- Defect 1: maximum_woodland_attenuation A1/alpha Quantity and array inputs ---


def test_maximum_woodland_attenuation_quantity_and_array_overrides():
    expected = 1.37 * (1000.0**0.42)

    q_res = itu833.maximum_woodland_attenuation(1.0, A1=1.37 * u.dB, alpha=0.42 * u.one)
    assert q_res.unit == u.dB
    assert np.isclose(q_res.value, expected, rtol=1e-12)

    a1_arr = np.array([1.0, 1.5])
    arr_res = itu833.maximum_woodland_attenuation(1.0, A1=a1_arr, alpha=0.42)
    assert arr_res.unit == u.dB
    assert arr_res.shape == (2,)
    np.testing.assert_allclose(arr_res.value, a1_arr * (1000.0**0.42), rtol=1e-12)

    alpha_arr = np.array([0.40, 0.42])
    arr_res2 = itu833.maximum_woodland_attenuation(1.0, A1=1.37 * u.dB, alpha=alpha_arr)
    assert arr_res2.shape == (2,)
    np.testing.assert_allclose(arr_res2.value, 1.37 * (1000.0**alpha_arr), rtol=1e-12)

    list_res = itu833.maximum_woodland_attenuation(1.0, A1=[1.0, 1.5] * u.dB, alpha=0.42)
    assert list_res.shape == (2,)
    np.testing.assert_allclose(list_res.value, a1_arr * (1000.0**0.42), rtol=1e-12)


# --- Defect 2: ret_scattered_attenuation sigma_tau Quantity conversion ---


@pytest.mark.parametrize(
    "sigma_tau",
    [0.5 / u.m, 500.0 / u.km, 0.005 / u.cm],
)
def test_ret_scattered_attenuation_sigma_tau_units(sigma_tau):
    ref = itu833.ret_scattered_attenuation(10.0, 0.7, 50.0, 0.9, 0.5, 10.0)
    res = itu833.ret_scattered_attenuation(10.0, 0.7, 50.0, 0.9, sigma_tau, 10.0)
    assert res.unit == u.dB
    assert np.isclose(res.value, ref.value, rtol=1e-12, atol=1e-12)


# --- Defect 3: ret_scattered_attenuation input validation ---


@pytest.mark.parametrize(
    "kwargs",
    [
        {"beta": -30.0},
        {"bw_3db": 180.0},
        {"bw_3db": 300.0},
        {"bw_3db": 0.0},
        {"bw_3db": -5.0},
        {"M": True},
        {"M": False},
        {"M": 10.0},
        {"N": 11.0},
        {"N": True},
        {"N": 12},
    ],
)
def test_ret_scattered_attenuation_invalid_args(kwargs):
    params = {
        "d": 10.0,
        "alpha": 0.7,
        "beta": 50.0,
        "albedo": 0.9,
        "sigma_tau": 0.5,
        "bw_3db": 10.0,
        "N": 11,
        "M": 10,
    }
    params.update(kwargs)
    with pytest.raises(ValueError):
        itu833.ret_scattered_attenuation(**params)


def test_ret_scattered_attenuation_allows_large_table6_beta_and_numpy_ints():
    res = itu833.ret_scattered_attenuation(10.0, 0.95, 229.18, 0.90, 0.24, 10.0, N=np.int64(11), M=np.int64(10))
    assert np.isfinite(res.value)
    assert res.value >= 0.0


# --- Defect 4: ret_scattered_attenuation non-negative at wide beamwidths ---


@pytest.mark.parametrize(
    ("species", "f_ghz", "bw_deg", "d_m"),
    [
        ("dawn_redwood", 12.5, 120.0, 5.0),
        ("dawn_redwood", 12.5, 179.0, 5.0),
        ("london_plane", 11.0, 179.0, 5.0),
        ("himalayan_cedar", 12.5, 120.0, 1.0),
    ],
)
def test_ret_scattered_attenuation_wide_beamwidth_clamped_non_negative(species, f_ghz, bw_deg, d_m):
    p = itu833.ret_vegetation_parameters(species, f_ghz, in_leaf=True)
    loss = itu833.ret_scattered_attenuation(d_m, p["alpha"], p["beta"], p["albedo"], p["sigma_tau"], bw_deg)
    assert np.isfinite(loss.value)
    assert loss.value >= 0.0


# --- Defect 5: ret_vegetation_parameters frequency validation ---


@pytest.mark.parametrize("bad_f", [-5.0, 0.0, np.nan, np.inf, -np.inf])
def test_ret_vegetation_parameters_rejects_invalid_frequency(bad_f):
    with pytest.raises(ValueError):
        itu833.ret_vegetation_parameters("ginkgo", bad_f, in_leaf=True)


# --- Defect 6: combine_single_tree_losses log-sum-exp stability ---


def test_combine_single_tree_losses_extreme_values():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        hi = itu833.combine_single_tree_losses(3240.0, 3240.0, 3240.0, 3240.0, 3240.0)
        lo = itu833.combine_single_tree_losses(-3100.0, -3100.0, -3100.0, -3100.0, -3100.0)
        all_inf = itu833.combine_single_tree_losses(np.inf, np.inf, np.inf, np.inf, np.inf)
        has_ninf = itu833.combine_single_tree_losses(-np.inf, 10.0, 10.0, 10.0, 10.0)
        mixed_inf = itu833.combine_single_tree_losses(np.inf, 10.0, np.inf, np.inf, np.inf)
        has_nan = itu833.combine_single_tree_losses(np.nan, 10.0, 10.0, 10.0, 10.0)

    assert len(caught) == 0
    assert np.isclose(hi.value, 3240.0 - 10.0 * np.log10(5.0), rtol=1e-12)
    assert np.isclose(lo.value, -3100.0 - 10.0 * np.log10(5.0), rtol=1e-12)
    assert np.isposinf(all_inf.value)
    assert np.isneginf(has_ninf.value)
    assert np.isclose(mixed_inf.value, 10.0, rtol=1e-12)
    assert np.isnan(has_nan.value)


# --- Defect 7: single_tree_attenuation_empirical (P.833-3 & P.833-4) domain guard ---


@pytest.mark.parametrize("version", [3, 4])
@pytest.mark.parametrize(
    ("f_ghz", "d_m", "in_leaf", "a_min"),
    [
        (1.0, 100.0, False, 10.0),
        (1.0, 100.0, True, 10.0),
        (4.0, 100.0, False, 10.0),
        (5000.0, 100.0, True, 1e4),
    ],
)
def test_single_tree_attenuation_empirical_v3_v4_domain_guard(version, f_ghz, d_m, in_leaf, a_min):
    itu833.change_version(version)
    with pytest.raises(ValueError):
        itu833.single_tree_attenuation_empirical(f_ghz, d_m, in_leaf=in_leaf, A_min=a_min)


# --- Defect 8 & 9: slant_woodland_attenuation_site_specific ---


@pytest.mark.parametrize("version", [7, 8, 9, 10])
@pytest.mark.parametrize("bad_el", [0.0, -5.0, np.nan, np.inf])
def test_slant_site_specific_austria_pine_rejects_nonpositive_or_nonfinite_el(version, bad_el):
    itu833.change_version(version)
    with pytest.raises(ValueError):
        itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, bad_el, tree_type="austria_pine")


@pytest.mark.parametrize("bad_el", [-0.01, -1.0, np.nan, np.inf])
def test_slant_site_specific_seasonal_rejects_negative_or_nonfinite_el(bad_el):
    with pytest.raises(ValueError):
        itu833.slant_woodland_attenuation_site_specific(2.0, 20.0, bad_el, tree_type="japan_cedar", month=7)


def test_slant_site_specific_seasonal_clamps_negative_loss():
    res_d1 = itu833.slant_woodland_attenuation_site_specific(2.0, 1.0, 25.0, tree_type="japan_cedar", month=7)
    res_lowf = itu833.slant_woodland_attenuation_site_specific(0.001, 10.0, 25.0, tree_type="japan_cedar", month=7)
    assert res_d1.value == 0.0
    assert res_lowf.value == 0.0


# --- Defect 10: slant_woodland_attenuation_site_general ---


@pytest.mark.parametrize("bad_el", [-0.01, -1.0, np.nan, np.inf])
def test_slant_site_general_rejects_negative_or_nonfinite_el(bad_el):
    with pytest.raises(ValueError):
        itu833.slant_woodland_attenuation_site_general(2.0, bad_el, 50.0, tree_type="japan_cedar")


def test_slant_site_general_clamps_negative_loss():
    jc = itu833.slant_woodland_attenuation_site_general(0.1, 90.0, 100.0, tree_type="japan_cedar")
    kj = itu833.slant_woodland_attenuation_site_general(0.1, 90.0, 100.0, tree_type="kenya_juniperus")
    assert jc.value == 0.0
    assert kj.value == 0.0


# --- Defect 11: negative gamma / A_max validation ---


def test_woodland_and_below_1ghz_reject_negative_gamma_and_amax():
    with pytest.raises(ValueError):
        itu833.woodland_attenuation(10.0, -0.1, 20.0)
    with pytest.raises(ValueError):
        itu833.single_tree_attenuation_below_1ghz(10.0, -0.25)
    with pytest.raises(ValueError):
        itu833.single_tree_attenuation_below_1ghz(10.0, 0.25, A_max=-1.0)
    # +inf A_max remains allowed as an uncapped sentinel
    assert np.isclose(itu833.single_tree_attenuation_below_1ghz(10.0, 0.25, A_max=np.inf).value, 2.5)


# --- Defect 12: seasonal_60ghz_attenuation_cdf overflow warning hygiene ---


def test_seasonal_60ghz_attenuation_cdf_large_x_no_overflow_warning():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = itu833.seasonal_60ghz_attenuation_cdf(1e25, "english_oak", "summer")
    assert len(caught) == 0
    assert val == 1.0


# --- Defect 14: NaN rejected across validation paths ---


@pytest.mark.parametrize(
    "call",
    [
        lambda: itu833.maximum_woodland_attenuation(np.nan),
        lambda: itu833.maximum_woodland_attenuation(np.inf),
        lambda: itu833.maximum_woodland_attenuation(1.0, A1=np.nan, alpha=0.4),
        lambda: itu833.maximum_woodland_attenuation(1.0, A1=1.0, alpha=np.nan),
        lambda: itu833.woodland_attenuation(np.nan, 0.2, 20.0),
        lambda: itu833.woodland_attenuation(10.0, np.nan, 20.0),
        lambda: itu833.woodland_attenuation(10.0, 0.2, np.nan),
        lambda: itu833.slant_woodland_attenuation_site_specific(np.nan, 10.0, 25.0),
        lambda: itu833.slant_woodland_attenuation_site_specific(2.0, np.nan, 25.0),
        lambda: itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="japan_cedar", month=np.nan),
        lambda: itu833.slant_woodland_attenuation_site_general(np.nan, 30.0, 50.0),
        lambda: itu833.slant_woodland_attenuation_site_general(2.0, 30.0, np.nan),
        lambda: itu833.single_tree_attenuation_below_1ghz(np.nan, 0.25),
        lambda: itu833.single_tree_attenuation_below_1ghz(10.0, np.nan),
        lambda: itu833.single_tree_attenuation_below_1ghz(10.0, 0.25, A_max=np.nan),
        lambda: itu833.ret_scattered_attenuation(np.nan, 0.7, 50.0, 0.9, 0.5, 10.0),
        lambda: itu833.ret_scattered_attenuation(10.0, 0.7, np.nan, 0.9, 0.5, 10.0),
        lambda: itu833.ret_scattered_attenuation(10.0, 0.7, 50.0, 0.9, np.nan, 10.0),
        lambda: itu833.ret_scattered_attenuation(10.0, 0.7, 50.0, 0.9, 0.5, np.nan),
        lambda: itu833.wind_fade_std(np.nan),
        lambda: itu833.wind_fade_std(np.inf),
    ],
)
def test_nan_and_inf_rejected_in_validation(call):
    with pytest.raises(ValueError):
        call()


def test_nan_rejected_in_legacy_versions():
    itu833.change_version(4)
    with pytest.raises(ValueError):
        itu833.single_tree_attenuation_empirical(np.nan, 10.0, A_min=1.0)
    with pytest.raises(ValueError):
        itu833.single_tree_attenuation_empirical(10.0, np.nan, A_min=1.0)
    with pytest.raises(ValueError):
        itu833.single_tree_attenuation_empirical(10.0, 10.0, A_min=np.nan)
    with pytest.raises(ValueError):
        itu833.minimum_illumination_area(np.nan, 10.0, 10.0, 10.0, 10.0, 10.0, 5.0, 5.0)
    with pytest.raises(ValueError):
        itu833.minimum_illumination_area(10.0, 10.0, np.nan, 10.0, 10.0, 10.0, 5.0, 5.0)

    itu833.change_version(2)
    with pytest.raises(ValueError):
        itu833.single_tree_attenuation_empirical(np.nan, 10.0, W=5.0)
    with pytest.raises(ValueError):
        itu833.single_tree_attenuation_empirical(10.0, 10.0, W=np.nan)
    with pytest.raises(ValueError):
        itu833.illumination_width(np.nan, 10.0, 5.0, 10.0, 10.0, 5.0)
    with pytest.raises(ValueError):
        itu833.illumination_width(10.0, 10.0, 5.0, np.nan, 10.0, 5.0)
