"""Regression tests for confirmed fuzz bugs in ITU-R P.525 (itur.models.itu525)."""

from __future__ import annotations

import warnings
from decimal import Decimal, getcontext

import numpy as np
import pytest
from astropy import units as u

from itur import models

ALL_VERSIONS = (0, 1, 2, 3, 4, 5)
RADAR_VERSIONS = (1, 2, 3, 4, 5)


@pytest.fixture(autouse=True)
def _restore_itu525_version():
    original = models.itu525.get_version()
    try:
        yield
    finally:
        models.itu525.change_version(original)


def _decimal_pi() -> Decimal:
    getcontext().prec = 60
    return Decimal("3.1415926535897932384626433832795028841971693993751058209749")


def _exact_pfd(eirp: float, d_km: float) -> float:
    pi = _decimal_pi()
    d_m = Decimal(str(d_km)) * Decimal("1e3")
    return float(Decimal(str(eirp)) / (Decimal(4) * pi * d_m * d_m))


def _exact_received_power(eirp: float, f_ghz: float, d_km: float) -> float:
    pi = _decimal_pi()
    c = Decimal("299792458")
    lam = c / (Decimal(str(f_ghz)) * Decimal("1e9"))
    d_m = Decimal(str(d_km)) * Decimal("1e3")
    return float(Decimal(str(eirp)) * (lam / (Decimal(4) * pi * d_m)) ** 2)


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(
    ("f", "d", "expected"),
    [
        (1e300, 1.0, 6092.447783221884),
        (1.0, 1e305, 6192.447783221884),
        (1.0, 1e306, 6212.447783221884),
        (1e-310, 1.0, -6107.552216778116),
        (1e-300, 1e-300, -11907.552216778116),
        (1e308, 1e308, 12412.447783221884),
    ],
)
def test_lbf_log_domain_overflow_underflow(version: int, f: float, d: float, expected: float) -> None:
    models.itu525.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = models.itu525.free_space_basic_transmission_loss(f, d)
    assert res.unit == u.dB
    assert np.isfinite(res.value)
    assert res.value == pytest.approx(expected, rel=1e-13, abs=1e-12)
    assert not caught


@pytest.mark.parametrize("version", RADAR_VERSIONS)
@pytest.mark.parametrize(
    ("f", "d", "sigma", "expected"),
    [
        (1e300, 1.0, 1.0, 6163.439881862105),
        (1.0, 1e306, 1.0, 12403.439881862105),
        (1e-310, 1.0, 1.0, -6036.560118137895),
        (1e308, 1e308, 1e-308, 21723.439881862105),
        (1e-300, 1e-300, 1e300, -20836.560118137895),
    ],
)
def test_lbr_log_domain_overflow_underflow(version: int, f: float, d: float, sigma: float, expected: float) -> None:
    models.itu525.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = models.itu525.free_space_radar_loss(f, d, sigma)
    assert res.unit == u.dB
    assert np.isfinite(res.value)
    assert res.value == pytest.approx(expected, rel=1e-13, abs=1e-12)
    assert not caught


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(
    ("eirp", "d", "expected"),
    [
        (1e308, 1e3, 5.477225575051662e148),
        (1e308, 1e306, 5.477225575051662e-155),
        (1e308, 1e-156, 5.477225575051662e307),
        (0.0, 1e-320, 0.0),
    ],
)
def test_field_strength_premature_overflow_underflow(version: int, eirp: float, d: float, expected: float) -> None:
    models.itu525.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = models.itu525.free_space_field_strength(eirp, d)
    assert res.unit == u.V / u.m
    assert np.isfinite(res.value)
    assert res.value == pytest.approx(expected, rel=1e-14, abs=0.0)
    assert not caught


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(
    ("eirp", "d"),
    [
        (1e300, 1e160),
        (1e305, 1e155),
        (1e-310, 1e-300),
        (1e308, 1e308),
    ],
)
def test_power_flux_density_premature_overflow_underflow(version: int, eirp: float, d: float) -> None:
    models.itu525.change_version(version)
    expected = _exact_pfd(eirp, d)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = models.itu525.free_space_power_flux_density(eirp, d)
    assert res.unit == u.W / u.m**2
    assert np.isfinite(res.value)
    assert res.value == pytest.approx(expected, rel=1e-13, abs=0.0)
    assert not caught


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(
    ("eirp", "f", "d"),
    [
        (1e300, 1.0, 1e160),
        (1e300, 1e200, 1.0),
        (1e-200, 1e-200, 1.0),
        (1e308, 1e308, 1e-150),
    ],
)
def test_received_power_premature_overflow_underflow(version: int, eirp: float, f: float, d: float) -> None:
    models.itu525.change_version(version)
    expected = _exact_received_power(eirp, f, d)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = models.itu525.free_space_received_power(eirp, f, d)
    assert res.unit == u.W
    assert np.isfinite(res.value)
    assert res.value == pytest.approx(expected, rel=1e-13, abs=0.0)
    assert not caught


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_zero_eirp_returns_zero_without_nan(version: int) -> None:
    models.itu525.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        pfd_small = models.itu525.free_space_power_flux_density(0.0, 1e-170)
        pfd_tiny = models.itu525.free_space_power_flux_density(0.0, 1e-320)
        pfd_inf = models.itu525.free_space_power_flux_density(0.0, np.inf)
        pfd_arr = models.itu525.free_space_power_flux_density([0.0, 1.0], [1e-170, 1.0])

        pr_small_f = models.itu525.free_space_received_power(0.0, 1e-160, 1.0)
        pr_small_d = models.itu525.free_space_received_power(0.0, 1.0, 1e-160)
        pr_inf = models.itu525.free_space_received_power(0.0, np.inf, np.inf)
        pr_arr = models.itu525.free_space_received_power([0.0, 1e300], [1e-160, 1e200], [1e-160, 1.0])

        e_small = models.itu525.free_space_field_strength(0.0, 1e-170)

    assert pfd_small.value == 0.0
    assert pfd_tiny.value == 0.0
    assert pfd_inf.value == 0.0
    assert pfd_arr.value[0] == 0.0
    assert pfd_arr.value[1] == pytest.approx(_exact_pfd(1.0, 1.0), rel=1e-14)
    assert pr_small_f.value == 0.0
    assert pr_small_d.value == 0.0
    assert pr_inf.value == 0.0
    assert pr_arr.value[0] == 0.0
    assert pr_arr.value[1] == pytest.approx(_exact_received_power(1e300, 1e200, 1.0), rel=1e-14)
    assert e_small.value == 0.0
    assert not caught


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_none_inputs_rejected(version: int) -> None:
    models.itu525.change_version(version)

    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_basic_transmission_loss(None, 1.0)
    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_basic_transmission_loss(1.0, None)
    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_basic_transmission_loss([1.0, None], 1.0)
    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_basic_transmission_loss(np.array([1.0, None], dtype=object), 1.0)

    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_field_strength(None, 1.0)
    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_field_strength(1.0, None)

    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_power_flux_density(None, 1.0)
    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_power_flux_density(1.0, None)

    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_received_power(None, 1.0, 1.0)
    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_received_power(1.0, None, 1.0)
    with pytest.raises((TypeError, ValueError)):
        models.itu525.free_space_received_power(1.0, 1.0, None)

    if version >= 1:
        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_radar_loss(None, 1.0, 1.0)
        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_radar_loss(1.0, None, 1.0)
        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_radar_loss(1.0, 1.0, None)
    else:
        with pytest.raises(NotImplementedError):
            models.itu525.free_space_radar_loss(1.0, 1.0, None)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_complex_inputs_rejected_without_warning(version: int) -> None:
    models.itu525.change_version(version)
    c_arr = np.array([1.0 + 2.0j, 2.0 - 3.0j])
    c_zero_imag = np.array([1.0 + 0.0j, 2.0 + 0.0j])
    c_obj = np.array([1.0 + 2.0j, 2.0], dtype=object)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for bad in (1.0 + 2.0j, c_arr, c_zero_imag, c_arr.astype(np.complex64), c_obj, c_arr * u.GHz):
            with pytest.raises((TypeError, ValueError)):
                models.itu525.free_space_basic_transmission_loss(bad, 1.0)
        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_basic_transmission_loss(1.0, np.array([1.0 + 2.0j]) * u.km)

        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_field_strength(c_arr, 1.0)
        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_field_strength(1.0, c_arr)

        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_power_flux_density(c_arr, 1.0)
        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_power_flux_density(1.0, c_arr)

        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_received_power(c_arr, 1.0, 1.0)
        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_received_power(1.0, c_arr, 1.0)
        with pytest.raises((TypeError, ValueError)):
            models.itu525.free_space_received_power(1.0, 1.0, c_arr)

        if version >= 1:
            with pytest.raises((TypeError, ValueError)):
                models.itu525.free_space_radar_loss(c_arr, 1.0, 1.0)
            with pytest.raises((TypeError, ValueError)):
                models.itu525.free_space_radar_loss(1.0, c_arr, 1.0)
            with pytest.raises((TypeError, ValueError)):
                models.itu525.free_space_radar_loss(1.0, 1.0, c_arr)
        else:
            with pytest.raises(NotImplementedError):
                models.itu525.free_space_radar_loss(c_arr, 1.0, 1.0)

    assert not caught


def test_normal_scale_consistency_and_nan_propagation() -> None:
    models.itu525.change_version(5)
    f = np.array([0.3, 1.0, 10.0, 30.0]) * u.GHz
    d = np.array([0.1, 1.0, 100.0, 35786.0]) * u.km
    eirp = np.array([1.0, 100.0, 1000.0, 1e6]) * u.W

    e_field = models.itu525.free_space_field_strength(eirp, d)
    pfd = models.itu525.free_space_power_flux_density(eirp, d)
    pr = models.itu525.free_space_received_power(eirp, f, d)
    lbf = models.itu525.free_space_basic_transmission_loss(f, d)

    np.testing.assert_allclose(pfd.value, (e_field.value**2) / (120.0 * np.pi), rtol=1e-14, atol=0.0)
    np.testing.assert_allclose(10.0 * np.log10((eirp / pr).to_value(u.dimensionless_unscaled)), lbf.value, rtol=1e-14)

    # Repo-wide convention: explicit float NaN propagates without raising
    assert np.isnan(models.itu525.free_space_basic_transmission_loss(np.nan, 1.0).value)
    assert np.isnan(models.itu525.free_space_radar_loss(1.0, np.nan, 1.0).value)
    assert np.isnan(models.itu525.free_space_field_strength(np.nan, 1.0).value)
    assert np.isnan(models.itu525.free_space_power_flux_density(1.0, np.nan).value)
    assert np.isnan(models.itu525.free_space_received_power(np.nan, 1.0, 1.0).value)
