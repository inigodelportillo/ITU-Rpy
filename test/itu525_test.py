from __future__ import annotations

import warnings
from decimal import Decimal, getcontext

import numpy as np
import pytest
from astropy import units as u

from itur import models

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation525(HermeticTestCase):
    MODEL_VERSIONS = {"itu525": 5}

    def setUp(self):
        super().setUp()
        self.versions = [5, 4, 3, 2, 1, 0]

    @staticmethod
    def test_all_functions_525():
        f = 10.0 * u.GHz
        d = 100.0 * u.km
        eirp = 100.0 * u.W
        sigma = 10.0 * u.m**2
        models.itu525.free_space_basic_transmission_loss(f, d)
        if models.itu525.get_version() >= 1:
            models.itu525.free_space_radar_loss(f, d, sigma)
        models.itu525.free_space_field_strength(eirp, d)
        models.itu525.free_space_power_flux_density(eirp, d)
        models.itu525.free_space_received_power(eirp, f, d)

    def test_525(self):
        for version in self.versions:
            models.itu525.change_version(version)
            self.test_all_functions_525()
            self.assertEqual(models.itu525.get_version(), version)

    def test_free_space_equations_units_and_identities(self):
        # Eq. (5) & Eq. (6): 1 GHz at 1 km -> 92.4478 dB (Eq. 6 practical constant: 92.4 dB)
        L_bf = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km)
        self.assertAlmostEqual(L_bf.value, 92.44778322, places=6)
        self.assertAlmostEqual(L_bf.value, 32.4 + 20.0 * np.log10(1000.0) + 20.0 * np.log10(1.0), delta=0.05)

        # Unit invariance: MHz/Hz and m/km produce identical results
        L_mhz_m = models.itu525.free_space_basic_transmission_loss(1000.0 * u.MHz, 1000.0 * u.m)
        self.assertAlmostEqual(L_bf.value, L_mhz_m.value, places=12)

        # Scaling: doubling distance or frequency adds 20*log10(2) dB
        L_2d = models.itu525.free_space_basic_transmission_loss(1.0, 2.0)
        self.assertAlmostEqual(L_2d.value - L_bf.value, 20.0 * np.log10(2.0), places=12)

        # Eq. (7): radar loss scales as 40*log10(d) and -10*log10(sigma)
        L_br = models.itu525.free_space_radar_loss(1.0 * u.GHz, 10.0 * u.km, 1.0 * u.m**2)
        eq7_approx = 103.4 + 20.0 * np.log10(1000.0) + 40.0 * np.log10(10.0) - 10.0 * np.log10(1.0)
        self.assertAlmostEqual(L_br.value, eq7_approx, delta=0.05)
        L_br_2d = models.itu525.free_space_radar_loss(1.0, 20.0, 10.0)
        self.assertAlmostEqual(L_br_2d.value - L_br.value, 40.0 * np.log10(2.0) - 10.0, places=12)

        # Eqs. (1)-(4) & (8)-(11) exact physical consistency
        eirp = 1.0 * u.kW
        d = 10.0 * u.km
        f = 12.0 * u.GHz
        e_field = models.itu525.free_space_field_strength(eirp, d)
        pfd = models.itu525.free_space_power_flux_density(eirp, d)
        p_r = models.itu525.free_space_received_power(eirp, f, d)
        L_bf_12 = models.itu525.free_space_basic_transmission_loss(f, d)

        # Eq. (2): e_mV/m = 173 * sqrt(p_kW) / d_km (~17.32 mV/m)
        self.assertAlmostEqual(e_field.to(u.mV / u.m).value, 173.20508076 * np.sqrt(1.0) / 10.0, places=6)
        # Eq. (3): s = e^2 / (120 * pi)
        self.assertAlmostEqual(pfd.to(u.W / u.m**2).value, (e_field.to(u.V / u.m).value ** 2) / (120.0 * np.pi), places=14)
        # Eq. (4)-(5): 10*log10(eirp / p_r) == L_bf
        self.assertAlmostEqual(10.0 * np.log10((eirp / p_r).to(u.dimensionless_unscaled).value), L_bf_12.value, places=11)

        # Vectorized broadcasting
        f_arr = np.array([1.0, 10.0, 30.0]) * u.GHz
        L_arr = models.itu525.free_space_basic_transmission_loss(f_arr, 35786.0 * u.km)
        self.assertEqual(L_arr.shape, (3,))

        # Domain validation errors
        with self.assertRaises(ValueError):
            models.itu525.free_space_basic_transmission_loss(0.0, 1.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_basic_transmission_loss(1.0, -5.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_radar_loss(1.0, 1.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_field_strength(-1.0, 1.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_power_flux_density(-1.0, 1.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_received_power(-1.0, 1.0, 1.0)

    def test_historical_versions_parity_and_constants(self):
        f = np.array([0.3, 1.0, 12.0]) * u.GHz
        d = 10.0 * u.km
        eirp = 500.0 * u.W
        sigma = 5.0 * u.m**2

        models.itu525.change_version(5)
        ref_lbf = models.itu525.free_space_basic_transmission_loss(f, d).value
        ref_lbr = models.itu525.free_space_radar_loss(f, d, sigma).value
        ref_e = models.itu525.free_space_field_strength(eirp, d).value
        ref_s = models.itu525.free_space_power_flux_density(eirp, d).value
        ref_pr = models.itu525.free_space_received_power(eirp, f, d).value

        # P.525-4 (2019-08), P.525-3 (2016-11), and P.525-2 (1994-08): exact mathematical parity with P.525-5
        for ver in (4, 3, 2):
            models.itu525.change_version(ver)
            self.assertEqual(models.itu525.get_version(), ver)
            np.testing.assert_allclose(
                models.itu525.free_space_basic_transmission_loss(f, d).value, ref_lbf, rtol=0, atol=1e-14
            )
            np.testing.assert_allclose(models.itu525.free_space_radar_loss(f, d, sigma).value, ref_lbr, rtol=0, atol=1e-14)
            np.testing.assert_allclose(models.itu525.free_space_field_strength(eirp, d).value, ref_e, rtol=0, atol=1e-14)
            np.testing.assert_allclose(models.itu525.free_space_power_flux_density(eirp, d).value, ref_s, rtol=0, atol=1e-14)
            np.testing.assert_allclose(models.itu525.free_space_received_power(eirp, f, d).value, ref_pr, rtol=0, atol=1e-14)
            # Eq. (4) printed constant 32.4 and Eq. (6) constant 103.4
            lbf_1_1 = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km).value
            self.assertAlmostEqual(lbf_1_1, 32.4 + 20.0 * np.log10(1000.0), delta=0.05)
            lbr_1_10 = models.itu525.free_space_radar_loss(1.0 * u.GHz, 10.0 * u.km, 1.0 * u.m**2).value
            self.assertAlmostEqual(lbr_1_10, 103.4 + 20.0 * np.log10(1000.0) + 40.0 * np.log10(10.0), delta=0.05)

        # P.525-1 (1982-07, CCIR Rec. 525-1): introduced §3 radar loss; exact primary Eq. (3) parity
        models.itu525.change_version(1)
        self.assertEqual(models.itu525.get_version(), 1)
        np.testing.assert_allclose(models.itu525.free_space_basic_transmission_loss(f, d).value, ref_lbf, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_radar_loss(f, d, sigma).value, ref_lbr, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_field_strength(eirp, d).value, ref_e, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_power_flux_density(eirp, d).value, ref_s, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_received_power(eirp, f, d).value, ref_pr, rtol=0, atol=1e-14)
        # Eq. (4) printed constant 32.5 (within 0.06 dB of exact 32.4478) and Eq. (6) constant 103.4
        lbf_1_1 = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km).value
        self.assertAlmostEqual(lbf_1_1, 32.5 + 20.0 * np.log10(1000.0), delta=0.06)
        lbr_1_10 = models.itu525.free_space_radar_loss(1.0 * u.GHz, 10.0 * u.km, 1.0 * u.m**2).value
        self.assertAlmostEqual(lbr_1_10, 103.4 + 20.0 * np.log10(1000.0) + 40.0 * np.log10(10.0), delta=0.05)

        # P.525-0 (1978-07, CCIR Rec. 525): no §3 radar equation; exact primary Eq. (3) parity for other 4 functions
        models.itu525.change_version(0)
        self.assertEqual(models.itu525.get_version(), 0)
        np.testing.assert_allclose(models.itu525.free_space_basic_transmission_loss(f, d).value, ref_lbf, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_field_strength(eirp, d).value, ref_e, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_power_flux_density(eirp, d).value, ref_s, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_received_power(eirp, f, d).value, ref_pr, rtol=0, atol=1e-14)
        # Eq. (4) printed constant 32.45 (within 0.005 dB of exact 32.4478)
        lbf_1_1 = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km).value
        self.assertAlmostEqual(lbf_1_1, 32.45 + 20.0 * np.log10(1000.0), delta=0.005)
        # Radar free-space loss was not defined in P.525-0 (introduced in P.525-1)
        with self.assertRaises(NotImplementedError):
            models.itu525.free_space_radar_loss(f, d, sigma)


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
