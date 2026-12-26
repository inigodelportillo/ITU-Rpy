from __future__ import annotations

import warnings

import numpy as np
import pytest
from astropy import units as u
from astropy.utils.masked import Masked

import itur
from itur import models
from itur.models import itu838

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation838(HermeticTestCase):
    MODEL_VERSIONS = {"itu838": 3}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2, 3]

    @staticmethod
    def test_all_functions_838():

        f = 29 * itur.u.GHz
        el = 32
        tau = 45
        R = 10 * itur.u.mm / itur.u.hr

        models.itu838.rain_specific_attenuation_coefficients(f, el, tau)
        models.itu838.rain_specific_attenuation_coefficients([f, f], [el, el], [tau, tau])
        models.itu838.rain_specific_attenuation_coefficients(f, [el, el], [tau, tau])

        models.itu838.rain_specific_attenuation(R, f, el, tau)
        models.itu838.rain_specific_attenuation(R, [f, f], el, [tau, tau])
        models.itu838.rain_specific_attenuation(R, [f, f], [el, el], [tau, tau])
        models.itu838.rain_specific_attenuation([R, R], [f, f], [el, el], [tau, tau])

    def test_838(self):
        for version in self.versions:
            models.itu838.change_version(version)
            self.test_all_functions_838()
            self.assertEqual(models.itu838.get_version(), version)

    def test_vectorization_matches_scalar_all_versions(self):
        freqs = [10.0, 14.25, 29.0]
        els = [15.0, 32.0, 60.0]
        taus = [0.0, 45.0, 90.0]
        rates = [5.0, 10.0, 50.0]

        for version in self.versions:
            models.itu838.change_version(version)

            # Length-2 arrays (previously silently corrupted k/alpha)
            k2, a2 = models.itu838.rain_specific_attenuation_coefficients(freqs[:2], els[:2], taus[:2])
            g2 = models.itu838.rain_specific_attenuation(rates[:2], freqs[:2], els[:2], taus[:2])
            self.assertEqual(g2.unit, itur.u.dB / itur.u.km)
            self.assertEqual(k2.shape, (2,))
            self.assertEqual(a2.shape, (2,))
            self.assertEqual(g2.shape, (2,))

            # Length-3 arrays (previously crashed with ValueError)
            k3, a3 = models.itu838.rain_specific_attenuation_coefficients(freqs, els, taus)
            g3 = models.itu838.rain_specific_attenuation(rates, freqs, els, taus)
            self.assertEqual(k3.shape, (3,))
            self.assertEqual(a3.shape, (3,))
            self.assertEqual(g3.shape, (3,))

            for i in range(3):
                ks, as_ = models.itu838.rain_specific_attenuation_coefficients(freqs[i], els[i], taus[i])
                gs = models.itu838.rain_specific_attenuation(rates[i], freqs[i], els[i], taus[i])
                self.assertAlmostEqual(k3[i], ks, places=12)
                self.assertAlmostEqual(a3[i], as_, places=12)
                self.assertAlmostEqual(g3.value[i], gs.value, places=12)
                if i < 2:
                    self.assertAlmostEqual(k2[i], ks, places=12)
                    self.assertAlmostEqual(a2[i], as_, places=12)
                    self.assertAlmostEqual(g2.value[i], gs.value, places=12)

    def test_2d_and_broadcasting(self):
        models.itu838.change_version(3)
        f_grid = np.array([[10.0, 20.0], [30.0, 40.0]])
        k_grid, a_grid = models.itu838.rain_specific_attenuation_coefficients(f_grid, 30.0, 45.0)
        self.assertEqual(k_grid.shape, (2, 2))
        self.assertEqual(a_grid.shape, (2, 2))
        g_grid = models.itu838.rain_specific_attenuation(25.0, f_grid, 30.0, 45.0)
        self.assertEqual(g_grid.shape, (2, 2))
        for r in range(2):
            for c in range(2):
                gs = models.itu838.rain_specific_attenuation(25.0, f_grid[r, c], 30.0, 45.0)
                self.assertAlmostEqual(g_grid.value[r, c], gs.value, places=12)

    def test_quantity_angle_and_frequency_inputs(self):
        models.itu838.change_version(3)
        g_ref = models.itu838.rain_specific_attenuation(25.0, 29.0, 32.0, 45.0)
        g_deg = models.itu838.rain_specific_attenuation(
            25.0 * itur.u.mm / itur.u.hr, 29000.0 * itur.u.MHz, 32.0 * itur.u.deg, 45.0 * itur.u.deg
        )
        g_rad = models.itu838.rain_specific_attenuation(
            25.0 * itur.u.mm / itur.u.hr, 29.0 * itur.u.GHz, np.deg2rad(32.0) * itur.u.rad, np.deg2rad(45.0) * itur.u.rad
        )
        self.assertAlmostEqual(g_deg.value, g_ref.value, places=12)
        self.assertAlmostEqual(g_rad.value, g_ref.value, places=12)

    def test_polarization_symmetry_and_v0_metadata(self):
        models.itu838.change_version(3)
        # Circular polarization at el=0 has k = (kH + kV) / 2
        kH, _ = models.itu838.rain_specific_attenuation_coefficients(20, 0, 0)
        kV, _ = models.itu838.rain_specific_attenuation_coefficients(20, 0, 90)
        kC, _ = models.itu838.rain_specific_attenuation_coefficients(20, 0, 45)
        self.assertAlmostEqual(kC, 0.5 * (kH + kV), places=12)

        # Zenith path (el=90) is independent of tilt angle tau
        k_z0, a_z0 = models.itu838.rain_specific_attenuation_coefficients(20, 90, 0)
        k_z90, a_z90 = models.itu838.rain_specific_attenuation_coefficients(20, 90, 90)
        self.assertAlmostEqual(k_z0, k_z90, places=12)
        self.assertAlmostEqual(a_z0, a_z90, places=12)

        # P.838-0 approval month is March (3)
        self.assertEqual(models.itu838._ITU838_0_().month, 3)

    def test_domain_validation_and_warnings_838(self):
        for version in self.versions:
            models.itu838.change_version(version)
            # Non-positive or non-finite frequency returns NaN cleanly
            for bad_f in (0.0, -5.0, np.nan, np.inf):
                k, alpha = models.itu838.rain_specific_attenuation_coefficients(bad_f, 30.0, 45.0)
                self.assertTrue(np.isnan(k))
                self.assertTrue(np.isnan(alpha))
                g = models.itu838.rain_specific_attenuation(10.0, bad_f, 30.0, 45.0)
                self.assertTrue(np.isnan(g.value))
                g0 = models.itu838.rain_specific_attenuation(0.0, bad_f, 30.0, 45.0)
                self.assertTrue(np.isnan(g0.value))

            # R == 0 -> 0.0; R < 0 or non-finite R -> NaN
            self.assertEqual(
                models.itu838.rain_specific_attenuation(0.0, 20.0, 30.0, 45.0).value,
                0.0,
            )
            for bad_r in (-1.0, np.nan, np.inf):
                self.assertTrue(np.isnan(models.itu838.rain_specific_attenuation(bad_r, 20.0, 30.0, 45.0).value))

            # Out-of-range frequency warns (f < 1 GHz or f > f_max)
            f_over = 1200.0 if version >= 2 else 500.0
            for f_oor in (0.5, f_over):
                with warnings.catch_warnings(record=True) as w:
                    warnings.simplefilter("always")
                    models.itu838.rain_specific_attenuation_coefficients(f_oor, 30.0, 45.0)
                    self.assertGreaterEqual(len(w), 1)

            # Mixed valid/invalid array preserves valid entries and NaNs invalid
            g_arr = models.itu838.rain_specific_attenuation([0.0, 10.0, -5.0], [20.0, -1.0, 20.0], 30.0, 45.0)
            self.assertEqual(g_arr.value[0], 0.0)
            self.assertTrue(np.isnan(g_arr.value[1]))
            self.assertTrue(np.isnan(g_arr.value[2]))


@pytest.fixture(autouse=True)
def _restore_itu838_version():
    original_version = itu838.get_version()
    try:
        yield
    finally:
        itu838.change_version(original_version)


@pytest.mark.parametrize("f", [400.1, 600.0, 800.0, 1000.0])
def test_v2_warns_above_400ghz_and_clamps(f: float) -> None:
    itu838.change_version(2)
    k400, a400 = itu838.rain_specific_attenuation_coefficients(400.0, 0.0, 0.0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        k, alpha = itu838.rain_specific_attenuation_coefficients(f, 0.0, 0.0)

    assert len(caught) == 1
    assert issubclass(caught[0].category, RuntimeWarning)
    assert "400 GHz" in str(caught[0].message)
    assert k == pytest.approx(k400, rel=1e-15, abs=0.0)
    assert alpha == pytest.approx(a400, rel=1e-15, abs=0.0)


@pytest.mark.parametrize("version", [0, 1, 2])
def test_v0_to_v2_no_warning_at_boundaries(version: int) -> None:
    itu838.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        itu838.rain_specific_attenuation_coefficients(1.0, 0.0, 0.0)
        itu838.rain_specific_attenuation_coefficients(400.0, 0.0, 0.0)
    assert len(caught) == 0


def test_v3_valid_up_to_1000ghz() -> None:
    itu838.change_version(3)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        itu838.rain_specific_attenuation_coefficients(600.0, 0.0, 0.0)
        itu838.rain_specific_attenuation_coefficients(1000.0, 0.0, 0.0)
    assert len(caught) == 0

    with warnings.catch_warnings(record=True) as caught_oor:
        warnings.simplefilter("always")
        itu838.rain_specific_attenuation_coefficients(1000.1, 0.0, 0.0)
    assert len(caught_oor) == 1
    assert "1000 GHz" in str(caught_oor[0].message)


@pytest.mark.parametrize("f", [1e-300, 1e-170])
def test_extreme_low_freq_v2_no_nan_or_divzero(f: float) -> None:
    itu838.change_version(2)
    k1, a1 = itu838.rain_specific_attenuation_coefficients(1.0, 0.0, 0.0)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        k, alpha = itu838.rain_specific_attenuation_coefficients(f, 0.0, 0.0)
        gamma = [itu838.rain_specific_attenuation(r, f, 0.0, 0.0).value for r in (0.0, 1.0, 2.0)]

    for w in caught:
        assert "valid for frequencies between" in str(w.message)
    assert np.isfinite(k) and k == pytest.approx(k1, rel=1e-15, abs=0.0)
    assert np.isfinite(alpha) and alpha == pytest.approx(a1, rel=1e-15, abs=0.0)
    assert gamma[0] == 0.0
    assert gamma[1] == pytest.approx(k1, rel=1e-15, abs=0.0)
    assert gamma[2] == pytest.approx(k1 * (2.0**a1), rel=1e-15, abs=0.0)
    assert gamma[0] < gamma[1] < gamma[2]


@pytest.mark.parametrize("f", [1e160, 1e300])
def test_extreme_high_freq_v2_no_overflow_nan(f: float) -> None:
    itu838.change_version(2)
    k400, a400 = itu838.rain_specific_attenuation_coefficients(400.0, 0.0, 0.0)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        k, alpha = itu838.rain_specific_attenuation_coefficients(f, 0.0, 0.0)
        gamma = [itu838.rain_specific_attenuation(r, f, 0.0, 0.0).value for r in (0.0, 1.0, 2.0)]

    for w in caught:
        assert "valid for frequencies between" in str(w.message)
    assert np.isfinite(k) and k == pytest.approx(k400, rel=1e-15, abs=0.0)
    assert np.isfinite(alpha) and alpha == pytest.approx(a400, rel=1e-15, abs=0.0)
    assert all(np.isfinite(g) for g in gamma)
    assert gamma[0] == 0.0
    assert gamma[0] < gamma[1] < gamma[2]


@pytest.mark.parametrize("version", [0, 1, 2, 3])
@pytest.mark.parametrize("f", [1e-170, 1e-10, 1e-3, 1e50, 1e100, 1e160])
@pytest.mark.parametrize("tau", [0.0, 45.0, 90.0])
def test_extreme_freq_positive_alpha_and_monotonic(version: int, f: float, tau: float) -> None:
    itu838.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        k, alpha = itu838.rain_specific_attenuation_coefficients(f, 0.0, tau)
        rates = [0.0, 1.0, 2.0, 10.0]
        gammas = [itu838.rain_specific_attenuation(r, f, 0.0, tau).value for r in rates]

    assert all("valid for frequencies between" in str(w.message) for w in caught)
    assert np.isfinite(k) and k > 0.0
    assert np.isfinite(alpha) and alpha > 0.0
    assert all(np.isfinite(g) for g in gammas)
    assert gammas[0] == 0.0
    assert gammas[0] < gammas[1] < gammas[2] < gammas[3]


def test_v3_low_freq_clamped_no_blowup() -> None:
    itu838.change_version(3)
    k1, a1 = itu838.rain_specific_attenuation_coefficients(1.0, 0.0, 0.0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        k, alpha = itu838.rain_specific_attenuation_coefficients(0.001, 0.0, 0.0)
        g = itu838.rain_specific_attenuation(10.0, 0.001, 0.0, 0.0).value
    assert len(caught) == 2
    assert all(issubclass(w.category, RuntimeWarning) and "1000 GHz" in str(w.message) for w in caught)
    assert k == pytest.approx(k1, rel=1e-15, abs=0.0)
    assert alpha == pytest.approx(a1, rel=1e-15, abs=0.0)
    assert g == pytest.approx(k1 * (10.0**a1), rel=1e-15, abs=0.0)


@pytest.mark.parametrize("version", [0, 1, 2, 3])
def test_masked_array_fills_masked_entries_with_nan(version: int) -> None:
    itu838.change_version(version)

    # Masked rain rate (float and int)
    R_float = np.ma.array([10.0, 20.0], mask=[False, True])
    g = itu838.rain_specific_attenuation(R_float, 10.0, 30.0, 45.0)
    g0_ref = itu838.rain_specific_attenuation(10.0, 10.0, 30.0, 45.0)
    assert isinstance(g, u.Quantity)
    assert g.unit == u.dB / u.km
    assert g.value[0] == pytest.approx(g0_ref.value, rel=1e-15)
    assert np.isnan(g.value[1])

    R_int = np.ma.array([10, 20], mask=[False, True])
    g_int = itu838.rain_specific_attenuation(R_int, 10.0, 30.0, 45.0)
    assert g_int.value[0] == pytest.approx(g0_ref.value, rel=1e-15)
    assert np.isnan(g_int.value[1])

    # Masked frequency with out-of-range underlying value must not warn
    f_ma = np.ma.array([10.0, 0.001], mask=[False, True])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        k, alpha = itu838.rain_specific_attenuation_coefficients(f_ma, 30.0, 45.0)
        g_zero = itu838.rain_specific_attenuation(0.0, f_ma, 30.0, 45.0)
    assert len(caught) == 0
    assert np.isfinite(k[0]) and np.isnan(k[1])
    assert np.isfinite(alpha[0]) and np.isnan(alpha[1])
    assert g_zero.value[0] == 0.0 and np.isnan(g_zero.value[1])

    # Masked el and tau
    el_ma = np.ma.array([30.0, 60.0], mask=[False, True])
    k_el, a_el = itu838.rain_specific_attenuation_coefficients(10.0, el_ma, 45.0)
    assert np.isfinite(k_el[0]) and np.isnan(k_el[1])
    assert np.isfinite(a_el[0]) and np.isnan(a_el[1])

    tau_ma = np.ma.array([0.0, 90.0], mask=[False, True])
    k_tau, a_tau = itu838.rain_specific_attenuation_coefficients(10.0, 30.0, tau_ma)
    assert np.isfinite(k_tau[0]) and np.isnan(k_tau[1])
    assert np.isfinite(a_tau[0]) and np.isnan(a_tau[1])

    # Scalar np.ma.masked, all-masked, and nomask
    assert np.isnan(itu838.rain_specific_attenuation(np.ma.masked, 10.0, 30.0, 45.0).value)
    g_all_masked = itu838.rain_specific_attenuation(np.ma.array([10.0, 20.0], mask=True), 10.0, 30.0, 45.0)
    assert np.all(np.isnan(g_all_masked.value))
    g_nomask = itu838.rain_specific_attenuation(np.ma.array([10.0, 20.0], mask=np.ma.nomask), 10.0, 30.0, 45.0)
    assert np.all(np.isfinite(g_nomask.value))

    # Astropy MaskedQuantity (with unit conversion)
    f_mq = Masked(np.array([10000.0, 20000.0]) * u.MHz, mask=[False, True])
    k_mq, a_mq = itu838.rain_specific_attenuation_coefficients(f_mq, 30.0, 45.0)
    k_ref, a_ref = itu838.rain_specific_attenuation_coefficients(10.0, 30.0, 45.0)
    assert k_mq[0] == pytest.approx(k_ref, rel=1e-15)
    assert a_mq[0] == pytest.approx(a_ref, rel=1e-15)
    assert np.isnan(k_mq[1]) and np.isnan(a_mq[1])


@pytest.mark.parametrize("version", [0, 1, 2, 3])
@pytest.mark.parametrize("bad_arg", ["f", "el", "tau"])
def test_none_input_raises_for_coefficients(version: int, bad_arg: str) -> None:
    itu838.change_version(version)
    kwargs = {"f": 10.0, "el": 30.0, "tau": 45.0}
    kwargs[bad_arg] = None
    with pytest.raises(TypeError, match="not None"):
        itu838.rain_specific_attenuation_coefficients(**kwargs)


@pytest.mark.parametrize("version", [0, 1, 2, 3])
@pytest.mark.parametrize("bad_arg", ["R", "f", "el", "tau"])
def test_none_input_raises_for_attenuation(version: int, bad_arg: str) -> None:
    itu838.change_version(version)
    kwargs = {"R": 10.0, "f": 10.0, "el": 30.0, "tau": 45.0}
    kwargs[bad_arg] = None
    with pytest.raises(TypeError, match="not None"):
        itu838.rain_specific_attenuation(**kwargs)


def test_none_rain_rate_raises_before_freq_warning() -> None:
    itu838.change_version(2)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        with pytest.raises(TypeError, match=r"Rain rate.*not None"):
            itu838.rain_specific_attenuation(None, 1000.0, 30.0, 45.0)
    assert len(caught) == 0


def test_in_band_reference_values_preserved() -> None:
    # P.838-2 Table 1 spot checks
    itu838.change_version(2)
    for f, kH_ref, aH_ref in [
        (1.0, 0.0000387, 0.9122),
        (10.0, 0.01006, 1.2747),
        (400.0, 1.3163, 0.6840),
    ]:
        kH, aH = itu838.rain_specific_attenuation_coefficients(f, 0.0, 0.0)
        assert kH == pytest.approx(kH_ref, rel=1e-3)
        assert aH == pytest.approx(aH_ref, rel=1e-3)

    # P.838-3 Table 5 spot checks
    itu838.change_version(3)
    for f, kH_ref, aH_ref in [
        (1.0, 0.0000259, 0.9691),
        (10.0, 0.01217, 1.2571),
        (100.0, 1.3671, 0.6815),
        (1000.0, 1.3795, 0.6396),
    ]:
        kH, aH = itu838.rain_specific_attenuation_coefficients(f, 0.0, 0.0)
        assert kH == pytest.approx(kH_ref, rel=1e-3)
        assert aH == pytest.approx(aH_ref, rel=1e-3)


@pytest.mark.parametrize("version", [0, 1, 2, 3])
@pytest.mark.parametrize("bad_f", [0.0, -5.0, np.nan, np.inf, -np.inf])
def test_non_positive_and_non_finite_freq_still_nan(version: int, bad_f: float) -> None:
    itu838.change_version(version)
    k, alpha = itu838.rain_specific_attenuation_coefficients(bad_f, 30.0, 45.0)
    assert np.isnan(k) and np.isnan(alpha)
    g = itu838.rain_specific_attenuation(10.0, bad_f, 30.0, 45.0)
    assert np.isnan(g.value)
