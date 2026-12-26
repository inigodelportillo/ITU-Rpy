import warnings

import numpy as np
import pytest
from astropy import units as u

from itur import models
from itur.models import itu2108

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation2108(HermeticTestCase):
    MODEL_VERSIONS = {"itu2108": 2}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2]

    @staticmethod
    def test_all_functions_2108():
        f = 10.0 * u.GHz
        d = 1.0 * u.km
        el = 20.0 * u.deg
        p = 50.0
        h = 2.0 * u.m

        models.itu2108.clutter_loss_height_gain(1.5 * u.GHz, h, "suburban")
        models.itu2108.clutter_loss_terrestrial(f, d, p)
        models.itu2108.clutter_loss_earth_space(f, el, p, h=h, h_m=15.0 * u.m)

    def test_2108(self):
        for version in self.versions:
            models.itu2108.change_version(version)
            self.test_all_functions_2108()
            self.assertEqual(models.itu2108.get_version(), version)

    def test_height_gain_units_categories_and_edge_cases(self):
        # Antenna at or above representative clutter height -> 0 dB
        self.assertEqual(models.itu2108.clutter_loss_height_gain(1.5, 10.0, "suburban").value, 0.0)
        self.assertEqual(models.itu2108.clutter_loss_height_gain(1.5, 25.0, "dense urban").value, 0.0)

        # String aliases match numeric codes and units convert cleanly (MHz vs GHz)
        v_num = models.itu2108.clutter_loss_height_gain(1.5, 2.0, 4)
        v_str = models.itu2108.clutter_loss_height_gain(1500.0 * u.MHz, 2.0 * u.m, "urban")
        self.assertAlmostEqual(v_num.value, v_str.value, places=12)

        # Invalid clutter_type raises ValueError or TypeError
        with self.assertRaises(ValueError):
            models.itu2108.clutter_loss_height_gain(1.5, 2.0, 9)
        with self.assertRaises(ValueError):
            models.itu2108.clutter_loss_height_gain(1.5, 2.0, "unknown")
        with self.assertRaises(TypeError):
            models.itu2108.clutter_loss_height_gain(1.5, 2.0, 1.5)

    def test_terrestrial_distance_cap_and_vectorization(self):
        # Losses for d >= 2 km are capped at d = 2 km
        l_2km = models.itu2108.clutter_loss_terrestrial(10.0, 2.0, 50.0).value
        l_10km = models.itu2108.clutter_loss_terrestrial(10.0, 10.0, 50.0).value
        self.assertAlmostEqual(l_2km, l_10km, places=12)

        # Array broadcasting and unit conversion (m vs km)
        f_arr = np.array([2.0, 10.0, 30.0]) * u.GHz
        l_arr = models.itu2108.clutter_loss_terrestrial(f_arr, 650.0 * u.m, 50.0)
        self.assertEqual(l_arr.shape, (3,))
        self.assertAlmostEqual(
            l_arr[1].value,
            models.itu2108.clutter_loss_terrestrial(10.0, 0.65, 50.0).value,
            places=12,
        )

    def test_v2_earth_space_scenarios_probabilities_and_k0_limit(self):
        models.itu2108.change_version(2)

        # Scenario aliases match representative median clutter heights
        for name, hm_val in (("low-rise", 5.0), ("mid-rise", 15.0), ("high-rise", 25.0)):
            val_str = models.itu2108.clutter_loss_earth_space(20.0, 30.0, 50.0, h=1.5, h_m=name)
            val_num = models.itu2108.clutter_loss_earth_space(20.0, 30.0, 50.0, h=1.5, h_m=hm_val)
            self.assertAlmostEqual(val_str.value, val_num.value, places=12)

        with self.assertRaises(ValueError):
            models.itu2108.clutter_loss_earth_space(20.0, 30.0, 50.0, h_m="skyscraper")

        # Mid-rise k == 0 limit at h = 2.6 m evaluates cleanly without NaN/warnings
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            p_los = models.itu2108.los_probability(30.0, h=2.6, h_m="mid-rise")
            p_fc = models.itu2108.fresnel_clearance_probability(10.0, 30.0, h=2.6, h_m="mid-rise")
            l_ces = models.itu2108.clutter_loss_earth_space(10.0, 30.0, 50.0, h=2.6, h_m="mid-rise")
            self.assertEqual(len(w), 0)
        self.assertTrue(0.0 <= p_fc.value <= p_los.value <= 100.0)
        self.assertTrue(np.isfinite(l_ces.value))

        # Monotonicity in p across FcLoS, FoLoS, and NLoS regimes
        p_vec = np.array([0.5, 5.0, 20.0, 50.0, 80.0, 95.0, 99.0])
        l_vec = models.itu2108.clutter_loss_earth_space(10.0, 20.0, p_vec, h=1.5, h_m=15.0)
        self.assertEqual(l_vec.shape, p_vec.shape)
        self.assertTrue(np.all(np.diff(l_vec.value) >= -1e-12))

        # Radians match degrees
        l_rad = models.itu2108.clutter_loss_earth_space(10.0, np.deg2rad(20.0) * u.rad, 50.0, h=1.5, h_m=15.0)
        self.assertAlmostEqual(l_rad.value, l_vec[3].value, places=12)

        # v1 raises NotImplementedError for v2-only LoS/Fresnel probability helpers
        models.itu2108.change_version(1)
        with self.assertRaises(NotImplementedError):
            models.itu2108.los_probability(30.0)
        with self.assertRaises(NotImplementedError):
            models.itu2108.fresnel_clearance_probability(10.0, 30.0)

    def test_v0_terrestrial_and_version_parity(self):
        from scipy.special import erfinv

        models.itu2108.change_version(0)
        self.assertEqual(models.itu2108.get_version(), 0)
        inst = getattr(models.itu2108, "__model").instance
        self.assertEqual((inst.year, inst.month), (2017, 6))
        self.assertEqual(inst.link, "https://www.itu.int/rec/R-REC-P.2108-0-201706-S/en")

        # v0 raises NotImplementedError for v2-only LoS/Fresnel probability helpers
        with self.assertRaises(NotImplementedError):
            models.itu2108.los_probability(30.0)
        with self.assertRaises(NotImplementedError):
            models.itu2108.fresnel_clearance_probability(10.0, 30.0)

        # Constant sigma = 6 dB symmetry around p = 50%
        l_5 = models.itu2108.clutter_loss_terrestrial(16.0, 1.0, 5.0).value
        l_50 = models.itu2108.clutter_loss_terrestrial(16.0, 1.0, 50.0).value
        l_95 = models.itu2108.clutter_loss_terrestrial(16.0, 1.0, 95.0).value
        expected_offset = 6.0 * np.sqrt(2.0) * erfinv(1.0 - 2.0 * 0.05)
        self.assertAlmostEqual(l_50 - l_5, expected_offset, places=12)
        self.assertAlmostEqual(l_95 - l_50, expected_offset, places=12)

        # Asymptotic limit as d -> inf at p = 50% equals L_l = 23.5 + 9.6 * log10(f)
        for f_ghz in (2.0, 10.0, 40.0, 67.0):
            l_inf = models.itu2108.clutter_loss_terrestrial(f_ghz, 1e4, 50.0).value
            self.assertAlmostEqual(l_inf, 23.5 + 9.6 * np.log10(f_ghz), places=6)

        # No 2 km distance cap in P.2108-0 (loss keeps growing slightly beyond d = 2 km)
        l_2km_v0 = models.itu2108.clutter_loss_terrestrial(67.0, 2.0, 50.0).value
        l_10km_v0 = models.itu2108.clutter_loss_terrestrial(67.0, 10.0, 50.0).value
        self.assertGreater(l_10km_v0, l_2km_v0 + 0.2)

        # Units (MHz/GHz, m/km) and array broadcasting
        f_arr = np.array([2000.0, 16000.0, 67000.0]) * u.MHz
        l_arr = models.itu2108.clutter_loss_terrestrial(f_arr, 1000.0 * u.m, 50.0)
        self.assertEqual(l_arr.shape, (3,))
        self.assertAlmostEqual(l_arr[1].value, l_50, places=12)

        # Compare against P.2108-1: §3.2 diverges, while §3.1 and §3.3 match identically
        hg_v0 = [models.itu2108.clutter_loss_height_gain(1.5, 2.0, c).value for c in range(1, 6)]
        es_v0 = models.itu2108.clutter_loss_earth_space(30.0, np.array([5.0, 30.0, 80.0]), 50.0).value
        terr_v0 = models.itu2108.clutter_loss_terrestrial(40.0, 2.0, 50.0).value

        models.itu2108.change_version(1)
        hg_v1 = [models.itu2108.clutter_loss_height_gain(1.5, 2.0, c).value for c in range(1, 6)]
        es_v1 = models.itu2108.clutter_loss_earth_space(30.0, np.array([5.0, 30.0, 80.0]), 50.0).value
        terr_v1 = models.itu2108.clutter_loss_terrestrial(40.0, 2.0, 50.0).value

        np.testing.assert_allclose(hg_v0, hg_v1, atol=1e-12, rtol=1e-12)
        np.testing.assert_allclose(es_v0, es_v1, atol=1e-12, rtol=1e-12)
        self.assertGreater(abs(terr_v0 - terr_v1), 5.0)


class TestRecommendation2108Fixes:
    """Regression tests for ITU-R P.2108 fuzz-discovered bugs."""

    @pytest.fixture(autouse=True)
    def _restore_version(self):
        prev = itu2108.get_version()
        itu2108.change_version(2)
        try:
            yield
        finally:
            itu2108.change_version(prev)

    @pytest.mark.parametrize("bad_hm", [np.nan, None])
    def test_v2_hm_nan_and_none_propagate_nan(self, bad_hm):
        assert np.isnan(itu2108.los_probability(30.0, 1.5, bad_hm).to_value(u.pct))
        assert np.isnan(itu2108.fresnel_clearance_probability(10.0, 30.0, 1.5, bad_hm).to_value(u.pct))
        assert np.isnan(itu2108.clutter_loss_earth_space(10.0, 30.0, 50.0, 1.5, bad_hm).to_value(u.dB))

    def test_v2_hm_array_nan_element_propagates_only_nan(self):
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
    def test_v2_earth_space_out_of_range_p_returns_nan(self, p_val):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            val = itu2108.clutter_loss_earth_space(10.0, 30.0, p_val, 1.5, 15.0).to_value(u.dB)
        assert np.isnan(val)
        assert not [w for w in caught if issubclass(w.category, RuntimeWarning)]

    def test_v2_earth_space_p_boundaries_and_vector(self):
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
    def test_terrestrial_zero_distance_and_frequency(self, version):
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
    def test_terrestrial_extreme_frequency_and_accuracy(self, version):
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
    def test_v2_los_and_fresnel_upper_bound_clamped(self, el):
        p_los = itu2108.los_probability(el, 1.5, 15.0).to_value(u.pct)
        p_fc = itu2108.fresnel_clearance_probability(10.0, el, 1.5, 15.0).to_value(u.pct)
        assert p_los == 100.0
        assert 0.0 <= p_fc <= p_los <= 100.0

        # With h = 50 m (where V_max_p == 100%), out-of-range elevation also clamps cleanly to 100%
        p_fc_high = itu2108.fresnel_clearance_probability(10.0, el, 50.0, 15.0).to_value(u.pct)
        assert p_fc_high == 100.0

    def test_v2_los_and_fresnel_lower_bound_preserved(self):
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
    def test_v2_fresnel_large_h_no_overflow_warning(self, h_m, h):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            p_fc = itu2108.fresnel_clearance_probability(10.0, 30.0, h, h_m).to_value(u.pct)
        assert not [w for w in caught if issubclass(w.category, RuntimeWarning)]
        assert p_fc == 100.0
