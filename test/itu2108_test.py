import warnings

import numpy as np
from astropy import units as u

from itur import models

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
