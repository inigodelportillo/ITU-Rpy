import warnings

import numpy as np

import itur
from itur import models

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
