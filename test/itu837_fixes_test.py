"""Regression tests for ITU-R P.837 fuzz-testing bug fixes."""

import warnings

import numpy as np

from itur import models, u

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestITU837FuzzFixes(HermeticTestCase):
    MODEL_VERSIONS = {"itu837": 8, "itu1510": 1}

    def test_v56_unavailability_large_finite_R_no_overflow(self):
        for version in (5, 6):
            models.itu837.change_version(version)
            for R in (2e4, 1e5, 1e100, 1e308, 1.5e308, np.finfo(float).max, np.inf):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    val = models.itu837.unavailability_from_rainfall_rate(-76.5, 30.375, R)
                self.assertEqual(val.unit, u.pct)
                self.assertEqual(val.value, 0.0, f"v{version}, R={R}")
                self.assertEqual(caught, [], f"Unexpected warning for v{version}, R={R}: {caught}")

            # OOB latitude still yields NaN for large finite R
            self.assertTrue(np.isnan(models.itu837.unavailability_from_rainfall_rate(91.0, 0.0, 1.5e308).value))

            # Mixed array handles normal, large finite, +inf, negative, zero, and NaN
            p0 = models.itu837.rainfall_probability(-76.5, 30.375).value
            r_arr = np.array([0.0, 10.0, 1.5e308, np.inf, -1.0, -np.inf, np.nan])
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                out = models.itu837.unavailability_from_rainfall_rate(-76.5, 30.375, r_arr)
            self.assertEqual(caught, [])
            self.assertEqual(out.shape, r_arr.shape)
            self.assertAlmostEqual(out.value[0], p0, places=12)
            self.assertTrue(0.0 < out.value[1] < p0)
            self.assertEqual(out.value[2], 0.0)
            self.assertEqual(out.value[3], 0.0)
            self.assertTrue(np.isnan(out.value[4]))
            self.assertTrue(np.isnan(out.value[5]))
            self.assertTrue(np.isnan(out.value[6]))

    def test_v56_unavailability_exact_near_threshold_and_subnormal_P0(self):
        for version in (5, 6):
            models.itu837.change_version(version)
            # Values just below and above the 2e4 threshold are consistent (0.0 in float64)
            v_below = models.itu837.unavailability_from_rainfall_rate(40.0, -70.0, 19999.0).value
            v_above = models.itu837.unavailability_from_rainfall_rate(40.0, -70.0, 20001.0).value
            self.assertEqual(v_below, 0.0)
            self.assertEqual(v_above, 0.0)

        # Tiny positive P0 where b = (Mc + Ms) / (21797 * P0) overflows to +inf
        # must still return P0 for R == 0 (not NaN) and a finite value for R > 0
        cls_inst = models.itu837._ITU837_6()
        cls_inst.Pr6 = lambda lat, lon: np.full(lat.shape, 1e-310)
        cls_inst.Mt = lambda lat, lon: np.full(lat.shape, 1000.0)
        cls_inst.Beta = lambda lat, lon: np.full(lat.shape, 0.5)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = cls_inst.unavailability_from_rainfall_rate(
                np.array([0.0, 0.0, 0.0]),
                np.array([0.0, 0.0, 0.0]),
                np.array([0.0, 1.0, -1.0]),
            )
        self.assertEqual(caught, [])
        self.assertEqual(res[0], 1e-310)
        self.assertAlmostEqual(res[1], 1e-310 * np.exp(-1.09 / 26.02), delta=1e-322)
        self.assertTrue(np.isnan(res[2]))

    def test_rainfall_rate_p_above_100_returns_nan(self):
        for version in (5, 6, 7, 8):
            models.itu837.change_version(version)
            for bad_p in (100.0001, 150.0, np.inf, -np.inf, 0.0, -1.0, np.nan):
                val = models.itu837.rainfall_rate(40.0, -70.0, bad_p)
                self.assertEqual(val.unit, u.mm / u.hr)
                self.assertTrue(np.isnan(val.value), f"v{version}, p={bad_p}: got {val}")

            # Boundary p == 100.0 is valid and returns 0.0 mm/h
            val_100 = models.itu837.rainfall_rate(40.0, -70.0, 100.0)
            self.assertEqual(val_100.value, 0.0)

            # Array input mixing valid, boundary, and out-of-range p
            p_arr = np.array([0.1, 100.0, 150.0, np.inf, 0.0, -5.0, np.nan])
            out = models.itu837.rainfall_rate(40.0, -70.0, p_arr)
            self.assertEqual(out.shape, p_arr.shape)
            self.assertTrue(np.isfinite(out.value[0]) and out.value[0] > 0.0)
            self.assertEqual(out.value[1], 0.0)
            self.assertTrue(np.all(np.isnan(out.value[2:])))

    def test_v8_monthly_rainfall_rate_p_above_100_returns_nan(self):
        models.itu837.change_version(8)
        for bad_p in (100.0001, 150.0, np.inf, -np.inf, 0.0, -1.0, np.nan):
            val = models.itu837.monthly_rainfall_rate(40.0, -70.0, bad_p, 1)
            self.assertEqual(val.unit, u.mm / u.hr)
            self.assertTrue(np.isnan(val.value), f"monthly p={bad_p}: got {val}")

        # Boundary p == 100.0 is valid and returns 0.0 mm/h
        self.assertEqual(models.itu837.monthly_rainfall_rate(40.0, -70.0, 100.0, 1).value, 0.0)

        # Array of p values and array of months
        p_arr = np.array([0.1, 100.0, 150.0, np.inf])
        out = models.itu837.monthly_rainfall_rate(40.0, -70.0, p_arr, 1)
        self.assertEqual(out.shape, (4,))
        self.assertTrue(np.isfinite(out.value[0]) and out.value[0] > 0.0)
        self.assertEqual(out.value[1], 0.0)
        self.assertTrue(np.isnan(out.value[2]))
        self.assertTrue(np.isnan(out.value[3]))

        # Month validation still takes precedence even when p > 100
        with self.assertRaises(ValueError):
            models.itu837.monthly_rainfall_rate(40.0, -70.0, 150.0, 13)
        with self.assertRaises(TypeError):
            models.itu837.monthly_rainfall_rate(40.0, -70.0, 150.0, True)

    def test_unavailability_negative_R_returns_nan(self):
        for version in (5, 6, 7, 8):
            models.itu837.change_version(version)
            p0 = models.itu837.rainfall_probability(40.0, -70.0).value
            for neg_R in (-1e-300, -1.0, -100.0, -np.inf):
                val = models.itu837.unavailability_from_rainfall_rate(40.0, -70.0, neg_R)
                self.assertEqual(val.unit, u.pct)
                self.assertTrue(np.isnan(val.value), f"v{version}, R={neg_R}: got {val}")

            # R == 0.0 and -0.0 return P0; R == +inf returns 0.0
            self.assertAlmostEqual(
                models.itu837.unavailability_from_rainfall_rate(40.0, -70.0, 0.0).value,
                p0,
                places=12,
            )
            self.assertAlmostEqual(
                models.itu837.unavailability_from_rainfall_rate(40.0, -70.0, -0.0).value,
                p0,
                places=12,
            )
            self.assertEqual(models.itu837.unavailability_from_rainfall_rate(40.0, -70.0, np.inf).value, 0.0)

            # Negative R also returns NaN on a zero-rain/polar cell (Antarctica)
            p0_ant = models.itu837.rainfall_probability(-89.125, -173.125).value
            self.assertTrue(np.isnan(models.itu837.unavailability_from_rainfall_rate(-89.125, -173.125, -1.0).value))
            self.assertAlmostEqual(
                models.itu837.unavailability_from_rainfall_rate(-89.125, -173.125, 0.0).value,
                p0_ant,
                places=12,
            )
            if version >= 7:
                self.assertEqual(p0_ant, 0.0)

            # Vectorized array check
            r_arr = np.array([-1.0, -np.inf, 0.0, 10.0, np.inf, np.nan])
            out = models.itu837.unavailability_from_rainfall_rate(40.0, -70.0, r_arr)
            self.assertEqual(out.shape, r_arr.shape)
            self.assertTrue(np.isnan(out.value[0]))
            self.assertTrue(np.isnan(out.value[1]))
            self.assertAlmostEqual(out.value[2], p0, places=12)
            self.assertTrue(0.0 < out.value[3] < p0)
            self.assertEqual(out.value[4], 0.0)
            self.assertTrue(np.isnan(out.value[5]))

    def test_v8_monthly_unavailability_negative_R_returns_nan(self):
        models.itu837.change_version(8)
        p0_jan = models.itu837.monthly_rainfall_probability(40.0, -70.0, 1).value
        for neg_R in (-1e-300, -1.0, -100.0, -np.inf):
            val = models.itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, neg_R, 1)
            self.assertEqual(val.unit, u.pct)
            self.assertTrue(np.isnan(val.value), f"monthly R={neg_R}: got {val}")

        self.assertAlmostEqual(
            models.itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, 0.0, 1).value,
            p0_jan,
            places=12,
        )
        self.assertAlmostEqual(
            models.itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, -0.0, 1).value,
            p0_jan,
            places=12,
        )
        self.assertEqual(models.itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, np.inf, 1).value, 0.0)

        r_arr = np.array([-1.0, -np.inf, 0.0, 10.0, np.inf, np.nan])
        out = models.itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, r_arr, 1)
        self.assertEqual(out.shape, r_arr.shape)
        self.assertTrue(np.isnan(out.value[0]))
        self.assertTrue(np.isnan(out.value[1]))
        self.assertAlmostEqual(out.value[2], p0_jan, places=12)
        self.assertTrue(0.0 < out.value[3] < p0_jan)
        self.assertEqual(out.value[4], 0.0)
        self.assertTrue(np.isnan(out.value[5]))

    def test_v78_p001_approx_vs_exact_contract_preserved(self):
        for version in (7, 8):
            models.itu837.change_version(version)
            r_default = models.itu837.rainfall_rate(51.5, -0.14, 0.01).value
            r_approx = models.itu837.rainfall_rate(51.5, -0.14, 0.01, mode="approx").value
            r_exact = models.itu837.rainfall_rate(51.5, -0.14, 0.01, mode="exact").value
            self.assertAlmostEqual(r_default, 26.48052, places=5)
            self.assertEqual(r_approx, r_default)
            self.assertNotEqual(r_exact, r_default)
