import warnings

import numpy as np

import itur
from itur import models

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation837(HermeticTestCase):
    MODEL_VERSIONS = {"itu837": 8, "itu1510": 1}

    def setUp(self):
        super().setUp()
        self.versions = [5, 6, 7, 8]

    @staticmethod
    def test_all_functions_837():
        lat = 51
        lon = -63
        p = 0.51
        R = 10

        models.itu837.rainfall_probability(lat, lon)
        models.itu837.rainfall_probability([lat, lat], [lon, lon])

        models.itu837.rainfall_rate(lat, lon, p)
        models.itu837.rainfall_rate([lat, lat], [lon, lon], p)
        models.itu837.rainfall_rate([lat, lat], [lon, lon], [p, p])

        models.itu837.unavailability_from_rainfall_rate(lat, lon, R)

        if models.itu837.get_version() >= 8:
            models.itu837.monthly_rainfall_probability(lat, lon, 1)
            models.itu837.monthly_rainfall_rate(lat, lon, p, 1)
            models.itu837.monthly_unavailability_from_rainfall_rate(lat, lon, R, 1)

    def test_837(self):

        for version in self.versions:
            models.itu837.change_version(version)
            self.test_all_functions_837()
            self.assertEqual(models.itu837.get_version(), version)

    def test_vectorized_rainfall_rate_matches_scalar(self):
        models.itu837.change_version(7)
        lats = [51.5, 25.78, 3.133]
        lons = [-0.14, -80.22, 101.7]

        for p, mode in [(0.1, "approx"), (0.01, "exact")]:
            R_vec = models.itu837.rainfall_rate(lats, lons, p, mode=mode)
            self.assertEqual(R_vec.unit, itur.u.mm / itur.u.hr)
            self.assertEqual(len(R_vec), 3)
            for i in range(3):
                R_s = models.itu837.rainfall_rate(lats[i], lons[i], p, mode=mode)
                self.assertAlmostEqual(R_vec.value[i], R_s.value, places=6)

        # 2D grid check
        lat_2d = np.array([[51.5, 25.78], [3.133, 40.4]])
        lon_2d = np.array([[-0.14, -80.22], [101.7, -3.7]])
        R_2d = models.itu837.rainfall_rate(lat_2d, lon_2d, 0.1)
        self.assertEqual(R_2d.shape, (2, 2))
        for r in range(2):
            for c in range(2):
                R_s = models.itu837.rainfall_rate(lat_2d[r, c], lon_2d[r, c], 0.1)
                self.assertAlmostEqual(R_2d.value[r, c], R_s.value, places=6)

    def test_mixed_dry_wet_array_no_int_truncation(self):
        # First point is arid (p > P0 => 0.0); second point must keep float precision
        models.itu837.change_version(7)
        R_vec = models.itu837.rainfall_rate([23.0, 51.5], [30.0, -0.14], 0.1)
        R_london = models.itu837.rainfall_rate(51.5, -0.14, 0.1)
        self.assertEqual(R_vec.value[0], 0.0)
        self.assertAlmostEqual(R_vec.value[1], R_london.value, places=6)
        self.assertGreater(R_vec.value[1] - np.floor(R_vec.value[1]), 0.1)

    def test_step8_tolerance_and_extreme_small_p(self):
        models.itu837.change_version(7)
        # Small Rref where absolute xtol=1e-5 previously violated 0.001% rel error
        p_target = 1.9135
        R_small = models.itu837.rainfall_rate(80.0, 0.0, p_target)
        p_check = models.itu837.unavailability_from_rainfall_rate(80.0, 0.0, R_small)
        rel_err_pct = 100.0 * abs(p_check.value / p_target - 1.0)
        self.assertLess(rel_err_pct, 0.001)

        # Very small p in tropical zone (R > 1000 mm/h) must not crash bisect
        R_extreme = models.itu837.rainfall_rate(3.133, 101.7, 1e-6)
        self.assertGreater(R_extreme.value, 1000.0)

        # Out-of-bounds lat returns NaN instead of crashing bisect
        self.assertTrue(np.isnan(models.itu837.rainfall_rate(91.0, 0.0, 0.1).value))

    def test_unavailability_from_rainfall_rate_roundtrip_and_arrays(self):
        for version in [7, 6, 5]:
            models.itu837.change_version(version)
            for p_in in [0.01, 0.1, 0.5]:
                R = models.itu837.rainfall_rate(51.5, -0.14, p_in, mode="exact")
                p_out = models.itu837.unavailability_from_rainfall_rate(51.5, -0.14, R)
                self.assertEqual(p_out.unit, itur.u.pct)
                self.assertAlmostEqual(p_out.value, p_in, places=5)

            # Vectorized locations & R array
            p_arr = models.itu837.unavailability_from_rainfall_rate([51.5, 25.78], [-0.14, -80.22], [10.0, 25.0])
            self.assertEqual(p_arr.unit, itur.u.pct)
            self.assertEqual(len(p_arr), 2)
            p_0 = models.itu837.unavailability_from_rainfall_rate(51.5, -0.14, 10.0)
            p_1 = models.itu837.unavailability_from_rainfall_rate(25.78, -80.22, 25.0)
            self.assertAlmostEqual(p_arr.value[0], p_0.value, places=8)
            self.assertAlmostEqual(p_arr.value[1], p_1.value, places=8)

        # Zero-rain cell (Antarctica) must return 0% without crashing
        models.itu837.change_version(7)
        p_zero = models.itu837.unavailability_from_rainfall_rate(-89.125, -173.125, 0.0)
        self.assertEqual(p_zero.value, 0.0)

    def test_quantity_inputs_837(self):
        models.itu837.change_version(7)
        R_ref = models.itu837.rainfall_rate(51.5, -0.14, 0.1)
        R_q = models.itu837.rainfall_rate(51.5 * itur.u.deg, -0.14 * itur.u.deg, 0.1 * itur.u.pct)
        self.assertAlmostEqual(R_q.value, R_ref.value, places=10)
        P0_ref = models.itu837.rainfall_probability(51.5, -0.14)
        P0_q = models.itu837.rainfall_probability(51.5 * itur.u.deg, -0.14 * itur.u.deg)
        self.assertAlmostEqual(P0_q.value, P0_ref.value, places=10)

    def test_nan_polar_boundary_and_broadcasting_837(self):
        # P.837-7: NaN p must return NaN without crashing bisect
        models.itu837.change_version(7)
        self.assertTrue(np.isnan(models.itu837.rainfall_rate(51.5, -0.14, np.nan).value))
        r_mix = models.itu837.rainfall_rate(51.5, -0.14, [0.1, np.nan]).value
        self.assertTrue(np.isfinite(r_mix[0]) and r_mix[0] > 0)
        self.assertTrue(np.isnan(r_mix[1]))

        # P.837-7: 90.0 < |lat| <= 90.125 polar OOB band must return NaN
        for lat_oob in (90.001, -90.001):
            self.assertTrue(np.isnan(models.itu837.rainfall_probability(lat_oob, 0.0).value))
            self.assertTrue(np.isnan(models.itu837.rainfall_rate(lat_oob, 0.0, 0.1, mode="exact").value))
            self.assertTrue(np.isnan(models.itu837.rainfall_rate(lat_oob, 0.0, 0.01, mode="approx").value))
            self.assertTrue(np.isnan(models.itu837.unavailability_from_rainfall_rate(lat_oob, 0.0, 10.0).value))

        # P.837-7: exact boundary p == P0 must return 0.0 (not 1e-10)
        p0 = models.itu837.rainfall_probability(51.5, -0.14).value
        self.assertEqual(
            models.itu837.rainfall_rate(51.5, -0.14, p0, mode="exact").value,
            0.0,
        )

        # P.837-5 / P.837-6: OOB/NaN lat, p <= 0, R = +inf, and invalid mode validation
        for version in (6, 5):
            models.itu837.change_version(version)
            for bad_lat in (91.0, -91.0, np.nan):
                self.assertTrue(np.isnan(models.itu837.rainfall_rate(bad_lat, 0.0, 0.1).value))
                self.assertTrue(np.isnan(models.itu837.unavailability_from_rainfall_rate(bad_lat, 0.0, 10.0).value))
            for bad_p in (0.0, -0.5, np.nan):
                self.assertTrue(np.isnan(models.itu837.rainfall_rate(51.5, -0.14, bad_p).value))
            self.assertEqual(
                models.itu837.unavailability_from_rainfall_rate(51.5, -0.14, np.inf).value,
                0.0,
            )
            with self.assertRaises(ValueError):
                models.itu837.rainfall_rate(51.5, -0.14, 0.1, mode="invalid")

        # Mixed scalar + array (lat, lon) broadcasting across v7, v6, and v5
        for version in (7, 6, 5):
            models.itu837.change_version(version)
            lons = np.array([-0.14, 10.0, 20.0])
            p0_arr = models.itu837.rainfall_probability(51.5, lons)
            r_arr = models.itu837.rainfall_rate(51.5, lons, 0.1)
            u_arr = models.itu837.unavailability_from_rainfall_rate(51.5, lons, 10.0)
            self.assertEqual(p0_arr.shape, (3,))
            self.assertEqual(r_arr.shape, (3,))
            self.assertEqual(u_arr.shape, (3,))
            for i, lon_i in enumerate(lons):
                self.assertAlmostEqual(
                    p0_arr.value[i],
                    models.itu837.rainfall_probability(51.5, lon_i).value,
                    places=10,
                )
                self.assertAlmostEqual(
                    r_arr.value[i],
                    models.itu837.rainfall_rate(51.5, lon_i, 0.1).value,
                    places=10,
                )
                self.assertAlmostEqual(
                    u_arr.value[i],
                    models.itu837.unavailability_from_rainfall_rate(51.5, lon_i, 10.0).value,
                    places=10,
                )

    def test_p837_5_matches_p837_6_annex1(self):
        # P.837-5 Annex 1 uses the exact same ERA-40 ESARAIN_*_v5 maps and Eqs. (1)-(2) as P.837-6
        coords = [(51.5, -0.14), (25.78, -80.22), (3.133, 101.7), (50.3, 150.5), (-33.86, 151.21)]
        probs = [0.001, 0.01, 0.1, 1.0, 2.0]

        models.itu837.change_version(6)
        p0_v6 = [models.itu837.rainfall_probability(lat, lon).value for lat, lon in coords]
        rp_v6 = [[models.itu837.rainfall_rate(lat, lon, p).value for p in probs] for lat, lon in coords]
        u_v6 = [models.itu837.unavailability_from_rainfall_rate(lat, lon, 15.0).value for lat, lon in coords]

        models.itu837.change_version(5)
        self.assertEqual(models.itu837.get_version(), 5)
        for idx, (lat, lon) in enumerate(coords):
            self.assertEqual(models.itu837.rainfall_probability(lat, lon).value, p0_v6[idx])
            self.assertEqual(models.itu837.unavailability_from_rainfall_rate(lat, lon, 15.0).value, u_v6[idx])
            for j, p in enumerate(probs):
                self.assertEqual(models.itu837.rainfall_rate(lat, lon, p).value, rp_v6[idx][j])

    def test_monthly_rainfall_837_8(self):
        models.itu837.change_version(8)

        # Weighted average of monthly P0ii equals annual P0
        days = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
        p0_months = models.itu837.monthly_rainfall_probability(51.5, -0.14, list(range(1, 13)))
        self.assertEqual(p0_months.unit, itur.u.pct)
        self.assertEqual(p0_months.shape, (12,))
        p0_ann = models.itu837.rainfall_probability(51.5, -0.14).value
        self.assertAlmostEqual(np.sum(days * p0_months.value) / 365.25, p0_ann, places=10)

        # Roundtrip monthly_rainfall_rate <-> monthly_unavailability_from_rainfall_rate
        for m in (1, 7):
            for p_in in (0.01, 0.1, 1.0):
                rp_m = models.itu837.monthly_rainfall_rate(51.5, -0.14, p_in, m)
                self.assertEqual(rp_m.unit, itur.u.mm / itur.u.hr)
                p_out = models.itu837.monthly_unavailability_from_rainfall_rate(51.5, -0.14, rp_m, m)
                self.assertEqual(p_out.unit, itur.u.pct)
                self.assertAlmostEqual(p_out.value, p_in, places=10)

        # Vectorized locations & 2D grids match scalar calls
        lats = np.array([[51.5, 25.78], [3.133, 28.717]])
        lons = np.array([[-0.14, -80.22], [101.7, 77.3]])
        r_2d = models.itu837.monthly_rainfall_rate(lats, lons, 0.1, 7)
        self.assertEqual(r_2d.shape, (2, 2))
        for r in range(2):
            for c in range(2):
                r_s = models.itu837.monthly_rainfall_rate(lats[r, c], lons[r, c], 0.1, 7)
                self.assertAlmostEqual(r_2d.value[r, c], r_s.value, places=10)

        # Quantity inputs
        rp_q = models.itu837.monthly_rainfall_rate(51.5 * itur.u.deg, -0.14 * itur.u.deg, 0.1 * itur.u.pct, 7)
        rp_f = models.itu837.monthly_rainfall_rate(51.5, -0.14, 0.1, 7)
        self.assertAlmostEqual(rp_q.value, rp_f.value, places=10)

        # Boundary & invalid inputs
        p0_jan = models.itu837.monthly_rainfall_probability(51.5, -0.14, 1).value
        self.assertEqual(models.itu837.monthly_rainfall_rate(51.5, -0.14, p0_jan, 1).value, 0.0)
        self.assertEqual(models.itu837.monthly_rainfall_rate(51.5, -0.14, p0_jan + 5.0, 1).value, 0.0)
        self.assertAlmostEqual(
            models.itu837.monthly_unavailability_from_rainfall_rate(51.5, -0.14, 0.0, 1).value, p0_jan, places=10
        )
        self.assertEqual(models.itu837.monthly_unavailability_from_rainfall_rate(51.5, -0.14, np.inf, 1).value, 0.0)
        self.assertTrue(np.isnan(models.itu837.monthly_rainfall_rate(51.5, -0.14, np.nan, 1).value))
        self.assertTrue(np.isnan(models.itu837.monthly_rainfall_rate(51.5, -0.14, 0.0, 1).value))
        self.assertTrue(np.isnan(models.itu837.monthly_rainfall_probability(90.5, 0.0, 1).value))
        self.assertTrue(np.isnan(models.itu837.monthly_rainfall_rate(90.5, 0.0, 0.1, 1).value))

        # Month validation
        for bad_m in (True, False, 1.5, "1"):
            with self.assertRaises(TypeError):
                models.itu837.monthly_rainfall_rate(51.5, -0.14, 0.1, bad_m)
        for oob_m in (0, 13, -1):
            with self.assertRaises(ValueError):
                models.itu837.monthly_rainfall_rate(51.5, -0.14, 0.1, oob_m)

        # Older versions raise NotImplementedError
        for old_v in (7, 6, 5):
            models.itu837.change_version(old_v)
            with self.assertRaises(NotImplementedError):
                models.itu837.monthly_rainfall_probability(51.5, -0.14, 1)
            with self.assertRaises(NotImplementedError):
                models.itu837.monthly_rainfall_rate(51.5, -0.14, 0.1, 1)
            with self.assertRaises(NotImplementedError):
                models.itu837.monthly_unavailability_from_rainfall_rate(51.5, -0.14, 10.0, 1)


class TestITU837FuzzFixes(HermeticTestCase):
    MODEL_VERSIONS = {"itu837": 8, "itu1510": 1}

    def test_v56_unavailability_large_finite_R_no_overflow(self):
        for version in (5, 6):
            models.itu837.change_version(version)
            for R in (2e4, 1e5, 1e100, 1e308, 1.5e308, np.finfo(float).max, np.inf):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    val = models.itu837.unavailability_from_rainfall_rate(-76.5, 30.375, R)
                self.assertEqual(val.unit, itur.u.pct)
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
                self.assertEqual(val.unit, itur.u.mm / itur.u.hr)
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
            self.assertEqual(val.unit, itur.u.mm / itur.u.hr)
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
                self.assertEqual(val.unit, itur.u.pct)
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
            self.assertEqual(val.unit, itur.u.pct)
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
