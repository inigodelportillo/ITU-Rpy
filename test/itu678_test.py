import warnings

import numpy as np

import itur
from itur import models

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation678(HermeticTestCase):
    MODEL_VERSIONS = {"itu678": 3}

    def test_poles_and_oob_latitude_678(self):
        # Poles and |lat| in (89.75, 90] must be finite, positive, and
        # azimuthally continuous at +-90 deg
        for lat_p in (90.0, -90.0, 89.9, -89.9):
            v = models.itu678.inter_annual_variability(0.01, lat_p, 0.0)
            r = models.itu678.risk_of_exceedance(0.01, 0.01, lat_p, 0.0)
            self.assertTrue(np.isfinite(v.value) and v.value > 0)
            self.assertAlmostEqual(r.value, 50.0, places=8)

        # Azimuthal constancy at North and South Poles
        v_np = models.itu678.inter_annual_variability(0.01, 90.0, np.array([0.0, 90.0, 180.0, 270.0])).value
        v_sp = models.itu678.inter_annual_variability(0.01, -90.0, np.array([-120.0, 0.0, 45.0, 180.0])).value
        self.assertAlmostEqual(np.ptp(v_np), 0.0, places=12)
        self.assertAlmostEqual(np.ptp(v_sp), 0.0, places=12)

        # Out-of-bounds |lat| > 90 returns NaN
        for lat_oob in (90.5, -90.5):
            self.assertTrue(np.isnan(models.itu678.inter_annual_variability(0.01, lat_oob, 0.0).value))

    def test_probability_bounds_and_cache_integrity_678(self):
        inst = models.itu678._ITU678_3_()
        # Direct variance_of_estimation matches reference and caches valid p
        ve = inst.variance_of_estimation(0.01)
        self.assertAlmostEqual(ve, 3.318670e-6, delta=1e-9)
        self.assertIn(0.01, inst._variance_of_estimation_cache)

        # Direct climatic_ratio wraps negative longitude cleanly
        rc_ny = inst.climatic_ratio(40.7, -74.0)
        rc_ny_360 = inst.climatic_ratio(40.7, 286.0)
        self.assertTrue(np.isfinite(rc_ny))
        self.assertAlmostEqual(float(rc_ny), float(rc_ny_360), places=12)

        # Out-of-domain p raises ValueError without polluting cache
        for bad_p in (0.0, -0.01, 1.0, 2.0, 1369.0, np.inf):
            with self.assertRaises(ValueError):
                inst.variance_of_estimation(bad_p)
            with self.assertRaises(ValueError):
                models.itu678.inter_annual_variability(bad_p, 51.5, -0.14)
            with self.assertRaises(ValueError):
                models.itu678.risk_of_exceedance(bad_p, 0.01, 51.5, -0.14)
            self.assertNotIn(bad_p, inst._variance_of_estimation_cache)

        # NaN p returns NaN without crashing or polluting cache
        self.assertTrue(np.isnan(inst.variance_of_estimation(np.nan)))
        self.assertTrue(np.isnan(models.itu678.inter_annual_variability(np.nan, 51.5, -0.14).value))
        self.assertTrue(all(np.isfinite(k) for k in inst._variance_of_estimation_cache))

        # Valid p in (0, 1) outside [1e-4, 0.02] warns and stays positive
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            v_hi = models.itu678.inter_annual_variability(0.05, 51.5, -0.14)
            self.assertGreaterEqual(len(w), 1)
        self.assertTrue(np.isfinite(v_hi.value) and v_hi.value > 0)

    def test_arrays_quantities_and_broadcasting_678(self):
        # Array and list p / pr support
        p_list = [0.001, 0.01]
        v_arr = models.itu678.inter_annual_variability(p_list, 51.5, -0.14)
        self.assertEqual(v_arr.shape, (2,))
        for i, p_i in enumerate(p_list):
            self.assertAlmostEqual(
                v_arr.value[i],
                models.itu678.inter_annual_variability(p_i, 51.5, -0.14).value,
                places=12,
            )

        r_list = models.itu678.risk_of_exceedance(0.01, [0.005, 0.01, 0.02], 51.5, -0.14)
        self.assertEqual(r_list.shape, (3,))
        self.assertGreater(r_list.value[0], 50.0)
        self.assertAlmostEqual(r_list.value[1], 50.0, places=8)
        self.assertLess(r_list.value[2], 50.0)

        # Astropy Quantity inputs for lat, lon (deg & rad), and p (pct)
        v_ref = models.itu678.inter_annual_variability(0.01, 51.5, -0.14)
        v_q_deg = models.itu678.inter_annual_variability(1.0 * itur.u.pct, 51.5 * itur.u.deg, -0.14 * itur.u.deg)
        v_q_rad = models.itu678.inter_annual_variability(0.01, np.deg2rad(51.5) * itur.u.rad, np.deg2rad(-0.14) * itur.u.rad)
        self.assertAlmostEqual(v_q_deg.value, v_ref.value, places=12)
        self.assertAlmostEqual(v_q_rad.value, v_ref.value, places=12)

        # Mixed scalar + array (lat, lon) broadcasting
        lons = np.array([-0.14, 10.0, 20.0])
        v_b = models.itu678.inter_annual_variability(0.01, 51.5, lons)
        r_b = models.itu678.risk_of_exceedance(0.01, 0.01, 51.5, lons)
        self.assertEqual(v_b.shape, (3,))
        self.assertEqual(r_b.shape, (3,))
        for i, lon_i in enumerate(lons):
            self.assertAlmostEqual(
                v_b.value[i],
                models.itu678.inter_annual_variability(0.01, 51.5, lon_i).value,
                places=12,
            )
            self.assertAlmostEqual(r_b.value[i], 50.0, places=8)

    def test_array_lat_and_p_wrappers_678(self):
        lats = [40.4, 51.5]
        v_lat = models.itu678.inter_annual_variability(0.01, lats, -0.14)
        r_lat = models.itu678.risk_of_exceedance(0.01, 0.01, lats, -0.14)
        self.assertEqual(v_lat.shape, (2,))
        self.assertEqual(r_lat.shape, (2,))
        np.testing.assert_allclose(r_lat.value, [50.0, 50.0], atol=1e-8)

        r_p = models.itu678.risk_of_exceedance([0.005, 0.01], 0.01, 51.5, -0.14)
        self.assertEqual(r_p.shape, (2,))
        self.assertLess(r_p.value[0], 50.0)
        self.assertAlmostEqual(r_p.value[1], 50.0, places=8)

    def test_version_2_metadata_and_land_vs_ocean_678(self):
        # Verify version switching and metadata for P.678-2
        models.itu678.change_version(2)
        self.assertEqual(models.itu678.get_version(), 2)
        inst2 = models.itu678._ITU678_2_()
        inst3 = models.itu678._ITU678_3_()
        self.assertEqual(inst2.__version__, 2)
        self.assertEqual(inst2.year, 2013)
        self.assertEqual(inst2.month, 9)
        self.assertEqual(inst2.link, "https://www.itu.int/rec/R-REC-P.678-2-201309-S/en")

        # Estimation variance is identical between P.678-2 and P.678-3
        for p in (0.0001, 0.001, 0.01, 0.02):
            self.assertEqual(inst2.variance_of_estimation(p), inst3.variance_of_estimation(p))

        # On land cells, P.678-2 (unrounded GPCC) and P.678-3 (4-decimal rounded GPCC)
        # agree within 5e-5 while differing slightly (proving distinct maps are loaded)
        land_points = [
            (51.5, -0.14),  # London
            (40.7, -74.0),  # New York
            (0.0, 36.8),  # Nairobi
            (-33.9, 151.2),  # Sydney
            (35.7, 139.7),  # Tokyo
            (40.4, -3.7),  # Madrid
            (13.0, 25.0),  # Sahel
        ]
        max_rc_diff = 0.0
        for lat, lon in land_points:
            rc2 = float(inst2.climatic_ratio(lat, lon))
            rc3 = float(inst3.climatic_ratio(lat, lon))
            self.assertTrue(np.isfinite(rc2) and rc2 > 0)
            diff = abs(rc2 - rc3)
            self.assertLessEqual(diff, 5.1e-5)
            max_rc_diff = max(max_rc_diff, diff)
        self.assertGreater(max_rc_diff, 0.0)

        # Over oceans, Antarctica, and polar caps, P.678-2 is NaN (land-only GPCC map)
        # whereas P.678-3 is finite (adds GPCP ocean coverage)
        ocean_and_polar = [
            (30.0, -40.0),  # Mid-Atlantic
            (-30.0, -140.0),  # South Pacific
            (-80.0, 0.0),  # Antarctica
            (90.0, 0.0),  # North Pole
            (-90.0, 0.0),  # South Pole
        ]
        for lat, lon in ocean_and_polar:
            self.assertTrue(np.isnan(models.itu678.inter_annual_variability(0.01, lat, lon).value))
            self.assertTrue(np.isnan(models.itu678.risk_of_exceedance(0.01, 0.01, lat, lon).value))
            self.assertTrue(np.isfinite(inst3.climatic_ratio(lat, lon)))

        # Warning text cites P.678-2 when p is outside [1e-4, 0.02]
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            v_hi = models.itu678.inter_annual_variability(0.05, 51.5, -0.14)
            self.assertGreaterEqual(len(w), 1)
            self.assertIn("P.678-2", str(w[0].message))
        self.assertTrue(np.isfinite(v_hi.value) and v_hi.value > 0)

        # Arrays, Quantities, and broadcasting work under P.678-2
        v_ref = models.itu678.inter_annual_variability(0.01, 51.5, -0.14)
        v_q = models.itu678.inter_annual_variability(1.0 * itur.u.pct, 51.5 * itur.u.deg, -0.14 * itur.u.deg)
        self.assertAlmostEqual(v_q.value, v_ref.value, places=12)
        v_arr = models.itu678.inter_annual_variability([0.001, 0.01], 51.5, -0.14)
        self.assertEqual(v_arr.shape, (2,))
        r_arr = models.itu678.risk_of_exceedance(0.01, [0.005, 0.01, 0.02], 51.5, -0.14)
        self.assertAlmostEqual(r_arr.value[1], 50.0, places=8)
        self.assertGreater(r_arr.value[0], 50.0)
        self.assertLess(r_arr.value[2], 50.0)
