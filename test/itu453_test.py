import warnings

import numpy as np
import pytest
from astropy import units as u

import itur
from itur import models
from itur.models import itu453

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation453(HermeticTestCase):
    MODEL_VERSIONS = {"itu453": 14}

    def setUp(self):
        super().setUp()
        self.versions = [4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]

    @staticmethod
    def test_all_functions_453():
        version = models.itu453.get_version()

        T = 15 * itur.u.deg_C
        e = (T.value * 7.5 / 216.7) * u.hPa
        Pd = 1013.15 * itur.u.hPa
        P = 1013.15 * itur.u.hPa
        H = 60 * itur.u.percent
        lat = 51
        lon = -53
        p = 0.51
        p_exact = 0.5

        models.itu453.wet_term_radio_refractivity(e, T)
        models.itu453.wet_term_radio_refractivity([e, e], [T, T])
        models.itu453.wet_term_radio_refractivity(e, [T, T])

        models.itu453.radio_refractive_index(P, e, T)
        models.itu453.radio_refractive_index([P, P], [e, e], [T, T])
        models.itu453.radio_refractive_index([P, P], [e, e], T)
        models.itu453.radio_refractive_index([P, P], e, [T, T])
        models.itu453.radio_refractive_index(P, [e, e], [T, T])

        models.itu453.dry_term_radio_refractivity(Pd, T)
        models.itu453.dry_term_radio_refractivity([Pd, Pd], [T, T])

        models.itu453.water_vapour_pressure(T, P, H, type_hydrometeor="water")
        models.itu453.water_vapour_pressure(T, P, H, type_hydrometeor="ice")
        models.itu453.water_vapour_pressure([T, T], [P, P], [H, H], type_hydrometeor="water")
        models.itu453.water_vapour_pressure([T, T], [P, P], [H, H], type_hydrometeor="ice")
        models.itu453.water_vapour_pressure([T, T], P, [H, H], type_hydrometeor="water")
        models.itu453.water_vapour_pressure([T, T], P, [H, H], type_hydrometeor="ice")
        models.itu453.water_vapour_pressure([T, T], [P, P], H, type_hydrometeor="water")
        models.itu453.water_vapour_pressure([T, T], [P, P], H, type_hydrometeor="ice")

        models.itu453.saturation_vapour_pressure(T, P, type_hydrometeor="water")
        models.itu453.saturation_vapour_pressure(T, P, type_hydrometeor="ice")
        models.itu453.saturation_vapour_pressure([T, T], [P, P], type_hydrometeor="water")
        models.itu453.saturation_vapour_pressure([T, T], [P, P], type_hydrometeor="ice")
        models.itu453.saturation_vapour_pressure([T, T], P, type_hydrometeor="water")
        models.itu453.saturation_vapour_pressure([T, T], P, type_hydrometeor="ice")
        models.itu453.saturation_vapour_pressure(T, [P, P], type_hydrometeor="water")
        models.itu453.saturation_vapour_pressure(T, [P, P], type_hydrometeor="ice")

        if version >= 8:
            models.itu453.map_wet_term_radio_refractivity(lat, lon, p)
            models.itu453.map_wet_term_radio_refractivity([lat, lat], [lon, lon], [p, p])
            models.itu453.map_wet_term_radio_refractivity(lat, lon, [p, p])

        if version >= 11:
            models.itu453.DN65(lat, lon, p_exact)
            models.itu453.DN65([lat, lat], [lon, lon], [p_exact, p_exact])
            models.itu453.DN65(lat, lon, [p_exact, p_exact])

            models.itu453.DN1(lat, lon, p_exact)
            models.itu453.DN1([lat, lat], [lon, lon], [p_exact, p_exact])
            models.itu453.DN1(lat, lon, [p_exact, p_exact])

        models.itu453.surface_refractivity(0.5)
        if version >= 8:
            models.itu453.modified_refractivity(315.0, 0.5)

    def test_453(self):

        for version in self.versions:
            models.itu453.change_version(version)
            self.test_all_functions_453()
            self.assertEqual(models.itu453.get_version(), version)

    def test_surface_and_modified_refractivity(self):
        models.itu453.change_version(14)
        # Eq. 12: Ns = N0 * exp(-hs / h0)
        ns_0 = models.itu453.surface_refractivity(0.0)
        self.assertEqual(ns_0.unit, itur.u.dimensionless_unscaled)
        self.assertAlmostEqual(ns_0.value, 315.0, places=10)
        ns_1 = models.itu453.surface_refractivity(1000.0 * itur.u.m)
        self.assertAlmostEqual(ns_1.value, 315.0 * np.exp(-1.0 / 7.35), places=10)
        # Eq. 17: M(h) = N(h) + 157 * h
        m_val = models.itu453.modified_refractivity(300.0, 500.0 * itur.u.m)
        self.assertEqual(m_val.unit, itur.u.dimensionless_unscaled)
        self.assertAlmostEqual(m_val.value, 300.0 + 157.0 * 0.5, places=10)
        # Verify P.453-14 ValEx Nwet values (Kuala Lumpur, London)
        self.assertAlmostEqual(models.itu453.map_wet_term_radio_refractivity(3.133, 101.7, 50).value, 128.14080027, places=5)
        self.assertAlmostEqual(models.itu453.map_wet_term_radio_refractivity(25.78, -80.22, 50).value, 113.2738672, places=5)

    def test_map_units_and_bounds(self):
        models.itu453.change_version(13)
        n_wet = models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 50)
        dn65 = models.itu453.DN65(51.5, -0.14, 1)
        dn1 = models.itu453.DN1(51.5, -0.14, 1)
        self.assertEqual(n_wet.unit, itur.u.dimensionless_unscaled)
        self.assertEqual(dn65.unit, 1 / itur.u.km)
        self.assertEqual(dn1.unit, 1 / itur.u.km)

        # South Pole and North Pole must return finite values (no NaN)
        sp = models.itu453.map_wet_term_radio_refractivity(-90.0, 0.0, 50)
        np_val = models.itu453.map_wet_term_radio_refractivity(90.0, 0.0, 50)
        self.assertTrue(np.isfinite(sp.value))
        self.assertTrue(np.isfinite(np_val.value))

        # p > 99 warns and returns finite value (no 0/0 NaN); p <= 0 returns NaN
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            n_995 = models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 99.5)
            self.assertGreaterEqual(len(w), 1)
        self.assertTrue(np.isfinite(n_995.value))
        self.assertTrue(np.isnan(models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 0.0).value))

        # Quantity inputs for lat, lon, p
        n_q = models.itu453.map_wet_term_radio_refractivity(51.5 * itur.u.deg, -0.14 * itur.u.deg, 50.0 * itur.u.pct)
        self.assertAlmostEqual(n_q.value, n_wet.value, places=10)

        # Invalid type_hydrometeor raises ValueError (not UnboundLocalError)
        with self.assertRaises(ValueError):
            models.itu453.saturation_vapour_pressure(15.0, 1013.25, type_hydrometeor="snow")

    def test_dn_log_p_interp_clamping_and_broadcasting(self):
        for version in (13, 12, 11):
            models.itu453.change_version(version)
            # DN65 & DN1 log-p interpolation for non-tabulated and float32 p
            for fn in (models.itu453.DN65, models.itu453.DN1):
                v2 = fn(51.5, -0.14, 2.0).value
                v5 = fn(51.5, -0.14, 5.0).value
                v3 = fn(51.5, -0.14, 3.0).value
                expected = v2 + (v5 - v2) * ((np.log(3.0) - np.log(2.0)) / (np.log(5.0) - np.log(2.0)))
                self.assertAlmostEqual(v3, expected, places=10)

                v01_f64 = fn(51.5, -0.14, 0.1).value
                v01_f32 = fn(51.5, -0.14, np.float32(0.1)).value
                self.assertAlmostEqual(v01_f32, v01_f64, places=5)

                for bad_p in (0.0, -1.0, np.nan, np.inf):
                    self.assertTrue(np.isnan(fn(51.5, -0.14, bad_p).value))

            # Mixed scalar + array (lat, lon) broadcasting across all 3 maps
            lons = np.array([-0.14, 12.49])
            for fn, p_val in (
                (models.itu453.map_wet_term_radio_refractivity, 50.0),
                (models.itu453.DN65, 1.0),
                (models.itu453.DN1, 1.0),
            ):
                arr_lon = fn(51.5, lons, p_val)
                self.assertEqual(arr_lon.shape, (2,))
                for i, lon_i in enumerate(lons):
                    self.assertAlmostEqual(arr_lon.value[i], fn(51.5, lon_i, p_val).value, places=10)
                arr_lat = fn(np.array([51.5, 41.9]), -0.14, p_val)
                self.assertEqual(arr_lat.shape, (2,))
                self.assertAlmostEqual(arr_lat.value[0], fn(51.5, -0.14, p_val).value, places=10)
                self.assertAlmostEqual(arr_lat.value[1], fn(41.9, -0.14, p_val).value, places=10)

            # Invalid p <= 0 or non-finite p returns NaN on N_wet for v11, v12 & v13
            for bad_p in (0.0, -10.0, np.nan, np.inf):
                self.assertTrue(np.isnan(models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, bad_p).value))

        # P.453-13: N_wet extrapolated past 99% (e.g. p=100%, 150%) is clamped >= 0
        # while OOB latitude still returns NaN
        models.itu453.change_version(13)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            n_100 = models.itu453.map_wet_term_radio_refractivity(59.25, 135.0, 100.0).value
            n_150 = models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 150.0).value
            n_oob = models.itu453.map_wet_term_radio_refractivity(95.0, 0.0, 100.0).value
        self.assertGreaterEqual(n_100, 0.0)
        self.assertGreaterEqual(n_150, 0.0)
        self.assertTrue(np.isnan(n_oob))

    def test_version_11_enhancement_factor_and_parity(self):
        # P.453-11 Eq. (9) uses 0.00320 / 5.9e-7 (water) and 0.00382 / 6.4e-7 (ice)
        t_w, p_hpa, h_pct = 20.0, 1013.25, 60.0
        t_i = -10.0
        ef_w_11 = 1 + 1e-4 * (7.2 + p_hpa * (0.00320 + 5.9e-7 * t_w**2))
        es_w_11 = ef_w_11 * 6.1121 * np.exp((18.678 - t_w / 234.5) * t_w / (t_w + 257.14))
        ef_i_11 = 1 + 1e-4 * (2.2 + p_hpa * (0.00382 + 6.4e-7 * t_i**2))
        es_i_11 = ef_i_11 * 6.1115 * np.exp((23.036 - t_i / 333.7) * t_i / (t_i + 279.82))

        models.itu453.change_version(11)
        es_w = models.itu453.saturation_vapour_pressure(t_w, p_hpa, type_hydrometeor="water")
        es_i = models.itu453.saturation_vapour_pressure(t_i, p_hpa, type_hydrometeor="ice")
        e_w = models.itu453.water_vapour_pressure(t_w, p_hpa, h_pct, type_hydrometeor="water")
        self.assertAlmostEqual(es_w.value, es_w_11, places=10)
        self.assertAlmostEqual(es_i.value, es_i_11, places=10)
        self.assertAlmostEqual(e_w.value, h_pct * es_w_11 / 100.0, places=10)
        with self.assertRaises(ValueError):
            models.itu453.saturation_vapour_pressure(t_w, p_hpa, type_hydrometeor="snow")

        # Compare against P.453-12: EF differs while all other equations & maps match
        n_11 = models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value
        nd_11 = models.itu453.dry_term_radio_refractivity(1003.25, 293.15).value
        nw_11 = models.itu453.wet_term_radio_refractivity(10.0, 293.15).value
        ns_11 = models.itu453.surface_refractivity(0.5).value
        m_11 = models.itu453.modified_refractivity(300.0, 0.5).value
        map_nw_11 = models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 50).value
        dn65_11 = models.itu453.DN65(51.5, -0.14, 1.0).value
        dn1_11 = models.itu453.DN1(51.5, -0.14, 1.0).value

        models.itu453.change_version(12)
        self.assertNotAlmostEqual(es_w.value, models.itu453.saturation_vapour_pressure(t_w, p_hpa, "water").value, places=3)
        self.assertNotAlmostEqual(es_i.value, models.itu453.saturation_vapour_pressure(t_i, p_hpa, "ice").value, places=4)
        self.assertAlmostEqual(n_11, models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value, places=12)
        self.assertAlmostEqual(nd_11, models.itu453.dry_term_radio_refractivity(1003.25, 293.15).value, places=12)
        self.assertAlmostEqual(nw_11, models.itu453.wet_term_radio_refractivity(10.0, 293.15).value, places=12)
        self.assertAlmostEqual(ns_11, models.itu453.surface_refractivity(0.5).value, places=12)
        self.assertAlmostEqual(m_11, models.itu453.modified_refractivity(300.0, 0.5).value, places=12)
        self.assertAlmostEqual(map_nw_11, models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 50).value, places=12)
        self.assertAlmostEqual(dn65_11, models.itu453.DN65(51.5, -0.14, 1.0).value, places=12)
        self.assertAlmostEqual(dn1_11, models.itu453.DN1(51.5, -0.14, 1.0).value, places=12)

    def test_version_10_refractivity_and_maps(self):
        # P.453-10 Eq. (2): N = (77.6/T) * (P + 4810 * e/T), Eq. (4): N_wet = 3.732e5 * e / T**2
        models.itu453.change_version(10)
        nw_expected = 3.732e5 * 10.0 / 293.15**2
        self.assertAlmostEqual(models.itu453.wet_term_radio_refractivity(10, 293.15).value, nw_expected, places=10)
        self.assertAlmostEqual(
            models.itu453.wet_term_radio_refractivity(10 * u.hPa, 20 * u.deg_C).value, nw_expected, places=10
        )

        # Verify Eq. (2) with P = Pd + e matches P.453-11 within 0.02% over -50..+40 deg C
        for t_c in (-50.0, -10.0, 15.0, 40.0):
            t_k = t_c + 273.15
            e_val = 10.0 if t_c >= 0 else 0.5
            pd_val = 1013.25 - e_val
            models.itu453.change_version(10)
            n_10 = models.itu453.radio_refractive_index(pd_val, e_val, t_k).value
            expected_n_10 = 1.0 + 1e-6 * (77.6 / t_k) * ((pd_val + e_val) + 4810.0 * e_val / t_k)
            self.assertAlmostEqual(n_10, expected_n_10, places=12)
            models.itu453.change_version(11)
            n_11 = models.itu453.radio_refractive_index(pd_val, e_val, t_k).value
            rel_diff_N = abs((n_10 - 1.0) - (n_11 - 1.0)) / (n_11 - 1.0)
            self.assertLess(rel_diff_N, 2e-4)

        # EF & ESANWET parity with P.453-11
        models.itu453.change_version(10)
        es_w_10 = models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value
        es_i_10 = models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value
        map_nw_10 = models.itu453.map_wet_term_radio_refractivity(51.5, 359.86).value
        self.assertAlmostEqual(map_nw_10, 45.130667, places=5)
        self.assertTrue(np.isnan(models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 0.0).value))
        with self.assertRaises(NotImplementedError):
            models.itu453.DN65(51.5, -0.14, 1.0)
        with self.assertRaises(NotImplementedError):
            models.itu453.DN1(51.5, -0.14, 1.0)

        models.itu453.change_version(11)
        self.assertAlmostEqual(es_w_10, models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value, places=12)
        self.assertAlmostEqual(es_i_10, models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value, places=12)

    def test_version_9_magnus_saturation_vapour_pressure(self):
        # P.453-9 Eq. (6): e_s = a * exp(b * t / (t + c)), no EF or d term
        t_w, t_i, h_pct = 20.0, -10.0, 60.0
        es_w_exp = 6.1121 * np.exp(17.502 * t_w / (t_w + 240.97))
        es_i_exp = 6.1115 * np.exp(22.452 * t_i / (t_i + 272.55))

        models.itu453.change_version(9)
        es_w_1 = models.itu453.saturation_vapour_pressure(t_w, 1013.25, "water")
        es_w_2 = models.itu453.saturation_vapour_pressure(t_w, 500.0, "water")
        es_i = models.itu453.saturation_vapour_pressure(t_i, 1013.25, "ice")
        e_w = models.itu453.water_vapour_pressure(t_w, 1013.25, h_pct, "water")
        self.assertAlmostEqual(es_w_1.value, es_w_exp, places=10)
        self.assertAlmostEqual(es_w_2.value, es_w_exp, places=10)
        self.assertAlmostEqual(es_i.value, es_i_exp, places=10)
        self.assertAlmostEqual(e_w.value, h_pct * es_w_exp / 100.0, places=10)
        # Array P broadcasting matches v10..14 shape while ignoring P values
        es_arr = models.itu453.saturation_vapour_pressure(t_w, [500.0, 1013.25], "water")
        self.assertEqual(es_arr.shape, (2,))
        np.testing.assert_allclose(es_arr.value, [es_w_exp, es_w_exp], rtol=0, atol=1e-12)
        with self.assertRaises(ValueError):
            models.itu453.saturation_vapour_pressure(t_w, 1013.25, "snow")
        # ESANWET parity & DN65/DN1 NotImplementedError
        self.assertAlmostEqual(models.itu453.map_wet_term_radio_refractivity(51.5, 359.86).value, 45.130667, places=5)
        with self.assertRaises(NotImplementedError):
            models.itu453.DN65(51.5, -0.14, 1.0)
        with self.assertRaises(NotImplementedError):
            models.itu453.DN1(51.5, -0.14, 1.0)

        # Differs from P.453-10 Buck/EF formula
        models.itu453.change_version(10)
        es_w_10 = models.itu453.saturation_vapour_pressure(t_w, 1013.25, "water").value
        self.assertNotAlmostEqual(es_w_1.value, es_w_10, places=2)

    def test_version_8_parity_with_version_9(self):
        models.itu453.change_version(8)
        vals_8 = (
            models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value,
            models.itu453.dry_term_radio_refractivity(1013.25, 293.15).value,
            models.itu453.wet_term_radio_refractivity(10.0, 293.15).value,
            models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value,
            models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value,
            models.itu453.water_vapour_pressure(20.0, 1013.25, 60.0, "water").value,
            models.itu453.map_wet_term_radio_refractivity(51.5, 359.86).value,
            models.itu453.surface_refractivity(0.5).value,
            models.itu453.modified_refractivity(300.0, 0.5).value,
        )
        with self.assertRaises(NotImplementedError):
            models.itu453.DN65(51.5, -0.14, 1.0)
        with self.assertRaises(NotImplementedError):
            models.itu453.DN1(51.5, -0.14, 1.0)

        models.itu453.change_version(9)
        vals_9 = (
            models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value,
            models.itu453.dry_term_radio_refractivity(1013.25, 293.15).value,
            models.itu453.wet_term_radio_refractivity(10.0, 293.15).value,
            models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value,
            models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value,
            models.itu453.water_vapour_pressure(20.0, 1013.25, 60.0, "water").value,
            models.itu453.map_wet_term_radio_refractivity(51.5, 359.86).value,
            models.itu453.surface_refractivity(0.5).value,
            models.itu453.modified_refractivity(300.0, 0.5).value,
        )
        np.testing.assert_allclose(vals_8, vals_9, rtol=0, atol=1e-12)

    def test_pre_v8_analytical_and_not_implemented(self):
        models.itu453.change_version(8)
        vals_8 = (
            models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value,
            models.itu453.dry_term_radio_refractivity(1013.25, 293.15).value,
            models.itu453.wet_term_radio_refractivity(10.0, 293.15).value,
            models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value,
            models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value,
            models.itu453.water_vapour_pressure(20.0, 1013.25, 60.0, "water").value,
            models.itu453.surface_refractivity(0.5).value,
        )

        for version in (7, 6, 5, 4):
            models.itu453.change_version(version)
            vals = (
                models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value,
                models.itu453.dry_term_radio_refractivity(1013.25, 293.15).value,
                models.itu453.wet_term_radio_refractivity(10.0, 293.15).value,
                models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value,
                models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value,
                models.itu453.water_vapour_pressure(20.0, 1013.25, 60.0, "water").value,
                models.itu453.surface_refractivity(0.5).value,
            )
            np.testing.assert_allclose(vals, vals_8, rtol=0, atol=1e-12)
            with self.assertRaises(NotImplementedError):
                models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 50)
            with self.assertRaises(NotImplementedError):
                models.itu453.DN65(51.5, -0.14, 1.0)
            with self.assertRaises(NotImplementedError):
                models.itu453.DN1(51.5, -0.14, 1.0)
            with self.assertRaises(NotImplementedError):
                models.itu453.modified_refractivity(300.0, 0.5)


# Regression tests for confirmed fuzz bugs in ITU-R P.453 (itur.models.itu453).


@pytest.mark.parametrize("version", [11, 12, 13, 14])
@pytest.mark.parametrize("fn_name", ["DN65", "DN1"])
@pytest.mark.parametrize("bad_p", [100.01, 150.0, 1000.0])
def test_dn_maps_reject_p_over_100(version, fn_name, bad_p):
    itu453.change_version(version)
    fn = getattr(itu453, fn_name)
    assert np.isnan(fn(40.0, -3.0, bad_p).value)
    # Vectorized over p with (lat, lon) excluded -> shape (len(p), len(lat)).
    arr = fn(np.array([40.0, 51.5]), np.array([-3.0, -0.14]), np.array([bad_p, 1.0])).value
    assert arr.shape == (2, 2)
    assert np.all(np.isnan(arr[0]))
    assert np.all(np.isfinite(arr[1]))


@pytest.mark.parametrize("fn_name", ["DN65", "DN1"])
def test_dn_maps_p_100_still_extrapolates_with_warning(fn_name):
    itu453.change_version(14)
    fn = getattr(itu453, fn_name)
    with pytest.warns(RuntimeWarning, match="only defined for probabilities"):
        val = fn(40.0, -3.0, 100.0).value
    assert np.isfinite(val)


@pytest.mark.parametrize("version", [8, 9, 10, 11, 12])
@pytest.mark.parametrize("bad_p", [100.01, 150.0, 1000.0])
def test_map_wet_term_v8_to_v12_rejects_p_over_100(version, bad_p):
    itu453.change_version(version)
    assert np.isnan(itu453.map_wet_term_radio_refractivity(40.0, -3.0, bad_p).value)
    # Vectorized over p with (lat, lon) excluded -> shape (len(p), len(lat)).
    arr = itu453.map_wet_term_radio_refractivity(
        np.array([40.0, 51.5]), np.array([-3.0, -0.14]), np.array([bad_p, 50.0])
    ).value
    assert arr.shape == (2, 2)
    assert np.all(np.isnan(arr[0]))
    assert np.all(np.isfinite(arr[1]))


@pytest.mark.parametrize("version", [8, 9, 10, 11, 12])
def test_map_wet_term_v8_to_v12_accepts_p_100(version):
    itu453.change_version(version)
    val = itu453.map_wet_term_radio_refractivity(40.0, -3.0, 100.0).value
    assert np.isfinite(val)


@pytest.mark.parametrize("version", [11, 12, 13, 14])
@pytest.mark.parametrize("fn_name", ["DN65", "DN1"])
@pytest.mark.parametrize("knot", [0.1, 0.2, 99.8, 99.9])
def test_dn_maps_float32_knots_exact_match_no_warning(version, fn_name, knot):
    itu453.change_version(version)
    fn = getattr(itu453, fn_name)
    with warnings.catch_warnings(record=True) as w_f64:
        warnings.simplefilter("always")
        val_f64 = fn(40.0, -3.0, np.float64(knot)).value
    with warnings.catch_warnings(record=True) as w_f32:
        warnings.simplefilter("always")
        val_f32 = fn(40.0, -3.0, np.float32(knot)).value
    assert w_f64 == []
    assert w_f32 == []
    assert val_f32 == val_f64


@pytest.mark.parametrize("fn_name", ["DN65", "DN1"])
def test_dn_maps_genuinely_out_of_range_float64_still_warns(fn_name):
    itu453.change_version(14)
    fn = getattr(itu453, fn_name)
    with pytest.warns(RuntimeWarning, match="only defined for probabilities"):
        val = fn(40.0, -3.0, 99.9001).value
    assert np.isfinite(val)


@pytest.mark.parametrize("version", [13, 14])
@pytest.mark.parametrize("knot", [0.1, 0.2, 0.3, 99.0])
def test_map_wet_term_v13_v14_float32_knots_exact_match_no_warning(version, knot):
    itu453.change_version(version)
    with warnings.catch_warnings(record=True) as w_f64:
        warnings.simplefilter("always")
        val_f64 = itu453.map_wet_term_radio_refractivity(40.0, -3.0, np.float64(knot)).value
    with warnings.catch_warnings(record=True) as w_f32:
        warnings.simplefilter("always")
        val_f32 = itu453.map_wet_term_radio_refractivity(40.0, -3.0, np.float32(knot)).value
    assert w_f64 == []
    assert w_f32 == []
    assert val_f32 == val_f64


def test_map_wet_term_v14_float32_99_9_still_warns():
    itu453.change_version(14)
    with pytest.warns(RuntimeWarning, match="only defined for probabilities"):
        val = itu453.map_wet_term_radio_refractivity(40.0, -3.0, np.float32(99.9)).value
    assert np.isfinite(val)


def test_map_wet_term_v13_v14_p_over_100_contract_preserved():
    # Existing contract in test/itu453_test.py expects clamped >= 0 for p=150%.
    for version in (13, 14):
        itu453.change_version(version)
        with pytest.warns(RuntimeWarning, match="only defined for probabilities"):
            val = itu453.map_wet_term_radio_refractivity(51.5, -0.14, 150.0).value
        assert val >= 0.0


@pytest.mark.parametrize(
    ("version", "hydrometeor", "pole_t"),
    [
        *((v, "water", -257.14) for v in (10, 11, 12, 13, 14)),
        *((v, "ice", -279.82) for v in (10, 11, 12, 13, 14)),
        *((v, "water", -240.97) for v in (4, 5, 6, 7, 8, 9)),
        *((v, "ice", -272.55) for v in (4, 5, 6, 7, 8, 9)),
    ],
)
def test_saturation_vapour_pressure_pole_scalar_matches_array(version, hydrometeor, pole_t):
    itu453.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        es_scalar = itu453.saturation_vapour_pressure(pole_t, 1013.25, hydrometeor).value
        es_array = itu453.saturation_vapour_pressure(np.array([pole_t]), 1013.25, hydrometeor).value
        es_arr_p = itu453.saturation_vapour_pressure(pole_t, np.array([500.0, 1013.25]), hydrometeor).value
        e_scalar = itu453.water_vapour_pressure(pole_t, 1013.25, 60.0, hydrometeor).value

    assert es_scalar == es_array[0] == 0.0
    np.testing.assert_array_equal(es_arr_p, np.array([0.0, 0.0]))
    assert e_scalar == 0.0
