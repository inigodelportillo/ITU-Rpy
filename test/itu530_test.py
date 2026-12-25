from __future__ import annotations

import numpy as np
import pytest

import itur
from itur import models
from itur.models import itu530

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation530(HermeticTestCase):
    MODEL_VERSIONS = {
        "itu453": 13,
        "itu530": 17,
        "itu837": 7,
        "itu838": 3,
        "itu1510": 1,
    }

    def setUp(self):
        super().setUp()
        self.versions = [5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]

    @staticmethod
    def test_all_functions_530():

        d1 = d2 = d = 10 * itur.u.km
        f = 29 * itur.u.GHz
        h = h_e = h_r = 100 * itur.u.m
        A = Ap = 10 * itur.u.dB
        el = 45
        XPD_g = 20 * itur.u.dB
        C0_I = 20 * itur.u.dB
        lat = 51
        lon = -53
        p = 0.05

        ver = models.itu530.get_version()
        models.itu530.fresnel_ellipse_radius(d1, d2, f)
        models.itu530.diffraction_loss(d1, d2, h, f)
        if ver >= 9:
            models.itu530.geoclimatic_factor(lat, lon)
        if ver >= 18:
            models.itu530.refractivity_increase_75m(lat, lon)
        if ver >= 9:
            models.itu530.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A)
            models.itu530.multipath_loss(lat, lon, h_e, h_r, d, f, A)
            models.itu530.multipath_enhancement(lat, lon, h_e, h_r, d, f, 5.0 * itur.u.dB)
        models.itu530.rain_attenuation(lat, lon, d, f, el, p)
        models.itu530.inverse_rain_attenuation(lat, lon, d, f, el, Ap)

        if ver >= 14:
            models.itu530.rain_event_count(lat, lon, d, f, el, A)
        if ver >= 9:
            models.itu530.XPD_outage_clear_air(lat, lon, h_e, h_r, d, f, XPD_g, C0_I)
        if ver >= 7:
            models.itu530.XPD_outage_precipitation(lat, lon, d, f, el, C0_I)

    def test_530(self):

        for version in self.versions:
            models.itu530.change_version(version)
            self.test_all_functions_530()
            self.assertEqual(models.itu530.get_version(), version)

    def test_return_units_and_diffraction(self):
        models.itu530.change_version(17)
        F1 = models.itu530.fresnel_ellipse_radius(10, 10, 29)
        Ad = models.itu530.diffraction_loss(10, 10, -5, 29)
        self.assertEqual(F1.unit, itur.u.m)
        self.assertEqual(Ad.unit, itur.u.dB)
        self.assertAlmostEqual(Ad.value, -20.0 * (-5.0) / F1.value + 10.0, places=10)

        N10s = models.itu530.rain_event_count(51, -53, 10, 29, 45, 10)
        self.assertEqual(N10s.unit, itur.u.dimensionless_unscaled)
        self.assertGreater(N10s.value, 1.0)

    def test_rain_attenuation_eq32_and_inverse_roundtrip(self):
        models.itu530.change_version(17)
        # Negative Eq. (32) denominator case: must clamp r=2.5 (positive attenuation)
        A_low = models.itu530.rain_attenuation(40, -3, d=50, f=5, el=0, p=0.01, R001=1.0)
        self.assertEqual(A_low.unit, itur.u.dB)
        self.assertGreater(A_low.value, 0.0)

        # Quantity p and tau inputs
        A_ref = models.itu530.rain_attenuation(51, -53, 10, 29, 45, 0.05, tau=45)
        A_q = models.itu530.rain_attenuation(
            51, -53, 10 * itur.u.km, 29 * itur.u.GHz, 45 * itur.u.deg, 0.05 * itur.u.percent, tau=45 * itur.u.deg
        )
        self.assertEqual(A_q.unit, itur.u.dB)
        self.assertAlmostEqual(A_q.value, A_ref.value, places=10)

        # Closed-form inverse_rain_attenuation round-trip (scalar & array)
        for p_in in [0.001, 0.01, 0.05, 0.5, 1.0]:
            Ap = models.itu530.rain_attenuation(51, -53, 10, 29, 45, p_in)
            p_out = models.itu530.inverse_rain_attenuation(51, -53, 10, 29, 45, Ap)
            self.assertEqual(p_out.unit, itur.u.percent)
            self.assertAlmostEqual(p_out.value, p_in, places=8)

        # Vectorized array inverse_rain_attenuation
        p_vec = models.itu530.inverse_rain_attenuation([51, 40], [-53, -3], 10, 29, 45, 10)
        self.assertEqual(len(p_vec), 2)
        self.assertTrue(np.all(p_vec.value > 0))

    def test_xpd_outage_clear_air_and_precipitation(self):
        models.itu530.change_version(17)
        # Clear-air XPD: verify exact §4.1 formula with P0 = p_w(0) / 100 and % output
        p_w0 = models.itu530.multipath_loss_for_A(51, -53, 100, 100, 30, 10, 0).value
        P0 = p_w0 / 100.0
        eta = 1.0 - np.exp(-0.2 * P0**0.75)
        Q = -10.0 * np.log10(0.7 * eta / P0)
        XPD_0 = 35.0  # XPD_g=30 <= 35 => 35
        M_XPD = (XPD_0 + Q) - 20.0
        expected_pct = 100.0 * P0 * 10.0 ** (-M_XPD / 10.0)
        p_xp = models.itu530.XPD_outage_clear_air(51, -53, 100, 100, 30, 10, 30, 20)
        self.assertEqual(p_xp.unit, itur.u.percent)
        self.assertAlmostEqual(p_xp.value, expected_pct, places=10)

        # Precipitation XPD: el and tau must affect output, and array inputs must work
        p_el0 = models.itu530.XPD_outage_precipitation(51, -53, 10, 29, 0, 20, tau=0)
        p_el60 = models.itu530.XPD_outage_precipitation(51, -53, 10, 29, 60, 20, tau=0)
        self.assertEqual(p_el0.unit, itur.u.percent)
        self.assertNotAlmostEqual(p_el0.value, p_el60.value, places=6)

        p_arr = models.itu530.XPD_outage_precipitation([51, 40], [-53, -3], 10, 29, 0, 20)
        self.assertEqual(len(p_arr), 2)
        self.assertTrue(np.all(np.isfinite(p_arr.value)))

        # High p0 multipath_loss stays finite and _ITU530_16.s_a works directly
        mp_high = models.itu530.multipath_loss(25, 55, 10, 10, 200, 30, 10)
        self.assertTrue(np.isfinite(mp_high.value))
        sa_v16 = models.itu530._ITU530_16.s_a(np.array([[51.0]]), np.array([[0.0]]))
        self.assertTrue(np.isfinite(sa_v16).all())

    def test_itu_table2_c0_formula_and_smoothness(self):
        models.itu530.change_version(17)
        # Official ITU-R WP 3M P.530 Table 2 Case 2:
        # lat=1.17, lon=103.51, d=10 km, f=18 GHz, el=0, tau=0, R001=105.5145 mm/h
        A_0001 = models.itu530.rain_attenuation(1.17, 103.51, 10, 18, 0, 0.001, tau=0, R001=105.5145)
        self.assertAlmostEqual(A_0001.value, 109.8450, places=3)

        # Round-trip invertibility at f > 10 GHz (including f=18 and f=30 GHz)
        for f_ghz in [10.0, 18.0, 30.0]:
            for p_in in [0.001, 0.01, 0.1, 1.0]:
                Ap = models.itu530.rain_attenuation(1.17, 103.51, 10, f_ghz, 0, p_in, tau=0, R001=105.5145)
                p_out = models.itu530.inverse_rain_attenuation(1.17, 103.51, 10, f_ghz, 0, Ap, tau=0, R001=105.5145)
                self.assertAlmostEqual(p_out.value, p_in, places=8)

        # Smooth right-hand derivative of C0 at f=10 GHz (no (f-10)^(-0.2) spike)
        df = 1e-4
        a0 = models.itu530.rain_attenuation(40, -3, 10, 10.0, 0, 0.001, tau=0, R001=40.0).value
        a1 = models.itu530.rain_attenuation(40, -3, 10, 10.0 + df, 0, 0.001, tau=0, R001=40.0).value
        a2 = models.itu530.rain_attenuation(40, -3, 10, 10.0 + 2 * df, 0, 0.001, tau=0, R001=40.0).value
        slope1 = (a1 - a0) / df
        slope2 = (a2 - a1) / df
        self.assertAlmostEqual(slope1, slope2, delta=0.05)

    def test_array_lat_lon_with_scalar_r001_and_quantity_coords(self):
        models.itu530.change_version(17)
        lats = np.array([40.0, 50.0])
        lons = np.array([-3.0, 0.0])

        A_arr = models.itu530.rain_attenuation(lats, lons, 10, 20, 0, 0.01, R001=40.0)
        self.assertEqual(A_arr.shape, (2,))
        self.assertAlmostEqual(A_arr.value[0], A_arr.value[1], places=12)

        p_arr = models.itu530.inverse_rain_attenuation(lats, lons, 10, 20, 0, 10.0, R001=40.0)
        self.assertEqual(p_arr.shape, (2,))
        self.assertAlmostEqual(p_arr.value[0], p_arr.value[1], places=12)

        n_arr = models.itu530.rain_event_count(lats, lons, 10, 20, 0, 10.0, R001=40.0)
        self.assertEqual(n_arr.shape, (2,))

        # Quantity lat/lon in deg and rad must match plain degree floats
        ref_r = models.itu530.rain_attenuation(45.0, -3.0, 10, 20, 0, 0.01)
        deg_r = models.itu530.rain_attenuation(45.0 * itur.u.deg, -3.0 * itur.u.deg, 10, 20, 0, 0.01)
        rad_r = models.itu530.rain_attenuation((np.pi / 4) * itur.u.rad, np.deg2rad(-3.0) * itur.u.rad, 10, 20, 0, 0.01)
        self.assertAlmostEqual(deg_r.value, ref_r.value, places=10)
        self.assertAlmostEqual(rad_r.value, ref_r.value, places=10)

        ref_mp = models.itu530.multipath_loss(45.0, 0.0, 100, 150, 30, 12, 10)
        rad_mp = models.itu530.multipath_loss((np.pi / 4) * itur.u.rad, 0.0 * itur.u.deg, 100, 150, 30, 12, 10)
        self.assertAlmostEqual(rad_mp.value, ref_mp.value, places=10)

        # Mixed scalar lat + array lon broadcasting
        mixed = models.itu530.rain_attenuation(45.0, np.array([-3.0, 0.0]), 10, 20, 0, 0.01)
        self.assertEqual(mixed.shape, (2,))

    def test_v18_v19_digital_maps_multipath_enhancement_and_eq32_clamps(self):
        # Default version is now 19 (via __ITU530__)
        self.assertEqual(models.itu530.__ITU530__().__version__, 19)

        # Verify exact integral LogK.csv and dN75.csv grid-point values (0.25 deg grid)
        models.itu530.change_version(19)
        self.assertAlmostEqual(np.log10(models.itu530.geoclimatic_factor(0.0, 0.0).value), -4.4912, places=4)
        self.assertAlmostEqual(models.itu530.refractivity_increase_75m(0.0, 0.0).value, 9.597, places=4)
        self.assertAlmostEqual(np.log10(models.itu530.geoclimatic_factor(51.0, -53.0).value), -4.8793, places=4)
        self.assertAlmostEqual(models.itu530.refractivity_increase_75m(51.0, -53.0).value, 4.4106, places=4)
        # Positive and negative longitude representations match identically
        self.assertAlmostEqual(
            models.itu530.geoclimatic_factor(51.0, -53.0).value,
            models.itu530.geoclimatic_factor(51.0, 307.0).value,
            places=12,
        )

        # Exact Eqs. (5)-(9) analytical verification for multipath_loss_for_A
        lat, lon = 51.0, -53.0
        h_e, h_r, h_t, d, f, A = 120.0, 180.0, 40.0, 30.0, 10.0, 25.0
        K = 10.0**-4.8793
        dN75 = 4.4106
        e_p = abs(h_r - h_e) / d
        h_c = 0.5 * (h_r + h_e) - d**2 / 102.0 - h_t
        h_L = min(h_e, h_r)
        vsr = min((dN75 / 50.0) ** 1.8 * np.exp(-h_c / (2.5 * np.sqrt(d))), dN75 * d**1.5 * f**0.5 / 24730.0)
        exp_val = -0.376 * np.tanh((h_c - 147.0) / 125.0) - 0.334 * e_p**0.39 - 0.00027 * h_L + 17.85 * vsr - A / 10.0
        expected_pw = K * d**3.51 * (f**2 + 13.0) ** 0.447 * 10.0**exp_val
        got_pw = models.itu530.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A, h_t=h_t)
        self.assertAlmostEqual(got_pw.value, expected_pw, places=10)

        # Enhancement §2.3.3: monotonic on both branches and continuous to ~0.001% across E = 10 dB
        e_low = np.array([1.0, 5.0, 8.0, 10.0])
        e_high = np.array([10.001, 12.0, 15.0])
        pw_low = models.itu530.multipath_enhancement(lat, lon, h_e, h_r, d, f, e_low, h_t=h_t)
        pw_high = models.itu530.multipath_enhancement(lat, lon, h_e, h_r, d, f, e_high, h_t=h_t)
        self.assertEqual(pw_low.unit, itur.u.percent)
        self.assertTrue(np.all(np.diff(pw_low.value) > 0.0))
        self.assertTrue(np.all(np.diff(pw_high.value) > 0.0))
        self.assertAlmostEqual(pw_low.value[-1], pw_high.value[0], delta=0.005)

        # Official WP 3M Table 2 Case 2 (d=10 km <= 30, f=18 GHz >= 6, R001=105.5 >= 3 -> identical in v18 & v19)
        for ver in (18, 19):
            models.itu530.change_version(ver)
            A_0001 = models.itu530.rain_attenuation(1.17, 103.51, 10, 18, 0, 0.001, tau=0, R001=105.5145)
            self.assertAlmostEqual(A_0001.value, 109.8450, places=3)
            p_rt = models.itu530.inverse_rain_attenuation(1.17, 103.51, 10, 18, 0, A_0001, tau=0, R001=105.5145)
            self.assertAlmostEqual(p_rt.value, 0.001, places=8)

        # P.530-19 Eq. (32) clamps: f<6, d>30, R001<3 yield positive finite attenuation distinct from v18
        models.itu530.change_version(19)
        A19_low = models.itu530.rain_attenuation(40.0, -3.0, d=50.0, f=5.0, el=0.0, p=0.01, R001=1.0)
        A19_long = models.itu530.rain_attenuation(40.0, -3.0, d=50.0, f=15.0, el=0.0, p=0.01, R001=40.0)
        models.itu530.change_version(18)
        A18_low = models.itu530.rain_attenuation(40.0, -3.0, d=50.0, f=5.0, el=0.0, p=0.01, R001=1.0)
        A18_long = models.itu530.rain_attenuation(40.0, -3.0, d=50.0, f=15.0, el=0.0, p=0.01, R001=40.0)
        self.assertGreater(A19_low.value, 0.0)
        self.assertNotAlmostEqual(A19_low.value, A18_low.value, places=4)
        self.assertNotAlmostEqual(A19_long.value, A18_long.value, places=1)

        # v17 raises NotImplementedError for refractivity_increase_75m
        models.itu530.change_version(17)
        with self.assertRaises(NotImplementedError):
            models.itu530.refractivity_increase_75m(lat, lon)

    def test_edge_cases_multipath_and_xpd(self):
        models.itu530.change_version(17)
        # Small p_t multipath_loss must not cancel to NaN
        mp_tiny = models.itu530.multipath_loss(28, 87, 3000, 4500, 0.2, 1, 0)
        self.assertTrue(np.isfinite(mp_tiny.value))
        self.assertGreaterEqual(mp_tiny.value, 0.0)

        # Zero distance multipath_loss and clear-air XPD must be 0.0 (not NaN)
        self.assertEqual(models.itu530.multipath_loss_for_A(40.4, -3.7, 100, 100, 0.0, 12, 10).value, 0.0)
        self.assertEqual(models.itu530.multipath_loss(40.4, -3.7, 100, 100, 0.0, 12, 10).value, 0.0)
        self.assertEqual(models.itu530.XPD_outage_clear_air(40.4, -3.7, 100, 100, 0.0, 12, 30, 20).value, 0.0)

        # Large p0 / large C0_I must clamp to <= 100%
        mp_huge = models.itu530.multipath_loss(25, 55, 0, 0, 300, 40, 0)
        self.assertLessEqual(mp_huge.value, 100.0)
        xpd_ca_huge = models.itu530.XPD_outage_clear_air(40.4, -3.7, 100, 100, 50, 12, 20, 60)
        self.assertLessEqual(xpd_ca_huge.value, 100.0)
        xpd_pr_huge = models.itu530.XPD_outage_precipitation(1.17, 103.51, 10, 18, 0, 70, tau=0, R001=105.5145)
        self.assertLessEqual(xpd_pr_huge.value, 100.0)

        # Zero rain (R001=0, d=0, South Pole) -> 0.0% XPD outage (not 1.6015e-6%)
        self.assertEqual(models.itu530.XPD_outage_precipitation(40.4, -3.7, 10, 20, 0, 20, R001=0.0).value, 0.0)
        self.assertEqual(models.itu530.XPD_outage_precipitation(40.4, -3.7, 0.0, 20, 0, 20).value, 0.0)
        self.assertEqual(models.itu530.XPD_outage_precipitation(-90.0, 0.0, 10, 20, 0, 20).value, 0.0)

        # Official ITU-R WP 3M P.530 Table 4 Case 2 spot check with R001
        p_xpr_t4 = models.itu530.XPD_outage_precipitation(1.17, 103.51, 10, 18, 0, 20, tau=0, U0=15, XPIF=0, R001=105.5145)
        self.assertAlmostEqual(p_xpr_t4.value, 0.0469013, places=4)

    def test_v15_formulas_and_step4_exact_p001(self):
        # P.530-15 matches P.530-16/17 on diffraction, multipath, enhancement, XPD, and N_10s,
        # and uses exact Step 4 A_0.01 directly at p = 0.01% (matching P.530-18).
        lat, lon = 40.4, -3.7
        models.itu530.change_version(16)
        k16 = models.itu530.geoclimatic_factor(lat, lon).value
        mp16 = models.itu530.multipath_loss(lat, lon, 100, 150, 30, 12, 10).value
        enh16 = models.itu530.multipath_enhancement(lat, lon, 100, 150, 30, 12, 8).value
        xpd_ca16 = models.itu530.XPD_outage_clear_air(lat, lon, 100, 150, 30, 12, 30, 20).value
        xpd_pr16 = models.itu530.XPD_outage_precipitation(lat, lon, 10, 18, 0, 20, tau=0, R001=40.0).value
        n16 = models.itu530.rain_event_count(lat, lon, 10, 18, 0, 15.0, tau=0, R001=40.0).value

        models.itu530.change_version(15)
        self.assertEqual(models.itu530.get_version(), 15)
        self.assertAlmostEqual(models.itu530.geoclimatic_factor(lat, lon).value, k16, places=12)
        self.assertAlmostEqual(models.itu530.multipath_loss(lat, lon, 100, 150, 30, 12, 10).value, mp16, places=12)
        self.assertAlmostEqual(models.itu530.multipath_enhancement(lat, lon, 100, 150, 30, 12, 8).value, enh16, places=12)
        self.assertAlmostEqual(
            models.itu530.XPD_outage_clear_air(lat, lon, 100, 150, 30, 12, 30, 20).value, xpd_ca16, places=12
        )
        self.assertAlmostEqual(
            models.itu530.XPD_outage_precipitation(lat, lon, 10, 18, 0, 20, tau=0, R001=40.0).value, xpd_pr16, places=12
        )
        self.assertAlmostEqual(
            models.itu530.rain_event_count(lat, lon, 10, 18, 0, 15.0, tau=0, R001=40.0).value, n16, places=12
        )

        # Exact Step 4 A_0.01 at p = 0.01% and closed-form round-trip across [0.001, 1.0]%
        for p_in in [0.001, 0.01, 0.1, 1.0]:
            Ap = models.itu530.rain_attenuation(1.17, 103.51, 10, 18, 0, p_in, tau=0, R001=105.5145)
            p_out = models.itu530.inverse_rain_attenuation(1.17, 103.51, 10, 18, 0, Ap, tau=0, R001=105.5145)
            self.assertAlmostEqual(p_out.value, p_in, places=8)
        A001 = models.itu530.rain_attenuation(1.17, 103.51, 10, 18, 0, 0.01, tau=0, R001=105.5145)
        self.assertAlmostEqual(A001.value, 55.6038, places=3)

        with self.assertRaises(NotImplementedError):
            models.itu530.refractivity_increase_75m(lat, lon)

    def test_v14_wp3m_validation_examples(self):
        # Verify P.530-14 against official WP 3M P.530-14 validation examples (Tables 2 & 4)
        # and exact parity with P.530-15 across all implemented methods.
        models.itu530.change_version(14)
        self.assertEqual(models.itu530.get_version(), 14)

        # Table 2: all 3 links x 4 exceedance percentages (0.001, 0.01, 0.1, 1.0%)
        table2 = [
            (-22.5, 317.0, 20.0, 13.0, 90.0, 53.7662, [51.8956, 25.8058, 9.7859, 2.8463]),
            (1.17, 103.51, 10.0, 18.0, 0.0, 105.5145, [109.8449, 55.6038, 21.0394, 5.9851]),
            (48.52, 2.2, 8.0, 30.0, 90.0, 33.7179, [55.6883, 28.9890, 10.9312, 3.0032]),
        ]
        for lat, lon, d, f, tau, r001, expected in table2:
            for p_val, exp_a in zip([0.001, 0.01, 0.1, 1.0], expected, strict=True):
                got_a = models.itu530.rain_attenuation(lat, lon, d, f, 0.0, p_val, tau=tau, R001=r001).value
                self.assertAlmostEqual(got_a, exp_a, places=3)

        # Table 4: all 3 links for precipitation XPD outage (returned in %)
        table4 = [
            (-22.5, 317.0, 20.0, 13.0, 90.0, 15.0, 15.0, 12.0, 53.7662, 4.6169e-6),
            (1.17, 103.51, 10.0, 18.0, 0.0, 20.0, 15.0, 0.0, 105.5145, 4.6901e-2),
            (48.52, 2.2, 8.0, 30.0, 90.0, 25.0, 15.0, 0.0, 33.7179, 6.9736e-3),
        ]
        for lat, lon, d, f, tau, c0_i, u0, xpif, r001, exp_pct in table4:
            got_pct = models.itu530.XPD_outage_precipitation(
                lat, lon, d, f, 0.0, c0_i, tau=tau, U0=u0, XPIF=xpif, R001=r001
            ).value
            self.assertAlmostEqual(got_pct, exp_pct, delta=exp_pct * 1e-4)

        # Exact parity with P.530-15 on multipath, rain_event_count, clear-air XPD
        k14 = models.itu530.geoclimatic_factor(40.4, -3.7).value
        mp14 = models.itu530.multipath_loss(40.4, -3.7, 100, 150, 30, 12, 10).value
        n14 = models.itu530.rain_event_count(1.17, 103.51, 10, 18, 0, 25.0, tau=0, R001=105.5145).value
        xpd14 = models.itu530.XPD_outage_clear_air(40.4, -3.7, 100, 150, 30, 12, 40, 15).value

        models.itu530.change_version(15)
        self.assertAlmostEqual(k14, models.itu530.geoclimatic_factor(40.4, -3.7).value, places=12)
        self.assertAlmostEqual(mp14, models.itu530.multipath_loss(40.4, -3.7, 100, 150, 30, 12, 10).value, places=12)
        self.assertAlmostEqual(
            n14, models.itu530.rain_event_count(1.17, 103.51, 10, 18, 0, 25.0, tau=0, R001=105.5145).value, places=12
        )
        self.assertAlmostEqual(
            xpd14, models.itu530.XPD_outage_clear_air(40.4, -3.7, 100, 150, 30, 12, 40, 15).value, places=12
        )

    def test_v13_rain_d0_latitude_split_and_event_count(self):
        # P.530-13 uses d0 = 35*exp(-0.015*min(R001, 100)), r = 1/(1 + d/d0),
        # latitude-split scaling (|lat| >= 30 deg vs < 30 deg), v14 multipath, and no N_10s.
        models.itu530.change_version(13)
        self.assertEqual(models.itu530.get_version(), 13)

        # Analytical check of d0 distance factor and R001 > 100 mm/h cap
        d, f, el, tau = 20.0, 18.0, 0.0, 0.0
        for r001 in [40.0, 100.0, 140.0]:
            gamma_r = models.itu838.rain_specific_attenuation(r001, f, el, tau).value
            d0 = 35.0 * np.exp(-0.015 * min(r001, 100.0))
            expected_a001 = gamma_r * d / (1.0 + d / d0)
            got_a001 = models.itu530.rain_attenuation(45.0, 0.0, d, f, el, 0.01, tau=tau, R001=r001).value
            self.assertAlmostEqual(got_a001, expected_a001, places=10)

        # Latitude-split time-percentage scaling (vectorized North & South, low & high lat)
        lats = np.array([10.0, -25.0, 30.0, -45.0])
        lons = np.zeros_like(lats)
        r001 = 50.0
        a001_vec = models.itu530.rain_attenuation(lats, lons, d, f, el, 0.01, tau=tau, R001=r001).value
        for p_in in [0.001, 0.01, 0.1, 1.0]:
            ap_vec = models.itu530.rain_attenuation(lats, lons, d, f, el, p_in, tau=tau, R001=r001)
            low = np.abs(lats) < 30.0
            c1 = np.where(low, 0.07, 0.12)
            c2 = np.where(low, 0.855, 0.546)
            c3 = np.where(low, 0.139, 0.043)
            exp_vec = np.where(np.isclose(p_in, 0.01), a001_vec, a001_vec * c1 * p_in ** (-(c2 + c3 * np.log10(p_in))))
            np.testing.assert_allclose(ap_vec.value, exp_vec, rtol=1e-12)
            # Closed-form inverse round-trip on both latitude branches
            p_rt = models.itu530.inverse_rain_attenuation(lats, lons, d, f, el, ap_vec, tau=tau, R001=r001)
            np.testing.assert_allclose(p_rt.value, p_in, rtol=1e-8)

        # Low-lat vs high-lat differ for p != 0.01%
        a_low = models.itu530.rain_attenuation(10.0, 0.0, d, f, el, 0.001, tau=tau, R001=r001).value
        a_high = models.itu530.rain_attenuation(45.0, 0.0, d, f, el, 0.001, tau=tau, R001=r001).value
        self.assertNotAlmostEqual(a_low, a_high, places=1)

        # Multipath matches P.530-14 identically; XPD_outage_precipitation uses v13 A_0.01
        mp13 = models.itu530.multipath_loss(40.4, -3.7, 100, 150, 30, 12, 10).value
        xpd13 = models.itu530.XPD_outage_precipitation(1.17, 103.51, 10, 18, 0, 20, tau=0, R001=105.5145).value
        self.assertGreater(xpd13, 0.0)
        models.itu530.change_version(14)
        self.assertAlmostEqual(mp13, models.itu530.multipath_loss(40.4, -3.7, 100, 150, 30, 12, 10).value, places=12)
        xpd14 = models.itu530.XPD_outage_precipitation(1.17, 103.51, 10, 18, 0, 20, tau=0, R001=105.5145).value
        self.assertNotAlmostEqual(xpd13, xpd14, places=4)

        # rain_event_count and refractivity_increase_75m raise NotImplementedError in P.530-13
        models.itu530.change_version(13)
        with self.assertRaises(NotImplementedError):
            models.itu530.rain_event_count(40.4, -3.7, 10, 18, 0, 15.0, R001=40.0)
        with self.assertRaises(NotImplementedError):
            models.itu530.refractivity_increase_75m(40.4, -3.7)

    def test_v12_multipath_and_geoclimatic_eqs4_7(self):
        # P.530-12 (and P.530-9..11) uses K = 10^(-3.9 - 0.003*dN1) * max(s_a, 1)^(-0.42)
        # and pw = K * d^3.2 * (1 + |e_p|)^(-0.97) * 10^(0.032*f - 0.00085*h_L - A/10).
        lat, lon = 40.4, -3.7
        h_e, h_r, d, f, A = 100.0, 160.0, 30.0, 12.0, 25.0

        models.itu530.change_version(12)
        self.assertEqual(models.itu530.get_version(), 12)

        sa = float(np.maximum(models.itu530._ITU530_17_.s_a(np.array([[lat]]), np.array([[lon % 360.0]])), 1.0).item())
        dn1 = models.itu453.DN65(lat, lon, 1).value
        exp_k = 10.0 ** (-3.9 - 0.003 * dn1) * sa ** (-0.42)
        got_k = models.itu530.geoclimatic_factor(lat, lon).value
        self.assertAlmostEqual(got_k, exp_k, places=12)

        e_p = abs(h_r - h_e) / d
        h_l = min(h_e, h_r)
        exp_pw = exp_k * d**3.2 * (1.0 + e_p) ** (-0.97) * 10.0 ** (0.032 * f - 0.00085 * h_l - A / 10.0)
        got_pw = models.itu530.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A).value
        self.assertAlmostEqual(got_pw, exp_pw, places=12)
        self.assertEqual(models.itu530.multipath_loss_for_A(lat, lon, h_e, h_r, 0.0, f, A).value, 0.0)

        # Shallow fading, enhancement, and clear-air XPD dispatch through v12 multipath_loss_for_A
        mp_all = models.itu530.multipath_loss(lat, lon, h_e, h_r, d, f, 5.0).value
        enh = models.itu530.multipath_enhancement(lat, lon, h_e, h_r, d, f, 8.0).value
        xpd_ca = models.itu530.XPD_outage_clear_air(lat, lon, h_e, h_r, d, f, 30.0, 20.0).value
        self.assertTrue(0.0 < mp_all < 100.0)
        self.assertTrue(0.0 < enh < 100.0)
        self.assertTrue(0.0 < xpd_ca < 100.0)

        # Rain matches P.530-13 identically, while geoclimatic factor differs from P.530-13
        rain12 = models.itu530.rain_attenuation(lat, lon, 15.0, 18.0, 0.0, 0.05, R001=40.0).value
        models.itu530.change_version(13)
        self.assertNotAlmostEqual(got_k, models.itu530.geoclimatic_factor(lat, lon).value, places=6)
        self.assertAlmostEqual(
            rain12, models.itu530.rain_attenuation(lat, lon, 15.0, 18.0, 0.0, 0.05, R001=40.0).value, places=12
        )

        models.itu530.change_version(12)
        with self.assertRaises(NotImplementedError):
            models.itu530.rain_event_count(lat, lon, 15.0, 18.0, 0.0, 15.0, R001=40.0)

        # P.530-9, P.530-10, and P.530-11 match P.530-12 identically across all implemented methods
        for ver in [9, 10, 11]:
            models.itu530.change_version(ver)
            self.assertEqual(models.itu530.get_version(), ver)
            self.assertAlmostEqual(models.itu530.geoclimatic_factor(lat, lon).value, got_k, places=12)
            self.assertAlmostEqual(models.itu530.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A).value, got_pw, places=12)
            self.assertAlmostEqual(models.itu530.multipath_loss(lat, lon, h_e, h_r, d, f, 5.0).value, mp_all, places=12)
            self.assertAlmostEqual(
                models.itu530.rain_attenuation(lat, lon, 15.0, 18.0, 0.0, 0.05, R001=40.0).value, rain12, places=12
            )
            with self.assertRaises(NotImplementedError):
                models.itu530.rain_event_count(lat, lon, 15.0, 18.0, 0.0, 15.0, R001=40.0)
            with self.assertRaises(NotImplementedError):
                models.itu530.refractivity_increase_75m(lat, lon)

    def test_v8_analytical_and_pl_blocked_methods(self):
        # P.530-8 matches P.530-9 on diffraction, rain (d0 + latitude split), and precipitation XPD,
        # while raising NotImplementedError for p_L-dependent multipath/clear-air XPD and N_10s.
        models.itu530.change_version(9)
        f1_9 = models.itu530.fresnel_ellipse_radius(10, 10, 18).value
        ad_9 = models.itu530.diffraction_loss(10, 10, -5, 18).value
        r_hi_9 = models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        r_lo_9 = models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        xpd_pr_9 = models.itu530.XPD_outage_precipitation(45.0, 0.0, 15.0, 18.0, 0.0, 20.0, tau=0, R001=50.0).value

        models.itu530.change_version(8)
        self.assertEqual(models.itu530.get_version(), 8)
        self.assertAlmostEqual(models.itu530.fresnel_ellipse_radius(10, 10, 18).value, f1_9, places=12)
        self.assertAlmostEqual(models.itu530.diffraction_loss(10, 10, -5, 18).value, ad_9, places=12)
        self.assertAlmostEqual(
            models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value, r_hi_9, places=12
        )
        self.assertAlmostEqual(
            models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value, r_lo_9, places=12
        )
        self.assertNotAlmostEqual(r_hi_9, r_lo_9, places=1)
        p_rt = models.itu530.inverse_rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, r_lo_9, tau=0, R001=50.0).value
        self.assertAlmostEqual(p_rt, 0.001, places=8)
        self.assertAlmostEqual(
            models.itu530.XPD_outage_precipitation(45.0, 0.0, 15.0, 18.0, 0.0, 20.0, tau=0, R001=50.0).value,
            xpd_pr_9,
            places=12,
        )

        # Blocked / unavailable methods raise NotImplementedError
        with self.assertRaises(NotImplementedError):
            models.itu530.geoclimatic_factor(45.0, 0.0)
        with self.assertRaises(NotImplementedError):
            models.itu530.multipath_loss_for_A(45.0, 0.0, 100, 150, 30, 12, 20)
        with self.assertRaises(NotImplementedError):
            models.itu530.multipath_loss(45.0, 0.0, 100, 150, 30, 12, 10)
        with self.assertRaises(NotImplementedError):
            models.itu530.multipath_enhancement(45.0, 0.0, 100, 150, 30, 12, 8)
        with self.assertRaises(NotImplementedError):
            models.itu530.XPD_outage_clear_air(45.0, 0.0, 100, 150, 30, 12, 30, 20)
        with self.assertRaises(NotImplementedError):
            models.itu530.rain_event_count(45.0, 0.0, 15.0, 18.0, 0.0, 15.0, R001=50.0)
        with self.assertRaises(NotImplementedError):
            models.itu530.refractivity_increase_75m(45.0, 0.0)

    def test_v7_single_latitude_rain_and_xpd_precip(self):
        # P.530-7 uses the single all-latitude rain scaling law 0.12 * p^(-(0.546 + 0.043*log10(p)))
        # (no |lat| < 30 deg tropical branch), supports XPD_outage_precipitation, and blocks p_L methods.
        models.itu530.change_version(8)
        r_hi_8 = models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        r_lo_8 = models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        xpd_pr_8 = models.itu530.XPD_outage_precipitation(10.0, 0.0, 15.0, 18.0, 0.0, 20.0, tau=0, R001=50.0).value

        models.itu530.change_version(7)
        self.assertEqual(models.itu530.get_version(), 7)
        r_hi_7 = models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        r_lo_7 = models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        self.assertAlmostEqual(r_hi_7, r_hi_8, places=12)
        self.assertAlmostEqual(r_lo_7, r_hi_7, places=12)
        self.assertNotAlmostEqual(r_lo_7, r_lo_8, places=1)

        # Round-trip inversion across [0.001, 1.0]% for low and high latitudes
        lats = np.array([10.0, 45.0])
        lons = np.zeros_like(lats)
        for p_in in [0.001, 0.01, 0.1, 1.0]:
            ap = models.itu530.rain_attenuation(lats, lons, 20.0, 18.0, 0.0, p_in, tau=0, R001=50.0)
            self.assertAlmostEqual(ap.value[0], ap.value[1], places=12)
            p_rt = models.itu530.inverse_rain_attenuation(lats, lons, 20.0, 18.0, 0.0, ap, tau=0, R001=50.0)
            np.testing.assert_allclose(p_rt.value, p_in, rtol=1e-8)

        # Precipitation XPD matches P.530-8; multipath/clear-air XPD and N_10s raise NotImplementedError
        self.assertAlmostEqual(
            models.itu530.XPD_outage_precipitation(10.0, 0.0, 15.0, 18.0, 0.0, 20.0, tau=0, R001=50.0).value,
            xpd_pr_8,
            places=12,
        )
        with self.assertRaises(NotImplementedError):
            models.itu530.geoclimatic_factor(10.0, 0.0)
        with self.assertRaises(NotImplementedError):
            models.itu530.XPD_outage_clear_air(10.0, 0.0, 100, 150, 30, 12, 30, 20)
        with self.assertRaises(NotImplementedError):
            models.itu530.rain_event_count(10.0, 0.0, 15.0, 18.0, 0.0, 15.0, R001=50.0)

    def test_v5_v6_analytical_rain_diffraction_and_no_xpd_outage(self):
        # P.530-6 (and P.530-5) matches P.530-7 on diffraction, rain, and inverse rain,
        # while raising NotImplementedError on both XPD outage methods, multipath, and N_10s.
        models.itu530.change_version(7)
        f1_7 = models.itu530.fresnel_ellipse_radius(10, 10, 18).value
        ad_7 = models.itu530.diffraction_loss(10, 10, -5, 18).value
        r_lo_7 = models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        r_hi_7 = models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.1, tau=0, R001=50.0).value

        for ver in [5, 6]:
            models.itu530.change_version(ver)
            self.assertEqual(models.itu530.get_version(), ver)
            self.assertAlmostEqual(models.itu530.fresnel_ellipse_radius(10, 10, 18).value, f1_7, places=12)
            self.assertAlmostEqual(models.itu530.diffraction_loss(10, 10, -5, 18).value, ad_7, places=12)
            self.assertAlmostEqual(
                models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value, r_lo_7, places=12
            )
            self.assertAlmostEqual(
                models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.1, tau=0, R001=50.0).value, r_hi_7, places=12
            )
            p_rt = models.itu530.inverse_rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, r_hi_7, tau=0, R001=50.0).value
            self.assertAlmostEqual(p_rt, 0.1, places=8)
            with self.assertRaises(NotImplementedError):
                models.itu530.XPD_outage_precipitation(10.0, 0.0, 15.0, 18.0, 0.0, 20.0, tau=0, R001=50.0)
            with self.assertRaises(NotImplementedError):
                models.itu530.XPD_outage_clear_air(10.0, 0.0, 100, 150, 30, 12, 30, 20)
            with self.assertRaises(NotImplementedError):
                models.itu530.geoclimatic_factor(10.0, 0.0)
            with self.assertRaises(NotImplementedError):
                models.itu530.multipath_loss(10.0, 0.0, 100, 150, 30, 12, 10)
            with self.assertRaises(NotImplementedError):
                models.itu530.rain_event_count(10.0, 0.0, 15.0, 18.0, 0.0, 15.0, R001=50.0)


@pytest.mark.parametrize("version", [18, 19])
def test_multipath_loss_for_a_and_multipath_loss_no_overflow_or_nan(version: int) -> None:
    itu530.change_version(version)
    p0 = itu530.multipath_loss_for_A(20.99, 51.86, 114.9, 371.5, 140.0, 33.5, 31.4, h_t=305.1)
    assert np.isfinite(p0.value) and p0.value >= 0.0

    pw = itu530.multipath_loss(20.99, 51.86, 114.9, 371.5, 140.0, 33.5, 31.4, h_t=305.1)
    assert np.isfinite(pw.value) and 0.0 <= pw.value <= 100.0


@pytest.mark.parametrize("version", [16, 17])
def test_v16_v17_rain_attenuation_exact_a001_branch(version: int) -> None:
    itu530.change_version(version)
    a001 = itu530._ITU530_17_._rain_attenuation_001(10.0, 0.0, 20.0, 40.0, 0.0, R001=50.0)
    ap = itu530.rain_attenuation(10.0, 0.0, 20.0, 40.0, 0.0, 0.01, R001=50.0)
    np.testing.assert_allclose(ap.value, a001, rtol=1e-12)
    p_inv = itu530.inverse_rain_attenuation(10.0, 0.0, 20.0, 40.0, 0.0, a001, R001=50.0)
    np.testing.assert_allclose(p_inv.value, 0.01, atol=1e-12)


@pytest.mark.parametrize("version", list(range(5, 20)))
def test_rain_attenuation_p_zero_not_zero_db(version: int) -> None:
    itu530.change_version(version)
    val = itu530.rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 0.0, R001=40.0)
    assert np.isposinf(val.value)
    val_dry = itu530.rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 0.0, R001=0.0)
    assert val_dry.value == 0.0
