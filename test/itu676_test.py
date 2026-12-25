import warnings

import numpy as np
import pytest

import itur
from itur import models
from itur.models import itu676

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation676(HermeticTestCase):
    MODEL_VERSIONS = {
        "itu453": 13,
        "itu676": 13,
        "itu835": 6,
        "itu836": 6,
        "itu1510": 1,
        "itu1511": 3,
    }

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]

    @staticmethod
    def test_all_functions_676():

        r = 5 * itur.u.km
        f = 29 * itur.u.GHz
        el = 71
        el_low = 4
        rho = 7.5
        P = 1013 * itur.u.hPa
        T = 15 * itur.u.deg_C
        V_t = 20 * itur.u.kg / itur.u.m**2
        h = 0.05 * itur.u.km
        h1 = 0.05 * itur.u.km
        h2 = 0.15 * itur.u.km
        lat = 51
        lon = -53
        p = 0.51

        models.itu676.gaseous_attenuation_terrestrial_path(r, f, el, rho, P, T, "approx")
        models.itu676.gaseous_attenuation_terrestrial_path(r, f, el, rho, P, T, "exact")
        models.itu676.gaseous_attenuation_terrestrial_path(r, [f, f], [el, el], [rho, rho], [P, P], [T, T], "approx")
        models.itu676.gaseous_attenuation_terrestrial_path(r, [f, f], [el, el], [rho, rho], [P, P], [T, T], "exact")

        models.itu676.gaseous_attenuation_inclined_path(f, el, rho, P, T, h1=h1, h2=h2, mode="approx")
        models.itu676.gaseous_attenuation_inclined_path(f, el, rho, P, T, h1=h1, h2=h2, mode="exact")
        models.itu676.gaseous_attenuation_inclined_path(
            [f, f], [el, el], [rho, rho], [P, P], [T, T], h1=h1, h2=h2, mode="approx"
        )
        models.itu676.gaseous_attenuation_inclined_path(
            [f, f], [el, el], [rho, rho], [P, P], [T, T], h1=h1, h2=h2, mode="exact"
        )
        models.itu676.gaseous_attenuation_inclined_path(f, el, rho, P, T, h1=h1, h2=h2, mode="approx")
        models.itu676.gaseous_attenuation_inclined_path(f, el, rho, P, T, h1=h1, h2=h2, mode="exact")

        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            models.itu676.gaseous_attenuation_inclined_path(f, el_low, rho, P, T, h1=h1, h2=h2, mode="approx")
            models.itu676.gaseous_attenuation_inclined_path(f, el_low, rho, P, T, h1=h1, h2=h2, mode="exact")
            models.itu676.gaseous_attenuation_inclined_path(
                [f, f], [el_low, el_low], [rho, rho], [P, P], [T, T], h1=h1, h2=h2, mode="approx"
            )
            models.itu676.gaseous_attenuation_inclined_path(
                [f, f], [el_low, el_low], [rho, rho], [P, P], [T, T], h1=h1, h2=h2, mode="exact"
            )
            models.itu676.gaseous_attenuation_inclined_path(f, el_low, rho, P, T, h1=h1, h2=h2, mode="approx")
            models.itu676.gaseous_attenuation_inclined_path(f, el_low, rho, P, T, h1=h1, h2=h2, mode="exact")
        if models.itu676.get_version() >= 5:
            assert len(w) > 0

        models.itu676.gaseous_attenuation_slant_path(f, el, rho, P, T, V_t=None, h=None, mode="approx")
        models.itu676.gaseous_attenuation_slant_path(f, el, rho, P, T, V_t=None, h=None, mode="exact")
        models.itu676.gaseous_attenuation_slant_path(
            [f, f], [el, el], [rho, rho], [P, P], [T, T], V_t=None, h=None, mode="approx"
        )
        models.itu676.gaseous_attenuation_slant_path(
            [f, f], [el, el], [rho, rho], [P, P], [T, T], V_t=None, h=None, mode="exact"
        )
        models.itu676.gaseous_attenuation_slant_path(f, el, rho, P, T, V_t=V_t, h=h, mode="exact")
        models.itu676.gaseous_attenuation_slant_path(
            [f, f], [el, el], [rho, rho], [P, P], [T, T], V_t=[V_t, V_t], h=[h, h], mode="exact"
        )

        if models.itu676.get_version() >= 3:
            models.itu676.gaseous_attenuation_slant_path(f, el, rho, P, T, V_t=V_t, h=h, mode="approx")
            models.itu676.gaseous_attenuation_slant_path(
                [f, f], [el, el], [rho, rho], [P, P], [T, T], V_t=[V_t, V_t], h=[h, h], mode="approx"
            )

            models.itu676.zenit_water_vapour_attenuation(lat, lon, p, f, V_t=None, h=None)
            models.itu676.zenit_water_vapour_attenuation([lat, lat], [lon, lon], [p, p], [f, f], V_t=None, h=None)
            models.itu676.zenit_water_vapour_attenuation(lat, lon, p, f, V_t=V_t, h=h)
            models.itu676.zenit_water_vapour_attenuation([lat, lat], [lon, lon], [p, p], [f, f], V_t=[V_t, V_t], h=[h, h])

        models.itu676.gammaw_approx(f, P, rho, T)
        models.itu676.gammaw_approx([f, f], [P, P], [rho, rho], [T, T])

        models.itu676.gamma0_approx(f, P, rho, T)
        models.itu676.gamma0_approx([f, f], [P, P], [rho, rho], [T, T])

        if models.itu676.get_version() == 11:
            models.itu676.gamma0_exact(f, P, rho, T)
            models.itu676.gamma0_exact([f, f], [P, P], [rho, rho], [T, T])

            models.itu676.gammaw_exact(f, P, rho, T)
            models.itu676.gammaw_exact([f, f], [P, P], [rho, rho], [T, T])

    def test_676(self):

        for version in self.versions:
            models.itu676.change_version(version)
            self.test_all_functions_676()
            self.assertEqual(models.itu676.get_version(), version)

    def test_gamma_approx_delegation_and_v9_tables(self):
        # v12 and v13 gamma0_approx / gammaw_approx must return their own component
        for ver in (12, 13):
            models.itu676.change_version(ver)
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                g0_ap = models.itu676.gamma0_approx(183.31, 1003.28, 7.5, 288.15)
                gw_ap = models.itu676.gammaw_approx(60.0, 1003.28, 7.5, 288.15)
            g0_ex = models.itu676.gamma0_exact(183.31, 1003.28, 7.5, 288.15)
            gw_ex = models.itu676.gammaw_exact(60.0, 1003.28, 7.5, 288.15)
            self.assertAlmostEqual(g0_ap.value, g0_ex.value, places=12)
            self.assertAlmostEqual(gw_ap.value, gw_ex.value, places=12)
            self.assertLess(g0_ap.value, 0.1)
            self.assertLess(gw_ap.value, 1.0)

        # v9 path methods must use v9 spectroscopic tables (not v10)
        models.itu676.change_version(9)
        g_v9 = models.itu676.gamma_exact(60.0, 1003.28, 7.5, 288.15).value
        a_v9 = models.itu676.gaseous_attenuation_terrestrial_path(1.0, 60.0, 0.0, 7.5, 1003.28, 288.15, mode="exact").value
        self.assertAlmostEqual(a_v9, g_v9, places=10)

    def test_slant_exact_p_dry_and_vt_without_h(self):
        models.itu676.change_version(13)
        # Official ITU-R P.676-13 Annex 1 ValEx: f=28 GHz, el=30 deg, rho=7.5 -> 0.470811734728705 dB
        a_ex = models.itu676.gaseous_attenuation_slant_path(28.0, 30.0, 7.5, 1013.25, 288.15, mode="exact")
        self.assertAlmostEqual(a_ex.value, 0.470811734728705, places=10)

        # v13 slant_path approx must honor V_t even when h=None
        a_no_vt = models.itu676.gaseous_attenuation_slant_path(
            22.235, 30.0, 7.5, 1003.28, 288.15, V_t=None, h=None, mode="approx"
        )
        a_with_vt = models.itu676.gaseous_attenuation_slant_path(
            22.235, 30.0, 7.5, 1003.28, 288.15, V_t=40.0, h=None, mode="approx"
        )
        a_with_vt_h = models.itu676.gaseous_attenuation_slant_path(
            22.235, 30.0, 7.5, 1003.28, 288.15, V_t=40.0, h=0.0, mode="approx"
        )
        self.assertAlmostEqual(a_with_vt.value, a_with_vt_h.value, places=12)
        self.assertGreater(a_with_vt.value, a_no_vt.value * 1.5)

    def test_inclined_path_exact_symmetry_zenith_and_warnings(self):
        models.itu676.change_version(13)
        # mode='exact' must include water vapour attenuation (not gammaw=0)
        a_ex = models.itu676.gaseous_attenuation_inclined_path(22.235, 30.0, 7.5, 1003.28, 288.15, 0.5, 2.0, mode="exact")
        self.assertGreater(a_ex.value, 0.3)

        # h1 > h2 must be positive and symmetric with h1 < h2 (including low el)
        a_up = models.itu676.gaseous_attenuation_inclined_path(22.235, 30.0, 7.5, 1003.28, 288.15, 0.5, 2.0, mode="approx")
        a_dn = models.itu676.gaseous_attenuation_inclined_path(22.235, 30.0, 7.5, 1003.28, 288.15, 2.0, 0.5, mode="approx")
        self.assertAlmostEqual(a_up.value, a_dn.value, places=12)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            a_low_dn = models.itu676.gaseous_attenuation_inclined_path(
                22.235, 1.0, 7.5, 1003.28, 288.15, 2.0, 0.5, mode="approx"
            )
        self.assertTrue(np.isfinite(a_low_dn.value))
        self.assertGreater(a_low_dn.value, 0.0)

        # el == 90 deg and terrestrial el == 0 deg must emit no elevation warnings
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            a_zen = models.itu676.gaseous_attenuation_inclined_path(
                22.235, 90.0, 7.5, 1003.28, 288.15, 0.5, 2.0, mode="approx"
            )
            a_ter = models.itu676.gaseous_attenuation_terrestrial_path(1.0, 22.235, 0.0, 7.5, 1003.28, 288.15)
            el_warns = [x for x in w if "elevation" in str(x.message)]
            self.assertEqual(len(el_warns), 0)
        self.assertGreater(a_zen.value, 0.0)
        self.assertGreater(a_ter.value, 0.0)

        # V_t == 0 -> 0.0 dB (not NaN) across all versions
        for ver in (9, 10, 11, 12, 13):
            models.itu676.change_version(ver)
            aw0 = models.itu676.zenit_water_vapour_attenuation(40.0, -3.0, 50.0, 22.235, V_t=0.0, h=0.0)
            self.assertEqual(aw0.value, 0.0)

    def test_slant_exact_station_altitude_h(self):
        # Exact slant-path integration must honor station altitude h > 0
        # (monotonically decreasing with h, 0 dB above 100 km, unchanged at h=0)
        for ver in (10, 11, 12, 13):
            models.itu676.change_version(ver)
            a_none = models.itu676.gaseous_attenuation_slant_path(
                22.235, 30.0, 7.5, 1003.28, 288.15, h=None, mode="exact"
            ).value
            a_0 = models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1003.28, 288.15, h=0.0, mode="exact").value
            a_2 = models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1003.28, 288.15, h=2.0, mode="exact").value
            a_5 = models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1003.28, 288.15, h=5.0, mode="exact").value
            a_105 = models.itu676.gaseous_attenuation_slant_path(
                22.235, 30.0, 7.5, 1003.28, 288.15, h=105.0, mode="exact"
            ).value
            self.assertAlmostEqual(a_none, a_0, places=12)
            self.assertGreater(a_0, a_2)
            self.assertGreater(a_2, a_5)
            self.assertGreater(a_5, 0.0)
            self.assertEqual(a_105, 0.0)

    def test_v8_debye_and_118ghz_cutoff(self):
        # P.676-8 Eq. (9) uses dry pressure p only (vs p+e in P.676-9):
        # identical when rho=0, slightly smaller at 1-10 GHz when rho>0
        models.itu676.change_version(9)
        g0_v9_dry = models.itu676.gamma0_exact(10.0, 1013.0, 0.0, 288.15).value
        g0_v9_wet = models.itu676.gamma0_exact(10.0, 1003.0, 7.5, 288.15).value
        g0_v9_150 = models.itu676.gamma0_exact(150.0, 1003.0, 7.5, 288.15).value
        gw_v9_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value

        models.itu676.change_version(8)
        g0_v8_dry = models.itu676.gamma0_exact(10.0, 1013.0, 0.0, 288.15).value
        g0_v8_wet = models.itu676.gamma0_exact(10.0, 1003.0, 7.5, 288.15).value
        g0_v8_150 = models.itu676.gamma0_exact(150.0, 1003.0, 7.5, 288.15).value
        gw_v8_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value

        self.assertAlmostEqual(g0_v8_dry, g0_v9_dry, places=12)
        self.assertLess(g0_v8_wet, g0_v9_wet)
        self.assertAlmostEqual((g0_v8_wet - g0_v9_wet) / g0_v9_wet, -0.00856, places=4)
        # Water vapour exact is identical to v9
        self.assertAlmostEqual(gw_v8_22, gw_v9_22, places=12)
        # Above 118.75 GHz, omitting 60 GHz complex avoids negative Rosenkranz wings
        self.assertGreater(g0_v8_150, g0_v9_150 * 1.5)
        # Eq. (25c) uses 2.12*rp at 118.75 GHz
        h0_v8, hw_v8 = models.itu676.slant_inclined_path_equivalent_height(118.75, 1013.0).value
        self.assertGreater(h0_v8, 25.0)
        self.assertGreater(hw_v8, 1.6)

    def test_v7_all_oxygen_lines(self):
        # P.676-7 uses dry pressure p in Debye width (same as v8 for f <= 118.75 GHz),
        # but sums all 44 oxygen lines at all frequencies (no >118.75 GHz cutoff)
        models.itu676.change_version(8)
        g0_v8_60 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        g0_v8_150 = models.itu676.gamma0_exact(150.0, 1003.0, 7.5, 288.15).value

        models.itu676.change_version(7)
        g0_v7_60 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        g0_v7_150 = models.itu676.gamma0_exact(150.0, 1003.0, 7.5, 288.15).value

        self.assertAlmostEqual(g0_v7_60, g0_v8_60, places=12)
        self.assertLess(g0_v7_150, g0_v8_150)
        self.assertAlmostEqual(g0_v7_150, 0.009504440, places=5)

    def test_v6_water_vapour_841ghz_line(self):
        # P.676-6 differs from P.676-7 only in Table 2 row 26 (841.053937 vs 841.053973 GHz)
        models.itu676.change_version(7)
        g0_v7 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        gw_v7_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        gw_v7_841 = models.itu676.gammaw_exact(841.053937, 1.0, 0.01, 220.0).value

        models.itu676.change_version(6)
        g0_v6 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        gw_v6_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        gw_v6_841 = models.itu676.gammaw_exact(841.053937, 1.0, 0.01, 220.0).value

        self.assertAlmostEqual(g0_v6, g0_v7, places=12)
        self.assertAlmostEqual(gw_v6_22, gw_v7_22, places=12)
        # At low pressure right on the P.676-6 line centre, v6 peaks slightly higher than v7
        self.assertGreater(gw_v6_841, gw_v7_841)

    def test_v5_exact_and_approx(self):
        models.itu676.change_version(5)
        # Annex 1 exact vs Annex 2 approx agree within ~15% in window regions
        for f in (10.0, 30.0, 90.0, 150.0, 220.0):
            g0_ex = models.itu676.gamma0_exact(f, 1003.0, 7.5, 288.15).value
            g0_ap = models.itu676.gamma0_approx(f, 1013.0, 7.5, 288.15).value
            gw_ex = models.itu676.gammaw_exact(f, 1003.0, 7.5, 288.15).value
            gw_ap = models.itu676.gammaw_approx(f, 1013.0, 7.5, 288.15).value
            self.assertAlmostEqual(g0_ap, g0_ex, delta=max(0.15 * g0_ex, 0.005))
            self.assertAlmostEqual(gw_ap, gw_ex, delta=max(0.15 * gw_ex, 0.005))

        # 54-66 GHz oxygen band (both N=0 and N=-15 branches) is positive and peaks near 60 GHz
        g0_56 = models.itu676.gamma0_approx(56.0, 1013.0, 7.5, 288.0).value
        g0_60 = models.itu676.gamma0_approx(60.0, 1013.0, 7.5, 288.0).value
        g0_64 = models.itu676.gamma0_approx(64.0, 1013.0, 7.5, 288.0).value
        self.assertGreater(g0_60, g0_56)
        self.assertGreater(g0_60, g0_64)
        self.assertAlmostEqual(g0_60, 15.42, places=10)

        # Equivalent heights Eqs. (25)-(26): 10 km in 56.7-63.3 GHz, independent of pressure
        h0_60, hw_60 = models.itu676.slant_inclined_path_equivalent_height(60.0, 1013.0).value
        self.assertEqual(h0_60, 10.0)
        self.assertAlmostEqual(
            hw_60,
            1.65
            * (1 + 1.61 / ((60 - 22.23) ** 2 + 2.91) + 3.33 / ((60 - 183.3) ** 2 + 4.58) + 1.90 / ((60 - 325.1) ** 2 + 3.34)),
            places=10,
        )

        # Inclined path enforces 2 km altitude limit in P.676-5
        with self.assertRaises(ValueError):
            models.itu676.gaseous_attenuation_inclined_path(22.235, 30.0, 7.5, 1013.0, 288.15, 0.5, 3.0)

        # Annex 2 §2.3 Eq. (37): Aw = V_t * gamma_w(rho) / rho
        gw_22 = models.itu676.gammaw_approx(22.235, 1013.0, 7.5, 288.15).value
        aw_22 = models.itu676.zenit_water_vapour_attenuation(
            40.0, -3.0, 50.0, 22.235, V_t=20.0, h=0.0, P=1013.0, rho=7.5, T=288.15
        ).value
        self.assertAlmostEqual(aw_22, 20.0 * gw_22 / 7.5, places=10)
        self.assertEqual(models.itu676.zenit_water_vapour_attenuation(40.0, -3.0, 50.0, 22.235, V_t=0.0, h=0.0).value, 0.0)

    def test_v4_low_elevation_and_eq22o(self):
        # Eq. (22o) literal print rt**(-0.8491) matches v5 at T=288 K (rt=1) and differs at T=258 K
        models.itu676.change_version(5)
        g0_v5_288 = models.itu676.gamma0_approx(45.0, 1013.0, 7.5, 288.0).value
        g0_v5_258 = models.itu676.gamma0_approx(45.0, 1013.0, 7.5, 258.0).value
        with warnings.catch_warnings(record=True) as w_v5:
            warnings.simplefilter("always")
            a_v5_el3 = models.itu676.gaseous_attenuation_slant_path(22.235, 3.0, 7.5, 1013.0, 288.0, mode="approx").value
        self.assertGreater(len(w_v5), 0)

        models.itu676.change_version(4)
        g0_v4_288 = models.itu676.gamma0_approx(45.0, 1013.0, 7.5, 288.0).value
        g0_v4_258 = models.itu676.gamma0_approx(45.0, 1013.0, 7.5, 258.0).value
        self.assertAlmostEqual(g0_v4_288, g0_v5_288, places=12)
        self.assertGreater(g0_v4_258, g0_v5_258 * 1.10)

        # Eq. (32) low-elevation slant path (0 <= el < 10 deg) is finite, positive, and smaller than flat cosecant
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            a_v4_el3 = models.itu676.gaseous_attenuation_slant_path(22.235, 3.0, 7.5, 1013.0, 288.0, mode="approx").value
            a_v4_el0 = models.itu676.gaseous_attenuation_slant_path(22.235, 0.0, 7.5, 1013.0, 288.0, mode="approx").value
        self.assertEqual(len(w), 0)
        self.assertGreater(a_v4_el3, 0.0)
        self.assertLess(a_v4_el3, a_v5_el3)
        self.assertTrue(np.isfinite(a_v4_el0))
        self.assertGreater(a_v4_el0, a_v4_el3)

        # Negative elevation emits RuntimeWarning
        with warnings.catch_warnings(record=True) as w_neg:
            warnings.simplefilter("always")
            models.itu676.gaseous_attenuation_slant_path(22.235, -1.0, 7.5, 1013.0, 288.0, mode="approx")
        self.assertGreater(len(w_neg), 0)

    def test_v3_approx_and_50_70ghz_gap(self):
        models.itu676.change_version(3)
        # Annex 2 approx agrees with Annex 1 exact in window regions
        for f in (10.0, 30.0, 90.0, 150.0, 220.0):
            g0_ex = models.itu676.gamma0_exact(f, 1003.0, 7.5, 288.15).value
            g0_ap = models.itu676.gamma0_approx(f, 1013.0, 7.5, 288.15).value
            gw_ex = models.itu676.gammaw_exact(f, 1003.0, 7.5, 288.15).value
            gw_ap = models.itu676.gammaw_approx(f, 1013.0, 7.5, 288.15).value
            self.assertAlmostEqual(g0_ap, g0_ex, delta=max(0.20 * g0_ex, 0.01))
            self.assertAlmostEqual(gw_ap, gw_ex, delta=max(0.20 * gw_ex, 0.01))

        # Eq. (22c) quadratic bridge across 57-63 GHz
        g0_60 = models.itu676.gamma0_approx(60.0, 1013.0, 7.5, 288.0).value
        self.assertAlmostEqual(g0_60, 1.66 * 9.0, places=10)

        # Equivalent heights Eqs. (25)-(27): 6 km for f<50, Eq. 26 for f>70, NaN+warning in [50, 70]
        h0_30, hw_30 = models.itu676.slant_inclined_path_equivalent_height(30.0, 1013.0).value
        self.assertEqual(h0_30, 6.0)
        self.assertGreater(hw_30, 1.6)
        h0_118, _ = models.itu676.slant_inclined_path_equivalent_height(118.7, 1013.0).value
        self.assertAlmostEqual(h0_118, 46.0, places=10)

        with warnings.catch_warnings(record=True) as w_gap:
            warnings.simplefilter("always")
            h0_60, hw_60 = models.itu676.slant_inclined_path_equivalent_height(60.0, 1013.0).value
        self.assertGreater(len(w_gap), 0)
        self.assertTrue(np.isnan(h0_60))
        self.assertTrue(np.isfinite(hw_60))

    def test_v2_gibbins_inclined_and_1km_exact(self):
        models.itu676.change_version(2)
        # Gibbins (1986) approx agrees with Annex 1 exact in window regions
        for f in (10.0, 30.0, 90.0, 150.0, 220.0):
            g0_ex = models.itu676.gamma0_exact(f, 1003.0, 7.5, 288.15).value
            g0_ap = models.itu676.gamma0_approx(f, 1013.0, 7.5, 288.15).value
            gw_ex = models.itu676.gammaw_exact(f, 1003.0, 7.5, 288.15).value
            gw_ap = models.itu676.gammaw_approx(f, 1013.0, 7.5, 288.15).value
            self.assertAlmostEqual(g0_ap, g0_ex, delta=max(0.25 * g0_ex, 0.01))
            self.assertAlmostEqual(gw_ap, gw_ex, delta=max(0.25 * gw_ex, 0.01))

        # Temperature corrections: -1%/degC (dry air), -0.6%/degC (water vapour) from 15 degC
        g0_15 = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 288.15).value
        g0_25 = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 298.15).value
        self.assertAlmostEqual(g0_25 / g0_15, 0.90, places=10)
        gw_15 = models.itu676.gammaw_approx(30.0, 1013.0, 7.5, 288.15).value
        gw_25 = models.itu676.gammaw_approx(30.0, 1013.0, 7.5, 298.15).value
        self.assertAlmostEqual(gw_25 / gw_15, 0.94, places=10)

        # 57-63 GHz gap returns NaN + RuntimeWarning for both gamma0_approx and h0
        with warnings.catch_warnings(record=True) as w_gap:
            warnings.simplefilter("always")
            g0_60 = models.itu676.gamma0_approx(60.0, 1013.0, 7.5, 288.15).value
            h0_60, _ = models.itu676.slant_inclined_path_equivalent_height(60.0, 1013.0).value
        self.assertGreaterEqual(len(w_gap), 2)
        self.assertTrue(np.isnan(g0_60))
        self.assertTrue(np.isnan(h0_60))

        # 1 km exact slant path: both >=10 deg (Eq. 23) and <10 deg (Eqs. 24-25) are finite & monotonic in h
        a_30 = models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1003.0, 288.15, h=0.0, mode="exact").value
        a_30_h2 = models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1003.0, 288.15, h=2.0, mode="exact").value
        a_3 = models.itu676.gaseous_attenuation_slant_path(22.235, 3.0, 7.5, 1003.0, 288.15, h=0.0, mode="exact").value
        self.assertGreater(a_30, a_30_h2)
        self.assertGreater(a_3, a_30)

        # Inclined path low elevation (Eqs. 12-13b) is positive & symmetric in h1/h2
        a_inc_up = models.itu676.gaseous_attenuation_inclined_path(
            22.235, 3.0, 7.5, 1013.0, 288.15, 0.5, 2.0, mode="approx"
        ).value
        a_inc_dn = models.itu676.gaseous_attenuation_inclined_path(
            22.235, 3.0, 7.5, 1013.0, 288.15, 2.0, 0.5, mode="approx"
        ).value
        self.assertGreater(a_inc_up, 0.0)
        self.assertAlmostEqual(a_inc_up, a_inc_dn, places=12)

        # zenit_water_vapour_attenuation and V_t slant approx raise NotImplementedError on v2
        with self.assertRaises(NotImplementedError):
            models.itu676.zenit_water_vapour_attenuation(40.0, -3.0, 50.0, 22.235, V_t=20.0, h=0.0)
        with self.assertRaises(NotImplementedError):
            models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1013.0, 288.15, V_t=20.0, mode="approx")

    def test_v1_liebe1985_reduced_line_base(self):
        # P.676-1 uses Liebe (1985) 34 O2 + 3 H2O reduced line base, closely matching P.676-2 up to 350 GHz
        models.itu676.change_version(2)
        g0_v2_60 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        gw_v2_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        g0_v2_ap = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 288.15).value

        models.itu676.change_version(1)
        g0_v1_60 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        gw_v1_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        g0_v1_ap = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 288.15).value

        # Main-body Gibbins approx is identical to v2
        self.assertAlmostEqual(g0_v1_ap, g0_v2_ap, places=12)
        # Annex 1 reduced line base matches v2 within ~5% at 60 GHz and 22.235 GHz (confirming 22.235 GHz fix)
        self.assertAlmostEqual(g0_v1_60, g0_v2_60, delta=0.05 * g0_v2_60)
        self.assertAlmostEqual(gw_v1_22, gw_v2_22, delta=0.02 * gw_v2_22)
        # Eq. (4a) fixed: h0 = 6.0 km for f < 57 GHz
        h0_30, _ = models.itu676.slant_inclined_path_equivalent_height(30.0, 1013.0).value
        self.assertEqual(h0_30, 6.0)
        # Frequencies > 350 GHz emit RuntimeWarning in reduced Annex 1 model
        with warnings.catch_warnings(record=True) as w_hi:
            warnings.simplefilter("always")
            models.itu676.gamma0_exact(400.0, 1003.0, 7.5, 288.15)
        self.assertGreater(len(w_hi), 0)

    def test_v0_ccir_report_719_3(self):
        # CCIR Rec. 676 (1990-05) / Report 719-3 matches P.676-1 except Table 1 row 1 a4=5.60e-4 vs 6.60e-4
        models.itu676.change_version(1)
        g0_v1_51 = models.itu676.gamma0_exact(51.0, 1003.0, 7.5, 288.15).value
        gw_v1_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        g0_v1_ap = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 288.15).value

        models.itu676.change_version(0)
        self.assertEqual(models.itu676.get_version(), 0)
        g0_v0_51 = models.itu676.gamma0_exact(51.0, 1003.0, 7.5, 288.15).value
        gw_v0_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        g0_v0_ap = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 288.15).value

        self.assertAlmostEqual(gw_v0_22, gw_v1_22, places=12)
        self.assertAlmostEqual(g0_v0_ap, g0_v1_ap, places=12)
        # Smaller a4 (5.60e-4 vs 6.60e-4) changes interference term near the 51.5034 GHz line
        self.assertNotAlmostEqual(g0_v0_51, g0_v1_51, places=5)
        self.assertGreater(g0_v0_51, g0_v1_51)


ALL_VERSIONS = list(range(14))


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_slant_exact_single_layer_no_crash(version: int) -> None:
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, h=99.5, mode="exact")
    assert np.isfinite(val.value) and val.value >= 0.0


def test_v11_zenit_wv_negative_altitude_finite() -> None:
    itu676.change_version(11)
    val = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=10.0, h=-0.43)
    ref = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=10.0, h=0.0)
    assert np.isfinite(val.value)
    np.testing.assert_allclose(val.value, ref.value, rtol=1e-12)


@pytest.mark.parametrize("version", [11, 12])
def test_zenit_wv_f20_uses_le_branch(version: int) -> None:
    itu676.change_version(version)
    vals = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, np.array([19.9999, 20.0]), V_t=10.0, h=4.0).value
    # Per Eq. (37) / Eq. (49), 1 <= f <= 20 GHz uses Aw_term1 so 20.0 GHz is continuous with 19.9999 GHz.
    assert abs(vals[1] - vals[0]) / vals[0] < 1e-4


@pytest.mark.parametrize("version", list(range(6, 13)))
def test_zenit_wv_tiny_positive_vt_finite(version: int) -> None:
    itu676.change_version(version)
    val = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=1e-10, h=0.0)
    assert np.isfinite(val.value) and val.value >= 0.0


def test_v13_zenit_wv_negative_vt_clamped_to_zero() -> None:
    itu676.change_version(13)
    val = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=-5.0, h=0.0)
    assert val.value == 0.0


@pytest.mark.parametrize("version", list(range(6, 13)))
def test_slant_approx_vt_used_when_h_is_none(version: int) -> None:
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a_vt = itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, V_t=50.0)
        a_def = itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, V_t=None)
    assert a_vt.value != a_def.value


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_gamma0_exact_vacuum_zero(version: int) -> None:
    itu676.change_version(version)
    val = itu676.gamma0_exact(20.0, 0.0, 0.0, 288.15)
    assert val.value == 0.0


@pytest.mark.parametrize("version", list(range(3, 14)))
def test_gamma0_approx_vacuum_zero(version: int) -> None:
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = itu676.gamma0_approx(20.0, 0.0, 0.0, 288.15)
    assert val.value == 0.0


def test_v3_gammaw_approx_vacuum_zero() -> None:
    itu676.change_version(3)
    val = itu676.gammaw_approx(20.0, 0.0, 0.0, 288.15)
    assert val.value == 0.0
