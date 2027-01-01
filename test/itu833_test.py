import numpy as np

import itur
from itur import models

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation833(HermeticTestCase):
    MODEL_VERSIONS = {"itu833": 10}

    def setUp(self):
        super().setUp()
        self.versions = [2, 3, 4, 5, 6, 7, 8, 9, 10]

    def test_all_functions_833(self, version=None):
        v = models.itu833.get_version() if version is None else version
        models.itu833.maximum_woodland_attenuation(1.0 * itur.u.GHz)
        models.itu833.woodland_attenuation(20.0 * itur.u.m, 0.17, 26.5)
        if v >= 7:
            models.itu833.slant_woodland_attenuation_site_specific(2.0, 15.0, 30.0)
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_specific(2.0, 15.0, 30.0)
        if v >= 10:
            models.itu833.slant_woodland_attenuation_site_specific(2.0, 15.0, 30.0, tree_type="japan_cedar", month=7)
            models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0)
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_specific(2.0, 15.0, 30.0, tree_type="japan_cedar", month=7)
            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0)
        models.itu833.single_tree_attenuation_below_1ghz(10.0, 0.12, A_max=15.0)
        if v == 2:
            w = models.itu833.illumination_width(100.0, 10.0, 20.0, 10.0, 5.0, 15.0)
            models.itu833.single_tree_attenuation_empirical(20.0, 20.0, in_leaf=True, W=w)
            with self.assertRaises(NotImplementedError):
                models.itu833.minimum_illumination_area(100.0, 10.0, 15.0, 10.0, 15.0, 10.0, 8.0, 6.0)
        elif v in (3, 4):
            a_min = models.itu833.minimum_illumination_area(100.0, 10.0, 15.0, 10.0, 15.0, 10.0, 8.0, 6.0)
            models.itu833.single_tree_attenuation_empirical(10.0, 20.0, in_leaf=True, A_min=a_min)
            with self.assertRaises(NotImplementedError):
                models.itu833.illumination_width(100.0, 10.0, 20.0, 10.0, 5.0, 15.0)
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.illumination_width(100.0, 10.0, 20.0, 10.0, 5.0, 15.0)
            with self.assertRaises(NotImplementedError):
                models.itu833.minimum_illumination_area(100.0, 10.0, 15.0, 10.0, 15.0, 10.0, 8.0, 6.0)
            with self.assertRaises(NotImplementedError):
                models.itu833.single_tree_attenuation_empirical(10.0, 20.0, in_leaf=True, A_min=1.0)
        if v >= 5:
            p = models.itu833.ret_vegetation_parameters("london_plane", 11.0, in_leaf=True)
            l_scat = models.itu833.ret_scattered_attenuation(10.0, p["alpha"], p["beta"], p["albedo"], p["sigma_tau"], 10.0)
            models.itu833.combine_single_tree_losses(30.0, 30.0, 35.0, 40.0, l_scat)
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.ret_vegetation_parameters("london_plane", 11.0, in_leaf=True)
            with self.assertRaises(NotImplementedError):
                models.itu833.ret_scattered_attenuation(10.0, 0.7, 100.0, 0.95, 0.75, 10.0)
            with self.assertRaises(NotImplementedError):
                models.itu833.combine_single_tree_losses(30.0, 30.0, 35.0, 40.0, 20.0)
        if v >= 10:
            models.itu833.seasonal_60ghz_attenuation_cdf(25.0, "birch", season="summer")
            models.itu833.seasonal_60ghz_angle_of_arrival_cdf(0.0, "birch", season="summer")
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.seasonal_60ghz_attenuation_cdf(25.0, "birch", season="summer")
            with self.assertRaises(NotImplementedError):
                models.itu833.seasonal_60ghz_angle_of_arrival_cdf(0.0, "birch", season="summer")
        if v >= 5:
            models.itu833.wind_fade_std(10.0)
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.wind_fade_std(10.0)
        if v >= 6:
            models.itu833.vegetation_delay_spread("ginkgo")
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.vegetation_delay_spread("ginkgo")

    def test_833(self):
        for version in self.versions:
            models.itu833.change_version(version)
            self.test_all_functions_833(version)
            self.assertEqual(models.itu833.get_version(), version)

    def test_version_2_dual_slope_and_gating(self):
        models.itu833.change_version(2)
        # Eq. (2): only Rio de Janeiro preset available
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0).value,
            0.18 * (1000.0**0.752),
            places=10,
        )
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="mulhouse")
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")

        # Eq. (5): illumination width W (rx-limited, physical-width-limited, joint-beam-limited, and unit conversions)
        w_rx = models.itu833.illumination_width(500.0, 10.0, 20.0, 15.0, 5.0, 50.0)
        self.assertEqual(w_rx.unit, itur.u.m)
        self.assertAlmostEqual(w_rx.value, (20.0 + 10.0) * np.tan(np.deg2rad(5.0)), places=10)
        w_omega = models.itu833.illumination_width(500.0, 100.0, 50.0, 30.0, 30.0, 4.5)
        self.assertAlmostEqual(w_omega.value, 4.5, places=10)
        w_joint = models.itu833.illumination_width(10.0, 10.0, 0.0, 10.0, 10.0, 50.0)
        self.assertAlmostEqual(w_joint.value, 20.0 * np.tan(np.deg2rad(10.0)) / 2.0, places=10)
        w_units = models.itu833.illumination_width(
            0.5 * itur.u.km,
            10.0 * itur.u.m,
            20.0 * itur.u.m,
            np.deg2rad(15.0) * itur.u.rad,
            np.deg2rad(5.0) * itur.u.rad,
            50.0 * itur.u.m,
        )
        self.assertAlmostEqual(w_units.value, w_rx.value, places=10)

        # Eq. (4) & Table 1: exact analytical check + P.833-2 Fig. 4 curves at d=0 and d=100 m
        def _expected_v2(f_ghz, d_m, w_m, in_leaf):
            a, b, c, k, r0, rinf = (0.7, 0.81, 0.37, 68.8, 16.7, 8.77) if in_leaf else (0.64, 0.43, 0.97, 114.7, 6.59, 3.89)
            return (rinf / (f_ghz**a * w_m**b)) * d_m + (k / w_m**c) * (1.0 - np.exp(-((r0 - rinf) * w_m**c / k) * d_m))

        self.assertAlmostEqual(
            models.itu833.single_tree_attenuation_empirical(20.0, 0.0, in_leaf=True, W=5.0).value,
            0.0,
            places=12,
        )
        # In leaf, W=10 m, d=100 m: 20/30/40 GHz -> ~46.0 / 41.9 / 39.6 dB (Fig. 4)
        for f_ghz, approx_db in ((20.0, 46.0), (30.0, 41.9), (40.0, 39.6)):
            att = models.itu833.single_tree_attenuation_empirical(f_ghz, 100.0, in_leaf=True, W=10.0)
            self.assertEqual(att.unit, itur.u.dB)
            self.assertAlmostEqual(att.value, _expected_v2(f_ghz, 100.0, 10.0, True), places=10)
            self.assertAlmostEqual(att.value, approx_db, places=1)
        # Out of leaf, W=10 m, d=100 m: 20/30/40 GHz -> ~33.5 / 28.7 / 25.9 dB (Fig. 4)
        for f_ghz, approx_db in ((20.0, 33.5), (30.0, 28.7), (40.0, 25.9)):
            att = models.itu833.single_tree_attenuation_empirical(f_ghz, 100.0, in_leaf=False, W=10.0)
            self.assertAlmostEqual(att.value, _expected_v2(f_ghz, 100.0, 10.0, False), places=10)
            self.assertAlmostEqual(att.value, approx_db, places=1)

        # Vectorized depth evaluation & monotonicity
        depths = np.array([0.0, 10.0, 50.0, 100.0]) * itur.u.m
        a_vec = models.itu833.single_tree_attenuation_empirical(30.0, depths, in_leaf=True, W=5.0 * itur.u.m)
        self.assertEqual(a_vec.shape, (4,))
        self.assertAlmostEqual(a_vec[0].value, 0.0, places=12)
        self.assertTrue(np.all(np.diff(a_vec.value) > 0.0))

        # Validation errors
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(20.0, 20.0, in_leaf=True)
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(20.0, 20.0, in_leaf=True, A_min=1.0)
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(20.0, 20.0, in_leaf=True, W=0.0)
        with self.assertRaises(ValueError):
            models.itu833.illumination_width(100.0, 10.0, 20.0, 90.0, 5.0, 15.0)
        with self.assertRaises(NotImplementedError):
            models.itu833.minimum_illumination_area(100.0, 10.0, 15.0, 10.0, 15.0, 10.0, 8.0, 6.0)

    def test_version_3_environment_and_parity(self):
        # Reference dual-slope result from P.833-4
        models.itu833.change_version(4)
        a_min_4 = models.itu833.minimum_illumination_area(500.0, 10.0, 20.0, 10.0, 20.0, 10.0, 15.0, 15.0).value
        a_scat_4 = models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=True, A_min=0.5).value

        # P.833-3: only Rio de Janeiro Eq. (2) preset; Mulhouse & St. Petersburg unavailable
        models.itu833.change_version(3)
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0).value,
            0.18 * (1000.0**0.752),
            places=10,
        )
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="mulhouse")
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0, A1=1.15, alpha=0.43).value,
            1.15 * (1000.0**0.43),
            places=10,
        )

        # Dual-slope above 5 GHz matches P.833-4 identically
        self.assertAlmostEqual(
            models.itu833.minimum_illumination_area(500.0, 10.0, 20.0, 10.0, 20.0, 10.0, 15.0, 15.0).value,
            a_min_4,
            places=12,
        )
        self.assertAlmostEqual(
            models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=True, A_min=0.5).value,
            a_scat_4,
            places=12,
        )

    def test_version_4_dual_slope_and_gating(self):
        models.itu833.change_version(4)
        # Eq. (2): Mulhouse (default) and Rio de Janeiro available; St. Petersburg unavailable
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0).value,
            1.15 * (1000.0**0.43),
            places=10,
        )
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0, environment="rio_de_janeiro").value,
            0.18 * (1000.0**0.752),
            places=10,
        )
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")

        # Eq. (8): minimum illumination area A_min (receiver-limited, canopy-limited, and unit conversion)
        a_min_rx = models.itu833.minimum_illumination_area(500.0, 10.0, 20.0, 10.0, 20.0, 10.0, 15.0, 15.0)
        expected_rx = (2.0 * 10.0 * np.tan(np.deg2rad(5.0))) ** 2
        self.assertEqual(a_min_rx.unit, itur.u.m**2)
        self.assertAlmostEqual(a_min_rx.value, expected_rx, places=10)
        a_min_canopy = models.itu833.minimum_illumination_area(500.0, 100.0, 30.0, 30.0, 30.0, 30.0, 3.0, 2.0)
        self.assertAlmostEqual(a_min_canopy.value, 6.0, places=10)
        a_min_rad = models.itu833.minimum_illumination_area(
            0.5 * itur.u.km,
            10.0 * itur.u.m,
            np.deg2rad(20.0) * itur.u.rad,
            np.deg2rad(10.0) * itur.u.rad,
            np.deg2rad(20.0) * itur.u.rad,
            np.deg2rad(10.0) * itur.u.rad,
            15.0 * itur.u.m,
            15.0 * itur.u.m,
        )
        self.assertAlmostEqual(a_min_rad.value, expected_rx, places=10)

        # Eqs. (4)-(7) & Table 1: exact verification against P.833-4 Fig. 4 curves at d=0 and d=100 m
        self.assertAlmostEqual(
            models.itu833.single_tree_attenuation_empirical(10.0, 0.0, in_leaf=True, A_min=0.5).value,
            0.0,
            places=12,
        )

        # In leaf, 40 GHz, d=100 m: A_min=0.5 m^2 (~43.1 dB), A_min=2.0 m^2 (~37.4 dB)
        def _expected_v4(f_ghz, d_m, a_min, in_leaf):
            a, b, c, k0, rf, a0 = (0.2, 1.27, 0.63, 6.57, 0.0002, 10.0) if in_leaf else (0.16, 2.59, 0.85, 12.6, 2.1, 10.0)
            r0, rinf = a * f_ghz, b / (f_ghz**c)
            k = k0 - 10.0 * np.log10(a0 * (1.0 - np.exp(-a_min / a0)) * (1.0 - np.exp(-rf * f_ghz)))
            return rinf * d_m + k * (1.0 - np.exp(-(r0 - rinf) * d_m / k))

        a_in_05 = models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=True, A_min=0.5)
        a_in_20 = models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=True, A_min=2.0)
        self.assertEqual(a_in_05.unit, itur.u.dB)
        self.assertAlmostEqual(a_in_05.value, _expected_v4(40.0, 100.0, 0.5, True), places=10)
        self.assertAlmostEqual(a_in_20.value, _expected_v4(40.0, 100.0, 2.0, True), places=10)
        self.assertAlmostEqual(a_in_05.value, 43.1, places=1)
        self.assertAlmostEqual(a_in_20.value, 37.4, places=1)
        self.assertGreater(a_in_05.value, a_in_20.value)

        # Out of leaf, 40 GHz, d=100 m: A_min=0.5 m^2 (~27.0 dB), A_min=2.0 m^2 (~21.3 dB)
        a_out_05 = models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=False, A_min=0.5)
        a_out_20 = models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=False, A_min=2.0)
        self.assertAlmostEqual(a_out_05.value, _expected_v4(40.0, 100.0, 0.5, False), places=10)
        self.assertAlmostEqual(a_out_20.value, _expected_v4(40.0, 100.0, 2.0, False), places=10)
        self.assertAlmostEqual(a_out_05.value, 27.0, places=1)
        self.assertAlmostEqual(a_out_20.value, 21.3, places=1)

        # Vectorized depth evaluation & monotonicity
        depths = np.array([0.0, 10.0, 50.0, 100.0]) * itur.u.m
        a_vec = models.itu833.single_tree_attenuation_empirical(10.0, depths, in_leaf=True, A_min=2.0 * itur.u.m**2)
        self.assertEqual(a_vec.shape, (4,))
        self.assertAlmostEqual(a_vec[0].value, 0.0, places=12)
        self.assertTrue(np.all(np.diff(a_vec.value) > 0.0))

        # Validation errors
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(10.0, 20.0, in_leaf=True)
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(10.0, 20.0, in_leaf=True, W=5.0)
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(10.0, 20.0, in_leaf=True, A_min=0.0)
        with self.assertRaises(ValueError):
            models.itu833.minimum_illumination_area(100.0, 10.0, 180.0, 10.0, 15.0, 10.0, 8.0, 6.0)

    def test_version_5_ret_species_and_gating(self):
        models.itu833.change_version(5)
        # All 5 European species from P.833-5 Tables 1-4 are supported
        for sp in ("horse_chestnut", "silver_maple", "london_plane", "common_lime", "sycamore_maple"):
            params = models.itu833.ret_vegetation_parameters(sp, 11.0, in_leaf=True)
            self.assertEqual(params["species"], sp)
            l0 = models.itu833.ret_scattered_attenuation(
                0.0, params["alpha"], params["beta"], params["albedo"], params["sigma_tau"], 10.0
            )
            self.assertAlmostEqual(l0.value, 0.0, places=11)

        # The 7 Korean species added in P.833-6 must be rejected on P.833-5
        for sp in (
            "ginkgo",
            "japanese_cherry",
            "trident_maple",
            "korean_pine",
            "himalayan_cedar",
            "american_plane",
            "dawn_redwood",
        ):
            with self.assertRaises(ValueError):
                models.itu833.ret_vegetation_parameters(sp, 3.5, in_leaf=True)

        # Delay spread was added in P.833-6
        with self.assertRaises(NotImplementedError):
            models.itu833.vegetation_delay_spread("ginkgo")

        # Wind fade (Section 5) and Mulhouse/Rio presets are available
        self.assertAlmostEqual(models.itu833.wind_fade_std(12.0).value, 3.0, places=12)
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0).value,
            1.15 * (1000.0**0.43),
            places=10,
        )
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")

    def test_version_6_environments_and_gating(self):
        models.itu833.change_version(6)
        # Default environment resolves to Mulhouse on P.833-6; St. Petersburg is unavailable
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0).value,
            1.15 * (1000.0**0.43),
            places=10,
        )
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0, environment="rio_de_janeiro").value,
            0.18 * (1000.0**0.752),
            places=10,
        )
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0, A1=1.37, alpha=0.42).value,
            1.37 * (1000.0**0.42),
            places=10,
        )
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")

        # Slant-path woodland models were added in P.833-7 / P.833-10
        with self.assertRaises(NotImplementedError):
            models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0)
        with self.assertRaises(NotImplementedError):
            models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0)

        # P.833-6 includes all 12 RET species (including Korean species) and delay spread
        gk = models.itu833.ret_vegetation_parameters("ginkgo", 3.5, in_leaf=True)
        self.assertAlmostEqual(gk["alpha"], 0.30)
        depth, ds = models.itu833.vegetation_delay_spread("ginkgo")
        self.assertAlmostEqual(depth.value, 5.4, places=6)
        self.assertAlmostEqual(ds.value, 7.27, places=6)
        self.assertAlmostEqual(models.itu833.wind_fade_std(12.0).value, 3.0, places=12)

    def test_version_9_parity_and_gating(self):
        # Reference values on P.833-10
        models.itu833.change_version(10)
        am_10 = models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg").value
        aev_10 = models.itu833.woodland_attenuation(25.0, 0.17, 26.5).value
        pine_10 = models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="austria_pine").value
        p_10 = models.itu833.ret_vegetation_parameters("ginkgo", 3.5, in_leaf=True)
        lscat_10 = models.itu833.ret_scattered_attenuation(
            10.0, p_10["alpha"], p_10["beta"], p_10["albedo"], p_10["sigma_tau"], 10.0
        ).value
        wind_10 = models.itu833.wind_fade_std(12.0).value
        ds_10 = models.itu833.vegetation_delay_spread("ginkgo")

        # P.833-7, P.833-8, and P.833-9 match P.833-10 on all shared models and gate P.833-10 additions
        for v in (9, 8, 7):
            models.itu833.change_version(v)
            self.assertAlmostEqual(
                models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg").value, am_10, places=12
            )
            self.assertAlmostEqual(models.itu833.woodland_attenuation(25.0, 0.17, 26.5).value, aev_10, places=12)
            self.assertAlmostEqual(
                models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="austria_pine").value,
                pine_10,
                places=12,
            )
            p_v = models.itu833.ret_vegetation_parameters("ginkgo", 3.5, in_leaf=True)
            self.assertEqual(p_v, p_10)
            lscat_v = models.itu833.ret_scattered_attenuation(
                10.0, p_v["alpha"], p_v["beta"], p_v["albedo"], p_v["sigma_tau"], 10.0
            ).value
            self.assertAlmostEqual(lscat_v, lscat_10, places=12)
            self.assertAlmostEqual(models.itu833.wind_fade_std(12.0).value, wind_10, places=12)
            self.assertEqual(models.itu833.vegetation_delay_spread("ginkgo"), ds_10)

            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="austria_pine", month=7)
            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="kenya_juniperus")
            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0)
            with self.assertRaises(NotImplementedError):
                models.itu833.seasonal_60ghz_attenuation_cdf(25.0, "birch", season="summer")
            with self.assertRaises(NotImplementedError):
                models.itu833.seasonal_60ghz_angle_of_arrival_cdf(0.0, "birch", season="summer")

    def test_woodland_attenuation_section_2_1(self):
        # Eq. (1): asymptotics at d=0, small d, large d, and Quantity conversion
        self.assertAlmostEqual(models.itu833.woodland_attenuation(0.0, 0.17, 26.5).value, 0.0, places=12)
        d_vec = np.array([0.0, 10.0, 100.0, 10000.0]) * itur.u.m
        a_ev = models.itu833.woodland_attenuation(d_vec, 0.17, 26.5)
        self.assertEqual(a_ev.unit, itur.u.dB)
        self.assertAlmostEqual(a_ev[0].value, 0.0, places=12)
        self.assertAlmostEqual(a_ev[1].value, 26.5 * (1.0 - np.exp(-1.7 / 26.5)), places=10)
        self.assertAlmostEqual(a_ev[-1].value, 26.5, places=10)
        self.assertAlmostEqual(
            models.itu833.woodland_attenuation(0.05 * itur.u.km, 0.2, 20.0).value,
            models.itu833.woodland_attenuation(50.0, 0.2, 20.0).value,
            places=12,
        )

        # Eq. (2): Rio de Janeiro, Mulhouse, St. Petersburg presets
        am_rio = models.itu833.maximum_woodland_attenuation(1000.0 * itur.u.MHz, environment="rio_de_janeiro")
        self.assertAlmostEqual(am_rio.value, 0.18 * (1000.0**0.752), places=10)
        am_mul = models.itu833.maximum_woodland_attenuation(1.0, environment="mulhouse")
        self.assertAlmostEqual(am_mul.value, 1.15 * (1000.0**0.43), places=10)
        am_stp = models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")
        self.assertAlmostEqual(am_stp.value, 1.37 * (1000.0**0.42), places=10)
        self.assertEqual(len(models.itu833.WOODLAND_TABLE1_PARAMETERS), 5)

    def test_slant_woodland_section_2_2(self):
        # Eq. (4) Table 2: Austria pine
        loss_pine = models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="austria_pine")
        expected_pine = 0.25 * (2000.0**0.39) * (10.0**0.25) * (25.0**0.05)
        self.assertEqual(loss_pine.unit, itur.u.dB)
        self.assertAlmostEqual(loss_pine.value, expected_pine, places=10)

        # Eq. (5) Table 3: seasonal hemisphere symmetry and summer > winter in northern hemisphere
        l_jul_n = models.itu833.slant_woodland_attenuation_site_specific(
            2.0, 20.0, 30.0, tree_type="japan_cedar", month=7, hemisphere="north"
        )
        l_jan_n = models.itu833.slant_woodland_attenuation_site_specific(
            2.0, 20.0, 30.0, tree_type="japan_cedar", month=1, hemisphere="north"
        )
        l_jan_s = models.itu833.slant_woodland_attenuation_site_specific(
            2.0, 20.0, 30.0, tree_type="japan_cedar", month=1, hemisphere="south"
        )
        # k_h(month=7, north) = |7 - 6.5| = 0.5 == k_h(month=1, south) = 6 - |1 - 6.5| = 0.5
        self.assertAlmostEqual(l_jul_n.value, l_jan_s.value, places=10)
        self.assertGreater(l_jul_n.value, l_jan_n.value)

        # Eq. (6) site-general statistical model: decreases with elevation, increases with p
        els = np.array([10.0, 30.0, 60.0])
        l_gen = models.itu833.slant_woodland_attenuation_site_general(2.0, els, 50.0)
        self.assertEqual(l_gen.shape, (3,))
        self.assertTrue(np.all(np.diff(l_gen.value) < 0.0))
        l_p10 = models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 10.0)
        l_p90 = models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 90.0)
        self.assertGreater(l_p90.value, l_p10.value)

    def test_single_tree_below_1ghz_section_3_1(self):
        # Eq. (7)
        a_uncapped = models.itu833.single_tree_attenuation_below_1ghz(10.0, 0.25)
        self.assertAlmostEqual(a_uncapped.value, 2.5, places=12)
        a_capped = models.itu833.single_tree_attenuation_below_1ghz(np.array([5.0, 50.0]), 0.25, A_max=6.0)
        np.testing.assert_allclose(a_capped.value, [1.25, 6.0], rtol=1e-12)

    def test_ret_scattered_attenuation_and_tables_section_3_2_1(self):
        # Verify Tables 4-8 exact parameter lookups
        lp_11 = models.itu833.ret_vegetation_parameters("london_plane", 11.0, in_leaf=True)
        self.assertAlmostEqual(lp_11["alpha"], 0.70)
        self.assertAlmostEqual(lp_11["beta"], 100.0)
        self.assertAlmostEqual(lp_11["albedo"], 0.95)
        self.assertAlmostEqual(lp_11["sigma_tau"], 0.750)
        self.assertAlmostEqual(lp_11["lai"], 1.930)
        self.assertAlmostEqual(lp_11["leaf_size_m"], 0.250)

        # Alias & nearest-frequency lookup
        jc = models.itu833.ret_vegetation_parameters("Cherry, Japanese", 5.4, in_leaf=True)
        self.assertEqual(jc["species"], "japanese_cherry")
        self.assertAlmostEqual(jc["frequency_GHz"], 5.5)
        self.assertAlmostEqual(jc["beta"], 229.18)

        # RET Eq. (12)-(15) exact boundary at d = 0 -> L_scat = 0 dB
        l0 = models.itu833.ret_scattered_attenuation(
            0.0, lp_11["alpha"], lp_11["beta"], lp_11["albedo"], lp_11["sigma_tau"], 10.0
        )
        self.assertAlmostEqual(l0.value, 0.0, places=11)

        # Pure absorption limit (W = 0): L_scat = 10 * sigma_tau * d / ln(10)
        depths = np.array([0.0, 5.0, 15.0, 40.0])
        l_abs = models.itu833.ret_scattered_attenuation(depths, 0.8, 50.0, 0.0, 0.35, 10.0)
        np.testing.assert_allclose(l_abs.value, 10.0 * 0.35 * depths / np.log(10.0), atol=1e-11)

        # Pure forward-scatter limit (alpha = 1 -> W_hat = 0)
        l_fwd = models.itu833.ret_scattered_attenuation(depths, 1.0, 30.0, 0.8, 0.4, 10.0)
        self.assertAlmostEqual(l_fwd[0].value, 0.0, places=11)
        self.assertTrue(np.all(np.diff(l_fwd.value) > 0.0))

        # Full RET curve: monotonically increasing, numerically stable at large depth, consistent N=11 vs N=21
        d_grid = np.array([0.0, 2.0, 5.0, 10.0, 20.0, 40.0, 150.0])
        l_n11 = models.itu833.ret_scattered_attenuation(
            d_grid, lp_11["alpha"], lp_11["beta"], lp_11["albedo"], lp_11["sigma_tau"], 10.0, N=11
        )
        l_n21 = models.itu833.ret_scattered_attenuation(
            d_grid, lp_11["alpha"], lp_11["beta"], lp_11["albedo"], lp_11["sigma_tau"], 10.0, N=21
        )
        self.assertTrue(np.all(np.isfinite(l_n11.value)))
        self.assertTrue(np.all(np.diff(l_n11.value) > 0.0))
        np.testing.assert_allclose(l_n11.value, l_n21.value, rtol=1e-2, atol=1e-12)

        # Eq. (16) power combination
        l_eq = models.itu833.combine_single_tree_losses(10.0, 10.0, 10.0, 10.0, 10.0)
        self.assertAlmostEqual(l_eq.value, 10.0 - 10.0 * np.log10(5.0), places=10)
        l_dom = models.itu833.combine_single_tree_losses(100.0, 100.0, 100.0, 100.0, 5.0)
        self.assertAlmostEqual(l_dom.value, 5.0, places=6)

    def test_seasonal_60ghz_wind_and_delay_spread_sections_3_2_3_5_6(self):
        # Table 11 & Eq. (55): Weibull CDF at x=0 and x=a (1 - 1/e), summer > winter attenuation
        self.assertAlmostEqual(models.itu833.seasonal_60ghz_attenuation_cdf(0.0, "birch", "summer"), 0.0, places=12)
        self.assertAlmostEqual(
            models.itu833.seasonal_60ghz_attenuation_cdf(27.53, "birch", "summer"), 1.0 - np.exp(-1.0), places=10
        )
        for tree in ("european_nettle", "birch", "english_oak"):
            f_sum = models.itu833.seasonal_60ghz_attenuation_cdf(25.0, tree, "summer")
            f_win = models.itu833.seasonal_60ghz_attenuation_cdf(25.0, tree, "winter")
            self.assertLess(f_sum, f_win)

        # Table 12 & Eq. (56): Normal AoA CDF at mu (0.5) and mu + sigma (~0.84134)
        self.assertAlmostEqual(
            models.itu833.seasonal_60ghz_angle_of_arrival_cdf(1.31, "english_oak", "summer"), 0.5, places=12
        )
        self.assertAlmostEqual(
            models.itu833.seasonal_60ghz_angle_of_arrival_cdf(1.31 + 4.37, "english_oak", "summer"),
            0.841344746,
            places=6,
        )

        # Eq. (57): wind fade standard deviation + unit conversion (36 km/h == 10 m/s)
        self.assertAlmostEqual(models.itu833.wind_fade_std(12.0).value, 3.0, places=12)
        self.assertAlmostEqual(models.itu833.wind_fade_std(36.0 * itur.u.km / itur.u.hr).value, 2.5, places=10)
        self.assertEqual(len(models.itu833.WIND_FADE_TABLE13), 3)

        # Table 14: delay spread lookup
        depth, ds = models.itu833.vegetation_delay_spread("ginkgo")
        self.assertAlmostEqual(depth.to(itur.u.m).value, 5.4, places=6)
        self.assertAlmostEqual(ds.to(itur.u.ns).value, 7.27, places=6)
        depth_ap, ds_ap = models.itu833.vegetation_delay_spread("Plane tree, American")
        self.assertAlmostEqual(depth_ap.value, 6.5, places=6)
        self.assertAlmostEqual(ds_ap.value, 2.56, places=6)

        # Validation error checks
        with self.assertRaises(ValueError):
            models.itu833.ret_scattered_attenuation(10.0, 0.7, 50.0, 0.9, 0.5, 10.0, N=12)
        with self.assertRaises(ValueError):
            models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu833.seasonal_60ghz_attenuation_cdf(20.0, "white_ash", "winter")
        with self.assertRaises(ValueError):
            models.itu833.wind_fade_std(-1.0)
        with self.assertRaises(ValueError):
            models.itu833.vegetation_delay_spread("unknown_tree")
