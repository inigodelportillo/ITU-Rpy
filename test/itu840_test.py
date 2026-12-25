import warnings

import numpy as np
import pytest

import itur
from itur import models
from itur.models import itu840

try:
    from test.hermetic import SLANT_PATH_VERSIONS, HermeticTestCase
except ImportError:
    from hermetic import SLANT_PATH_VERSIONS, HermeticTestCase


class TestFunctionsRecommendation840(HermeticTestCase):
    MODEL_VERSIONS = {"itu840": 9}

    def setUp(self):
        super().setUp()
        self.versions = [4, 5, 6, 7, 8, 9]

    @staticmethod
    def test_all_functions_840():

        T = 15 * itur.u.deg_C
        f = 29 * itur.u.GHz
        el = 32
        p = 0.51
        lat = 51
        lon = -54

        models.itu840.specific_attenuation_coefficients(f, T)
        models.itu840.specific_attenuation_coefficients([f, f], [T, T])
        models.itu840.specific_attenuation_coefficients(f, [T, T])

        models.itu840.columnar_content_reduced_liquid(lat, lon, p)
        models.itu840.columnar_content_reduced_liquid([lat, lat], [lon, lon], p)
        models.itu840.columnar_content_reduced_liquid([lat, lat], [lon, lon], [p, p])

        models.itu840.cloud_attenuation(lat, lon, el, f, p)
        models.itu840.cloud_attenuation([lat, lat], [lon, lon], [el, el], [f, f], [p, p])
        models.itu840.cloud_attenuation([lat, lat], [lon, lon], el, [f, f], [p, p])
        models.itu840.cloud_attenuation([lat, lat], [lon, lon], el, f, [p, p])

        models.itu840.cloud_attenuation_lognormal(lat, lon, el, f, p)
        models.itu840.lognormal_approximation_coefficient(lat, lon)
        models.itu840.lognormal_approximation_coefficient([lat, lat], [lon, lon])

    def test_840(self):

        for version in self.versions:
            models.itu840.change_version(version)
            self.test_all_functions_840()
            self.assertEqual(models.itu840.get_version(), version)

    def test_scalar_and_quantity_lred(self):
        models.itu840.change_version(9)
        A_scalar = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=0.5)
        A_qty = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=0.5 * itur.u.kg / itur.u.m**2)
        self.assertEqual(A_scalar.shape, ())
        self.assertGreater(A_scalar.value, 0.0)
        self.assertAlmostEqual(A_scalar.value, A_qty.value, places=12)

        # Negative Lred clamps cleanly to 0 dB even for scalar input
        A_neg = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=-0.1)
        self.assertEqual(A_neg.value, 0.0)

    def test_lognormal_four_corner_pl_threshold_and_versions(self):
        # P.840-9 §3.3 NOTE: (-70.125, 92.875) has interpolated PL > 0.02 but
        # one of the four surrounding 0.25 deg grid corners has PL <= 0.02,
        # so Ac must be 0 dB.
        models.itu840.change_version(9)
        A_boundary = models.itu840.cloud_attenuation_lognormal(-70.125, 92.875, 30.0, 20.0, 0.01)
        self.assertEqual(A_boundary.value, 0.0)

        # Normal location returns positive attenuation on both v9 and v8
        for version in (8, 9):
            models.itu840.change_version(version)
            A_ok = models.itu840.cloud_attenuation_lognormal(40.4, -3.7, 30.0, 20.0, 1.0)
            self.assertGreater(A_ok.value, 0.0)

    def test_probability_frequency_bounds_and_quantities(self):
        import warnings

        # p > max(available_p) warns without raising IndexError (v8 and v9)
        for version, p_hi in ((8, 99.5), (9, 101.0)):
            models.itu840.change_version(version)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                val = models.itu840.columnar_content_reduced_liquid(40.4, -3.7, p_hi)
            self.assertTrue(np.isfinite(val.value))
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))

        # p <= 0 returns NaN
        models.itu840.change_version(9)
        self.assertTrue(np.isnan(models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 0.0).value))

        # Quantity p and lat/lon match plain numbers
        L_num = models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 1.0)
        L_qty = models.itu840.columnar_content_reduced_liquid(40.4 * itur.u.deg, -3.7 * itur.u.deg, 1.0 * itur.u.percent)
        self.assertAlmostEqual(L_num.value, L_qty.value, places=12)

        # f <= 0 raises ValueError; f > 200 GHz warns in P.840-9 KL(f)
        with self.assertRaises(ValueError):
            models.itu840.specific_attenuation_coefficients(0.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 0.0, 1.0)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 250.0, 1.0)
        self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))

    def test_v4_v8_arctic_nans_lognormal_bounds_and_lred_clamp(self):
        # v4-v8 North Polar cap (87.75..90 deg) must be finite (no row-1 NaN poisoning)
        for ver in (4, 5, 6, 7, 8):
            models.itu840.change_version(ver)
            for lat_test in (90.0, 88.875, 87.75):
                val = models.itu840.columnar_content_reduced_liquid(lat_test, 100.0, 1.0)
                self.assertTrue(np.isfinite(val.value))
                self.assertGreaterEqual(val.value, 0.0)

        # v8 lognormal p >= 100% must return 0.0 dB even on pclw > 100% cells
        models.itu840.change_version(8)
        self.assertEqual(models.itu840.cloud_attenuation_lognormal(-3.375, 137.25, 30.0, 30.0, 100.0).value, 0.0)

        # v9 lognormal invalid inputs -> NaN (not 20.96 dB or 0.0 dB)
        models.itu840.change_version(9)
        for bad_args in [
            (40.4, -3.7, 30.0, 20.0, 0.0),
            (40.4, -3.7, 30.0, 20.0, -1.0),
            (40.4, -3.7, 30.0, 20.0, np.nan),
            (95.0, 0.0, 30.0, 20.0, 1.0),
        ]:
            self.assertTrue(np.isnan(models.itu840.cloud_attenuation_lognormal(*bad_args).value))

        # Exact 4-corner PL <= 0.02 check even 2.5e-7 deg from valid corner
        a_near = models.itu840.cloud_attenuation_lognormal(-89.75 + 2.5e-7, 101.0 + 2.5e-7, 30.0, 20.0, 0.01)
        self.assertEqual(a_near.value, 0.0)

        # Extrapolated Lred above max(available_p) must never be negative
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            l_ext = models.itu840.columnar_content_reduced_liquid(-2.25, 280.75, 101.0)
            self.assertEqual(l_ext.value, 0.0)

        # el <= 0 returns NaN with RuntimeWarning
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            a_el0 = models.itu840.cloud_attenuation(40.4, -3.7, 0.0, 20.0, 1.0)
            a_elneg = models.itu840.cloud_attenuation_lognormal(40.4, -3.7, -10.0, 20.0, 1.0)
            self.assertTrue(np.isnan(a_el0.value))
            self.assertTrue(np.isnan(a_elneg.value))
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))

    def test_broadcasting_and_prepare_output_array(self):
        models.itu840.change_version(9)
        lons = np.array([-0.14, 12.49])
        lats = np.array([51.5, 41.9])
        # Scalar + 1D, 1D + scalar, and 2D outer-grid broadcasting across P.840
        for fn, args in (
            (models.itu840.columnar_content_reduced_liquid, (1.0,)),
            (models.itu840.cloud_attenuation, (30.0, 20.0, 1.0)),
            (models.itu840.cloud_attenuation_lognormal, (30.0, 20.0, 1.0)),
        ):
            r_s1 = fn(51.5, lons, *args)
            r_1s = fn(lats, -0.14, *args)
            r_2d = fn(lats[:, None], lons[None, :], *args)
            self.assertEqual(r_s1.shape, (2,))
            self.assertEqual(r_1s.shape, (2,))
            self.assertEqual(r_2d.shape, (2, 2))
            self.assertAlmostEqual(r_2d.value[0, 1], fn(51.5, 12.49, *args).value, places=10)
            self.assertAlmostEqual(r_2d.value[1, 0], fn(41.9, -0.14, *args).value, places=10)

        m, s, p_clw = models.itu840.lognormal_approximation_coefficient(51.5, lons)
        self.assertEqual(m.shape, (2,))
        self.assertEqual(s.shape, (2,))
        self.assertEqual(p_clw.shape, (2,))

        # atmospheric_attenuation_slant_path broadcasts mixed scalar/array coords
        self.set_model_versions({"itu530": 17, **SLANT_PATH_VERSIONS})
        a_tot = itur.atmospheric_attenuation_slant_path(51.5, lons, 20.0, 30.0, 1.0, 1.0)
        self.assertEqual(a_tot.shape, (2,))
        self.assertAlmostEqual(
            a_tot.value[0],
            itur.atmospheric_attenuation_slant_path(51.5, -0.14, 20.0, 30.0, 1.0, 1.0).value,
            places=10,
        )

        # prepare_output_array handles numpy scalars, 1-element arrays/lists,
        # and (1, N) arrays without TypeError or ValueError
        self.assertEqual(itur.utils.prepare_output_array(np.float64(3.5), np.ndarray), 3.5)
        self.assertEqual(itur.utils.prepare_output_array(np.float64(3.5), list), [3.5])
        arr_1x2 = itur.utils.prepare_output_array(np.array([[1.0, 2.0]]), float)
        self.assertEqual(arr_1x2.shape, (2,))
        # 1-element ndarray through P.530 no longer raises TypeError
        r_530 = models.itu530.rain_attenuation(np.array([51.5]), np.array([-0.14]), 5.0, 20.0, 0.0, 0.01)
        self.assertTrue(np.isfinite(r_530.value))

    def test_double_debye_epsilon0_v1_v5_vs_v6_v9(self):
        # P.840-1 through P.840-5 Eq. (6) specify eps0 = 77.6 + 103.3*(theta - 1);
        # P.840-6 through P.840-9 updated this to 77.66 + 103.3*(theta - 1).
        def kl_v1_v5_ref(f_ghz, t_c):
            theta = 300.0 / (t_c + 273.15)
            eps0 = 77.6 + 103.3 * (theta - 1.0)
            eps1, eps2 = 5.48, 3.51
            fp = 20.09 - 142.0 * (theta - 1.0) + 294.0 * (theta - 1.0) ** 2
            fs = 590.0 - 1500.0 * (theta - 1.0)
            eps_p = (eps0 - eps1) / (1.0 + (f_ghz / fp) ** 2) + (eps1 - eps2) / (1.0 + (f_ghz / fs) ** 2) + eps2
            eps_pp = f_ghz * (eps0 - eps1) / (fp * (1.0 + (f_ghz / fp) ** 2)) + f_ghz * (eps1 - eps2) / (
                fs * (1.0 + (f_ghz / fs) ** 2)
            )
            eta = (2.0 + eps_p) / eps_pp
            return (0.819 * f_ghz) / (eps_pp * (1.0 + eta**2))

        def kl_v6_ref(f_ghz, t_c):
            theta = 300.0 / (t_c + 273.15)
            eps0 = 77.66 + 103.3 * (theta - 1.0)
            eps1 = 0.0671 * eps0
            eps2 = 3.52
            fp = 20.20 - 146.0 * (theta - 1.0) + 316.0 * (theta - 1.0) ** 2
            fs = 39.8 * fp
            eps_p = (eps0 - eps1) / (1.0 + (f_ghz / fp) ** 2) + (eps1 - eps2) / (1.0 + (f_ghz / fs) ** 2) + eps2
            eps_pp = f_ghz * (eps0 - eps1) / (fp * (1.0 + (f_ghz / fp) ** 2)) + f_ghz * (eps1 - eps2) / (
                fs * (1.0 + (f_ghz / fs) ** 2)
            )
            eta = (2.0 + eps_p) / eps_pp
            return (0.819 * f_ghz) / (eps_pp * (1.0 + eta**2))

        freqs = [5.0, 10.0, 20.0, 30.0, 50.0, 100.0, 200.0]
        temps = [-8.0, 0.0, 10.0, 20.0]
        for ver in (1, 2, 3, 4, 5):
            models.itu840.change_version(ver)
            for f_ghz in freqs:
                for t_c in temps:
                    val = float(models.itu840.specific_attenuation_coefficients(f_ghz, t_c))
                    self.assertAlmostEqual(val, kl_v1_v5_ref(f_ghz, t_c), places=12)

        for ver in (6, 7, 8, 9):
            models.itu840.change_version(ver)
            for f_ghz in freqs:
                for t_c in temps:
                    val = float(models.itu840.specific_attenuation_coefficients(f_ghz, t_c))
                    self.assertAlmostEqual(val, kl_v6_ref(f_ghz, t_c), places=12)

        models.itu840.change_version(4)
        kl_4 = float(models.itu840.specific_attenuation_coefficients(20.0, 0.0))
        models.itu840.change_version(6)
        kl_6 = float(models.itu840.specific_attenuation_coefficients(20.0, 0.0))
        self.assertNotAlmostEqual(kl_4, kl_6, places=4)

    def test_version_3(self):
        import warnings

        models.itu840.change_version(3)
        self.assertEqual(models.itu840.get_version(), 3)

        # Specific attenuation coefficient matches P.840-3 Eqs. (2)-(11) (eps0 = 77.6)
        kl_20 = float(models.itu840.specific_attenuation_coefficients(20.0 * itur.u.GHz, 0.0 * itur.u.deg_C))
        self.assertAlmostEqual(kl_20, 0.3601311779092996, places=12)
        kl_arr = models.itu840.specific_attenuation_coefficients([10.0, 20.0], [0.0, 10.0])
        self.assertEqual(kl_arr.shape, (2,))
        with self.assertRaises(ValueError):
            models.itu840.specific_attenuation_coefficients(0.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu840.specific_attenuation_coefficients(1001.0, 0.0)

        # Cloud attenuation works with user-supplied Lred (scalar, Quantity, array, negative clamp)
        A_scalar = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=0.5)
        A_qty = models.itu840.cloud_attenuation(
            40.4 * itur.u.deg, -3.7 * itur.u.deg, 30.0 * itur.u.deg, 20.0 * itur.u.GHz, 1.0, Lred=0.5 * itur.u.kg / itur.u.m**2
        )
        expected = 0.5 * kl_20 / np.sin(np.deg2rad(30.0))
        self.assertAlmostEqual(A_scalar.value, expected, places=10)
        self.assertAlmostEqual(A_qty.value, expected, places=10)
        self.assertEqual(models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=-0.2).value, 0.0)

        A_vec = models.itu840.cloud_attenuation(
            [40.4, 51.5], [-3.7, -0.14], [30.0, 60.0], [20.0, 30.0], 1.0, Lred=np.array([0.5, 1.0])
        )
        self.assertEqual(A_vec.shape, (2,))
        self.assertAlmostEqual(A_vec.value[0], expected, places=10)

        # Elevation <= 0 returns NaN with RuntimeWarning; f <= 0 raises ValueError
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            A_el0 = models.itu840.cloud_attenuation(40.4, -3.7, 0.0, 20.0, 1.0, Lred=0.5)
            self.assertTrue(np.isnan(A_el0.value))
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))
        with self.assertRaises(ValueError):
            models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 0.0, 1.0, Lred=0.5)

        # Digital maps (WREDPxx.TXT) are unavailable and log-normal approximation did not exist in P.840-3
        with self.assertRaisesRegex(NotImplementedError, "P.840-3"):
            models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 1.0)
        with self.assertRaisesRegex(NotImplementedError, "P.840-3"):
            models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 0.0)
        with self.assertRaisesRegex(NotImplementedError, "P.840-3"):
            models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0)
        with self.assertRaises(NotImplementedError):
            models.itu840.lognormal_approximation_coefficient(40.4, -3.7)
        with self.assertRaises(NotImplementedError):
            models.itu840.cloud_attenuation_lognormal(40.4, -3.7, 30.0, 20.0, 1.0)

    def test_version_2(self):
        models.itu840.change_version(3)
        kl_3 = float(models.itu840.specific_attenuation_coefficients(30.0, 0.0))
        A_3 = models.itu840.cloud_attenuation(40.4, -3.7, 45.0, 30.0, 1.0, Lred=0.8)

        models.itu840.change_version(2)
        self.assertEqual(models.itu840.get_version(), 2)

        # Exact parity with P.840-3 on Kl(f, T) and cloud_attenuation with user-supplied Lred
        kl_2 = float(models.itu840.specific_attenuation_coefficients(30.0, 0.0))
        A_2 = models.itu840.cloud_attenuation(40.4, -3.7, 45.0, 30.0, 1.0, Lred=0.8)
        self.assertAlmostEqual(kl_2, kl_3, places=12)
        self.assertAlmostEqual(A_2.value, A_3.value, places=12)

        A_qty = models.itu840.cloud_attenuation(
            40.4 * itur.u.deg,
            -3.7 * itur.u.deg,
            45.0 * itur.u.deg,
            30.0 * itur.u.GHz,
            1.0,
            Lred=0.8 * itur.u.kg / itur.u.m**2,
        )
        self.assertAlmostEqual(A_qty.value, A_3.value, places=12)

        # Digital maps (WREDPxx.TXT) are unavailable and log-normal approximation did not exist in P.840-2
        with self.assertRaisesRegex(NotImplementedError, "P.840-2"):
            models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 1.0)
        with self.assertRaisesRegex(NotImplementedError, "P.840-2"):
            models.itu840.cloud_attenuation(40.4, -3.7, 45.0, 30.0, 1.0)
        with self.assertRaises(NotImplementedError):
            models.itu840.lognormal_approximation_coefficient(40.4, -3.7)
        with self.assertRaises(NotImplementedError):
            models.itu840.cloud_attenuation_lognormal(40.4, -3.7, 45.0, 30.0, 1.0)

    def test_version_1(self):
        import warnings

        models.itu840.change_version(1)
        self.assertEqual(models.itu840.get_version(), 1)

        # ITU-R PN.840-1 §3 default columnar liquid water Wt = 0.5 kg/m^2
        L_scalar = models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 1.0)
        self.assertEqual(L_scalar.shape, ())
        self.assertEqual(L_scalar.unit, itur.u.kg / itur.u.m**2)
        self.assertAlmostEqual(L_scalar.value, 0.5, places=12)

        L_qty = models.itu840.columnar_content_reduced_liquid(40.4 * itur.u.deg, -3.7 * itur.u.deg, 1.0 * itur.u.percent)
        self.assertAlmostEqual(L_qty.value, 0.5, places=12)

        # Broadcasting shapes match P.840-4..9 conventions
        lats = np.array([51.5, 41.9])
        lons = np.array([-0.14, 12.49])
        self.assertEqual(models.itu840.columnar_content_reduced_liquid(51.5, lons, 1.0).shape, (2,))
        self.assertEqual(models.itu840.columnar_content_reduced_liquid(lats, -0.14, 1.0).shape, (2,))
        self.assertEqual(models.itu840.columnar_content_reduced_liquid(lats[:, None], lons[None, :], 1.0).shape, (2, 2))
        self.assertEqual(models.itu840.columnar_content_reduced_liquid(lats, lons, [1.0, 5.0]).shape, (2, 2))
        np.testing.assert_allclose(models.itu840.columnar_content_reduced_liquid(lats, lons, [1.0, 5.0]).value, 0.5)

        # Invalid probability or coordinates return NaN
        self.assertTrue(np.isnan(models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 0.0).value))
        self.assertTrue(np.isnan(models.itu840.columnar_content_reduced_liquid(40.4, -3.7, -1.0).value))
        self.assertTrue(np.isnan(models.itu840.columnar_content_reduced_liquid(40.4, -3.7, np.nan).value))
        self.assertTrue(np.isnan(models.itu840.columnar_content_reduced_liquid(95.0, -3.7, 1.0).value))

        # Cloud attenuation default Lred=None uses Wt = 0.5 kg/m^2 and matches explicit Lred=0.5
        kl_20 = float(models.itu840.specific_attenuation_coefficients(20.0, 0.0))
        expected = 0.5 * kl_20 / np.sin(np.deg2rad(30.0))
        A_default = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0)
        A_explicit = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=0.5)
        A_custom = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=1.2 * itur.u.kg / itur.u.m**2)
        self.assertAlmostEqual(A_default.value, expected, places=12)
        self.assertAlmostEqual(A_explicit.value, expected, places=12)
        self.assertAlmostEqual(A_custom.value, 1.2 * kl_20 / np.sin(np.deg2rad(30.0)), places=12)

        # Array broadcasting for cloud_attenuation with default Wt=0.5
        A_2d = models.itu840.cloud_attenuation(lats[:, None], lons[None, :], 30.0, 20.0, 1.0)
        self.assertEqual(A_2d.shape, (2, 2))
        np.testing.assert_allclose(A_2d.value, expected, rtol=1e-12)
        A_vec_p = models.itu840.cloud_attenuation(lats, lons, [30.0, 30.0], [20.0, 20.0], [1.0, 5.0])
        self.assertEqual(A_vec_p.shape, (2, 2))
        np.testing.assert_allclose(A_vec_p.value, expected, rtol=1e-12)

        # Negative Lred clamps to 0; el <= 0 -> NaN with warning; f <= 0 -> ValueError
        self.assertEqual(models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=-0.1).value, 0.0)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            A_el0 = models.itu840.cloud_attenuation(40.4, -3.7, 0.0, 20.0, 1.0)
            self.assertTrue(np.isnan(A_el0.value))
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))
        with self.assertRaises(ValueError):
            models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 0.0, 1.0)

        # Log-normal approximation was introduced in P.840-4
        with self.assertRaises(NotImplementedError):
            models.itu840.lognormal_approximation_coefficient(40.4, -3.7)
        with self.assertRaises(NotImplementedError):
            models.itu840.cloud_attenuation_lognormal(40.4, -3.7, 30.0, 20.0, 1.0)

        # End-to-end slant path calculation works with P.840-1 active
        self.set_model_versions({**SLANT_PATH_VERSIONS, "itu840": 1})
        a_tot = itur.atmospheric_attenuation_slant_path(40.4, -3.7, 20.0, 30.0, 1.0, 1.0)
        self.assertTrue(np.isfinite(a_tot.value))
        self.assertGreater(a_tot.value, 0.0)


@pytest.mark.parametrize("version", [1, 4, 6, 9])
def test_kl_empty_array(version: int) -> None:
    itu840.change_version(version)
    out = itu840.specific_attenuation_coefficients(np.array([]), 0.0)
    assert out.shape == (0,)


@pytest.mark.parametrize("version", [4, 6, 9])
@pytest.mark.parametrize("bad_temp", [-273.15, -300.0])
def test_kl_rejects_at_or_below_absolute_zero(version: int, bad_temp: float) -> None:
    itu840.change_version(version)
    with pytest.raises(ValueError, match="absolute zero"):
        itu840.specific_attenuation_coefficients(10.0, bad_temp)


def test_v4_kl_fs_zero_singularity_returns_nan() -> None:
    itu840.change_version(4)
    t_fs0 = 300.0 / (1.0 + 590.0 / 1500.0) - 273.15
    out = itu840.specific_attenuation_coefficients(30.0, t_fs0)
    assert np.isnan(out)


@pytest.mark.parametrize("version", [4, 7, 9])
def test_caln_nan_frequency_returns_nan(version: int) -> None:
    itu840.change_version(version)
    out = itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, np.nan, 1.0)
    assert np.isnan(out.value)


def test_caln_v4_nan_m_high_pclw_returns_nan() -> None:
    itu840.change_version(4)
    out = itu840.cloud_attenuation_lognormal(-18.0, 274.5, 30.0, 20.0, 1.0)
    assert np.isnan(out.value)


def test_caln_2d_latlon_1d_p_outer_broadcast() -> None:
    itu840.change_version(9)
    lat2 = np.array([[40.0, 41.0], [42.0, 43.0]])
    lon2 = np.array([[-70.0, -71.0], [-72.0, -73.0]])
    p_arr = np.array([1.0, 5.0])
    out = itu840.cloud_attenuation_lognormal(lat2, lon2, 30.0, 20.0, p_arr)
    assert out.shape == (2, 2, 2)
    p3 = np.array([1.0, 5.0, 10.0])
    out3 = itu840.cloud_attenuation_lognormal(lat2, lon2, 30.0, 20.0, p3)
    assert out3.shape == (3, 2, 2)


@pytest.mark.parametrize("version", [4, 9])
def test_elevation_above_90_returns_nan(version: int) -> None:
    itu840.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        ca = itu840.cloud_attenuation(40.0, -70.0, 180.0, 20.0, 1.0)
        caln = itu840.cloud_attenuation_lognormal(40.0, -70.0, 180.0, 20.0, 1.0)
    assert np.isnan(ca.value)
    assert np.isnan(caln.value)


def test_caln_p_above_100_returns_nan() -> None:
    itu840.change_version(9)
    out = itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 150.0)
    assert np.isnan(out.value)
