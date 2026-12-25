import warnings

import numpy as np
import pytest

import itur
from itur import models
from itur.models import itu618

try:
    from test.hermetic import SLANT_PATH_VERSIONS, HermeticTestCase
except ImportError:
    from hermetic import SLANT_PATH_VERSIONS, HermeticTestCase


class TestFunctionsRecommendation618(HermeticTestCase):
    MODEL_VERSIONS = SLANT_PATH_VERSIONS

    def setUp(self):
        super().setUp()
        self.versions = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]

    def test_all_functions_618(self, version=14):

        f = 29 * itur.u.GHz
        el = 31
        tau = 45
        Ls = 3 * itur.u.km
        hs = 0.05 * itur.u.km
        D = 1.2 * itur.u.m
        R001 = 34 * itur.u.mm / itur.u.hr
        lat = 51
        lon = -53
        p = 0.51

        a1 = 10
        a2 = 12
        lat1 = 51
        lon1 = -53
        lat2 = 52
        lon2 = -53
        el1 = 30
        el2 = 54

        Ap = 10

        P_k = P0 = 0.5

        models.itu618.rain_attenuation(lat, lon, f, el, p=p)
        models.itu618.rain_attenuation([lat, lat], [lon, lon], f, el, p=p)
        models.itu618.rain_attenuation([lat, lat], [lon, lon], [f, f], [el, el], p=p)
        models.itu618.rain_attenuation([lat, lat], [lon, lon], [f, f], [el, el], p=[p, p])

        models.itu618.rain_attenuation(lat, lon, f, el, hs=hs, p=p, R001=R001, tau=tau, Ls=Ls)
        models.itu618.rain_attenuation([lat, lat], [lon, lon], f, el, hs=hs, p=p, R001=R001, tau=tau, Ls=Ls)
        models.itu618.rain_attenuation([lat, lat], [lon, lon], [f, f], [el, el], hs=hs, p=p, R001=R001, tau=tau, Ls=Ls)
        models.itu618.rain_attenuation(
            [lat, lat], [lon, lon], [f, f], [el, el], hs=[hs, hs], p=[p, p], R001=[R001, R001], Ls=[Ls, Ls], tau=[tau, tau]
        )

        if version >= 12:
            models.itu618.rain_attenuation_probability(lat, lon, el)
            models.itu618.rain_attenuation_probability([lat, lat], [lon, lon], el)
            models.itu618.rain_attenuation_probability([lat, lat], [lon, lon], [el, el])

            models.itu618.rain_attenuation_probability(lat, lon, el, hs=hs, Ls=Ls, P0=P0)
            models.itu618.rain_attenuation_probability([lat, lat], [lon, lon], el, hs=hs, Ls=Ls, P0=P0)
            models.itu618.rain_attenuation_probability([lat, lat], [lon, lon], [el, el], hs=[hs, hs], Ls=[Ls, Ls], P0=[P0, P0])
        else:
            self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, lat, lon, el)

        if version >= 9:
            models.itu618.site_diversity_rain_outage_probability(
                lat1, lon1, a1, el1, lat2, lon2, a2, el2, f, tau=45, hs1=None, hs2=None
            )
        else:
            self.assertRaises(
                NotImplementedError,
                models.itu618.site_diversity_rain_outage_probability,
                lat1,
                lon1,
                a1,
                el1,
                lat2,
                lon2,
                a2,
                el2,
                f,
            )

        models.itu618.scintillation_attenuation(lat, lon, f, el, p, D)
        models.itu618.scintillation_attenuation([lat, lat], [lon, lon], [f, f], [el, el], p, D)
        models.itu618.scintillation_attenuation([lat, lat], [lon, lon], [f, f], [el, el], [p, p], [D, D])
        models.itu618.scintillation_attenuation_sigma(lat, lon, f, el, p, D)

        models.itu618.rain_cross_polarization_discrimination(Ap, f, el, p, tau=45)
        models.itu618.rain_cross_polarization_discrimination([Ap, Ap], [f, f], [el, el], [p, p], tau=45)
        models.itu618.rain_cross_polarization_discrimination([Ap, Ap], [f, f], [el, el], [p, p], tau=tau)
        models.itu618.rain_cross_polarization_discrimination([Ap, Ap], [f, f], [el, el], [p, p], tau=[tau, tau])

        if version >= 9:
            models.itu618.fit_rain_attenuation_to_lognormal(lat, lon, f, el, hs, P_k, tau)
            models.itu618.fit_rain_attenuation_to_lognormal([lat, lat], [lon, lon], [f, f], [el, el], hs, P_k, tau)
            models.itu618.fit_rain_attenuation_to_lognormal(
                [lat, lat], [lon, lon], [f, f], [el, el], [hs, hs], [P_k, P_k], [tau, tau]
            )
        else:
            self.assertRaises(
                NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, lat, lon, f, el, hs, P_k, tau
            )

    def test_618(self):

        for version in self.versions:
            models.itu618.change_version(version)
            self.test_all_functions_618(version)
            self.assertEqual(models.itu618.get_version(), version)

    def test_p618_14_eq66_and_plain_float_temperature(self):
        models.itu618.change_version(14)
        # Eq. (66): for 5% < p <= 50%, Ar is excluded and A = Ag + sqrt(Ac^2 + As^2)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(
                51.5, -0.14, 14.25, 30.0, 10.0, 1.0, return_contributions=True
            )
            rain_warnings = [x for x in w if "rain attenuation" in str(x.message)]
            self.assertEqual(len(rain_warnings), 0)
        self.assertEqual(Ar.value, 0.0)
        expected_A = Ag.value + np.sqrt(Ac.value**2 + As.value**2)
        self.assertAlmostEqual(A.value, expected_A, places=10)

        # Mixed array p crossing 5% threshold
        p_arr = np.array([1.0, 5.0, 10.0, 20.0])
        Ag_a, Ac_a, Ar_a, As_a, A_a = itur.atmospheric_attenuation_slant_path(
            51.5, -0.14, 14.25, 30.0, p_arr, 1.0, return_contributions=True
        )
        self.assertGreater(Ar_a.value[0], 0.0)
        self.assertGreater(Ar_a.value[1], 0.0)
        self.assertEqual(Ar_a.value[2], 0.0)
        self.assertEqual(Ar_a.value[3], 0.0)
        np.testing.assert_allclose(
            A_a.value[2:], Ag_a.value[2:] + np.sqrt(Ac_a.value[2:] ** 2 + As_a.value[2:] ** 2), rtol=1e-10
        )

        # Plain-float T (deg C) must match Quantity deg_C and Kelvin
        Ag_f, _, _, As_f, A_f = itur.atmospheric_attenuation_slant_path(
            51.5, -0.14, 20.0, 30.0, 1.0, 1.0, T=15.0, return_contributions=True
        )
        Ag_c, _, _, As_c, A_c = itur.atmospheric_attenuation_slant_path(
            51.5, -0.14, 20.0, 30.0, 1.0, 1.0, T=15.0 * itur.u.deg_C, return_contributions=True
        )
        Ag_k, _, _, _As_k, _A_k = itur.atmospheric_attenuation_slant_path(
            51.5, -0.14, 20.0, 30.0, 1.0, 1.0, T=288.15 * itur.u.K, return_contributions=True
        )
        self.assertGreater(Ag_f.value, 0.1)
        self.assertAlmostEqual(Ag_f.value, Ag_c.value, places=10)
        self.assertAlmostEqual(Ag_f.value, Ag_k.value, places=10)
        self.assertAlmostEqual(As_f.value, As_c.value, places=10)
        self.assertAlmostEqual(A_f.value, A_c.value, places=10)

    def test_rain_attenuation_edge_cases(self):
        models.itu618.change_version(14)
        # R001 == 0 => 0 dB (not NaN)
        A_zero_r = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.001, R001=0.0)
        self.assertEqual(A_zero_r.value, 0.0)

        # hs >= hr => 0 dB (even at el < 5 deg)
        A_high_hs = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 3.0, hs=6.0, p=0.01)
        self.assertEqual(A_high_hs.value, 0.0)

        # Step 10 el >= 25 deg continuity (no jump at el == 25)
        A_25 = models.itu618.rain_attenuation(25.0, -80.0, 20.0, 25.0, p=0.1, R001=50.0)
        A_25_eps = models.itu618.rain_attenuation(25.0, -80.0, 20.0, 25.0001, p=0.1, R001=50.0)
        self.assertAlmostEqual(A_25.value, A_25_eps.value, places=3)

        # tau as Quantity (u.deg)
        A_tau_q = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.01, tau=45.0 * itur.u.deg)
        A_tau_f = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.01, tau=45.0)
        self.assertAlmostEqual(A_tau_q.value, A_tau_f.value, places=10)

    def test_rain_probability_xpd_and_diversity_edge_cases(self):
        models.itu618.change_version(14)
        # el == 90 deg: P(A > 0) = P0 (no ZeroDivisionError)
        P_zenith = models.itu618.rain_attenuation_probability(51.5, -0.14, 90.0, P0=0.05)
        self.assertAlmostEqual(P_zenith.value, 5.0, places=10)

        # P0 as Quantity (% and dimensionless) matches raw float
        P_f = models.itu618.rain_attenuation_probability(51.5, -0.14, 30.0, P0=0.05)
        P_pct = models.itu618.rain_attenuation_probability(51.5, -0.14, 30.0, P0=5.0 * itur.u.pct)
        P_one = models.itu618.rain_attenuation_probability(51.5, -0.14, 30.0, P0=0.05 * itur.u.one)
        self.assertAlmostEqual(P_pct.value, P_f.value, places=10)
        self.assertAlmostEqual(P_one.value, P_f.value, places=10)
        self.assertEqual(models.itu618.rain_attenuation_probability(51.5, -0.14, 30.0, P0=0.0).value, 0.0)

        # XPD accepts Quantity Ap & tau, and returns NaN (not UnboundLocalError) for out-of-range f
        Ap_q = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.01)
        xpd_q = models.itu618.rain_cross_polarization_discrimination(Ap_q, 20.0, 30.0, 0.01, tau=45.0 * itur.u.deg)
        xpd_f = models.itu618.rain_cross_polarization_discrimination(Ap_q.value, 20.0, 30.0, 0.01, tau=45.0)
        self.assertAlmostEqual(xpd_q.value, xpd_f.value, places=10)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            xpd_oor = models.itu618.rain_cross_polarization_discrimination(10.0, 60.0, 30.0, 0.01)
        self.assertTrue(np.isnan(xpd_oor.value))

        # Site diversity: Quantity lon/tau and co-located sites (d == 0)
        p_div_q = models.itu618.site_diversity_rain_outage_probability(
            51.5 * itur.u.deg,
            -0.14 * itur.u.deg,
            10.0 * itur.u.dB,
            30.0 * itur.u.deg,
            51.5 * itur.u.deg,
            -0.14 * itur.u.deg,
            10.0 * itur.u.dB,
            30.0 * itur.u.deg,
            14.25 * itur.u.GHz,
            tau=45.0 * itur.u.deg,
        )
        self.assertTrue(np.isfinite(p_div_q.value))
        self.assertGreater(p_div_q.value, 0.0)

    def test_bivariate_normal_near_zenith_and_small_separation(self):
        models.itu618.change_version(14)
        # Near-zenith rain_attenuation_probability must converge smoothly to P(el=90)
        p_90 = models.itu618.rain_attenuation_probability(51.5, -0.14, 90.0, hs=0.1).value
        p_8999 = models.itu618.rain_attenuation_probability(51.5, -0.14, 89.99, hs=0.1).value
        p_89999 = models.itu618.rain_attenuation_probability(51.5, -0.14, 89.999, hs=0.1).value
        p_899999 = models.itu618.rain_attenuation_probability(51.5, -0.14, 89.9999, hs=0.1).value
        self.assertTrue(np.isfinite(p_899999))
        self.assertGreaterEqual(p_8999, p_89999)
        self.assertGreaterEqual(p_89999, p_899999)
        self.assertAlmostEqual(p_899999, p_90, delta=0.05)

        # Small separation site_diversity must converge smoothly to d=0 (no collapse to 0)
        p_d0 = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9, 52.4, 25.768, -80.205, 9, 52.4, 14.5, tau=0
        ).value
        p_d_tiny = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9, 52.4, 25.768 + 1e-6 / 111.195, -80.205, 9, 52.4, 14.5, tau=0
        ).value
        p_d_small = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9, 52.4, 25.768 + 1e-3 / 111.195, -80.205, 9, 52.4, 14.5, tau=0
        ).value
        self.assertAlmostEqual(p_d_tiny, p_d0, places=4)
        self.assertGreater(p_d_tiny, p_d_small)
        self.assertGreater(p_d_small, 0.04)

    def test_degenerate_diversity_xpd_quantity_and_v12_warnings(self):
        models.itu618.change_version(14)
        # hs >= hr -> site_diversity returns 0.0% (not NaN)
        p_high = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9, 52.4, 25.463, -80.486, 9, 52.4, 14.5, tau=0, hs1=10.0, hs2=10.0
        )
        self.assertEqual(p_high.value, 0.0)

        # Degenerate P_k <= 0.02 -> fit returns (0.0, 0.0) and preserves array shape
        sig, mu = models.itu618.fit_rain_attenuation_to_lognormal(51.5, -0.14, 20.0, 30.0, 0.1, 0.015, 45.0)
        self.assertEqual(sig, 0.0)
        self.assertEqual(mu, 0.0)
        sig_a, mu_a = models.itu618.fit_rain_attenuation_to_lognormal(
            [51.5, 41.9], [-0.14, 12.49], 20.0, [30.0, 40.0], None, 5.0, 45.0
        )
        self.assertEqual(len(sig_a), 2)
        self.assertEqual(len(mu_a), 2)

        # Ap == 0 -> XPD is +inf (not NaN)
        xpd_zero = models.itu618.rain_cross_polarization_discrimination(0.0, 14.25, 30.0, 0.01, 45.0)
        self.assertTrue(np.isposinf(xpd_zero.value))

        # Quantity lat/lon across P.618 wrappers & atmospheric_attenuation_slant_path
        r_ref = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.01)
        r_q = models.itu618.rain_attenuation(51.5 * itur.u.deg, -0.14 * itur.u.deg, 20.0, 30.0, p=0.01)
        self.assertAlmostEqual(r_q.value, r_ref.value, places=10)

        a_ref = itur.atmospheric_attenuation_slant_path(51.5, -0.14, 20.0, 30.0, 1.0, 1.0)
        a_q = itur.atmospheric_attenuation_slant_path(51.5 * itur.u.deg, -0.14 * itur.u.deg, 20.0, 30.0, 1.0, 1.0)
        self.assertAlmostEqual(a_q.value, a_ref.value, places=10)

        # 2D array with p > 5% and return_contributions=True must broadcast Ar shape
        lats = np.array([[51.5, 41.9], [40.4, 35.7]])
        lons = np.array([[-0.14, 12.49], [-3.7, 139.7]])
        els = np.full((2, 2), 30.0)
        Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(
            lats, lons, 20.0, els, 10.0, 1.0, return_contributions=True
        )
        for comp in (Ag, Ac, Ar, As, A):
            self.assertEqual(comp.shape, (2, 2))
        self.assertTrue(np.all(Ar.value == 0.0))

        # v12 hs >= hr at low elevation must not emit invalid sqrt RuntimeWarning
        models.itu618.change_version(12)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            a_v12 = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 1.0, hs=6.0, p=0.01, R001=30.0)
            sqrt_warnings = [x for x in w if "sqrt" in str(x.message)]
            self.assertEqual(len(sqrt_warnings), 0)
        self.assertEqual(a_v12.value, 0.0)

    def test_bivariate_normal_xpd_bands_zero_rain_and_v12_p_warnings(self):
        # __CDF_bivariate_normal__ edge cases: NaN, -inf, rho = -1
        bvn = models.itu618.__CDF_bivariate_normal__
        self.assertTrue(np.isnan(bvn(np.nan, 0.0, 0.5)))
        self.assertTrue(np.isnan(bvn(0.0, np.nan, 0.5)))
        self.assertTrue(np.isnan(bvn(0.0, 0.0, np.nan)))
        self.assertAlmostEqual(bvn(-np.inf, 0.0, 0.3), 0.5, places=12)
        self.assertAlmostEqual(bvn(0.0, -np.inf, 0.3), 0.5, places=12)
        self.assertAlmostEqual(bvn(0.0, 0.0, -1.0), 0.0, places=12)

        # site_diversity_rain_outage_probability with P_1 == 0 returns 0.0%
        models.itu618.change_version(14)
        p_zero = models.itu618.site_diversity_rain_outage_probability(
            -85.0, 37.2, 5.0, 30.0, -85.0, 37.5, 5.0, 30.0, 14.5, tau=45.0
        )
        self.assertEqual(p_zero.value, 0.0)

        # XPD in 4 <= f < 6 GHz (scaling branch) and 40 <= f <= 55 GHz
        xpd_5 = models.itu618.rain_cross_polarization_discrimination(5.0, 5.0, 30.0, 0.01, 45.0)
        xpd_45 = models.itu618.rain_cross_polarization_discrimination(5.0, 45.0, 30.0, 0.01, 45.0)
        self.assertTrue(np.isfinite(xpd_5.value))
        self.assertTrue(np.isfinite(xpd_45.value))

        # v12 rain_attenuation warns for p < 0.001 or p > 5
        models.itu618.change_version(12)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            a_low = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.0005)
            self.assertTrue(any("P.618-12" in str(x.message) or "618-12" in str(x.message) for x in w))
        self.assertTrue(np.isfinite(a_low.value))

    def test_p618_11(self):
        # P.618-11 (2013-09): §2.2.1.2 rain_attenuation_probability did not exist yet;
        # rain attenuation, scintillation, XPD, and site diversity match P.618-13.
        models.itu618.change_version(13)
        r13 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value
        s13 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x13 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value
        d13 = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
        ).value

        models.itu618.change_version(11)
        self.assertEqual(models.itu618.get_version(), 11)
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertAlmostEqual(models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value, r13, places=12)
        self.assertAlmostEqual(
            models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s13, places=12
        )
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x13, places=12
        )
        d11 = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
        ).value
        self.assertAlmostEqual(d11, d13, places=12)

        # Cross-validate __CDF_bivariate_normal__ and site_diversity_rain_outage_probability
        # against official ITU-R SampleCode_P618-11_s2241.m equations (Eqs. 19-26).
        from scipy.special import erfcinv

        bvn = models.itu618.__CDF_bivariate_normal__
        # Symmetry and independent (rho=0) exact identities for bivnor(a, b, rho)
        self.assertAlmostEqual(bvn(1.2, 0.7, 0.45), bvn(0.7, 1.2, 0.45), places=12)
        self.assertAlmostEqual(bvn(0.0, 0.0, 0.0), 0.25, places=12)
        self.assertAlmostEqual(bvn(0.0, 0.0, 0.5), 1.0 / 3.0, places=12)  # 0.25 + arcsin(0.5)/(2*pi)

        lat1, lon1, el1, a1 = 25.768, -80.205, 52.4, 9.0
        lat2, lon2, el2, a2 = 25.463, -80.486, 52.5, 3.0
        dist = itur.utils.compute_distance_earth_to_earth(lat1, lon1, lat2, lon2)
        rho_r = 0.7 * np.exp(-dist / 60.0) + 0.3 * np.exp(-((dist / 700.0) ** 2))
        rho_a = 0.94 * np.exp(-dist / 30.0) + 0.06 * np.exp(-((dist / 500.0) ** 2))
        pr1 = models.itu837.rainfall_probability(lat1, lon1).value
        pr2 = models.itu837.rainfall_probability(lat2, lon2).value
        r1 = np.sqrt(2.0) * erfcinv(2.0 * pr1 / 100.0)
        r2 = np.sqrt(2.0) * erfcinv(2.0 * pr2 / 100.0)
        p_r = bvn(r1, r2, rho_r)
        sig1, m1 = models.itu618.fit_rain_attenuation_to_lognormal(lat1, lon1, 14.5, el1, None, pr1, 0)
        sig2, m2 = models.itu618.fit_rain_attenuation_to_lognormal(lat2, lon2, 14.5, el2, None, pr2, 0)
        p_a = bvn((np.log(a1) - m1) / sig1, (np.log(a2) - m2) / sig2, rho_a)
        self.assertAlmostEqual(d11, 100.0 * p_r * p_a, places=12)

    def test_p618_10(self):
        # P.618-10 (2009-10): mathematically identical to P.618-11 for all exposed methods
        # (including 6-55 GHz piecewise XPD introduced in v10 and site diversity from v9).
        models.itu618.change_version(11)
        r11 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value
        s11 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x11_lo = models.itu618.rain_cross_polarization_discrimination(5.0, 7.0, 35.0, 0.01, 45.0).value
        x11_hi = models.itu618.rain_cross_polarization_discrimination(10.0, 45.0, 35.0, 0.01, 0.0).value
        d11 = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
        ).value

        models.itu618.change_version(10)
        self.assertEqual(models.itu618.get_version(), 10)
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertAlmostEqual(models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value, r11, places=12)
        self.assertAlmostEqual(
            models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s11, places=12
        )
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(5.0, 7.0, 35.0, 0.01, 45.0).value, x11_lo, places=12
        )
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 45.0, 35.0, 0.01, 0.0).value, x11_hi, places=12
        )
        self.assertAlmostEqual(
            models.itu618.site_diversity_rain_outage_probability(
                25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
            ).value,
            d11,
            places=12,
        )

    def test_p618_9(self):
        # P.618-9 (2007-08): introduces §2.2.4.1 log-normal site diversity; uses pre-v10
        # XPD equations (8-35 GHz, Cf = 30 log10 f, V = 12.8 f^0.19 or 22.6, C_sigma = 0.0052 sigma^2).
        models.itu618.change_version(10)
        r10 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value
        s10 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        d10 = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
        ).value

        models.itu618.change_version(9)
        self.assertEqual(models.itu618.get_version(), 9)
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertAlmostEqual(models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value, r10, places=12)
        self.assertAlmostEqual(
            models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s10, places=12
        )
        self.assertAlmostEqual(
            models.itu618.site_diversity_rain_outage_probability(
                25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
            ).value,
            d10,
            places=12,
        )

        # Analytical XPD verification across 8-20 GHz, 20-35 GHz, and 4-8 GHz scaling
        for f_ghz, p_pct, tau_deg, el_deg, ap_db in [
            (12.0, 0.01, 45.0, 30.0, 8.0),
            (28.0, 0.001, 0.0, 40.0, 15.0),
            (14.25, 0.1, 22.5, 25.0, 5.0),
            (20.0, 1.0, 90.0, 50.0, 3.0),
        ]:
            cf = 30.0 * np.log10(f_ghz)
            v_f = 12.8 * f_ghz**0.19 if f_ghz <= 20.0 else 22.6
            ca = v_f * np.log10(ap_db)
            c_tau = -10.0 * np.log10(1.0 - 0.484 * (1.0 + np.cos(np.deg2rad(4.0 * tau_deg))))
            c_theta = -40.0 * np.log10(np.cos(np.deg2rad(el_deg)))
            sigma_c = 15.0 if p_pct <= 0.001 else (10.0 if p_pct <= 0.01 else (5.0 if p_pct <= 0.1 else 0.0))
            xpd_rain = cf - ca + c_tau + c_theta + 0.0052 * sigma_c**2
            expected = xpd_rain * (1.0 - (0.3 + 0.1 * np.log10(p_pct)) / 2.0)
            got = models.itu618.rain_cross_polarization_discrimination(ap_db, f_ghz, el_deg, p_pct, tau_deg).value
            self.assertAlmostEqual(got, expected, places=10)

        # 4 <= f < 8 GHz scales from 8 GHz via §4.3: XPD(f) = XPD(8) - 20 log10(f / 8)
        xpd_8 = models.itu618.rain_cross_polarization_discrimination(5.0, 8.0, 30.0, 0.01, 45.0).value
        xpd_5 = models.itu618.rain_cross_polarization_discrimination(5.0, 5.0, 30.0, 0.01, 45.0).value
        self.assertAlmostEqual(xpd_5, xpd_8 - 20.0 * np.log10(5.0 / 8.0), places=10)

        # Ap <= 0 -> +inf; f > 35 or f < 4 -> NaN + warning; el > 60 -> warning
        self.assertTrue(np.isposinf(models.itu618.rain_cross_polarization_discrimination(0.0, 12.0, 30.0, 0.01, 45.0).value))
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            x_hi = models.itu618.rain_cross_polarization_discrimination(10.0, 40.0, 30.0, 0.01, 45.0).value
            x_lo = models.itu618.rain_cross_polarization_discrimination(10.0, 3.0, 30.0, 0.01, 45.0).value
            _ = models.itu618.rain_cross_polarization_discrimination(10.0, 12.0, 70.0, 0.01, 45.0).value
            self.assertGreaterEqual(len(w), 3)
        self.assertTrue(np.isnan(x_hi))
        self.assertTrue(np.isnan(x_lo))

    def test_p618_8(self):
        # P.618-8 (2003-04): log-normal site diversity (§2.2.4.1) and rain probability (§2.2.1.2)
        # do not exist yet; rain attenuation, scintillation, and XPD match P.618-9.
        models.itu618.change_version(9)
        r9 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value
        s9 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x9 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(8)
        self.assertEqual(models.itu618.get_version(), 8)
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError,
            models.itu618.site_diversity_rain_outage_probability,
            25.768,
            -80.205,
            9.0,
            52.4,
            25.463,
            -80.486,
            3.0,
            52.5,
            14.5,
        )
        self.assertRaises(
            NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, 40.4, -3.7, 20.0, 35.0, 0.1, 5.0, 45.0
        )
        self.assertAlmostEqual(models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value, r9, places=12)
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s9, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x9, places=12
        )

    def test_p618_7(self):
        # P.618-7 (2001-02): mathematically identical to P.618-8 for all exposed methods
        # (rain attenuation uses P.839 rain_height h_R, scintillation, and 8-35 GHz XPD).
        models.itu618.change_version(8)
        r8 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value
        s8 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x8 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(7)
        self.assertEqual(models.itu618.get_version(), 7)
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError,
            models.itu618.site_diversity_rain_outage_probability,
            25.768,
            -80.205,
            9.0,
            52.4,
            25.463,
            -80.486,
            3.0,
            52.5,
            14.5,
        )
        self.assertRaises(
            NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, 40.4, -3.7, 20.0, 35.0, 0.1, 5.0, 45.0
        )
        self.assertAlmostEqual(models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value, r8, places=12)
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s8, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x8, places=12
        )

    def test_p618_6(self):
        # P.618-6 (1999-10): §2.2.1.1 Step 1 defines h'R = h0 (0°C isotherm height from P.839,
        # without the +0.36 km rain-height offset introduced in P.839-3 / P.618-7).
        models.itu839.change_version(4)
        models.itu618.change_version(7)
        # Under P.839-4, h_R = h_0 + 0.36 km, so P.618-6 at hs must equal P.618-7 at hs + 0.36 km
        r7_shifted = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, hs=0.5 + 0.36, p=0.01, R001=35.0).value
        r7_same_hs = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, hs=0.5, p=0.01, R001=35.0).value
        s7 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x7 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(6)
        self.assertEqual(models.itu618.get_version(), 6)
        r6 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, hs=0.5, p=0.01, R001=35.0).value
        self.assertAlmostEqual(r6, r7_shifted, places=12)
        self.assertLess(r6, r7_same_hs)

        # Also verify parity on scintillation & XPD and NotImplementedError on newer methods
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s7, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x7, places=12
        )
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError,
            models.itu618.site_diversity_rain_outage_probability,
            25.768,
            -80.205,
            9.0,
            52.4,
            25.463,
            -80.486,
            3.0,
            52.5,
            14.5,
        )
        self.assertRaises(
            NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, 40.4, -3.7, 20.0, 35.0, 0.1, 5.0, 45.0
        )

    def test_p618_5(self):
        # P.618-5 (1997-05): pre-1999 rain attenuation model (§2.2.1.1 Eqs. 4-11),
        # with 5-piece asymmetric N/S h_R, L0 = 35 exp(-0.015 min(R001, 100)),
        # no vertical adjustment factor, and Ap/A001 = 0.12 p^(-(0.546 + 0.043 log10 p)).
        models.itu618.change_version(6)
        s6 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x6 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(5)
        self.assertEqual(models.itu618.get_version(), 5)

        # Verify all latitude branches of Eq. (4) against manual formula
        test_cases = [
            (45.0, 5.0 - 0.075 * (45.0 - 23.0), 30.0, 0.2, 40.0),  # phi > 23 (Northern)
            (10.0, 5.0, 25.0, 0.1, 60.0),  # 0 <= phi <= 23
            (-15.0, 5.0, 35.0, 0.1, 50.0),  # -21 <= phi <= 0
            (-40.0, 5.0 + 0.1 * (-40.0 + 21.0), 20.0, 0.1, 35.0),  # -71 <= phi < -21
            (35.0, 5.0 - 0.075 * (35.0 - 23.0), 3.0, 0.1, 120.0),  # el < 5 deg & R001 > 100 cap
        ]
        for lat, hr_exp, el, hs, r001 in test_cases:
            dh = hr_exp - hs
            if el >= 5.0:
                ls_exp = dh / np.sin(np.deg2rad(el))
            else:
                ls_exp = 2.0 * dh / (np.sqrt(np.sin(np.deg2rad(el)) ** 2 + 2.0 * dh / 8500.0) + np.sin(np.deg2rad(el)))
            lg_exp = ls_exp * np.cos(np.deg2rad(el))
            l0_exp = 35.0 * np.exp(-0.015 * min(r001, 100.0))
            r_fac = 1.0 / (1.0 + lg_exp / l0_exp)
            gamma_r = models.itu838.rain_specific_attenuation(r001, 14.25, el, 45.0).value
            a001_exp = gamma_r * ls_exp * r_fac
            got = models.itu618.rain_attenuation(lat, 0.0, 14.25, el, hs=hs, p=0.01, R001=r001, tau=45.0).value
            self.assertAlmostEqual(got, a001_exp, places=10)

        # Verify phi < -71 -> h_R = 0 -> A = 0 for hs >= 0, and R001 = 0 -> A = 0
        self.assertEqual(models.itu618.rain_attenuation(-75.0, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=20.0).value, 0.0)
        self.assertEqual(models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=0.0).value, 0.0)

        # Verify Eq. (11) scaling factors: 0.12, ~0.38, 1.0, ~2.14 for 1%, 0.1%, 0.01%, 0.001%
        a001 = models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=40.0).value
        a1 = models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=1.0, R001=40.0).value
        a01 = models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=0.1, R001=40.0).value
        a0001 = models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=0.001, R001=40.0).value
        self.assertAlmostEqual(a1 / a001, 0.12, places=10)
        self.assertAlmostEqual(a01 / a001, 0.12 * 0.1 ** (-(0.546 + 0.043 * (-1.0))), places=10)
        self.assertAlmostEqual(a0001 / a001, 0.12 * 0.001 ** (-(0.546 + 0.043 * (-3.0))), places=10)
        self.assertAlmostEqual(a01 / a001, 0.38, places=2)
        self.assertAlmostEqual(a0001 / a001, 2.14, places=2)

        # Warning when p > 1% or p < 0.001%
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            _ = models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=2.0, R001=40.0)
            self.assertTrue(any("0.001% and 1%" in str(x.message) for x in w))

        # Scintillation & XPD parity with v6, and NotImplementedError on newer methods
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s6, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x6, places=12
        )
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError,
            models.itu618.site_diversity_rain_outage_probability,
            25.768,
            -80.205,
            9.0,
            52.4,
            25.463,
            -80.486,
            3.0,
            52.5,
            14.5,
        )

    def test_p618_4(self):
        # P.618-4 (1995-10): differs from P.618-5 only in Eq. (4) effective rain height h_R:
        # symmetric in |lat|: 3.0 + 0.028 |lat| (|lat| < 36°), 4.0 - 0.075 (|lat| - 36) (|lat| >= 36°).
        models.itu618.change_version(5)
        r5_eq = models.itu618.rain_attenuation(0.0, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=50.0).value
        s5 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x5 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(4)
        self.assertEqual(models.itu618.get_version(), 4)

        # Analytical verification at equator (h_R=3.0), mid-low (|lat|=20), boundary (36), high (50)
        for lat, hr_exp in [
            (0.0, 3.0),
            (20.0, 3.0 + 0.028 * 20.0),
            (-20.0, 3.0 + 0.028 * 20.0),
            (36.0, 4.0),
            (-36.0, 4.0),
            (50.0, 4.0 - 0.075 * (50.0 - 36.0)),
            (-50.0, 4.0 - 0.075 * (50.0 - 36.0)),
        ]:
            dh = hr_exp - 0.1
            ls_exp = dh / np.sin(np.deg2rad(30.0))
            lg_exp = ls_exp * np.cos(np.deg2rad(30.0))
            r_fac = 1.0 / (1.0 + lg_exp / (35.0 * np.exp(-0.015 * 50.0)))
            gamma_r = models.itu838.rain_specific_attenuation(50.0, 14.25, 30.0, 45.0).value
            expected = gamma_r * ls_exp * r_fac
            got = models.itu618.rain_attenuation(lat, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=50.0, tau=45.0).value
            self.assertAlmostEqual(got, expected, places=10)

        # Equator attenuation is lower in v4 (h_R = 3.0 km) than in v5 (h_R = 5.0 km)
        r4_eq = models.itu618.rain_attenuation(0.0, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=50.0).value
        self.assertLess(r4_eq, r5_eq)

        # Symmetric across Northern and Southern hemispheres
        r4_n = models.itu618.rain_attenuation(42.0, 0.0, 14.25, 30.0, hs=0.1, p=0.1, R001=30.0).value
        r4_s = models.itu618.rain_attenuation(-42.0, 0.0, 14.25, 30.0, hs=0.1, p=0.1, R001=30.0).value
        self.assertAlmostEqual(r4_n, r4_s, places=12)

        # High polar latitude (|lat| = 90° -> h_R = -0.05 <= hs) -> 0.0 dB
        self.assertEqual(models.itu618.rain_attenuation(90.0, 0.0, 14.25, 30.0, hs=0.0, p=0.01, R001=20.0).value, 0.0)

        # Scintillation & XPD parity with v5 and NotImplementedError on newer methods
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s5, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x5, places=12
        )
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, 40.4, -3.7, 20.0, 35.0, 0.1, 5.0, 45.0
        )

    def test_p618_3(self):
        # P.618-3 (1994-08): mathematically identical to P.618-4 for all exposed methods
        # (rain attenuation §2.2.1.1, scintillation §2.4.1, and 8-35 GHz XPD §4.1).
        models.itu618.change_version(4)
        r4 = models.itu618.rain_attenuation([0.0, 20.0, 45.0], [0.0, 0.0, 0.0], 14.25, 30.0, hs=0.1, p=0.01, R001=40.0).value
        s4 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x4 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(3)
        self.assertEqual(models.itu618.get_version(), 3)
        r3 = models.itu618.rain_attenuation([0.0, 20.0, 45.0], [0.0, 0.0, 0.0], 14.25, 30.0, hs=0.1, p=0.01, R001=40.0).value
        np.testing.assert_allclose(r3, r4, rtol=0, atol=1e-12)
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s4, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x4, places=12
        )
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError,
            models.itu618.site_diversity_rain_outage_probability,
            25.768,
            -80.205,
            9.0,
            52.4,
            25.463,
            -80.486,
            3.0,
            52.5,
            14.5,
        )
        self.assertRaises(
            NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, 40.4, -3.7, 20.0, 35.0, 0.1, 5.0, 45.0
        )


@pytest.mark.parametrize("version", [12, 13, 14])
@pytest.mark.parametrize(
    ("p0", "el"),
    [
        (1e-12, 5.0),
        (1e-13, 10.0),
        (1e-15, 30.0),
    ],
)
def test_rain_attenuation_probability_small_p0_finite(version: int, p0: float, el: float) -> None:
    itu618.change_version(version)
    val = itu618.rain_attenuation_probability(20.0, 0.0, el, hs=0.0, P0=p0)
    assert np.isfinite(val.value)
    assert p0 * 100.0 <= val.value <= 100.0


@pytest.mark.parametrize("version", [12, 13, 14])
@pytest.mark.parametrize("bad_p0", [-0.1, 1.1, -np.inf, np.inf])
def test_rain_attenuation_probability_invalid_p0_raises(version: int, bad_p0: float) -> None:
    itu618.change_version(version)
    with pytest.raises(ValueError, match="P0 must be between 0 and 1"):
        itu618.rain_attenuation_probability(20.0, 0.0, 30.0, hs=0.0, P0=bad_p0)


@pytest.mark.parametrize("version", [10, 11, 12, 13, 14])
def test_xpd_nan_frequency_returns_nan(version: int) -> None:
    itu618.change_version(version)
    val = itu618.rain_cross_polarization_discrimination(5.0, np.nan, 30.0, 0.01, 45.0)
    assert np.isnan(val.value)


def test_v5_rain_attenuation_nan_lat_returns_nan() -> None:
    itu618.change_version(5)
    val = itu618.rain_attenuation(np.nan, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=30.0)
    assert np.isnan(val.value)


@pytest.mark.parametrize("version", list(range(6, 15)))
def test_rain_attenuation_nan_ls_returns_nan(version: int) -> None:
    itu618.change_version(version)
    val = itu618.rain_attenuation(40.0, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=30.0, Ls=np.nan)
    assert np.isnan(val.value)


@pytest.mark.parametrize("version", list(range(9, 15)))
def test_lognormal_and_site_diversity_propagate_nan(version: int) -> None:
    itu618.change_version(version)
    s1, m1 = itu618.fit_rain_attenuation_to_lognormal(np.nan, 0.0, 20.0, 30.0, 0.0, 5.0, 45.0)
    assert np.isnan(s1) and np.isnan(m1)
    s2, m2 = itu618.fit_rain_attenuation_to_lognormal(40.0, 0.0, 20.0, 30.0, 0.0, np.nan, 45.0)
    assert np.isnan(s2) and np.isnan(m2)
    p1 = itu618.site_diversity_rain_outage_probability(np.nan, -3.0, 5.0, 30.0, 40.1, -3.1, 5.0, 30.0, 12.0)
    assert np.isnan(p1.value)
    p2 = itu618.site_diversity_rain_outage_probability(40.0, -3.0, 5.0, np.nan, 40.1, -3.1, 5.0, 30.0, 12.0)
    assert np.isnan(p2.value)


def test_v12_zero_rain_no_epsilon_offset() -> None:
    itu618.change_version(12)
    val = itu618.rain_attenuation(-85.0, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=None)
    assert val.value == 0.0
