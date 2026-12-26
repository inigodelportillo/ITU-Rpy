import warnings

import numpy as np
import pytest
from astropy import units as u

import itur
from itur import models

try:
    from test.hermetic import SLANT_PATH_VERSIONS, HermeticTestCase
except ImportError:
    from hermetic import SLANT_PATH_VERSIONS, HermeticTestCase


class TestFunctionsRecommendation1853(HermeticTestCase):
    MODEL_VERSIONS = {"itu1853": 2, **SLANT_PATH_VERSIONS}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2]

    @staticmethod
    def test_all_functions_1853():
        lat = 51
        lon = -63
        f = 29 * itur.u.GHz
        el = 32
        p = 0.05
        D = 1 * itur.u.m
        hs = 100 * itur.u.m
        Ns = 60 * 60 * 24

        models.itu1853.set_seed(42)
        models.itu1853.scintillation_attenuation_synthesis(Ns=Ns)
        models.itu1853.rain_attenuation_synthesis(lat=lat, lon=lon, f=f, el=el, hs=hs, Ns=Ns)

        if models.itu1853.get_version() > 0:
            models.itu1853.cloud_liquid_water_synthesis(lat, lon, Ns)
            models.itu1853.integrated_water_vapour_synthesis(lat, lon, Ns)
            models.itu1853.total_attenuation_synthesis(lat, lon, f, el, p, D, Ns)
            models.itu1853.total_attenuation_synthesis(lat, lon, f, el, p, D, Ns, return_contributions=True)

        if models.itu1853.get_version() >= 2:
            models.itu1853.annual_mean_surface_pressure(lat, lon)
            models.itu1853.annual_mean_water_vapour_density(lat, lon)
            models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=hs)
            models.itu1853.water_vapour_attenuation_synthesis(lat, lon, f, el, Ns=100, hs=hs)
            models.itu1853.cloud_attenuation_synthesis(lat, lon, f, el, Ns=100)
            models.itu1853.terrestrial_rain_attenuation_synthesis(lat, lon, 10 * itur.u.km, f, 0.5, Ns=100)
            models.itu1853.multi_site_correlation_matrix(np.array([[0.0, 20.0], [20.0, 0.0]]))

    def test_1853(self):

        for version in self.versions:
            models.itu1853.change_version(version)
            self.test_all_functions_1853()
            self.assertEqual(models.itu1853.get_version(), version)

    def test_sample_arguments_accept_quantities(self):
        # Regression test: `Ns` and `Ts` are used as array sizes and slice
        # steps, so they must reach numpy as integers. A float `Ts=1.0` -- and
        # therefore also the documented `Ts=1 * u.s`, since a Quantity always
        # stores its value as a float -- used to fail with `TypeError: slice
        # indices must be integers` or `UnitConversionError`.
        # Singapore: wet enough that 1000 samples are not all zeros, so the
        # comparisons below are actually discriminating
        lat = 1.4  # latitude (deg)
        lon = 103.8  # longitude (deg)
        f = 22 * itur.u.GHz  # frequency
        el = 60  # elevation angle (deg)
        p = 1.0  # exceedance probability (%)
        D = 1 * itur.u.m  # antenna diameter
        hs = 0 * itur.u.m  # height above mean sea level
        Ns = 1000  # number of samples

        def synthesize(fname, Ns, Ts, **kwargs):
            models.itu1853.set_seed(42)
            val = getattr(models.itu1853, fname)(Ns=Ns, Ts=Ts, **kwargs)
            return np.asarray(val.value, dtype=float)

        # Each synthesis function, with the extra arguments it needs beyond
        # `Ns` and `Ts`
        cases = [
            ("scintillation_attenuation_synthesis", {}),
            ("rain_attenuation_synthesis", {"lat": lat, "lon": lon, "f": f, "el": el, "hs": hs}),
            ("cloud_liquid_water_synthesis", {"lat": lat, "lon": lon}),
            ("integrated_water_vapour_synthesis", {"lat": lat, "lon": lon}),
            ("total_attenuation_synthesis", {"lat": lat, "lon": lon, "f": f, "el": el, "p": p, "D": D}),
        ]

        models.itu1853.change_version(1)
        for fname, kwargs in cases:
            expected = synthesize(fname, Ns=Ns, Ts=1, **kwargs)
            for Ts in (1.0, 1 * itur.u.s, np.int64(1)):
                np.testing.assert_array_equal(
                    synthesize(fname, Ns=Ns, Ts=Ts, **kwargs), expected, err_msg=f"{fname} disagrees for Ts={Ts!r}"
                )
            # `Ns` gets the same treatment
            np.testing.assert_array_equal(
                synthesize(fname, Ns=float(Ns), Ts=1, **kwargs), expected, err_msg=f"{fname} disagrees for a float Ns"
            )

        # A sampling interval that is not a whole number of samples is
        # rejected up front rather than deep inside numpy
        with self.assertRaises(ValueError):
            models.itu1853.scintillation_attenuation_synthesis(Ns=Ns, Ts=1.5)
        with self.assertRaises(ValueError):
            models.itu1853.scintillation_attenuation_synthesis(Ns=Ns, Ts=np.array([1, 2]))
        with self.assertRaises(ValueError):
            models.itu1853.scintillation_attenuation_synthesis(Ns=0)
        with self.assertRaises(ValueError):
            models.itu1853.scintillation_attenuation_synthesis(Ns=Ns, Ts=0)
        with self.assertRaises(ValueError):
            models.itu1853.scintillation_attenuation_synthesis(Ns=Ns, f_c=0)

    def test_scintillation_synthesis_statistics_and_spectrum(self):
        from scipy.signal import welch

        models.itu1853.change_version(1)
        models.itu1853.set_seed(42)
        sci = models.itu1853.scintillation_attenuation_synthesis(Ns=50000, f_c=0.1, Ts=1)
        self.assertEqual(sci.unit, itur.u.dimensionless_unscaled)
        self.assertEqual(len(sci), 50000)
        self.assertLess(abs(np.mean(sci.value)), 0.05)
        self.assertAlmostEqual(np.std(sci.value), 1.0, delta=0.05)

        # High-frequency PSD roll-off must match f^(-8/3) (~ -2.667)
        freqs, psd = welch(sci.value, fs=1.0, nperseg=4096)
        mask = (freqs >= 0.15) & (freqs <= 0.45)
        slope = np.polyfit(np.log10(freqs[mask]), np.log10(psd[mask]), 1)[0]
        self.assertAlmostEqual(slope, -8.0 / 3.0, delta=0.25)

        # Verify Ts > 1 scales frequency axis properly and accepts Quantity f_c
        models.itu1853.set_seed(123)
        sci_ts2 = models.itu1853.scintillation_attenuation_synthesis(Ns=50000, f_c=100 * itur.u.mHz, Ts=2)
        self.assertAlmostEqual(np.std(sci_ts2.value), 1.0, delta=0.05)
        freqs2, psd2 = welch(sci_ts2.value, fs=0.5, nperseg=4096)
        mask2 = (freqs2 >= 0.13) & (freqs2 <= 0.23)
        slope2 = np.polyfit(np.log10(freqs2[mask2]), np.log10(psd2[mask2]), 1)[0]
        self.assertAlmostEqual(slope2, -8.0 / 3.0, delta=0.3)

    def test_water_vapour_synthesis_weibull_inversion(self):
        # For G_v = 0 (n = zeros), Q(0) = 0.5, so V = lambda * (-ln(0.5))^(1/k)
        models.itu1853.change_version(1)
        lat, lon = 40.4, -3.7
        kappa, lambd = models.itu1853._ITU1853_1.integrated_water_vapour_coefficients(lat, np.mod(lon, 360))
        V = models.itu1853.integrated_water_vapour_synthesis(lat, lon, Ns=10, n=np.zeros(10))
        expected = lambd * (-np.log(0.5)) ** (1.0 / kappa)
        np.testing.assert_allclose(V.value, expected, rtol=1e-12)

    def test_total_attenuation_synthesis_physics_and_units(self):
        models.itu1853.change_version(1)
        lat, lon = 40.4, -3.7
        f = 20 * itur.u.GHz
        p = 1.0
        D = 1.0 * itur.u.m
        hs = 0.5 * itur.u.km
        Ns = 2000

        models.itu1853.set_seed(42)
        Ag_30, Ac_30, Ar_30, As_30, A_30 = models.itu1853.total_attenuation_synthesis(
            lat, lon, f, el=30, p=p, D=D, Ns=Ns, hs=hs, return_contributions=True
        )

        models.itu1853.set_seed(42)
        Ag_90, _Ac_90, _Ar_90, _As_90, _A_90 = models.itu1853.total_attenuation_synthesis(
            lat, lon, f, el=90, p=p, D=D, Ns=Ns, hs=hs, return_contributions=True
        )

        # Gaseous attenuation (Ao + Av) must scale exactly as 1 / sin(el)
        np.testing.assert_allclose(Ag_30.value / Ag_90.value, 1.0 / np.sin(np.deg2rad(30)), rtol=1e-10)
        # Total equals sum of contributions
        np.testing.assert_allclose(A_30.value, (Ag_30 + Ac_30 + Ar_30 + As_30).value, rtol=1e-12)
        # Scintillation std must be physically realistic (not ~1e-5 or 10x)
        std_as = np.std(As_30.value)
        self.assertGreater(std_as, 0.02)
        self.assertLess(std_as, 0.5)

        # Passing H explicitly uses Tm in deg C (not Kelvin ~288 C)
        models.itu1853.set_seed(42)
        _, _, _, As_H, _ = models.itu1853.total_attenuation_synthesis(
            lat, lon, f, el=30, p=p, D=D, Ns=Ns, hs=hs, H=70, return_contributions=True
        )
        self.assertLess(np.std(As_H.value), 1.0)
        self.assertGreater(np.std(As_H.value), 0.02)

    def test_av_forwarding_fc_validation_and_cloud_unit_1853(self):
        models.itu1853.change_version(1)
        lat, lon = 40.4, -3.7

        # Non-finite f_c must raise ValueError
        for bad_fc in (np.nan, np.inf, -np.inf):
            with self.assertRaises(ValueError):
                models.itu1853.scintillation_attenuation_synthesis(Ns=10, f_c=bad_fc)

        # cloud_liquid_water_synthesis returns kg/m^2 and works directly with
        # itu840.cloud_attenuation(..., Lred=L)
        models.itu1853.set_seed(42)
        L = models.itu1853.cloud_liquid_water_synthesis(lat, lon, Ns=20)
        self.assertEqual(L.unit, itur.u.kg / itur.u.m**2)
        Ac = models.itu840.cloud_attenuation(lat, lon, 30, 20, 1, Lred=L)
        self.assertEqual(Ac.unit, itur.u.dB)
        self.assertEqual(len(Ac), 20)

        # total_attenuation_synthesis must forward P=Pd, rho, Tm to Av so Ag
        # does not depend on p or emit P.836 warnings for p < 0.1%
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            models.itu1853.set_seed(42)
            Ag_low_p, _, _, _, _ = models.itu1853.total_attenuation_synthesis(
                lat, lon, 20, 30, p=0.05, D=1, Ns=200, hs=0.65, return_contributions=True
            )
            p836_warnings = [x for x in w if "P.836" in str(x.message)]
            self.assertEqual(len(p836_warnings), 0)

        models.itu1853.set_seed(42)
        Ag_mid_p, _, _, _, _ = models.itu1853.total_attenuation_synthesis(
            lat, lon, 20, 30, p=50.0, D=1, Ns=200, hs=0.65, return_contributions=True
        )
        np.testing.assert_allclose(Ag_low_p.value, Ag_mid_p.value, rtol=1e-12)

        # User-supplied rho is forwarded into Av (not ignored)
        models.itu1853.set_seed(42)
        Ag_dry, _, _, _, _ = models.itu1853.total_attenuation_synthesis(
            lat, lon, 20, 30, p=1.0, D=1, Ns=200, hs=0.65, rho=2.0, return_contributions=True
        )
        models.itu1853.set_seed(42)
        Ag_wet, _, _, _, _ = models.itu1853.total_attenuation_synthesis(
            lat, lon, 20, 30, p=1.0, D=1, Ns=200, hs=0.65, rho=20.0, return_contributions=True
        )
        self.assertGreater(np.mean(Ag_wet.value), np.mean(Ag_dry.value))

    def test_rain_wet_climate_ts_length_and_cloud_tail_1853(self):
        models.itu1853.change_version(1)
        # High-rain site (P_rain > 10%) must not trigger P.618 p > 5% warning
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            models.itu1853.set_seed(42)
            Ar = models.itu1853.rain_attenuation_synthesis(-66.0, -66.0, 20.0, 30.0, 0.1, Ns=500, Ts=10)
            p618_warns = [x for x in w if "P.618" in str(x.message)]
            self.assertEqual(len(p618_warns), 0)
        self.assertEqual(len(Ar), 500)
        self.assertTrue(np.all(np.isfinite(Ar.value)))

        # Ts > 1 produces exact requested length Ns without huge allocations
        models.itu1853.set_seed(42)
        L_ts = models.itu1853.cloud_liquid_water_synthesis(40.4, -3.7, Ns=300, Ts=60)
        V_ts = models.itu1853.integrated_water_vapour_synthesis(40.4, -3.7, Ns=300, Ts=300)
        self.assertEqual(len(L_ts), 300)
        self.assertEqual(len(V_ts), 300)
        self.assertTrue(np.all(np.isfinite(L_ts.value)))
        self.assertTrue(np.all(np.isfinite(V_ts.value)))

        # Extreme positive Gaussian tail in cloud_liquid_water_synthesis stays finite
        L_ext = models.itu1853.cloud_liquid_water_synthesis(40.4, -3.7, Ns=1, n=np.full(5, 100.0))
        self.assertTrue(np.all(np.isfinite(L_ext.value)))

    def test_zero_low_rain_cloud_edge_cases_and_v0_not_implemented(self):
        models.itu1853.change_version(1)
        # Zero rain probability (P_rain <= 0) returns zeros
        Ar_zero = models.itu1853.rain_attenuation_synthesis(-85.0, 37.2, 20.0, 30.0, 0.1, Ns=25)
        self.assertEqual(len(Ar_zero), 25)
        np.testing.assert_array_equal(Ar_zero.value, np.zeros(25))

        # Very low rain probability (0 < P_rain < 0.0002) uses p_low grid
        # and returns zeros if fewer than 2 positive attenuation points
        Ar_low = models.itu1853.rain_attenuation_synthesis(-89.0, -180.0, 4.0, 80.0, 0.1, Ns=20)
        self.assertEqual(len(Ar_low), 20)
        np.testing.assert_array_equal(Ar_low.value, np.zeros(20))

        # Cloud liquid water synthesis with NaN/zero parameters returns zeros
        L_zero = models.itu1853.cloud_liquid_water_synthesis(-89.0, -180.0, Ns=15)
        self.assertEqual(len(L_zero), 15)
        np.testing.assert_array_equal(L_zero.value, np.zeros(15))

        # Total attenuation synthesis with rainy/cloudy site exercises Ac
        # interpolation when Ar > 0 and L > 1
        models.itu1853.set_seed(7)
        A_tot = models.itu1853.total_attenuation_synthesis(-66.0, -66.0, 30.0, 30.0, p=1.0, D=1.0, Ns=5000, hs=0.1)
        self.assertEqual(len(A_tot), 5000)
        self.assertTrue(np.all(np.isfinite(A_tot.value)))

        # Version 0 raises NotImplementedError for cloud, water vapour, total
        models.itu1853.change_version(0)
        with self.assertRaises(NotImplementedError):
            models.itu1853.cloud_liquid_water_synthesis(40.4, -3.7, Ns=10)
        with self.assertRaises(NotImplementedError):
            models.itu1853.integrated_water_vapour_synthesis(40.4, -3.7, Ns=10)
        with self.assertRaises(NotImplementedError):
            models.itu1853.total_attenuation_synthesis(40.4, -3.7, 20.0, 30.0, p=1.0, D=1.0, Ns=10)

    def test_p1853_2_integral_maps_and_oxygen(self):
        models.itu1853.change_version(2)

        # Exact grid points from official ITU-R P.1853-2 P_Annual.TXT and WV_Annual.TXT
        p_00 = models.itu1853.annual_mean_surface_pressure(0.0, 0.0)
        wv_00 = models.itu1853.annual_mean_water_vapour_density(0.0, 0.0)
        p_450 = models.itu1853.annual_mean_surface_pressure(45.0, 0.0)
        wv_450 = models.itu1853.annual_mean_water_vapour_density(45.0, 0.0)

        self.assertEqual(p_00.unit, itur.u.hPa)
        self.assertEqual(wv_00.unit, itur.u.g / itur.u.m**3)
        self.assertAlmostEqual(p_00.value, 1011.964, places=3)
        self.assertAlmostEqual(wv_00.value, 19.616, places=3)
        self.assertAlmostEqual(p_450.value, 1009.17, places=2)
        self.assertAlmostEqual(wv_450.value, 9.12, places=2)

        # Negative and [0, 360) longitudes agree identically
        p_neg = models.itu1853.annual_mean_surface_pressure(40.5, -60.0)
        p_pos = models.itu1853.annual_mean_surface_pressure(40.5, 300.0)
        self.assertAlmostEqual(p_neg.value, p_pos.value, places=6)

        # Vectorized query returns matching shape
        lats = np.array([0.0, 45.0])
        lons = np.array([0.0, 0.0])
        p_vec = models.itu1853.annual_mean_surface_pressure(lats, lons)
        self.assertEqual(p_vec.shape, (2,))
        np.testing.assert_allclose(p_vec.value, [1011.964, 1009.17], atol=1e-2)

        # Oxygen attenuation scales exactly as 1 / sin(el)
        ao_30 = models.itu1853.oxygen_attenuation(40.4, -3.7, 20.0, 30.0)
        ao_90 = models.itu1853.oxygen_attenuation(40.4, -3.7, 20.0, 90.0)
        self.assertEqual(ao_30.unit, itur.u.dB)
        self.assertAlmostEqual(ao_30.value / ao_90.value, 1.0 / np.sin(np.deg2rad(30.0)), places=10)
        self.assertGreater(ao_90.value, 0.0)

    def test_p1853_2_water_vapour_and_cloud_synthesis(self):
        models.itu1853.change_version(2)
        lat, lon, f, el = 40.4, -3.7, 22.0, 35.0

        # Exact Weibull inversion at G_wv = 0 (n = zeros): Q(0) = 0.5 -> A_WV = lam * (-ln 0.5)^(1/k)
        k_wv, lam_wv = models.itu1853._ITU1853_2._water_vapour_attenuation_coefficients(lat, np.mod(lon, 360), f, el)
        a_wv = models.itu1853.water_vapour_attenuation_synthesis(lat, lon, f, el, Ns=8, n=np.zeros(8))
        expected = lam_wv * (-np.log(0.5)) ** (1.0 / k_wv)
        self.assertEqual(a_wv.unit, itur.u.dB)
        np.testing.assert_allclose(a_wv.value, expected, rtol=1e-12)

        # Cloud attenuation equals (Kl / sin(el)) * L for identical driving noise
        n_test = np.concatenate([np.full(10, -200.0), np.full(20, 400.0)])
        a_c = models.itu1853.cloud_attenuation_synthesis(lat, lon, f, el, Ns=30, n=n_test)
        l_c = models.itu1853.cloud_liquid_water_synthesis(lat, lon, Ns=30, n=n_test)
        kl = float(models.itu840.specific_attenuation_coefficients(f, 273.15))
        self.assertEqual(a_c.unit, itur.u.dB)
        np.testing.assert_allclose(a_c.value, l_c.value * (kl / np.sin(np.deg2rad(el))), rtol=1e-10)
        self.assertTrue(np.all(a_c.value[:10] == 0.0))
        self.assertTrue(np.all(a_c.value[-5:] > 0.0))

    def test_p1853_2_rain_and_terrestrial_rain_synthesis(self):
        models.itu1853.change_version(2)
        lat, lon = 40.4, -3.7
        n_high = np.full(30, 200.0)
        n_low = np.full(30, -200.0)

        # Slant-path conditioned log-normal rain
        ar_high = models.itu1853.rain_attenuation_synthesis(lat, lon, 20.0, 35.0, None, Ns=30, n=n_high)
        ar_low = models.itu1853.rain_attenuation_synthesis(lat, lon, 20.0, 35.0, None, Ns=30, n=n_low)
        self.assertEqual(ar_high.unit, itur.u.dB)
        self.assertTrue(np.all(ar_low.value == 0.0))
        self.assertTrue(np.all(ar_high.value > 0.0))

        # Annex 3 terrestrial rain synthesis
        ar_terr_short = models.itu1853.terrestrial_rain_attenuation_synthesis(
            lat, lon, 5.0 * itur.u.km, 20.0, 0.5, Ns=30, R001=35.0, n=n_high
        )
        ar_terr_long = models.itu1853.terrestrial_rain_attenuation_synthesis(
            lat, lon, 15.0 * itur.u.km, 20.0, 0.5, Ns=30, R001=35.0, n=n_high
        )
        self.assertEqual(ar_terr_short.unit, itur.u.dB)
        self.assertTrue(np.all(ar_terr_long.value > ar_terr_short.value))
        ar_terr_zero = models.itu1853.terrestrial_rain_attenuation_synthesis(-85.0, 37.2, 5.0, 20.0, 0.5, Ns=10, n=n_high[:10])
        np.testing.assert_array_equal(ar_terr_zero.value, np.zeros(10))

    def test_p1853_2_multi_site_correlation_matrix(self):
        models.itu1853.change_version(2)
        D = np.array([[0.0, 10.0, 100.0], [10.0, 0.0, 90.0], [100.0, 90.0, 0.0]])

        for comp in ("water_vapour", "cloud", "rain"):
            rn, C = models.itu1853.multi_site_correlation_matrix(D, component=comp, Ts=1)
            self.assertEqual(rn.shape, (3, 3))
            self.assertEqual(C.shape, (3, 3))
            np.testing.assert_allclose(np.diag(rn), 1.0, atol=1e-12)
            np.testing.assert_allclose(rn, rn.T, atol=1e-12)
            np.testing.assert_allclose(C @ C.T, rn, atol=1e-12)
            np.testing.assert_allclose(np.triu(C, k=1), 0.0, atol=1e-12)
            # Closer sites are more correlated than distant sites
            self.assertGreater(rn[0, 1], rn[0, 2])
            self.assertGreater(rn[0, 2], 0.0)

        # Quantity distances in meters match km
        rn_km, _ = models.itu1853.multi_site_correlation_matrix(D, component="water_vapour")
        rn_m, _ = models.itu1853.multi_site_correlation_matrix(D * 1000.0 * itur.u.m, component="water_vapour")
        np.testing.assert_allclose(rn_km, rn_m, rtol=1e-12)
        expected_wv_10 = 0.29 * np.exp(-10.0 / 38.0) + 0.71 * np.exp(-10.0 / 900.0)
        self.assertAlmostEqual(rn_km[0, 1], expected_wv_10, places=10)

        with self.assertRaises(ValueError):
            models.itu1853.multi_site_correlation_matrix(np.zeros((2, 3)))
        with self.assertRaises(ValueError):
            models.itu1853.multi_site_correlation_matrix(D, component="invalid")

    def test_p1853_2_total_attenuation_and_v1_not_implemented(self):
        models.itu1853.change_version(2)
        lat, lon, f, el = -66.0, -66.0, 20.0, 30.0
        models.itu1853.set_seed(7)
        Ag, Ac, Ar, As, A = models.itu1853.total_attenuation_synthesis(
            lat, lon, f, el, p=1.0, D=1.0, Ns=500, Ts=1, hs=0.1, return_contributions=True
        )
        self.assertEqual(len(A), 500)
        np.testing.assert_allclose(A.value, (Ag + Ac + Ar + As).value, rtol=1e-12)
        # During rain events, cloud attenuation is capped at Kl / sin(el) per Annex 2 Step SS_TOT_6
        kl_cap = float(models.itu840.specific_attenuation_coefficients(f, 273.15)) / np.sin(np.deg2rad(el))
        rainy = Ar.value > 0.0
        if np.any(rainy):
            self.assertLessEqual(float(np.max(Ac.value[rainy])), kl_cap + 1e-12)

        # Older versions raise NotImplementedError for v2-only methods
        for old_ver in (1, 0):
            models.itu1853.change_version(old_ver)
            with self.assertRaises(NotImplementedError):
                models.itu1853.annual_mean_surface_pressure(40.4, -3.7)
            with self.assertRaises(NotImplementedError):
                models.itu1853.annual_mean_water_vapour_density(40.4, -3.7)
            with self.assertRaises(NotImplementedError):
                models.itu1853.oxygen_attenuation(40.4, -3.7, 20.0, 35.0)
            with self.assertRaises(NotImplementedError):
                models.itu1853.water_vapour_attenuation_synthesis(40.4, -3.7, 20.0, 35.0, Ns=10)
            with self.assertRaises(NotImplementedError):
                models.itu1853.cloud_attenuation_synthesis(40.4, -3.7, 20.0, 35.0, Ns=10)
            with self.assertRaises(NotImplementedError):
                models.itu1853.terrestrial_rain_attenuation_synthesis(40.4, -3.7, 5.0, 20.0, 0.5, Ns=10)
            with self.assertRaises(NotImplementedError):
                models.itu1853.multi_site_correlation_matrix(np.zeros((2, 2)))

    def test_set_seed_uses_local_generator(self):
        """set_seed should be reproducible without mutating NumPy's global legacy RNG."""
        before_state = np.random.get_state()  # noqa: NPY002

        models.itu1853.set_seed(12345)
        s1 = models.itu1853.scintillation_attenuation_synthesis(Ns=200, f_c=0.1, Ts=1)

        models.itu1853.set_seed(12345)
        s2 = models.itu1853.scintillation_attenuation_synthesis(Ns=200, f_c=0.1, Ts=1)
        np.testing.assert_array_equal(s1, s2)

        models.itu1853.set_seed(np.random.default_rng(12345))
        s3 = models.itu1853.scintillation_attenuation_synthesis(Ns=200, f_c=0.1, Ts=1)
        np.testing.assert_array_equal(s1, s3)

        after_state = np.random.get_state()  # noqa: NPY002
        self.assertEqual(before_state[0], after_state[0])
        np.testing.assert_array_equal(before_state[1], after_state[1])
        self.assertEqual(before_state[2:], after_state[2:])


@pytest.fixture(autouse=True)
def _restore_itu1853_version():
    prev = models.itu1853.get_version()
    yield
    models.itu1853.change_version(prev)


# 1. annual_mean_surface_pressure & annual_mean_water_vapour_density with Astropy Quantities
@pytest.mark.parametrize(
    "func_name",
    ["annual_mean_surface_pressure", "annual_mean_water_vapour_density"],
)
def test_annual_mean_maps_accept_astropy_quantities(func_name):
    models.itu1853.change_version(2)
    func = getattr(models.itu1853, func_name)

    expected = func(40.0, -3.0)
    got_deg = func(40.0 * u.deg, -3.0 * u.deg)
    got_rad = func(np.deg2rad(40.0) * u.rad, np.deg2rad(-3.0) * u.rad)

    assert got_deg.unit == expected.unit
    assert got_rad.unit == expected.unit
    np.testing.assert_allclose(got_deg.value, expected.value, rtol=1e-12)
    np.testing.assert_allclose(got_rad.value, expected.value, rtol=1e-12)

    with pytest.raises(u.UnitConversionError):
        func(40.0 * u.m, -3.0 * u.deg)


# 2. multi_site_correlation_matrix cloud short-distance positive definiteness
@pytest.mark.parametrize("ts", [1, 10, 60, 100])
def test_multi_site_correlation_matrix_cloud_short_distance_pd(ts):
    models.itu1853.change_version(2)
    D_2 = np.array([[0.0, 0.001], [0.001, 0.0]])
    rn, C = models.itu1853.multi_site_correlation_matrix(D_2, component="cloud", Ts=ts)
    assert np.all(np.isfinite(rn))
    assert np.all(np.isfinite(C))
    np.testing.assert_allclose(np.diag(rn), 1.0, atol=1e-12)
    np.testing.assert_allclose(C @ C.T, rn, atol=1e-12)

    # 3 closely spaced collinear sites remain strictly PD as well
    D_3 = np.array([[0.0, 0.001, 0.002], [0.001, 0.0, 0.001], [0.002, 0.001, 0.0]])
    rn3, C3 = models.itu1853.multi_site_correlation_matrix(D_3, component="cloud", Ts=ts)
    assert np.all(np.isfinite(C3))
    np.testing.assert_allclose(C3 @ C3.T, rn3, atol=1e-12)


# 3-5. multi_site_correlation_matrix input validation
def test_multi_site_correlation_matrix_rejects_asymmetric_d():
    models.itu1853.change_version(2)
    with pytest.raises(ValueError, match="symmetric"):
        models.itu1853.multi_site_correlation_matrix([[0.0, 5.0], [50.0, 0.0]])


@pytest.mark.parametrize("bad_val", [np.nan, np.inf, -np.inf])
def test_multi_site_correlation_matrix_rejects_non_finite_d(bad_val):
    models.itu1853.change_version(2)
    with pytest.raises(ValueError, match="finite"):
        models.itu1853.multi_site_correlation_matrix([[0.0, bad_val], [bad_val, 0.0]])


def test_multi_site_correlation_matrix_rejects_negative_d():
    models.itu1853.change_version(2)
    with pytest.raises(ValueError, match="non-negative") as exc_info:
        models.itu1853.multi_site_correlation_matrix([[0.0, -5.0], [-5.0, 0.0]])
    assert not isinstance(exc_info.value, np.linalg.LinAlgError)


# 6. oxygen_attenuation uses hs parameter without double-counting surface altitude
def test_oxygen_attenuation_uses_hs_parameter():
    models.itu1853.change_version(2)
    lat, lon, f, el = 40.4, -3.7, 20.0, 35.0
    ao_none = models.itu1853.oxygen_attenuation(lat, lon, f, el)
    h_surf = models.itu1511.topographic_altitude(lat, lon).to(u.km).value
    ao_surf = models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=h_surf)
    ao_0 = models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=0.0)
    ao_5 = models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=5.0)

    assert ao_5.value < ao_surf.value < ao_0.value
    np.testing.assert_allclose(ao_surf.value, ao_none.value, rtol=1e-12)

    # Explicit P uses P.676-12 Eq. (42) directly from sea level
    ao_p0 = models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=0.0, P=1013.25)
    ao_p5 = models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=5.0, P=1013.25)
    assert ao_p5.value < ao_p0.value

    with pytest.raises(ValueError, match="finite"):
        models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=np.nan)


# 7. oxygen_attenuation non-negative when P < e (Pd < 0)
def test_oxygen_attenuation_non_negative_when_p_less_than_e():
    models.itu1853.change_version(2)
    ao = models.itu1853.oxygen_attenuation(40.4, -3.7, 20.0, 35.0, P=10.0, rho=20.0)
    assert ao.unit == u.dB
    assert np.isfinite(ao.value)
    assert ao.value >= 0.0
    assert ao.value == 0.0


# 8. Slant-path functions reject invalid elevation angles (el <= 0, el > 90, NaN, Inf)
@pytest.mark.parametrize("bad_el", [0.0, -5.0, 91.0, np.nan, np.inf])
def test_v2_slant_path_functions_reject_invalid_el(bad_el):
    models.itu1853.change_version(2)
    with pytest.raises(ValueError, match="Elevation angle"):
        models.itu1853.oxygen_attenuation(40.4, -3.7, 20.0, bad_el)
    with pytest.raises(ValueError, match="Elevation angle"):
        models.itu1853.water_vapour_attenuation_synthesis(40.4, -3.7, 20.0, bad_el, Ns=4, n=np.zeros(4))
    with pytest.raises(ValueError, match="Elevation angle"):
        models.itu1853.cloud_attenuation_synthesis(40.4, -3.7, 20.0, bad_el, Ns=4, n=np.array([50.0, 50.0, 0.0, 0.0]))


def test_terrestrial_rain_still_allows_zero_el():
    models.itu1853.change_version(2)
    ar = models.itu1853.terrestrial_rain_attenuation_synthesis(40.4, -3.7, 5.0, 20.0, 0.0, Ns=5, R001=35.0, n=np.full(5, 10.0))
    assert np.all(np.isfinite(ar.value))


# 9. cloud_liquid_water_synthesis v1 finite on extreme Gaussian input
def test_cloud_liquid_water_synthesis_v1_extreme_spike_finite():
    models.itu1853.change_version(1)
    L = models.itu1853.cloud_liquid_water_synthesis(40.4, -3.7, Ns=2, n=np.array([1500.0, 2000.0]))
    assert L.unit == u.kg / u.m**2
    assert np.all(np.isfinite(L.value))
    assert np.all(L.value > 0.0)


# 10. rain_attenuation_synthesis v0/v1 finite and warning-free on extreme Gaussian input
@pytest.mark.parametrize("version", [0, 1])
def test_rain_attenuation_synthesis_v0_v1_extreme_spike_finite(version):
    models.itu1853.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ar = models.itu1853.rain_attenuation_synthesis(40.4, -3.7, 20.0, 35.0, 0.5, Ns=1, n=np.array([50000.0]))
    assert ar.unit == u.dB
    assert np.all(np.isfinite(ar.value))
    overflow_warnings = [w for w in caught if "overflow" in str(w.message).lower()]
    assert not overflow_warnings


# 11. _prepare_sample_count validation (inf, nan, bool, incompatible units, 0-d arrays)
@pytest.mark.parametrize("bad_count", [np.inf, -np.inf, np.nan])
def test_sample_count_rejects_non_finite_ns_and_ts(bad_count):
    models.itu1853.change_version(2)
    with pytest.raises(ValueError):
        models.itu1853.scintillation_attenuation_synthesis(Ns=bad_count, Ts=1)
    with pytest.raises(ValueError):
        models.itu1853.scintillation_attenuation_synthesis(Ns=10, Ts=bad_count)


@pytest.mark.parametrize("bad_count", [True, False, np.bool_(True), "5"])
def test_sample_count_rejects_invalid_types(bad_count):
    models.itu1853.change_version(2)
    with pytest.raises((TypeError, ValueError)):
        models.itu1853.scintillation_attenuation_synthesis(Ns=bad_count, Ts=1)
    with pytest.raises((TypeError, ValueError)):
        models.itu1853.scintillation_attenuation_synthesis(Ns=10, Ts=bad_count)


def test_ns_rejects_incompatible_unit_and_accepts_dimensionless():
    models.itu1853.change_version(2)
    with pytest.raises(u.UnitConversionError):
        models.itu1853.scintillation_attenuation_synthesis(Ns=5 * u.m, Ts=1)

    res_dim = models.itu1853.scintillation_attenuation_synthesis(Ns=5 * u.dimensionless_unscaled, Ts=1)
    assert len(res_dim) == 5

    res_0d = models.itu1853.scintillation_attenuation_synthesis(Ns=np.array(5), Ts=np.array(1))
    assert len(res_0d) == 5
