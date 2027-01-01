import numpy as np
from astropy import units as u

from itur import models

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation525(HermeticTestCase):
    MODEL_VERSIONS = {"itu525": 5}

    def setUp(self):
        super().setUp()
        self.versions = [5, 4, 3, 2, 1, 0]

    @staticmethod
    def test_all_functions_525():
        f = 10.0 * u.GHz
        d = 100.0 * u.km
        eirp = 100.0 * u.W
        sigma = 10.0 * u.m**2
        models.itu525.free_space_basic_transmission_loss(f, d)
        if models.itu525.get_version() >= 1:
            models.itu525.free_space_radar_loss(f, d, sigma)
        models.itu525.free_space_field_strength(eirp, d)
        models.itu525.free_space_power_flux_density(eirp, d)
        models.itu525.free_space_received_power(eirp, f, d)

    def test_525(self):
        for version in self.versions:
            models.itu525.change_version(version)
            self.test_all_functions_525()
            self.assertEqual(models.itu525.get_version(), version)

    def test_free_space_equations_units_and_identities(self):
        # Eq. (5) & Eq. (6): 1 GHz at 1 km -> 92.4478 dB (Eq. 6 practical constant: 92.4 dB)
        L_bf = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km)
        self.assertAlmostEqual(L_bf.value, 92.44778322, places=6)
        self.assertAlmostEqual(L_bf.value, 32.4 + 20.0 * np.log10(1000.0) + 20.0 * np.log10(1.0), delta=0.05)

        # Unit invariance: MHz/Hz and m/km produce identical results
        L_mhz_m = models.itu525.free_space_basic_transmission_loss(1000.0 * u.MHz, 1000.0 * u.m)
        self.assertAlmostEqual(L_bf.value, L_mhz_m.value, places=12)

        # Scaling: doubling distance or frequency adds 20*log10(2) dB
        L_2d = models.itu525.free_space_basic_transmission_loss(1.0, 2.0)
        self.assertAlmostEqual(L_2d.value - L_bf.value, 20.0 * np.log10(2.0), places=12)

        # Eq. (7): radar loss scales as 40*log10(d) and -10*log10(sigma)
        L_br = models.itu525.free_space_radar_loss(1.0 * u.GHz, 10.0 * u.km, 1.0 * u.m**2)
        eq7_approx = 103.4 + 20.0 * np.log10(1000.0) + 40.0 * np.log10(10.0) - 10.0 * np.log10(1.0)
        self.assertAlmostEqual(L_br.value, eq7_approx, delta=0.05)
        L_br_2d = models.itu525.free_space_radar_loss(1.0, 20.0, 10.0)
        self.assertAlmostEqual(L_br_2d.value - L_br.value, 40.0 * np.log10(2.0) - 10.0, places=12)

        # Eqs. (1)-(4) & (8)-(11) exact physical consistency
        eirp = 1.0 * u.kW
        d = 10.0 * u.km
        f = 12.0 * u.GHz
        e_field = models.itu525.free_space_field_strength(eirp, d)
        pfd = models.itu525.free_space_power_flux_density(eirp, d)
        p_r = models.itu525.free_space_received_power(eirp, f, d)
        L_bf_12 = models.itu525.free_space_basic_transmission_loss(f, d)

        # Eq. (2): e_mV/m = 173 * sqrt(p_kW) / d_km (~17.32 mV/m)
        self.assertAlmostEqual(e_field.to(u.mV / u.m).value, 173.20508076 * np.sqrt(1.0) / 10.0, places=6)
        # Eq. (3): s = e^2 / (120 * pi)
        self.assertAlmostEqual(pfd.to(u.W / u.m**2).value, (e_field.to(u.V / u.m).value ** 2) / (120.0 * np.pi), places=14)
        # Eq. (4)-(5): 10*log10(eirp / p_r) == L_bf
        self.assertAlmostEqual(10.0 * np.log10((eirp / p_r).to(u.dimensionless_unscaled).value), L_bf_12.value, places=11)

        # Vectorized broadcasting
        f_arr = np.array([1.0, 10.0, 30.0]) * u.GHz
        L_arr = models.itu525.free_space_basic_transmission_loss(f_arr, 35786.0 * u.km)
        self.assertEqual(L_arr.shape, (3,))

        # Domain validation errors
        with self.assertRaises(ValueError):
            models.itu525.free_space_basic_transmission_loss(0.0, 1.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_basic_transmission_loss(1.0, -5.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_radar_loss(1.0, 1.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_field_strength(-1.0, 1.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_power_flux_density(-1.0, 1.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_received_power(-1.0, 1.0, 1.0)

    def test_historical_versions_parity_and_constants(self):
        f = np.array([0.3, 1.0, 12.0]) * u.GHz
        d = 10.0 * u.km
        eirp = 500.0 * u.W
        sigma = 5.0 * u.m**2

        models.itu525.change_version(5)
        ref_lbf = models.itu525.free_space_basic_transmission_loss(f, d).value
        ref_lbr = models.itu525.free_space_radar_loss(f, d, sigma).value
        ref_e = models.itu525.free_space_field_strength(eirp, d).value
        ref_s = models.itu525.free_space_power_flux_density(eirp, d).value
        ref_pr = models.itu525.free_space_received_power(eirp, f, d).value

        # P.525-4 (2019-08), P.525-3 (2016-11), and P.525-2 (1994-08): exact mathematical parity with P.525-5
        for ver in (4, 3, 2):
            models.itu525.change_version(ver)
            self.assertEqual(models.itu525.get_version(), ver)
            np.testing.assert_allclose(
                models.itu525.free_space_basic_transmission_loss(f, d).value, ref_lbf, rtol=0, atol=1e-14
            )
            np.testing.assert_allclose(models.itu525.free_space_radar_loss(f, d, sigma).value, ref_lbr, rtol=0, atol=1e-14)
            np.testing.assert_allclose(models.itu525.free_space_field_strength(eirp, d).value, ref_e, rtol=0, atol=1e-14)
            np.testing.assert_allclose(models.itu525.free_space_power_flux_density(eirp, d).value, ref_s, rtol=0, atol=1e-14)
            np.testing.assert_allclose(models.itu525.free_space_received_power(eirp, f, d).value, ref_pr, rtol=0, atol=1e-14)
            # Eq. (4) printed constant 32.4 and Eq. (6) constant 103.4
            lbf_1_1 = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km).value
            self.assertAlmostEqual(lbf_1_1, 32.4 + 20.0 * np.log10(1000.0), delta=0.05)
            lbr_1_10 = models.itu525.free_space_radar_loss(1.0 * u.GHz, 10.0 * u.km, 1.0 * u.m**2).value
            self.assertAlmostEqual(lbr_1_10, 103.4 + 20.0 * np.log10(1000.0) + 40.0 * np.log10(10.0), delta=0.05)

        # P.525-1 (1982-07, CCIR Rec. 525-1): introduced §3 radar loss; exact primary Eq. (3) parity
        models.itu525.change_version(1)
        self.assertEqual(models.itu525.get_version(), 1)
        np.testing.assert_allclose(models.itu525.free_space_basic_transmission_loss(f, d).value, ref_lbf, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_radar_loss(f, d, sigma).value, ref_lbr, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_field_strength(eirp, d).value, ref_e, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_power_flux_density(eirp, d).value, ref_s, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_received_power(eirp, f, d).value, ref_pr, rtol=0, atol=1e-14)
        # Eq. (4) printed constant 32.5 (within 0.06 dB of exact 32.4478) and Eq. (6) constant 103.4
        lbf_1_1 = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km).value
        self.assertAlmostEqual(lbf_1_1, 32.5 + 20.0 * np.log10(1000.0), delta=0.06)
        lbr_1_10 = models.itu525.free_space_radar_loss(1.0 * u.GHz, 10.0 * u.km, 1.0 * u.m**2).value
        self.assertAlmostEqual(lbr_1_10, 103.4 + 20.0 * np.log10(1000.0) + 40.0 * np.log10(10.0), delta=0.05)

        # P.525-0 (1978-07, CCIR Rec. 525): no §3 radar equation; exact primary Eq. (3) parity for other 4 functions
        models.itu525.change_version(0)
        self.assertEqual(models.itu525.get_version(), 0)
        np.testing.assert_allclose(models.itu525.free_space_basic_transmission_loss(f, d).value, ref_lbf, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_field_strength(eirp, d).value, ref_e, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_power_flux_density(eirp, d).value, ref_s, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_received_power(eirp, f, d).value, ref_pr, rtol=0, atol=1e-14)
        # Eq. (4) printed constant 32.45 (within 0.005 dB of exact 32.4478)
        lbf_1_1 = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km).value
        self.assertAlmostEqual(lbf_1_1, 32.45 + 20.0 * np.log10(1000.0), delta=0.005)
        # Radar free-space loss was not defined in P.525-0 (introduced in P.525-1)
        with self.assertRaises(NotImplementedError):
            models.itu525.free_space_radar_loss(f, d, sigma)
