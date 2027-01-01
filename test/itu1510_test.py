import numpy as np

import itur
from itur import models

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation1510(HermeticTestCase):
    MODEL_VERSIONS = {"itu1510": 1}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1]

    @staticmethod
    def test_all_functions_1510():
        lat = 51
        lon = -63

        models.itu1510.surface_mean_temperature(lat, lon)
        models.itu1510.surface_mean_temperature([lat, lat], [lon, lon])

        if models.itu1510.get_version() == 1:
            for m in range(1, 13):
                models.itu1510.surface_month_mean_temperature(lat, lon, m)
                models.itu1510.surface_month_mean_temperature([lat, lat], [lon, lon], m)
                models.itu1510.surface_month_mean_temperature([lat, lat], [lon, lon], [m, m])

    def test_1510(self):
        for version in self.versions:
            models.itu1510.change_version(version)
            self.test_all_functions_1510()
            self.assertEqual(models.itu1510.get_version(), version)

    def test_v0_bilinear_quantity_broadcast_and_month_validation(self):
        # P.1510-0 uses bilinear interpolation (no +39.8 K bicubic boundary blowup)
        models.itu1510.change_version(0)
        t_pole = models.itu1510.surface_mean_temperature(89.5, 0.5)
        self.assertAlmostEqual(t_pole.value, 258.7667, places=3)
        t_lon = models.itu1510.surface_mean_temperature(51.5, -0.14)
        self.assertAlmostEqual(t_lon.value, 282.7240, places=3)
        self.assertTrue(np.isnan(models.itu1510.surface_mean_temperature(np.nan, 0.0).value))

        # Quantity angles and scalar+array broadcasting
        models.itu1510.change_version(1)
        t_ref = models.itu1510.surface_mean_temperature(45.0, 90.0)
        t_deg = models.itu1510.surface_mean_temperature(45.0 * itur.u.deg, 90.0 * itur.u.deg)
        t_rad = models.itu1510.surface_mean_temperature((np.pi / 4) * itur.u.rad, (np.pi / 2) * itur.u.rad)
        self.assertAlmostEqual(t_deg.value, t_ref.value, places=10)
        self.assertAlmostEqual(t_rad.value, t_ref.value, places=10)

        t_mix = models.itu1510.surface_mean_temperature(51.5, np.array([-0.14, 12.49]))
        self.assertEqual(t_mix.shape, (2,))

        # Out-of-range integer month index m raises ValueError
        for bad_m in (0, 13, -1, np.int64(0), np.int64(13)):
            with self.assertRaises(ValueError):
                models.itu1510.surface_month_mean_temperature(51.5, -0.14, bad_m)

        # Invalid-type month index m raises TypeError (including bool/float/str/None)
        for bad_m in (1.5, True, False, np.bool_(True), "1", None):
            with self.assertRaises(TypeError):
                models.itu1510.surface_month_mean_temperature(51.5, -0.14, bad_m)

    def test_v0_month_not_implemented_and_scalar_lat_array_lon(self):
        # _ITU1510_1_.surface_mean_temperature direct call
        inst1 = models.itu1510._ITU1510_1_()
        t_dir = inst1.surface_mean_temperature(np.array([51.5]), np.array([-0.14]))
        self.assertEqual(t_dir.shape, (1,))

        # Scalar lat + array lon in surface_month_mean_temperature
        t_mix = models.itu1510.surface_month_mean_temperature(51.5, np.array([-0.14, 12.49]), 1)
        self.assertEqual(t_mix.shape, (2,))

        # P.1510-0 raises NotImplementedError for monthly mean temperature
        models.itu1510.change_version(0)
        with self.assertRaises(NotImplementedError):
            models.itu1510.surface_month_mean_temperature(51.5, -0.14, 1)
