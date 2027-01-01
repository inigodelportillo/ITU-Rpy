import numpy as np

import itur
from itur import models

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation1511(HermeticTestCase):
    MODEL_VERSIONS = {"itu1511": 3}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2, 3]

    @staticmethod
    def test_all_functions_1511():
        lat = 51
        lon = -63

        models.itu1511.topographic_altitude(lat, lon)
        models.itu1511.topographic_altitude([lat, lat], [lon, lon])
        if models.itu1511.get_version() >= 2:
            models.itu1511.wgs84_geoid_undulation(lat, lon)
            models.itu1511.wgs84_geoid_undulation([lat, lat], [lon, lon])

    def test_1511(self):

        for version in self.versions:
            models.itu1511.change_version(version)
            self.test_all_functions_1511()
            self.assertEqual(models.itu1511.get_version(), version)

    def test_below_sea_level_and_ocean_not_clamped(self):
        models.itu1511.change_version(3)
        # Dead Sea (31.5, 35.5) is ~-0.451 km (previously clamped to 1e-9 km)
        h_dead_sea = models.itu1511.topographic_altitude(31.5, 35.5)
        self.assertEqual(h_dead_sea.unit, itur.u.km)
        self.assertLess(h_dead_sea.value, -0.3)
        self.assertAlmostEqual(h_dead_sea.value, -0.451047, places=4)

        # Open ocean is exactly 0.0 km (not 1e-9 km)
        h_ocean = models.itu1511.topographic_altitude(0.0, -30.0)
        self.assertEqual(h_ocean.value, 0.0)

    def test_poles_antimeridian_quantity_and_broadcasting(self):
        models.itu1511.change_version(3)
        # Poles and antimeridian wrap cleanly
        for lat, lon in [(90.0, 0.0), (-90.0, 0.0), (0.0, 180.0), (0.0, -180.0)]:
            h = models.itu1511.topographic_altitude(lat, lon)
            g = models.itu1511.wgs84_geoid_undulation(lat, lon)
            self.assertTrue(np.isfinite(h.value))
            self.assertTrue(np.isfinite(g.value))
        self.assertAlmostEqual(
            models.itu1511.topographic_altitude(10.0, 180.0).value,
            models.itu1511.topographic_altitude(10.0, -180.0).value,
            places=10,
        )

        # Quantity angles and scalar+array broadcasting
        h_ref = models.itu1511.topographic_altitude(51.5, -0.14)
        h_q = models.itu1511.topographic_altitude(51.5 * itur.u.deg, -0.14 * itur.u.deg)
        self.assertAlmostEqual(h_q.value, h_ref.value, places=10)

        h_bcast = models.itu1511.topographic_altitude(51.5, [-0.14, 12.49])
        self.assertEqual(len(h_bcast), 2)
        self.assertAlmostEqual(h_bcast.value[0], h_ref.value, places=10)

        # Out-of-bounds latitudes (including polar padding band) & NaN/Inf return NaN
        for bad_lat, bad_lon in [
            (91.0, 0.0),
            (-91.0, 0.0),
            (-90.1, 0.0),
            (90.1, 0.0),
            (np.nan, 0.0),
            (0.0, np.nan),
            (51.5, np.inf),
        ]:
            self.assertTrue(np.isnan(models.itu1511.topographic_altitude(bad_lat, bad_lon).value))
            self.assertTrue(np.isnan(models.itu1511.wgs84_geoid_undulation(bad_lat, bad_lon).value))
