import numpy as np
import pytest
from astropy import units as u

import itur
from itur import models
from itur.models import itu839

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation839(HermeticTestCase):
    MODEL_VERSIONS = {"itu839": 4}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2, 3, 4]

    @staticmethod
    def test_all_functions_839():
        lat = 51
        lon = -63

        models.itu839.isoterm_0(lat, lon)
        models.itu839.isoterm_0([lat, lat], [lon, lon])

        models.itu839.rain_height(lat, lon)
        models.itu839.rain_height([lat, lat], [lon, lon])

    def test_839(self):

        for version in self.versions:
            models.itu839.change_version(version)
            self.test_all_functions_839()
            self.assertEqual(models.itu839.get_version(), version)

    def test_v0_analytical_and_diff_from_v1_v2(self):
        # P.839-0 metadata (CCIR Rec. 839, 1992-03)
        models.itu839.change_version(0)
        self.assertEqual(models.itu839.get_version(), 0)
        inst = getattr(models.itu839, "__model").instance
        self.assertEqual(inst.year, 1992)
        self.assertEqual(inst.month, 3)
        self.assertEqual(inst.link, "https://www.itu.int/rec/R-REC-P.839-0-199203-S/en")

        # Analytical verification of all 5 piecewise branches and inclusive breakpoints
        expected_by_lat = {
            90.0: 5.0 - 0.075 * (90.0 - 23.0),
            70.0: 5.0 - 0.075 * (70.0 - 23.0),
            51.5: 5.0 - 0.075 * (51.5 - 23.0),
            42.36: 5.0 - 0.075 * (42.36 - 23.0),
            35.0: 5.0 - 0.075 * (35.0 - 23.0),
            23.0: 5.0,
            10.0: 5.0,
            0.0: 5.0,
            -10.0: 5.0,
            -21.0: 5.0,
            -46.0: 5.0 + 0.1 * (-46.0 + 21.0),
            -71.0: 0.0,
            -80.0: 0.0,
            -90.0: 0.0,
        }
        lons = np.array([-180.0, -71.05, -0.14, 0.0, 10.0, 59.99, 60.0, 100.0, 180.0, 359.9])
        for lat_val, expected in expected_by_lat.items():
            h0_row = models.itu839.isoterm_0(lat_val, lons)
            hr_row = models.itu839.rain_height(lat_val, lons)
            # Complete longitude invariance and rain_height == isoterm_0 everywhere
            np.testing.assert_allclose(h0_row.value, expected, rtol=0, atol=1e-12)
            np.testing.assert_allclose(hr_row.value, expected, rtol=0, atol=1e-12)

        # Explicit contrast with P.839-1 / P.839-2: NO NA/Europe regional override
        # For 35 <= lat <= 70 west of 60 E, v0 exceeds v1/v2 by exactly 0.9 km
        for lat_val, lon_val in ((42.36, -71.05), (51.5, -0.14), (35.0, 10.0), (70.0, 10.0)):
            models.itu839.change_version(0)
            hr_v0 = models.itu839.rain_height(lat_val, lon_val).value
            models.itu839.change_version(1)
            hr_v1 = models.itu839.rain_height(lat_val, lon_val).value
            self.assertAlmostEqual(hr_v0 - hr_v1, 0.9, places=12)

        models.itu839.change_version(0)
        # Out-of-bounds |lat| > 90 -> NaN
        self.assertTrue(np.isnan(models.itu839.isoterm_0(95.0, 0.0).value))
        self.assertTrue(np.isnan(models.itu839.rain_height(-95.0, 0.0).value))

        # Quantity inputs (u.deg and u.rad) and scalar+array broadcasting
        hr_deg = models.itu839.rain_height(42.36 * itur.u.deg, -71.05 * itur.u.deg)
        hr_rad = models.itu839.rain_height(np.deg2rad(42.36) * itur.u.rad, np.deg2rad(-71.05) * itur.u.rad)
        self.assertEqual(hr_deg.unit, u.km)
        self.assertAlmostEqual(hr_rad.value, hr_deg.value, places=12)
        hr_mix = models.itu839.rain_height(np.array([-80.0, 0.0, 45.0]), -71.05)
        self.assertEqual(hr_mix.shape, (3,))
        np.testing.assert_allclose(hr_mix.value, [0.0, 5.0, 5.0 - 0.075 * 22.0], rtol=0, atol=1e-12)

    def test_v1_analytical_and_parity_with_v2(self):
        # P.839-1 metadata and mathematical parity with P.839-2
        lats = np.array([-85.0, -71.0, -50.0, -21.0, 0.0, 23.0, 35.0, 42.36, 51.5, 70.0, 75.0, 90.0])
        lons = np.array([-120.0, -71.05, -0.14, 0.0, 10.0, 59.99, 60.0, 100.0, 180.0, 290.0])
        lat_grid, lon_grid = np.meshgrid(lats, lons, indexing="ij")

        models.itu839.change_version(2)
        h0_v2 = models.itu839.isoterm_0(lat_grid, lon_grid)
        hr_v2 = models.itu839.rain_height(lat_grid, lon_grid)

        models.itu839.change_version(1)
        self.assertEqual(models.itu839.get_version(), 1)
        inst = getattr(models.itu839, "__model").instance
        self.assertEqual(inst.year, 1997)
        self.assertEqual(inst.month, 8)
        self.assertEqual(inst.link, "https://www.itu.int/rec/R-REC-P.839-1-199708-S/en")

        h0_v1 = models.itu839.isoterm_0(lat_grid, lon_grid)
        hr_v1 = models.itu839.rain_height(lat_grid, lon_grid)
        np.testing.assert_allclose(h0_v1.value, h0_v2.value, rtol=0, atol=1e-15)
        np.testing.assert_allclose(hr_v1.value, hr_v2.value, rtol=0, atol=1e-15)

        # Analytical spot checks: Recommends 1 (h0), Recommends 2 (NA/Europe west of 60 E), Recommends 3 (elsewhere)
        self.assertAlmostEqual(models.itu839.isoterm_0(45.0, 100.0).value, 5.0 - 0.075 * 22.0, places=12)
        for lat_ep in (-21.0, 0.0, 23.0):
            self.assertEqual(models.itu839.isoterm_0(lat_ep, 10.0).value, 5.0)
        self.assertAlmostEqual(models.itu839.isoterm_0(-46.0, 10.0).value, 2.5, places=12)
        self.assertEqual(models.itu839.isoterm_0(-71.0, 10.0).value, 0.0)
        self.assertEqual(models.itu839.isoterm_0(-80.0, 10.0).value, 0.0)

        # Regional h_FR override for 35 <= lat <= 70 west of 60 E
        self.assertAlmostEqual(models.itu839.rain_height(42.36, -71.05).value, 3.2 - 0.075 * (42.36 - 35.0), places=12)
        self.assertAlmostEqual(models.itu839.rain_height(51.5, -0.14).value, 3.2 - 0.075 * (51.5 - 35.0), places=12)
        self.assertAlmostEqual(models.itu839.rain_height(35.0, 10.0).value, 3.2, places=12)
        self.assertAlmostEqual(models.itu839.rain_height(70.0, 10.0).value, 3.2 - 0.075 * 35.0, places=12)
        # Prime meridian continuity and east of 60 E fallback to h0
        self.assertAlmostEqual(
            models.itu839.rain_height(45.0, -1e-6).value, models.itu839.rain_height(45.0, 1e-6).value, places=12
        )
        self.assertAlmostEqual(models.itu839.rain_height(45.0, 60.0).value, 5.0 - 0.075 * 22.0, places=12)
        self.assertAlmostEqual(models.itu839.rain_height(45.0, 100.0).value, 5.0 - 0.075 * 22.0, places=12)
        # Out-of-bounds |lat| > 90 -> NaN
        self.assertTrue(np.isnan(models.itu839.isoterm_0(95.0, 0.0).value))
        self.assertTrue(np.isnan(models.itu839.rain_height(-95.0, 0.0).value))

        # Quantity inputs (u.deg and u.rad) and scalar+array broadcasting
        hr_deg = models.itu839.rain_height(42.36 * itur.u.deg, -71.05 * itur.u.deg)
        hr_rad = models.itu839.rain_height(np.deg2rad(42.36) * itur.u.rad, np.deg2rad(-71.05) * itur.u.rad)
        self.assertEqual(hr_deg.unit, u.km)
        self.assertAlmostEqual(hr_rad.value, hr_deg.value, places=12)
        hr_mix = models.itu839.rain_height(45.0, np.array([10.0, 100.0]))
        self.assertEqual(hr_mix.shape, (2,))
        self.assertAlmostEqual(hr_mix.value[0], 3.2 - 0.075 * 10.0, places=12)
        self.assertAlmostEqual(hr_mix.value[1], 5.0 - 0.075 * 22.0, places=12)

    def test_v2_endpoints_western_hemisphere_and_quantity_broadcast(self):
        models.itu839.change_version(2)
        # Inclusive endpoints lat in {-21, 0, 23} must return 5.0 km (not 0.0 km)
        for lat_ep in (-21.0, 0.0, 23.0):
            self.assertEqual(models.itu839.isoterm_0(lat_ep, 10.0).value, 5.0)

        # Western Hemisphere (Boston, London) & lat in {35, 70} use NA/Europe formula
        self.assertAlmostEqual(models.itu839.rain_height(42.36, -71.05).value, 3.2 - 0.075 * (42.36 - 35.0), places=10)
        self.assertAlmostEqual(models.itu839.rain_height(51.5, -0.14).value, 3.2 - 0.075 * (51.5 - 35.0), places=10)
        self.assertAlmostEqual(models.itu839.rain_height(35.0, 10.0).value, 3.2, places=10)
        self.assertAlmostEqual(models.itu839.rain_height(70.0, 10.0).value, 3.2 - 0.075 * 35.0, places=10)
        # Prime meridian continuity (lon=-1e-6 vs lon=+1e-6)
        self.assertAlmostEqual(
            models.itu839.rain_height(45.0, -1e-6).value, models.itu839.rain_height(45.0, 1e-6).value, places=10
        )
        # Out-of-bounds |lat| > 90 -> NaN
        self.assertTrue(np.isnan(models.itu839.isoterm_0(95.0, 0.0).value))

        # Quantity lat/lon (u.deg and u.rad) & mixed scalar+array broadcasting (v4)
        models.itu839.change_version(4)
        h0_ref = models.itu839.isoterm_0(41.9, 12.49)
        h0_deg = models.itu839.isoterm_0(41.9 * itur.u.deg, 12.49 * itur.u.deg)
        h0_rad = models.itu839.isoterm_0(np.deg2rad(41.9) * itur.u.rad, np.deg2rad(12.49) * itur.u.rad)
        self.assertAlmostEqual(h0_deg.value, h0_ref.value, places=10)
        self.assertAlmostEqual(h0_rad.value, h0_ref.value, places=10)

        h0_mix = models.itu839.isoterm_0(41.9, np.array([12.49, 20.0]))
        hr_mix = models.itu839.rain_height(41.9, np.array([12.49, 20.0]))
        self.assertEqual(h0_mix.shape, (2,))
        self.assertEqual(hr_mix.shape, (2,))
        self.assertAlmostEqual(h0_mix.value[0], h0_ref.value, places=10)
        np.testing.assert_allclose(hr_mix.value, h0_mix.value + 0.36, rtol=1e-12)


class TestRecommendation839Fixes:
    """Regression tests for confirmed fuzz-testing fixes in itur.models.itu839."""

    @pytest.fixture(autouse=True)
    def _restore_itu839_version(self):
        original = itu839.get_version()
        try:
            yield
        finally:
            itu839.change_version(original)

    @pytest.mark.parametrize("version", [0, 1, 2, 3, 4])
    def test_nan_latitude_returns_nan_scalar(self, version: int) -> None:
        itu839.change_version(version)
        h0 = itu839.isoterm_0(np.nan, 0.0)
        hr = itu839.rain_height(np.nan, 0.0)
        assert h0.unit == u.km
        assert hr.unit == u.km
        assert np.isnan(h0.value)
        assert np.isnan(hr.value)

    @pytest.mark.parametrize("version", [0, 1, 2])
    def test_nan_latitude_in_mixed_array_v0_to_v2(self, version: int) -> None:
        itu839.change_version(version)
        lats = np.array([0.0, np.nan, 45.0])

        h0 = itu839.isoterm_0(lats, 0.0)
        assert h0.unit == u.km
        assert h0.shape == (3,)
        np.testing.assert_allclose(h0.value, [5.0, np.nan, 3.35], rtol=0, atol=1e-12, equal_nan=True)

        hr = itu839.rain_height(lats, 0.0)
        assert hr.unit == u.km
        assert hr.shape == (3,)
        expected_45 = 3.35 if version == 0 else 2.45
        np.testing.assert_allclose(hr.value, [5.0, np.nan, expected_45], rtol=0, atol=1e-12, equal_nan=True)

    @pytest.mark.parametrize("version", [0, 1, 2, 3, 4])
    @pytest.mark.parametrize("bad_lat", [np.nan, np.inf, -np.inf, 95.0, -95.0])
    def test_invalid_latitude_returns_nan(self, version: int, bad_lat: float) -> None:
        itu839.change_version(version)
        assert np.isnan(itu839.isoterm_0(bad_lat, 10.0).value)
        assert np.isnan(itu839.rain_height(bad_lat, 10.0).value)

    @pytest.mark.parametrize("version", [1, 2])
    @pytest.mark.parametrize("lat", [35.0, 45.0, 70.0])
    @pytest.mark.parametrize("bad_lon", [np.nan, np.inf, -np.inf])
    def test_non_finite_lon_in_regional_band_returns_nan(self, version: int, lat: float, bad_lon: float) -> None:
        itu839.change_version(version)
        hr = itu839.rain_height(lat, bad_lon)
        assert hr.unit == u.km
        assert np.isnan(hr.value)

        hr_qty = itu839.rain_height(lat * u.deg, bad_lon * u.deg)
        assert hr_qty.unit == u.km
        assert np.isnan(hr_qty.value)

    @pytest.mark.parametrize("version", [1, 2])
    def test_non_finite_lon_in_mixed_arrays(self, version: int) -> None:
        itu839.change_version(version)

        lons = np.array([10.0, np.nan, np.inf, -np.inf, 100.0])
        hr = itu839.rain_height(45.0, lons)
        assert hr.shape == (5,)
        assert hr.unit == u.km
        np.testing.assert_allclose(hr.value, [2.45, np.nan, np.nan, np.nan, 3.35], rtol=0, atol=1e-12, equal_nan=True)

        # Outside 35 <= lat <= 70, v1/v2 rain_height is longitude-independent;
        # inside the band, non-finite longitude yields NaN.
        lats = np.array([0.0, 45.0, 45.0, 95.0])
        lons_2 = np.array([np.nan, np.nan, 10.0, 10.0])
        hr_2 = itu839.rain_height(lats, lons_2)
        assert hr_2.shape == (4,)
        np.testing.assert_allclose(hr_2.value, [5.0, np.nan, 2.45, np.nan], rtol=0, atol=1e-12, equal_nan=True)

    @pytest.mark.parametrize("version", [3, 4])
    @pytest.mark.parametrize("bad_lon", [np.nan, np.inf, -np.inf])
    def test_non_finite_lon_propagates_nan_v3_v4(self, version: int, bad_lon: float) -> None:
        itu839.change_version(version)
        assert np.isnan(itu839.isoterm_0(45.0, bad_lon).value)
        assert np.isnan(itu839.rain_height(45.0, bad_lon).value)

    @pytest.mark.parametrize("version", [0, 1, 2])
    def test_preserves_spec_faithful_polar_and_regional_boundaries(self, version: int) -> None:
        itu839.change_version(version)
        # Documented negative North Pole value from P.839-1/-2 formula (5 - 0.075 * (90 - 23))
        np.testing.assert_allclose(itu839.isoterm_0(90.0, 0.0).value, -0.025, rtol=0, atol=1e-12)
        np.testing.assert_allclose(itu839.rain_height(90.0, 0.0).value, -0.025, rtol=0, atol=1e-12)

        if version in (1, 2):
            # 0.9 km step at lat=35°, lat=70°, and lon=60° E
            np.testing.assert_allclose(itu839.rain_height(34.9999, 10.0).value - 0.9, 3.2, rtol=0, atol=1e-4)
            np.testing.assert_allclose(itu839.rain_height(35.0, 10.0).value, 3.2, rtol=0, atol=1e-12)
            np.testing.assert_allclose(itu839.rain_height(70.0, 10.0).value, 0.575, rtol=0, atol=1e-12)
            np.testing.assert_allclose(itu839.rain_height(70.0001, 10.0).value - 0.9, 0.575, rtol=0, atol=1e-4)
            np.testing.assert_allclose(itu839.rain_height(45.0, 59.9999).value, 2.45, rtol=0, atol=1e-12)
            np.testing.assert_allclose(itu839.rain_height(45.0, 60.0).value, 3.35, rtol=0, atol=1e-12)
            # Documented [-180°, 60°) convention at ±180° antimeridian (deferred policy decision)
            np.testing.assert_allclose(itu839.rain_height(45.0, 179.9999).value, 3.35, rtol=0, atol=1e-12)
            np.testing.assert_allclose(itu839.rain_height(45.0, 180.0).value, 2.45, rtol=0, atol=1e-12)

    @pytest.mark.parametrize("version", [0, 1, 2, 3, 4])
    def test_empty_arrays_supported(self, version: int) -> None:
        itu839.change_version(version)
        empty = np.array([], dtype=float)
        h0 = itu839.isoterm_0(empty, empty)
        hr = itu839.rain_height(empty, empty)
        assert h0.shape == (0,)
        assert hr.shape == (0,)
        assert h0.unit == u.km
        assert hr.unit == u.km
