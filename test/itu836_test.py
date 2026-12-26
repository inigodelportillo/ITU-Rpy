import warnings

import numpy as np
import pytest
from astropy import units as u

import itur
from itur import models
from itur.models import itu836

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation836(HermeticTestCase):
    MODEL_VERSIONS = {"itu836": 6, "itu1511": 3}

    def setUp(self):
        super().setUp()
        self.versions = [4, 5, 6]

    @staticmethod
    def test_all_functions_836():

        lat = 51
        lon = -63
        p = 0.51
        alt = 0.5

        models.itu836.surface_water_vapour_density(lat, lon, p)
        models.itu836.surface_water_vapour_density([lat, lat], [lon, lon], p)
        models.itu836.surface_water_vapour_density([lat, lat], [lon, lon], [p, p])

        models.itu836.surface_water_vapour_density(lat, lon, p, alt)
        models.itu836.surface_water_vapour_density([lat, lat], [lon, lon], p, [alt, alt])
        models.itu836.surface_water_vapour_density([lat, lat], [lon, lon], [p, p], [alt, alt])

        models.itu836.total_water_vapour_content(lat, lon, p)
        models.itu836.total_water_vapour_content([lat, lat], [lon, lon], p)
        models.itu836.total_water_vapour_content([lat, lat], [lon, lon], [p, p])

        models.itu836.total_water_vapour_content(lat, lon, p, alt)
        models.itu836.total_water_vapour_content([lat, lat], [lon, lon], p, [alt, alt])
        models.itu836.total_water_vapour_content([lat, lat], [lon, lon], [p, p], [alt, alt])

    def test_836(self):

        for version in self.versions:
            models.itu836.change_version(version)
            self.test_all_functions_836()
            self.assertEqual(models.itu836.get_version(), version)

    def test_alt_none_uses_p1511_topographic_altitude(self):
        models.itu836.change_version(6)
        # Mountainous locations where alt=None previously gave 37-43% error
        for lat, lon in [(29.65, 91.1), (-0.18, -78.47)]:
            hs = models.itu1511.topographic_altitude(lat, lon)
            rho_none = models.itu836.surface_water_vapour_density(lat, lon, 50)
            rho_exp = models.itu836.surface_water_vapour_density(lat, lon, 50, alt=hs)
            v_none = models.itu836.total_water_vapour_content(lat, lon, 50)
            v_exp = models.itu836.total_water_vapour_content(lat, lon, 50, alt=hs)
            self.assertAlmostEqual(rho_none.value, rho_exp.value, places=10)
            self.assertAlmostEqual(v_none.value, v_exp.value, places=10)

    def test_polar_and_arctic_no_nans(self):
        lats = [-90.0, 90.0, 88.875, 88.875, 88.0, 87.75]
        lons = [0.0, 180.0, 100.0, 250.0, 180.0, 120.0]
        for version in self.versions:
            models.itu836.change_version(version)
            rho = models.itu836.surface_water_vapour_density(lats, lons, 50, alt=0.0)
            v = models.itu836.total_water_vapour_content(lats, lons, 50, alt=0.0)
            self.assertTrue(np.all(np.isfinite(rho.value)))
            self.assertTrue(np.all(rho.value > 0))
            self.assertTrue(np.all(np.isfinite(v.value)))
            self.assertTrue(np.all(v.value > 0))

    def test_p_bounds_and_quantity_inputs_836(self):
        models.itu836.change_version(6)
        # Exact upper bound p=99
        rho_99 = models.itu836.surface_water_vapour_density(51.5, -0.14, 99)
        self.assertTrue(np.isfinite(rho_99.value))
        # p > 99 warns and stays finite instead of dividing by zero (NaN)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            rho_995 = models.itu836.surface_water_vapour_density(51.5, -0.14, 99.5)
            self.assertGreaterEqual(len(w), 1)
        self.assertTrue(np.isfinite(rho_995.value))
        # p <= 0 returns NaN
        self.assertTrue(np.isnan(models.itu836.surface_water_vapour_density(51.5, -0.14, 0.0).value))
        # Quantity inputs for lat, lon, p, alt
        rho_ref = models.itu836.surface_water_vapour_density(51.5, -0.14, 50.0, alt=0.5)
        rho_q = models.itu836.surface_water_vapour_density(
            51.5 * itur.u.deg, -0.14 * itur.u.deg, 50.0 * itur.u.pct, alt=500.0 * itur.u.m
        )
        self.assertEqual(rho_q.unit, itur.u.g / itur.u.m**3)
        self.assertAlmostEqual(rho_q.value, rho_ref.value, places=10)

    def test_broadcasting_clamping_and_nonfinite_p_836(self):
        models.itu836.change_version(6)
        # Mixed scalar + array (lat, lon) and 2D outer grid broadcasting
        for fn in (
            models.itu836.surface_water_vapour_density,
            models.itu836.total_water_vapour_content,
        ):
            arr_lat = fn(np.array([40.4, 51.5]), -3.7, 50.0, 0.5)
            self.assertEqual(arr_lat.shape, (2,))
            self.assertAlmostEqual(arr_lat.value[0], fn(40.4, -3.7, 50.0, 0.5).value, places=10)
            self.assertAlmostEqual(arr_lat.value[1], fn(51.5, -3.7, 50.0, 0.5).value, places=10)

            # Scalar lat/lon with array alt
            alts = np.array([0.0, 1.0, 2.0])
            arr_alt = fn(40.4, -3.7, 50.0, alts)
            self.assertEqual(arr_alt.shape, (3,))
            for i, a_i in enumerate(alts):
                self.assertAlmostEqual(arr_alt.value[i], fn(40.4, -3.7, 50.0, a_i).value, places=10)

            # 2D (2, 3) lat/lon with (2, 1) alt
            lat2 = np.full((2, 3), 40.4)
            lon2 = np.full((2, 3), -3.7)
            alt2 = np.array([[0.5], [1.0]])
            arr_2d = fn(lat2, lon2, 50.0, alt2)
            self.assertEqual(arr_2d.shape, (2, 3))
            self.assertAlmostEqual(arr_2d.value[0, 0], fn(40.4, -3.7, 50.0, 0.5).value, places=10)
            self.assertAlmostEqual(arr_2d.value[1, 2], fn(40.4, -3.7, 50.0, 1.0).value, places=10)

            # Extrapolation past 99% clamped >= 0 while OOB lat stays NaN
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                v_150 = fn(40.4, -3.7, 150.0, 0.0).value
                v_oob = fn(95.0, 0.0, 150.0, 0.0).value
            self.assertGreaterEqual(v_150, 0.0)
            self.assertTrue(np.isnan(v_oob))

            # Non-finite or non-positive p returns NaN
            for bad_p in (0.0, -5.0, np.nan, np.inf):
                self.assertTrue(np.isnan(fn(40.4, -3.7, bad_p, 0.0).value))

    def test_v4_v5_pin_0dot5_topography(self):
        # P.836-4 and P.836-5 must use the 0.5 deg TOPO_0DOT5 grid for corner
        # altitudes even when P.1511 defaults to v3 (avoiding -27% drift at Lhasa)
        models.itu1511.change_version(3)
        models.itu836.change_version(6)
        rho_v6 = models.itu836.surface_water_vapour_density(29.65, 91.1, 50.0, alt=3.65).value
        v_v6 = models.itu836.total_water_vapour_content(29.65, 91.1, 50.0, alt=3.65).value

        models.itu836.change_version(4)
        self.assertAlmostEqual(
            models.itu836.surface_water_vapour_density(29.65, 91.1, 50.0, alt=3.65).value,
            rho_v6,
            places=10,
        )
        self.assertAlmostEqual(
            models.itu836.total_water_vapour_content(29.65, 91.1, 50.0, alt=3.65).value,
            v_v6,
            places=10,
        )

        models.itu836.change_version(5)
        self.assertAlmostEqual(
            models.itu836.surface_water_vapour_density(29.65, 91.1, 50.0, alt=3.65).value,
            rho_v6,
            places=3,
        )
        self.assertAlmostEqual(
            models.itu836.total_water_vapour_content(29.65, 91.1, 50.0, alt=3.65).value,
            v_v6,
            places=3,
        )


VERSIONS = [4, 5, 6]
FUNCTIONS = [
    itu836.surface_water_vapour_density,
    itu836.total_water_vapour_content,
]


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("fn", FUNCTIONS)
@pytest.mark.parametrize("alt", [0.0, None])
@pytest.mark.parametrize("bad_lon", [np.inf, -np.inf, np.nan])
def test_nonfinite_lon_returns_nan_without_warnings(version, fn, alt, bad_lon):
    itu836.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = fn(40.0, bad_lon, 1.0, alt=alt)
    assert np.isnan(result.value)
    assert caught == []


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("fn", FUNCTIONS)
@pytest.mark.parametrize("alt", [0.0, None])
def test_mixed_finite_and_nonfinite_lon_array_no_warnings(version, fn, alt):
    itu836.change_version(version)
    lons = np.array([10.0, np.inf, -370.0, -np.inf, np.nan, 360.0])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = fn(40.0, lons, 1.0, alt=alt).value
    assert caught == []
    assert result.shape == (6,)
    assert np.isnan(result[[1, 3, 4]]).all()
    assert np.isclose(result[0], fn(40.0, 10.0, 1.0, alt=alt).value, rtol=1e-12, atol=1e-12)
    assert np.isclose(result[2], fn(40.0, -10.0, 1.0, alt=alt).value, rtol=1e-12, atol=1e-12)
    assert np.isclose(result[5], fn(40.0, 0.0, 1.0, alt=alt).value, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("fn", FUNCTIONS)
def test_lon_wraparound_and_dtypes(fn):
    itu836.change_version(6)
    ref_0 = fn(40.0, 0.0, 1.0, alt=0.5).value
    for equiv_lon in [360.0, 720.0, -360.0, -1e-20, 0, np.float32(0.0), False, 0.0 * u.rad]:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            val = fn(40.0, equiv_lon, 1.0, alt=0.5).value
        assert caught == []
        assert np.isclose(val, ref_0, rtol=1e-12, atol=1e-12)

    ref_1 = fn(40.0, 1.0, 1.0, alt=0.5).value
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val_bool = fn(40.0, True, 1.0, alt=0.5).value
    assert caught == []
    assert np.isclose(val_bool, ref_1, rtol=1e-12, atol=1e-12)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        empty = fn(np.array([]), np.array([]), 1.0, alt=0.5).value
    assert caught == []
    assert empty.shape == (0,)


@pytest.mark.parametrize("fn", FUNCTIONS)
def test_none_inputs_raise_type_error(fn):
    itu836.change_version(6)
    with pytest.raises(TypeError):
        fn(40.0, None, 1.0, alt=0.0)
    with pytest.raises(TypeError):
        fn(None, 0.0, 1.0, alt=0.0)
    with pytest.raises(TypeError):
        fn(40.0, 0.0, None, alt=0.0)
