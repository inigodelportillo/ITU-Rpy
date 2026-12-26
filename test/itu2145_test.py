import warnings

import numpy as np
import pytest
from astropy import units as u

from itur import models
from itur.models import itu2145

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation2145(HermeticTestCase):
    MODEL_VERSIONS = {"itu2145": 0, "itu1511": 3}

    def setUp(self):
        super().setUp()
        self.versions = [0]

    @staticmethod
    def test_all_functions_2145():
        lat = 51.5
        lon = -0.14
        p = 0.75
        alt = 0.05

        fns = [
            models.itu2145.barometric_surface_pressure,
            models.itu2145.surface_temperature,
            models.itu2145.surface_water_vapour_density,
            models.itu2145.total_water_vapour_content,
        ]
        for fn in fns:
            fn(lat, lon)
            fn(lat, lon, "mean")
            fn(lat, lon, p)
            fn([lat, lat], [lon, lon], p)
            fn([lat, lat], [lon, lon], [p, p])
            fn(lat, lon, p, alt)
            fn([lat, lat], [lon, lon], p, [alt, alt])
            fn([lat, lat], [lon, lon], [p, p], [alt, alt])

    def test_2145(self):
        for version in self.versions:
            models.itu2145.change_version(version)
            self.test_all_functions_2145()
            self.assertEqual(models.itu2145.get_version(), version)

    def test_alt_none_uses_p1511_and_supports_2d_grids(self):
        # Per ITU-R P.2145-0 Section 2.1a / 2.2a, alt=None must use P.1511
        # topographic altitude and must work for both scalar and 2D lat/lon grids.
        for lat, lon in [(29.65, 91.1), (-0.18, -78.47)]:
            hs = models.itu1511.topographic_altitude(lat, lon)
            for fn in (
                models.itu2145.barometric_surface_pressure,
                models.itu2145.surface_temperature,
                models.itu2145.surface_water_vapour_density,
                models.itu2145.total_water_vapour_content,
            ):
                val_none = fn(lat, lon, 5.0)
                val_exp = fn(lat, lon, 5.0, alt=hs)
                self.assertAlmostEqual(val_none.value, val_exp.value, places=10)

        lat_grid, lon_grid = np.meshgrid([0.0, 45.0, 90.0], [-180.0, 0.0, 179.9])
        p_grid = models.itu2145.barometric_surface_pressure(lat_grid, lon_grid, "mean")
        t_grid = models.itu2145.surface_temperature(lat_grid, lon_grid, 5.0)
        self.assertEqual(p_grid.shape, lat_grid.shape)
        self.assertEqual(t_grid.shape, lat_grid.shape)
        self.assertTrue(np.all(np.isfinite(p_grid.value)))
        self.assertTrue(np.all(np.isfinite(t_grid.value)))

    def test_poles_antimeridian_and_out_of_bounds_lat(self):
        lats = [-90.0, 90.0, 89.9, -89.9, 0.0, 0.0]
        lons = [-180.0, 180.0, 250.0, 360.0, 179.9, -179.9]
        for fn, unit in (
            (models.itu2145.barometric_surface_pressure, u.hPa),
            (models.itu2145.surface_temperature, u.K),
            (models.itu2145.surface_water_vapour_density, u.g / u.m**3),
            (models.itu2145.total_water_vapour_content, u.kg / u.m**2),
        ):
            res = fn(lats, lons, 5.0, alt=0.0)
            self.assertEqual(res.unit, unit)
            self.assertTrue(np.all(np.isfinite(res.value)))
            self.assertTrue(np.all(res.value > 0))

        # Out-of-bounds latitudes return NaN
        oob = models.itu2145.barometric_surface_pressure([-95.0, 95.0], [0.0, 0.0], "mean", alt=0.0)
        self.assertTrue(np.all(np.isnan(oob.value)))

    def test_p_bounds_quantities_broadcasting_and_lazy_loading(self):
        # Exact upper and lower bounds p=0.01 and p=99
        p_lo = models.itu2145.barometric_surface_pressure(51.5, -0.14, 0.01)
        p_hi = models.itu2145.barometric_surface_pressure(51.5, -0.14, 99)
        self.assertTrue(np.isfinite(p_lo.value))
        self.assertTrue(np.isfinite(p_hi.value))
        self.assertGreater(p_lo.value, p_hi.value)

        # p > 99 and p < 0.01 warn and stay finite (no divide-by-zero NaN)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            p_over = models.itu2145.barometric_surface_pressure(51.5, -0.14, 99.5, alt=0.0)
            p_under = models.itu2145.barometric_surface_pressure(51.5, -0.14, 0.005, alt=0.0)
            self.assertGreaterEqual(len(w), 2)
        self.assertTrue(np.isfinite(p_over.value))
        self.assertTrue(np.isfinite(p_under.value))

        # Non-positive or NaN p returns NaN; invalid string raises ValueError
        self.assertTrue(np.isnan(models.itu2145.surface_temperature(51.5, -0.14, 0.0).value))
        self.assertTrue(np.isnan(models.itu2145.surface_temperature(51.5, -0.14, np.nan).value))
        with self.assertRaises(ValueError):
            models.itu2145.surface_temperature(51.5, -0.14, "invalid")
        with self.assertRaises(ValueError):
            models.itu2145._resolve_p_bounds("invalid")
        with self.assertRaises(TypeError):
            models.itu2145._resolve_p_bounds(object())

        # Quantity inputs (radians, meters, percent) and scalar-array broadcasting
        val_deg = models.itu2145.barometric_surface_pressure(51.5, -0.14, 5.0, alt=0.5)
        val_qty = models.itu2145.barometric_surface_pressure(
            np.deg2rad(51.5) * u.rad,
            np.deg2rad(-0.14) * u.rad,
            5.0 * u.pct,
            alt=500.0 * u.m,
        )
        self.assertAlmostEqual(val_deg.value, val_qty.value, places=10)

        # Scalar lat with array lon and scalar alt broadcasts cleanly
        val_bc = models.itu2145.surface_temperature(40.0, np.array([-3.0, 0.0, 3.0]), "mean", alt=0.5)
        self.assertEqual(val_bc.shape, (3,))
        self.assertTrue(np.all(np.isfinite(val_bc.value)))

        # Lazy per-p loading: fresh instance only loads requested probability maps
        fresh = models.itu2145._ITU2145_0()
        fresh.barometric_surface_pressure(np.array([[51.5]]), np.array([[-0.14]]), "mean", np.array([[0.0]]))
        self.assertEqual(list(fresh._P.keys()), ["mean"])


_ALL_FNS = (
    itu2145.barometric_surface_pressure,
    itu2145.surface_temperature,
    itu2145.surface_water_vapour_density,
    itu2145.total_water_vapour_content,
)

_EXP_SCALED_FNS = (
    itu2145.barometric_surface_pressure,
    itu2145.surface_water_vapour_density,
    itu2145.total_water_vapour_content,
)


@pytest.fixture(autouse=True)
def _set_itu2145_version():
    itu2145.change_version(0)


@pytest.mark.parametrize("fn", _ALL_FNS)
@pytest.mark.parametrize("p", [100.1, 150.0, 1000.0, 1e10, np.inf, 150.0 * u.pct])
def test_p_above_100_returns_nan_without_warning(fn, p):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = fn(40.0, -70.0, p=p, alt=0.0)
    assert np.isnan(val.value)
    assert caught == []


@pytest.mark.parametrize("p", [100.1, 150.0, np.inf, -np.inf, np.nan, 0.0, -1.0])
def test_resolve_p_bounds_invalid_returns_none_tuple(p):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        bounds = itu2145._resolve_p_bounds(p)
    assert bounds == (None, None, False)
    assert caught == []


@pytest.mark.parametrize("p", [99.5, 100.0])
def test_p_in_upper_extrapolation_band_still_warns_and_is_finite(p):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = itu2145.barometric_surface_pressure(51.5, -0.14, p=p, alt=0.0)
    assert np.isfinite(val.value)
    assert any(issubclass(w.category, RuntimeWarning) for w in caught)


def test_p_array_mixes_valid_extrapolated_and_above_100():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        vals = itu2145.barometric_surface_pressure(40.0, -70.0, p=[1.0, 99.5, 150.0], alt=0.0)
    assert vals.shape == (3,)
    assert np.isfinite(vals.value[0])
    assert np.isfinite(vals.value[1])
    assert np.isnan(vals.value[2])
    assert any(issubclass(w.category, RuntimeWarning) for w in caught)


@pytest.mark.parametrize("fn", _EXP_SCALED_FNS)
@pytest.mark.parametrize("lat,lon", [(40.0, -70.0), (40.1, -70.1)])
@pytest.mark.parametrize("p", ["mean", 1.0, 1.5])
def test_extreme_negative_alt_returns_posinf_without_invalid_warnings(fn, lat, lon, p):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = fn(lat, lon, p=p, alt=-10000.0)
    assert np.isposinf(val.value)
    invalid_warnings = [w for w in caught if "invalid value encountered" in str(w.message)]
    assert invalid_warnings == []


def test_extreme_negative_alt_mixed_array_preserves_finite_entries():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        vals = itu2145.barometric_surface_pressure([40.0, 40.0], [-70.0, -70.0], p=1.5, alt=[-10000.0, 0.0])
    assert np.isposinf(vals.value[0])
    assert np.isfinite(vals.value[1])
    invalid_warnings = [w for w in caught if "invalid value encountered" in str(w.message)]
    assert invalid_warnings == []


def test_bilinear_combine_skips_zero_weight_inf_corners():
    corners = np.array([[np.inf, 10.0], [np.inf, 20.0], [np.inf, 30.0], [np.inf, 40.0]])
    w00 = np.array([1.0, 0.25])
    w10 = np.array([0.0, 0.25])
    w01 = np.array([0.0, 0.25])
    w11 = np.array([0.0, 0.25])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out = itu2145._bilinear_combine(corners, w00, w10, w01, w11)
    assert np.isposinf(out[0])
    assert out[1] == pytest.approx(25.0)
    assert caught == []


@pytest.mark.parametrize("fn", _ALL_FNS)
@pytest.mark.parametrize("lon", [np.inf, -np.inf, np.nan])
def test_non_finite_lon_returns_nan_without_remainder_warning(fn, lon):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = fn(40.0, lon, p=1.0, alt=None)
    assert np.isnan(val.value)
    assert caught == []


def test_mixed_non_finite_and_finite_lon_has_no_remainder_warning():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        vals = itu2145.surface_temperature(40.0, [np.inf, -np.inf, -70.0], p=1.0, alt=0.0)
    assert np.isnan(vals.value[0])
    assert np.isnan(vals.value[1])
    assert np.isfinite(vals.value[2])
    assert caught == []


@pytest.mark.parametrize("fn", _ALL_FNS)
@pytest.mark.parametrize(
    "lat,lon,alt",
    [
        (None, -70.0, None),
        (40.0, None, None),
        (None, None, None),
        (40.0, None, 0.0),
        (None, -70.0, 0.0),
    ],
)
def test_none_lat_and_lon_handled_consistently(fn, lat, lon, alt):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = fn(lat, lon, p=1.0, alt=alt)
    assert np.isnan(val.value)
    assert caught == []


@pytest.mark.parametrize("lat,lon", [(None, [-70.0, -71.0]), ([40.0, 41.0], None)])
def test_none_broadcast_with_list_returns_nan_list(lat, lon):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        vals = itu2145.surface_temperature(lat, lon, p=1.0, alt=0.0)
    assert vals.shape == (2,)
    assert np.all(np.isnan(vals.value))
    assert caught == []


@pytest.mark.parametrize("fn", _ALL_FNS)
@pytest.mark.parametrize(
    "lat,lon,alt",
    [
        (40.0 + 5j, -70.0, None),
        (40.0, -70.0 + 5j, None),
        (40.0, -70.0, 1.0 + 5j),
        ((40.0 + 5j) * u.deg, -70.0, None),
        (40.0, (-70.0 + 5j) * u.deg, None),
        (40.0, -70.0, (1.0 + 5j) * u.km),
        ([40.0, 40.0 + 1j], [-70.0, -71.0], 0.0),
        (40.0, np.array([-70.0], dtype=complex), 0.0),
    ],
)
def test_complex_coordinates_and_altitude_rejected(fn, lat, lon, alt):
    with pytest.raises(TypeError, match="must be real numeric values, got complex"):
        fn(lat, lon, p=1.0, alt=alt)
