import warnings

import numpy as np
from astropy import units as u

from itur import models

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
