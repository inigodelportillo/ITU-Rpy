from __future__ import annotations

import math
import warnings
from pathlib import Path

import astropy.units as u
import numpy as np
import pytest

from itur import models
from itur.models import itu1144

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase

basepath = Path(__file__).resolve().parent
test_data = basepath / "test_data"


class TestFunctionsRecommendation1144(HermeticTestCase):
    MODEL_VERSIONS = {"itu1144": 13, "itu1510": 1}

    def setUp(self):
        super().setUp()
        self.versions = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]

    def test_versioning_and_parity(self):
        lat_1d = np.linspace(-2.0, 5.0, 8)
        lon_1d = np.linspace(0.0, 7.0, 8)
        lons, lats = np.meshgrid(lon_1d, lat_1d)
        vals = 2.0 * lats - 3.0 * lons + 5.0
        pts = np.array([[1.25, 3.75], [0.0, 2.0], [4.5, 6.25]])

        models.itu1144.change_version(13)
        self.assertEqual(models.itu1144.get_version(), 13)
        ref_near = models.itu1144.nearest_2D_interpolator(lats, lons, vals)(pts)
        ref_lin = models.itu1144.bilinear_2D_interpolator(lats, lons, vals)(pts)
        ref_cub = models.itu1144.bicubic_2D_interpolator(lats, lons, vals)(pts)
        ref_trap = models.itu1144.bilinear_trapezoidal_interpolation(
            1.0, 2.0, 0.0, 2.0, 0.0, 4.0, 1.0, 3.0, 7.0, -1.0, 11.0, 7.0
        )
        ref_X32, ref_W32 = models.itu1144.gaussian_quadrature_nodes_weights(32)
        ref_1d = float(models.itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=32))
        ref_2d = float(models.itu1144.gaussian_quadrature_2d(lambda x, y: (x**2) * (y**3), 0.0, 1.0, 0.0, 2.0, n=32))

        for version in self.versions:
            models.itu1144.change_version(version)
            self.assertEqual(models.itu1144.get_version(), version)
            np.testing.assert_allclose(models.itu1144.nearest_2D_interpolator(lats, lons, vals)(pts), ref_near, atol=1e-14)
            np.testing.assert_allclose(models.itu1144.bilinear_2D_interpolator(lats, lons, vals)(pts), ref_lin, atol=1e-14)
            np.testing.assert_allclose(models.itu1144.bicubic_2D_interpolator(lats, lons, vals)(pts), ref_cub, atol=1e-14)

            if version >= 7:
                trap_val = models.itu1144.bilinear_trapezoidal_interpolation(
                    1.0, 2.0, 0.0, 2.0, 0.0, 4.0, 1.0, 3.0, 7.0, -1.0, 11.0, 7.0
                )
                self.assertAlmostEqual(trap_val, ref_trap, places=12)
            else:
                with self.assertRaises(NotImplementedError):
                    models.itu1144.bilinear_trapezoidal_interpolation(
                        1.0, 2.0, 0.0, 2.0, 0.0, 4.0, 1.0, 3.0, 7.0, -1.0, 11.0, 7.0
                    )

            if version >= 10:
                X32, W32 = models.itu1144.gaussian_quadrature_nodes_weights(32)
                np.testing.assert_allclose(X32, ref_X32, atol=1e-14, rtol=1e-14)
                np.testing.assert_allclose(W32, ref_W32, atol=1e-14, rtol=1e-14)
                self.assertAlmostEqual(
                    float(models.itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=32)), ref_1d, places=14
                )
                self.assertAlmostEqual(
                    float(models.itu1144.gaussian_quadrature_2d(lambda x, y: (x**2) * (y**3), 0.0, 1.0, 0.0, 2.0, n=32)),
                    ref_2d,
                    places=12,
                )
                if version >= 11:
                    X5, W5 = models.itu1144.gaussian_quadrature_nodes_weights(5)
                    self.assertEqual(len(X5), 5)
                    self.assertEqual(len(W5), 5)
                else:
                    for n_ok in (16, 32, 64, 128, 256):
                        X_ok, W_ok = models.itu1144.gaussian_quadrature_nodes_weights(n_ok)
                        self.assertEqual(len(X_ok), n_ok)
                        self.assertEqual(len(W_ok), n_ok)
                    for n_bad in (1, 4, 5, 10, 50, 512, True, 16.0):
                        with self.assertRaises(ValueError):
                            models.itu1144.gaussian_quadrature_nodes_weights(n_bad)
                        with self.assertRaises(ValueError):
                            models.itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=n_bad)
                        with self.assertRaises(ValueError):
                            models.itu1144.gaussian_quadrature_2d(lambda x, y: x + y, 0.0, 1.0, 0.0, 1.0, n=n_bad)
            else:
                with self.assertRaises(NotImplementedError):
                    models.itu1144.gaussian_quadrature_nodes_weights(32)
                with self.assertRaises(NotImplementedError):
                    models.itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=32)
                with self.assertRaises(NotImplementedError):
                    models.itu1144.gaussian_quadrature_2d(lambda x, y: x + y, 0.0, 1.0, 0.0, 1.0, n=32)

    def test_is_regular_grid_small_and_sheared(self):
        # Small 4x4 regular grid must not crash with IndexError
        lon_1d = np.linspace(0.0, 3.0, 4)
        lat_1d = np.linspace(0.0, 3.0, 4)
        lons, lats = np.meshgrid(lon_1d, lat_1d)
        self.assertTrue(models.itu1144.is_regular_grid(lats, lons))

        # Sheared (non-orthogonal) grid must return False
        lats_sheared = lats + 0.5 * lons
        self.assertFalse(models.itu1144.is_regular_grid(lats_sheared, lons))

        # Non-uniform 6x6 grid must not be misclassified as regular by [2:-2] slicing
        lo6, la6 = np.meshgrid([0, 0.3, 2, 3, 6, 12], [0, 0.4, 2, 5, 9, 18])
        self.assertFalse(models.itu1144._check_regular_grid(la6, lo6))

        # 1D arrays and mismatched shapes return False cleanly (no IndexError)
        self.assertFalse(models.itu1144._check_regular_grid(np.arange(10), np.arange(10)))
        self.assertFalse(models.itu1144.is_regular_grid(np.zeros((4, 4)), np.zeros((4, 5))))

    def test_bicubic_boundaries_and_polynomial_exactness(self):
        # 8x8 regular ascending grid representing f(lat, lon) = 2*lat - 3*lon + 5
        lat_1d = np.linspace(-2.0, 5.0, 8)
        lon_1d = np.linspace(0.0, 7.0, 8)
        lons, lats = np.meshgrid(lon_1d, lat_1d)
        vals = 2.0 * lats - 3.0 * lons + 5.0
        interp = models.itu1144.bicubic_2D_interpolator(lats, lons, vals)

        # Exact interior, lower edge (previously R=-1 wrap), and upper edge (previously IndexError)
        pts = np.array(
            [
                [1.25, 3.75],
                [-1.0, 1.0],
                [4.0, 6.0],
                [-2.0, 0.0],
                [5.0, 7.0],
            ]
        )
        expected = 2.0 * pts[:, 0] - 3.0 * pts[:, 1] + 5.0
        np.testing.assert_allclose(interp(pts), expected, atol=1e-12)

        # Descending latitude and longitude grids must match ascending grids
        interp_desc = models.itu1144.bicubic_2D_interpolator(lats[::-1, ::-1], lons[::-1, ::-1], vals[::-1, ::-1])
        np.testing.assert_allclose(interp_desc(pts), expected, atol=1e-12)

        # Constant field must preserve exact partition of unity even in outer 1-cell ring
        interp_const = models.itu1144.bicubic_2D_interpolator(lats, lons, np.full((8, 8), 7.5))
        ring_pts = np.array([[-2.0 + 1 / 3, 3.5], [-2.0 + 1 / 3, 1 / 3], [4.75, 6.75]])
        np.testing.assert_allclose(interp_const(ring_pts), 7.5, atol=1e-12)

        # Out-of-bounds, NaN, and +/-Inf points return NaN (never 0.0)
        oob = np.array([[6.0, 3.0], [1.0, 8.0], [np.nan, 3.0], [1.0, np.inf]])
        self.assertTrue(np.all(np.isnan(interp(oob))))

        # P.1510 v0 near prime meridian (London -0.14 deg) must not raise IndexError
        models.itu1510.change_version(0)
        try:
            t_london = models.itu1510.surface_mean_temperature(51.5, -0.14)
            self.assertTrue(np.isfinite(t_london.value))
            t_north = models.itu1510.surface_mean_temperature(90.0, 0.0)
            self.assertTrue(np.isfinite(t_north.value))
        finally:
            models.itu1510.change_version(1)

    def test_nearest_and_arbitrary_grid_interpolators(self):
        # 1-row or 1-column 2D grids are not regular grids for 2D interpolation
        self.assertFalse(models.itu1144.is_regular_grid(np.zeros((1, 4)), np.zeros((1, 4))))
        self.assertFalse(models.itu1144.is_regular_grid(np.zeros((4, 1)), np.zeros((4, 1))))

        # Regular descending-latitude grid for nearest_2D_interpolator
        lat_1d = np.linspace(5.0, -2.0, 8)
        lon_1d = np.linspace(0.0, 7.0, 8)
        lons, lats = np.meshgrid(lon_1d, lat_1d)
        vals = 2.0 * lats - 3.0 * lons + 5.0

        nearest_reg = models.itu1144.nearest_2D_interpolator(lats, lons, vals)
        pts = np.array([[1.1, 2.9], [4.9, 6.1]])
        expected_near = np.array(
            [
                2.0 * 1.0 - 3.0 * 3.0 + 5.0,
                2.0 * 5.0 - 3.0 * 6.0 + 5.0,
            ]
        )
        np.testing.assert_allclose(nearest_reg(pts), expected_near, atol=1e-12)

        # Arbitrary (sheared) grid exercises griddata fallback for all 3 methods
        lats_sheared = lats + 0.1 * lons
        vals_arb = 2.0 * lats_sheared - 3.0 * lons + 5.0
        pts_arb = np.array([[1.5, 2.5], [2.5, 3.5]])
        expected_arb = 2.0 * pts_arb[:, 0] - 3.0 * pts_arb[:, 1] + 5.0

        nearest_arb = models.itu1144.nearest_2D_interpolator(lats_sheared, lons, vals_arb)
        bilinear_arb = models.itu1144.bilinear_2D_interpolator(lats_sheared, lons, vals_arb)
        bicubic_arb = models.itu1144.bicubic_2D_interpolator(lats_sheared, lons, vals_arb)
        self.assertEqual(nearest_arb(pts_arb).shape, (2,))
        np.testing.assert_allclose(bilinear_arb(pts_arb), expected_arb, atol=1e-12)
        np.testing.assert_allclose(bicubic_arb(pts_arb), expected_arb, atol=1e-10)

    def test_regular_interpolators_ascending_and_descending_axes(self):
        lat_asc = np.linspace(-2.0, 5.0, 8)
        lon_asc = np.linspace(0.0, 7.0, 8)
        lons, lats = np.meshgrid(lon_asc, lat_asc)
        vals = 2.0 * lats - 3.0 * lons + 5.0
        pts = np.array([[1.25, 3.75], [0.0, 2.0], [4.5, 6.25]])
        expected = 2.0 * pts[:, 0] - 3.0 * pts[:, 1] + 5.0

        for fn in (models.itu1144.bilinear_2D_interpolator, models.itu1144.nearest_2D_interpolator):
            f_asc = fn(lats, lons, vals)
            f_desc = fn(lats[::-1, ::-1], lons[::-1, ::-1], vals[::-1, ::-1])
            np.testing.assert_allclose(f_asc(pts), f_desc(pts), atol=1e-12)
        np.testing.assert_allclose(models.itu1144.bilinear_2D_interpolator(lats, lons, vals)(pts), expected, atol=1e-12)

    def test_bilinear_trapezoidal_interpolation(self):
        # Trapezoid: bottom row lat0=0, lon in [0, 4]; top row lat1=2, lon in [1, 3]
        lat0, lat1 = 0.0, 2.0
        lon_a, lon_b = 0.0, 4.0
        lon_c, lon_d = 1.0, 3.0

        # Exact linear function f(lat, lon) = 3*lat - 2*lon + 7
        def f(la, lo):
            return 3.0 * la - 2.0 * lo + 7.0

        x_a, x_b = f(lat0, lon_a), f(lat0, lon_b)
        x_c, x_d = f(lat1, lon_c), f(lat1, lon_d)

        # Corners reproduce exact values
        self.assertAlmostEqual(
            models.itu1144.bilinear_trapezoidal_interpolation(
                lat0, lon_a, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d
            ),
            x_a,
            places=12,
        )
        self.assertAlmostEqual(
            models.itu1144.bilinear_trapezoidal_interpolation(
                lat1, lon_d, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d
            ),
            x_d,
            places=12,
        )

        # Interior points reproduce linear field exactly (scalar and array)
        lats_t = np.array([0.5, 1.0, 1.5])
        lons_t = np.array([1.5, 2.0, 2.25])
        res = models.itu1144.bilinear_trapezoidal_interpolation(
            lats_t, lons_t, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d
        )
        np.testing.assert_allclose(res, f(lats_t, lons_t), atol=1e-12)

        # Reduces to square bilinear formula when lon_a == lon_c and lon_b == lon_d
        val_sq = models.itu1144.bilinear_trapezoidal_interpolation(
            0.25, 0.75, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 2.0, 4.0, 8.0
        )
        expected_sq = 1.0 * 0.75 * 0.25 + 2.0 * 0.75 * 0.75 + 4.0 * 0.25 * 0.25 + 8.0 * 0.25 * 0.75
        self.assertAlmostEqual(val_sq, expected_sq, places=12)

    def test_gaussian_quadrature_official_itu_tables_and_integration(self):
        # Invalid node counts raise ValueError
        for bad_n in (0, -4, 3.5, True):
            with self.assertRaises(ValueError):
                models.itu1144.gaussian_quadrature_nodes_weights(bad_n)

        # Odd and small n match numpy.polynomial.legendre.leggauss
        for n in (1, 2, 3, 5, 11):
            X, W = models.itu1144.gaussian_quadrature_nodes_weights(n)
            X_ref, W_ref = np.polynomial.legendre.leggauss(n)
            np.testing.assert_allclose(X, X_ref, atol=1e-14, rtol=1e-14)
            np.testing.assert_allclose(W, W_ref, atol=1e-14, rtol=1e-14)

        # Validate against all 5 official ITU-R P.1144-13 supplemental files
        data_dir = test_data / "1144"
        for n in (16, 32, 64, 128, 256):
            ref_path = data_dir / f"GaussQuadrature_{n}.txt"
            ref = np.loadtxt(ref_path, skiprows=1)
            X, W = models.itu1144.gaussian_quadrature_nodes_weights(n)
            np.testing.assert_allclose(X, ref[:, 1], atol=1e-14, rtol=1e-14)
            np.testing.assert_allclose(W, ref[:, 2], atol=1e-14, rtol=1e-14)

        # Single integral: exact for polynomials up to degree 2n-1, constant, and sin(x)
        self.assertAlmostEqual(float(models.itu1144.gaussian_quadrature_1d(lambda x: 5.0, 1.0, 4.0, n=4)), 15.0, places=12)
        self.assertAlmostEqual(
            float(models.itu1144.gaussian_quadrature_1d(lambda x: x**7 + 3.0 * x**2, 0.0, 2.0, n=4)),
            2.0**8 / 8.0 + 2.0**3,
            places=12,
        )
        self.assertAlmostEqual(float(models.itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=16)), 2.0, places=14)

        # Double integral: int_0^2 int_0^1 x^2 * y^3 dx dy = (1/3) * (16/4) = 4/3
        val_2d = float(models.itu1144.gaussian_quadrature_2d(lambda x, y: (x**2) * (y**3), 0.0, 1.0, 0.0, 2.0, n=4))
        self.assertAlmostEqual(val_2d, 4.0 / 3.0, places=12)
        self.assertAlmostEqual(
            float(models.itu1144.gaussian_quadrature_2d(lambda x, y: 2.5, -1.0, 1.0, 0.0, 3.0, n=2)), 15.0, places=12
        )

    def test_masked_bilinear_helpers(self):
        # Zero weights mask NaN and Inf corners cleanly without poisoning
        corners = (np.array([2.0, 5.0]), np.array([np.nan, np.inf]), np.array([np.inf, np.nan]), np.array([3.0, 4.0]))
        weights = (np.array([1.0, 0.25]), np.array([0.0, 0.0]), np.array([0.0, 0.0]), np.array([0.0, 0.75]))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            combined = models.itu1144.masked_bilinear_combine(corners, weights)
        self.assertEqual(len(caught), 0)
        np.testing.assert_allclose(combined, np.array([2.0, 4.25]))

        lat_axis = np.array([0.0, 1.0])
        lon_axis = np.array([0.0, 1.0])
        vals = np.array([[10.0, np.nan], [20.0, np.inf]])
        res = models.itu1144.bilinear_interp_2d_regular(
            lat_axis, lon_axis, vals, np.array([0.0, 0.5, -1.0]), np.array([0.0, 0.0, 0.0])
        )
        np.testing.assert_allclose(res[:2], np.array([10.0, 15.0]))
        self.assertTrue(np.isnan(res[2]))


@pytest.mark.parametrize("bad_val", [np.nan, np.inf, -np.inf])
def test_bicubic_finite_node_adjacent_to_nonfinite_cell(bad_val: float) -> None:
    lats, lons = np.meshgrid(np.arange(5, dtype=float), np.arange(5, dtype=float), indexing="ij")
    vals = np.ones((5, 5), dtype=float)
    vals[2, 2] = bad_val
    interp = itu1144.bicubic_2D_interpolator(lats, lons, vals)
    for r in range(5):
        for c in range(5):
            if (r, c) == (2, 2):
                continue
            out = interp((float(r), float(c)))
            np.testing.assert_allclose(out, 1.0, atol=1e-12)


@pytest.mark.parametrize("bad_val", [np.nan, np.inf, -np.inf])
def test_bilinear_finite_node_adjacent_to_nonfinite_cell(bad_val: float) -> None:
    lats, lons = np.meshgrid(np.arange(5, dtype=float), np.arange(5, dtype=float), indexing="ij")
    vals = np.ones((5, 5), dtype=float)
    vals[2, 2] = bad_val
    interp = itu1144.bilinear_2D_interpolator(lats, lons, vals)
    for r in range(5):
        for c in range(5):
            if (r, c) == (2, 2):
                continue
            out = interp((float(r), float(c)))
            np.testing.assert_allclose(out, 1.0, atol=1e-12)


@pytest.mark.parametrize("fn_name", ["bilinear_2D_interpolator", "bicubic_2D_interpolator"])
def test_arbitrary_grid_finite_node_adjacent_to_nan(fn_name: str) -> None:
    ax = np.array([0.0, 1.0, 2.5, 4.0])
    lats, lons = np.meshgrid(ax, ax, indexing="ij")
    vals = np.ones((4, 4), dtype=float)
    vals[1, 1] = np.nan
    interp = getattr(itu1144, fn_name)(lats, lons, vals)
    out = interp(np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]))
    np.testing.assert_allclose(out, 1.0, atol=1e-12)


@pytest.mark.parametrize("bad_val", [np.nan, np.inf, -np.inf])
def test_bilinear_trapezoidal_finite_corner_and_edge(bad_val: float) -> None:
    corner = itu1144.bilinear_trapezoidal_interpolation(0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 5.0, 2.0, 3.0, bad_val)
    np.testing.assert_allclose(corner, 5.0, atol=1e-12)
    edge = itu1144.bilinear_trapezoidal_interpolation(0.0, 0.5, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 2.0, 4.0, bad_val, 8.0)
    np.testing.assert_allclose(edge, 3.0, atol=1e-12)


def test_bilinear_trapezoidal_antimeridian_wrap() -> None:
    out = itu1144.bilinear_trapezoidal_interpolation(0.5, 180.0, 0.0, 1.0, 179.0, -179.0, 179.0, -179.0, 0.0, 2.0, 0.0, 2.0)
    np.testing.assert_allclose(out, 1.0, atol=1e-12)


def test_bicubic_3d_query_matches_elementwise() -> None:
    lats, lons = np.meshgrid(np.arange(5, dtype=float), np.arange(5, dtype=float), indexing="ij")
    vals = 2.0 * lats + 3.0 * lons
    interp = itu1144.bicubic_2D_interpolator(lats, lons, vals)
    q = np.array([[[1.5, 2.5], [2.0, 2.0]], [[3.0, 1.0], [0.5, 0.5]]])
    out = interp(q)
    assert out.shape == (2, 2)
    for i in range(2):
        for j in range(2):
            expected = interp(q[i, j])[0]
            np.testing.assert_allclose(out[i, j], expected, atol=1e-12)


def test_bicubic_rejects_mismatched_values_shape() -> None:
    lats, lons = np.meshgrid(np.arange(5, dtype=float), np.arange(5, dtype=float), indexing="ij")
    vals = np.ones((4, 4), dtype=float)
    with pytest.raises(ValueError, match="does not match grid shape"):
        itu1144.bicubic_2D_interpolator(lats, lons, vals)


@pytest.mark.parametrize(
    "fn_name",
    ["nearest_2D_interpolator", "bilinear_2D_interpolator", "bicubic_2D_interpolator"],
)
def test_arbitrary_grid_accepts_tuple_point(fn_name: str) -> None:
    ax = np.array([0.0, 1.0, 2.5, 4.0])
    lats, lons = np.meshgrid(ax, ax, indexing="ij")
    vals = lats + lons
    interp = getattr(itu1144, fn_name)(lats, lons, vals)
    out = interp((1.0, 2.5))
    np.testing.assert_allclose(out, 3.5, atol=1e-12)


def test_gaussian_quadrature_scalar_callable() -> None:
    out_math = itu1144.gaussian_quadrature_1d(math.sin, 0.0, math.pi, n=16)
    np.testing.assert_allclose(out_math, 2.0, rtol=1e-12)
    out_branch = itu1144.gaussian_quadrature_1d(lambda x: x if x > 0 else -x, -1.0, 1.0, n=32)
    np.testing.assert_allclose(out_branch, 1.0, rtol=1e-2)


def test_gaussian_quadrature_preserves_astropy_units() -> None:
    q1 = itu1144.gaussian_quadrature_1d(lambda x: x * u.m, 0.0, 2.0, n=8)
    assert isinstance(q1, u.Quantity) and q1.unit == u.m
    np.testing.assert_allclose(q1.value, 2.0, rtol=1e-12)

    q2 = itu1144.gaussian_quadrature_1d(lambda x: x**2, 0.0 * u.m, 1.0 * u.km, n=8)
    assert isinstance(q2, u.Quantity)
    np.testing.assert_allclose(q2.to_value(u.km**3), 1.0 / 3.0, rtol=1e-12)

    q2d = itu1144.gaussian_quadrature_2d(lambda x, y: x * y, 0.0 * u.m, 2.0 * u.m, 0.0 * u.s, 3.0 * u.s, n=8)
    assert isinstance(q2d, u.Quantity)
    np.testing.assert_allclose(q2d.to_value(u.m**2 * u.s**2), 9.0, rtol=1e-12)


def test_is_regular_grid_rejects_skewed_tiny_step() -> None:
    ax = np.arange(4, dtype=float) * 1e-8
    lats, lons = np.meshgrid(ax, ax, indexing="ij")
    lats_skew = lats + 0.5 * lons
    assert not itu1144.is_regular_grid(lats_skew, lons)
