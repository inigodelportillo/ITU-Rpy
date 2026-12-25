"""Fuzz and invariant tests for Recommendation ITU-R P.1144 (versions 3–13)."""

from __future__ import annotations

import math

import astropy.units as u
import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss
from scipy.spatial import QhullError

from itur.models import itu1144
from test.fuzz.fuzz_utils import assert_all_finite, make_rng

ALL_VERSIONS = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
TRAP_VERSIONS = [7, 8, 9, 10, 11, 12, 13]
NO_TRAP_VERSIONS = [3, 4, 5, 6]
QUAD_VERSIONS = [10, 11, 12, 13]
QUAD_GENERAL_VERSIONS = [11, 12, 13]
NO_QUAD_VERSIONS = [3, 4, 5, 6, 7, 8, 9]
V10_QUAD_COUNTS = (16, 32, 64, 128, 256)


@pytest.fixture(autouse=True)
def _restore_default_version():
    prev = itu1144.get_version()
    yield
    itu1144.change_version(prev)


def _make_regular_grid(lat_1d: np.ndarray, lon_1d: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return np.meshgrid(lat_1d, lon_1d, indexing="ij")


# ---------------------------------------------------------------------------
# Version parity and feature gates
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_version_parity_and_feature_gates(version: int) -> None:
    lat_1d = np.linspace(-2.0, 5.0, 8)
    lon_1d = np.linspace(0.0, 7.0, 8)
    lats, lons = _make_regular_grid(lat_1d, lon_1d)
    rng = make_rng(114400)
    vals = rng.normal(size=lats.shape)
    pts = np.array([[0.3, 1.4], [1.25, 3.75], [2.5, 4.5], [0.0, 2.0], [4.5, 6.25]])
    trap_args = (1.0, 2.0, 0.0, 2.0, 0.0, 4.0, 1.0, 3.0, 7.0, -1.0, 11.0, 7.0)

    itu1144.change_version(13)
    ref_near = itu1144.nearest_2D_interpolator(lats, lons, vals)(pts)
    ref_lin = itu1144.bilinear_2D_interpolator(lats, lons, vals)(pts)
    ref_cub = itu1144.bicubic_2D_interpolator(lats, lons, vals)(pts)
    ref_trap = itu1144.bilinear_trapezoidal_interpolation(*trap_args)
    ref_x32, ref_w32 = itu1144.gaussian_quadrature_nodes_weights(32)
    ref_1d = itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=32)
    ref_2d = itu1144.gaussian_quadrature_2d(lambda x, y: (x**2) * (y**3), 0.0, 1.0, 0.0, 2.0, n=32)

    itu1144.change_version(version)
    assert itu1144.get_version() == version

    np.testing.assert_array_equal(itu1144.nearest_2D_interpolator(lats, lons, vals)(pts), ref_near)
    np.testing.assert_allclose(itu1144.bilinear_2D_interpolator(lats, lons, vals)(pts), ref_lin, rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(itu1144.bicubic_2D_interpolator(lats, lons, vals)(pts), ref_cub, rtol=0.0, atol=1e-14)

    if version in NO_TRAP_VERSIONS:
        with pytest.raises(NotImplementedError):
            itu1144.bilinear_trapezoidal_interpolation(*trap_args)
    else:
        got_trap = itu1144.bilinear_trapezoidal_interpolation(*trap_args)
        np.testing.assert_allclose(got_trap, ref_trap, rtol=0.0, atol=1e-14)

    if version in NO_QUAD_VERSIONS:
        with pytest.raises(NotImplementedError):
            itu1144.gaussian_quadrature_nodes_weights(32)
        with pytest.raises(NotImplementedError):
            itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=32)
        with pytest.raises(NotImplementedError):
            itu1144.gaussian_quadrature_2d(lambda x, y: x + y, 0.0, 1.0, 0.0, 1.0, n=32)
    else:
        x32, w32 = itu1144.gaussian_quadrature_nodes_weights(32)
        np.testing.assert_allclose(x32, ref_x32, rtol=0.0, atol=1e-14)
        np.testing.assert_allclose(w32, ref_w32, rtol=0.0, atol=1e-14)
        np.testing.assert_allclose(itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=32), ref_1d, atol=1e-14)
        np.testing.assert_allclose(
            itu1144.gaussian_quadrature_2d(lambda x, y: (x**2) * (y**3), 0.0, 1.0, 0.0, 2.0, n=32),
            ref_2d,
            atol=1e-14,
        )
        if version == 10:
            for n_bad in (1, 2, 5, 15, 17, 63, 65, 512):
                with pytest.raises(ValueError):
                    itu1144.gaussian_quadrature_nodes_weights(n_bad)
                with pytest.raises(ValueError):
                    itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=n_bad)
                with pytest.raises(ValueError):
                    itu1144.gaussian_quadrature_2d(lambda x, y: x + y, 0.0, 1.0, 0.0, 1.0, n=n_bad)
        else:
            x7, w7 = itu1144.gaussian_quadrature_nodes_weights(7)
            assert x7.shape == (7,)
            assert w7.shape == (7,)


# ---------------------------------------------------------------------------
# is_regular_grid
# ---------------------------------------------------------------------------


def test_is_regular_grid_valid_and_invalid_cases() -> None:
    # Valid regular grids
    assert bool(itu1144.is_regular_grid(*_make_regular_grid(np.array([0.0, 1.0]), np.array([0.0, 1.0]))))
    assert bool(itu1144.is_regular_grid(*_make_regular_grid(np.array([1.0, 0.0]), np.array([5.0, 2.0]))))
    assert bool(
        itu1144.is_regular_grid(
            *_make_regular_grid(
                np.linspace(-90.0, 90.0, 37, dtype=np.float32),
                np.linspace(-180.0, 180.0, 73, dtype=np.float32),
            )
        )
    )
    assert bool(itu1144.is_regular_grid(*_make_regular_grid(np.array([0.0, 1e8, 2e8]), np.array([0.0, 1e8, 2e8]))))
    assert bool(
        itu1144.is_regular_grid(
            *_make_regular_grid(np.array([3, 2, 1, 0], dtype=np.uint8), np.array([0, 1, 2, 3], dtype=np.uint8))
        )
    )

    # Invalid / non-regular grids
    assert not bool(itu1144.is_regular_grid(None, None))
    assert not bool(itu1144.is_regular_grid(0.0, 0.0))
    assert not bool(itu1144.is_regular_grid(np.arange(4.0), np.arange(4.0)))
    assert not bool(itu1144.is_regular_grid(np.zeros((1, 4)), np.arange(4.0)[None, :]))
    assert not bool(itu1144.is_regular_grid(np.arange(4.0)[:, None], np.zeros((4, 1))))
    assert not bool(itu1144.is_regular_grid(np.empty((0, 0)), np.empty((0, 0))))
    assert not bool(itu1144.is_regular_grid(np.zeros((2, 3)), np.zeros((3, 2))))
    assert not bool(itu1144.is_regular_grid(np.array([[0.0, 0.0], [0.0, 0.0]]), np.array([[0.0, 1.0], [0.0, 1.0]])))
    assert not bool(itu1144.is_regular_grid(*_make_regular_grid(np.array([0.0, 1.0, 2.0]), np.array([0.0, 1.0, 1.0]))))
    assert not bool(
        itu1144.is_regular_grid(*_make_regular_grid(np.array([0.0, 1.0, 0.0, 1.0]), np.array([0.0, 1.0, 2.0, 3.0])))
    )
    assert not bool(itu1144.is_regular_grid(*_make_regular_grid(np.array([0.0, 1.0, 3.0]), np.array([0.0, 1.0, 2.0]))))

    # Non-finite coordinates
    with_nan = np.array([[0.0, 0.0], [1.0, np.nan]])
    lons2 = np.array([[0.0, 1.0], [0.0, 1.0]])
    assert not bool(itu1144.is_regular_grid(with_nan, lons2))
    with_inf = np.array([[0.0, 0.0], [np.inf, np.inf]])
    assert not bool(itu1144.is_regular_grid(with_inf, lons2))
    with np.errstate(invalid="ignore"):
        assert not bool(itu1144.is_regular_grid(np.full((3, 3), np.inf), np.full((3, 3), np.inf)))


def test_is_regular_grid_sheared_and_random_fuzz() -> None:
    rng = make_rng(114401)
    for _ in range(40):
        nr = int(rng.integers(2, 12))
        nc = int(rng.integers(2, 12))
        dlat = float(rng.choice([-1.0, 1.0]) * 10.0 ** rng.uniform(-3, 2))
        dlon = float(rng.choice([-1.0, 1.0]) * 10.0 ** rng.uniform(-3, 2))
        lat0 = float(rng.uniform(-90.0, 90.0))
        lon0 = float(rng.uniform(-180.0, 180.0))
        lats, lons = _make_regular_grid(lat0 + dlat * np.arange(nr), lon0 + dlon * np.arange(nc))
        assert bool(itu1144.is_regular_grid(lats, lons))

        # Apply noticeable shear -> must be False
        skew = float(max(abs(dlat), 1e-4) * 0.25)
        lats_skew = lats + skew * (lons - lon0) / max(abs(dlon), 1e-12)
        assert not bool(itu1144.is_regular_grid(lats_skew, lons))


@pytest.mark.xfail(
    reason=(
        "is_regular_grid uses absolute atol=1e-7 in the orthogonality check (itu1144.py:134), "
        "so a strongly skewed grid with step 1e-8 is misclassified as regular."
    ),
    strict=True,
)
def test_is_regular_grid_rejects_skewed_tiny_step_grid() -> None:
    lats, lons = _make_regular_grid(np.arange(4.0) * 1e-8, np.arange(4.0) * 1e-8)
    lats_skewed = lats + 0.5 * lons
    lons_skewed = lons + 0.5 * lats
    assert not bool(itu1144.is_regular_grid(lats_skewed, lons_skewed))


# ---------------------------------------------------------------------------
# 2D interpolators: regular grids
# ---------------------------------------------------------------------------


def test_regular_interpolators_random_fuzz_and_exact_nodes() -> None:
    itu1144.change_version(13)
    rng = make_rng(114402)
    for _ in range(15):
        nr = int(rng.integers(4, 15))
        nc = int(rng.integers(4, 15))
        lat_1d = np.linspace(float(rng.uniform(-90, -10)), float(rng.uniform(10, 90)), nr)
        lon_1d = np.linspace(float(rng.uniform(-180, -10)), float(rng.uniform(10, 180)), nc)
        if rng.random() < 0.5:
            lat_1d = lat_1d[::-1]
        if rng.random() < 0.5:
            lon_1d = lon_1d[::-1]
        lats, lons = _make_regular_grid(lat_1d, lon_1d)
        vals = rng.uniform(-100.0, 100.0, size=(nr, nc))

        f_near = itu1144.nearest_2D_interpolator(lats, lons, vals)
        f_lin = itu1144.bilinear_2D_interpolator(lats, lons, vals)
        f_cub = itu1144.bicubic_2D_interpolator(lats, lons, vals)

        # Exact reproduction at all grid nodes
        grid_pts = np.column_stack([lats.ravel(), lons.ravel()])
        grid_vals = vals.ravel()
        np.testing.assert_allclose(f_near(grid_pts), grid_vals, rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(f_lin(grid_pts), grid_vals, rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(f_cub(grid_pts), grid_vals, rtol=0.0, atol=1e-11)

        # Random interior query points
        q_lat = rng.uniform(float(np.min(lat_1d)), float(np.max(lat_1d)), size=80)
        q_lon = rng.uniform(float(np.min(lon_1d)), float(np.max(lon_1d)), size=80)
        q = np.column_stack([q_lat, q_lon])

        v_near = assert_all_finite(f_near(q), label="nearest")
        v_lin = assert_all_finite(f_lin(q), label="bilinear")
        assert_all_finite(f_cub(q), label="bicubic")

        vmin, vmax = float(np.min(vals)), float(np.max(vals))
        assert np.all((v_near >= vmin) & (v_near <= vmax))
        assert np.all((v_lin >= vmin - 1e-12) & (v_lin <= vmax + 1e-12))


def test_regular_interpolators_polynomial_reproduction() -> None:
    itu1144.change_version(13)
    lats, lons = _make_regular_grid(np.arange(8, dtype=float), np.arange(8, dtype=float))
    rng = make_rng(114403)
    pts_int = rng.uniform(1.0, 6.0, size=(60, 2))
    pts_outer = np.array([[0.25, 0.5], [0.5, 3.7], [3.2, 0.4], [6.6, 4.1], [2.3, 6.8]])
    pts_all = np.vstack([pts_int, pts_outer])

    # Constant polynomial: exact everywhere (including outer ring for bicubic)
    v_const = np.full_like(lats, 7.5)
    np.testing.assert_allclose(itu1144.nearest_2D_interpolator(lats, lons, v_const)(pts_all), 7.5, atol=1e-13)
    np.testing.assert_allclose(itu1144.bilinear_2D_interpolator(lats, lons, v_const)(pts_all), 7.5, atol=1e-13)
    np.testing.assert_allclose(itu1144.bicubic_2D_interpolator(lats, lons, v_const)(pts_all), 7.5, atol=1e-13)

    # Linear polynomial: bilinear exact everywhere; Catmull-Rom bicubic exact in interior
    def lin_fn(y, x):
        return 2.0 + 3.0 * y - 5.0 * x

    v_lin = lin_fn(lats, lons)
    np.testing.assert_allclose(
        itu1144.bilinear_2D_interpolator(lats, lons, v_lin)(pts_all),
        lin_fn(pts_all[:, 0], pts_all[:, 1]),
        atol=1e-12,
    )
    np.testing.assert_allclose(
        itu1144.bicubic_2D_interpolator(lats, lons, v_lin)(pts_int),
        lin_fn(pts_int[:, 0], pts_int[:, 1]),
        atol=1e-12,
    )
    # In the unpadded outer 1-cell ring, weight normalization preserves constants
    # but does not reproduce linear functions (documented in findings_itu1144.md).
    outer_err = float(
        np.max(
            np.abs(itu1144.bicubic_2D_interpolator(lats, lons, v_lin)(pts_outer) - lin_fn(pts_outer[:, 0], pts_outer[:, 1]))
        )
    )
    assert outer_err > 1e-2

    # Quadratic polynomial: Catmull-Rom (a=-0.5) bicubic is exact in interior
    def quad_fn(y, x):
        return 1.0 + y**2 + x**2 + 2.0 * y * x

    v_quad = quad_fn(lats, lons)
    np.testing.assert_allclose(
        itu1144.bicubic_2D_interpolator(lats, lons, v_quad)(pts_int),
        quad_fn(pts_int[:, 0], pts_int[:, 1]),
        atol=1e-11,
    )


def test_regular_interpolators_continuity_across_cell_boundaries() -> None:
    itu1144.change_version(13)
    rng = make_rng(114404)
    lats, lons = _make_regular_grid(np.arange(7, dtype=float), np.arange(7, dtype=float))
    vals = rng.normal(size=lats.shape)
    f_lin = itu1144.bilinear_2D_interpolator(lats, lons, vals)
    f_cub = itu1144.bicubic_2D_interpolator(lats, lons, vals)

    eps = 1e-6
    for r0 in [1.0, 2.0, 3.0, 4.0, 5.0]:
        for c0 in [0.43, 3.37, 5.61]:
            pts = np.array([[r0 - eps, c0], [r0, c0], [r0 + eps, c0]])
            v_l = f_lin(pts)
            v_c = f_cub(pts)
            assert np.max(np.abs(v_l - v_l[1])) < 1e-4
            assert np.max(np.abs(v_c - v_c[1])) < 1e-4

            # Also check symmetric column boundaries
            pts_c = np.array([[c0, r0 - eps], [c0, r0], [c0, r0 + eps]])
            assert np.max(np.abs(f_cub(pts_c) - f_cub(pts_c)[1])) < 1e-4


def test_regular_interpolators_descending_axis_parity_and_oob() -> None:
    itu1144.change_version(13)
    rng = make_rng(114405)
    lats, lons = _make_regular_grid(np.arange(7, dtype=float), np.arange(7, dtype=float))
    vals = rng.normal(size=lats.shape)
    pts = np.array([[0.3, 0.7], [1.5, 2.5], [3.2, 4.8], [5.9, 5.1], [0.0, 0.0], [6.0, 6.0]])

    ref_n = itu1144.nearest_2D_interpolator(lats, lons, vals)(pts)
    ref_l = itu1144.bilinear_2D_interpolator(lats, lons, vals)(pts)
    ref_c = itu1144.bicubic_2D_interpolator(lats, lons, vals)(pts)

    for flip_lat, flip_lon in ((True, False), (False, True), (True, True)):
        la = lats[::-1, :] if flip_lat else lats
        lo = lons[::-1, :] if flip_lat else lons
        va = vals[::-1, :] if flip_lat else vals
        if flip_lon:
            la, lo, va = la[:, ::-1], lo[:, ::-1], va[:, ::-1]
        np.testing.assert_array_equal(itu1144.nearest_2D_interpolator(la, lo, va)(pts), ref_n)
        np.testing.assert_allclose(itu1144.bilinear_2D_interpolator(la, lo, va)(pts), ref_l, rtol=0.0, atol=1e-14)
        np.testing.assert_allclose(itu1144.bicubic_2D_interpolator(la, lo, va)(pts), ref_c, rtol=0.0, atol=1e-14)

    # Out-of-bounds, NaN, Inf queries return NaN; empty returns (0,)
    oob = np.array([[-0.1, 1.0], [6.1, 1.0], [1.0, -0.1], [1.0, 6.1], [np.nan, 1.0], [1.0, np.inf], [-np.inf, 1.0]])
    for factory in (itu1144.nearest_2D_interpolator, itu1144.bilinear_2D_interpolator, itu1144.bicubic_2D_interpolator):
        f = factory(lats, lons, vals)
        assert np.all(np.isnan(f(oob)))
        assert f(np.empty((0, 2))).shape == (0,)


def test_regular_interpolators_dtypes_and_tiny_grids() -> None:
    itu1144.change_version(13)
    lats, lons = _make_regular_grid(np.arange(5, dtype=float), np.arange(5, dtype=float))
    for dt in (np.int8, np.int32, np.uint8, np.float32):
        vals = np.arange(25).reshape(5, 5).astype(dt)
        q = np.array([[1.5, 2.5]])
        assert itu1144.bilinear_2D_interpolator(lats, lons, vals)(q)[0] == pytest.approx(10.0)
        assert itu1144.bicubic_2D_interpolator(lats, lons, vals)(q)[0] == pytest.approx(10.0)

    # Tiny regular grids (2x2 and 3x3 fall back to griddata for bicubic)
    for sz in (2, 3):
        la, lo = _make_regular_grid(np.arange(sz, dtype=float), np.arange(sz, dtype=float))
        va = 2.0 * la + 3.0 * lo
        q = np.array([[0.5, 0.5]])
        assert np.isfinite(itu1144.nearest_2D_interpolator(la, lo, va)(q)[0])
        assert itu1144.bilinear_2D_interpolator(la, lo, va)(q)[0] == pytest.approx(2.5)
        assert itu1144.bicubic_2D_interpolator(la, lo, va)(q)[0] == pytest.approx(2.5, abs=1e-6)

    # Collinear / duplicate coordinate grids: nearest works, linear/cubic raise QhullError
    for la, lo, va in (
        (np.zeros((1, 4)), np.arange(4.0)[None, :], np.arange(4.0)[None, :]),
        (np.zeros((2, 2)), np.zeros((2, 2)), np.ones((2, 2))),
    ):
        assert np.isfinite(itu1144.nearest_2D_interpolator(la, lo, va)(np.array([[0.5, 0.5]]))[0])
        with pytest.raises(QhullError):
            itu1144.bilinear_2D_interpolator(la, lo, va)(np.array([[0.5, 0.5]]))
        with pytest.raises(QhullError):
            itu1144.bicubic_2D_interpolator(la, lo, va)(np.array([[0.5, 0.5]]))


@pytest.mark.parametrize("bad_val", [np.nan, np.inf, -np.inf])
@pytest.mark.xfail(
    reason=(
        "bicubic_2D_interpolator (_bicubic_2D_interpolator_reg, itu1144.py:278-286) multiplies "
        "zero kernel weights K(±1)=K(±2)=0 by NaN/Inf stencil entries, turning exact finite "
        "grid nodes adjacent to NaN/Inf cells into NaN via IEEE 0.0*NaN / 0.0*Inf."
    ),
    strict=True,
)
def test_bicubic_finite_node_adjacent_to_nonfinite_cell(bad_val: float) -> None:
    itu1144.change_version(13)
    lats, lons = _make_regular_grid(np.arange(5, dtype=float), np.arange(5, dtype=float))
    vals = np.ones((5, 5), dtype=float)
    vals[2, 2] = bad_val
    f = itu1144.bicubic_2D_interpolator(lats, lons, vals)
    with np.errstate(invalid="ignore"):
        got = f(np.array([[1.0, 1.0], [1.0, 2.0], [2.0, 1.0], [1.0, 3.0], [3.0, 3.0], [0.0, 0.0]]))
    np.testing.assert_allclose(got, 1.0, rtol=0.0, atol=1e-12)


@pytest.mark.parametrize("bad_val", [np.nan, np.inf, -np.inf])
@pytest.mark.xfail(
    reason=(
        "bilinear_2D_interpolator (via RegularGridInterpolator linear, itu1144.py:186-194) "
        "produces NaN on exact finite grid nodes whose selected cell contains NaN/Inf "
        "(e.g. nodes (1,1), (1,2), (2,1) when cell (2,2) is NaN/Inf) due to 0.0*NaN / 0.0*Inf."
    ),
    strict=True,
)
def test_bilinear_finite_node_adjacent_to_nonfinite_cell(bad_val: float) -> None:
    itu1144.change_version(13)
    lats, lons = _make_regular_grid(np.arange(5, dtype=float), np.arange(5, dtype=float))
    vals = np.ones((5, 5), dtype=float)
    vals[2, 2] = bad_val
    f = itu1144.bilinear_2D_interpolator(lats, lons, vals)
    got = f(np.array([[1.0, 1.0], [1.0, 2.0], [2.0, 1.0]]))
    np.testing.assert_allclose(got, 1.0, rtol=0.0, atol=1e-12)


@pytest.mark.xfail(
    reason=(
        "_bicubic_2D_interpolator_reg (itu1144.py:248-250) indexes vect_arr[:, 0] and "
        "vect_arr[:, 1] instead of vect_arr[..., 0] and vect_arr[..., 1], silently corrupting "
        "3D+ query arrays of shape (..., 2) instead of matching element-wise evaluation."
    ),
    strict=True,
)
def test_bicubic_3d_query_matches_elementwise() -> None:
    itu1144.change_version(13)
    lats, lons = _make_regular_grid(np.arange(5, dtype=float), np.arange(5, dtype=float))
    vals = np.arange(25, dtype=float).reshape(5, 5)
    f = itu1144.bicubic_2D_interpolator(lats, lons, vals)
    q3 = np.array([[[1.5, 2.5], [2.0, 2.0]], [[3.0, 1.0], [0.5, 0.5]]])
    got = f(q3)
    expected = f(q3.reshape(-1, 2)).reshape(2, 2)
    np.testing.assert_allclose(got, expected, rtol=0.0, atol=1e-12)


@pytest.mark.xfail(
    reason=(
        "_bicubic_2D_interpolator_reg (itu1144.py:215-288) does not validate that values.shape "
        "matches lats_o.shape/lons_o.shape and silently interpolates (4, 4) data on a (5, 5) grid."
    ),
    strict=True,
)
def test_bicubic_rejects_mismatched_values_shape() -> None:
    itu1144.change_version(13)
    lats, lons = _make_regular_grid(np.arange(5, dtype=float), np.arange(5, dtype=float))
    with pytest.raises(ValueError):
        itu1144.bicubic_2D_interpolator(lats, lons, np.zeros((4, 4)))


# ---------------------------------------------------------------------------
# 2D interpolators: arbitrary / non-uniform grids and re-exported griddata
# ---------------------------------------------------------------------------


def test_arbitrary_grid_interpolators_and_griddata() -> None:
    itu1144.change_version(13)
    lat_1d = np.array([0.0, 1.0, 3.0, 6.0, 10.0])
    lon_1d = np.array([0.0, 2.0, 5.0, 9.0, 14.0])
    lats, lons = _make_regular_grid(lat_1d, lon_1d)
    assert not bool(itu1144.is_regular_grid(lats, lons))

    def lin_fn(y, x):
        return 1.5 + 2.0 * y - 0.5 * x

    vals = lin_fn(lats, lons)
    q = np.array([[0.5, 1.0], [2.0, 4.0], [4.5, 7.0], [8.0, 11.0]])
    expected = lin_fn(q[:, 0], q[:, 1])

    f_near = itu1144.nearest_2D_interpolator(lats, lons, vals)
    f_lin = itu1144.bilinear_2D_interpolator(lats, lons, vals)
    f_cub = itu1144.bicubic_2D_interpolator(lats, lons, vals)

    assert_all_finite(f_near(q), label="arb nearest")
    np.testing.assert_allclose(f_lin(q), expected, atol=1e-12)
    np.testing.assert_allclose(f_cub(q), expected, atol=1e-5)
    # Outside convex hull -> NaN for linear/cubic
    assert np.all(np.isnan(f_lin(np.array([[-1.0, 0.0], [20.0, 20.0]]))))
    assert np.all(np.isnan(f_cub(np.array([[-1.0, 0.0], [20.0, 20.0]]))))

    # Direct smoke check for re-exported scipy.interpolate.griddata
    pts = np.column_stack([lats.ravel(), lons.ravel()])
    np.testing.assert_allclose(itu1144.griddata(pts, vals.ravel(), q, method="linear"), expected, atol=1e-12)
    np.testing.assert_allclose(itu1144.griddata(pts, vals.ravel(), q, method="cubic"), expected, atol=1e-5)
    assert_all_finite(itu1144.griddata(pts, vals.ravel(), q, method="nearest"), label="griddata nearest")


@pytest.mark.parametrize("factory_name", ["nearest_2D_interpolator", "bilinear_2D_interpolator", "bicubic_2D_interpolator"])
@pytest.mark.xfail(
    reason=(
        "Arbitrary-grid interpolators (itu1144.py:177-212) slice x[:, 0], x[:, 1] without "
        "np.atleast_2d(x), raising TypeError on single 1D/tuple points unlike regular-grid interpolators."
    ),
    strict=True,
)
def test_arbitrary_grid_interpolator_accepts_tuple_point(factory_name: str) -> None:
    itu1144.change_version(13)
    lats, lons = _make_regular_grid(np.array([0.0, 1.0, 3.0, 6.0]), np.array([0.0, 2.0, 5.0, 9.0]))
    vals = np.ones((4, 4), dtype=float)
    f = getattr(itu1144, factory_name)(lats, lons, vals)
    assert float(np.asarray(f((1.0, 2.0))).ravel()[0]) == pytest.approx(1.0)


@pytest.mark.parametrize("factory_name", ["bilinear_2D_interpolator", "bicubic_2D_interpolator"])
@pytest.mark.xfail(
    reason=(
        "Arbitrary-grid linear/cubic interpolators (scipy griddata) propagate NaN onto exact "
        "finite nodes sharing a Delaunay simplex with a NaN vertex."
    ),
    strict=True,
)
def test_arbitrary_grid_finite_node_adjacent_to_nan(factory_name: str) -> None:
    itu1144.change_version(13)
    lats, lons = _make_regular_grid(np.array([0.0, 1.0, 3.0, 6.0]), np.array([0.0, 2.0, 5.0, 9.0]))
    vals = np.ones((4, 4), dtype=float)
    vals[1, 1] = np.nan
    f = getattr(itu1144, factory_name)(lats, lons, vals)
    np.testing.assert_allclose(f(np.array([[0.0, 0.0]])), 1.0, atol=1e-12)


# ---------------------------------------------------------------------------
# bilinear_trapezoidal_interpolation (v7–v13)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [7, 13])
def test_bilinear_trapezoidal_corners_linear_and_bounds(version: int) -> None:
    itu1144.change_version(version)
    rng = make_rng(114406 + version)

    for _ in range(50):
        lat0 = float(rng.uniform(-80.0, 80.0))
        dlat = float(rng.choice([-1.0, 1.0]) * rng.uniform(0.1, 10.0))
        lat1 = lat0 + dlat
        lon_a = float(rng.uniform(-170.0, 160.0))
        lon_b = lon_a + float(rng.uniform(0.2, 10.0))
        lon_c = lon_a + float(rng.uniform(-0.5, 1.5))
        lon_d = lon_c + float(rng.uniform(0.2, 10.0))

        # Exact linear function on arbitrary trapezoid
        c0, c1, c2 = rng.normal(scale=10.0, size=3)

        def lin_fn(la, lo, c0=c0, c1=c1, c2=c2):
            return c0 + c1 * la + c2 * lo

        xa, xb = lin_fn(lat0, lon_a), lin_fn(lat0, lon_b)
        xc, xd = lin_fn(lat1, lon_c), lin_fn(lat1, lon_d)

        # Corners
        assert itu1144.bilinear_trapezoidal_interpolation(
            lat0, lon_a, lat0, lat1, lon_a, lon_b, lon_c, lon_d, xa, xb, xc, xd
        ) == pytest.approx(xa, abs=1e-11)
        assert itu1144.bilinear_trapezoidal_interpolation(
            lat0, lon_b, lat0, lat1, lon_a, lon_b, lon_c, lon_d, xa, xb, xc, xd
        ) == pytest.approx(xb, abs=1e-11)
        assert itu1144.bilinear_trapezoidal_interpolation(
            lat1, lon_c, lat0, lat1, lon_a, lon_b, lon_c, lon_d, xa, xb, xc, xd
        ) == pytest.approx(xc, abs=1e-11)
        assert itu1144.bilinear_trapezoidal_interpolation(
            lat1, lon_d, lat0, lat1, lon_a, lon_b, lon_c, lon_d, xa, xb, xc, xd
        ) == pytest.approx(xd, abs=1e-11)

        # Interior points (scalar vs vectorized parity + bounds + linear exactness)
        ts = rng.uniform(0.0, 1.0, size=10)
        ss = rng.uniform(0.0, 1.0, size=10)
        q_lat = lat0 + ts * (lat1 - lat0)
        l_left = lon_a + ts * (lon_c - lon_a)
        l_right = lon_b + ts * (lon_d - lon_b)
        q_lon = l_left + ss * (l_right - l_left)

        got_arr = itu1144.bilinear_trapezoidal_interpolation(
            q_lat, q_lon, lat0, lat1, lon_a, lon_b, lon_c, lon_d, xa, xb, xc, xd
        )
        exp_arr = lin_fn(q_lat, q_lon)
        np.testing.assert_allclose(got_arr, exp_arr, rtol=1e-11, atol=1e-11)
        got_s0 = itu1144.bilinear_trapezoidal_interpolation(
            float(q_lat[0]), float(q_lon[0]), lat0, lat1, lon_a, lon_b, lon_c, lon_d, xa, xb, xc, xd
        )
        assert got_s0 == pytest.approx(float(got_arr[0]), abs=1e-12)
        xmin, xmax = min(xa, xb, xc, xd), max(xa, xb, xc, xd)
        assert np.all((got_arr >= xmin - 1e-11) & (got_arr <= xmax + 1e-11))


def test_bilinear_trapezoidal_continuity_and_degenerate_cells() -> None:
    itu1144.change_version(13)
    # Continuity across shared latitude row between two stacked trapezoids
    eps = 1e-7
    lat0, lat1, lat2 = 0.0, 1.0, 2.0
    v_low = itu1144.bilinear_trapezoidal_interpolation(lat1 - eps, 1.5, lat0, lat1, 0.0, 4.0, 0.5, 3.5, 1.0, 5.0, 2.0, 8.0)
    v_at = itu1144.bilinear_trapezoidal_interpolation(lat1, 1.5, lat1, lat2, 0.5, 3.5, 1.0, 3.0, 2.0, 8.0, 4.0, 6.0)
    v_high = itu1144.bilinear_trapezoidal_interpolation(lat1 + eps, 1.5, lat1, lat2, 0.5, 3.5, 1.0, 3.0, 2.0, 8.0, 4.0, 6.0)
    assert abs(v_low - v_at) < 1e-5
    assert abs(v_high - v_at) < 1e-5

    # Degenerate trapezoid (lat0 == lat1): scalar raises ZeroDivisionError, array returns NaN
    with pytest.raises(ZeroDivisionError):
        itu1144.bilinear_trapezoidal_interpolation(0.0, 0.5, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 2.0, 3.0, 4.0)
    with np.errstate(invalid="ignore"):
        out_deg = itu1144.bilinear_trapezoidal_interpolation(
            np.array([0.0]), np.array([0.5]), 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 2.0, 3.0, 4.0
        )
    assert np.isnan(out_deg[0])

    # Pinched trapezoid (denominator == 0 at t=0.5)
    with pytest.raises(ZeroDivisionError):
        itu1144.bilinear_trapezoidal_interpolation(0.5, 0.5, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 2.0, 3.0, 4.0)

    # Astropy Quantity inputs preserve units cleanly
    q_res = itu1144.bilinear_trapezoidal_interpolation(
        0.5 * u.deg,
        0.5 * u.deg,
        0.0 * u.deg,
        1.0 * u.deg,
        0.0 * u.deg,
        1.0 * u.deg,
        0.0 * u.deg,
        1.0 * u.deg,
        1.0 * u.K,
        2.0 * u.K,
        3.0 * u.K,
        4.0 * u.K,
    )
    assert q_res.unit == u.K
    assert q_res.value == pytest.approx(2.5)


@pytest.mark.parametrize("bad_val", [np.nan, np.inf, -np.inf])
@pytest.mark.xfail(
    reason=(
        "bilinear_trapezoidal_interpolation (itu1144.py:324) multiplies zero weights by unused "
        "corners, turning exact finite corners/edges into NaN via IEEE 0.0*NaN / 0.0*Inf."
    ),
    strict=True,
)
def test_bilinear_trapezoidal_finite_corner_and_edge_with_nonfinite_neighbor(bad_val: float) -> None:
    itu1144.change_version(13)
    got_corner = itu1144.bilinear_trapezoidal_interpolation(0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 5.0, 2.0, 3.0, bad_val)
    got_edge = itu1144.bilinear_trapezoidal_interpolation(0.0, 0.5, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 3.0, bad_val, 4.0)
    assert got_corner == pytest.approx(5.0)
    assert got_edge == pytest.approx(2.0)


@pytest.mark.xfail(
    reason=(
        "bilinear_trapezoidal_interpolation (itu1144.py:323) does not unwrap longitudes across "
        "the ±180° antimeridian, interpolating across 358° instead of 2°."
    ),
    strict=True,
)
def test_bilinear_trapezoidal_antimeridian_wrap() -> None:
    itu1144.change_version(13)
    got = itu1144.bilinear_trapezoidal_interpolation(0.0, 180.0, 0.0, 1.0, 179.0, -179.0, 179.0, -179.0, 0.0, 2.0, 0.0, 2.0)
    assert got == pytest.approx(1.0, abs=1e-9)


# ---------------------------------------------------------------------------
# Gaussian quadrature nodes, weights, 1D, and 2D (v10–v13)
# ---------------------------------------------------------------------------


def test_gaussian_quadrature_nodes_weights_invariants() -> None:
    itu1144.change_version(13)
    node_counts = [*list(range(1, 49)), 64, 99, 100, 128, 256]
    for n in node_counts:
        x, w = itu1144.gaussian_quadrature_nodes_weights(n)
        assert x.shape == (n,)
        assert w.shape == (n,)
        assert_all_finite(x, label=f"X n={n}")
        assert_all_finite(w, label=f"W n={n}")
        assert np.all((x > -1.0) & (x < 1.0))
        assert np.all(w > 0.0)
        assert np.sum(w) == pytest.approx(2.0, abs=1e-13)
        np.testing.assert_allclose(x, -x[::-1], rtol=0.0, atol=1e-14)
        np.testing.assert_allclose(w, w[::-1], rtol=0.0, atol=1e-14)
        if n > 1:
            assert np.all(np.diff(x) > 0.0)

        x_ref, w_ref = leggauss(n)
        np.testing.assert_allclose(x, x_ref, rtol=0.0, atol=1e-13)
        np.testing.assert_allclose(w, w_ref, rtol=0.0, atol=1e-12)


@pytest.mark.parametrize(
    "bad_n",
    [
        0,
        -1,
        -32,
        True,
        False,
        np.bool_(True),
        np.bool_(False),
        1.0,
        4.5,
        np.nan,
        np.inf,
        None,
        "4",
        4 + 0j,
        np.float64(4.0),
        [4],
    ],
)
def test_gaussian_quadrature_invalid_n_rejected(bad_n) -> None:
    for version in (10, 13):
        itu1144.change_version(version)
        with pytest.raises(ValueError):
            itu1144.gaussian_quadrature_nodes_weights(bad_n)
        with pytest.raises(ValueError):
            itu1144.gaussian_quadrature_1d(np.sin, 0.0, 1.0, n=bad_n)
        with pytest.raises(ValueError):
            itu1144.gaussian_quadrature_2d(lambda x, y: x + y, 0.0, 1.0, 0.0, 1.0, n=bad_n)


def test_gaussian_quadrature_valid_numpy_integers_and_v10_tables() -> None:
    for version in (10, 13):
        itu1144.change_version(version)
        for n_val in (np.int8(16), np.int32(32), np.int64(64), np.uint8(128)):
            x, w = itu1144.gaussian_quadrature_nodes_weights(n_val)
            assert x.shape == (int(n_val),)
            assert w.shape == (int(n_val),)


def test_gaussian_quadrature_1d_and_2d_exactness_and_identities() -> None:
    itu1144.change_version(13)
    # Exact monomial integration up to degree 2n-1 on [-1, 1]
    for n in (1, 2, 3, 4, 5, 8, 12, 16):
        for deg in range(2 * n):
            exact = 0.0 if deg % 2 == 1 else 2.0 / (deg + 1)
            got = float(itu1144.gaussian_quadrature_1d(lambda x, d=deg: x**d, -1.0, 1.0, n=n))
            assert got == pytest.approx(exact, abs=1e-13)

    # Interval additivity, reversal antisymmetry, zero-length, linearity
    rng = make_rng(114407)
    for _ in range(15):
        a, b = sorted(rng.uniform(-5.0, 5.0, size=2).tolist())
        m = 0.5 * (a + b)

        def fn(x):
            return np.sin(x) + 0.3 * np.exp(0.2 * x)

        i_ab = float(itu1144.gaussian_quadrature_1d(fn, a, b, n=32))
        i_ba = float(itu1144.gaussian_quadrature_1d(fn, b, a, n=32))
        i_am = float(itu1144.gaussian_quadrature_1d(fn, a, m, n=32))
        i_mb = float(itu1144.gaussian_quadrature_1d(fn, m, b, n=32))
        assert i_ab == pytest.approx(i_am + i_mb, abs=1e-12)
        assert i_ba == pytest.approx(-i_ab, abs=1e-12)
        assert float(itu1144.gaussian_quadrature_1d(fn, a, a, n=8)) == pytest.approx(0.0, abs=1e-15)

    # Constant, 0D, int, bool, vector, complex integrands
    assert float(itu1144.gaussian_quadrature_1d(lambda x: 5, 0.0, 2.0, n=4)) == pytest.approx(10.0)
    assert float(itu1144.gaussian_quadrature_1d(lambda x: True, 0.0, 2.0, n=4)) == pytest.approx(2.0)
    assert float(itu1144.gaussian_quadrature_1d(lambda x: np.array(3.0), 0.0, 2.0, n=4)) == pytest.approx(6.0)
    np.testing.assert_allclose(
        itu1144.gaussian_quadrature_1d(lambda x: np.stack([x, x**2], axis=-1), 0.0, 2.0, n=4),
        np.array([2.0, 8.0 / 3.0]),
        atol=1e-13,
    )
    np.testing.assert_allclose(
        itu1144.gaussian_quadrature_1d(lambda x: np.exp(1j * x), 0.0, np.pi, n=16),
        2.0j,
        atol=1e-13,
    )

    # NaN / Inf bounds yield NaN cleanly
    with np.errstate(invalid="ignore"):
        assert np.isnan(float(itu1144.gaussian_quadrature_1d(np.sin, np.nan, 1.0, n=8)))
        assert np.isnan(float(itu1144.gaussian_quadrature_1d(np.exp, -np.inf, 0.0, n=8)))
        assert np.isnan(float(itu1144.gaussian_quadrature_2d(lambda x, y: x + y, np.nan, 1.0, 0.0, 1.0, n=4)))

    # 2D exactness, asymmetry, reversal signs, zero-area
    assert float(itu1144.gaussian_quadrature_2d(lambda x, y: (x**2) * y, 0.0, 2.0, 0.0, 3.0, n=4)) == pytest.approx(
        12.0, abs=1e-13
    )
    assert float(itu1144.gaussian_quadrature_2d(lambda x, y: x**2, 0.0, 3.0, 0.0, 2.0, n=4)) == pytest.approx(18.0, abs=1e-13)
    assert float(itu1144.gaussian_quadrature_2d(lambda x, y: y**2, 0.0, 3.0, 0.0, 2.0, n=4)) == pytest.approx(8.0, abs=1e-13)
    assert float(itu1144.gaussian_quadrature_2d(lambda x, y: 1.0, 2.0, 0.0, 3.0, 0.0, n=4)) == pytest.approx(6.0, abs=1e-13)
    assert float(itu1144.gaussian_quadrature_2d(lambda x, y: 1.0, 2.0, 0.0, 0.0, 3.0, n=4)) == pytest.approx(-6.0, abs=1e-13)
    assert float(itu1144.gaussian_quadrature_2d(lambda x, y: x + y, 1.0, 1.0, 0.0, 3.0, n=4)) == pytest.approx(0.0, abs=1e-15)
    np.testing.assert_allclose(
        itu1144.gaussian_quadrature_2d(lambda x, y: np.stack([x, y], axis=-1), 0.0, 1.0, 0.0, 2.0, n=4),
        np.array([1.0, 2.0]),
        atol=1e-13,
    )


@pytest.mark.xfail(
    reason=(
        "gaussian_quadrature_1d docstring (itu1144.py:812) claims func may accept a scalar, "
        "but lines 374/386 always pass full arrays, crashing on scalar-only callables like math.sin."
    ),
    strict=True,
)
def test_gaussian_quadrature_1d_scalar_only_callable() -> None:
    itu1144.change_version(13)
    got = float(itu1144.gaussian_quadrature_1d(math.sin, 0.0, np.pi, n=16))
    assert got == pytest.approx(2.0, abs=1e-12)


@pytest.mark.xfail(
    reason=(
        "gaussian_quadrature_1d (itu1144.py:374) wraps func(X_prime) with np.asarray(...), "
        "stripping Astropy Quantity units from the integrand."
    ),
    strict=True,
)
def test_gaussian_quadrature_1d_preserves_integrand_quantity_units() -> None:
    itu1144.change_version(13)
    got = itu1144.gaussian_quadrature_1d(lambda x: x * u.m, 0.0, 2.0, n=8)
    assert isinstance(got, u.Quantity)
    assert got.to_value(u.m) == pytest.approx(2.0, abs=1e-12)


@pytest.mark.xfail(
    reason=(
        "gaussian_quadrature_1d (itu1144.py:374) strips units from func(X_prime) while keeping "
        "units on W_prime, yielding wrong units (m instead of m^3) and a 1e6x magnitude error "
        "for mixed-unit bounds [0 m, 1 km]."
    ),
    strict=True,
)
def test_gaussian_quadrature_1d_quantity_bounds_units() -> None:
    itu1144.change_version(13)
    got = itu1144.gaussian_quadrature_1d(lambda x: x**2, 0.0 * u.m, 1.0 * u.km, n=8)
    assert got.unit.is_equivalent(u.m**3)
    assert got.to_value(u.km**3) == pytest.approx(1.0 / 3.0, rel=1e-12)


@pytest.mark.xfail(
    reason=(
        "gaussian_quadrature_2d (itu1144.py:386) strips units from func(xx, zz) while keeping "
        "units on W_prime/Y_prime, returning <Quantity 9. m s> instead of 9. m^2 s^2."
    ),
    strict=True,
)
def test_gaussian_quadrature_2d_quantity_bounds_units() -> None:
    itu1144.change_version(13)
    got = itu1144.gaussian_quadrature_2d(lambda x, y: x * y, 0.0 * u.m, 2.0 * u.m, 0.0 * u.s, 3.0 * u.s, n=8)
    assert got.unit.is_equivalent(u.m**2 * u.s**2)
    assert got.to_value(u.m**2 * u.s**2) == pytest.approx(9.0, rel=1e-12)
