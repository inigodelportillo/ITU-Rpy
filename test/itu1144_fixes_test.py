"""Regression tests for ITU-R P.1144 (itu1144) fuzz findings."""

from __future__ import annotations

import math

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu1144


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
