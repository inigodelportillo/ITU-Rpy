"""Deterministic fuzz and invariant test suite for ITU-R P.1510 (versions 0, 1).

Covers both public model functions:
  - ``surface_mean_temperature`` (K) — P.1510-0 and P.1510-1
  - ``surface_month_mean_temperature`` (K) — P.1510-1 (raises ``NotImplementedError`` on P.1510-0)

Also exercises ``change_version`` / ``get_version`` validation, raw data grids
(``1510/v0_*.npz`` and ``1510/v1_*.npz``), wrap-around and pole invariants,
bilinear cell bounds, spatial/temporal continuity, annual vs. calendar-weighted
monthly consistency, month-index validation, scalar-vs-array consistency,
Astropy unit conversions, and edge/invalid coordinate handling.

Confirmed bugs / specification-level inconsistencies discovered by fuzzing are
encoded with ``@pytest.mark.xfail(strict=True)`` so CI stays green while
tracking every detected issue.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu1510
from itur.utils import dataset_dir, load_data
from test.fuzz.fuzz_utils import (
    assert_all_finite,
    assert_continuous,
    assert_in_range,
    assert_scalar_matches_array,
    find_jumps,
    make_rng,
    to_float_array,
)

VERSIONS = (1, 0)
MONTHS = tuple(range(1, 13))
DAYS_365_25 = np.array([31.0, 28.25, 31.0, 30.0, 31.0, 30.0, 31.0, 31.0, 30.0, 31.0, 30.0, 31.0])
DAYS_365 = np.array([31.0, 28.0, 31.0, 30.0, 31.0, 30.0, 31.0, 31.0, 30.0, 31.0, 30.0, 31.0])
DAYS_366 = np.array([31.0, 29.0, 31.0, 30.0, 31.0, 30.0, 31.0, 31.0, 30.0, 31.0, 30.0, 31.0])
DATA_DIR = dataset_dir / "1510"

# Physically plausible bounds for global annual/monthly 2 m mean surface temperatures (K).
# Earth extreme recorded air temperatures are ~184 K (Vostok) to ~330 K (Death Valley);
# monthly/annual 0.75-1.5 deg means stay well inside [200, 320] K.
TEMP_MIN_K = 200.0
TEMP_MAX_K = 320.0


@pytest.fixture(scope="module", autouse=True)
def _restore_global_version():
    """Preserve global model version for itu1510 after this module."""
    orig = itu1510.get_version()
    try:
        yield
    finally:
        itu1510.change_version(orig)


@pytest.fixture(scope="module")
def raw_v0() -> dict[str, np.ndarray]:
    """Load raw ITU-R P.1510-0 grids once per module."""
    return {
        "lat": load_data(DATA_DIR / "v0_lat.npz"),
        "lon": load_data(DATA_DIR / "v0_lon.npz"),
        "temp": load_data(DATA_DIR / "v0_temp.npz"),
    }


@pytest.fixture(scope="module")
def raw_v1() -> dict[str, np.ndarray]:
    """Load raw ITU-R P.1510-1 annual and monthly grids once per module."""
    return {
        "lat": load_data(DATA_DIR / "v1_lat.npz"),
        "lon": load_data(DATA_DIR / "v1_lon.npz"),
        "annual": load_data(DATA_DIR / "v1_t_annual.npz"),
        "months": np.stack([load_data(DATA_DIR / f"v1_t_month{m:02d}.npz") for m in MONTHS], axis=0),
    }


def _use_version(ver: int) -> None:
    if itu1510.get_version() != ver:
        itu1510.change_version(ver)


# ---------------------------------------------------------------------------
# 1. Raw data grid integrity (NaN/Inf, geometry, seams, poles, outliers)
# ---------------------------------------------------------------------------


def test_raw_v0_grid_integrity(raw_v0: dict[str, np.ndarray]) -> None:
    lat = raw_v0["lat"]
    lon = raw_v0["lon"]
    temp = raw_v0["temp"]

    assert lat.shape == (121, 241)
    assert lon.shape == (121, 241)
    assert temp.shape == (121, 241)
    assert temp.dtype == np.float64

    assert_all_finite(lat, label="v0_lat")
    assert_all_finite(lon, label="v0_lon")
    assert_in_range(temp, TEMP_MIN_K, TEMP_MAX_K, label="v0_temp")

    # Orthogonal regular 1.5-deg grid: lat +90 -> -90, lon 0 -> 360
    assert float(lat.min()) == -90.0
    assert float(lat.max()) == 90.0
    assert float(lon.min()) == 0.0
    assert float(lon.max()) == 360.0
    assert np.all(np.diff(lat, axis=1) == 0.0)
    assert np.all(np.diff(lon, axis=0) == 0.0)
    np.testing.assert_array_equal(np.unique(np.diff(lat, axis=0)), np.array([-1.5]))
    np.testing.assert_array_equal(np.unique(np.diff(lon, axis=1)), np.array([1.5]))
    assert np.unique(lat[:, 0]).size == lat.shape[0]
    assert np.unique(lon[0, :]).size == lon.shape[1]

    # Exact seam periodicity (0 deg == 360 deg) and exact pole constancy
    np.testing.assert_array_equal(temp[:, 0], temp[:, -1])
    assert float(np.ptp(temp[0, :])) == 0.0
    assert float(np.ptp(temp[-1, :])) == 0.0

    # No extreme single-cell spikes beyond sharp mountain ranges (Hindu Kush/Himalayas/Andes)
    dlat = np.abs(np.diff(temp, axis=0))
    dlon = np.abs(np.diff(temp, axis=1))
    assert float(dlat.max()) < 40.0
    assert float(dlon.max()) < 30.0
    assert float(temp.min()) == pytest.approx(217.5, abs=1e-6)
    assert float(temp.max()) == pytest.approx(304.3, abs=1e-6)


def test_raw_v1_grid_integrity(raw_v1: dict[str, np.ndarray]) -> None:
    lat = raw_v1["lat"]
    lon = raw_v1["lon"]
    annual = raw_v1["annual"]
    months = raw_v1["months"]

    assert lat.shape == (241, 481)
    assert lon.shape == (241, 481)
    assert annual.shape == (241, 481)
    assert months.shape == (12, 241, 481)
    assert annual.dtype == np.float64
    assert months.dtype == np.float64

    assert_all_finite(lat, label="v1_lat")
    assert_all_finite(lon, label="v1_lon")
    assert_in_range(annual, TEMP_MIN_K, TEMP_MAX_K, label="v1_t_annual")

    # Orthogonal regular 0.75-deg grid: lat -90 -> +90, lon -180 -> +180
    assert float(lat.min()) == -90.0
    assert float(lat.max()) == 90.0
    assert float(lon.min()) == -180.0
    assert float(lon.max()) == 180.0
    assert np.all(np.diff(lat, axis=1) == 0.0)
    assert np.all(np.diff(lon, axis=0) == 0.0)
    np.testing.assert_array_equal(np.unique(np.diff(lat, axis=0)), np.array([0.75]))
    np.testing.assert_array_equal(np.unique(np.diff(lon, axis=1)), np.array([0.75]))
    assert np.unique(lat[:, 0]).size == lat.shape[0]
    assert np.unique(lon[0, :]).size == lon.shape[1]

    # Exact seam periodicity (-180 deg == +180 deg) and exact pole constancy
    np.testing.assert_array_equal(annual[:, 0], annual[:, -1])
    assert float(np.ptp(annual[0, :])) == 0.0
    assert float(np.ptp(annual[-1, :])) == 0.0

    # Check every monthly map for finiteness, physical range, seam, poles, and spikes
    for idx, m in enumerate(MONTHS):
        grid = months[idx]
        assert_in_range(grid, TEMP_MIN_K, TEMP_MAX_K, label=f"v1_t_month{m:02d}")
        np.testing.assert_array_equal(grid[:, 0], grid[:, -1])
        assert float(np.ptp(grid[0, :])) == 0.0
        assert float(np.ptp(grid[-1, :])) == 0.0
        assert float(np.abs(np.diff(grid, axis=0)).max()) < 20.0
        assert float(np.abs(np.diff(grid, axis=1)).max()) < 16.0

        # 4-neighbor Laplacian deviation check (no corrupted isolated pixels)
        nbr_mean = 0.25 * (
            np.roll(grid, 1, axis=0)[1:-1, :-1]
            + np.roll(grid, -1, axis=0)[1:-1, :-1]
            + np.roll(grid[:, :-1], 1, axis=1)[1:-1, :]
            + np.roll(grid[:, :-1], -1, axis=1)[1:-1, :]
        )
        max_dev = float(np.abs(grid[1:-1, :-1] - nbr_mean).max())
        assert max_dev < 8.0, f"Isolated spike in v1_t_month{m:02d}: max_dev={max_dev:.3f} K"

    nbr_ann = 0.25 * (
        np.roll(annual, 1, axis=0)[1:-1, :-1]
        + np.roll(annual, -1, axis=0)[1:-1, :-1]
        + np.roll(annual[:, :-1], 1, axis=1)[1:-1, :]
        + np.roll(annual[:, :-1], -1, axis=1)[1:-1, :]
    )
    assert float(np.abs(annual[1:-1, :-1] - nbr_ann).max()) < 8.0


def test_raw_v1_annual_matches_calendar_weighted_monthly_mean(raw_v1: dict[str, np.ndarray]) -> None:
    """P.1510-1 defines T_annual as the day-count-weighted average of the 12 monthly maps.

    Over 1979-2014 (36 years including 9 leap years), February averages 28.25 days (365.25 total).
    The published tables are rounded to 0.001 K, so the 365.25-day weighted mean matches to < 0.001 K.
    """
    annual = raw_v1["annual"]
    months = raw_v1["months"]

    avg_365_25 = np.tensordot(DAYS_365_25 / DAYS_365_25.sum(), months, axes=(0, 0))
    avg_365 = np.tensordot(DAYS_365 / DAYS_365.sum(), months, axes=(0, 0))
    avg_366 = np.tensordot(DAYS_366 / DAYS_366.sum(), months, axes=(0, 0))
    avg_unw = months.mean(axis=0)

    err_365_25 = float(np.max(np.abs(annual - avg_365_25)))
    err_365 = float(np.max(np.abs(annual - avg_365)))
    err_366 = float(np.max(np.abs(annual - avg_366)))
    err_unw = float(np.max(np.abs(annual - avg_unw)))

    assert err_365_25 < 1e-3, f"365.25-day weighted mean max error={err_365_25:.6f} K"
    assert err_365_25 < err_365 < err_366 < err_unw


def test_raw_v1_month_to_month_transitions(raw_v1: dict[str, np.ndarray]) -> None:
    """Month-to-month jumps (including Dec -> Jan) stay physically bounded globally."""
    months = raw_v1["months"]
    max_jumps = []
    for i in range(12):
        j = (i + 1) % 12
        diff = np.abs(months[j] - months[i])
        max_jump = float(diff.max())
        max_jumps.append(max_jump)
        # Highest real seasonal swing is Eastern Siberia / Yakutia (62.25 N, 135.0 E), Oct->Nov ~21.6 K
        assert max_jump < 25.0, f"Unexpectedly large monthly jump {i + 1:02d}->{j + 1:02d}: {max_jump:.3f} K"
    # Dec -> Jan should be moderate compared to autumn/spring continental transitions
    assert max_jumps[11] < 12.0


def test_raw_v0_laplacian_sharp_gradients_are_real_mountain_ranges(raw_v0: dict[str, np.ndarray]) -> None:
    """All >12 K Laplacian deviations in v0 lie in real high-relief zones (no corrupted ocean pixels)."""
    lat = raw_v0["lat"]
    lon = raw_v0["lon"]
    temp = raw_v0["temp"]
    nbr_mean = 0.25 * (
        np.roll(temp, 1, axis=0)[1:-1, :-1]
        + np.roll(temp, -1, axis=0)[1:-1, :-1]
        + np.roll(temp[:, :-1], 1, axis=1)[1:-1, :]
        + np.roll(temp[:, :-1], -1, axis=1)[1:-1, :]
    )
    dev = np.abs(temp[1:-1, :-1] - nbr_mean)
    assert float(dev.max()) < 16.0
    flagged = np.argwhere(dev > 12.0)
    assert len(flagged) <= 15
    for idx in flagged:
        la = float(lat[int(idx[0]) + 1, int(idx[1])])
        lo = float(lon[int(idx[0]) + 1, int(idx[1])])
        # Must fall in Caucasus/Tian Shan/Hindu Kush/Pamir (35-43 N, 40-81 E) or Andes (-28-10 N, 280-292 E)
        in_eurasia_mountains = (35.0 <= la <= 43.0) and (40.0 <= lo <= 81.0)
        in_andes = (-28.0 <= la <= 10.0) and (280.0 <= lo <= 292.0)
        assert in_eurasia_mountains or in_andes, f"Unexpected v0 spike at (lat={la}, lon={lo})"


# ---------------------------------------------------------------------------
# 2. Public API exact node reproduction, bilinear bounds, and physical sanity
# ---------------------------------------------------------------------------


def test_v1_public_api_exact_nodes_and_interpolated_annual_consistency(raw_v1: dict[str, np.ndarray]) -> None:
    _use_version(1)
    lat = raw_v1["lat"]
    lon = raw_v1["lon"]
    annual = raw_v1["annual"]
    months = raw_v1["months"]

    # Subsampled exact node check covers poles, seams, equator, and interior
    r_idx = np.arange(0, lat.shape[0], 12)
    c_idx = np.arange(0, lon.shape[1], 16)
    lat_sub = lat[np.ix_(r_idx, c_idx)]
    lon_sub = lon[np.ix_(r_idx, c_idx)]

    out_ann = itu1510.surface_mean_temperature(lat_sub, lon_sub)
    assert isinstance(out_ann, u.Quantity)
    assert out_ann.unit == u.Kelvin
    np.testing.assert_allclose(out_ann.value, annual[np.ix_(r_idx, c_idx)], rtol=0.0, atol=1e-12)

    for idx, m in enumerate(MONTHS):
        out_m = itu1510.surface_month_mean_temperature(lat_sub, lon_sub, m)
        assert isinstance(out_m, u.Quantity)
        assert out_m.unit == u.Kelvin
        np.testing.assert_allclose(out_m.value, months[idx][np.ix_(r_idx, c_idx)], rtol=0.0, atol=1e-12)

    # Bilinear interpolation commutes with weighted averaging: check on random off-grid points
    rng = make_rng(20261510)
    pts_lat = rng.uniform(-90.0, 90.0, size=400)
    pts_lon = rng.uniform(-360.0, 720.0, size=400)
    ann_pts = assert_in_range(
        itu1510.surface_mean_temperature(pts_lat, pts_lon),
        float(annual.min()),
        float(annual.max()),
        atol=1e-12,
        label="v1 annual bilinear global bounds",
    )
    mon_pts = np.stack([to_float_array(itu1510.surface_month_mean_temperature(pts_lat, pts_lon, m)) for m in MONTHS])
    for idx, m in enumerate(MONTHS):
        assert_in_range(
            mon_pts[idx],
            float(months[idx].min()),
            float(months[idx].max()),
            atol=1e-12,
            label=f"v1 month {m} bilinear global bounds",
        )
    weighted = np.tensordot(DAYS_365_25 / DAYS_365_25.sum(), mon_pts, axes=(0, 0))
    assert float(np.max(np.abs(ann_pts - weighted))) < 1e-3


def test_v1_bilinear_no_cell_overshoot(raw_v1: dict[str, np.ndarray]) -> None:
    """Every interpolated point must lie strictly within [min, max] of its 4 surrounding cell corners."""
    _use_version(1)
    rng = make_rng(20261511)
    lat_axis = raw_v1["lat"][:, 0]
    lon_axis = raw_v1["lon"][0, :]
    annual = raw_v1["annual"]

    i = rng.integers(0, lat_axis.size - 1, size=500)
    j = rng.integers(0, lon_axis.size - 1, size=500)
    fl = rng.uniform(0.0, 1.0, size=500)
    fo = rng.uniform(0.0, 1.0, size=500)
    q_lat = lat_axis[i] + fl * 0.75
    q_lon = lon_axis[j] + fo * 0.75

    corners = np.stack(
        [
            annual[i, j],
            annual[i + 1, j],
            annual[i, j + 1],
            annual[i + 1, j + 1],
        ],
        axis=0,
    )
    c_min = corners.min(axis=0)
    c_max = corners.max(axis=0)

    vals = assert_all_finite(itu1510.surface_mean_temperature(q_lat, q_lon), label="v1 cell overshoot")
    assert np.all(vals >= c_min - 1e-12)
    assert np.all(vals <= c_max + 1e-12)


def test_v1_seasonal_hemisphere_phase_and_pole_gradient() -> None:
    """Sanity-check orientation (flip_ud): NH warmer in Jul than Jan, SH warmer in Jan than Jul, Eq warmer than poles."""
    _use_version(1)
    # Boston (42.36 N, -71.06 E)
    boston_jan = float(itu1510.surface_month_mean_temperature(42.36, -71.06, 1).value)
    boston_jul = float(itu1510.surface_month_mean_temperature(42.36, -71.06, 7).value)
    assert boston_jul - boston_jan > 20.0

    # Sydney (-33.87 S, 151.21 E)
    sydney_jan = float(itu1510.surface_month_mean_temperature(-33.87, 151.21, 1).value)
    sydney_jul = float(itu1510.surface_month_mean_temperature(-33.87, 151.21, 7).value)
    assert sydney_jan - sydney_jul > 8.0

    # Annual equator > poles and North Pole > South Pole (Antarctic plateau elevation)
    eq = float(itu1510.surface_mean_temperature(0.0, 0.0).value)
    npole = float(itu1510.surface_mean_temperature(90.0, 0.0).value)
    spole = float(itu1510.surface_mean_temperature(-90.0, 0.0).value)
    assert eq > npole > spole


def test_v1_direct_instance_methods() -> None:
    inst = itu1510._ITU1510_1_()
    t_ann = inst.surface_mean_temperature(np.array([45.0]), np.array([10.0]))
    t_mon = inst.surface_month_mean_temperature(np.array([45.0]), np.array([10.0]), 6)
    _use_version(1)
    assert t_ann.shape == (1,)
    assert t_mon.shape == (1,)
    assert_all_finite(t_ann, label="v1 direct annual")
    assert_all_finite(t_mon, label="v1 direct monthly")
    np.testing.assert_allclose(t_ann[0], itu1510.surface_mean_temperature(45.0, 10.0).value, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(t_mon[0], itu1510.surface_month_mean_temperature(45.0, 10.0, 6).value, rtol=0.0, atol=1e-12)


def test_v0_public_api_exact_nodes_and_bilinear_bounds(raw_v0: dict[str, np.ndarray]) -> None:
    _use_version(0)
    lat = raw_v0["lat"]
    lon = raw_v0["lon"]
    temp = raw_v0["temp"]

    r_idx = np.arange(0, lat.shape[0], 6)
    c_idx = np.arange(0, lon.shape[1], 8)
    out = itu1510.surface_mean_temperature(lat[np.ix_(r_idx, c_idx)], lon[np.ix_(r_idx, c_idx)])
    assert isinstance(out, u.Quantity)
    assert out.unit == u.Kelvin
    np.testing.assert_allclose(out.value, temp[np.ix_(r_idx, c_idx)], rtol=0.0, atol=1e-12)

    rng = make_rng(20261512)
    pts_lat = rng.uniform(-90.0, 90.0, size=500)
    pts_lon = rng.uniform(-360.0, 720.0, size=500)
    assert_in_range(
        itu1510.surface_mean_temperature(pts_lat, pts_lon),
        float(temp.min()),
        float(temp.max()),
        atol=1e-12,
        label="v0 annual bilinear global bounds",
    )

    # Equator > North Pole > South Pole
    eq = float(itu1510.surface_mean_temperature(0.0, 0.0).value)
    npole = float(itu1510.surface_mean_temperature(90.0, 0.0).value)
    spole = float(itu1510.surface_mean_temperature(-90.0, 0.0).value)
    assert eq > npole > spole


def test_v0_vs_v1_global_agreement() -> None:
    """v0 and v1 should stay strongly correlated globally (differences mainly in Antarctica/high relief)."""
    lats = np.linspace(-90.0, 90.0, 121)
    lons = np.linspace(0.0, 360.0, 241)
    lat_g, lon_g = np.meshgrid(lats, lons, indexing="ij")

    _use_version(0)
    t0 = itu1510.surface_mean_temperature(lat_g, lon_g).value
    _use_version(1)
    t1 = itu1510.surface_mean_temperature(lat_g, lon_g).value

    diff = t1 - t0
    corr = float(np.corrcoef(t0.ravel(), t1.ravel())[0, 1])
    assert corr > 0.99
    assert abs(float(diff.mean())) < 1.5
    assert float(np.sqrt(np.mean(diff**2))) < 3.0
    assert float(np.max(np.abs(diff))) < 16.0


# ---------------------------------------------------------------------------
# 3. Wrap-around (+/-180, 0/360, +/-k*360), pole constancy, and continuity
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("ver", VERSIONS, ids=lambda v: f"v{v}")
def test_longitude_wrap_around_and_seam_continuity(ver: int) -> None:
    _use_version(ver)
    lats = np.linspace(-90.0, 90.0, 181)
    rng = make_rng(20261520 + ver)
    rand_lats = rng.uniform(-90.0, 90.0, size=100)
    rand_lons = rng.uniform(-180.0, 180.0, size=100)

    # Exact periodicity for multiples of 360 deg (small k where float64 retains precision)
    ref = to_float_array(itu1510.surface_mean_temperature(rand_lats, rand_lons))
    for k in (-3, -2, -1, 1, 2, 3):
        shifted = to_float_array(itu1510.surface_mean_temperature(rand_lats, rand_lons + 360.0 * k))
        np.testing.assert_allclose(shifted, ref, rtol=0.0, atol=1e-10)

    # Exact match at -180 vs +180 and 0 vs -0.0 vs 360 vs -1e-17 vs float32(-1e-8)
    v_neg180 = to_float_array(itu1510.surface_mean_temperature(lats, -180.0))
    v_pos180 = to_float_array(itu1510.surface_mean_temperature(lats, 180.0))
    np.testing.assert_allclose(v_neg180, v_pos180, rtol=0.0, atol=1e-12)

    v_zero = to_float_array(itu1510.surface_mean_temperature(lats, 0.0))
    for equiv_lon in (-0.0, 360.0, -360.0, -1e-17, np.float32(-1e-8)):
        v_eq = to_float_array(itu1510.surface_mean_temperature(lats, equiv_lon))
        np.testing.assert_allclose(v_eq, v_zero, rtol=0.0, atol=1e-12)

    # Near-seam continuity across +/-180 and 0/360
    for eps in (1e-12, 1e-9, 1e-6):
        left_180 = to_float_array(itu1510.surface_mean_temperature(lats, 180.0 - eps))
        right_180 = to_float_array(itu1510.surface_mean_temperature(lats, -180.0 + eps))
        right_180_alt = to_float_array(itu1510.surface_mean_temperature(lats, 180.0 + eps))
        np.testing.assert_allclose(left_180, right_180, rtol=0.0, atol=10.0 * eps)
        np.testing.assert_allclose(left_180, right_180_alt, rtol=0.0, atol=10.0 * eps)

        left_0 = to_float_array(itu1510.surface_mean_temperature(lats, 360.0 - eps))
        right_0 = to_float_array(itu1510.surface_mean_temperature(lats, 0.0 + eps))
        np.testing.assert_allclose(left_0, right_0, rtol=0.0, atol=20.0 * eps)


def test_v1_monthly_longitude_wrap_and_pole_constancy() -> None:
    _use_version(1)
    lons = np.linspace(-360.0, 360.0, 145)
    lats_check = np.array([-75.0, -30.0, 0.0, 30.0, 75.0])
    for m in MONTHS:
        # Poles must be constant across all longitudes (up to float64 rounding from bilinear weights)
        for pole in (-90.0, 90.0):
            vals = to_float_array(itu1510.surface_month_mean_temperature(pole, lons, m))
            assert_all_finite(vals, label=f"v1 m={m} pole={pole}")
            assert float(np.ptp(vals)) < 1e-12

        # Seam match at +/-180 and 0/360
        t_pos = to_float_array(itu1510.surface_month_mean_temperature(lats_check, 180.0, m))
        t_neg = to_float_array(itu1510.surface_month_mean_temperature(lats_check, -180.0, m))
        t_0 = to_float_array(itu1510.surface_month_mean_temperature(lats_check, 0.0, m))
        t_360 = to_float_array(itu1510.surface_month_mean_temperature(lats_check, 360.0, m))
        np.testing.assert_allclose(t_pos, t_neg, rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(t_0, t_360, rtol=0.0, atol=1e-12)


@pytest.mark.parametrize("ver", VERSIONS, ids=lambda v: f"v{v}")
def test_pole_longitude_constancy_and_transect_continuity(ver: int) -> None:
    _use_version(ver)
    lons = np.linspace(-360.0, 360.0, 361)
    for pole in (-90.0, 90.0):
        vals = to_float_array(itu1510.surface_mean_temperature(pole, lons))
        assert_all_finite(vals, label=f"v{ver} pole={pole}")
        assert float(np.ptp(vals)) < 1e-12

    # Fine longitude transects crossing both 0/360 and +/-180 seams (over ocean)
    lon_seam_180 = np.linspace(170.0, 190.0, 401)
    lon_seam_0 = np.linspace(-10.0, 10.0, 401)
    for lat_val in (-60.0, -30.0, 0.0, 30.0, 60.0):
        y_180 = to_float_array(itu1510.surface_mean_temperature(lat_val, lon_seam_180))
        y_0 = to_float_array(itu1510.surface_mean_temperature(lat_val, lon_seam_0))
        assert_continuous(lon_seam_180, y_180, abs_tol=1.0, label=f"v{ver} lon=180 lat={lat_val}")
        assert_continuous(lon_seam_0, y_0, abs_tol=1.0, label=f"v{ver} lon=0 lat={lat_val}")

    # Fine latitude transect over open Pacific (no sharp mountains) and full globe (incl. Antarctic escarpment)
    lat_pac = np.linspace(-60.0, 60.0, 481)
    y_pac = to_float_array(itu1510.surface_mean_temperature(lat_pac, -150.0))
    assert_continuous(lat_pac, y_pac, abs_tol=1.5, label=f"v{ver} Pacific transect lon=-150")
    lat_full = np.linspace(-90.0, 90.0, 721)
    y_full = to_float_array(itu1510.surface_mean_temperature(lat_full, -150.0))
    assert_continuous(lat_full, y_full, abs_tol=4.0, label=f"v{ver} full lat transect lon=-150")
    # Ensure no isolated step jump relative to neighboring steps across +/-180 seam
    assert find_jumps(lon_seam_180, to_float_array(itu1510.surface_mean_temperature(0.0, lon_seam_180)), abs_tol=0.5) == []


# ---------------------------------------------------------------------------
# 4. Month validation, v0 NotImplementedError, and version switching
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bad_m", [0, -1, -12, 13, 100, np.int64(0), np.int64(13), np.int8(-1), np.array(0)])
def test_v1_month_out_of_range_raises_value_error(bad_m) -> None:
    _use_version(1)
    with pytest.raises(ValueError, match="between 1 and 12"):
        itu1510.surface_month_mean_temperature(40.0, 10.0, bad_m)


@pytest.mark.parametrize(
    "bad_m",
    [
        1.0,
        1.5,
        np.float32(6.0),
        np.float64(6.0),
        np.array(1.0),
        np.nan,
        np.inf,
        -np.inf,
        True,
        False,
        np.bool_(True),
        np.bool_(False),
        np.array(True),
        None,
        "1",
        1 + 0j,
        np.complex128(6),
    ],
)
def test_v1_month_bad_type_raises_type_error(bad_m) -> None:
    _use_version(1)
    with pytest.raises(TypeError, match="must be an integer"):
        itu1510.surface_month_mean_temperature(40.0, 10.0, bad_m)


@pytest.mark.parametrize(
    ("bad_m_seq", "exc"),
    [
        ([1, 0], ValueError),
        ([1, 13], ValueError),
        ([1, 1.5], TypeError),
        ([1, "bad"], TypeError),
        ([True, False], TypeError),
        (np.array([1, 2], dtype=np.float64), TypeError),
    ],
)
def test_v1_month_sequence_invalid_element_raises(bad_m_seq, exc: type[Exception]) -> None:
    _use_version(1)
    with pytest.raises(exc):
        itu1510.surface_month_mean_temperature(40.0, 10.0, bad_m_seq)


@pytest.mark.parametrize(
    "good_m",
    [1, 12, np.int8(3), np.int16(6), np.int32(9), np.int64(12), np.uint8(1), np.uint64(7), np.array(5)],
)
def test_v1_month_valid_integer_types(good_m) -> None:
    _use_version(1)
    out = itu1510.surface_month_mean_temperature(40.0, 10.0, good_m)
    assert isinstance(out, u.Quantity)
    assert out.unit == u.Kelvin
    assert_in_range(out, TEMP_MIN_K, TEMP_MAX_K, label=f"v1 good_m={good_m!r}")


def test_v1_month_sequence_shapes_and_ordering() -> None:
    _use_version(1)
    # range, tuple, list, ndarray (int32 & object)
    ref_all = np.array([float(itu1510.surface_month_mean_temperature(40.0, 10.0, m).value) for m in MONTHS])
    np.testing.assert_allclose(itu1510.surface_month_mean_temperature(40.0, 10.0, range(1, 13)).value, ref_all)
    np.testing.assert_allclose(itu1510.surface_month_mean_temperature(40.0, 10.0, tuple(MONTHS)).value, ref_all)
    np.testing.assert_allclose(
        itu1510.surface_month_mean_temperature(40.0, 10.0, np.array(MONTHS, dtype=np.int32)).value, ref_all
    )
    np.testing.assert_allclose(
        itu1510.surface_month_mean_temperature(40.0, 10.0, np.array([1, 2], dtype=object)).value, ref_all[:2]
    )

    # Outer broadcasting: m broadcasts ahead of (lat, lon)
    lats = np.array([42.36, -33.87])
    lons = np.array([-71.06, 151.21])
    out = itu1510.surface_month_mean_temperature(lats, lons, [1, 7])
    assert out.shape == (2, 2)
    np.testing.assert_allclose(out.value[0], itu1510.surface_month_mean_temperature(lats, lons, 1).value)
    np.testing.assert_allclose(out.value[1], itu1510.surface_month_mean_temperature(lats, lons, 7).value)

    # Empty m returns empty array on v1
    out_empty = itu1510.surface_month_mean_temperature(40.0, 10.0, [])
    assert out_empty.unit == u.Kelvin
    assert out_empty.shape == (0,)

    # 2D m with scalar lat/lon preserves 2D shape
    out_2d = itu1510.surface_month_mean_temperature(40.0, 10.0, [[1, 2], [3, 4]])
    assert out_2d.shape == (2, 2)
    assert_in_range(out_2d, TEMP_MIN_K, TEMP_MAX_K, label="v1 2D m")


def test_v0_month_raises_not_implemented() -> None:
    _use_version(0)
    for m in (1, 12, [1, 2], 0, 13, 1.5, None, True, "1"):
        with pytest.raises(NotImplementedError):
            itu1510.surface_month_mean_temperature(40.0, 10.0, m)


@pytest.mark.parametrize("bad_ver", [-1, 2, 99, 1.5, "1", None])
def test_invalid_version_raises_value_error(bad_ver) -> None:
    orig = itu1510.get_version()
    with pytest.raises(ValueError, match="not implemented"):
        itu1510.change_version(bad_ver)
    assert itu1510.get_version() == orig


# ---------------------------------------------------------------------------
# 5. Scalar vs array consistency, broadcasting, units, and edge coordinates
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("ver", VERSIONS, ids=lambda v: f"v{v}")
def test_scalar_vs_array_and_broadcasting(ver: int) -> None:
    _use_version(ver)
    lats = np.array([-89.5, -33.87, 0.0, 42.36, 89.5])
    lons = np.array([-179.9, 151.21, 0.0, -71.06, 359.9])

    arr_out = itu1510.surface_mean_temperature(lats, lons)
    assert arr_out.unit == u.Kelvin
    assert arr_out.shape == (5,)
    for i in range(5):
        s_out = itu1510.surface_mean_temperature(float(lats[i]), float(lons[i]))
        assert_scalar_matches_array(s_out, arr_out, index=i, rtol=0.0, atol=1e-12, label=f"v{ver} annual i={i}")

    # Scalar lat + array lon and list lat + scalar lon
    mix_lon = itu1510.surface_mean_temperature(42.36, lons)
    assert mix_lon.shape == (5,)
    assert_scalar_matches_array(
        itu1510.surface_mean_temperature(42.36, float(lons[3])), mix_lon, index=3, rtol=0.0, atol=1e-12
    )
    mix_lat = itu1510.surface_mean_temperature(lats.tolist(), -71.06)
    assert mix_lat.shape == (5,)
    assert_scalar_matches_array(
        itu1510.surface_mean_temperature(float(lats[3]), -71.06), mix_lat, index=3, rtol=0.0, atol=1e-12
    )

    # Tuple and 2D meshgrid broadcasting
    tup_out = itu1510.surface_mean_temperature((40.0, 50.0), (10.0, 20.0))
    assert tup_out.shape == (2,)
    grid_out = itu1510.surface_mean_temperature(np.array([[40.0], [50.0]]), np.array([[10.0, 20.0, 30.0]]))
    assert grid_out.shape == (2, 3)

    # Empty sequences return empty Quantity
    empty_out = itu1510.surface_mean_temperature([], [])
    assert empty_out.unit == u.Kelvin
    assert empty_out.shape == (0,)

    # Mismatched shapes raise ValueError
    with pytest.raises(ValueError, match="broadcast"):
        itu1510.surface_mean_temperature([1.0, 2.0], [1.0, 2.0, 3.0])

    # Monthly scalar vs array (v1)
    if ver == 1:
        m_arr = itu1510.surface_month_mean_temperature(lats, lons, 7)
        assert m_arr.shape == (5,)
        for i in range(5):
            ms = itu1510.surface_month_mean_temperature(float(lats[i]), float(lons[i]), 7)
            assert_scalar_matches_array(ms, m_arr, index=i, rtol=0.0, atol=1e-12, label=f"v1 m=7 i={i}")


@pytest.mark.parametrize("ver", VERSIONS, ids=lambda v: f"v{v}")
def test_astropy_unit_conversions(ver: int) -> None:
    _use_version(ver)
    lat_deg = 45.0
    lon_deg = -90.0
    ref = itu1510.surface_mean_temperature(lat_deg, lon_deg)
    assert ref.unit == u.Kelvin

    # Equivalent angular units must agree exactly
    equiv_calls = [
        (lat_deg * u.deg, lon_deg * u.deg),
        (np.deg2rad(lat_deg) * u.rad, np.deg2rad(lon_deg) * u.rad),
        ((lat_deg * 60.0) * u.arcmin, (lon_deg * 60.0) * u.arcmin),
        ((lat_deg * 3600.0) * u.arcsec, (lon_deg * 3600.0) * u.arcsec),
        ((lat_deg / 360.0) * u.cycle, (lon_deg / 360.0) * u.cycle),
        (lat_deg * u.deg, lon_deg),
        (lat_deg, np.deg2rad(lon_deg) * u.rad),
    ]
    for la, lo in equiv_calls:
        out = itu1510.surface_mean_temperature(la, lo)
        assert out.unit == u.Kelvin
        np.testing.assert_allclose(out.value, ref.value, rtol=0.0, atol=1e-11)

    # Output converts cleanly to Celsius
    t_c = ref.to(u.deg_C, equivalencies=u.temperature())
    assert -80.0 < float(t_c.value) < 50.0

    # Mixed list of Quantities and scalar-lat / rad-array-lon
    out_list_q = itu1510.surface_mean_temperature([40.0 * u.deg, 50.0 * u.deg], [10.0, 20.0])
    assert out_list_q.shape == (2,)
    out_mix_q = itu1510.surface_mean_temperature(40.0 * u.deg, np.array([0.0, np.pi / 2]) * u.rad)
    assert out_mix_q.shape == (2,)

    # Incompatible units must raise UnitConversionError
    for bad_q in (40.0 * u.K, 40.0 * u.deg_C, 40.0 * u.m, 40.0 * u.dimensionless_unscaled):
        with pytest.raises(u.UnitConversionError):
            itu1510.surface_mean_temperature(bad_q, 0.0)
        with pytest.raises(u.UnitConversionError):
            itu1510.surface_mean_temperature(0.0, bad_q)


@pytest.mark.parametrize("ver", VERSIONS, ids=lambda v: f"v{v}")
def test_nan_inf_oob_and_invalid_coordinate_handling(ver: int) -> None:
    _use_version(ver)

    # NaN / out-of-bounds lat return NaN without poisoning finite neighbors
    lat_mix = np.array([np.nan, -90.001, 0.0, 90.001, np.inf, -np.inf])
    lon_mix = np.zeros_like(lat_mix)
    out = itu1510.surface_mean_temperature(lat_mix, lon_mix).value
    assert np.isnan(out[0])
    assert np.isnan(out[1])
    assert np.isfinite(out[2])
    assert np.isnan(out[3])
    assert np.isnan(out[4])
    assert np.isnan(out[5])

    # NaN lon returns NaN without poisoning finite neighbors
    lon_nan_mix = np.array([np.nan, 0.0, 180.0, -180.0, 360.0])
    out_lon = itu1510.surface_mean_temperature(np.full(5, 40.0), lon_nan_mix).value
    assert np.isnan(out_lon[0])
    assert np.all(np.isfinite(out_lon[1:]))

    # +/-inf lon returns NaN (currently emits RuntimeWarning in np.mod)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        assert np.isnan(itu1510.surface_mean_temperature(0.0, np.inf).value)
        assert np.isnan(itu1510.surface_mean_temperature(0.0, -np.inf).value)

    # lon=None raises TypeError (both scalar and array element)
    with pytest.raises(TypeError):
        itu1510.surface_mean_temperature(0.0, None)
    with pytest.raises(TypeError):
        itu1510.surface_mean_temperature(np.array([0.0, 10.0]), np.array([None, 0.0]))
    with pytest.raises(TypeError):
        itu1510.surface_mean_temperature(None, None)

    # String coordinates raise ValueError from prepare_quantity
    with pytest.raises(ValueError, match="correct format"):
        itu1510.surface_mean_temperature("40", "10")


# ---------------------------------------------------------------------------
# 6. Confirmed real bugs / inconsistencies (strict xfail)
# ---------------------------------------------------------------------------


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug: asymmetric None handling in itu1510.py:181-188,225-232. lat=None (or an array "
        "containing None) silently returns NaN K via object-array float coercion, whereas "
        "lon=None crashes with TypeError in np.mod(lon_arr, 360)."
    ),
)
@pytest.mark.parametrize("ver", VERSIONS, ids=lambda v: f"v{v}")
def test_xfail_lat_none_raises_type_error_like_lon_none(ver: int) -> None:
    _use_version(ver)
    with pytest.raises(TypeError):
        itu1510.surface_mean_temperature(None, 0.0)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug: asymmetric None handling in surface_month_mean_temperature (itu1510.py:225-232). "
        "lat=None silently returns NaN K, whereas lon=None raises TypeError."
    ),
)
def test_xfail_v1_monthly_lat_none_raises_type_error() -> None:
    _use_version(1)
    with pytest.raises(TypeError):
        itu1510.surface_month_mean_temperature(None, 0.0, 1)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug: in itu1510.py:43-46, np.vectorize skips calling _ITU1510_0_.surface_month_mean_temperature "
        "when m is empty, so P.1510-0 silently returns an empty Quantity([], unit=K) instead of raising "
        "NotImplementedError."
    ),
)
@pytest.mark.parametrize("empty_m", [[], (), np.array([], dtype=int)])
def test_xfail_v0_empty_month_raises_not_implemented(empty_m) -> None:
    _use_version(0)
    with pytest.raises(NotImplementedError):
        itu1510.surface_month_mean_temperature(40.0, 10.0, empty_m)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug: passing a dimensionless Astropy Quantity as month index m (e.g. 1 * u.one) crashes "
        "inside np.vectorize with Astropy's internal 'TypeError: unknown ufunc func (vectorized)' "
        "instead of a clean validation error message (itu1510.py:45-46,70-71)."
    ),
)
@pytest.mark.parametrize("m_qty", [1 * u.one, 12 * u.dimensionless_unscaled, np.array([1, 2]) * u.one])
def test_xfail_v1_month_quantity_clean_type_error(m_qty: u.Quantity) -> None:
    _use_version(1)
    with pytest.raises(TypeError, match="must be an integer"):
        itu1510.surface_month_mean_temperature(40.0, 10.0, m_qty)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug: __ITU1510__.__init__ checks `version == 1` / `version == 0` without checking type "
        "(itu1510.py:23-29), so change_version(True), change_version(False), and change_version(1.0) "
        "silently succeed instead of raising TypeError/ValueError."
    ),
)
@pytest.mark.parametrize("bad_ver", [True, False, 1.0, 0.0])
def test_xfail_change_version_rejects_bool_and_float(bad_ver) -> None:
    with pytest.raises((TypeError, ValueError)):
        itu1510.change_version(bad_ver)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug: prepare_output_array (itur/utils.py:211-225) calls .squeeze() and casts size-1 "
        "outputs to float, violating the docstring 'Same dimensions as lat and lon' for "
        "singleton-dimension arrays like (1, 3), (3, 1), (1, 1), (2, 1, 3), and 1-element lists."
    ),
)
@pytest.mark.parametrize(
    ("lat_in", "lon_in", "expected_shape"),
    [
        ([40.0], [10.0], (1,)),
        (np.array([40.0]), np.array([10.0]), (1,)),
        (np.array([[40.0, 50.0, 60.0]]), np.array([[10.0, 20.0, 30.0]]), (1, 3)),
        (np.array([[40.0], [50.0], [60.0]]), np.array([[10.0], [20.0], [30.0]]), (3, 1)),
        (np.full((2, 1, 3), 40.0), np.full((2, 1, 3), 10.0), (2, 1, 3)),
    ],
)
def test_xfail_output_preserves_singleton_dimensions(lat_in, lon_in, expected_shape: tuple[int, ...]) -> None:
    _use_version(1)
    out = itu1510.surface_mean_temperature(lat_in, lon_in)
    assert out.shape == expected_shape


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug: surface_mean_temperature silently accepts bool coordinates (True->1 deg) and "
        "complex coordinates (40+5j->40 deg, discarding imaginary part with ComplexWarning) "
        "instead of raising TypeError."
    ),
)
@pytest.mark.parametrize(("lat_in", "lon_in"), [(True, 0.0), (np.array([True, False]), np.array([0.0, 10.0])), (40 + 5j, 0.0)])
def test_xfail_bool_and_complex_coordinates_rejected(lat_in, lon_in) -> None:
    _use_version(1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(TypeError):
            itu1510.surface_mean_temperature(lat_in, lon_in)
