"""Deterministic fuzz and invariant tests for ITU-R P.839 (versions 0, 1, 2, 3, 4).

Covers both public model functions:
- ``itur.models.itu839.isoterm_0``
- ``itur.models.itu839.rain_height``

Every confirmed real defect in ``itur/models/itu839.py`` is tracked with
``@pytest.mark.xfail(strict=True)`` so CI stays green while alerting as soon
as a bug is fixed. Spec-faithful quirks (such as ``h_0(90 deg) = -0.025 km``
in P.839-1/-2 or legacy zeros/negatives in the P.839-3 ESA digital map) are
verified directly and documented in ``findings_itu839.md``.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu839
from test.fuzz.fuzz_utils import (
    assert_all_finite,
    assert_boundary_jump_free,
    assert_continuous,
    assert_in_range,
    assert_monotone,
    assert_non_negative,
    assert_scalar_matches_array,
    make_rng,
    to_float_array,
)

ALL_VERSIONS = [0, 1, 2, 3, 4]
ANALYTIC_VERSIONS = [0, 1, 2]
REGIONAL_VERSIONS = [1, 2]
GRID_VERSIONS = [3, 4]


def _set_version(version: int) -> None:
    itu839.change_version(version)
    assert itu839.get_version() == version


# ---------------------------------------------------------------------------
# Global finiteness, physical bounds, and documented data/formula behavior
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_random_global_finite_and_units(version: int) -> None:
    """All versions return finite km quantities for random valid (lat, lon)."""
    _set_version(version)
    rng = make_rng(83900 + version)
    lats = rng.uniform(-90.0, 90.0, size=500)
    lons = rng.uniform(-360.0, 360.0, size=500)

    h0 = itu839.isoterm_0(lats, lons)
    hr = itu839.rain_height(lats, lons)

    assert h0.unit == u.km
    assert hr.unit == u.km
    assert_all_finite(h0, label=f"v{version} isoterm_0")
    assert_all_finite(hr, label=f"v{version} rain_height")


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_full_grid_bounds(version: int) -> None:
    """Check global bounds and verify exact negative-height behavior per version."""
    _set_version(version)
    lats = np.linspace(-90.0, 90.0, 121)  # exact 1.5 deg grid
    lons = np.linspace(0.0, 360.0, 241)  # exact 1.5 deg grid
    lat_grid, lon_grid = np.meshgrid(lats, lons, indexing="ij")

    h0 = assert_all_finite(itu839.isoterm_0(lat_grid, lon_grid), label=f"v{version} h0 grid")
    hr = assert_all_finite(itu839.rain_height(lat_grid, lon_grid), label=f"v{version} hr grid")

    if version == 4:
        assert_in_range(h0, 0.0, 6.5, label="v4 h0")
        assert_in_range(hr, 0.36, 6.86, label="v4 hr")
    elif version == 3:
        # Legacy P.839-3 ESA0HEIGHT.TXT contains 12 slightly negative cells in
        # Antarctica (min -0.138 km at lat=-79.5, lon=165.0); h_R remains positive.
        assert_in_range(h0, -0.15, 6.5, label="v3 h0")
        assert_non_negative(hr, label="v3 hr")
        assert int(np.sum(h0 < 0.0)) == 12
        assert np.isclose(float(np.min(h0)), -0.138, atol=1e-6)
    else:
        # P.839-0/-1/-2 linear NH branch 5 - 0.075*(phi - 23) hits -0.025 km at 90 deg.
        assert_in_range(h0, -0.025, 5.0, atol=1e-12, label=f"v{version} h0")
        assert_in_range(hr, -0.025, 5.0, atol=1e-12, label=f"v{version} hr")
        assert np.isclose(float(itu839.isoterm_0(90.0, 0.0).value), -0.025, atol=1e-12)
        assert_non_negative(
            itu839.isoterm_0(np.linspace(-90.0, 89.6666, 200), 0.0),
            label=f"v{version} h0 <= 89.6666",
        )


def test_v4_no_zero_dropouts_and_v3_legacy_dropouts_characterized() -> None:
    """Confirm v4 eliminated all zero cells and mid-latitude dropouts present in v3."""
    lats = np.linspace(-90.0, 90.0, 121)
    lons = np.linspace(0.0, 360.0, 241)
    lat_grid, lon_grid = np.meshgrid(lats, lons, indexing="ij")

    _set_version(4)
    h0_v4 = to_float_array(itu839.isoterm_0(lat_grid, lon_grid))
    assert int(np.sum(h0_v4 == 0.0)) == 0
    assert float(np.max(np.abs(np.diff(h0_v4, axis=0)))) < 2.5
    assert float(np.max(np.abs(np.diff(h0_v4, axis=1)))) < 2.1

    _set_version(3)
    h0_v3 = to_float_array(itu839.isoterm_0(lat_grid, lon_grid))
    # Authentic superseded P.839-3 ESA0HEIGHT.TXT has 663 zero cells (21 at |lat| < 60).
    assert int(np.sum(h0_v3 == 0.0)) == 663
    assert int(np.sum((h0_v3 == 0.0) & (np.abs(lat_grid) < 60.0))) == 21
    # Concrete South Pacific dropout: lat=-13.5, lon=261.0 (0.000 vs 4.720 in v4).
    assert float(itu839.isoterm_0(-13.5, 261.0).value) == 0.0


# ---------------------------------------------------------------------------
# rain_height vs isoterm_0 invariant and inter-version parity
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_rain_height_isotherm_relationship(version: int) -> None:
    """Verify exact h_R vs h_0 relationship for every version."""
    _set_version(version)
    rng = make_rng(83910 + version)
    lats = rng.uniform(-90.0, 90.0, size=400)
    lons = rng.uniform(-180.0, 180.0, size=400)

    h0 = to_float_array(itu839.isoterm_0(lats, lons))
    hr = to_float_array(itu839.rain_height(lats, lons))

    if version in GRID_VERSIONS:
        np.testing.assert_allclose(hr - h0, 0.36, rtol=0.0, atol=1e-12)
    elif version == 0:
        np.testing.assert_allclose(hr, h0, rtol=0.0, atol=0.0)
    else:
        lon_signed = ((lons + 180.0) % 360.0) - 180.0
        in_region = (lats >= 35.0) & (lats <= 70.0) & (lon_signed < 60.0)
        expected = np.where(in_region, 3.2 - 0.075 * (lats - 35.0), h0)
        np.testing.assert_allclose(hr, expected, rtol=0.0, atol=1e-12)
        # Regional override is exactly h_0 - 0.9 km (NOT h_0 + 0.36 km).
        np.testing.assert_allclose(hr[in_region] - h0[in_region], -0.9, rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(hr[~in_region] - h0[~in_region], 0.0, rtol=0.0, atol=1e-12)


def test_v1_equals_v2_everywhere() -> None:
    """P.839-1 and P.839-2 are mathematically identical across the globe."""
    lats = np.linspace(-90.0, 90.0, 73)
    lons = np.linspace(-180.0, 180.0, 145)
    lat_grid, lon_grid = np.meshgrid(lats, lons, indexing="ij")

    _set_version(1)
    h0_v1 = to_float_array(itu839.isoterm_0(lat_grid, lon_grid))
    hr_v1 = to_float_array(itu839.rain_height(lat_grid, lon_grid))

    _set_version(2)
    h0_v2 = to_float_array(itu839.isoterm_0(lat_grid, lon_grid))
    hr_v2 = to_float_array(itu839.rain_height(lat_grid, lon_grid))

    np.testing.assert_array_equal(h0_v1, h0_v2)
    np.testing.assert_array_equal(hr_v1, hr_v2)


# ---------------------------------------------------------------------------
# Dense sweeps, piecewise boundaries, monotonicity, and poles
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ANALYTIC_VERSIONS)
def test_analytic_isotherm_continuity_and_monotonicity(version: int) -> None:
    """Analytic h_0 is continuous, unimodal across latitude, and longitude-invariant."""
    _set_version(version)
    lats = np.linspace(-90.0, 90.0, 1801)
    h0 = to_float_array(itu839.isoterm_0(lats, 15.0))
    assert_continuous(lats, h0, abs_tol=0.02, label=f"v{version} h0 dense lat")

    for bnd in (-71.0, -21.0, 0.0, 23.0, 35.0, 70.0):
        assert_boundary_jump_free(
            lambda lat: itu839.isoterm_0(lat, 15.0),
            bnd,
            eps=1e-4,
            abs_tol=1e-3,
            rel_tol=1e-3,
            label=f"v{version} h0 bnd={bnd}",
        )

    sh_lats = lats[lats <= 0.0]
    nh_lats = lats[lats >= 0.0]
    assert_monotone(sh_lats, h0[lats <= 0.0], direction="non_decreasing", label=f"v{version} SH h0")
    assert_monotone(nh_lats, h0[lats >= 0.0], direction="non_increasing", label=f"v{version} NH h0")

    # Longitude invariance across all latitudes for analytic h_0.
    lon_sweep = np.linspace(-180.0, 180.0, 73)
    for lat in (-80.0, -45.0, -21.0, 0.0, 23.0, 35.0, 50.0, 70.0, 85.0):
        row = to_float_array(itu839.isoterm_0(lat, lon_sweep))
        np.testing.assert_allclose(row, row[0], rtol=0.0, atol=0.0)


@pytest.mark.parametrize("version", REGIONAL_VERSIONS)
def test_regional_rain_height_documented_boundaries(version: int) -> None:
    """Verify exact documented 0.9 km regional step boundaries at lat=35, lat=70, lon=60."""
    _set_version(version)
    eps = 1e-4
    # lat = 35 deg (inside lon_signed < 60)
    assert np.isclose(float(itu839.rain_height(35.0 - eps, 10.0).value), 4.1 + 0.075 * eps, atol=1e-10)
    assert np.isclose(float(itu839.rain_height(35.0, 10.0).value), 3.2, atol=1e-10)
    # lat = 70 deg (inside lon_signed < 60)
    assert np.isclose(float(itu839.rain_height(70.0, 10.0).value), 0.575, atol=1e-10)
    assert np.isclose(float(itu839.rain_height(70.0 + eps, 10.0).value), 1.475 - 0.075 * eps, atol=1e-10)
    # lon = 60 deg (inside 35 <= lat <= 70)
    assert np.isclose(float(itu839.rain_height(45.0, 60.0 - eps).value), 2.45, atol=1e-10)
    assert np.isclose(float(itu839.rain_height(45.0, 60.0).value), 3.35, atol=1e-10)


@pytest.mark.parametrize("version", GRID_VERSIONS)
def test_grid_dense_sweeps_and_pole_constancy(version: int) -> None:
    """Gridded models are continuous under bilinear interpolation and constant at poles."""
    _set_version(version)
    lats = np.linspace(-90.0, 90.0, 1801)
    lons = np.linspace(-180.0, 180.0, 1801)

    abs_tol_lat = 0.12 if version == 4 else 0.35
    abs_tol_lon = 0.15 if version == 4 else 0.55
    for lon in (-120.0, 0.0, 60.0, 140.0):
        hr_lat = to_float_array(itu839.rain_height(lats, lon))
        assert_continuous(lats, hr_lat, abs_tol=abs_tol_lat, label=f"v{version} hr lat sweep lon={lon}")

    for lat in (-60.0, 0.0, 23.0, 35.0, 45.0, 70.0):
        hr_lon = to_float_array(itu839.rain_height(lat, lons))
        assert_continuous(lons, hr_lon, abs_tol=abs_tol_lon, label=f"v{version} hr lon sweep lat={lat}")

    if version == 3:
        # Legacy P.839-3 Sahara anomaly: h_0 drops 4.328 km in 1.5 deg (fixed in v4).
        assert np.isclose(float(itu839.isoterm_0(22.5, 0.0).value), 4.605, atol=1e-6)
        assert np.isclose(float(itu839.isoterm_0(24.0, 0.0).value), 0.277, atol=1e-6)

    # Pole values must be identical across all longitudes.
    pole_lons = np.linspace(-180.0, 180.0, 37)
    north = to_float_array(itu839.isoterm_0(90.0, pole_lons))
    south = to_float_array(itu839.isoterm_0(-90.0, pole_lons))
    np.testing.assert_allclose(north, 2.096, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(south, 2.880, rtol=0.0, atol=1e-12)


# ---------------------------------------------------------------------------
# Longitude periodicity and wrap-around continuity
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_longitude_periodicity_and_prime_meridian_seam(version: int) -> None:
    """All versions are 360-degree periodic and seamless at 0/360 and -1e-16 wrap."""
    _set_version(version)
    lats = np.linspace(-90.0, 90.0, 37)
    lons = np.linspace(0.0, 360.0, 73)
    lat_grid, lon_grid = np.meshgrid(lats, lons, indexing="ij")

    base_h0 = to_float_array(itu839.isoterm_0(lat_grid, lon_grid))
    base_hr = to_float_array(itu839.rain_height(lat_grid, lon_grid))

    for shift in (-720.0, -360.0, 360.0, 720.0):
        np.testing.assert_allclose(
            to_float_array(itu839.isoterm_0(lat_grid, lon_grid + shift)),
            base_h0,
            rtol=0.0,
            atol=1e-12,
        )
        np.testing.assert_allclose(
            to_float_array(itu839.rain_height(lat_grid, lon_grid + shift)),
            base_hr,
            rtol=0.0,
            atol=1e-12,
        )

    # IEEE-754 edge: np.mod(-1e-16, 360.0) == 360.0 exactly.
    for lat in (0.0, 45.0):
        h0_neg = float(itu839.isoterm_0(lat, -1e-16).value)
        h0_zero = float(itu839.isoterm_0(lat, 0.0).value)
        h0_360 = float(itu839.isoterm_0(lat, 360.0).value)
        assert np.isclose(h0_neg, h0_zero, atol=1e-12)
        assert np.isclose(h0_360, h0_zero, atol=1e-12)

        hr_neg = float(itu839.rain_height(lat, -1e-16).value)
        hr_zero = float(itu839.rain_height(lat, 0.0).value)
        hr_360 = float(itu839.rain_height(lat, 360.0).value)
        assert np.isclose(hr_neg, hr_zero, atol=1e-12)
        assert np.isclose(hr_360, hr_zero, atol=1e-12)


@pytest.mark.parametrize("version", [0, 3, 4])
def test_antimeridian_wrap_continuous_v0_v3_v4(version: int) -> None:
    """v0, v3, and v4 are continuous across the +/-180 deg antimeridian."""
    _set_version(version)
    eps = 1e-4
    for lat in (-45.0, 0.0, 35.0, 45.0, 70.0):
        left = float(itu839.rain_height(lat, 180.0 - eps).value)
        at_p = float(itu839.rain_height(lat, 180.0).value)
        at_m = float(itu839.rain_height(lat, -180.0).value)
        right = float(itu839.rain_height(lat, -180.0 + eps).value)
        assert np.isclose(at_p, at_m, atol=1e-12)
        assert max(left, at_p, right) - min(left, at_p, right) < 1e-2


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            v,
            marks=pytest.mark.xfail(
                reason=(
                    f"BUG (itu839 v{v}): _ITU839_2_.rain_height uses lon_signed < 60.0 with no western "
                    "longitude bound, creating a 0.9 km jump across the +/-180 deg antimeridian "
                    "(179.999 E -> 180.0 E) in the middle of the Pacific (itur/models/itu839.py:151-159)."
                ),
                strict=True,
            ),
        )
        for v in REGIONAL_VERSIONS
    ],
)
def test_antimeridian_wrap_jump_bug_v1_v2(version: int) -> None:
    """Confirmed bug: rain_height jumps by 0.9 km across +/-180 deg in v1/v2."""
    _set_version(version)
    eps = 1e-4
    left = float(itu839.rain_height(45.0, 180.0 - eps).value)
    right = float(itu839.rain_height(45.0, 180.0 + eps).value)
    assert abs(right - left) < 1e-2


# ---------------------------------------------------------------------------
# Out-of-range latitudes, NaN, and Inf handling
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_out_of_range_and_inf_latitude_returns_nan(version: int) -> None:
    """Latitudes outside [-90, 90] and +/-inf yield NaN in all versions."""
    _set_version(version)
    bad_lats = np.array([-np.inf, -180.0, -95.0, -90.001, 90.001, 95.0, 180.0, np.inf])
    h0 = to_float_array(itu839.isoterm_0(bad_lats, 0.0))
    hr = to_float_array(itu839.rain_height(bad_lats, 0.0))
    assert np.all(np.isnan(h0))
    assert np.all(np.isnan(hr))


@pytest.mark.parametrize("version", GRID_VERSIONS)
def test_nan_and_inf_inputs_return_nan_v3_v4(version: int) -> None:
    """Gridded versions propagate NaN and +/-inf in both lat and lon."""
    _set_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        assert np.isnan(float(itu839.isoterm_0(np.nan, 0.0).value))
        assert np.isnan(float(itu839.rain_height(np.nan, 0.0).value))
        assert np.isnan(float(itu839.isoterm_0(45.0, np.nan).value))
        assert np.isnan(float(itu839.rain_height(45.0, np.nan).value))
        assert np.isnan(float(itu839.rain_height(45.0, np.inf).value))
        assert np.isnan(float(itu839.rain_height(45.0, -np.inf).value))

        # Mixed array preserves valid entries while propagating NaN.
        h0_mix = to_float_array(itu839.isoterm_0(np.array([0.0, np.nan, 45.0]), np.array([10.0, 10.0, np.nan])))
        assert np.isfinite(h0_mix[0])
        assert np.isnan(h0_mix[1])
        assert np.isnan(h0_mix[2])


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            v,
            marks=pytest.mark.xfail(
                reason=(
                    f"BUG (itu839 v{v}): _ITU839_2_.isoterm_0 returns 0.0 km instead of NaN when "
                    "lat=NaN because all np.where branches and np.abs(lat)>90 are False for NaN "
                    "(itur/models/itu839.py:123-136)."
                ),
                strict=True,
            ),
        )
        for v in ANALYTIC_VERSIONS
    ],
)
@pytest.mark.parametrize("func_name", ["isoterm_0", "rain_height"])
def test_nan_latitude_bug_v0_v1_v2(version: int, func_name: str) -> None:
    """Confirmed bug: lat=NaN silently returns 0.0 km instead of NaN in v0/v1/v2."""
    _set_version(version)
    fn = getattr(itu839, func_name)
    assert np.isnan(float(fn(np.nan, 0.0).value))


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            v,
            marks=pytest.mark.xfail(
                reason=(
                    f"BUG (itu839 v{v}): _ITU839_2_.rain_height silently returns global h_0 "
                    "instead of NaN when lon is NaN/Inf inside 35 <= lat <= 70 because "
                    "lon_signed < 60.0 is False for NaN (itur/models/itu839.py:151-159)."
                ),
                strict=True,
            ),
        )
        for v in REGIONAL_VERSIONS
    ],
)
@pytest.mark.parametrize("bad_lon", [np.nan, np.inf, -np.inf])
def test_nan_inf_longitude_bug_v1_v2_rain_height(version: int, bad_lon: float) -> None:
    """Confirmed bug: lon=NaN/Inf in [35, 70] deg silently returns global h_0 in v1/v2."""
    _set_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        assert np.isnan(float(itu839.rain_height(45.0, bad_lon).value))


# ---------------------------------------------------------------------------
# Scalar vs array consistency, broadcasting, dtypes, and containers
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_scalar_matches_array_and_shapes(version: int) -> None:
    """Scalar calls match vectorized calls across random points and container types."""
    _set_version(version)
    rng = make_rng(83920 + version)
    lats = rng.uniform(-90.0, 90.0, size=25)
    lons = rng.uniform(-180.0, 180.0, size=25)

    h0_arr = itu839.isoterm_0(lats, lons)
    hr_arr = itu839.rain_height(lats, lons)
    for i in range(len(lats)):
        assert_scalar_matches_array(
            itu839.isoterm_0(float(lats[i]), float(lons[i])),
            h0_arr,
            index=i,
            label=f"v{version} h0[{i}]",
        )
        assert_scalar_matches_array(
            itu839.rain_height(float(lats[i]), float(lons[i])),
            hr_arr,
            index=i,
            label=f"v{version} hr[{i}]",
        )

    # Broadcasting: (3, 1) + (1, 4) -> (3, 4), scalar + array, list, tuple, empty.
    la_col = np.array([[-30.0], [0.0], [45.0]])
    lo_row = np.array([[-100.0, 0.0, 60.0, 150.0]])
    assert itu839.rain_height(la_col, lo_row).shape == (3, 4)
    assert itu839.rain_height(45.0, np.array([0.0, 90.0])).shape == (2,)
    assert itu839.rain_height(np.array([30.0, 45.0]), 10.0).shape == (2,)
    assert itu839.rain_height((30.0, 45.0), (10.0, 20.0)).shape == (2,)
    assert itu839.rain_height([30.0, 45.0], [10.0, 20.0]).shape == (2,)
    assert itu839.rain_height(np.array([]), np.array([])).shape == (0,)
    assert itu839.rain_height([], []).shape == (0,)
    assert itu839.rain_height(np.array(45.0), np.array(10.0)).shape == ()

    # Integer and low-precision float inputs execute cleanly and agree closely.
    ref = float(itu839.rain_height(45.0, 10.0).value)
    assert np.isclose(float(itu839.rain_height(45, 10).value), ref, atol=1e-12)
    assert np.isclose(float(itu839.rain_height(np.float32(45.0), np.float32(10.0)).value), ref, atol=1e-5)
    assert np.isclose(float(itu839.rain_height(np.float16(45.0), np.float16(10.0)).value), ref, atol=1e-3)

    # Signed zero consistency.
    assert float(itu839.rain_height(0.0, 0.0).value) == float(itu839.rain_height(-0.0, -0.0).value)

    # Non-broadcastable shapes raise ValueError.
    with pytest.raises(ValueError):
        itu839.rain_height(np.array([10.0, 20.0]), np.array([0.0, 1.0, 2.0]))


# ---------------------------------------------------------------------------
# Astropy unit conversions and version validation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_astropy_unit_conversions(version: int) -> None:
    """All compatible angle units convert accurately; incompatible units raise."""
    _set_version(version)
    ref_h0 = float(itu839.isoterm_0(45.0, -30.0).value)
    ref_hr = float(itu839.rain_height(45.0, -30.0).value)

    for unit in (u.deg, u.rad, u.arcmin, u.arcsec, u.mas, u.hourangle):
        lat_q = (45.0 * u.deg).to(unit)
        lon_q = (-30.0 * u.deg).to(unit)
        assert np.isclose(float(itu839.isoterm_0(lat_q, lon_q).value), ref_h0, atol=1e-10)
        assert np.isclose(float(itu839.rain_height(lat_q, lon_q).value), ref_hr, atol=1e-10)

    # Mixed-unit list of Quantities.
    res = itu839.rain_height([45.0 * u.deg, np.deg2rad(45.0) * u.rad], [-30.0 * u.deg, -1800.0 * u.arcmin])
    np.testing.assert_allclose(res.value, [ref_hr, ref_hr], rtol=0.0, atol=1e-10)

    for bad_lat, bad_lon in ((45.0 * u.km, 10.0 * u.deg), (45.0 * u.deg, 10.0 * u.s)):
        with pytest.raises(u.UnitConversionError):
            itu839.isoterm_0(bad_lat, bad_lon)
        with pytest.raises(u.UnitConversionError):
            itu839.rain_height(bad_lat, bad_lon)


@pytest.mark.parametrize("bad_version", [-1, 5, 99, 4.5, "4", None])
def test_invalid_version_raises(bad_version: object) -> None:
    """Unsupported version identifiers raise ValueError."""
    with pytest.raises(ValueError):
        itu839.change_version(bad_version)  # type: ignore[arg-type]
