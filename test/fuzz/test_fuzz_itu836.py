"""Deterministic fuzz and invariant test suite for ITU-R P.836 (versions 4, 5, 6).

Covers both public functions:
  - ``surface_water_vapour_density`` (g/m^3)
  - ``total_water_vapour_content`` (kg/m^2)

Confirmed bugs / specification-level inconsistencies discovered by fuzzing are
encoded with ``@pytest.mark.xfail(strict=True)`` so CI stays green while
tracking every detected issue.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu836, itu1511
from test.fuzz.fuzz_utils import (
    assert_all_finite,
    assert_boundary_jump_free,
    assert_continuous,
    assert_monotone,
    assert_non_negative,
    assert_scalar_matches_array,
    make_rng,
    to_float_array,
)

VERSIONS = (4, 5, 6)
AVAILABLE_P = np.array([0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99], dtype=float)
FUNCTIONS = (
    ("surface_water_vapour_density", u.g / u.m**3),
    ("total_water_vapour_content", u.kg / u.m**2),
)


@pytest.fixture(scope="module", autouse=True)
def _restore_global_versions():
    """Preserve global model versions for itu836 and itu1511 after this module."""
    orig_836 = itu836.get_version()
    orig_1511 = itu1511.get_version()
    try:
        yield
    finally:
        itu836.change_version(orig_836)
        itu1511.change_version(orig_1511)


@pytest.fixture(scope="module")
def _p1511_v1_andes_alt() -> float:
    """Cache P.1511-1 topographic altitude at (-22.5, 294.75) once to avoid repeated Earth2014 reloads."""
    orig_1511 = itu1511.get_version()
    try:
        itu1511.change_version(1)
        alt_v1 = float(to_float_array(itu1511.topographic_altitude(-22.5, 294.75)))
    finally:
        itu1511.change_version(orig_1511)
    return alt_v1


@pytest.fixture(scope="module", params=VERSIONS, ids=lambda v: f"v{v}")
def version(request: pytest.FixtureRequest) -> int:
    """Activate each ITU-R P.836 version once per module for fast execution."""
    ver = int(request.param)
    if itu836.get_version() != ver:
        itu836.change_version(ver)
    return ver


def _call(fn_name: str, *args, **kwargs):
    return getattr(itu836, fn_name)(*args, **kwargs)


# ---------------------------------------------------------------------------
# 1. Global grid & randomized fuzzing: finiteness, non-negativity, units
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("fn_name", "expected_unit"), FUNCTIONS)
def test_global_grid_finite_and_non_negative(version: int, fn_name: str, expected_unit: u.UnitBase) -> None:
    lats = np.linspace(-90.0, 90.0, 37)
    lons = np.linspace(-180.0, 180.0, 73)
    lat_g, lon_g = np.meshgrid(lats, lons, indexing="ij")
    for p in (0.1, 0.75, 5.0, 50.0, 99.0):
        for alt in (0.0, None):
            out = _call(fn_name, lat_g, lon_g, p, alt=alt)
            assert isinstance(out, u.Quantity)
            assert out.unit == expected_unit
            assert out.shape == lat_g.shape
            arr = assert_all_finite(out, label=f"v{version} {fn_name} p={p} alt={alt}")
            assert_non_negative(arr, label=f"v{version} {fn_name} p={p} alt={alt}")


@pytest.mark.parametrize(("fn_name", "expected_unit"), FUNCTIONS)
def test_full_native_grid_row1_nan_repair(version: int, fn_name: str, expected_unit: u.UnitBase) -> None:
    """Full 1.125-deg grid must be NaN-free (including row 1 at 88.875 deg N)."""
    lats = np.linspace(90.0, -90.0, 161)
    lons = np.linspace(0.0, 360.0, 321)
    lat_g, lon_g = np.meshgrid(lats, lons, indexing="ij")
    out = _call(fn_name, lat_g, lon_g, 1.0, alt=0.0)
    assert out.unit == expected_unit
    arr = assert_all_finite(out, label=f"v{version} {fn_name} native grid")
    assert_non_negative(arr, label=f"v{version} {fn_name} native grid")


@pytest.mark.parametrize(("fn_name", "expected_unit"), FUNCTIONS)
def test_random_fuzz_valid_domain(version: int, fn_name: str, expected_unit: u.UnitBase) -> None:
    rng = make_rng(20260836 + version)
    n = 300
    lats = rng.uniform(-90.0, 90.0, size=n)
    lons = rng.uniform(-360.0, 720.0, size=n)
    ps = np.exp(rng.uniform(np.log(0.1), np.log(99.0), size=20))
    alts = rng.uniform(-0.43, 30.0, size=n)  # Dead Sea level to stratosphere
    for p in ps:
        out_alt = _call(fn_name, lats, lons, float(p), alt=alts)
        assert out_alt.unit == expected_unit
        arr_alt = assert_all_finite(out_alt, label=f"v{version} {fn_name} rng p={p:.3g}")
        assert_non_negative(arr_alt, label=f"v{version} {fn_name} rng p={p:.3g}")
    out_none = _call(fn_name, lats, lons, 2.5, alt=None)
    arr_none = assert_all_finite(out_none, label=f"v{version} {fn_name} rng alt=None")
    assert_non_negative(arr_none, label=f"v{version} {fn_name} rng alt=None")


# ---------------------------------------------------------------------------
# 2. Invalid / out-of-domain inputs and confirmed p > 100% bug
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.parametrize("bad_p", [0.0, -0.0, -1.0, -99.0, np.nan, np.inf, -np.inf])
def test_non_positive_or_nonfinite_p_returns_nan(version: int, fn_name: str, _unit: u.UnitBase, bad_p: float) -> None:
    val = to_float_array(_call(fn_name, 40.0, -3.0, bad_p, alt=0.0))
    assert np.isnan(val).all(), f"v{version} {fn_name} p={bad_p!r} returned {val!r}"


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.parametrize("bad_lat", [-91.0, 91.0, -90.001, 90.001, np.nan, np.inf, -np.inf])
def test_out_of_bounds_or_nonfinite_lat_returns_nan(version: int, fn_name: str, _unit: u.UnitBase, bad_lat: float) -> None:
    val = to_float_array(_call(fn_name, bad_lat, 0.0, 1.0, alt=0.0))
    assert np.isnan(val).all(), f"v{version} {fn_name} lat={bad_lat!r} returned {val!r}"


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_nan_lon_or_alt_returns_nan(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="invalid value encountered in remainder", category=RuntimeWarning)
        for bad_lon in (np.nan, np.inf, -np.inf):
            val = to_float_array(_call(fn_name, 40.0, bad_lon, 1.0, alt=0.0))
            assert np.isnan(val).all(), f"v{version} {fn_name} lon={bad_lon!r} returned {val!r}"
    val_alt = to_float_array(_call(fn_name, 40.0, -3.0, 1.0, alt=np.nan))
    assert np.isnan(val_alt).all()


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.parametrize("extrap_p", [0.05, 99.5])
def test_out_of_map_p_emits_warning(version: int, fn_name: str, _unit: u.UnitBase, extrap_p: float) -> None:
    with pytest.warns(RuntimeWarning, match=r"0\.1% and 99%"):
        out = _call(fn_name, 40.0, -3.0, extrap_p, alt=0.0)
    assert_all_finite(out, label=f"v{version} {fn_name} p={extrap_p}")


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug: __interpolator_836__ only returns NaN for p <= 0 or non-finite p; "
        "impossible exceedance probabilities p > 100% only warn and extrapolate "
        "linearly in log(p) (e.g. rho(40,-3,101)=7.85 g/m^3, rho(40,-3,1e10)=136.9 g/m^3)."
    ),
)
def test_impossible_p_above_100_returns_nan(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for bad_p in (101.0, 150.0, 1000.0):
            val = to_float_array(_call(fn_name, 40.0, -3.0, bad_p, alt=0.0))
            assert np.isnan(val).all(), f"v{version} {fn_name} p={bad_p} returned {val!r} instead of NaN"


def test_invalid_version_rejected() -> None:
    orig = itu836.get_version()
    try:
        for bad in (0, 3, 7, -1, "6"):
            with pytest.raises(ValueError, match="not implemented"):
                itu836.change_version(bad)  # type: ignore[arg-type]
    finally:
        itu836.change_version(orig)


# ---------------------------------------------------------------------------
# 3. Continuity & monotonicity in p and alt
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_p_knot_continuity(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    for pk in AVAILABLE_P:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            assert_boundary_jump_free(
                lambda pv: _call(fn_name, 40.0, -3.0, pv, alt=0.5),
                float(pk),
                eps=1e-6 * float(pk),
                abs_tol=1e-3,
                rel_tol=1e-3,
                label=f"v{version} {fn_name} p={pk}",
            )


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_p_monotonic_at_high_altitude(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    """At alt >= 5 km, exponential scaling suppresses low-vsch blow-up so p-curves are monotone."""
    p_sweep = np.unique(np.sort(np.concatenate([np.geomspace(0.1, 99.0, 30), AVAILABLE_P])))
    for lat, lon in ((40.0, -3.0), (0.0, 0.0), (-22.5, 294.75), (29.25, 88.875)):
        vals = _call(fn_name, lat, lon, p_sweep, alt=5.0)
        assert_monotone(
            p_sweep,
            vals,
            direction="non_increasing",
            atol=1e-6,
            label=f"v{version} {fn_name} ({lat},{lon}) alt=5.0",
        )


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug/data anomaly: exceedance statistics are non-monotone vs p even at default "
        "surface altitude alt=None (e.g. at (40.5, 72.0), p=95->99 increases rho by "
        "+2.317 g/m^3 [+32.1%] and V by +0.833 kg/m^2 [+8.5%]) due to non-monotone "
        "entries in the ITU-R digital maps (50 rho and 15 V grid violations per version)."
    ),
)
def test_p_monotonic_at_default_surface_altitude(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    vals = _call(fn_name, 40.5, 72.0, AVAILABLE_P, alt=None)
    assert_monotone(
        AVAILABLE_P,
        vals,
        direction="non_increasing",
        atol=1e-4,
        label=f"v{version} {fn_name} (40.5, 72.0) alt=None",
    )


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug/data anomaly: at sea level (alt=0) below high Andes terrain (-22.5, 294.75), "
        "rapidly shrinking scale height VSCH causes exp(+alt_i/VSCH) to blow up with p, "
        "producing massive monotonicity violations (rho: ~63 -> 310 g/m^3 from p=90->99; "
        "worse at (-22.5, 292.5): ~1350 -> 37744 g/m^3)."
    ),
)
def test_p_monotonic_at_sea_level_andes(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    vals = _call(fn_name, -22.5, 294.75, AVAILABLE_P, alt=0.0)
    assert_monotone(
        AVAILABLE_P,
        vals,
        direction="non_increasing",
        atol=1e-4,
        label=f"v{version} {fn_name} (-22.5, 294.75) alt=0.0",
    )


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_alt_monotonic_and_continuous(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    alts = np.linspace(-0.5, 30.0, 200)
    for lat, lon, p in ((40.0, -3.0, 1.0), (0.0, 120.0, 50.0), (-22.5, 294.75, 99.0)):
        vals = _call(fn_name, lat, lon, p, alt=alts)
        assert_non_negative(vals, label=f"v{version} {fn_name} alt sweep")
        assert_monotone(
            alts,
            vals,
            direction="non_increasing",
            atol=1e-7,
            label=f"v{version} {fn_name} ({lat},{lon}) p={p}",
        )
        assert_continuous(
            alts,
            vals,
            abs_tol=0.05,
            rel_tol=0.15,
            neighbor_ratio=5.0,
            label=f"v{version} {fn_name} ({lat},{lon}) p={p}",
        )
    # Very high altitude decays smoothly toward zero without NaN/Inf
    high = to_float_array(_call(fn_name, 40.0, -3.0, 1.0, alt=1000.0))
    assert np.isfinite(high) and 0.0 <= float(high) < 1e-50


# ---------------------------------------------------------------------------
# 4. Spatial continuity, cell boundaries, wrap-around, poles & topo mismatch
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_grid_cell_boundary_continuity(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    eps = 1e-5
    lat_bs = np.arange(-88.875, 90.0, 1.125)
    lat_pts = np.stack([lat_bs - eps, lat_bs, lat_bs + eps], axis=1)
    lat_vals = to_float_array(_call(fn_name, lat_pts, 12.34, 1.0, alt=0.5))
    lat_span = np.ptp(lat_vals, axis=1)
    assert np.all(np.isfinite(lat_vals))
    assert float(np.max(lat_span)) < 1e-3, f"v{version} {fn_name} max lat cell jump={float(np.max(lat_span)):.3e}"

    lon_bs = np.arange(0.0, 360.0, 1.125)
    lon_pts = np.stack([lon_bs - eps, lon_bs, lon_bs + eps], axis=1)
    lon_vals = to_float_array(_call(fn_name, 40.123, lon_pts, 1.0, alt=0.5))
    lon_span = np.ptp(lon_vals, axis=1)
    assert np.all(np.isfinite(lon_vals))
    assert float(np.max(lon_span)) < 1e-3, f"v{version} {fn_name} max lon cell jump={float(np.max(lon_span)):.3e}"


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_repaired_row1_seam_continuity(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    """Row 1 (88.875 deg N) NaN repair boundary at cols 32->33 (36 deg) and 319->320 (358.875 deg)."""
    eps = 1e-5
    for lon_b in (36.0, 358.875):
        assert_boundary_jump_free(
            lambda lo: _call(fn_name, 88.875, lo, 0.1, alt=0.0),
            lon_b,
            eps=eps,
            abs_tol=1e-3,
            rel_tol=1e-3,
            label=f"v{version} {fn_name} row1 lon={lon_b}",
        )
    # Meridional sweep through repaired row 1 and South Pole clamp (R=159)
    for lat_center in (-88.875, 88.875):
        lats = np.linspace(lat_center - 0.5, lat_center + 0.5, 101)
        vals = _call(fn_name, lats, 100.0, 1.0, alt=0.0)
        assert_continuous(
            lats,
            vals,
            abs_tol=0.05,
            rel_tol=0.02,
            neighbor_ratio=5.0,
            label=f"v{version} {fn_name} lat~{lat_center}",
        )


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_longitude_wraparound_and_periodicity(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    lats = np.linspace(-89.0, 89.0, 37)
    for alt in (0.5, None):
        v_m180 = to_float_array(_call(fn_name, lats, -180.0, 1.0, alt=alt))
        v_p180 = to_float_array(_call(fn_name, lats, 180.0, 1.0, alt=alt))
        v_0 = to_float_array(_call(fn_name, lats, 0.0, 1.0, alt=alt))
        v_360 = to_float_array(_call(fn_name, lats, 360.0, 1.0, alt=alt))
        v_720 = to_float_array(_call(fn_name, lats, 720.0, 1.0, alt=alt))
        v_m360 = to_float_array(_call(fn_name, lats, -360.0, 1.0, alt=alt))
        v_neg_eps = to_float_array(_call(fn_name, lats, -1e-20, 1.0, alt=alt))
        np.testing.assert_allclose(v_m180, v_p180, rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(v_0, v_360, rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(v_0, v_720, rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(v_0, v_m360, rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(v_0, v_neg_eps, rtol=1e-9, atol=1e-9)
        # Near-seam continuity across +/-180 deg
        v_left = to_float_array(_call(fn_name, lats, 180.0 - 1e-5, 1.0, alt=alt))
        v_right = to_float_array(_call(fn_name, lats, -180.0 + 1e-5, 1.0, alt=alt))
        np.testing.assert_allclose(v_left, v_right, rtol=1e-3, atol=2e-3)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug/data anomaly: raw ITU-R P.836 maps are not longitude-invariant at the North Pole "
        "(lat=+90 deg). At p=1.0%, total_water_vapour_content varies by ~2.23e-3 kg/m^2 with "
        "longitude (up to 0.0258 kg/m^2 across all p)."
    ),
)
def test_north_pole_longitude_invariance(version: int) -> None:
    lons = np.linspace(0.0, 359.0, 73)
    vals = to_float_array(itu836.total_water_vapour_content(90.0, lons, 1.0, alt=0.0))
    spread = float(np.ptp(vals))
    assert spread < 1e-4, f"v{version} V(90, lon, 1.0, alt=0) ptp={spread:.4e}"


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug/data anomaly: at the South Pole (lat=-90 deg, alt=None), topographic altitude "
        "interpolation (836/v6_topo_0dot5.npz varies by 0.068 km across lon; P.1511-3 by "
        "0.00125 km) plus raw pole variation cause rho(-90, lon, 1.0) to vary by ~1.7e-4 g/m^3."
    ),
)
def test_south_pole_longitude_invariance(version: int) -> None:
    lons = np.linspace(0.0, 359.0, 73)
    vals = to_float_array(itu836.surface_water_vapour_density(-90.0, lons, 1.0, alt=None))
    spread = float(np.ptp(vals))
    assert spread < 1e-5, f"v{version} rho(-90, lon, 1.0, alt=None) ptp={spread:.4e}"


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Model inconsistency: when alt=None, itu836 gets target altitude from P.1511-3 "
        "(1/12-deg Earth2014) while scaling from 836/v6_topo_0dot5.npz (identical to P.1511-1, "
        "0.5-deg grid). The two grids disagree by up to 2.812 km at (-22.5, 294.75), dropping "
        "rho(alt=None, p=90%) from 14.59 g/m^3 (P.1511-1) to 0.71 g/m^3 (P.1511-3) — a 20.7x drop."
    ),
)
def test_alt_none_consistent_with_p1511_v1_topo_grid(version: int, _p1511_v1_andes_alt: float) -> None:
    rho_v3 = float(to_float_array(itu836.surface_water_vapour_density(-22.5, 294.75, 90.0, alt=None)))
    rho_v1 = float(to_float_array(itu836.surface_water_vapour_density(-22.5, 294.75, 90.0, alt=_p1511_v1_andes_alt)))
    assert np.isclose(rho_v3, rho_v1, rtol=0.1, atol=0.1), (
        f"v{version} rho(-22.5, 294.75, 90, alt=None): P.1511-3={rho_v3:.4f} vs P.1511-1={rho_v1:.4f}"
    )


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_alt_none_matches_explicit_p1511_altitude(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    lats = np.array([-80.0, -22.5, 0.0, 29.25, 40.0, 65.0, 89.0])
    lons = np.array([0.0, 294.75, 120.0, 88.875, -3.0, -170.0, 359.5])
    alts = itu1511.topographic_altitude(lats, lons).to(u.km).value
    out_none = to_float_array(_call(fn_name, lats, lons, 1.0, alt=None))
    out_expl = to_float_array(_call(fn_name, lats, lons, 1.0, alt=alts))
    np.testing.assert_allclose(out_none, out_expl, rtol=1e-12, atol=1e-12)


# ---------------------------------------------------------------------------
# 5. Scalar vs array, broadcasting, sequences, units & dtype handling
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("fn_name", "expected_unit"), FUNCTIONS)
def test_scalar_matches_array_and_broadcasting(version: int, fn_name: str, expected_unit: u.UnitBase) -> None:
    lats = np.array([28.717, 40.0, -22.5])
    lons = np.array([77.3, -3.0, 294.75])
    alts = np.array([0.2, 0.5, 1.5])
    arr_out = _call(fn_name, lats, lons, 1.5, alt=alts)
    assert arr_out.unit == expected_unit
    assert arr_out.shape == (3,)
    for i in range(3):
        s_out = _call(fn_name, float(lats[i]), float(lons[i]), 1.5, alt=float(alts[i]))
        assert s_out.unit == expected_unit
        assert np.shape(s_out) == ()
        assert_scalar_matches_array(s_out, arr_out, index=i, label=f"v{version} {fn_name} i={i}")

    # Scalar lat, array lon, alt=None
    lon_out = _call(fn_name, 40.0, np.array([-3.0, 0.0, 3.0]), 5.0, alt=None)
    assert lon_out.shape == (3,)
    assert_scalar_matches_array(_call(fn_name, 40.0, 0.0, 5.0, alt=None), lon_out, index=1)

    # Scalar lat/lon, array alt
    alt_out = _call(fn_name, 40.0, -3.0, 5.0, alt=np.array([0.0, 1.0, 2.0]))
    assert alt_out.shape == (3,)
    assert_scalar_matches_array(_call(fn_name, 40.0, -3.0, 5.0, alt=2.0), alt_out, index=2)

    # List / tuple / 2D / empty
    list_out = _call(fn_name, [40.0, 41.0], [-3.0, -2.0], 5.0, alt=None)
    tuple_out = _call(fn_name, (40.0, 41.0), (-3.0, -2.0), 5.0, alt=None)
    np.testing.assert_allclose(to_float_array(list_out), to_float_array(tuple_out), rtol=1e-12)

    lat_2d = np.array([[40.0, 41.0], [42.0, 43.0]])
    lon_2d = np.array([[-3.0, -2.0], [-1.0, 0.0]])
    out_2d = _call(fn_name, lat_2d, lon_2d, 5.0, alt=0.0)
    assert out_2d.shape == (2, 2)
    assert_scalar_matches_array(_call(fn_name, 42.0, -1.0, 5.0, alt=0.0), out_2d, index=(1, 0))

    empty_out = _call(fn_name, np.array([]), np.array([]), 5.0, alt=None)
    assert empty_out.unit == expected_unit
    assert empty_out.size == 0

    # Array p matches element-by-element scalar calls
    ps = np.array([1.0, 5.0, 50.0])
    p_out = _call(fn_name, 40.0, -3.0, ps, alt=0.5)
    assert p_out.shape == (3,)
    for i, pv in enumerate(ps):
        assert_scalar_matches_array(_call(fn_name, 40.0, -3.0, float(pv), alt=0.5), p_out, index=i)


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_astropy_unit_conversions_and_invalid_units(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    ref = to_float_array(_call(fn_name, 40.0, -3.0, 5.0, alt=1.0))
    eq_cases = (
        (40.0 * u.deg, -3.0 * u.deg, 5.0 * u.pct, 1.0 * u.km),
        (np.deg2rad(40.0) * u.rad, (-180.0) * u.arcmin, 5.0 * u.percent, 1000.0 * u.m),
        (40.0 * u.deg, -3.0 * u.deg, 0.05 * u.dimensionless_unscaled, 100_000.0 * u.cm),
        (40.0, -3.0, 5.0, (1.0 / 1.609344) * u.imperial.mile),
    )
    for la, lo, p, al in eq_cases:
        got = to_float_array(_call(fn_name, la, lo, p, alt=al))
        np.testing.assert_allclose(got, ref, rtol=1e-6, atol=1e-6)

    # Mixed-unit p list
    mixed = to_float_array(_call(fn_name, 40.0, -3.0, [1.0 * u.pct, 0.05 * u.dimensionless_unscaled], alt=1.0))
    ref1 = to_float_array(_call(fn_name, 40.0, -3.0, 1.0, alt=1.0))
    np.testing.assert_allclose(mixed, [float(ref1), float(ref)], rtol=1e-9)

    # Incompatible units must raise UnitConversionError
    bad_cases = (
        (40.0 * u.km, 0.0, 1.0, 0.0),
        (0.0, 10.0 * u.m, 1.0, 0.0),
        (0.0, 0.0, 1.0 * u.m, 0.0),
        (0.0, 0.0, 1.0, 1.0 * u.deg),
    )
    for args in bad_cases:
        with pytest.raises(u.UnitConversionError):
            _call(fn_name, *args)


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_numeric_dtype_variants(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    ref = float(to_float_array(_call(fn_name, 40.0, -3.0, 1.0, alt=0.5)))
    f32 = float(to_float_array(_call(fn_name, np.float32(40.0), np.float32(-3.0), np.float32(1.0), alt=np.float32(0.5))))
    int_bool = float(to_float_array(_call(fn_name, 40, -3, True, alt=0)))
    ref_alt0 = float(to_float_array(_call(fn_name, 40.0, -3.0, 1.0, alt=0.0)))
    assert np.isclose(f32, ref, rtol=1e-4, atol=1e-4)
    assert np.isclose(int_bool, ref_alt0, rtol=1e-12, atol=1e-12)
