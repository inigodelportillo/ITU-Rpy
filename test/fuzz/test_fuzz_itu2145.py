"""Deterministic fuzz and invariant test suite for ITU-R P.2145 (version 0).

Covers all four public model functions:
  - ``barometric_surface_pressure`` (hPa)
  - ``surface_temperature`` (K)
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

from itur.models import itu1511, itu2145
from itur.utils import dataset_dir, load_data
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

VERSIONS = (0,)
AVAILABLE_P = np.array(
    [0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99],
    dtype=float,
)
FUNCTIONS = (
    ("barometric_surface_pressure", u.hPa),
    ("surface_temperature", u.K),
    ("surface_water_vapour_density", u.g / u.m**3),
    ("total_water_vapour_content", u.kg / u.m**2),
)


@pytest.fixture(scope="module", autouse=True)
def _restore_global_versions():
    """Preserve global model versions for itu2145 and itu1511 after this module."""
    orig_2145 = itu2145.get_version()
    orig_1511 = itu1511.get_version()
    try:
        yield
    finally:
        itu2145.change_version(orig_2145)
        itu1511.change_version(orig_1511)


@pytest.fixture(scope="module", params=VERSIONS, ids=lambda v: f"v{v}")
def version(request: pytest.FixtureRequest) -> int:
    """Activate each ITU-R P.2145 version once per module without discarding caches."""
    ver = int(request.param)
    if itu2145.get_version() != ver:
        itu2145.change_version(ver)
    return ver


def _call(fn_name: str, *args, **kwargs):
    return getattr(itu2145, fn_name)(*args, **kwargs)


# ---------------------------------------------------------------------------
# 1. Global grid, raw map consistency & randomized fuzzing
# ---------------------------------------------------------------------------


def test_public_api_matches_expected_functions(version: int) -> None:
    expected = {name for name, _ in FUNCTIONS}
    for name in expected:
        assert callable(getattr(itu2145, name))
    assert itu2145.get_version() == version


@pytest.mark.parametrize(("fn_name", "expected_unit"), FUNCTIONS)
def test_global_grid_finite_and_non_negative(version: int, fn_name: str, expected_unit: u.UnitBase) -> None:
    lats = np.linspace(-90.0, 90.0, 37)
    lons = np.linspace(-180.0, 180.0, 73)
    lat_g, lon_g = np.meshgrid(lats, lons, indexing="ij")
    for p in ("mean", None, 0.01, 0.75, 5.0, 50.0, 99.0):
        for alt in (0.0, None):
            out = _call(fn_name, lat_g, lon_g, p, alt=alt)
            assert isinstance(out, u.Quantity)
            assert out.unit == expected_unit
            assert out.shape == lat_g.shape
            arr = assert_all_finite(out, label=f"v{version} {fn_name} p={p} alt={alt}")
            assert_non_negative(arr, label=f"v{version} {fn_name} p={p} alt={alt}")
            if fn_name == "surface_temperature" and p not in (95.0, 99.0):
                assert float(np.min(arr)) > 180.0, f"Unphysical T min={np.min(arr)} K for p={p}, alt={alt}"


@pytest.mark.parametrize(("fn_name", "expected_unit"), FUNCTIONS)
def test_random_fuzz_valid_domain(version: int, fn_name: str, expected_unit: u.UnitBase) -> None:
    rng = make_rng(20262145 + version)
    n = 300
    lats = rng.uniform(-90.0, 90.0, size=n)
    lons = rng.uniform(-360.0, 720.0, size=n)
    ps = np.exp(rng.uniform(np.log(0.01), np.log(99.0), size=15))
    alts = rng.uniform(-0.43, 30.0, size=n)  # Dead Sea level to stratosphere
    for p in [*list(ps), "mean", None]:
        p_arg = float(p) if isinstance(p, (float, np.floating)) else p
        out_alt = _call(fn_name, lats, lons, p_arg, alt=alts)
        assert out_alt.unit == expected_unit
        arr_alt = assert_all_finite(out_alt, label=f"v{version} {fn_name} rng p={p_arg}")
        assert_non_negative(arr_alt, label=f"v{version} {fn_name} rng p={p_arg}")

        out_def = _call(fn_name, lats, lons, p_arg, alt=None)
        assert out_def.unit == expected_unit
        arr_def = assert_all_finite(out_def, label=f"v{version} {fn_name} rng default alt p={p_arg}")
        assert_non_negative(arr_def, label=f"v{version} {fn_name} rng default alt p={p_arg}")
        if fn_name == "barometric_surface_pressure":
            assert float(np.min(arr_def)) > 300.0
            assert float(np.max(arr_def)) < 1200.0
        elif fn_name == "surface_temperature" and (p_arg in ("mean", None) or float(p_arg) <= 90.0):
            assert float(np.min(arr_def)) > 180.0
            assert float(np.max(arr_def)) < 350.0


@pytest.mark.parametrize(
    ("fn_name", "prefix"),
    [
        ("barometric_surface_pressure", "P"),
        ("surface_temperature", "T"),
        ("surface_water_vapour_density", "RHO"),
        ("total_water_vapour_content", "V"),
    ],
)
def test_exact_grid_nodes_match_raw_mean_maps(version: int, fn_name: str, prefix: str) -> None:
    """At exact 0.25-deg nodes with alt=Z_ground, output must match raw mean map identically."""
    z_ground = load_data(dataset_dir / "2145/v0_Z_ground.npz")
    raw_mean = load_data(dataset_dir / f"2145/v0_{prefix}_mean.npz")
    rs = np.arange(0, 721, 16)
    cs = np.arange(0, 1441, 16)
    rg, cg = np.meshgrid(rs, cs, indexing="ij")
    lats = -90.0 + rg * 0.25
    lons = -180.0 + cg * 0.25
    alts = z_ground[rg, cg]
    out = to_float_array(_call(fn_name, lats, lons, p="mean", alt=alts))
    np.testing.assert_allclose(out, raw_mean[rg, cg], rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_mean_equals_none_and_within_ccdf_envelope(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    lats = np.linspace(-90.0, 90.0, 37)
    lons = np.linspace(-180.0, 180.0, 73)
    lat_g, lon_g = np.meshgrid(lats, lons, indexing="ij")
    v_mean = to_float_array(_call(fn_name, lat_g, lon_g, p="mean", alt=None))
    v_none = to_float_array(_call(fn_name, lat_g, lon_g, p=None, alt=None))
    np.testing.assert_array_equal(v_mean, v_none)

    v_001 = to_float_array(_call(fn_name, lat_g, lon_g, p=0.01, alt=None))
    v_99 = to_float_array(_call(fn_name, lat_g, lon_g, p=99.0, alt=None))
    assert np.all(v_mean >= v_99 - 1e-9)
    assert np.all(v_mean <= v_001 + 1e-9)


def test_auxiliary_maps_finite_and_seamless(version: int) -> None:
    """Verify scale-height and Z_ground maps have no NaN/Inf, constant poles, and exact ±180 seam."""
    for filename, expect_positive in (
        ("v0_PSCH.npz", True),
        ("v0_TSCH.npz", False),
        ("v0_VSCH.npz", True),
        ("v0_Z_ground.npz", False),
    ):
        arr = load_data(dataset_dir / f"2145/{filename}")
        assert arr.shape == (721, 1441)
        assert_all_finite(arr, label=filename)
        if expect_positive:
            assert float(np.min(arr)) > 0.0, f"{filename} has non-positive values"
        assert float(np.ptp(arr[0])) == 0.0, f"{filename} South Pole not constant"
        assert float(np.ptp(arr[-1])) == 0.0, f"{filename} North Pole not constant"
        assert float(np.max(np.abs(arr[:, 0] - arr[:, -1]))) == 0.0, f"{filename} ±180 seam mismatch"
    tsch = load_data(dataset_dir / "2145/v0_TSCH.npz")
    assert float(np.max(tsch)) < 0.0, "Expected strictly negative temperature lapse rate"


# ---------------------------------------------------------------------------
# 2. Invalid / edge inputs & version validation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.parametrize("bad_p", [0, 0.0, -0.0, -1.0, -1e6, np.nan, np.inf, -np.inf])
def test_non_positive_or_nonfinite_p_returns_nan(version: int, fn_name: str, _unit: u.UnitBase, bad_p: float) -> None:
    out = to_float_array(_call(fn_name, 40.0, -70.0, bad_p, alt=0.0))
    assert np.isnan(out)


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_mixed_valid_and_invalid_p_array(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    ps = np.array([0.0, 1.0, np.nan, 5.0, -2.0, np.inf])
    out = to_float_array(_call(fn_name, 40.0, -70.0, ps, alt=0.0))
    assert out.shape == (6,)
    assert np.all(np.isnan(out[[0, 2, 4, 5]]))
    assert_all_finite(out[[1, 3]], label=f"{fn_name} valid p slice")
    assert np.isclose(out[1], float(to_float_array(_call(fn_name, 40.0, -70.0, 1.0, alt=0.0))))
    assert np.isclose(out[3], float(to_float_array(_call(fn_name, 40.0, -70.0, 5.0, alt=0.0))))


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.parametrize("bad_lat", [-90.001, 90.001, -90.0 - 1e-12, 90.0 + 1e-12, -120.0, 120.0, np.nan, np.inf, -np.inf])
def test_out_of_bounds_or_nonfinite_lat_returns_nan(version: int, fn_name: str, _unit: u.UnitBase, bad_lat: float) -> None:
    out = to_float_array(_call(fn_name, bad_lat, 0.0, 1.0, alt=0.0))
    assert np.isnan(out)


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_nan_lon_or_nonfinite_alt_returns_nan(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    assert np.isnan(to_float_array(_call(fn_name, 40.0, np.nan, 1.0, alt=0.0)))
    assert np.isnan(to_float_array(_call(fn_name, 40.0, np.nan, 1.0, alt=None)))
    assert np.isnan(to_float_array(_call(fn_name, 40.0, -70.0, 1.0, alt=np.nan)))
    assert np.isnan(to_float_array(_call(fn_name, 40.0, -70.0, 1.0, alt=np.inf)))
    assert np.isnan(to_float_array(_call(fn_name, 40.0, -70.0, 1.0, alt=-np.inf)))


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.parametrize("extrap_p", [1e-6, 0.001, 0.0099, 99.01, 99.5, 100.0])
def test_out_of_map_p_emits_warning(version: int, fn_name: str, _unit: u.UnitBase, extrap_p: float) -> None:
    with pytest.warns(RuntimeWarning, match=r"between 0\.01% and 99%"):
        out = to_float_array(_call(fn_name, 40.0, -70.0, extrap_p, alt=0.0))
    assert_all_finite(out, label=f"{fn_name} extrap_p={extrap_p}")
    assert_non_negative(out, label=f"{fn_name} extrap_p={extrap_p}")


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.parametrize("bad_mode", ["MEAN", "invalid", "", "std", ["mean", 1.0], ["mean", "mean"]])
def test_invalid_string_p_raises_value_error(version: int, fn_name: str, _unit: u.UnitBase, bad_mode) -> None:
    with pytest.raises(ValueError):
        _call(fn_name, 40.0, -70.0, bad_mode, alt=0.0)


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_np_str_mean_supported(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    ref = float(to_float_array(_call(fn_name, 40.0, -70.0, "mean", alt=0.0)))
    got = float(to_float_array(_call(fn_name, 40.0, -70.0, np.str_("mean"), alt=0.0)))
    assert got == ref


def test_invalid_version_rejected() -> None:
    orig = itu2145.get_version()
    try:
        for bad_ver in (-1, 1, 2, "0", None, 0.5):
            with pytest.raises(ValueError, match="not implemented"):
                itu2145.change_version(bad_ver)  # type: ignore[arg-type]
        assert itu2145.get_version() == orig
    finally:
        itu2145.change_version(orig)


# ---------------------------------------------------------------------------
# 3. Monotonicity & continuity (p knots, log-p linearity, alt, spatial seams)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_p_knot_continuity(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    pts = ((0.0, 0.0), (40.25, -70.5), (-33.87, 151.21), (27.988, 86.925), (78.2, 15.6))
    for lat, lon in pts:
        for k in AVAILABLE_P[1:-1]:
            kf = float(k)
            assert_boundary_jump_free(
                lambda pv, la=lat, lo=lon: _call(fn_name, la, lo, pv, alt=0.5),
                kf,
                eps=1e-5 * kf,
                abs_tol=1e-2,
                rel_tol=1e-2,
                label=f"v{version} {fn_name} ({lat},{lon}) p={kf}",
            )


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_log_p_linearity_between_knots(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    """Midpoint in log(p) between adjacent knots must equal arithmetic mean of endpoint values."""
    for p_b, p_a in ((0.01, 0.02), (0.5, 1.0), (10.0, 20.0), (80.0, 90.0)):
        p_mid = float(np.sqrt(p_b * p_a))
        vb = float(to_float_array(_call(fn_name, 40.123, -70.456, p_b, alt=0.3)))
        va = float(to_float_array(_call(fn_name, 40.123, -70.456, p_a, alt=0.3)))
        vm = float(to_float_array(_call(fn_name, 40.123, -70.456, p_mid, alt=0.3)))
        assert np.isclose(vm, 0.5 * (vb + va), rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_p_monotonicity_dense_sweep(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    rng = make_rng(20262146 + version)
    p_sweep = np.geomspace(0.01, 99.0, 40)
    lats = rng.uniform(-90.0, 90.0, size=25)
    lons = rng.uniform(-180.0, 180.0, size=25)
    vals = to_float_array(_call(fn_name, lats, lons, p_sweep, alt=0.5))
    assert vals.shape == (40, 25)
    for i in range(25):
        assert_monotone(
            p_sweep,
            vals[:, i],
            direction="non_increasing",
            atol=1e-9,
            label=f"v{version} {fn_name} ({lats[i]:.2f},{lons[i]:.2f})",
        )


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_alt_monotonicity_and_continuity(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    alts = np.linspace(-0.5, 30.0, 62)
    for lat, lon in ((0.0, 0.0), (40.2, -70.4), (-33.8, 151.2), (27.988, 86.925)):
        vals = to_float_array(_call(fn_name, lat, lon, p=1.0, alt=alts))
        assert_monotone(
            alts,
            vals,
            direction="non_increasing",
            atol=1e-9,
            label=f"v{version} {fn_name} alt ({lat},{lon})",
        )
        assert_continuous(
            alts,
            vals,
            abs_tol=20.0 if fn_name == "barometric_surface_pressure" else 5.0,
            rel_tol=0.15,
            neighbor_ratio=3.0,
            label=f"v{version} {fn_name} alt cont ({lat},{lon})",
        )


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_grid_cell_boundary_continuity(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    """Bilinear interpolation must be continuous across 0.25-deg cell lines and ±180-deg seam."""
    for lon_b in (-180.0, -70.25, 0.0, 120.5, 180.0):
        assert_boundary_jump_free(
            lambda lo, lb=lon_b: _call(fn_name, 40.1, lo, p=1.5, alt=0.5),
            lon_b,
            eps=1e-4,
            abs_tol=1e-2,
            rel_tol=1e-2,
            label=f"v{version} {fn_name} lon={lon_b}",
        )
    for lat_b in (-45.0, 0.0, 40.25, 75.5):
        assert_boundary_jump_free(
            lambda la, lb=lat_b: _call(fn_name, la, -70.1, p=1.5, alt=0.5),
            lat_b,
            eps=1e-4,
            abs_tol=1e-2,
            rel_tol=1e-2,
            label=f"v{version} {fn_name} lat={lat_b}",
        )


# ---------------------------------------------------------------------------
# 4. Longitude wrap-around, pole constancy & alt=None vs P.1511
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_longitude_wraparound_and_seam_periodicity(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    rng = make_rng(20262147 + version)
    lats = rng.uniform(-89.9, 89.9, size=50)
    lons = rng.uniform(-180.0, 180.0, size=50)
    base = to_float_array(_call(fn_name, lats, lons, p=1.0, alt=0.5))
    for shift in (-720.0, -360.0, 360.0, 720.0):
        shifted = to_float_array(_call(fn_name, lats, lons + shift, p=1.0, alt=0.5))
        np.testing.assert_allclose(shifted, base, rtol=1e-11, atol=1e-11)

    seam_lats = np.linspace(-90.0, 90.0, 721)
    west = to_float_array(_call(fn_name, seam_lats, -180.0, p=1.0, alt=0.5))
    east = to_float_array(_call(fn_name, seam_lats, 180.0, p=1.0, alt=0.5))
    np.testing.assert_allclose(west, east, rtol=0.0, atol=1e-12)

    west_def = to_float_array(_call(fn_name, seam_lats, -180.0, p=1.0, alt=None))
    east_def = to_float_array(_call(fn_name, seam_lats, 180.0, p=1.0, alt=None))
    np.testing.assert_allclose(west_def, east_def, rtol=0.0, atol=1e-12)


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_pole_longitude_invariance_explicit_alt(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    pole_lons = np.linspace(-180.0, 180.0, 73)
    for pole_lat in (-90.0, 90.0):
        vals = to_float_array(_call(fn_name, pole_lat, pole_lons, p=1.0, alt=0.5))
        assert float(np.ptp(vals)) == 0.0, f"{fn_name} varies at pole lat={pole_lat}: ptp={np.ptp(vals)}"


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_north_pole_longitude_invariance_default_alt(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    pole_lons = np.linspace(-180.0, 180.0, 73)
    vals = to_float_array(_call(fn_name, 90.0, pole_lons, p=1.0, alt=None))
    assert float(np.ptp(vals)) == 0.0


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_alt_none_matches_explicit_p1511_altitude(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    rng = make_rng(20262148 + version)
    lats = np.concatenate([[-90.0, -80.0, -45.0, 0.0, 27.988, 40.0, 90.0], rng.uniform(-90.0, 90.0, 50)])
    lons = np.concatenate([[-180.0, 0.0, 86.925, 180.0, 360.0, -540.0, 12.3], rng.uniform(-360.0, 720.0, 50)])
    alts = itu1511.topographic_altitude(lats, lons)
    for p in ("mean", 1.0, 50.0):
        out_none = to_float_array(_call(fn_name, lats, lons, p=p, alt=None))
        out_expl = to_float_array(_call(fn_name, lats, lons, p=p, alt=alts))
        np.testing.assert_allclose(out_none, out_expl, rtol=1e-12, atol=1e-12)


# ---------------------------------------------------------------------------
# 5. Scalar vs array, broadcasting, sequences, units & dtype handling
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("fn_name", "expected_unit"), FUNCTIONS)
def test_scalar_matches_array_and_broadcasting(version: int, fn_name: str, expected_unit: u.UnitBase) -> None:
    lats = np.array([28.717, 40.0, -22.5])
    lons = np.array([77.3, -3.0, 294.75])
    alts = np.array([0.2, 0.5, 1.5])
    for p in ("mean", 2.5):
        arr_out = _call(fn_name, lats, lons, p, alt=alts)
        assert arr_out.unit == expected_unit
        assert arr_out.shape == (3,)
        for i in range(3):
            s_out = _call(fn_name, float(lats[i]), float(lons[i]), p, alt=float(alts[i]))
            assert s_out.unit == expected_unit
            assert np.shape(s_out) == ()
            assert_scalar_matches_array(s_out, arr_out, index=i, label=f"v{version} {fn_name} p={p} i={i}")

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

    empty_p = _call(fn_name, 40.0, -70.0, np.array([]), alt=0.0)
    assert empty_p.unit == expected_unit
    assert empty_p.size == 0

    # Array p matches element-by-element scalar calls
    ps = np.array([1.0, 5.0, 50.0])
    p_out = _call(fn_name, 40.0, -3.0, ps, alt=0.5)
    assert p_out.shape == (3,)
    for i, pv in enumerate(ps):
        assert_scalar_matches_array(_call(fn_name, 40.0, -3.0, float(pv), alt=0.5), p_out, index=i)

    # 2D lat/lon + 1D p -> (len(p), 2, 2)
    p2_out = _call(fn_name, lat_2d, lon_2d, np.array([1.0, 5.0]), alt=0.0)
    assert p2_out.shape == (2, 2, 2)
    assert_scalar_matches_array(_call(fn_name, 42.0, -1.0, 5.0, alt=0.0), p2_out, index=(1, 1, 0))


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_broadcast_shape_mismatch_raises(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    with pytest.raises(ValueError, match="broadcast"):
        _call(fn_name, np.array([40.0, 41.0]), np.array([-70.0, -71.0, -72.0]), 1.0, alt=0.0)
    with pytest.raises(ValueError, match="broadcast"):
        _call(fn_name, [40.0, 41.0], [-70.0, -71.0], None, alt=[])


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

    mixed = to_float_array(_call(fn_name, 40.0, -3.0, [1.0 * u.pct, 0.05 * u.dimensionless_unscaled], alt=1.0))
    ref1 = to_float_array(_call(fn_name, 40.0, -3.0, 1.0, alt=1.0))
    np.testing.assert_allclose(mixed, [float(ref1), float(ref)], rtol=1e-9)

    bad_cases = (
        (40.0 * u.km, 0.0, 1.0, 0.0),
        (0.0, 10.0 * u.m, 1.0, 0.0),
        (0.0, 0.0, 1.0 * u.m, 0.0),
        (0.0, 0.0, 1.0, 1.0 * u.deg),
        (40.0 * u.dimensionless_unscaled, 0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0, 1.0 * u.dimensionless_unscaled),
    )
    for args in bad_cases:
        with pytest.raises(u.UnitConversionError):
            _call(fn_name, *args)


@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_numeric_dtype_variants(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    ref = float(to_float_array(_call(fn_name, 40.0, -3.0, 1.0, alt=0.5)))
    f32 = float(to_float_array(_call(fn_name, np.float32(40.0), np.float32(-3.0), np.float32(1.0), alt=np.float32(0.5))))
    arr0 = float(to_float_array(_call(fn_name, np.array(40.0), np.array(-3.0), np.array(1.0), alt=np.array(0.5))))
    int_bool = float(to_float_array(_call(fn_name, 40, -3, True, alt=0)))
    false_p = float(to_float_array(_call(fn_name, 40, -3, False, alt=0)))
    ref_alt0 = float(to_float_array(_call(fn_name, 40.0, -3.0, 1.0, alt=0.0)))
    obj_p = to_float_array(_call(fn_name, 40.0, -3.0, np.array([1, 5], dtype=object), alt=0.5))

    assert np.isclose(f32, ref, rtol=1e-4, atol=1e-4)
    assert np.isclose(arr0, ref, rtol=1e-12, atol=1e-12)
    assert np.isclose(int_bool, ref_alt0, rtol=1e-12, atol=1e-12)
    assert np.isnan(false_p)
    assert obj_p.shape == (2,)
    assert np.isclose(obj_p[0], ref, rtol=1e-12, atol=1e-12)


# ---------------------------------------------------------------------------
# 6. Confirmed real bugs (tracked strictly with xfail)
# ---------------------------------------------------------------------------


@pytest.mark.xfail(
    reason=(
        "Confirmed data artifact in ITU-R P.2145-0 v0_T_95.npz (2,171 pixels) and "
        "v0_T_99.npz (12,080 pixels): temperatures below 205 K in East Antarctica are "
        "encoded as exact 0.0 K, causing surface_temperature() to return absolute zero "
        "(0.0 K) with alt=None and unphysical ~12 K with alt=0.0."
    ),
    strict=True,
)
@pytest.mark.parametrize("p", [95.0, 99.0])
def test_bug_antarctica_surface_temperature_zero_kelvin_hole(version: int, p: float) -> None:
    t_val = float(to_float_array(itu2145.surface_temperature(-80.0, 88.75, p=p, alt=None)))
    assert t_val > 180.0, f"Unphysical Antarctic surface temperature {t_val} K at p={p}%"


@pytest.mark.xfail(
    reason=(
        "Confirmed discontinuity caused by the 0.0 K hole in v0_T_95.npz / v0_T_99.npz: "
        "at lat=-80.0 deg, p=99%, surface_temperature drops by 205.08 K across a single "
        "0.25-deg longitude step (28.50 -> 28.75 deg E), and at (-80.0, 88.75) it drops "
        "by 205.82 K between p=90% and p=95% (interpolating to 122.1 K at p=92%)."
    ),
    strict=True,
)
def test_bug_antarctica_surface_temperature_205k_cliff(version: int) -> None:
    t_west = float(to_float_array(itu2145.surface_temperature(-80.0, 28.5, p=99.0, alt=None)))
    t_east = float(to_float_array(itu2145.surface_temperature(-80.0, 28.75, p=99.0, alt=None)))
    assert abs(t_west - t_east) < 20.0, f"205 K spatial cliff: {t_west:.2f} -> {t_east:.2f} K"


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu2145._resolve_p_bounds (lines 95-110): exceedance probabilities "
        "p > 100% are impossible yet warn and extrapolate linearly in log(p) (clamping "
        "negative values to 0.0) instead of returning NaN."
    ),
    strict=True,
)
@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
@pytest.mark.parametrize("bad_p", [100.1, 150.0, 1000.0])
def test_bug_impossible_p_above_100_returns_nan(version: int, fn_name: str, _unit: u.UnitBase, bad_p: float) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out = to_float_array(_call(fn_name, 40.0, -70.0, bad_p, alt=0.0))
    assert np.isnan(out)


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu2145._scale_grid_values / _bilinear_combine: extreme negative "
        "altitude (alt=-10000 km) overflows exp(-delta_h / scale_height) to inf, yielding "
        "inf at interior points and nan at exact grid points (via inf * 0.0 bilinear weight)."
    ),
    strict=True,
)
@pytest.mark.parametrize(
    "fn_name",
    ["barometric_surface_pressure", "surface_water_vapour_density", "total_water_vapour_content"],
)
def test_bug_extreme_negative_alt_overflow_and_nan(version: int, fn_name: str) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out_grid = to_float_array(_call(fn_name, 40.0, -70.0, 1.0, alt=-10000.0))
        out_int = to_float_array(_call(fn_name, 40.1, -70.1, 1.0, alt=-10000.0))
    assert np.isfinite(out_grid) and np.isfinite(out_int)


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu2145.__interpolator_2145__ (line 208): unbounded linear lapse-rate "
        "scaling for surface_temperature becomes negative above ~54 km and np.maximum(res, 0.0) "
        "silently clamps it to absolute zero (0.0 K)."
    ),
    strict=True,
)
def test_bug_high_alt_surface_temperature_clamped_to_zero_kelvin(version: int) -> None:
    t_val = float(to_float_array(itu2145.surface_temperature(40.0, -70.0, p="mean", alt=60.0)))
    assert t_val > 0.0, f"surface_temperature clamped to {t_val} K at alt=60 km"


@pytest.mark.xfail(
    reason=(
        "Confirmed minor bug in itu2145._prepare_inputs (line 410): redundant np.mod() wraps "
        "lon before finiteness checking in __interpolator_2145__, emitting a spurious "
        "RuntimeWarning('invalid value encountered in remainder') for lon=±inf."
    ),
    strict=True,
)
@pytest.mark.parametrize("bad_lon", [np.inf, -np.inf])
def test_bug_inf_lon_emits_no_remainder_warning(version: int, bad_lon: float) -> None:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out = to_float_array(itu2145.surface_temperature(40.0, bad_lon, p=1.0, alt=None))
    assert np.isnan(out)
    assert not caught, f"Unexpected warning(s): {[str(w.message) for w in caught]}"


@pytest.mark.xfail(
    reason=(
        "Confirmed cross-model defect with alt=None: itu2145's own digital maps are strictly "
        "constant at both poles (0.0 span), but itu1511-3's v2_topo.npz varies by 1.31 m across "
        "longitude at lat=-90 deg, causing South Pole output to vary (e.g. 0.138 hPa in P)."
    ),
    strict=True,
)
@pytest.mark.parametrize(("fn_name", "_unit"), FUNCTIONS)
def test_bug_south_pole_longitude_invariance_default_alt(version: int, fn_name: str, _unit: u.UnitBase) -> None:
    pole_lons = np.linspace(-180.0, 180.0, 73)
    vals = to_float_array(_call(fn_name, -90.0, pole_lons, p=1.0, alt=None))
    assert float(np.ptp(vals)) == 0.0, f"{fn_name} varies at South Pole with alt=None: ptp={np.ptp(vals)}"


@pytest.mark.xfail(
    reason=(
        "Confirmed asymmetric None handling in itu2145._prepare_inputs (line 410): lat=None "
        "silently returns NaN while lon=None crashes with TypeError in np.mod(lon + 180.0, 360.0)."
    ),
    strict=True,
)
def test_bug_none_lat_and_lon_handled_consistently(version: int) -> None:
    with pytest.raises((TypeError, ValueError)):
        itu2145.surface_temperature(None, 0.0, p=1.0, alt=0.0)


@pytest.mark.xfail(
    reason=(
        "Confirmed asymmetric complex-number coercion in itu2145: lat=40+5j and alt=1+5j "
        "silently discard the imaginary part via np.asarray(..., dtype=float), whereas "
        "lon=-70+5j raises TypeError in np.mod() at line 410."
    ),
    strict=True,
)
@pytest.mark.parametrize("bad_case", ["lat", "alt"])
def test_bug_complex_coordinates_rejected(version: int, bad_case: str) -> None:
    with pytest.raises((TypeError, ValueError)):
        if bad_case == "lat":
            itu2145.surface_temperature(40.0 + 5.0j, -70.0, p=1.0, alt=0.0)
        else:
            itu2145.surface_temperature(40.0, -70.0, p=1.0, alt=1.0 + 5.0j)
