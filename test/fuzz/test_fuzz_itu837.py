"""Fuzz and invariant tests for Recommendation ITU-R P.837 (versions 5, 6, 7, 8).

Covers all six public functions of ``itur.models.itu837``:
- ``rainfall_probability``
- ``rainfall_rate`` (both ``mode='approx'`` and ``mode='exact'``)
- ``unavailability_from_rainfall_rate``
- ``monthly_rainfall_probability`` (v8; NotImplementedError on v5-v7)
- ``monthly_rainfall_rate`` (v8; NotImplementedError on v5-v7)
- ``monthly_unavailability_from_rainfall_rate`` (v8; NotImplementedError on v5-v7)

Tests are ordered so default v8 runs first while its NPZ interpolators stay
warm across tests (avoiding repeated disk reloads after ``conftest.py`` resets
version state), followed by v5/v6, v7, and cross-model ``itu1510`` coupling.

Confirmed real bugs are tracked with ``@pytest.mark.xfail(strict=True)``.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu837, itu1510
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

V56_VERSIONS = [5, 6]
DAYS_PER_MONTH = np.array([31.0, 28.25, 31.0, 30.0, 31.0, 30.0, 31.0, 31.0, 30.0, 31.0, 30.0, 31.0])

# Representative climates: tropics, temperate coastal, mid-lat, desert, high-lat, Gulf of Alaska
SAMPLE_COORDS = [
    (0.0, 100.0),
    (40.0, -70.0),
    (51.5, -0.14),
    (-33.8, 151.2),
    (25.0, 55.0),
    (65.0, 20.0),
    (59.3, -140.0),
]


def _check_annual_invariants(version: int, *, zero_rain_coord: tuple[float, float], rt_rtol: float) -> None:
    """Shared annual fuzz/invariant suite for any P.837 version (5, 6, 7, 8)."""
    itu837.change_version(version)
    rng = make_rng(20261225 + version)

    # 1. Global random fuzz: finiteness, bounds, non-negativity
    lats = rng.uniform(-90.0, 90.0, size=400)
    lons = rng.uniform(-180.0, 180.0, size=400)
    R = 10.0 ** rng.uniform(-4.0, 3.0, size=400)

    p0 = itu837.rainfall_probability(lats, lons)
    assert p0.unit == u.pct
    assert_in_range(p0, 0.0, 100.0, label=f"v{version} P0")

    p_exc = itu837.unavailability_from_rainfall_rate(lats, lons, R)
    assert p_exc.unit == u.pct
    p_exc_arr = assert_in_range(p_exc, 0.0, 100.0, label=f"v{version} unavail")
    assert np.all(p_exc_arr <= to_float_array(p0) + 1e-12)

    lats_rr = rng.uniform(-90.0, 90.0, size=25)
    lons_rr = rng.uniform(-180.0, 180.0, size=25)
    ps_rr = np.array([1e-4, 0.001, 0.01, 0.1, 1.0, 10.0, 50.0, 99.9])
    for mode in ("approx", "exact"):
        rr = itu837.rainfall_rate(lats_rr, lons_rr, ps_rr, mode=mode)
        assert rr.unit == u.mm / u.hr
        assert rr.shape == (len(ps_rr), len(lats_rr))
        assert_all_finite(rr, label=f"v{version} rr mode={mode}")
        assert_non_negative(rr, label=f"v{version} rr mode={mode}")

    # 2. Monotonicity vs p and R
    ps_mono = np.logspace(-5, np.log10(99.0), 30)
    rs_mono = np.concatenate(([0.0], np.logspace(-4, 3, 200)))
    for lat, lon in [(0.0, 100.0), (40.0, -70.0), (51.5, -0.14), (25.0, 55.0)]:
        rates = itu837.rainfall_rate(lat, lon, ps_mono, mode="exact")
        assert_monotone(ps_mono, rates, direction="non_increasing", atol=1e-9, label=f"v{version} rr({lat},{lon})")
        probs = itu837.unavailability_from_rainfall_rate(lat, lon, rs_mono)
        assert_monotone(rs_mono, probs, direction="non_increasing", atol=1e-12, label=f"v{version} unavail({lat},{lon})")

    # 3. Round-trip p -> R -> p and R -> p -> R
    for lat, lon in SAMPLE_COORDS:
        p0_loc = float(to_float_array(itu837.rainfall_probability(lat, lon)))
        for p_in in (1e-5, 1e-4, 0.001, 0.01, 0.1, 0.5, 1.0, 5.0):
            if p_in >= p0_loc:
                continue
            r = itu837.rainfall_rate(lat, lon, p_in, mode="exact")
            p_out = float(to_float_array(itu837.unavailability_from_rainfall_rate(lat, lon, r)))
            np.testing.assert_allclose(p_out, p_in, rtol=rt_rtol, atol=0.0)

    for lat, lon in [(0.0, 100.0), (40.0, -70.0), (51.5, -0.14), (-33.8, 151.2)]:
        for r_in in (0.1, 1.0, 5.0, 15.0, 40.0, 100.0):
            p = float(to_float_array(itu837.unavailability_from_rainfall_rate(lat, lon, r_in)))
            if p <= 0.0:
                continue
            r_out = float(to_float_array(itu837.rainfall_rate(lat, lon, p, mode="exact")))
            np.testing.assert_allclose(r_out, r_in, rtol=rt_rtol, atol=1e-8)

    # 4. Dense lat/lon sweeps & antimeridian/prime-meridian wrap-around
    lats_sweep = np.linspace(-90.0, 90.0, 721)
    lons_sweep = np.linspace(-180.0, 180.0, 1441)
    p0_lat = itu837.rainfall_probability(lats_sweep, 10.0)
    p0_lon = itu837.rainfall_probability(40.0, lons_sweep)
    assert_in_range(p0_lat, 0.0, 100.0, label=f"v{version} P0 lat sweep")
    assert_in_range(p0_lon, 0.0, 100.0, label=f"v{version} P0 lon sweep")
    # Real GPCC/Alps/CA coast gradients on 0.25 deg grid can step ~3-4% per 0.25 deg
    assert_continuous(lats_sweep, p0_lat, abs_tol=5.0, label=f"v{version} P0 lat sweep")
    assert_continuous(lons_sweep, p0_lon, abs_tol=5.0, label=f"v{version} P0 lon sweep")

    probe_lats = np.linspace(-90.0, 90.0, 181)
    np.testing.assert_allclose(
        to_float_array(itu837.rainfall_probability(probe_lats, -180.0)),
        to_float_array(itu837.rainfall_probability(probe_lats, 180.0)),
        rtol=0.0,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        to_float_array(itu837.rainfall_probability(probe_lats, 0.0)),
        to_float_array(itu837.rainfall_probability(probe_lats, 360.0)),
        rtol=0.0,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        to_float_array(itu837.rainfall_probability(probe_lats, -179.999)),
        to_float_array(itu837.rainfall_probability(probe_lats, 179.999)),
        rtol=0.0,
        atol=0.05,
    )
    np.testing.assert_allclose(
        to_float_array(itu837.rainfall_rate(probe_lats, -180.0, 0.01)),
        to_float_array(itu837.rainfall_rate(probe_lats, 180.0, 0.01)),
        rtol=0.0,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        to_float_array(itu837.rainfall_rate(probe_lats, -179.999, 0.01)),
        to_float_array(itu837.rainfall_rate(probe_lats, 179.999, 0.01)),
        rtol=0.0,
        atol=0.05,
    )
    # Tiny negative longitude (-1e-17) wraps to 360.0 -> must match lon=0.0
    np.testing.assert_allclose(
        to_float_array(itu837.rainfall_probability(40.0, -1e-17)),
        to_float_array(itu837.rainfall_probability(40.0, 0.0)),
        rtol=0.0,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        to_float_array(itu837.rainfall_rate(40.0, -1e-17, 0.01)),
        to_float_array(itu837.rainfall_rate(40.0, 0.0, 0.01)),
        rtol=0.0,
        atol=1e-12,
    )

    # 5. Polar boundaries and out-of-range latitudes
    for pole in (-90.0, 90.0):
        assert_in_range(itu837.rainfall_probability(pole, 0.0), 0.0, 100.0)
        assert_non_negative(assert_all_finite(itu837.rainfall_rate(pole, 0.0, 0.01)))
        assert_in_range(itu837.unavailability_from_rainfall_rate(pole, 0.0, 5.0), 0.0, 100.0)
    for lat_oob in (-90.001, 90.001, -95.0, 95.0):
        assert np.isnan(to_float_array(itu837.rainfall_probability(lat_oob, 0.0)))
        assert np.isnan(to_float_array(itu837.rainfall_rate(lat_oob, 0.0, 0.01, mode="approx")))
        assert np.isnan(to_float_array(itu837.rainfall_rate(lat_oob, 0.0, 0.1, mode="exact")))
        assert np.isnan(to_float_array(itu837.unavailability_from_rainfall_rate(lat_oob, 0.0, 5.0)))

    # 6. Piecewise boundaries: p=0.01 (exact mode), p=P0, zero-rain cell
    for lat, lon in [(59.3, -140.0), (-19.8, 160.0), (-33.8, 151.2)]:
        assert_boundary_jump_free(
            lambda p, lat=lat, lon=lon: itu837.rainfall_rate(lat, lon, p, mode="exact"),
            0.01,
            eps=1e-6,
            abs_tol=0.05,
            rel_tol=0.01,
            label=f"v{version} exact p=0.01 at ({lat},{lon})",
        )
    p0_ref = float(to_float_array(itu837.rainfall_probability(40.0, -70.0)))
    assert float(to_float_array(itu837.rainfall_rate(40.0, -70.0, p0_ref, mode="exact"))) == 0.0
    assert float(to_float_array(itu837.rainfall_rate(40.0, -70.0, p0_ref * (1.0 - 1e-6), mode="exact"))) < 0.01
    assert float(to_float_array(itu837.rainfall_rate(40.0, -70.0, p0_ref * (1.0 + 1e-6), mode="exact"))) == 0.0

    zlat, zlon = zero_rain_coord
    assert float(to_float_array(itu837.unavailability_from_rainfall_rate(zlat, zlon, 0.0))) == 0.0
    assert float(to_float_array(itu837.rainfall_rate(zlat, zlon, 0.01, mode="exact"))) == 0.0

    # 7. Scalar vs array consistency and empty arrays
    lats_1d = np.array([40.0, 51.5, -33.8])
    lons_1d = np.array([-70.0, -0.14, 151.2])
    ps_1d = np.array([0.005, 0.01, 0.1])
    rs_1d = np.array([1.0, 10.0, 40.0])

    p0_arr = itu837.rainfall_probability(lats_1d, lons_1d)
    u_arr = itu837.unavailability_from_rainfall_rate(lats_1d, lons_1d, rs_1d)
    rr_arr = itu837.rainfall_rate(lats_1d, lons_1d, ps_1d, mode="approx")
    assert p0_arr.shape == (3,)
    assert u_arr.shape == (3,)
    assert rr_arr.shape == (3, 3)

    for i in range(3):
        assert_scalar_matches_array(itu837.rainfall_probability(lats_1d[i], lons_1d[i]), p0_arr, index=i)
        assert_scalar_matches_array(
            itu837.unavailability_from_rainfall_rate(lats_1d[i], lons_1d[i], rs_1d[i]),
            u_arr,
            index=i,
        )
        for j in range(3):
            assert_scalar_matches_array(
                itu837.rainfall_rate(lats_1d[i], lons_1d[i], ps_1d[j], mode="approx"),
                rr_arr,
                index=(j, i),
            )

    assert itu837.rainfall_probability(np.array([]), np.array([])).shape == (0,)
    assert itu837.rainfall_rate(np.array([]), np.array([]), 0.01).shape == (0,)
    assert itu837.rainfall_rate(40.0, -70.0, np.array([])).shape == (0,)
    assert itu837.unavailability_from_rainfall_rate(np.array([]), np.array([]), np.array([])).shape == (0,)

    # 8. Astropy unit conversions & invalid unit/mode rejection
    lat_deg, lon_deg = 40.0, -70.0
    lat_rad, lon_rad = np.deg2rad(lat_deg) * u.rad, np.deg2rad(lon_deg) * u.rad

    np.testing.assert_allclose(to_float_array(itu837.rainfall_probability(lat_rad, lon_rad)), p0_ref, rtol=1e-12, atol=1e-12)
    r_ref = float(to_float_array(itu837.rainfall_rate(lat_deg, lon_deg, 0.01)))
    np.testing.assert_allclose(
        to_float_array(itu837.rainfall_rate(lat_rad, lon_rad, 0.01 * u.pct)), r_ref, rtol=1e-12, atol=1e-12
    )
    np.testing.assert_allclose(
        to_float_array(itu837.rainfall_rate(lat_deg, lon_deg, 1e-4 * u.dimensionless_unscaled)),
        r_ref,
        rtol=1e-12,
        atol=1e-12,
    )
    rr_mixed = itu837.rainfall_rate(lat_deg, lon_deg, [0.01 * u.pct, 1e-3 * u.dimensionless_unscaled])
    np.testing.assert_allclose(
        to_float_array(rr_mixed),
        to_float_array(itu837.rainfall_rate(lat_deg, lon_deg, [0.01, 0.1])),
        rtol=1e-12,
    )
    u_ref = float(to_float_array(itu837.unavailability_from_rainfall_rate(lat_deg, lon_deg, 10.0)))
    for R_q in (10.0 * u.mm / u.hr, 0.01 * u.m / u.hr, (10.0 / 60.0) * u.mm / u.min, (10.0 / 3600.0) * u.mm / u.s):
        np.testing.assert_allclose(
            to_float_array(itu837.unavailability_from_rainfall_rate(lat_deg, lon_deg, R_q)),
            u_ref,
            rtol=1e-12,
            atol=1e-12,
        )
    with pytest.raises(u.UnitConversionError):
        itu837.rainfall_rate(lat_deg * u.m, lon_deg, 0.01)
    with pytest.raises(u.UnitConversionError):
        itu837.rainfall_rate(lat_deg, lon_deg, 0.01 * u.m)
    with pytest.raises(u.UnitConversionError):
        itu837.unavailability_from_rainfall_rate(lat_deg, lon_deg, 10.0 * u.m)
    with pytest.raises(ValueError, match="Invalid mode"):
        itu837.rainfall_rate(lat_deg, lon_deg, 0.01, mode="invalid")  # type: ignore[arg-type]

    # 9. Special numeric inputs
    for bad_p in (0.0, -0.1, -np.inf, np.nan):
        assert np.isnan(to_float_array(itu837.rainfall_rate(40.0, -70.0, bad_p)))
    assert np.isnan(to_float_array(itu837.unavailability_from_rainfall_rate(40.0, -70.0, np.nan)))
    assert float(to_float_array(itu837.unavailability_from_rainfall_rate(40.0, -70.0, np.inf))) == 0.0
    assert np.isnan(to_float_array(itu837.rainfall_probability(np.nan, 0.0)))
    assert np.isnan(to_float_array(itu837.rainfall_probability(40.0, np.nan)))
    assert np.isnan(to_float_array(itu837.rainfall_probability(np.inf, 0.0)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for p_tiny in (1e-10, 1e-100, 1e-300):
            r = float(to_float_array(itu837.rainfall_rate(40.0, -70.0, p_tiny, mode="exact")))
            assert np.isfinite(r) and r > 0.0


# ---------------------------------------------------------------------------
# 1. Version 8 (default — stays warm across all v8 tests below)
# ---------------------------------------------------------------------------


def test_v8_annual_invariants() -> None:
    _check_annual_invariants(8, zero_rain_coord=(-89.125, -173.125), rt_rtol=1e-5)


def test_v8_random_global_monthly_functions() -> None:
    rng = make_rng(20261400)
    lats = rng.uniform(-90.0, 90.0, size=200)
    lons = rng.uniform(-180.0, 180.0, size=200)
    ps = np.array([1e-5, 0.001, 0.01, 0.1, 1.0, 10.0, 70.0, 99.9])
    R = 10.0 ** rng.uniform(-4.0, 3.0, size=200)

    p0_months = []
    for m in range(1, 13):
        pm = itu837.monthly_rainfall_probability(lats, lons, m)
        assert pm.unit == u.pct
        pm_arr = assert_in_range(pm, 0.0, 70.0, atol=1e-12, label=f"v8 P0 m={m}")
        p0_months.append(pm_arr)

        rrm = itu837.monthly_rainfall_rate(lats, lons, ps, m)
        assert rrm.unit == u.mm / u.hr
        assert_all_finite(rrm, label=f"v8 monthly_rr m={m}")
        assert_non_negative(rrm, label=f"v8 monthly_rr m={m}")

        um = itu837.monthly_unavailability_from_rainfall_rate(lats, lons, R, m)
        assert um.unit == u.pct
        um_arr = assert_in_range(um, 0.0, 70.0, atol=1e-12, label=f"v8 monthly_unavail m={m}")
        assert np.all(um_arr <= pm_arr + 1e-12)

    p0_weighted = np.tensordot(DAYS_PER_MONTH, np.array(p0_months), axes=(0, 0)) / 365.25
    p0_annual = to_float_array(itu837.rainfall_probability(lats, lons))
    np.testing.assert_allclose(p0_weighted, p0_annual, rtol=1e-12, atol=1e-12)


def test_v8_monthly_monotonicity_and_roundtrip() -> None:
    ps = np.logspace(-5, np.log10(70.0), 60)
    rs = np.concatenate(([0.0], np.logspace(-4, 3, 200)))
    for lat, lon in [(0.0, 100.0), (40.0, -70.0), (60.0, -140.6)]:
        for m in (1, 4, 7, 9, 10):
            rates = itu837.monthly_rainfall_rate(lat, lon, ps, m)
            assert_monotone(ps, rates, direction="non_increasing", atol=1e-9, label=f"v8 monthly_rr({lat},{lon},m={m})")
            probs = itu837.monthly_unavailability_from_rainfall_rate(lat, lon, rs, m)
            assert_monotone(rs, probs, direction="non_increasing", atol=1e-12, label=f"v8 monthly_unavail({lat},{lon},m={m})")

    for lat, lon in [(0.0, 100.0), (40.0, -70.0), (51.5, -0.14), (25.0, 55.0)]:
        for m in (1, 4, 7, 10, 12):
            p0m = float(to_float_array(itu837.monthly_rainfall_probability(lat, lon, m)))
            for p_in in (1e-5, 1e-4, 0.001, 0.01, 0.1, 1.0, 5.0):
                if p_in >= p0m:
                    continue
                r = itu837.monthly_rainfall_rate(lat, lon, p_in, m)
                p_out = float(to_float_array(itu837.monthly_unavailability_from_rainfall_rate(lat, lon, r, m)))
                np.testing.assert_allclose(p_out, p_in, rtol=1e-12, atol=0.0)
                r_out = float(to_float_array(itu837.monthly_rainfall_rate(lat, lon, p_out, m)))
                np.testing.assert_allclose(r_out, float(to_float_array(r)), rtol=1e-11, atol=1e-12)


def test_v8_monthly_boundaries_shapes_units_and_validation() -> None:
    probe_lats = np.linspace(-90.0, 90.0, 181)
    for m in (1, 7):
        np.testing.assert_allclose(
            to_float_array(itu837.monthly_rainfall_probability(probe_lats, -180.0, m)),
            to_float_array(itu837.monthly_rainfall_probability(probe_lats, 180.0, m)),
            rtol=0.0,
            atol=1e-12,
        )
        np.testing.assert_allclose(
            to_float_array(itu837.monthly_rainfall_rate(probe_lats, -180.0, 0.01, m)),
            to_float_array(itu837.monthly_rainfall_rate(probe_lats, 180.0, 0.01, m)),
            rtol=0.0,
            atol=1e-12,
        )

    # t_m = 0 C crossing along lon=0 in Jan (lat 30..60)
    lats_t = np.linspace(30.0, 60.0, 301)
    assert_continuous(lats_t, itu837.monthly_rainfall_probability(lats_t, 0.0, 1), abs_tol=2.5, label="v8 Jan t=0C mp")
    assert_continuous(lats_t, itu837.monthly_rainfall_rate(lats_t, 0.0, 0.01, 1), abs_tol=3.0, label="v8 Jan t=0C mr")

    # 70% monthly probability cap crossing around (60.0, -140.0) in September
    lons_c = np.linspace(-145.0, -135.0, 201)
    mp_c = assert_in_range(itu837.monthly_rainfall_probability(60.0, lons_c, 9), 0.0, 70.0, atol=1e-12)
    assert np.any(mp_c == 70.0)
    assert_continuous(lons_c, mp_c, abs_tol=4.5, label="v8 Sep 70% cap mp")
    lon70 = float(lons_c[int(np.argmax(mp_c))])
    assert float(to_float_array(itu837.monthly_rainfall_rate(60.0, lon70, 70.0, 9))) == 0.0
    assert float(to_float_array(itu837.monthly_rainfall_rate(60.0, lon70, 69.999, 9))) < 0.01

    # Scalar vs array and empty arrays
    months = [1, 7, 12]
    mp_arr = itu837.monthly_rainfall_probability(40.0, -70.0, months)
    mrr_arr = itu837.monthly_rainfall_rate(40.0, -70.0, [0.01, 0.1, 1.0], months)
    mu_arr = itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, 10.0, months)
    assert mp_arr.shape == mrr_arr.shape == mu_arr.shape == (3,)
    for i, m in enumerate(months):
        assert_scalar_matches_array(itu837.monthly_rainfall_probability(40.0, -70.0, m), mp_arr, index=i)
        assert_scalar_matches_array(itu837.monthly_rainfall_rate(40.0, -70.0, [0.01, 0.1, 1.0][i], m), mrr_arr, index=i)
        assert_scalar_matches_array(itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, 10.0, m), mu_arr, index=i)

    assert itu837.monthly_rainfall_probability(40.0, -70.0, np.array([], dtype=int)).shape == (0,)
    assert itu837.monthly_rainfall_rate(40.0, -70.0, np.array([]), 1).shape == (0,)
    assert itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, np.array([]), 1).shape == (0,)

    # Astropy units
    r_ref = float(to_float_array(itu837.monthly_rainfall_rate(40.0, -70.0, 0.01, 1)))
    np.testing.assert_allclose(to_float_array(itu837.monthly_rainfall_rate(40.0, -70.0, 0.01 * u.pct, 1)), r_ref, rtol=1e-12)
    np.testing.assert_allclose(
        to_float_array(itu837.monthly_rainfall_rate(40.0, -70.0, 1e-4 * u.dimensionless_unscaled, 1)),
        r_ref,
        rtol=1e-12,
    )
    with pytest.raises(u.UnitConversionError):
        itu837.monthly_rainfall_rate(40.0, -70.0, 0.01 * u.m, 1)
    with pytest.raises(u.UnitConversionError):
        itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, 10.0 * u.m, 1)

    # Month validation
    p_int = float(to_float_array(itu837.monthly_rainfall_probability(40.0, -70.0, 3)))
    for m_ok in (np.int32(3), np.int64(3), np.uint8(3)):
        assert float(to_float_array(itu837.monthly_rainfall_probability(40.0, -70.0, m_ok))) == p_int
    for bad_m in (0, 13, -1):
        with pytest.raises(ValueError, match="Month index"):
            itu837.monthly_rainfall_probability(40.0, -70.0, bad_m)
    for bad_m in (1.0, True, False, "1"):
        with pytest.raises(TypeError, match="Month index"):
            itu837.monthly_rainfall_probability(40.0, -70.0, bad_m)  # type: ignore[arg-type]

    # Special inputs
    for bad_p in (0.0, -0.1, -np.inf, np.nan):
        assert np.isnan(to_float_array(itu837.monthly_rainfall_rate(40.0, -70.0, bad_p, 1)))
    assert np.isnan(to_float_array(itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, np.nan, 1)))
    assert float(to_float_array(itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, np.inf, 1))) == 0.0
    for p_tiny in (1e-10, 1e-100, 1e-308):
        r = float(to_float_array(itu837.monthly_rainfall_rate(40.0, -70.0, p_tiny, 1)))
        assert np.isfinite(r) and r > 0.0


# Confirmed real bugs on v8 (strict xfail, run while v8 is warm)


@pytest.mark.xfail(
    reason=(
        "Bug in _ITU837_7.rainfall_rate (itu837.py:190-191, inherited by v8): default mode='approx' "
        "switches on exact equality p == 0.01 to the precomputed R001 table, creating a non-monotone "
        "point spike across p=0.01 (at (59.3, -140.0): [37.155, 37.284, 37.152] mm/h)."
    ),
    strict=True,
)
def test_bug_v8_approx_mode_non_monotone_spike_at_p_001() -> None:
    ps = np.array([0.009999, 0.01, 0.010001])
    rates = itu837.rainfall_rate(59.3, -140.0, ps, mode="approx")
    assert_monotone(ps, rates, direction="non_increasing", atol=1e-6, label="v8 approx spike")


@pytest.mark.xfail(
    reason=(
        "Bug in _ITU837_7.rainfall_rate (itu837.py:200, inherited by v8): checks p <= 0 -> NaN "
        "but never checks p > 100 (or +inf), so unphysical p=150.0 silently returns 0.0 mm/h."
    ),
    strict=True,
)
def test_bug_v8_rainfall_rate_p_above_100_returns_zero_not_nan() -> None:
    assert np.isnan(to_float_array(itu837.rainfall_rate(40.0, -70.0, 150.0)))


@pytest.mark.xfail(
    reason=(
        "Bug in _ITU837_8.monthly_rainfall_rate (itu837.py:307): checks p <= 0 -> NaN "
        "but never checks p > 100 (or +inf), so unphysical p=150.0 silently returns 0.0 mm/h."
    ),
    strict=True,
)
def test_bug_v8_monthly_rainfall_rate_p_above_100_returns_zero_not_nan() -> None:
    assert np.isnan(to_float_array(itu837.monthly_rainfall_rate(40.0, -70.0, 150.0, 1)))


@pytest.mark.xfail(
    reason=(
        "Bug in _ITU837_7.unavailability_from_rainfall_rate (itu837.py:237, inherited by v8): "
        "negative rainfall rates (R < 0, -inf) are mapped to P0anual instead of returning NaN."
    ),
    strict=True,
)
def test_bug_v8_unavailability_negative_R_returns_P0_not_nan() -> None:
    assert np.isnan(to_float_array(itu837.unavailability_from_rainfall_rate(40.0, -70.0, -1.0)))


@pytest.mark.xfail(
    reason=(
        "Bug in _ITU837_8.monthly_unavailability_from_rainfall_rate (itu837.py:329): negative "
        "rainfall rates (R < 0, -inf) are mapped to P0_m instead of returning NaN."
    ),
    strict=True,
)
def test_bug_v8_monthly_unavailability_negative_R_returns_P0_not_nan() -> None:
    assert np.isnan(to_float_array(itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, -1.0, 1)))


# Snapshot v8 outputs while warm for exact v7 parity check in test_v7_annual_invariants_and_parity
def test_v7_annual_invariants_and_parity() -> None:
    lats = np.array([c[0] for c in SAMPLE_COORDS])
    lons = np.array([c[1] for c in SAMPLE_COORDS])
    ps = np.array([1e-4, 0.001, 0.01, 0.1, 1.0, 5.0])
    R = np.array([0.0, 0.5, 5.0, 20.0, 50.0, 100.0, 150.0])

    # Capture v8 reference while v8 is still warm
    p0_8 = to_float_array(itu837.rainfall_probability(lats, lons))
    r_app_8 = to_float_array(itu837.rainfall_rate(lats, lons, ps, mode="approx"))
    r_ex_8 = to_float_array(itu837.rainfall_rate(lats, lons, ps, mode="exact"))
    u_8 = to_float_array(itu837.unavailability_from_rainfall_rate(lats, lons, R))

    # Switch to v7 once and run full annual invariants + parity + monthly NotImplementedError
    _check_annual_invariants(7, zero_rain_coord=(-89.125, -173.125), rt_rtol=1e-5)

    np.testing.assert_array_equal(to_float_array(itu837.rainfall_probability(lats, lons)), p0_8)
    np.testing.assert_array_equal(to_float_array(itu837.rainfall_rate(lats, lons, ps, mode="approx")), r_app_8)
    np.testing.assert_array_equal(to_float_array(itu837.rainfall_rate(lats, lons, ps, mode="exact")), r_ex_8)
    np.testing.assert_array_equal(to_float_array(itu837.unavailability_from_rainfall_rate(lats, lons, R)), u_8)

    # Confirm v7 exhibits the exact same bug values as v8 for p=150.0, R=-1.0, and approx p=0.01
    assert float(to_float_array(itu837.rainfall_rate(40.0, -70.0, 150.0))) == 0.0
    p0_v7 = float(to_float_array(itu837.rainfall_probability(40.0, -70.0)))
    assert float(to_float_array(itu837.unavailability_from_rainfall_rate(40.0, -70.0, -1.0))) == p0_v7

    with pytest.raises(NotImplementedError):
        itu837.monthly_rainfall_probability(40.0, -70.0, 1)
    with pytest.raises(NotImplementedError):
        itu837.monthly_rainfall_rate(40.0, -70.0, 0.01, 1)
    with pytest.raises(NotImplementedError):
        itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, 10.0, 1)


# ---------------------------------------------------------------------------
# 2. Versions 5 and 6 (fast ~37ms loads)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", V56_VERSIONS)
def test_v56_annual_invariants(version: int) -> None:
    _check_annual_invariants(version, zero_rain_coord=(-90.0, 0.0), rt_rtol=1e-11)

    # Quadratic formula near p -> P0 must stay non-negative and accurate
    p0 = float(to_float_array(itu837.rainfall_probability(40.0, -70.0)))
    for eps in (1e-2, 1e-6, 1e-10, 1e-12, 1e-14, 1e-15, 1e-16):
        p = p0 * (1.0 - eps)
        r = float(to_float_array(itu837.rainfall_rate(40.0, -70.0, p)))
        assert np.isfinite(r) and r >= 0.0
        p_rt = float(to_float_array(itu837.unavailability_from_rainfall_rate(40.0, -70.0, r)))
        np.testing.assert_allclose(p_rt, p, rtol=1e-12, atol=0.0)

    with pytest.raises(NotImplementedError):
        itu837.monthly_rainfall_probability(40.0, -70.0, 1)
    with pytest.raises(NotImplementedError):
        itu837.monthly_rainfall_rate(40.0, -70.0, 0.01, 1)
    with pytest.raises(NotImplementedError):
        itu837.monthly_unavailability_from_rainfall_rate(40.0, -70.0, 10.0, 1)


def test_v5_matches_v6_annex1_exact() -> None:
    lats = np.array([c[0] for c in SAMPLE_COORDS])
    lons = np.array([c[1] for c in SAMPLE_COORDS])
    ps = np.array([1e-4, 0.001, 0.01, 0.1, 1.0, 5.0])
    R = np.array([0.0, 0.5, 5.0, 20.0, 50.0, 100.0, 150.0])

    itu837.change_version(6)
    p0_6 = to_float_array(itu837.rainfall_probability(lats, lons))
    r_6 = to_float_array(itu837.rainfall_rate(lats, lons, ps))
    u_6 = to_float_array(itu837.unavailability_from_rainfall_rate(lats, lons, R))

    itu837.change_version(5)
    np.testing.assert_array_equal(to_float_array(itu837.rainfall_probability(lats, lons)), p0_6)
    np.testing.assert_array_equal(to_float_array(itu837.rainfall_rate(lats, lons, ps)), r_6)
    np.testing.assert_array_equal(to_float_array(itu837.unavailability_from_rainfall_rate(lats, lons, R)), u_6)


@pytest.mark.parametrize("version", V56_VERSIONS)
@pytest.mark.xfail(
    reason=(
        "Bug in _ITU837_6.unavailability_from_rainfall_rate (itu837.py:458-460): "
        "only guards np.isposinf(R_pos); for large finite R where 1 + c*R overflows float64 "
        "(e.g. R=1.5e308 at (-76.5, 30.375) where c=1.632), inf/inf evaluates to NaN instead of 0.0."
    ),
    strict=True,
)
def test_bug_v56_unavailability_large_finite_R_overflows_to_nan(version: int) -> None:
    itu837.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = float(to_float_array(itu837.unavailability_from_rainfall_rate(-76.5, 30.375, 1.5e308)))
    assert val == 0.0


@pytest.mark.parametrize("version", V56_VERSIONS)
@pytest.mark.xfail(
    reason=(
        "Bug in _ITU837_6.rainfall_rate (itu837.py:433): checks p <= 0 -> NaN "
        "but never checks p > 100 (or +inf), so unphysical p=150.0 silently returns 0.0 mm/h."
    ),
    strict=True,
)
def test_bug_v56_rainfall_rate_p_above_100_returns_zero_not_nan(version: int) -> None:
    itu837.change_version(version)
    assert np.isnan(to_float_array(itu837.rainfall_rate(40.0, -70.0, 150.0)))


@pytest.mark.parametrize("version", V56_VERSIONS)
@pytest.mark.xfail(
    reason=(
        "Bug in _ITU837_6.unavailability_from_rainfall_rate (itu837.py:454): negative rainfall rates "
        "(R < 0, -inf) are clamped to 0 via np.maximum(R_b, 0.0) and return P0 instead of NaN."
    ),
    strict=True,
)
def test_bug_v56_unavailability_negative_R_returns_P0_not_nan(version: int) -> None:
    itu837.change_version(version)
    assert np.isnan(to_float_array(itu837.unavailability_from_rainfall_rate(40.0, -70.0, -1.0)))


# ---------------------------------------------------------------------------
# 3. Cross-version v7 bug confirmations & itu1510 dependency (run last)
# ---------------------------------------------------------------------------


@pytest.mark.xfail(
    reason=(
        "Confirmed bugs in _ITU837_7 (itu837.py:190-191,200,237): "
        "(1) default mode='approx' non-monotone spike at p=0.01; "
        "(2) p=150.0 returns 0.0 instead of NaN; "
        "(3) R=-1.0 returns P0 instead of NaN."
    ),
    strict=True,
)
def test_bug_v7_confirmed_bugs() -> None:
    itu837.change_version(7)
    ps = np.array([0.009999, 0.01, 0.010001])
    rates = itu837.rainfall_rate(59.3, -140.0, ps, mode="approx")
    assert_monotone(ps, rates, direction="non_increasing", atol=1e-6, label="v7 approx spike")
    assert np.isnan(to_float_array(itu837.rainfall_rate(40.0, -70.0, 150.0)))
    assert np.isnan(to_float_array(itu837.unavailability_from_rainfall_rate(40.0, -70.0, -1.0)))


def test_v78_requires_itu1510_v1() -> None:
    itu1510.change_version(0)
    with pytest.raises(NotImplementedError):
        itu837.rainfall_probability(40.0, -70.0)
    itu837.change_version(7)
    with pytest.raises(NotImplementedError):
        itu837.rainfall_probability(40.0, -70.0)
