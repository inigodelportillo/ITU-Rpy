"""Fuzz and invariant tests for ITU-R P.530 (all versions 5..19).

Covers all 12 public functions belonging to ``itur.models.itu530``:
``fresnel_ellipse_radius``, ``diffraction_loss``, ``geoclimatic_factor``,
``refractivity_increase_75m``, ``multipath_loss_for_A``, ``multipath_loss``,
``multipath_enhancement``, ``rain_attenuation``, ``inverse_rain_attenuation``,
``rain_event_count``, ``XPD_outage_clear_air``, and
``XPD_outage_precipitation``.

Confirmed real bugs/inconsistencies are marked with
``@pytest.mark.xfail(..., strict=True)`` so CI stays green while strictly
tracking each defect.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu453, itu530, itu837, itu838
from test.fuzz.fuzz_utils import (
    assert_all_finite,
    assert_boundary_jump_free,
    assert_in_range,
    assert_monotone,
    assert_non_negative,
    assert_scalar_matches_array,
    make_rng,
    to_float_array,
)

ALL_VERSIONS = list(range(5, 20))
GEOCLIMATIC_VERSIONS = list(range(9, 20))
DN75_VERSIONS = [18, 19]
RAIN_EVENT_VERSIONS = list(range(14, 20))
XPD_CLEAR_AIR_VERSIONS = list(range(9, 20))
XPD_PRECIP_VERSIONS = list(range(7, 20))
P001_EXACT_VERSIONS = [5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 18, 19]
P001_OMITTED_VERSIONS = [16, 17]


def _pin_deps() -> None:
    """Pin cross-model dependencies for deterministic test execution."""
    itu453.change_version(14)
    itu837.change_version(8)
    itu838.change_version(3)


# ---------------------------------------------------------------------------
# Version availability / NotImplementedError contracts & bundled data grids
# ---------------------------------------------------------------------------


def test_data_grids_integrity():
    """Bundled P.530 terrain/geoclimatic grids must be finite and pole-consistent."""
    gtopo = np.load("itur/data/530/v16_gtopo_30.npz")["arr_0"]
    assert_non_negative(assert_all_finite(gtopo, label="v16_gtopo_30"), label="v16_gtopo_30")
    assert np.allclose(gtopo[:, 0], gtopo[:, -1], atol=0.0)

    logk = itu530._load_lzma_d2_grid("530/v18_logk.npz")
    assert_all_finite(logk, label="v18_logk")
    assert np.ptp(logk[0, :]) < 1e-12
    assert np.ptp(logk[-1, :]) < 1e-12

    dn75 = itu530._load_lzma_d2_grid("530/v18_dn75.npz")
    assert_non_negative(assert_all_finite(dn75, label="v18_dn75"), label="v18_dn75")
    assert np.ptp(dn75[0, :]) < 1e-12
    assert np.ptp(dn75[-1, :]) < 1e-12


@pytest.mark.parametrize("version", [5, 6, 7, 8])
def test_legacy_pl_blocked_methods_raise(version):
    """P.530-5..8 raise NotImplementedError for discontinued P.453 p_L methods."""
    itu530.change_version(version)
    with pytest.raises(NotImplementedError):
        itu530.geoclimatic_factor(40.0, 0.0)
    with pytest.raises(NotImplementedError):
        itu530.multipath_loss_for_A(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, 20.0)
    with pytest.raises(NotImplementedError):
        itu530.multipath_loss(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, 20.0)
    with pytest.raises(NotImplementedError):
        itu530.multipath_enhancement(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, 10.0)
    with pytest.raises(NotImplementedError):
        itu530.XPD_outage_clear_air(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, 30.0, 20.0)


@pytest.mark.parametrize("version", [5, 6])
def test_v5_v6_xpd_precip_raises(version):
    """Precipitation XPD outage is only defined in P.530-7 and later."""
    itu530.change_version(version)
    with pytest.raises(NotImplementedError):
        itu530.XPD_outage_precipitation(40.0, 0.0, 20.0, 15.0, 0.0, 20.0, R001=40.0)


@pytest.mark.parametrize("version", list(range(5, 14)))
def test_pre_v14_rain_event_count_raises(version):
    """Rain fade event count N_10s is only defined in P.530-14 and later."""
    itu530.change_version(version)
    with pytest.raises(NotImplementedError):
        itu530.rain_event_count(40.0, 0.0, 20.0, 15.0, 0.0, 5.0, R001=40.0)


@pytest.mark.parametrize("version", list(range(5, 18)))
def test_pre_v18_dn75_raises(version):
    """dN75 is only defined in P.530-18 and later."""
    itu530.change_version(version)
    with pytest.raises(NotImplementedError):
        itu530.refractivity_increase_75m(40.0, 0.0)


# ---------------------------------------------------------------------------
# Fresnel ellipse radius & diffraction loss
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [5, 12, 17, 18, 19])
def test_fresnel_and_diffraction_fuzz_and_monotonicity(version):
    """Fresnel radius and diffraction loss obey finiteness and monotonicity."""
    itu530.change_version(version)
    rng = make_rng(53001 + version)
    d1 = rng.uniform(0.1, 100.0, 300)
    d2 = rng.uniform(0.1, 100.0, 300)
    f = rng.uniform(0.5, 100.0, 300)
    h = rng.uniform(-100.0, 100.0, 300)

    F1 = itu530.fresnel_ellipse_radius(d1, d2, f)
    assert F1.unit == u.m
    vals = assert_all_finite(F1, label=f"v{version} F1")
    assert np.all(vals > 0.0)

    Ad = itu530.diffraction_loss(d1, d2, h, f)
    assert Ad.unit == u.dB
    assert_all_finite(Ad, label=f"v{version} Ad")

    fs = np.linspace(0.5, 100.0, 100)
    assert_monotone(fs, itu530.fresnel_ellipse_radius(np.full_like(fs, 5.0), 5.0, fs), direction="non_increasing")
    hs = np.linspace(-50.0, 50.0, 101)
    assert_monotone(hs, itu530.diffraction_loss(np.full_like(hs, 5.0), 5.0, hs, 10.0), direction="non_increasing")
    assert float(itu530.diffraction_loss(5.0, 5.0, 0.0, 10.0).value) == pytest.approx(10.0)


def test_fresnel_and_diffraction_zero_edge_cases():
    """Zero distance yields F1=0 and NaN/Inf diffraction loss; zero freq raises."""
    itu530.change_version(19)
    assert float(itu530.fresnel_ellipse_radius(0.0, 5.0, 10.0).value) == 0.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        assert np.isnan(float(itu530.diffraction_loss(0.0, 5.0, 0.0, 10.0).value))
        assert np.isinf(float(itu530.diffraction_loss(0.0, 5.0, -10.0, 10.0).value))
    with pytest.raises(ZeroDivisionError):
        itu530.fresnel_ellipse_radius(5.0, 5.0, 0.0)


# ---------------------------------------------------------------------------
# Geoclimatic factor & dN75 (global fuzz, poles, wrap-around)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", GEOCLIMATIC_VERSIONS)
def test_geoclimatic_factor_fuzz_and_wrap(version):
    """K is finite, strictly positive, pole-constant, and wrap-consistent."""
    _pin_deps()
    itu530.change_version(version)
    rng = make_rng(53010 + version)
    lat = rng.uniform(-90.0, 90.0, 400)
    lon = rng.uniform(-360.0, 360.0, 400)
    K = itu530.geoclimatic_factor(lat, lon)
    assert K.unit == u.dimensionless_unscaled
    vals = assert_all_finite(K, label=f"v{version} K")
    assert np.all(vals > 0.0)

    lats = np.linspace(-89.0, 89.0, 89)
    assert np.allclose(
        to_float_array(itu530.geoclimatic_factor(lats, 0.0)),
        to_float_array(itu530.geoclimatic_factor(lats, 360.0)),
        rtol=1e-12,
        atol=0.0,
    )
    assert np.allclose(
        to_float_array(itu530.geoclimatic_factor(lats, -180.0)),
        to_float_array(itu530.geoclimatic_factor(lats, 180.0)),
        rtol=1e-12,
        atol=0.0,
    )
    # Near ±180° seam: note v18_logk.npz itself has up to ~0.78% rounding mismatch at lat=-83.5°.
    k_m = to_float_array(itu530.geoclimatic_factor(lats, -179.9999))
    k_p = to_float_array(itu530.geoclimatic_factor(lats, 179.9999))
    assert np.allclose(k_m, k_p, rtol=0.01, atol=0.0)

    lons_pole = np.linspace(-180.0, 170.0, 36)
    assert np.ptp(to_float_array(itu530.geoclimatic_factor(np.full_like(lons_pole, 90.0), lons_pole))) < 1e-12
    assert np.ptp(to_float_array(itu530.geoclimatic_factor(np.full_like(lons_pole, -90.0), lons_pole))) < 1e-12


@pytest.mark.parametrize("version", DN75_VERSIONS)
def test_dn75_fuzz_and_wrap(version):
    """dN75 is finite, non-negative, pole-constant, and wrap-consistent."""
    itu530.change_version(version)
    rng = make_rng(53020 + version)
    lat = rng.uniform(-90.0, 90.0, 400)
    lon = rng.uniform(-360.0, 360.0, 400)
    dn = itu530.refractivity_increase_75m(lat, lon)
    assert dn.unit == u.dimensionless_unscaled
    assert_non_negative(assert_all_finite(dn, label=f"v{version} dN75"), label=f"v{version} dN75")

    lats = np.linspace(-89.0, 89.0, 89)
    assert np.allclose(
        to_float_array(itu530.refractivity_increase_75m(lats, 0.0)),
        to_float_array(itu530.refractivity_increase_75m(lats, 360.0)),
        atol=1e-12,
    )
    assert np.allclose(
        to_float_array(itu530.refractivity_increase_75m(lats, -179.9999)),
        to_float_array(itu530.refractivity_increase_75m(lats, 179.9999)),
        atol=1e-2,
    )


# ---------------------------------------------------------------------------
# Multipath fading and enhancement
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", GEOCLIMATIC_VERSIONS)
def test_multipath_valid_domain_fuzz(version):
    """Multipath loss/enhancement are finite and in range over valid P.530 NOTE 2 domain."""
    _pin_deps()
    itu530.change_version(version)
    rng = make_rng(53030 + version)
    n = 300
    lat = rng.uniform(-85.0, 85.0, n)
    lon = rng.uniform(-180.0, 180.0, n)
    d = rng.uniform(7.5, 150.0, n)
    f = rng.uniform(0.5, 37.0, n)
    h_t = rng.uniform(0.0, 300.0, n)
    # Guarantee positive mean terrain clearance h_c >= 26 m (P.530-19 NOTE 2).
    h_base = h_t + d**2 / 102.0 + rng.uniform(26.0, 500.0, n)
    h_e = h_base
    h_r = h_base + rng.uniform(-10.0, 10.0, n)
    A = rng.uniform(0.0, 60.0, n)
    E = rng.uniform(0.0, 30.0, n)

    p_a = itu530.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A, h_t=h_t)
    assert p_a.unit == u.percent
    assert_non_negative(assert_all_finite(p_a, label=f"v{version} p_a"), label=f"v{version} p_a")

    p_m = itu530.multipath_loss(lat, lon, h_e, h_r, d, f, A, h_t=h_t)
    assert p_m.unit == u.percent
    assert_in_range(p_m, 0.0, 100.0, label=f"v{version} p_m")

    p_e = itu530.multipath_enhancement(lat, lon, h_e, h_r, d, f, E, h_t=h_t)
    assert p_e.unit == u.percent
    assert_in_range(p_e, 0.0, 100.0, label=f"v{version} p_e")


@pytest.mark.parametrize("version", [9, 12, 13, 17, 18, 19])
def test_multipath_monotonicity_and_boundaries(version):
    """Verify monotonicity (for p0 < 2000) and continuity at A=At, E=10 dB, and d=0."""
    _pin_deps()
    itu530.change_version(version)

    # d = 0 degenerate case
    assert float(itu530.multipath_loss_for_A(40.0, 0.0, 50.0, 50.0, 0.0, 6.0, 10.0).value) == 0.0
    assert float(itu530.multipath_loss(40.0, 0.0, 50.0, 50.0, 0.0, 6.0, 10.0).value) == 0.0
    assert float(itu530.multipath_enhancement(40.0, 0.0, 50.0, 50.0, 0.0, 6.0, 5.0).value) == 100.0

    # Normal link (p0 < 2000)
    p0 = float(itu530.multipath_loss_for_A(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, 0.0).value)
    assert 0.0 < p0 < 2000.0
    At = 25.0 + 1.2 * np.log10(p0)

    As = np.linspace(0.0, 60.0, 121)
    assert_monotone(
        As,
        itu530.multipath_loss(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, As),
        direction="non_increasing",
        label=f"v{version} multipath_loss(A)",
    )
    assert_boundary_jump_free(
        lambda A: itu530.multipath_loss(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, A),
        At,
        eps=1e-5,
        abs_tol=1e-3,
        rel_tol=1e-3,
        label=f"v{version} multipath_loss A=At",
    )

    Es = np.linspace(0.0, 30.0, 121)
    assert_monotone(
        Es,
        itu530.multipath_enhancement(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, Es),
        direction="non_decreasing",
        label=f"v{version} multipath_enhancement(E)",
    )
    assert_boundary_jump_free(
        lambda E: itu530.multipath_enhancement(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, E),
        10.0,
        eps=1e-5,
        abs_tol=1e-2,
        rel_tol=1e-3,
        label=f"v{version} multipath_enhancement E=10",
    )

    # Very small p0 where At < 0 must stay finite and non-negative.
    p_tiny = itu530.multipath_loss(75.0, 0.0, 80000.0, 80000.0, 0.01, 0.5, 0.0)
    assert_in_range(p_tiny, 0.0, 100.0, label=f"v{version} tiny p0")


@pytest.mark.parametrize("version", [18, 19])
@pytest.mark.xfail(
    reason="v18/v19 multipath_loss_for_A overflows to +inf when h_c < 0 and dN75 is high (itu530.py:201-207)",
    strict=True,
)
def test_v18_v19_multipath_loss_for_A_overflow_bug(version):
    """multipath_loss_for_A should remain finite instead of overflowing to +inf."""
    itu530.change_version(version)
    val = itu530.multipath_loss_for_A(20.99, 51.86, 114.9, 371.5, 140.0, 33.5, 31.4, h_t=305.1)
    assert_all_finite(val, label=f"v{version} multipath_loss_for_A overflow")


@pytest.mark.parametrize("version", [18, 19])
@pytest.mark.xfail(
    reason="v18/v19 multipath_loss returns NaN instead of 100% when p0 overflows to +inf (itu530.py:212-233)",
    strict=True,
)
def test_v18_v19_multipath_loss_nan_on_p0_overflow_bug(version):
    """multipath_loss explicitly clips to [0, 100]% and must not return NaN on p0=inf."""
    itu530.change_version(version)
    val = itu530.multipath_loss(20.99, 51.86, 114.9, 371.5, 140.0, 33.5, 31.4, h_t=305.1)
    assert_in_range(val, 0.0, 100.0, label=f"v{version} multipath_loss NaN")


@pytest.mark.parametrize("version", [18, 19])
@pytest.mark.xfail(
    reason=(
        "v18/v19 multipath_enhancement has a 41.79% cliff at E=10 dB even inside P.530-19 NOTE 2 "
        "when A001 >= 89.4 dB causes frac clipping (itu530.py:244-259)"
    ),
    strict=True,
)
def test_v18_v19_multipath_enhancement_e10_cliff_bug(version):
    """multipath_enhancement should be continuous across E = 10 dB inside NOTE 2 domain."""
    itu530.change_version(version)
    # lat=25.5, lon=54.0 has dN75=52.583 N-units (<= 54), d=30 km, f=37 GHz, h_c=26 m.
    h = 26.0 + 30.0**2 / 102.0
    assert_boundary_jump_free(
        lambda E: itu530.multipath_enhancement(25.5, 54.0, h, h, 30.0, 37.0, E, h_t=0.0),
        10.0,
        eps=1e-3,
        abs_tol=1.0,
        rel_tol=0.05,
        label=f"v{version} multipath_enhancement E=10 cliff",
    )


# ---------------------------------------------------------------------------
# Rain attenuation, inverse rain attenuation, and rain event count
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_rain_functions_fuzz_and_round_trip(version):
    """Rain attenuation, its inverse, and event count are finite, bounded, and consistent."""
    _pin_deps()
    itu530.change_version(version)
    rng = make_rng(53040 + version)
    n = 300
    lat = rng.uniform(-90.0, 90.0, n)
    lon = rng.uniform(-180.0, 180.0, n)
    d = rng.uniform(0.1, 60.0, n)
    f = rng.uniform(1.0, 100.0, n)
    el = rng.uniform(0.0, 60.0, n)
    p = 10.0 ** rng.uniform(-3.0, 0.0, n)  # valid range [0.001%, 1%]
    tau = rng.uniform(0.0, 90.0, n)
    R001 = rng.uniform(0.0, 150.0, n)
    Ap = rng.uniform(0.0, 100.0, n)

    ra = itu530.rain_attenuation(lat, lon, d, f, el, p, tau=tau, R001=R001)
    assert ra.unit == u.dB
    assert_non_negative(assert_all_finite(ra, label=f"v{version} ra"), label=f"v{version} ra")

    ira = itu530.inverse_rain_attenuation(lat, lon, d, f, el, Ap, tau=tau, R001=R001)
    assert ira.unit == u.percent
    assert_in_range(ira, 0.0, 100.0, label=f"v{version} ira")

    if version in RAIN_EVENT_VERSIONS:
        rec = itu530.rain_event_count(lat, lon, d, f, el, Ap, tau=tau, R001=R001)
        assert rec.unit == u.dimensionless_unscaled
        vals = assert_all_finite(rec, label=f"v{version} rec")
        assert np.all(vals >= 1.0)

    # Round-trip on valid domain [0.001%, 1%]
    ps = np.array([0.001, 0.005, 0.01, 0.05, 0.1, 0.5, 1.0])
    a_ps = itu530.rain_attenuation(np.full_like(ps, 10.0), 0.0, 20.0, 25.0, 0.0, ps, R001=40.0)
    p_back = to_float_array(itu530.inverse_rain_attenuation(np.full_like(ps, 10.0), 0.0, 20.0, 25.0, 0.0, a_ps, R001=40.0))
    assert np.allclose(p_back, ps, rtol=1e-10, atol=0.0)

    # Monotonicity in p on [0.001%, 1%]
    p_grid = np.logspace(-3.0, 0.0, 100)
    assert_monotone(
        p_grid,
        itu530.rain_attenuation(np.full_like(p_grid, 10.0), 0.0, 20.0, 40.0, 0.0, p_grid, R001=40.0),
        direction="non_increasing",
        label=f"v{version} ra(p)",
    )

    # Degenerate boundaries
    assert float(itu530.rain_attenuation(40.0, 0.0, 0.0, 15.0, 0.0, 0.01, R001=40.0).value) == 0.0
    assert float(itu530.rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 0.01, R001=0.0).value) == 0.0
    assert float(itu530.inverse_rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 0.0, R001=40.0).value) == 100.0
    assert float(itu530.inverse_rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 5.0, R001=0.0).value) == 0.0
    assert float(itu530.inverse_rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 1e6, R001=40.0).value) == 0.0


@pytest.mark.parametrize("version", [5, 13, 17, 18, 19])
def test_rain_attenuation_default_r001_and_wrap(version):
    """Default R001=None (using itu837 v8) is finite, non-negative, and wrap-consistent."""
    _pin_deps()
    itu530.change_version(version)
    lats = np.linspace(-89.0, 89.0, 60)
    ra_0 = to_float_array(itu530.rain_attenuation(lats, 0.0, 10.0, 20.0, 0.0, 0.01))
    ra_360 = to_float_array(itu530.rain_attenuation(lats, 360.0, 10.0, 20.0, 0.0, 0.01))
    assert_non_negative(assert_all_finite(ra_0, label=f"v{version} ra(R001=None)"), label=f"v{version} ra(R001=None)")
    assert np.allclose(ra_0, ra_360, rtol=1e-12, atol=0.0)


def test_rain_attenuation_branch_boundaries():
    """Check piecewise branch boundaries in v8..13, v14..19, and v19."""
    _pin_deps()
    # v19: f=6, d=30, R001=3 clamps and f=10 C0 transition are continuous; A(d) is monotone.
    itu530.change_version(19)
    assert_boundary_jump_free(
        lambda f: itu530.rain_attenuation(40.0, 0.0, 20.0, f, 0.0, 0.01, R001=40.0),
        6.0,
        eps=1e-4,
        label="v19 f=6",
    )
    assert_boundary_jump_free(
        lambda d: itu530.rain_attenuation(40.0, 0.0, d, 15.0, 0.0, 0.01, R001=40.0),
        30.0,
        eps=1e-4,
        label="v19 d=30",
    )
    assert_boundary_jump_free(
        lambda R: itu530.rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 0.01, R001=R),
        3.0,
        eps=1e-4,
        label="v19 R001=3",
    )
    assert_boundary_jump_free(
        lambda f: itu530.rain_attenuation(40.0, 0.0, 20.0, f, 0.0, 0.1, R001=40.0),
        10.0,
        eps=1e-4,
        label="v19 f=10",
    )
    ds = np.linspace(0.1, 60.0, 200)
    assert_monotone(
        ds,
        itu530.rain_attenuation(40.0, 0.0, ds, 6.0, 0.0, 0.01, R001=3.0),
        direction="non_decreasing",
        label="v19 A(d) f=6 R=3",
    )

    # v13: R001=100 clamp is continuous; |lat|=30 has the documented P.530-8..13 step (~4.74%).
    itu530.change_version(13)
    assert_boundary_jump_free(
        lambda R: itu530.rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 0.1, R001=R),
        100.0,
        eps=1e-4,
        label="v13 R001=100",
    )
    a_lo = float(itu530.rain_attenuation(29.999, 0.0, 20.0, 15.0, 0.0, 0.1, R001=40.0).value)
    a_hi = float(itu530.rain_attenuation(30.001, 0.0, 20.0, 15.0, 0.0, 0.1, R001=40.0).value)
    assert abs(a_hi - a_lo) / a_hi < 0.06


@pytest.mark.parametrize("version", P001_EXACT_VERSIONS)
def test_rain_attenuation_p001_exact_a001(version):
    """v5..15, v18, v19 return A001 at p=0.01% and 0.01% at inverse(A001)."""
    itu530.change_version(version)
    a001 = (
        float(itu530._ITU530_19._rain_attenuation_001(10.0, 0.0, 20.0, 40.0, 0.0, R001=50.0))
        if version == 19
        else (
            float(itu530._ITU530_13._rain_attenuation_001(10.0, 0.0, 20.0, 40.0, 0.0, R001=50.0))
            if version <= 13
            else float(itu530._ITU530_17_._rain_attenuation_001(10.0, 0.0, 20.0, 40.0, 0.0, R001=50.0))
        )
    )
    ap = float(itu530.rain_attenuation(10.0, 0.0, 20.0, 40.0, 0.0, 0.01, R001=50.0).value)
    assert np.isclose(ap, a001, rtol=1e-12, atol=0.0)
    assert np.isclose(
        float(itu530.inverse_rain_attenuation(10.0, 0.0, 20.0, 40.0, 0.0, a001, R001=50.0).value),
        0.01,
        rtol=1e-12,
        atol=0.0,
    )


@pytest.mark.parametrize("version", P001_OMITTED_VERSIONS)
@pytest.mark.xfail(
    reason=(
        "v16/v17 omit the p==0.01% A001 branch present in v5..15 and v18..19 "
        "(itu530.py:534-535, 562), yielding ~0.19% error vs A001"
    ),
    strict=True,
)
def test_v16_v17_rain_attenuation_p001_inconsistency_bug(version):
    """v16/v17 should match v5..15/v18/v19 by returning A001 directly at p=0.01%."""
    itu530.change_version(version)
    a001 = float(itu530._ITU530_17_._rain_attenuation_001(10.0, 0.0, 20.0, 40.0, 0.0, R001=50.0))
    ap = float(itu530.rain_attenuation(10.0, 0.0, 20.0, 40.0, 0.0, 0.01, R001=50.0).value)
    assert np.isclose(ap, a001, rtol=1e-12, atol=0.0)


@pytest.mark.parametrize("version", [5, 13, 14, 17, 18, 19])
@pytest.mark.xfail(
    reason="rain_attenuation(p=0.0) silently returns 0.0 dB via 0**(+inf) (itu530.py:281,534,734,796)",
    strict=True,
)
def test_rain_attenuation_p_zero_returns_zero_bug(version):
    """At p=0%, rain attenuation must not silently drop to 0 dB below A(1%)."""
    itu530.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a0 = float(itu530.rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 0.0, R001=40.0).value)
    a1 = float(itu530.rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 1.0, R001=40.0).value)
    assert a0 >= a1


# ---------------------------------------------------------------------------
# XPD outage (clear-air and precipitation)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", XPD_CLEAR_AIR_VERSIONS)
def test_xpd_clear_air_fuzz_and_invariants(version):
    """Clear-air XPD outage is bounded in [0, 100]%, monotone, and continuous at XPD_g=35."""
    _pin_deps()
    itu530.change_version(version)
    rng = make_rng(53060 + version)
    n = 200
    lat = rng.uniform(-85.0, 85.0, n)
    lon = rng.uniform(-180.0, 180.0, n)
    h_e = rng.uniform(20.0, 500.0, n)
    h_r = rng.uniform(20.0, 500.0, n)
    d = rng.uniform(5.0, 100.0, n)
    f = rng.uniform(1.0, 40.0, n)
    XPD_g = rng.uniform(10.0, 45.0, n)
    C0_I = rng.uniform(5.0, 35.0, n)
    XPIF = rng.uniform(0.0, 25.0, n)

    res = itu530.XPD_outage_clear_air(lat, lon, h_e, h_r, d, f, XPD_g, C0_I, XPIF=XPIF)
    assert res.unit == u.percent
    assert_in_range(res, 0.0, 100.0, label=f"v{version} XPD_ca")
    assert float(itu530.XPD_outage_clear_air(40.0, 0.0, 50.0, 50.0, 0.0, 6.0, 30.0, 20.0).value) == 0.0

    assert_boundary_jump_free(
        lambda x: itu530.XPD_outage_clear_air(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, x, 20.0),
        35.0,
        eps=1e-4,
        label=f"v{version} XPD_ca XPD_g=35",
    )
    xg = np.linspace(10.0, 45.0, 36)
    assert_monotone(xg, itu530.XPD_outage_clear_air(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, xg, 20.0), direction="non_increasing")
    ci = np.linspace(5.0, 35.0, 31)
    assert_monotone(ci, itu530.XPD_outage_clear_air(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, 30.0, ci), direction="non_decreasing")
    xf = np.linspace(0.0, 30.0, 31)
    assert_monotone(
        xf,
        itu530.XPD_outage_clear_air(40.0, 0.0, 50.0, 50.0, 30.0, 6.0, 30.0, 20.0, XPIF=xf),
        direction="non_increasing",
    )


@pytest.mark.parametrize("version", XPD_PRECIP_VERSIONS)
def test_xpd_precipitation_fuzz_and_invariants(version):
    """Precipitation XPD outage is bounded in [0, 100]%, monotone, and continuous at f=20."""
    _pin_deps()
    itu530.change_version(version)
    rng = make_rng(53080 + version)
    n = 200
    lat = rng.uniform(-85.0, 85.0, n)
    lon = rng.uniform(-180.0, 180.0, n)
    d = rng.uniform(0.1, 60.0, n)
    f = rng.uniform(1.0, 100.0, n)
    el = rng.uniform(0.0, 60.0, n)
    C0_I = rng.uniform(0.0, 40.0, n)
    tau = rng.uniform(0.0, 90.0, n)
    U0 = rng.uniform(5.0, 25.0, n)
    XPIF = rng.uniform(0.0, 25.0, n)
    R001 = rng.uniform(0.0, 150.0, n)

    res = itu530.XPD_outage_precipitation(lat, lon, d, f, el, C0_I, tau=tau, U0=U0, XPIF=XPIF, R001=R001)
    assert res.unit == u.percent
    assert_in_range(res, 0.0, 100.0, label=f"v{version} XPD_pr")
    assert float(itu530.XPD_outage_precipitation(40.0, 0.0, 0.0, 15.0, 0.0, 20.0, R001=40.0).value) == 0.0
    assert float(itu530.XPD_outage_precipitation(40.0, 0.0, 20.0, 15.0, 0.0, 20.0, R001=0.0).value) == 0.0

    assert_boundary_jump_free(
        lambda fq: itu530.XPD_outage_precipitation(40.0, 0.0, 20.0, fq, 0.0, 20.0, R001=40.0),
        20.0,
        eps=1e-4,
        abs_tol=1e-3,
        rel_tol=0.02,
        label=f"v{version} XPD_pr f=20",
    )
    ci = np.linspace(0.0, 40.0, 41)
    assert_monotone(
        ci,
        itu530.XPD_outage_precipitation(40.0, 0.0, 20.0, 15.0, 0.0, ci, R001=40.0),
        direction="non_decreasing",
    )
    xf = np.linspace(0.0, 30.0, 31)
    assert_monotone(
        xf,
        itu530.XPD_outage_precipitation(40.0, 0.0, 20.0, 15.0, 0.0, 20.0, XPIF=xf, R001=40.0),
        direction="non_increasing",
    )
    rs = np.linspace(0.0, 150.0, 51)
    assert_monotone(
        rs,
        itu530.XPD_outage_precipitation(40.0, 0.0, 20.0, 15.0, 0.0, 20.0, R001=rs),
        direction="non_decreasing",
    )


# ---------------------------------------------------------------------------
# Scalar vs array parity & Astropy unit conversions
# ---------------------------------------------------------------------------


def test_scalar_matches_array_all_functions():
    """All 12 public functions return identical results for scalar and array calls."""
    _pin_deps()
    itu530.change_version(19)
    lats = np.array([40.0, 10.0])
    lons = np.array([0.0, 20.0])

    assert_scalar_matches_array(
        itu530.fresnel_ellipse_radius(5.0, 6.0, 10.0),
        itu530.fresnel_ellipse_radius(np.array([5.0, 8.0]), np.array([6.0, 9.0]), 10.0),
    )
    assert_scalar_matches_array(
        itu530.diffraction_loss(5.0, 6.0, -10.0, 10.0),
        itu530.diffraction_loss(np.array([5.0, 8.0]), np.array([6.0, 9.0]), np.array([-10.0, 5.0]), 10.0),
    )
    assert_scalar_matches_array(
        itu530.geoclimatic_factor(40.0, 0.0),
        itu530.geoclimatic_factor(lats, lons),
    )
    assert_scalar_matches_array(
        itu530.refractivity_increase_75m(40.0, 0.0),
        itu530.refractivity_increase_75m(lats, lons),
    )
    assert_scalar_matches_array(
        itu530.multipath_loss_for_A(40.0, 0.0, 50.0, 60.0, 30.0, 6.0, 20.0, h_t=10.0),
        itu530.multipath_loss_for_A(lats, lons, 50.0, 60.0, 30.0, 6.0, 20.0, h_t=10.0),
    )
    assert_scalar_matches_array(
        itu530.multipath_loss(40.0, 0.0, 50.0, 60.0, 30.0, 6.0, 20.0, h_t=10.0),
        itu530.multipath_loss(lats, lons, 50.0, 60.0, 30.0, 6.0, 20.0, h_t=10.0),
    )
    assert_scalar_matches_array(
        itu530.multipath_enhancement(40.0, 0.0, 50.0, 60.0, 30.0, 6.0, 5.0, h_t=10.0),
        itu530.multipath_enhancement(lats, lons, 50.0, 60.0, 30.0, 6.0, 5.0, h_t=10.0),
    )
    assert_scalar_matches_array(
        itu530.rain_attenuation(40.0, 0.0, 20.0, 15.0, 5.0, 0.05, 45.0, 35.0),
        itu530.rain_attenuation(lats, lons, 20.0, 15.0, 5.0, 0.05, 45.0, 35.0),
    )
    assert_scalar_matches_array(
        itu530.inverse_rain_attenuation(40.0, 0.0, 20.0, 15.0, 5.0, 10.0, 45.0, 35.0),
        itu530.inverse_rain_attenuation(lats, lons, 20.0, 15.0, 5.0, 10.0, 45.0, 35.0),
    )
    assert_scalar_matches_array(
        itu530.rain_event_count(40.0, 0.0, 20.0, 15.0, 5.0, 10.0, 45.0, 35.0),
        itu530.rain_event_count(lats, lons, 20.0, 15.0, 5.0, 10.0, 45.0, 35.0),
    )
    assert_scalar_matches_array(
        itu530.XPD_outage_clear_air(40.0, 0.0, 50.0, 60.0, 30.0, 6.0, 30.0, 20.0, 5.0, h_t=10.0),
        itu530.XPD_outage_clear_air(lats, lons, 50.0, 60.0, 30.0, 6.0, 30.0, 20.0, 5.0, h_t=10.0),
    )
    assert_scalar_matches_array(
        itu530.XPD_outage_precipitation(40.0, 0.0, 20.0, 15.0, 5.0, 20.0, 45.0, 15.0, 5.0, R001=35.0),
        itu530.XPD_outage_precipitation(lats, lons, 20.0, 15.0, 5.0, 20.0, 45.0, 15.0, 5.0, R001=35.0),
    )


def test_astropy_unit_conversions_all_functions():
    """Equivalent Astropy Quantity units produce identical results across all 12 functions."""
    _pin_deps()
    itu530.change_version(19)

    pairs = [
        (
            itu530.fresnel_ellipse_radius(5.0, 6.0, 10.0),
            itu530.fresnel_ellipse_radius(5000.0 * u.m, 6000.0 * u.m, 10000.0 * u.MHz),
        ),
        (
            itu530.diffraction_loss(5.0, 6.0, -10.0, 10.0),
            itu530.diffraction_loss(5000.0 * u.m, 6000.0 * u.m, -0.01 * u.km, 10000.0 * u.MHz),
        ),
        (
            itu530.geoclimatic_factor(45.0, -10.0),
            itu530.geoclimatic_factor((45.0 * u.deg).to(u.rad), (-10.0 * u.deg).to(u.rad)),
        ),
        (
            itu530.refractivity_increase_75m(45.0, -10.0),
            itu530.refractivity_increase_75m((45.0 * u.deg).to(u.rad), (-10.0 * u.deg).to(u.rad)),
        ),
        (
            itu530.multipath_loss_for_A(40.0, 10.0, 100.0, 120.0, 30.0, 6.0, 20.0, 50.0),
            itu530.multipath_loss_for_A(
                40.0 * u.deg, 10.0 * u.deg, 0.1 * u.km, 0.12 * u.km, 30000.0 * u.m, 6000.0 * u.MHz, 20.0 * u.dB, 0.05 * u.km
            ),
        ),
        (
            itu530.multipath_loss(40.0, 10.0, 100.0, 120.0, 30.0, 6.0, 20.0, 50.0),
            itu530.multipath_loss(
                40.0 * u.deg, 10.0 * u.deg, 0.1 * u.km, 0.12 * u.km, 30000.0 * u.m, 6000.0 * u.MHz, 20.0 * u.dB, 0.05 * u.km
            ),
        ),
        (
            itu530.multipath_enhancement(40.0, 10.0, 100.0, 120.0, 30.0, 6.0, 8.0, 50.0),
            itu530.multipath_enhancement(
                40.0 * u.deg, 10.0 * u.deg, 0.1 * u.km, 0.12 * u.km, 30000.0 * u.m, 6000.0 * u.MHz, 8.0 * u.dB, 0.05 * u.km
            ),
        ),
        (
            itu530.rain_attenuation(40.0, -10.0, 15.0, 18.0, 5.0, 0.1, 45.0, 35.0),
            itu530.rain_attenuation(
                (40.0 * u.deg).to(u.rad),
                (-10.0 * u.deg).to(u.rad),
                15000.0 * u.m,
                18000.0 * u.MHz,
                (5.0 * u.deg).to(u.rad),
                0.001 * u.dimensionless_unscaled,
                (45.0 * u.deg).to(u.rad),
                35.0 * u.mm / u.hr,
            ),
        ),
        (
            itu530.inverse_rain_attenuation(40.0, -10.0, 15.0, 18.0, 5.0, 10.0, 45.0, 35.0),
            itu530.inverse_rain_attenuation(
                40.0 * u.deg,
                -10.0 * u.deg,
                15000.0 * u.m,
                18000.0 * u.MHz,
                5.0 * u.deg,
                10.0 * u.dB,
                45.0 * u.deg,
                35.0 * u.mm / u.hr,
            ),
        ),
        (
            itu530.rain_event_count(40.0, -10.0, 15.0, 18.0, 5.0, 10.0, 45.0, 35.0),
            itu530.rain_event_count(
                40.0 * u.deg,
                -10.0 * u.deg,
                15000.0 * u.m,
                18000.0 * u.MHz,
                5.0 * u.deg,
                10.0 * u.dB,
                45.0 * u.deg,
                35.0 * u.mm / u.hr,
            ),
        ),
        (
            itu530.XPD_outage_clear_air(40.0, 10.0, 100.0, 120.0, 30.0, 6.0, 30.0, 20.0, 5.0, 50.0),
            itu530.XPD_outage_clear_air(
                40.0 * u.deg,
                10.0 * u.deg,
                0.1 * u.km,
                0.12 * u.km,
                30000.0 * u.m,
                6000.0 * u.MHz,
                30.0 * u.dB,
                20.0 * u.dB,
                5.0 * u.dB,
                0.05 * u.km,
            ),
        ),
        (
            itu530.XPD_outage_precipitation(40.0, -10.0, 15.0, 18.0, 5.0, 20.0, 45.0, 15.0, 5.0, R001=35.0),
            itu530.XPD_outage_precipitation(
                40.0 * u.deg,
                -10.0 * u.deg,
                15000.0 * u.m,
                18000.0 * u.MHz,
                5.0 * u.deg,
                20.0 * u.dB,
                45.0 * u.deg,
                15.0 * u.dB,
                5.0 * u.dB,
                R001=35.0 * u.mm / u.hr,
            ),
        ),
    ]
    for a, b in pairs:
        assert a.unit == b.unit
        assert np.isclose(a.to_value(a.unit), b.to_value(b.unit), rtol=1e-6, atol=1e-9)
