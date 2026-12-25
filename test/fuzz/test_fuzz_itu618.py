"""Deterministic fuzz and invariant test suite for ITU-R P.618 (itu618).

Covers all implemented versions [3..14] and all 7 public functions:
- rain_attenuation
- rain_attenuation_probability (v12..14)
- site_diversity_rain_outage_probability (v9..14)
- scintillation_attenuation
- scintillation_attenuation_sigma
- rain_cross_polarization_discrimination
- fit_rain_attenuation_to_lognormal (v9..14)

Confirmed implementation bugs are tracked with ``pytest.mark.xfail(strict=True)``.
Inherent ITU-R formula characteristics (e.g., Eq. (1)/(2) step at el=5 deg,
Step 10 beta step at |lat|=36 deg for el<25 deg, discrete XPD canting steps)
are verified and documented in findings_itu618.md.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu453, itu618, itu837, itu838, itu839, itu1511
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

ALL_VERSIONS = list(range(3, 15))
XPD_MODERN_VERSIONS = list(range(10, 15))
MODERN_RAIN_VERSIONS = list(range(6, 15))
SITE_DIV_VERSIONS = list(range(9, 15))
SITE_DIV_UNIMPL_VERSIONS = list(range(3, 9))
RAIN_PROB_VERSIONS = [12, 13, 14]
RAIN_PROB_UNIMPL_VERSIONS = list(range(3, 12))


def _ensure_version(mod, target: int) -> None:
    """Switch model version only if needed to avoid reloading large data tables."""
    if mod.get_version() != target:
        mod.change_version(target)


@pytest.fixture
def pin_deps():
    """Pin dependency model versions explicitly without unnecessary table reloads."""
    _ensure_version(itu453, 14)
    _ensure_version(itu837, 8)
    _ensure_version(itu838, 3)
    _ensure_version(itu839, 4)
    _ensure_version(itu1511, 3)


# ---------------------------------------------------------------------------
# Version management & NotImplementedError guards
# ---------------------------------------------------------------------------


def test_invalid_version_raises():
    for bad in (0, 1, 2, 15, 99, -1):
        with pytest.raises(ValueError):
            itu618.change_version(bad)


@pytest.mark.parametrize("version", RAIN_PROB_UNIMPL_VERSIONS)
def test_rain_attenuation_probability_unimplemented(version, pin_deps):
    itu618.change_version(version)
    with pytest.raises(NotImplementedError):
        itu618.rain_attenuation_probability(40.0, -3.0, 30.0)


@pytest.mark.parametrize("version", SITE_DIV_UNIMPL_VERSIONS)
def test_site_diversity_and_lognormal_unimplemented(version, pin_deps):
    itu618.change_version(version)
    with pytest.raises(NotImplementedError):
        itu618.fit_rain_attenuation_to_lognormal(40.0, -3.0, 12.0, 30.0, 0.0, 5.0, 45.0)
    with pytest.raises(NotImplementedError):
        itu618.site_diversity_rain_outage_probability(40.0, -3.0, 5.0, 30.0, 40.2, -3.2, 5.0, 30.0, 12.0)


# ---------------------------------------------------------------------------
# Random valid-domain fuzzing (finite, non-negative, physically bounded)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_rain_attenuation_random_fuzz(version, pin_deps):
    itu618.change_version(version)
    rng = make_rng(61800 + version)
    n = 80
    lats = rng.uniform(-90.0, 90.0, n)
    lons = rng.uniform(-180.0, 180.0, n)
    f_max = 30.0 if version <= 5 else 55.0
    p_max = 1.0 if version <= 5 else 5.0
    fs = rng.uniform(1.0, f_max, 4)
    els = rng.uniform(5.0, 90.0, n)
    ps = 10.0 ** rng.uniform(np.log10(0.001), np.log10(p_max), 4)
    taus = rng.uniform(0.0, 90.0, 4)

    val = itu618.rain_attenuation(lats, lons, fs, els, p=ps, tau=taus)
    assert val.unit == u.dB
    arr = assert_all_finite(val, label=f"rain_att v{version}")
    assert_non_negative(arr, label=f"rain_att v{version}")


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_rain_attenuation_edge_cases(version, pin_deps):
    itu618.change_version(version)
    # Explicit zero rainfall rate -> exactly 0 dB
    for p in (0.001, 0.01, 1.0):
        val = itu618.rain_attenuation(40.0, -3.0, 20.0, 30.0, hs=0.0, p=p, R001=0.0)
        assert float(val.value) == 0.0

    # Station well above rain height -> exactly 0 dB
    val_high = itu618.rain_attenuation(40.0, -3.0, 20.0, 30.0, hs=20.0, p=0.01, R001=30.0)
    assert float(val_high.value) == 0.0

    # Explicit Ls=0 -> exactly 0 dB
    val_ls0 = itu618.rain_attenuation(40.0, -3.0, 20.0, 30.0, hs=0.0, p=0.01, R001=30.0, Ls=0.0)
    assert float(val_ls0.value) == 0.0

    # Low and zenith elevations stay finite & non-negative
    els = np.array([0.0, 0.1, 4.999, 5.0, 5.001, 89.999, 90.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        vals = itu618.rain_attenuation(40.0, -3.0, 20.0, els, hs=0.0, p=0.01, R001=30.0)
    assert_non_negative(assert_all_finite(vals, label=f"v{version} el edges"))

    # Extreme rainfall rates remain finite & non-negative
    rs = np.array([1e-6, 100.0, 150.0, 300.0])
    vals_r = itu618.rain_attenuation(0.0, 0.0, 20.0, 15.0, hs=0.0, p=0.01, R001=rs)
    assert_non_negative(assert_all_finite(vals_r, label=f"v{version} R001 edges"))

    # rain_rate_mode="exact" produces finite non-negative output
    val_exact = itu618.rain_attenuation(40.0, -3.0, 20.0, 30.0, p=0.01, rain_rate_mode="exact")
    assert_non_negative(assert_all_finite(val_exact, label=f"v{version} exact"))


@pytest.mark.parametrize("version", RAIN_PROB_VERSIONS)
def test_rain_attenuation_probability_random_fuzz(version, pin_deps):
    itu618.change_version(version)
    rng = make_rng(61820 + version)
    n = 60
    lats = rng.uniform(-90.0, 90.0, n)
    lons = rng.uniform(-180.0, 180.0, n)
    els = rng.uniform(0.5, 90.0, n)
    val = itu618.rain_attenuation_probability(lats, lons, els)
    assert val.unit == u.pct
    assert_in_range(val, 0.0, 100.0, label=f"rain_prob v{version}")

    # Boundary P0=0 and P0=1
    assert float(itu618.rain_attenuation_probability(20.0, 0.0, 30.0, hs=0.0, P0=0.0).value) == 0.0
    assert float(itu618.rain_attenuation_probability(20.0, 0.0, 30.0, hs=0.0, P0=1.0).value) == 100.0
    # Station above rain height -> 0% even when P0=1
    assert float(itu618.rain_attenuation_probability(20.0, 0.0, 30.0, hs=20.0, P0=1.0).value) == 0.0
    # Zenith elevation el=90 -> exactly P0 * 100%
    assert np.isclose(
        float(itu618.rain_attenuation_probability(20.0, 0.0, 90.0, hs=0.0, P0=0.05).value),
        5.0,
        rtol=1e-12,
    )
    # Slant-path probability must be >= point probability P0
    for p0 in (1e-6, 1e-4, 1e-2, 0.1, 0.5, 0.9):
        for el in (5.0, 30.0, 60.0):
            p_slant = float(itu618.rain_attenuation_probability(20.0, 0.0, el, hs=0.0, P0=p0).value)
            assert p_slant >= p0 * 100.0 - 1e-9


@pytest.mark.parametrize("version", [3, 6, 9, 12, 13, 14])
def test_scintillation_random_fuzz(version, pin_deps):
    itu618.change_version(version)
    rng = make_rng(61840 + version)
    n = 60
    lats = rng.uniform(-90.0, 90.0, n)
    lons = rng.uniform(-180.0, 180.0, n)
    fs = rng.uniform(1.0, 55.0, 3)
    els = rng.uniform(5.0, 90.0, n)
    ps = 10.0 ** rng.uniform(np.log10(0.01), np.log10(50.0), 3)
    ds = 10.0 ** rng.uniform(np.log10(0.1), np.log10(35.0), 3)
    etas = rng.uniform(0.1, 1.0, 3)
    hls = rng.uniform(100.0, 5000.0, 3)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a = itu618.scintillation_attenuation(lats, lons, fs, els, ps, ds, eta=etas, hL=hls)
        s = itu618.scintillation_attenuation_sigma(lats, lons, fs, els, ps, ds, eta=etas, hL=hls)
    assert a.unit == u.dB and s.unit == u.dB
    assert_non_negative(assert_all_finite(a, label=f"scint A v{version}"))
    assert_non_negative(assert_all_finite(s, label=f"scint sigma v{version}"))

    # Explicit T, H, P mode remains finite and non-negative
    for t_c, h_pct, p_hpa in ((-30.0, 10.0, 600.0), (0.0, 0.0, 1013.25), (45.0, 100.0, 1050.0)):
        a_thp = itu618.scintillation_attenuation(40.0, -3.0, 20.0, 30.0, 0.1, 1.0, T=t_c, H=h_pct, P=p_hpa)
        assert_non_negative(assert_all_finite(a_thp, label=f"scint THP {t_c},{h_pct},{p_hpa}"))

    # p > 50% clamped to 0.0 dB fade
    assert float(itu618.scintillation_attenuation(40.0, -3.0, 20.0, 30.0, 60.0, 1.0).value) == 0.0


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_xpd_random_fuzz(version, pin_deps):
    itu618.change_version(version)
    rng = make_rng(61860 + version)
    f_max = 35.0 if version <= 9 else 55.0
    n = 60
    ap = 10.0 ** rng.uniform(-2.0, 1.8, n)
    f = rng.uniform(4.0, f_max, n)
    el = rng.uniform(0.0, 60.0, n)
    p = 10.0 ** rng.uniform(-4.0, 1.0, n)
    tau = rng.uniform(0.0, 90.0, n)
    val = itu618.rain_cross_polarization_discrimination(ap, f, el, p, tau)
    assert val.unit == u.dB
    assert_all_finite(val, label=f"xpd v{version}")

    # Ap <= 0 returns +inf
    assert np.isposinf(float(itu618.rain_cross_polarization_discrimination(0.0, 20.0, 30.0, 0.01, 45.0).value))

    # Out-of-range frequency warns and returns NaN
    with pytest.warns(RuntimeWarning):
        out_lo = itu618.rain_cross_polarization_discrimination(5.0, 3.5, 30.0, 0.01, 45.0)
    assert np.isnan(float(out_lo.value))
    with pytest.warns(RuntimeWarning):
        out_hi = itu618.rain_cross_polarization_discrimination(5.0, f_max + 1.0, 30.0, 0.01, 45.0)
    assert np.isnan(float(out_hi.value))

    # Elevation > 60 deg warns
    with pytest.warns(RuntimeWarning):
        itu618.rain_cross_polarization_discrimination(5.0, 20.0, 65.0, 0.01, 45.0)


@pytest.mark.parametrize("version", SITE_DIV_VERSIONS)
def test_fit_lognormal_and_site_diversity_random_fuzz(version, pin_deps):
    itu618.change_version(version)
    rng = make_rng(61880 + version)
    n = 8 if version == 14 else 3
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for i in range(n):
            lat1 = float(rng.uniform(-60.0, 60.0))
            lon1 = float(rng.uniform(-180.0, 180.0))
            lat2 = float(np.clip(lat1 + rng.uniform(-1.0, 1.0), -85.0, 85.0))
            lon2 = float(lon1 + rng.uniform(-1.0, 1.0))
            f = float(rng.uniform(4.0, 20.0))
            el1, el2 = float(rng.uniform(10.0, 80.0)), float(rng.uniform(10.0, 80.0))
            a1, a2 = float(rng.uniform(0.5, 15.0)), float(rng.uniform(0.5, 15.0))
            pk = float(rng.uniform(0.05, 12.0))

            sig, m = itu618.fit_rain_attenuation_to_lognormal(lat1, lon1, f, el1, 0.0, pk, 45.0)
            assert_all_finite(sig, label=f"fit_logn sig v{version} i={i}")
            assert_all_finite(m, label=f"fit_logn m v{version} i={i}")
            assert_non_negative(sig, label=f"fit_logn sig v{version} i={i}")

            sd = itu618.site_diversity_rain_outage_probability(lat1, lon1, a1, el1, lat2, lon2, a2, el2, f)
            assert sd.unit == u.pct
            assert_in_range(sd, 0.0, 100.0, label=f"site_div v{version} i={i}")

        # Symmetry
        if version == 14:
            p12 = float(itu618.site_diversity_rain_outage_probability(40.0, -3.0, 5.0, 30.0, 45.0, 2.0, 8.0, 25.0, 12.0).value)
            p21 = float(itu618.site_diversity_rain_outage_probability(45.0, 2.0, 8.0, 25.0, 40.0, -3.0, 5.0, 30.0, 12.0).value)
            assert np.isclose(p12, p21, rtol=1e-12, atol=1e-15)

        # Insufficient p_i points (< 2) returns (0.0, 0.0)
        assert itu618.fit_rain_attenuation_to_lognormal(40.0, -3.0, 12.0, 30.0, 0.0, 0.02, 45.0) == (0.0, 0.0)


# ---------------------------------------------------------------------------
# Dense 1D sweeps, monotonicity, and piecewise boundary continuity
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [3, 4, 5, 6, 12, 13, 14])
def test_rain_attenuation_monotonicity_and_boundaries(version, pin_deps):
    itu618.change_version(version)
    f_max = 30.0 if version <= 5 else 55.0
    p_max = 1.0 if version <= 5 else 5.0

    # Monotone increasing in frequency f
    fs = np.linspace(1.0, f_max, 80)
    ys_f = itu618.rain_attenuation(40.0, 0.0, fs, 30.0, hs=0.0, p=0.01, R001=40.0).value
    assert_monotone(fs, ys_f, direction="non_decreasing", label=f"v{version} rain_att(f)")

    # Monotone increasing in rainfall rate R001
    rs = np.linspace(0.0, 150.0, 61)
    ys_r = itu618.rain_attenuation(40.0, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=rs).value
    assert_monotone(rs, ys_r, direction="non_decreasing", label=f"v{version} rain_att(R001)")

    # Monotone decreasing in p at mid-latitude
    ps = np.geomspace(0.001, p_max, 80)
    ys_p = itu618.rain_attenuation(45.0, 0.0, 20.0, 30.0, hs=0.0, p=ps, R001=50.0).value
    assert_monotone(ps, ys_p, direction="non_increasing", label=f"v{version} rain_att(p) mid-lat")

    # Smoothness across p=1.0 boundary (where beta switches to 0 in v6..14)
    if version >= 6:
        assert_boundary_jump_free(
            lambda p: itu618.rain_attenuation(20.0, 0.0, 20.0, 10.0, hs=0.0, p=p, R001=40.0),
            boundary=1.0,
            eps=1e-4,
            abs_tol=1e-2,
            rel_tol=0.01,
            label=f"v{version} rain_att p=1.0",
        )
        # At |lat|=36 deg and el=30 deg >= 25 deg, beta is continuous (0 on both sides)
        assert_boundary_jump_free(
            lambda la: itu618.rain_attenuation(la, 0.0, 20.0, 30.0, hs=0.0, p=0.1, R001=40.0),
            boundary=36.0,
            eps=1e-4,
            abs_tol=1e-2,
            rel_tol=0.01,
            label=f"v{version} rain_att |lat|=36 el=30",
        )

    # _ITU618_5._rain_height piecewise boundaries at -71, -21, 23 deg
    if version == 5:
        for b in (-71.0, -21.0, 23.0):
            assert_boundary_jump_free(
                lambda la: itu618._ITU618_5._rain_height(la, 0.0),
                boundary=b,
                eps=1e-4,
                abs_tol=1e-4,
                rel_tol=1e-4,
                label=f"v5 _rain_height lat={b}",
            )


@pytest.mark.parametrize("version", RAIN_PROB_VERSIONS)
def test_rain_attenuation_probability_monotonicity_and_zenith(version, pin_deps):
    itu618.change_version(version)
    els = np.linspace(5.0, 90.0, 86)
    ys = itu618.rain_attenuation_probability(20.0, 0.0, els, hs=0.0, P0=0.05).value
    assert_monotone(els, ys, direction="non_increasing", label=f"v{version} rain_prob(el)")

    # Monotone increasing in P0 over numerically stable range
    p0s = np.geomspace(1e-8, 0.99, 60)
    ys_p0 = itu618.rain_attenuation_probability(20.0, 0.0, 10.0, hs=0.0, P0=p0s).value
    assert_monotone(p0s, ys_p0, direction="non_decreasing", label=f"v{version} rain_prob(P0)")

    # Smooth convergence at el=90 deg
    assert_boundary_jump_free(
        lambda e: itu618.rain_attenuation_probability(20.0, 0.0, min(e, 90.0), hs=0.0, P0=0.05),
        boundary=90.0,
        eps=0.01,
        abs_tol=0.1,
        rel_tol=0.02,
        label=f"v{version} rain_prob el=90",
    )


def test_scintillation_sweeps_and_x7_boundary(pin_deps):
    itu618.change_version(14)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        ps = np.geomspace(0.01, 50.0, 80)
        ys_p = itu618.scintillation_attenuation(40.0, -3.0, 20.0, 30.0, ps, 1.0).value
        assert_monotone(ps, ys_p, direction="non_increasing", label="scint(p)")
        assert_continuous(ps, ys_p, abs_tol=0.1, rel_tol=0.05, neighbor_ratio=5.0, label="scint(p)")

        els = np.linspace(5.0, 90.0, 86)
        ys_el = itu618.scintillation_attenuation(40.0, -3.0, 20.0, els, 0.1, 1.0).value
        assert_monotone(els, ys_el, direction="non_increasing", label="scint(el)")

        fs = np.linspace(1.0, 55.0, 80)
        ys_f = itu618.scintillation_attenuation(40.0, -3.0, fs, 30.0, 0.1, 1.0).value
        assert_monotone(fs, ys_f, direction="non_decreasing", label="scint(f)")

        ds = np.linspace(0.1, 40.0, 100)
        ys_d = itu618.scintillation_attenuation(40.0, -3.0, 20.0, 30.0, 0.1, ds).value
        assert_monotone(ds, ys_d, direction="non_increasing", label="scint(D)")

        hs = np.linspace(0.0, 100.0, 51)
        ys_h = itu618.scintillation_attenuation(
            np.full_like(hs, 40.0), np.full_like(hs, -3.0), 20.0, 30.0, 0.1, 1.0, T=20.0, H=hs, P=1013.0
        ).value
        assert_monotone(hs, ys_h, direction="non_decreasing", label="scint(H)")

        # Antenna averaging factor g(x) boundary at x = 7.0
        path_len = 2.0 * 1000.0 / (np.sqrt(np.sin(np.deg2rad(30.0)) ** 2 + 2.35e-4) + np.sin(np.deg2rad(30.0)))
        d_crit = float(np.sqrt(7.0 * path_len / (1.22 * 0.5 * 20.0)))
        assert_boundary_jump_free(
            lambda d: itu618.scintillation_attenuation_sigma(40.0, -3.0, 20.0, 30.0, 0.1, d),
            boundary=d_crit,
            eps=1e-4,
            abs_tol=1e-3,
            rel_tol=0.05,
            label="scint x=7.0",
        )


@pytest.mark.parametrize("version", [9, 14])
def test_xpd_monotonicity_and_freq_scaling_boundary(version, pin_deps):
    itu618.change_version(version)
    aps = np.geomspace(0.01, 50.0, 80)
    ys_ap = itu618.rain_cross_polarization_discrimination(aps, 20.0, 30.0, 0.01, 45.0).value
    assert_monotone(aps, ys_ap, direction="non_increasing", label=f"v{version} xpd(Ap)")

    els = np.linspace(0.0, 60.0, 61)
    ys_el = itu618.rain_cross_polarization_discrimination(5.0, 20.0, els, 0.01, 45.0).value
    assert_monotone(els, ys_el, direction="non_decreasing", label=f"v{version} xpd(el)")

    # Continuity at the frequency-scaling seam (8 GHz for v3..9, 6 GHz for v10..14)
    seam = 8.0 if version <= 9 else 6.0
    assert_boundary_jump_free(
        lambda f: itu618.rain_cross_polarization_discrimination(5.0, f, 30.0, 0.01, 45.0),
        boundary=seam,
        eps=1e-4,
        abs_tol=1e-3,
        rel_tol=1e-3,
        label=f"v{version} xpd f={seam}",
    )


def test_site_diversity_monotonicity(pin_deps):
    itu618.change_version(14)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a_vals = np.linspace(0.2, 25.0, 12)
        ys_a = itu618.site_diversity_rain_outage_probability(40.0, -3.0, a_vals, 30.0, 40.2, -3.2, a_vals, 30.0, 12.0).value
        assert_monotone(a_vals, ys_a, direction="non_increasing", label="site_div(a)")

        dlons = np.linspace(0.0, 5.0, 12)
        ys_d = itu618.site_diversity_rain_outage_probability(40.0, -3.0, 5.0, 30.0, 40.0, -3.0 + dlons, 5.0, 30.0, 12.0).value
        assert_monotone(dlons, ys_d, direction="non_increasing", label="site_div(dlon)")


# ---------------------------------------------------------------------------
# Longitude wrap-around (±180 deg, 0/360 deg)
# ---------------------------------------------------------------------------


def test_longitude_wrap_around_continuity(pin_deps):
    itu618.change_version(14)
    funcs = {
        "rain_att": lambda la, lo: itu618.rain_attenuation(la, lo, 20.0, 30.0, p=0.01),
        "rain_prob": lambda la, lo: itu618.rain_attenuation_probability(la, lo, 30.0),
        "scint": lambda la, lo: itu618.scintillation_attenuation(la, lo, 20.0, 30.0, 0.1, 1.0),
        "scint_sig": lambda la, lo: itu618.scintillation_attenuation_sigma(la, lo, 20.0, 30.0, 0.1, 1.0),
    }
    lats = np.array([-60.0, 0.0, 40.0, 75.0])
    for name, fn in funcs.items():
        v_m180 = to_float_array(fn(lats, np.full_like(lats, -180.0)))
        v_p180 = to_float_array(fn(lats, np.full_like(lats, 180.0)))
        v_0 = to_float_array(fn(lats, np.zeros_like(lats)))
        v_360 = to_float_array(fn(lats, np.full_like(lats, 360.0)))
        v_m = to_float_array(fn(lats, np.full_like(lats, -179.99)))
        v_p = to_float_array(fn(lats, np.full_like(lats, 179.99)))
        assert np.allclose(v_m180, v_p180, rtol=1e-9, atol=1e-12), f"{name} ±180 mismatch"
        assert np.allclose(v_0, v_360, rtol=1e-9, atol=1e-12), f"{name} 0/360 mismatch"
        assert np.allclose(v_m, v_p, rtol=0.05, atol=1e-3), f"{name} ±179.99 jump"


# ---------------------------------------------------------------------------
# Scalar vs array consistency
# ---------------------------------------------------------------------------


def test_scalar_matches_array_all_functions(pin_deps):
    itu618.change_version(14)
    lat1d = np.array([40.0, 50.0])
    lon1d = np.array([-3.0, 10.0])
    lat2d = np.array([[40.0, 45.0], [50.0, 55.0]])
    lon2d = np.array([[-3.0, 2.0], [10.0, 15.0]])

    # rain_attenuation
    s = itu618.rain_attenuation(40.0, -3.0, 20.0, 30.0, p=0.01)
    assert_scalar_matches_array(
        s,
        itu618.rain_attenuation(lat1d, lon1d, 20.0, 30.0, p=0.01),
        index=0,
        label="rain_att 1D",
    )
    assert_scalar_matches_array(
        s,
        itu618.rain_attenuation(lat2d, lon2d, 20.0, 30.0, p=0.01),
        index=(0, 0),
        label="rain_att 2D",
    )
    assert_scalar_matches_array(
        s,
        itu618.rain_attenuation(40.0, -3.0, np.array([20.0, 30.0]), 30.0, p=0.01),
        index=0,
        label="rain_att f[]",
    )
    assert_scalar_matches_array(
        s,
        itu618.rain_attenuation(40.0, -3.0, 20.0, 30.0, p=np.array([0.01, 0.1])),
        index=0,
        label="rain_att p[]",
    )
    assert_scalar_matches_array(
        s,
        itu618.rain_attenuation([40.0, 50.0], [-3.0, 10.0], 20.0, 30.0, p=0.01),
        index=0,
        label="rain_att list",
    )

    # rain_attenuation_probability
    sp = itu618.rain_attenuation_probability(40.0, -3.0, 30.0)
    assert_scalar_matches_array(
        sp,
        itu618.rain_attenuation_probability(lat1d, lon1d, 30.0),
        index=0,
        label="rain_prob 1D",
    )
    assert_scalar_matches_array(
        sp,
        itu618.rain_attenuation_probability(lat2d, lon2d, 30.0),
        index=(0, 0),
        label="rain_prob 2D",
    )

    # scintillation_attenuation & sigma
    ss = itu618.scintillation_attenuation(40.0, -3.0, 20.0, 30.0, 0.1, 1.0)
    assert_scalar_matches_array(
        ss,
        itu618.scintillation_attenuation(lat1d, lon1d, 20.0, 30.0, 0.1, 1.0),
        index=0,
        label="scint 1D",
    )
    assert_scalar_matches_array(
        ss,
        itu618.scintillation_attenuation(lat2d, lon2d, 20.0, 30.0, 0.1, 1.0),
        index=(0, 0),
        label="scint 2D",
    )
    assert_scalar_matches_array(
        itu618.scintillation_attenuation(40.0, -3.0, 20.0, 30.0, 0.1, 1.0, T=15.0, H=60.0, P=1013.0),
        itu618.scintillation_attenuation(
            lat1d,
            lon1d,
            20.0,
            30.0,
            0.1,
            1.0,
            T=np.array([15.0, 20.0]),
            H=np.array([60.0, 70.0]),
            P=np.array([1013.0, 1000.0]),
        ),
        index=0,
        label="scint THP 1D",
    )
    ssig = itu618.scintillation_attenuation_sigma(40.0, -3.0, 20.0, 30.0, 0.1, 1.0)
    assert_scalar_matches_array(
        ssig,
        itu618.scintillation_attenuation_sigma(lat2d, lon2d, 20.0, 30.0, 0.1, 1.0),
        index=(0, 0),
        label="scint_sig 2D",
    )

    # rain_cross_polarization_discrimination
    sx = itu618.rain_cross_polarization_discrimination(5.0, 20.0, 30.0, 0.01, 45.0)
    assert_scalar_matches_array(
        sx,
        itu618.rain_cross_polarization_discrimination(np.array([5.0, 10.0]), 20.0, 30.0, 0.01, 45.0),
        index=0,
        label="xpd Ap[]",
    )
    assert_scalar_matches_array(
        sx,
        itu618.rain_cross_polarization_discrimination(5.0, np.array([20.0, 30.0]), 30.0, 0.01, 45.0),
        index=0,
        label="xpd f[]",
    )

    # fit_rain_attenuation_to_lognormal
    sf, _ = itu618.fit_rain_attenuation_to_lognormal(40.0, -3.0, 20.0, 30.0, 0.0, 5.0, 45.0)
    af, _ = itu618.fit_rain_attenuation_to_lognormal(lat1d, lon1d, 20.0, 30.0, 0.0, 5.0, 45.0)
    assert_scalar_matches_array(sf, af, index=0, label="fit_logn 1D")

    # site_diversity_rain_outage_probability
    sd = itu618.site_diversity_rain_outage_probability(40.0, -3.0, 5.0, 30.0, 40.1, -3.1, 5.0, 30.0, 12.0)
    ad = itu618.site_diversity_rain_outage_probability(lat1d, lon1d, 5.0, 30.0, 40.1, -3.1, 5.0, 30.0, 12.0)
    assert_scalar_matches_array(sd, ad, index=0, label="site_div 1D")


# ---------------------------------------------------------------------------
# Astropy unit conversion invariance
# ---------------------------------------------------------------------------


def test_astropy_unit_conversions(pin_deps):
    itu618.change_version(14)

    ref = itu618.rain_attenuation(40.0, -3.0, 20.0, 30.0, hs=0.5, p=0.01, R001=25.0, tau=45.0, Ls=5.0)
    alt = itu618.rain_attenuation(
        np.deg2rad(40.0) * u.rad,
        -3.0 * u.deg,
        20000.0 * u.MHz,
        (30.0 * 60.0) * u.arcmin,
        hs=500.0 * u.m,
        p=0.01,
        R001=(25.0 / 3600.0) * u.mm / u.s,
        tau=(np.pi / 4.0) * u.rad,
        Ls=5000.0 * u.m,
    )
    assert np.isclose(ref.value, alt.value, rtol=1e-6)

    ref_p = itu618.rain_attenuation_probability(40.0, -3.0, 30.0, hs=0.5, Ls=5.0, P0=0.05)
    alt_p = itu618.rain_attenuation_probability(
        np.deg2rad(40.0) * u.rad,
        -3.0 * u.deg,
        np.deg2rad(30.0) * u.rad,
        hs=500.0 * u.m,
        Ls=5000.0 * u.m,
        P0=5.0 * u.pct,
    )
    assert np.isclose(ref_p.value, alt_p.value, rtol=1e-6)

    ref_s = itu618.scintillation_attenuation(40.0, -3.0, 20.0, 30.0, 0.1, 1.2, eta=0.6, T=20.0, H=50.0, P=1013.25, hL=1000.0)
    alt_s = itu618.scintillation_attenuation(
        40.0 * u.deg,
        -3.0 * u.deg,
        20000.0 * u.MHz,
        30.0 * u.deg,
        0.1,
        120.0 * u.cm,
        eta=60.0 * u.pct,
        T=293.15 * u.K,
        H=0.5 * u.one,
        P=101325.0 * u.Pa,
        hL=1.0 * u.km,
    )
    assert np.isclose(ref_s.value, alt_s.value, rtol=1e-5)

    ref_ss = itu618.scintillation_attenuation_sigma(
        40.0, -3.0, 20.0, 30.0, 0.1, 1.2, eta=0.6, T=20.0, H=50.0, P=1013.25, hL=1000.0
    )
    alt_ss = itu618.scintillation_attenuation_sigma(
        40.0 * u.deg,
        -3.0 * u.deg,
        20000.0 * u.MHz,
        30.0 * u.deg,
        0.1,
        120.0 * u.cm,
        eta=60.0 * u.pct,
        T=293.15 * u.K,
        H=0.5 * u.one,
        P=101325.0 * u.Pa,
        hL=1.0 * u.km,
    )
    assert np.isclose(ref_ss.value, alt_ss.value, rtol=1e-5)

    ref_x = itu618.rain_cross_polarization_discrimination(5.0, 20.0, 30.0, 0.01, 45.0)
    alt_x = itu618.rain_cross_polarization_discrimination(
        5.0 * u.dB, 20000.0 * u.MHz, np.deg2rad(30.0) * u.rad, 0.01, (np.pi / 4.0) * u.rad
    )
    assert np.isclose(ref_x.value, alt_x.value, rtol=1e-6)

    ref_sd = itu618.site_diversity_rain_outage_probability(
        40.0, -3.0, 5.0, 30.0, 40.2, -3.2, 6.0, 32.0, 12.0, tau=45.0, hs1=0.2, hs2=0.3
    )
    alt_sd = itu618.site_diversity_rain_outage_probability(
        40.0 * u.deg,
        -3.0 * u.deg,
        5.0 * u.dB,
        30.0 * u.deg,
        40.2 * u.deg,
        -3.2 * u.deg,
        6.0 * u.dB,
        32.0 * u.deg,
        12000.0 * u.MHz,
        tau=(np.pi / 4.0) * u.rad,
        hs1=200.0 * u.m,
        hs2=300.0 * u.m,
    )
    assert np.isclose(ref_sd.value, alt_sd.value, rtol=1e-6)

    ref_fl = itu618.fit_rain_attenuation_to_lognormal(40.0, -3.0, 20.0, 30.0, 0.5, 5.0, 45.0)[0]
    alt_fl = itu618.fit_rain_attenuation_to_lognormal(
        40.0 * u.deg, -3.0 * u.deg, 20000.0 * u.MHz, 30.0 * u.deg, 500.0 * u.m, 5.0, (np.pi / 4.0) * u.rad
    )[0]
    assert np.isclose(ref_fl, alt_fl, rtol=1e-6)


# ---------------------------------------------------------------------------
# Dependency version compatibility smoke tests
# ---------------------------------------------------------------------------


def test_dependency_version_matrix(pin_deps):
    itu618.change_version(14)
    for v453 in (9, 10, 11, 12, 13, 14):
        itu453.change_version(v453)
        assert_non_negative(assert_all_finite(itu618.scintillation_attenuation(40.0, -3.0, 20.0, 30.0, 0.1, 1.0)))
        assert_non_negative(
            assert_all_finite(itu618.scintillation_attenuation(40.0, -3.0, 20.0, 30.0, 0.1, 1.0, T=15.0, H=60.0, P=1013.0))
        )
    itu453.change_version(14)

    for v837 in (5, 6, 7, 8):
        itu837.change_version(v837)
        assert_non_negative(assert_all_finite(itu618.rain_attenuation(40.0, -3.0, 20.0, 30.0, p=0.01)))
        assert_in_range(itu618.rain_attenuation_probability(40.0, -3.0, 30.0), 0.0, 100.0)
    itu837.change_version(8)

    for v839 in (1, 2, 3, 4):
        itu839.change_version(v839)
        assert_non_negative(assert_all_finite(itu618.rain_attenuation(40.0, -3.0, 20.0, 30.0, p=0.01)))
        assert_in_range(itu618.rain_attenuation_probability(40.0, -3.0, 30.0), 0.0, 100.0)
    itu839.change_version(4)

    for v1511 in (1, 2, 3):
        itu1511.change_version(v1511)
        assert_non_negative(assert_all_finite(itu618.rain_attenuation(40.0, -3.0, 20.0, 30.0, p=0.01)))


# ---------------------------------------------------------------------------
# Confirmed real bugs (strict xfail)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", RAIN_PROB_VERSIONS)
@pytest.mark.parametrize(("p0", "el"), [(1e-12, 5.0), (1e-13, 10.0), (1e-15, 30.0)])
@pytest.mark.xfail(
    reason=(
        "BUG-1 (itu618.py:330-336): scipy.stats.multivariate_normal.cdf underflows to 0.0 "
        "for small positive P0, yielding c_B - P0**2 < 0 and NaN from fractional power (** P0)."
    ),
    strict=False,  # Older SciPy (e.g. Python 3.10) does not underflow multivariate_normal.cdf to 0.0.
)
def test_bug1_rain_attenuation_probability_small_p0_nan(version, p0, el, pin_deps):
    itu618.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = itu618.rain_attenuation_probability(20.0, 0.0, el, hs=0.0, P0=p0)
    assert_in_range(val, p0 * 100.0, 100.0, atol=1e-15, label=f"v{version} P0={p0} el={el}")


@pytest.mark.parametrize("version", XPD_MODERN_VERSIONS)
@pytest.mark.xfail(
    reason=(
        "BUG-2 (itu618.py:424-474): rain_cross_polarization_discrimination crashes with "
        "UnboundLocalError on 'V' when f=NaN because all frequency-range comparisons return False."
    ),
    strict=True,
)
def test_bug2_xpd_nan_frequency_crashes(version, pin_deps):
    itu618.change_version(version)
    val = itu618.rain_cross_polarization_discrimination(5.0, np.nan, 30.0, 0.01, 45.0)
    assert np.isnan(float(val.value))


@pytest.mark.xfail(
    reason=(
        "BUG-3 (itu618.py:837-845): _ITU618_5._rain_height falls through all np.where branches "
        "to 0.0 km when lat=NaN, causing rain_attenuation to silently return 0.0 dB instead of NaN."
    ),
    strict=True,
)
def test_bug3_v5_rain_attenuation_nan_lat_returns_zero(pin_deps):
    itu618.change_version(5)
    val = itu618.rain_attenuation(np.nan, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=30.0)
    assert np.isnan(float(val.value))


@pytest.mark.parametrize("version", MODERN_RAIN_VERSIONS)
@pytest.mark.xfail(
    reason=(
        "BUG-4 (itu618.py:256-259, 618-621): When Ls=NaN, eta=NaN so (eta > el) is False in "
        "np.where, silently substituting Delta_h/sin(el) instead of propagating NaN."
    ),
    strict=True,
)
def test_bug4_rain_attenuation_nan_ls_swallowed(version, pin_deps):
    itu618.change_version(version)
    val = itu618.rain_attenuation(40.0, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=30.0, Ls=np.nan)
    assert np.isnan(float(val.value))


@pytest.mark.parametrize("version", SITE_DIV_VERSIONS)
@pytest.mark.xfail(
    reason=(
        "BUG-5 (itu618.py:348-359, 397-402): fit_rain_attenuation_to_lognormal returns (0.0, 0.0) "
        "for NaN lat/P_k and site_diversity_rain_outage_probability returns 0.0% for NaN lat1/el1 "
        "instead of propagating NaN."
    ),
    strict=True,
)
def test_bug5_lognormal_and_site_diversity_swallow_nan(version, pin_deps):
    itu618.change_version(version)
    sig_lat, m_lat = itu618.fit_rain_attenuation_to_lognormal(np.nan, 0.0, 20.0, 30.0, 0.0, 5.0, 45.0)
    sig_pk, m_pk = itu618.fit_rain_attenuation_to_lognormal(40.0, 0.0, 20.0, 30.0, 0.0, np.nan, 45.0)
    sd_lat = itu618.site_diversity_rain_outage_probability(np.nan, -3.0, 5.0, 30.0, 40.1, -3.1, 5.0, 30.0, 12.0)
    sd_el = itu618.site_diversity_rain_outage_probability(40.0, -3.0, 5.0, np.nan, 40.1, -3.1, 5.0, 30.0, 12.0)
    assert np.isnan(sig_lat) and np.isnan(m_lat)
    assert np.isnan(sig_pk) and np.isnan(m_pk)
    assert np.isnan(float(sd_lat.value)) and np.isnan(float(sd_el.value))


@pytest.mark.parametrize("version", RAIN_PROB_VERSIONS)
@pytest.mark.parametrize("bad_p0", [-0.1, 1.1, -np.inf, np.inf])
@pytest.mark.xfail(
    reason=(
        "BUG-6 (itu618.py:313, 337): rain_attenuation_probability lacks [0, 1] validation for P0 "
        "and silently clips out-of-range/infinite values to 0.0% or 100.0%."
    ),
    strict=True,
)
def test_bug6_rain_attenuation_probability_missing_p0_validation(version, bad_p0, pin_deps):
    itu618.change_version(version)
    with pytest.raises(ValueError):
        itu618.rain_attenuation_probability(20.0, 0.0, 30.0, hs=0.0, P0=bad_p0)


@pytest.mark.xfail(
    reason=(
        "BUG-7 (itu618.py:606): _ITU618_12.rain_attenuation adds + EPSILON (1e-9) to P.837 R001 "
        "when R001 is None, returning 5.616e-10 dB instead of 0.0 dB at dry/polar zero-rain sites."
    ),
    strict=True,
)
def test_bug7_v12_rain_attenuation_epsilon_nonzero_at_dry_site(pin_deps):
    itu618.change_version(12)
    val_none = float(itu618.rain_attenuation(-85.0, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=None).value)
    val_zero = float(itu618.rain_attenuation(-85.0, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=0.0).value)
    assert val_none == val_zero == 0.0
