"""Deterministic fuzz and invariant tests for ITU-R P.1815 (version [1]).

Covers all public model functions in ``itur.models.itu1815``:
- ``rain_correlation``
- ``attenuation_correlation``
- ``lognormal_rain_parameters``
- ``joint_rain_attenuation_probability``
- ``differential_rain_attenuation_probability``

Confirmed real defects in ``itur/models/itu1815.py`` are encoded with
``@pytest.mark.xfail(reason=..., strict=True)`` so CI stays green while
strictly tracking each bug. Spec-faithful quirks (such as the literal
Annex 1 Fig. 5 half-step diagonal effect at ``d=0, c=0`` and the P.618
Step 8 ``beta`` jump at ``|lat|=36 deg, el<25 deg``) are documented in
``findings_itu1815.md``.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest
from scipy import stats

from itur.models import itu618, itu837, itu841, itu1511, itu1815
from test.fuzz.fuzz_utils import (
    assert_all_finite,
    assert_boundary_jump_free,
    assert_continuous,
    assert_in_range,
    assert_monotone,
    assert_scalar_matches_array,
    make_rng,
    to_float_array,
)

ALL_VERSIONS = [1]

# Official SG3 ValEx P.1815-1 DIFF-ATT reference distribution
_P_GRID = np.array([5.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
_A1_GRID = np.array(
    [
        1.74713409666971,
        2.52634649999471,
        3.3442580637972,
        5.26764372987366,
        8.92924627793825,
        12.2231298071711,
        15.2263617453059,
        21.2127436404787,
        28.2951690569083,
        34.1693172781348,
        39.1655222024612,
        48.1804262969282,
        57.3882855495233,
        63.9627630222241,
        68.8619439744163,
        76.1821692561692,
    ]
)
_A2_GRID = np.array(
    [
        1.79314007006043,
        2.59166056276219,
        3.42944654787248,
        5.39840552587587,
        9.16098855989742,
        12.5392297577638,
        15.6145580843497,
        21.7335329208538,
        28.9575156543922,
        34.9384827185333,
        40.0185970355149,
        49.1690402173951,
        58.4929456432785,
        65.1340287875149,
        70.0717065803952,
        77.4237517111765,
    ]
)

_REF_SITE = {"lat": -22.9, "lon": -47.2, "f": 29.8, "el": 55.13, "hs": 0.685}


def _set_version(version: int) -> None:
    if itu1815.get_version() != version:
        itu1815.change_version(version)
    for mod, target in ((itu618, 14), (itu837, 8), (itu841, 7), (itu1511, 3)):
        if mod.get_version() != target:
            mod.change_version(target)
    assert itu1815.get_version() == version


def _ref_params():
    p1 = itu1815.lognormal_rain_parameters(P_rain=3.75447856475501, P_dist=_P_GRID, A_dist=_A1_GRID)
    p2 = itu1815.lognormal_rain_parameters(P_rain=4.00992699332644, P_dist=_P_GRID, A_dist=_A2_GRID)
    return p1, p2


def _ln_marginal(a: float, params) -> float:
    m, s, p0, _ = params
    p0_f = float(p0.value) if isinstance(p0, u.Quantity) else float(p0)
    if p0_f <= 0.0 or np.isnan(m):
        return 0.0
    if a <= 0.0:
        return p0_f
    return float(p0_f * stats.norm.sf((np.log(a) - m) / s))


# ---------------------------------------------------------------------------
# Version handling
# ---------------------------------------------------------------------------


def test_invalid_versions_rejected() -> None:
    for bad in (0, 2, -1, 99):
        with pytest.raises(ValueError):
            itu1815.change_version(bad)


# ---------------------------------------------------------------------------
# rain_correlation & attenuation_correlation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize("fn_name", ["rain_correlation", "attenuation_correlation"])
def test_correlations_bounds_zero_limit_monotone_and_continuous(version: int, fn_name: str) -> None:
    """Correlations satisfy rho(0)=1, 0<=rho<=1, monotone decrease, and smoothness vs d."""
    _set_version(version)
    fn = getattr(itu1815, fn_name)

    assert float(fn(0.0).value) == pytest.approx(1.0, abs=1e-15)
    assert float(fn(-0.0).value) == pytest.approx(1.0, abs=1e-15)
    assert float(fn(np.inf).value) == pytest.approx(0.0, abs=1e-15)
    assert np.isnan(float(fn(np.nan).value))

    rng = make_rng(181501 + version)
    d_rand = np.concatenate([np.array([0.0, 1e-12, 1e-6, 1e-3]), rng.uniform(0.0, 5000.0, size=500)])
    vals = fn(d_rand)
    assert vals.unit == u.dimensionless_unscaled
    assert_in_range(vals, 0.0, 1.0, atol=1e-15, label=fn_name)

    d_dense = np.linspace(0.0, 1000.0, 500)
    y_dense = fn(d_dense)
    assert_monotone(d_dense, y_dense, direction="non_increasing", atol=1e-12, label=f"{fn_name} vs d")
    assert_continuous(d_dense, y_dense, abs_tol=0.05, rel_tol=0.1, label=f"{fn_name} vs d")

    # Scalar vs array consistency and shape preservation
    for idx in (0, 1, 10, 250, 499):
        assert_scalar_matches_array(fn(float(d_dense[idx])), y_dense, index=idx, rtol=1e-14, atol=1e-15, label=fn_name)

    # Empty, 0D, 1D, 2D, list, tuple shapes
    assert to_float_array(fn(np.array([]))).shape == (0,)
    assert to_float_array(fn(np.array(10.0))).shape == ()
    assert to_float_array(fn(np.array([[0.0, 10.0], [50.0, 200.0]]))).shape == (2, 2)
    assert to_float_array(fn([10.0, 20.0])).shape == (2,)
    assert to_float_array(fn((10.0, 20.0))).shape == (2,)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_rain_correlation_ge_attenuation_correlation(version: int) -> None:
    """For all d >= 0, rho_r(d) >= rho_a(d) per Annex 2 Eqs. (3) and (5)."""
    _set_version(version)
    d = np.geomspace(1e-9, 5000.0, 300)
    rho_r = to_float_array(itu1815.rain_correlation(d))
    rho_a = to_float_array(itu1815.attenuation_correlation(d))
    assert np.all(rho_r >= rho_a - 1e-15)


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize("fn_name", ["rain_correlation", "attenuation_correlation"])
def test_correlations_units_and_negative_rejection(version: int, fn_name: str) -> None:
    """Length unit conversion is exact; wrong units and negative distances fail cleanly."""
    _set_version(version)
    fn = getattr(itu1815, fn_name)
    d_km = 30.24
    ref = float(fn(d_km).value)
    assert float(fn(d_km * u.km).value) == pytest.approx(ref, rel=1e-14, abs=1e-15)
    assert float(fn(d_km * 1000.0 * u.m).value) == pytest.approx(ref, rel=1e-14, abs=1e-15)
    assert float(fn((d_km * u.km).to(u.imperial.mi)).value) == pytest.approx(ref, rel=1e-14, abs=1e-15)

    with pytest.raises(u.UnitConversionError):
        fn(30.0 * u.dB)
    for bad_d in (-1e-15, -1.0, -np.inf):
        with pytest.raises(ValueError):
            fn(bad_d)


# ---------------------------------------------------------------------------
# lognormal_rain_parameters
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_lognormal_parameters_random_sites_and_units(version: int) -> None:
    """Random mid-latitude sites produce finite (m, sigma > 0, 0 < P_rain < 100, R_k)."""
    _set_version(version)
    rng = make_rng(181502 + version)
    lats = rng.uniform(-55.0, 55.0, size=6)
    lons = rng.uniform(-180.0, 180.0, size=6)
    freqs = rng.uniform(5.0, 55.0, size=6)
    els = rng.uniform(10.0, 80.0, size=6)

    for lat, lon, f, el in zip(lats, lons, freqs, els, strict=True):
        m, s, pr, rk = itu1815.lognormal_rain_parameters(lat=float(lat), lon=float(lon), f=float(f), el=float(el))
        if float(pr.value) == 0.0:
            assert np.isnan(m) and np.isnan(s) and np.isinf(rk)
            continue
        assert np.isfinite(m)
        assert np.isfinite(s) and s > 0.0
        assert pr.unit == u.percent
        assert 0.0 < float(pr.value) < 100.0
        assert np.isfinite(rk)

    # Astropy unit conversions
    p_base = itu1815.lognormal_rain_parameters(lat=40.0, lon=-74.0, f=20.0, el=30.0, hs=0.1, tau=45.0)
    p_conv = itu1815.lognormal_rain_parameters(
        lat=(40.0 * u.deg).to(u.rad),
        lon=(-74.0 * u.deg).to(u.rad),
        f=20000.0 * u.MHz,
        el=(30.0 * u.deg).to(u.rad),
        hs=100.0 * u.m,
        tau=(45.0 * u.deg).to(u.rad),
    )
    assert p_conv[0] == pytest.approx(p_base[0], rel=1e-12, abs=1e-12)
    assert p_conv[1] == pytest.approx(p_base[1], rel=1e-12, abs=1e-12)
    assert float(p_conv[2].value) == pytest.approx(float(p_base[2].value), rel=1e-12, abs=1e-12)
    assert p_conv[3] == pytest.approx(p_base[3], rel=1e-12, abs=1e-12)

    # P_rain unit conversion via prepare_quantity
    p_pct = itu1815.lognormal_rain_parameters(P_rain=5.0 * u.percent, P_dist=_P_GRID, A_dist=_A1_GRID)
    p_one = itu1815.lognormal_rain_parameters(
        P_rain=(5.0 * u.percent).to(u.dimensionless_unscaled), P_dist=_P_GRID, A_dist=_A1_GRID
    )
    assert p_one[0] == pytest.approx(p_pct[0], rel=1e-12)
    assert p_one[1] == pytest.approx(p_pct[1], rel=1e-12)
    assert float(p_one[2].value) == pytest.approx(5.0, rel=1e-12)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_lognormal_parameters_frequency_elevation_tau_hs_continuity(version: int) -> None:
    """Automatic P.618 fit is smooth across f, el, tau, and hs boundaries."""
    _set_version(version)
    base = {"lat": 40.0, "lon": -74.0, "f": 20.0, "el": 30.0, "hs": 0.1, "tau": 45.0, "P_rain": 8.53}

    # Frequency sweep within valid P.838/P.1815 range [1, 55] GHz
    f_grid = np.linspace(1.0, 55.0, 10)
    ms_f = [itu1815.lognormal_rain_parameters(**{**base, "f": float(fv)})[0] for fv in f_grid]
    assert_all_finite(ms_f, label="m_lnA vs f")
    assert_monotone(f_grid, ms_f, direction="non_decreasing", atol=1e-6, label="m_lnA vs f")

    # Boundaries in el (25 deg) and f (10 GHz)
    assert_boundary_jump_free(
        lambda x: itu1815.lognormal_rain_parameters(**{**base, "el": x})[0],
        25.0,
        eps=0.01,
        abs_tol=0.01,
        rel_tol=0.02,
        label="m_lnA at el=25",
    )
    assert_boundary_jump_free(
        lambda x: itu1815.lognormal_rain_parameters(**{**base, "f": x})[0],
        10.0,
        eps=0.01,
        abs_tol=0.01,
        rel_tol=0.02,
        label="m_lnA at f=10",
    )

    # Polarization tilt angle tau in [0, 90] deg
    taus = np.linspace(0.0, 90.0, 7)
    ms_tau = [itu1815.lognormal_rain_parameters(**{**base, "tau": float(tv)})[0] for tv in taus]
    assert_all_finite(ms_tau, label="m_lnA vs tau")
    assert_continuous(taus, ms_tau, abs_tol=0.05, rel_tol=0.1, label="m_lnA vs tau")

    # Station altitude hs in [0, 3] km
    hss = np.linspace(0.0, 3.0, 6)
    ms_hs = [itu1815.lognormal_rain_parameters(**{**base, "hs": float(hv)})[0] for hv in hss]
    assert_all_finite(ms_hs, label="m_lnA vs hs")
    assert_monotone(hss, ms_hs, direction="non_increasing", atol=1e-6, label="m_lnA vs hs")


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_lognormal_parameters_validation_and_polar_arid(version: int) -> None:
    """Validate error paths, dry site P_rain=0, and P_rain>=100 rejection."""
    _set_version(version)
    m, s, pr, rk = itu1815.lognormal_rain_parameters(P_rain=0.0)
    assert np.isnan(m) and np.isnan(s) and float(pr.value) == 0.0 and np.isinf(rk)

    with pytest.raises(ValueError):
        itu1815.lognormal_rain_parameters(P_rain=100.0)
    with pytest.raises(ValueError):
        itu1815.lognormal_rain_parameters(P_rain=105.0)
    with pytest.raises(ValueError):
        itu1815.lognormal_rain_parameters()
    with pytest.raises(ValueError):
        itu1815.lognormal_rain_parameters(P_rain=5.0, P_dist=[1.0, 0.5])
    with pytest.raises(ValueError):
        itu1815.lognormal_rain_parameters(P_rain=5.0, A_dist=[1.0, 2.0])
    with pytest.raises(ValueError):
        itu1815.lognormal_rain_parameters(P_rain=5.0, P_dist=[1.0, 0.5, 0.1], A_dist=[1.0, 2.0])
    with pytest.raises(ValueError):
        itu1815.lognormal_rain_parameters(P_rain=5.0, P_dist=[6.0, 7.0], A_dist=[1.0, 2.0])

    # North pole succeeds; South pole has A=0 in P.618 and raises ValueError
    mn, sn, prn, _ = itu1815.lognormal_rain_parameters(lat=90.0, lon=0.0, f=20.0, el=30.0)
    assert np.isfinite(mn) and sn > 0.0 and float(prn.value) > 0.0
    with pytest.raises(ValueError):
        itu1815.lognormal_rain_parameters(lat=-90.0, lon=0.0, f=20.0, el=30.0)

    # Constant / inverted A_dist edge cases do not crash
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mc, sc, _, _ = itu1815.lognormal_rain_parameters(P_rain=5.0, P_dist=[1.0, 0.5, 0.1], A_dist=[3.0, 3.0, 3.0])
        assert np.isfinite(mc) and sc >= -1e-12


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:275: negative P_rain silently returns (nan, nan, 0.0%, inf) instead of raising ValueError",
    strict=True,
)
def test_xfail_negative_p_rain_rejected(version: int) -> None:
    """P_rain < 0 should raise ValueError just like P_rain >= 100."""
    _set_version(version)
    with pytest.raises(ValueError):
        itu1815.lognormal_rain_parameters(P_rain=-5.0, P_dist=_P_GRID, A_dist=_A1_GRID)


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:287-291,306-314: 5x discontinuity in sigma_lnA when P_rain crosses 0.02%",
    strict=True,
)
def test_xfail_lognormal_p_rain_grid_switch_discontinuity(version: int) -> None:
    """sigma_lnA jumps ~5x across P_rain = 0.02% when the fit drops samples below 0.01%."""
    _set_version(version)
    _, s_left, _, _ = itu1815.lognormal_rain_parameters(P_rain=0.02, P_dist=_P_GRID, A_dist=_A1_GRID)
    _, s_right, _, _ = itu1815.lognormal_rain_parameters(P_rain=0.02001, P_dist=_P_GRID, A_dist=_A1_GRID)
    assert abs(s_right - s_left) < 0.05


# ---------------------------------------------------------------------------
# joint_rain_attenuation_probability
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_joint_prob_bounds_symmetry_monotone_and_colocated(version: int) -> None:
    """Joint exceedance obeys probability bounds, site symmetry, monotonicity, and d=0 limit."""
    _set_version(version)
    p1, p2 = _ref_params()
    rng = make_rng(181503 + version)
    a1s = rng.uniform(0.01, 50.0, size=200)
    a2s = rng.uniform(0.01, 50.0, size=200)

    # Check bounds and symmetry across distances
    for d in (0.0, 1.0, 30.24, 250.0, 2000.0):
        j12 = itu1815.joint_rain_attenuation_probability(a1s, a2s, d=d, params1=p1, params2=p2)
        j21 = itu1815.joint_rain_attenuation_probability(a2s, a1s, d=d, params1=p2, params2=p1)
        assert j12.unit == u.percent
        j12_v = assert_in_range(j12, 0.0, 100.0, label=f"joint d={d}")
        np.testing.assert_allclose(j12_v, to_float_array(j21), rtol=1e-12, atol=1e-14)

        m1 = np.array([_ln_marginal(float(x), p1) for x in a1s])
        m2 = np.array([_ln_marginal(float(x), p2) for x in a2s])
        assert np.all(j12_v <= np.minimum(m1, m2) + 1e-10)

    # Co-located identical sites: Pr(A1>=a1, A2>=a2) == Pr(A1>=max(a1,a2))
    for a1, a2 in ((1.0, 5.0), (5.0, 5.0), (12.0, 3.0)):
        jc = float(itu1815.joint_rain_attenuation_probability(a1, a2, d=0.0, params1=p1, params2=p1).value)
        expected = _ln_marginal(max(a1, a2), p1)
        assert jc == pytest.approx(expected, rel=1e-12, abs=1e-14)

    # Monotonicity vs a1, a2, and d
    a_sweep = np.geomspace(0.1, 80.0, 60)
    assert_monotone(
        a_sweep,
        itu1815.joint_rain_attenuation_probability(a_sweep, 5.0, d=30.0, params1=p1, params2=p2),
        direction="non_increasing",
        atol=1e-10,
        label="joint vs a1",
    )
    assert_monotone(
        a_sweep,
        itu1815.joint_rain_attenuation_probability(3.0, a_sweep, d=30.0, params1=p1, params2=p2),
        direction="non_increasing",
        atol=1e-10,
        label="joint vs a2",
    )
    d_sweep = np.array([0.0, 1e-6, 1e-3, 0.1, 1.0, 5.0, 10.0, 30.0, 100.0, 250.0, 1000.0, 5000.0])
    j_vs_d = [
        float(itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=float(dv), params1=p1, params2=p2).value)
        for dv in d_sweep
    ]
    assert_monotone(d_sweep, j_vs_d, direction="non_increasing", atol=1e-10, label="joint vs d")
    assert_continuous(d_sweep[:4], j_vs_d[:4], abs_tol=0.05, rel_tol=0.1, label="joint near d=0")


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_joint_prob_antimeridian_poles_scalar_array_and_units(version: int) -> None:
    """Antimeridian/polar coordinates, broadcasting, scalar-vs-array, and units work."""
    _set_version(version)
    p1, p2 = _ref_params()

    # Antimeridian wrap-around
    j_wrap = float(
        itu1815.joint_rain_attenuation_probability(
            3.0, 5.0, lat1=0.0, lon1=179.9, lat2=0.0, lon2=-179.9, params1=p1, params2=p2
        ).value
    )
    j_ref = float(
        itu1815.joint_rain_attenuation_probability(
            3.0, 5.0, lat1=0.0, lon1=0.0, lat2=0.0, lon2=0.2, params1=p1, params2=p2
        ).value
    )
    assert j_wrap == pytest.approx(j_ref, rel=1e-10, abs=1e-12)

    # Identical poles with differing longitudes => d=0
    j_np = float(
        itu1815.joint_rain_attenuation_probability(
            3.0, 5.0, lat1=90.0, lon1=0.0, lat2=90.0, lon2=120.0, params1=p1, params2=p1
        ).value
    )
    j_sp = float(
        itu1815.joint_rain_attenuation_probability(
            3.0, 5.0, lat1=-90.0, lon1=0.0, lat2=-90.0, lon2=120.0, params1=p1, params2=p1
        ).value
    )
    j_0 = float(itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=0.0, params1=p1, params2=p1).value)
    assert j_np == pytest.approx(j_0, rel=1e-12)
    assert j_sp == pytest.approx(j_0, rel=1e-12)

    # Broadcasting and scalar-vs-array
    a_arr = np.array([1.0, 3.0, 10.0])
    j_arr = itu1815.joint_rain_attenuation_probability(a_arr, 5.0, d=30.0, params1=p1, params2=p2)
    for i, av in enumerate(a_arr):
        assert_scalar_matches_array(
            itu1815.joint_rain_attenuation_probability(float(av), 5.0, d=30.0, params1=p1, params2=p2),
            j_arr,
            index=i,
            rtol=1e-12,
        )
    j_2d = itu1815.joint_rain_attenuation_probability(
        np.array([1.0, 3.0, 5.0]), np.array([[2.0], [4.0]]), d=30.0, params1=p1, params2=p2
    )
    assert to_float_array(j_2d).shape == (2, 3)
    assert to_float_array(itu1815.joint_rain_attenuation_probability([], [], d=30.0, params1=p1, params2=p2)).shape == (0,)

    # Distance unit conversion & invalid unit rejection
    jm = float(itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30240.0 * u.m, params1=p1, params2=p2).value)
    jk = float(itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.24 * u.km, params1=p1, params2=p2).value)
    assert jm == pytest.approx(jk, rel=1e-14)
    with pytest.raises(u.UnitConversionError):
        itu1815.joint_rain_attenuation_probability(3.0 * u.km, 5.0, d=30.0, params1=p1, params2=p2)

    # Coordinate-based symmetry with automatic P.618
    j12c = float(
        itu1815.joint_rain_attenuation_probability(
            3.0, 5.0, lat1=40.0, lon1=-74.0, el1=30.0, lat2=40.2, lon2=-74.1, el2=31.0, f=20.0
        ).value
    )
    j21c = float(
        itu1815.joint_rain_attenuation_probability(
            5.0, 3.0, lat1=40.2, lon1=-74.1, el1=31.0, lat2=40.0, lon2=-74.0, el2=30.0, f=20.0
        ).value
    )
    assert j12c == pytest.approx(j21c, rel=1e-12, abs=1e-14)


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:30-33,44 (_bvn_ccdf): LinAlgError for near-colocated d in ~[3e-14, 4e-8] km",
    strict=True,
)
def test_xfail_joint_prob_near_zero_distance_linalg_crash(version: int) -> None:
    """Near-colocated separations (e.g. d=1e-10 km or dlat=1e-10 deg) crash with LinAlgError."""
    _set_version(version)
    p1, _ = _ref_params()
    val = itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=1e-10, params1=p1, params2=p1)
    assert_in_range(val, 0.0, 100.0, label="near-zero d")


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:369-370 (_joint_prob_from_params): NaN thresholds silently coerced to -inf",
    strict=True,
)
def test_xfail_joint_prob_nan_propagates(version: int) -> None:
    """NaN attenuation threshold should yield NaN, not Pr(A2 >= a2)."""
    _set_version(version)
    p1, _ = _ref_params()
    val = float(itu1815.joint_rain_attenuation_probability(np.nan, 5.0, d=30.0, params1=p1, params2=p1).value)
    assert np.isnan(val)


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:781-782: params tuple strips Quantity units without converting to percent",
    strict=True,
)
def test_xfail_joint_prob_params_unit_conversion(version: int) -> None:
    """3-tuple params with P_rain as dimensionless fraction (0.05) should equal 5%."""
    _set_version(version)
    p1, _ = _ref_params()
    p3_pct = (p1[0], p1[1], 5.0 * u.percent)
    p3_one = (p1[0], p1[1], (5.0 * u.percent).to(u.dimensionless_unscaled))
    j_pct = float(itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.0, params1=p3_pct, params2=p3_pct).value)
    j_one = float(itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.0, params1=p3_one, params2=p3_one).value)
    assert j_one == pytest.approx(j_pct, rel=1e-12)


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:369-370: strictly negative a2 treated as -inf conditioned on rain at both sites",
    strict=True,
)
def test_xfail_joint_prob_negative_threshold_marginal(version: int) -> None:
    """Since A2 >= 0 always, Pr(A1 >= 3, A2 >= -1) must equal marginal Pr(A1 >= 3)."""
    _set_version(version)
    p1, _ = _ref_params()
    j_neg = float(itu1815.joint_rain_attenuation_probability(3.0, -1.0, d=30.0, params1=p1, params2=p1).value)
    assert j_neg == pytest.approx(_ln_marginal(3.0, p1), rel=1e-9)


# ---------------------------------------------------------------------------
# differential_rain_attenuation_probability
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_differential_prob_bounds_monotone_additivity_and_validation(version: int) -> None:
    """Differential probabilities satisfy bounds, monotonicity, additivity, and validation."""
    _set_version(version)
    p1, p2 = _ref_params()

    # Zero-width interval
    assert (
        float(itu1815.differential_rain_attenuation_probability(5.0, 5.0, c=2.0, d=30.0, params1=p1, params2=p2).value) == 0.0
    )
    assert (
        float(
            itu1815.differential_rain_attenuation_probability(5.0, 5.0, d_threshold=5.0, d=30.0, params1=p1, params2=p2).value
        )
        == 0.0
    )

    # Monotonicity vs d_threshold (non-decreasing)
    dts = np.linspace(0.0, 50.0, 26)
    vals_dt = [
        float(
            itu1815.differential_rain_attenuation_probability(
                3.0, 7.0, d_threshold=float(dt), d=30.24, params1=p1, params2=p2
            ).value
        )
        for dt in dts
    ]
    assert_in_range(vals_dt, 0.0, 100.0, label="diff vs d_threshold")
    assert_monotone(dts, vals_dt, direction="non_decreasing", atol=1e-10, label="diff vs d_threshold")
    assert_continuous(dts, vals_dt, abs_tol=0.2, rel_tol=0.5, label="diff vs d_threshold")

    # Monotonicity vs c (non-increasing) for valid c <= a
    cs = np.linspace(-5.0, 3.0, 17)
    vals_c = [
        float(itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=float(cv), d=30.24, params1=p1, params2=p2).value)
        for cv in cs
    ]
    assert_in_range(vals_c, 0.0, 100.0, label="diff vs c")
    assert_monotone(cs, vals_c, direction="non_increasing", atol=1e-10, label="diff vs c")

    # Monotonicity vs d (non-decreasing for fixed d_threshold > 0)
    ds = np.array([0.0, 0.1, 1.0, 5.0, 15.0, 30.0, 100.0, 300.0, 1000.0])
    vals_d = [
        float(
            itu1815.differential_rain_attenuation_probability(
                3.0, 7.0, d_threshold=5.0, d=float(dv), params1=p1, params2=p2
            ).value
        )
        for dv in ds
    ]
    assert_in_range(vals_d, 0.0, 100.0, label="diff vs d")
    assert_monotone(ds, vals_d, direction="non_decreasing", atol=1e-10, label="diff vs d")

    # Interval additivity: diff(a, m) + diff(m, b) == diff(a, b)
    for kw in ({"d_threshold": 5.0}, {"c": 2.0}):
        v_lo = float(itu1815.differential_rain_attenuation_probability(2.0, 5.0, d=30.0, params1=p1, params2=p2, **kw).value)
        v_hi = float(itu1815.differential_rain_attenuation_probability(5.0, 9.0, d=30.0, params1=p1, params2=p2, **kw).value)
        v_all = float(itu1815.differential_rain_attenuation_probability(2.0, 9.0, d=30.0, params1=p1, params2=p2, **kw).value)
        assert v_lo + v_hi == pytest.approx(v_all, rel=1e-10, abs=1e-10)

    # Validation errors
    with pytest.raises(ValueError):
        itu1815.differential_rain_attenuation_probability(7.0, 3.0, c=2.0, d=30.0, params1=p1, params2=p2)
    with pytest.raises(ValueError):
        itu1815.differential_rain_attenuation_probability(3.0, 7.0, d=30.0, params1=p1, params2=p2)
    with pytest.raises(ValueError):
        itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=2.0, d_threshold=5.0, d=30.0, params1=p1, params2=p2)
    with pytest.raises(ValueError):
        itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=2.0, d=30.0, params1=p1, params2=p2, delta=0.0)
    with pytest.raises(ValueError):
        itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=2.0, d=30.0, params1=p1, params2=p2, delta=-0.1)


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:369-370: impossible event A2 <= -1 dB (or A2 <= A1 - 1e9) returns ~0.84% instead of 0%",
    strict=True,
)
def test_xfail_differential_prob_impossible_negative_a2(version: int) -> None:
    """Pr(3 < A1 <= 7, A2 <= -1) and Pr(3 < A1 <= 7, A2 <= A1 - 1e9) must be 0%."""
    _set_version(version)
    p1, _ = _ref_params()
    v_dt = float(
        itu1815.differential_rain_attenuation_probability(3.0, 7.0, d_threshold=-1.0, d=30.0, params1=p1, params2=p1).value
    )
    v_c = float(itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=1e9, d=30.0, params1=p1, params2=p1).value)
    assert v_dt == 0.0
    assert v_c == 0.0


_REF_AUTO_CACHE: dict[str, tuple] = {}


def _ref_auto_params():
    if "p" not in _REF_AUTO_CACHE:
        s = _REF_SITE
        _REF_AUTO_CACHE["p"] = itu1815.lognormal_rain_parameters(lat=s["lat"], lon=s["lon"], f=s["f"], el=s["el"], hs=s["hs"])
        _REF_AUTO_CACHE["a_lo"] = float(itu618.rain_attenuation(s["lat"], s["lon"], s["f"], s["el"], s["hs"], 5.0).value)
    return _REF_AUTO_CACHE["p"], _REF_AUTO_CACHE["a_lo"]


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:436-452: mixing P.618 inversion with log-normal fit creates >1.4% jump at a=A_P618(5%)",
    strict=True,
)
def test_xfail_differential_prob_p618_lo_discontinuity(version: int) -> None:
    """Moving a across A_P618(5%) jumps differential probability from 0% to >1.4%."""
    _set_version(version)
    s = _REF_SITE
    p_auto, a_lo = _ref_auto_params()
    v_left = float(
        itu1815.differential_rain_attenuation_probability(
            a=a_lo - 1e-3,
            b=a_lo + 0.5,
            d_threshold=5.0,
            d=30.0,
            lat1=s["lat"],
            lon1=s["lon"],
            el1=s["el"],
            hs1=s["hs"],
            lat2=s["lat"],
            lon2=s["lon"],
            el2=s["el"],
            hs2=s["hs"],
            f=s["f"],
            params1=p_auto,
            params2=p_auto,
        ).value
    )
    v_right = float(
        itu1815.differential_rain_attenuation_probability(
            a=a_lo + 1e-3,
            b=a_lo + 0.5,
            d_threshold=5.0,
            d=30.0,
            lat1=s["lat"],
            lon1=s["lon"],
            el1=s["el"],
            hs1=s["hs"],
            lat2=s["lat"],
            lon2=s["lon"],
            el2=s["el"],
            hs2=s["hs"],
            f=s["f"],
            params1=p_auto,
            params2=p_auto,
        ).value
    )
    assert abs(v_right - v_left) < 0.05


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:442-446: P.618 inversion up to 5% ignores P_rain=3.75%, returning 5.0% > P_rain",
    strict=True,
)
def test_xfail_differential_prob_exceeds_p_rain(version: int) -> None:
    """Differential probability must never exceed P_rain of site 1."""
    _set_version(version)
    s = _REF_SITE
    p_auto, a_lo = _ref_auto_params()
    p_rain = float(p_auto[2].value)
    val = float(
        itu1815.differential_rain_attenuation_probability(
            a=a_lo,
            b=a_lo + 100.0,
            d_threshold=1000.0,
            d=30.0,
            lat1=s["lat"],
            lon1=s["lon"],
            el1=s["el"],
            hs1=s["hs"],
            lat2=s["lat"],
            lon2=s["lon"],
            el2=s["el"],
            hs2=s["hs"],
            f=s["f"],
            params1=p_auto,
            params2=p_auto,
        ).value
    )
    assert val <= p_rain + 1e-9


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:436-452,512-516: P.618/lognormal mismatch yields 1.48% for impossible d=0, d_threshold=0 event",
    strict=True,
)
def test_xfail_differential_prob_colocated_d_threshold_zero(version: int) -> None:
    """For identical co-located sites (d=0), Pr(2 < A1 <= 4, A2 <= 0) must be 0%."""
    _set_version(version)
    s = _REF_SITE
    p_auto, _ = _ref_auto_params()
    val = float(
        itu1815.differential_rain_attenuation_probability(
            a=2.0,
            b=4.0,
            d_threshold=0.0,
            d=0.0,
            lat1=s["lat"],
            lon1=s["lon"],
            el1=s["el"],
            hs1=s["hs"],
            lat2=s["lat"],
            lon2=s["lon"],
            el2=s["el"],
            hs2=s["hs"],
            f=s["f"],
            params1=p_auto,
            params2=p_auto,
        ).value
    )
    assert val == pytest.approx(0.0, abs=1e-9)


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:916-917: params tuple strips Quantity units without converting to percent",
    strict=True,
)
def test_xfail_differential_prob_params_unit_conversion(version: int) -> None:
    """4-tuple params with P_rain as dimensionless fraction (0.05) should equal 5%."""
    _set_version(version)
    p1, _ = _ref_params()
    p4_pct = (p1[0], p1[1], 5.0 * u.percent, p1[3])
    p4_one = (p1[0], p1[1], (5.0 * u.percent).to(u.dimensionless_unscaled), p1[3])
    v_pct = float(
        itu1815.differential_rain_attenuation_probability(
            3.0, 7.0, d_threshold=5.0, d=30.0, params1=p4_pct, params2=p4_pct
        ).value
    )
    v_one = float(
        itu1815.differential_rain_attenuation_probability(
            3.0, 7.0, d_threshold=5.0, d=30.0, params1=p4_one, params2=p4_one
        ).value
    )
    assert v_one == pytest.approx(v_pct, rel=1e-12)


@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.xfail(
    reason="Bug in itu1815.py:487-494,523: NaN c/d_threshold silently yields finite probability instead of NaN",
    strict=True,
)
def test_xfail_differential_prob_nan_thresholds(version: int) -> None:
    """NaN c or d_threshold should return NaN rather than a finite probability."""
    _set_version(version)
    p1, _ = _ref_params()
    vc = float(itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=np.nan, d=30.0, params1=p1, params2=p1).value)
    vd = float(
        itu1815.differential_rain_attenuation_probability(3.0, 7.0, d_threshold=np.nan, d=30.0, params1=p1, params2=p1).value
    )
    assert np.isnan(vc)
    assert np.isnan(vd)
