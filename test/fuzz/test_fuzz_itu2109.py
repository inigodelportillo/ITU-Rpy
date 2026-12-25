"""Aggressive deterministic fuzz tests for ``itur.models.itu2109``.

Covers all Recommendation ITU-R P.2109 versions (0, 1, 2) and the public model
function (``building_entry_loss``), plus version switching (``change_version``
and ``get_version``).

Confirmed bugs / validation defects are tracked with
``@pytest.mark.xfail(reason="...", strict=True)`` so CI stays green while
detecting when each issue is fixed.
"""

from __future__ import annotations

import warnings
from decimal import Decimal
from fractions import Fraction
from typing import Any

import astropy.units as u
import numpy as np
import pytest
from scipy.stats import norm

from itur.models import itu2109

from .fuzz_utils import (
    assert_all_finite,
    assert_boundary_jump_free,
    assert_continuous,
    assert_in_range,
    assert_monotone,
    assert_scalar_matches_array,
    make_rng,
)

VERSIONS = [0, 1, 2]
BUILDING_TYPES = ["traditional", "thermally-efficient"]

# ITU-R P.2109 Annex 1 §3 Table 1: (r, s, t, u, v, w, x, y, z)
_TABLE_1 = {
    "traditional": (12.64, 3.72, 0.96, 9.6, 2.0, 9.1, -3.0, 4.5, -2.0),
    "thermally-efficient": (28.19, -3.00, 8.48, 13.5, 3.8, 27.8, -2.9, 9.4, -2.1),
}

# P.2109 Eq. (4): constant floor term C = -3.0 dB.
C_FLOOR_DB = -3.0

# P.2109 valid frequency range (GHz).
F_MIN_GHZ = 0.08
F_MAX_GHZ = 100.0


@pytest.fixture(autouse=True)
def _restore_default_version():
    """Ensure every test starts and finishes with the default P.2109-2 version."""
    itu2109.change_version(2)
    yield
    itu2109.change_version(2)


def _reference_bel(f: Any, el: Any, p: Any, building_type: str) -> np.ndarray:
    """Independent reference implementation of ITU-R P.2109 Eqs. (1)-(10)."""
    r_c, s_c, t_c, u_c, v_c, w_c, x_c, y_c, z_c = _TABLE_1[building_type]
    log_f = np.log10(np.asarray(f, dtype=float))
    l_h = r_c + s_c * log_f + t_c * (log_f**2)
    l_e = 0.212 * np.abs(np.asarray(el, dtype=float))
    mu_1 = l_h + l_e
    mu_2 = w_c + x_c * log_f
    sigma_1 = u_c + v_c * log_f
    sigma_2 = y_c + z_c * log_f
    f_inv = norm.ppf(np.asarray(p, dtype=float) / 100.0)
    a_term = f_inv * sigma_1 + mu_1
    b_term = f_inv * sigma_2 + mu_2
    return 10.0 * np.log10(10.0 ** (0.1 * a_term) + 10.0 ** (0.1 * b_term) + 10.0 ** (0.1 * C_FLOOR_DB))


# ---------------------------------------------------------------------------
# Version management and exact cross-version / reference equivalence
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
def test_version_round_trip(version: int) -> None:
    """change_version selects the requested version reported by get_version."""
    itu2109.change_version(version)
    assert itu2109.get_version() == version


@pytest.mark.parametrize("bad_version", [-1, 3, 99, "2", None, object()])
def test_invalid_version_raises(bad_version: Any) -> None:
    """Unsupported versions raise ValueError."""
    with pytest.raises(ValueError, match="not implemented"):
        itu2109.change_version(bad_version)


def test_all_versions_numerically_identical() -> None:
    """P.2109-0, -1, and -2 share identical Annex 1 §3 equations and Table 1."""
    rng = make_rng(2109001)
    fs = 10.0 ** rng.uniform(np.log10(F_MIN_GHZ), np.log10(F_MAX_GHZ), 300)
    els = rng.uniform(-90.0, 90.0, 300)
    ps = norm.cdf(rng.uniform(-3.72, 3.72, 300)) * 100.0

    for bt in BUILDING_TYPES:
        outputs = []
        for version in VERSIONS:
            itu2109.change_version(version)
            res = itu2109.building_entry_loss(fs, els, ps, bt)
            assert res.unit == u.dB
            outputs.append(res.value)
        np.testing.assert_array_equal(outputs[0], outputs[1])
        np.testing.assert_array_equal(outputs[1], outputs[2])


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("building_type", BUILDING_TYPES)
def test_closed_form_anchor_values(version: int, building_type: str) -> None:
    """Verify exact closed-form values at f=1 GHz (log f=0) and f=10 GHz (log f=1)."""
    itu2109.change_version(version)
    r_c, s_c, t_c, _u_c, _v_c, w_c, x_c, _y_c, _z_c = _TABLE_1[building_type]

    # f = 1 GHz, el = 0 deg, p = 50% -> F^-1(0.5) = 0, log10(f) = 0
    exp_1 = 10.0 * np.log10(10.0 ** (0.1 * r_c) + 10.0 ** (0.1 * w_c) + 10.0 ** (0.1 * C_FLOOR_DB))
    got_1 = itu2109.building_entry_loss(1.0, 0.0, 50.0, building_type)
    assert got_1.unit == u.dB
    np.testing.assert_allclose(got_1.value, exp_1, rtol=1e-12, atol=1e-12)

    # f = 10 GHz, el = 0 deg, p = 50% -> F^-1(0.5) = 0, log10(f) = 1
    mu1_10 = r_c + s_c + t_c
    mu2_10 = w_c + x_c
    exp_10 = 10.0 * np.log10(10.0 ** (0.1 * mu1_10) + 10.0 ** (0.1 * mu2_10) + 10.0 ** (0.1 * C_FLOOR_DB))
    got_10 = itu2109.building_entry_loss(10.0, 0.0, 50.0, building_type)
    np.testing.assert_allclose(got_10.value, exp_10, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("building_type", BUILDING_TYPES)
def test_matches_scipy_norm_ppf_reference(version: int, building_type: str) -> None:
    """Fuzzed valid-domain outputs match independent norm.ppf reference to <1e-10 dB."""
    itu2109.change_version(version)
    rng = make_rng(2109002 + version)
    fs = 10.0 ** rng.uniform(np.log10(F_MIN_GHZ), np.log10(F_MAX_GHZ), 1000)
    els = rng.uniform(-90.0, 90.0, 1000)
    ps = np.clip(10.0 ** rng.uniform(-4.0, 2.0, 1000), 1e-3, 99.999)

    got = itu2109.building_entry_loss(fs, els, ps, building_type)
    assert got.unit == u.dB
    expected = _reference_bel(fs, els, ps, building_type)
    np.testing.assert_allclose(got.value, expected, rtol=1e-10, atol=1e-10)


# ---------------------------------------------------------------------------
# Dense valid-domain sweeps, continuity, and negative-loss floor verification
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("building_type", BUILDING_TYPES)
def test_dense_frequency_sweep_invariants(version: int, building_type: str) -> None:
    """Frequency sweep over [0.08, 100] GHz is finite, bounded >= -3 dB, smooth, and warning-free."""
    itu2109.change_version(version)
    fs = np.geomspace(F_MIN_GHZ, F_MAX_GHZ, 800)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for el in (-90.0, -30.0, 0.0, 30.0, 90.0):
            for p in (0.01, 0.1, 1.0, 10.0, 50.0, 90.0, 99.0, 99.99):
                res = itu2109.building_entry_loss(fs, el, p, building_type)
                assert res.unit == u.dB
                assert_in_range(res, C_FLOOR_DB, 200.0, atol=1e-14, label=f"v{version} {building_type} el={el} p={p}")
                assert_continuous(
                    fs,
                    res,
                    abs_tol=0.1,
                    rel_tol=0.02,
                    neighbor_ratio=5.0,
                    label=f"v{version} {building_type} f-sweep el={el} p={p}",
                )

    assert caught == [], f"Unexpected warnings for v{version} {building_type}: {[str(w.message) for w in caught]}"


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("building_type", BUILDING_TYPES)
def test_dense_elevation_sweep_invariants(version: int, building_type: str) -> None:
    """Elevation sweep over [-90, 90] deg is finite, bounded, smooth (incl. el=0 kink), and warning-free."""
    itu2109.change_version(version)
    els = np.linspace(-90.0, 90.0, 721)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for f in (0.08, 1.0, 10.0, 100.0):
            for p in (0.01, 1.0, 50.0, 99.0, 99.99):
                res = itu2109.building_entry_loss(f, els, p, building_type)
                assert res.unit == u.dB
                assert_in_range(res, C_FLOOR_DB, 200.0, atol=1e-14, label=f"v{version} {building_type} f={f} p={p}")
                assert_continuous(
                    els,
                    res,
                    abs_tol=0.06,
                    rel_tol=0.01,
                    label=f"v{version} {building_type} el-sweep f={f} p={p}",
                )
        # Check continuity right across the |el| slope reversal at el = 0 deg.
        assert_boundary_jump_free(
            lambda el: itu2109.building_entry_loss(10.0, el, 50.0, building_type),
            0.0,
            eps=1e-4,
            abs_tol=1e-3,
            rel_tol=1e-4,
            label=f"v{version} {building_type} el=0",
        )

    assert caught == [], f"Unexpected warnings for v{version} {building_type}: {[str(w.message) for w in caught]}"


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("building_type", BUILDING_TYPES)
def test_dense_probability_sweep_invariants(version: int, building_type: str) -> None:
    """Probit-spaced probability sweep over ~[0.01%, 99.99%] is finite, smooth, and warning-free."""
    itu2109.change_version(version)
    ps = norm.cdf(np.linspace(-3.72, 3.72, 800)) * 100.0

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for f in (0.08, 0.5, 1.0, 10.0, 30.0, 100.0):
            for el in (0.0, 45.0, 90.0):
                res = itu2109.building_entry_loss(f, el, ps, building_type)
                assert res.unit == u.dB
                assert_in_range(res, C_FLOOR_DB, 200.0, atol=1e-14, label=f"v{version} {building_type} f={f} el={el}")
                assert_continuous(
                    ps,
                    res,
                    abs_tol=0.25,
                    rel_tol=0.02,
                    neighbor_ratio=5.0,
                    label=f"v{version} {building_type} p-sweep f={f} el={el}",
                )

    assert caught == [], f"Unexpected warnings for v{version} {building_type}: {[str(w.message) for w in caught]}"


@pytest.mark.parametrize("version", VERSIONS)
def test_randomized_valid_domain_fuzz(version: int) -> None:
    """5,000 randomized valid-domain points stay finite, >= -3 dB, and warning-free."""
    itu2109.change_version(version)
    rng = make_rng(2109010 + version)
    fs = 10.0 ** rng.uniform(np.log10(F_MIN_GHZ), np.log10(F_MAX_GHZ), 5000)
    els = rng.uniform(-90.0, 90.0, 5000)
    ps = norm.cdf(rng.uniform(-4.5, 4.5, 5000)) * 100.0

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for bt in BUILDING_TYPES:
            res = itu2109.building_entry_loss(fs, els, ps, bt)
            assert_in_range(res, C_FLOOR_DB, 250.0, label=f"v{version} {bt} random")

    assert caught == [], f"Unexpected warnings in random fuzz v{version}: {[str(w.message) for w in caught]}"


def test_boundary_continuity_across_domain_edges() -> None:
    """No step discontinuities near domain endpoints f=0.08/1/10/100, el=+-90, p=0.01/1/50/99/99.99."""
    for bt in BUILDING_TYPES:
        for f0 in (0.08, 1.0, 10.0, 100.0):
            assert_boundary_jump_free(
                lambda f, b=bt: itu2109.building_entry_loss(f, 0.0, 50.0, b),
                f0,
                eps=1e-4,
                abs_tol=1e-2,
                rel_tol=1e-3,
                label=f"{bt} f={f0}",
            )
        for el0 in (-90.0, 0.0, 90.0):
            assert_boundary_jump_free(
                lambda e, b=bt: itu2109.building_entry_loss(10.0, e, 50.0, b),
                el0,
                eps=1e-4,
                abs_tol=1e-2,
                rel_tol=1e-3,
                label=f"{bt} el={el0}",
            )
        for p0 in (0.01, 1.0, 50.0, 99.0, 99.99):
            assert_boundary_jump_free(
                lambda p, b=bt: itu2109.building_entry_loss(10.0, 0.0, p, b),
                p0,
                eps=1e-5,
                abs_tol=1e-2,
                rel_tol=1e-3,
                label=f"{bt} p={p0}",
            )


def test_negative_loss_allowed_by_spec_and_bounded_by_c() -> None:
    """P.2109 Eq. (1) + Eq. (4) (C=-3.0 dB) intentionally permits negative BEL at low p.

    Confirm negative values occur in the low-probability tail, approach -3.0 dB
    as p -> 0+, never go below -3.0 dB, and stay strictly positive for p >= 1%.
    """
    fs = np.geomspace(F_MIN_GHZ, F_MAX_GHZ, 400)

    # Low-p negative loss occurs for both building types, strictly above -3.0 dB.
    trad_low = itu2109.building_entry_loss(fs, 0.0, 0.01, "traditional")
    te_low = itu2109.building_entry_loss(fs, 0.0, 0.01, "thermally-efficient")
    assert float(np.min(trad_low.value)) < 0.0
    assert float(np.min(te_low.value)) < 0.0
    assert float(np.min(trad_low.value)) > C_FLOOR_DB
    assert float(np.min(te_low.value)) > C_FLOOR_DB

    # Asymptotic limit as p -> 0+ is C = -3.0 dB (never strictly below -3.0 dB).
    near_zero = itu2109.building_entry_loss(0.08, 0.0, 1e-12, "traditional")
    assert C_FLOOR_DB <= float(near_zero.value) < -2.99

    # For p >= 1.0%, both building types are strictly positive across [0.08, 100] GHz.
    ps_ge_1 = np.geomspace(1.0, 99.99, 100)
    for bt in BUILDING_TYPES:
        vals = itu2109.building_entry_loss(fs[:, None], 0.0, ps_ge_1[None, :], bt)
        assert float(np.min(vals.value)) > 0.0


# ---------------------------------------------------------------------------
# Monotonicity, symmetry, and building-type ordering
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("building_type", BUILDING_TYPES)
def test_strict_monotonicity_in_probability(version: int, building_type: str) -> None:
    """Inside [0.08, 100] GHz, sigma_1 > 0 and sigma_2 > 0 so BEL is non-decreasing in p."""
    itu2109.change_version(version)
    ps = norm.cdf(np.linspace(-4.2, 4.2, 500)) * 100.0
    for f in (0.08, 0.2, 1.0, 10.0, 30.0, 100.0):
        for el in (0.0, 45.0, 90.0):
            res = itu2109.building_entry_loss(f, el, ps, building_type)
            assert_monotone(
                ps,
                res,
                direction="non_decreasing",
                atol=1e-12,
                label=f"v{version} {building_type} f={f} el={el}",
            )


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("building_type", BUILDING_TYPES)
def test_elevation_symmetry_and_monotonicity(version: int, building_type: str) -> None:
    """L_BEL is symmetric in el (incl. -0.0 vs +0.0) and non-decreasing in |el|."""
    itu2109.change_version(version)
    els = np.linspace(0.0, 90.0, 361)
    for f in (0.08, 1.0, 10.0, 100.0):
        for p in (0.01, 1.0, 50.0, 99.0, 99.99):
            pos = itu2109.building_entry_loss(f, els, p, building_type)
            neg = itu2109.building_entry_loss(f, -els, p, building_type)
            np.testing.assert_array_equal(pos.value, neg.value)
            assert_monotone(
                els,
                pos,
                direction="non_decreasing",
                atol=1e-12,
                label=f"v{version} {building_type} el f={f} p={p}",
            )

    pos_zero = itu2109.building_entry_loss(10.0, 0.0, 50.0, building_type)
    neg_zero = itu2109.building_entry_loss(10.0, -0.0, 50.0, building_type)
    assert pos_zero.value == neg_zero.value


def test_frequency_non_monotonicity_matches_p2109_equations() -> None:
    """Document/verify intended non-monotonicity in f from P.2109 Table 1 quadratics & negative x.

    * thermally-efficient median decreases on [0.08, ~2.03] GHz, then increases to 100 GHz.
    * traditional median has a shallow minimum near ~0.31 GHz (because mu_2 decreases with f).
    * traditional at p=0.01% is strictly non-decreasing over [0.08, 100] GHz.
    """
    fs = np.geomspace(F_MIN_GHZ, F_MAX_GHZ, 2000)

    te_50 = itu2109.building_entry_loss(fs, 0.0, 50.0, "thermally-efficient").value
    te_min_idx = int(np.argmin(te_50))
    assert 1.9 < fs[te_min_idx] < 2.2
    assert_monotone(fs[: te_min_idx + 1], te_50[: te_min_idx + 1], direction="non_increasing", atol=1e-9)
    assert_monotone(fs[te_min_idx:], te_50[te_min_idx:], direction="non_decreasing", atol=1e-9)

    trad_50 = itu2109.building_entry_loss(fs, 0.0, 50.0, "traditional").value
    trad_min_idx = int(np.argmin(trad_50))
    assert 0.28 < fs[trad_min_idx] < 0.35
    assert_monotone(fs[: trad_min_idx + 1], trad_50[: trad_min_idx + 1], direction="non_increasing", atol=1e-9)
    assert_monotone(fs[trad_min_idx:], trad_50[trad_min_idx:], direction="non_decreasing", atol=1e-9)

    trad_001 = itu2109.building_entry_loss(fs, 0.0, 0.01, "traditional").value
    assert_monotone(fs, trad_001, direction="non_decreasing", atol=1e-9)


def test_building_type_ordering_and_low_probability_crossover() -> None:
    """TE > traditional for all p >= 0.1%, while P.2109 Table 1 crosses over at extreme low p.

    Because sigma_1(TE) > sigma_1(traditional), sufficiently negative F^-1(P)
    causes TE to dip slightly below traditional at very low p (and sooner at high el).
    """
    fs = np.geomspace(F_MIN_GHZ, F_MAX_GHZ, 200)
    ps_main = np.geomspace(0.1, 99.99, 200)

    for el in (0.0, 30.0, 60.0, 90.0):
        trad = itu2109.building_entry_loss(fs[:, None], el, ps_main[None, :], "traditional").value
        te = itu2109.building_entry_loss(fs[:, None], el, ps_main[None, :], "thermally-efficient").value
        assert float(np.min(te - trad)) > 0.0

    # Documented P.2109 Table 1 crossover at very low p:
    trad_low_el0 = itu2109.building_entry_loss(1.0, 0.0, 0.001, "traditional").value
    te_low_el0 = itu2109.building_entry_loss(1.0, 0.0, 0.001, "thermally-efficient").value
    assert te_low_el0 < trad_low_el0

    trad_low_el90 = itu2109.building_entry_loss(2.8, 90.0, 0.01, "traditional").value
    te_low_el90 = itu2109.building_entry_loss(2.8, 90.0, 0.01, "thermally-efficient").value
    assert te_low_el90 < trad_low_el90


# ---------------------------------------------------------------------------
# Scalar vs array consistency, broadcasting, dtypes, and aliases
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
def test_scalar_matches_array_and_broadcasting(version: int) -> None:
    """Scalar calls agree with 1-D, 2-D, and 3-D broadcasted array evaluations."""
    itu2109.change_version(version)
    rng = make_rng(2109020 + version)

    fs = 10.0 ** rng.uniform(np.log10(F_MIN_GHZ), np.log10(F_MAX_GHZ), 200)
    els = rng.uniform(-90.0, 90.0, 200)
    ps = norm.cdf(rng.uniform(-3.72, 3.72, 200)) * 100.0

    for bt in BUILDING_TYPES:
        arr_1d = itu2109.building_entry_loss(fs, els, ps, bt)
        assert arr_1d.shape == (200,)
        for idx in range(0, 200, 10):
            s = itu2109.building_entry_loss(float(fs[idx]), float(els[idx]), float(ps[idx]), bt)
            assert_scalar_matches_array(s, arr_1d, index=idx, rtol=1e-12, atol=1e-12, label=f"v{version} {bt} 1D[{idx}]")

    # 3-D broadcast: (2, 1, 1) x (1, 3, 1) x (1, 1, 4) -> (2, 3, 4)
    f3 = np.array([0.5, 28.0])[:, None, None]
    e3 = np.array([-30.0, 0.0, 60.0])[None, :, None]
    p3 = np.array([0.1, 10.0, 50.0, 99.0])[None, None, :]
    arr_3d = itu2109.building_entry_loss(f3, e3, p3, "traditional")
    assert arr_3d.shape == (2, 3, 4)
    assert arr_3d.unit == u.dB
    s_corner = itu2109.building_entry_loss(28.0, 60.0, 99.0, "traditional")
    assert_scalar_matches_array(s_corner, arr_3d, index=(1, 2, 3), rtol=1e-12, atol=1e-12, label=f"v{version} 3D")


def test_input_types_defaults_and_empty_arrays() -> None:
    """Verify defaults, numeric dtypes, sequences, empty arrays, and incompatible shapes."""
    # Default arguments match explicit el=0.0, p=50.0, building_type='traditional'.
    assert itu2109.building_entry_loss(10.0) == itu2109.building_entry_loss(10.0, 0.0, 50.0, "traditional")

    ref = itu2109.building_entry_loss(10.0, 0.0, 50.0, "traditional").value
    for f_in in (10, 10.0, np.float16(10.0), np.float32(10.0), np.float64(10.0), Decimal("10.0")):
        got = itu2109.building_entry_loss(f_in, 0.0, 50.0, "traditional")
        assert got.unit == u.dB
        np.testing.assert_allclose(got.value, ref, rtol=1e-12, atol=1e-12)

    frac_ref = itu2109.building_entry_loss(0.5, 0.0, 50.0, "traditional").value
    np.testing.assert_allclose(itu2109.building_entry_loss(Fraction(1, 2), 0.0, 50.0).value, frac_ref, rtol=1e-12)

    # Multi-element lists, tuples, object arrays, and int32 arrays work cleanly.
    res_list = itu2109.building_entry_loss([10.0, 20.0], 0.0, 50.0)
    res_tuple = itu2109.building_entry_loss((10.0, 20.0), 0.0, 50.0)
    res_obj = itu2109.building_entry_loss(np.array([10.0, 20.0], dtype=object), 0.0, 50.0)
    np.testing.assert_allclose(res_list.value, res_tuple.value, rtol=1e-12)
    np.testing.assert_allclose(res_list.value, res_obj.value, rtol=1e-12)

    res_int = itu2109.building_entry_loss(10.0, 0.0, np.array([10, 50, 90], dtype=np.int32))
    assert res_int.shape == (3,)
    assert_all_finite(res_int)

    # Empty sequences/arrays return empty Quantity in dB.
    for empty in ([], np.array([])):
        r_empty = itu2109.building_entry_loss(empty, 0.0, 50.0)
        assert r_empty.unit == u.dB
        assert r_empty.size == 0

    # Mixed numpy scalar with list still computes full array.
    mixed = itu2109.building_entry_loss(np.float64(10.0), [0.0, 30.0], 50.0)
    assert mixed.shape == (2,)
    assert_all_finite(mixed)

    # Incompatible shapes raise ValueError.
    with pytest.raises(ValueError, match="broadcast"):
        itu2109.building_entry_loss(np.array([10.0, 20.0]), np.array([0.0, 30.0, 60.0]), 50.0)

    # Complex frequency fails conversion.
    with pytest.raises(TypeError):
        itu2109.building_entry_loss(10.0 + 0.0j, 0.0, 50.0)


@pytest.mark.parametrize(
    ("alias", "canonical"),
    [
        ("traditional", "traditional"),
        ("trad", "traditional"),
        ("  TRAD  ", "traditional"),
        ("traditional\n", "traditional"),
        ("thermally-efficient", "thermally-efficient"),
        ("thermally_efficient", "thermally-efficient"),
        ("thermally efficient", "thermally-efficient"),
        ("  THERMALLY_EFFICIENT  ", "thermally-efficient"),
        ("te", "thermally-efficient"),
        ("TE", "thermally-efficient"),
    ],
)
def test_building_type_aliases(alias: str, canonical: str) -> None:
    """All documented building_type aliases resolve case-insensitively with whitespace stripped."""
    assert itu2109.building_entry_loss(10.0, 15.0, 50.0, alias) == itu2109.building_entry_loss(10.0, 15.0, 50.0, canonical)


@pytest.mark.parametrize("bad_type", [None, 123, 1.5, b"traditional", ["traditional"]])
def test_invalid_building_type_raises_type_error(bad_type: Any) -> None:
    """Non-string building_type raises TypeError."""
    with pytest.raises(TypeError, match="Invalid building_type"):
        itu2109.building_entry_loss(10.0, 0.0, 50.0, bad_type)


@pytest.mark.parametrize("bad_name", ["", "   ", "modern", "insulated", "trad_eff"])
def test_unknown_building_type_raises_value_error(bad_name: str) -> None:
    """Unrecognized building_type strings raise ValueError."""
    with pytest.raises(ValueError, match="Invalid building_type"):
        itu2109.building_entry_loss(10.0, 0.0, 50.0, bad_name)


# ---------------------------------------------------------------------------
# Astropy unit conversions and overflow-safe extreme values
# ---------------------------------------------------------------------------


def test_astropy_unit_conversions() -> None:
    """Equivalent frequency, elevation, and probability units produce identical results."""
    base = itu2109.building_entry_loss(10.0, 30.0, 50.0, "traditional")

    # Frequency equivalents
    for f_q in (10.0 * u.GHz, 10_000.0 * u.MHz, 1e7 * u.kHz, 1e10 * u.Hz, 0.01 * u.THz):
        np.testing.assert_allclose(itu2109.building_entry_loss(f_q, 30.0, 50.0).value, base.value, rtol=1e-12)

    # Elevation equivalents
    for el_q in (30.0 * u.deg, (np.pi / 6.0) * u.rad, 1800.0 * u.arcmin, 108_000.0 * u.arcsec):
        np.testing.assert_allclose(itu2109.building_entry_loss(10.0, el_q, 50.0).value, base.value, rtol=1e-12)

    # Probability equivalents: u.pct, u.percent, u.one, u.dimensionless_unscaled
    for p_q in (50.0 * u.pct, 50.0 * u.percent, 0.5 * u.one, 0.5 * u.dimensionless_unscaled):
        np.testing.assert_allclose(itu2109.building_entry_loss(10.0, 30.0, p_q).value, base.value, rtol=1e-12)

    # Bare float 0.5 means 0.5%, distinct from 0.5 * u.one (50%).
    bare_half_pct = itu2109.building_entry_loss(10.0, 30.0, 0.5)
    assert bare_half_pct.value < base.value - 10.0

    # Mixed Quantity and bare values in sequences.
    mixed_p = itu2109.building_entry_loss(10.0, 30.0, [0.5 * u.one, 50.0 * u.pct, 50.0])
    np.testing.assert_allclose(mixed_p.value, [base.value] * 3, rtol=1e-12)

    mixed_f = itu2109.building_entry_loss([10.0 * u.GHz, 10_000.0 * u.MHz], 30.0, 50.0)
    np.testing.assert_allclose(mixed_f.value, [base.value] * 2, rtol=1e-12)

    # Array Quantity with dimensionless unit.
    arr_one = itu2109.building_entry_loss(10.0, 30.0, np.array([0.1, 0.5, 0.9]) * u.one)
    arr_pct = itu2109.building_entry_loss(10.0, 30.0, np.array([10.0, 50.0, 90.0]) * u.pct)
    np.testing.assert_allclose(arr_one.value, arr_pct.value, rtol=1e-12)


@pytest.mark.parametrize(
    ("kwargs",),
    [
        ({"f": 0.03 * u.m, "el": 0.0, "p": 50.0},),
        ({"f": 10.0, "el": 30.0 * u.m, "p": 50.0},),
        ({"f": 10.0, "el": 0.0, "p": 50.0 * u.dB},),
        ({"f": 10.0, "el": 0.0, "p": 50.0 * u.m},),
        ({"f": 10.0, "el": 0.0, "p": 50.0 * u.s},),
    ],
)
def test_incompatible_units_raise(kwargs: dict[str, Any]) -> None:
    """Incompatible Astropy units raise UnitConversionError."""
    with pytest.raises(u.UnitConversionError):
        itu2109.building_entry_loss(**kwargs)


def test_overflow_safe_extreme_valid_inputs() -> None:
    """Log-sum-exp formulation avoids overflow for extreme finite f, el, and p strictly in (0, 100)."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")

        # Extreme positive finite elevation angles (no 10**(0.1*A) overflow).
        for el in (1e3, 1e6, 1e100, 1e300, 1e308):
            res = itu2109.building_entry_loss(10.0, el, 50.0, "traditional")
            assert_all_finite(res, label=f"el={el}")

        # Extreme positive finite frequencies.
        for f in (5e-324, 1e-300, 1e155, 1e300, 1e308):
            res = itu2109.building_entry_loss(f, 0.0, 50.0, "traditional")
            assert_all_finite(res, label=f"f={f}")

        # Probabilities at the innermost float64 neighbours of 0% and 100%.
        for p in (np.nextafter(0.0, 1.0), 1e-300, 1e-16, np.nextafter(100.0, 0.0)):
            res = itu2109.building_entry_loss(10.0, 0.0, p, "traditional")
            assert_all_finite(res, label=f"p={p!r}")
            # 10.0 * (0.1 * -3.0) evaluates to -3.0000000000000004 in IEEE 754 float64.
            assert float(res.value) >= C_FLOOR_DB - 1e-14

        # Same with u.one near 0 and 1.
        assert_all_finite(itu2109.building_entry_loss(10.0, 0.0, np.nextafter(0.0, 1.0) * u.one))
        assert_all_finite(itu2109.building_entry_loss(10.0, 0.0, np.nextafter(1.0, 0.0) * u.one))

        # Extreme combination: very high f + el + p near 100%.
        res_combo = itu2109.building_entry_loss(100.0, 90.0, np.nextafter(100.0, 0.0), "thermally-efficient")
        assert_all_finite(res_combo, label="extreme combo")

    assert caught == [], f"Unexpected warnings for extreme valid inputs: {[str(w.message) for w in caught]}"


# ---------------------------------------------------------------------------
# Out-of-range probability validation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_p",
    [
        0.0,
        -0.0,
        100.0,
        -5.0,
        105.0,
        -np.inf,
        np.inf,
        0.0 * u.pct,
        100.0 * u.pct,
        0.0 * u.one,
        1.0 * u.one,
        -0.01 * u.one,
        1.01 * u.one,
        50.0 * u.one,
        [10.0, 0.0],
        [10.0, 100.0],
        np.array([-1.0, 50.0]),
        np.array([50.0, 100.0]),
    ],
)
def test_invalid_probability_raises_value_error(bad_p: Any) -> None:
    """Out-of-range or infinite probabilities raise ValueError."""
    with pytest.raises(ValueError, match="strictly between 0 and 100"):
        itu2109.building_entry_loss(10.0, 0.0, bad_p)


# ---------------------------------------------------------------------------
# Confirmed real bugs / validation defects (strict xfail)
# ---------------------------------------------------------------------------


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu2109.py line 81: `(p <= 0.0) | (p >= 100.0)` evaluates to False for NaN, "
        "so NaN probabilities silently bypass validation and return NaN dB instead of raising ValueError."
    ),
    strict=True,
)
@pytest.mark.parametrize("bad_p", [np.nan, [np.nan, 50.0], np.nan * u.pct, np.nan * u.one])
def test_nan_probability_bypasses_validation_xfail(bad_p: Any) -> None:
    """NaN probability should raise ValueError rather than silently returning NaN dB."""
    with pytest.raises(ValueError):
        itu2109.building_entry_loss(10.0, 0.0, bad_p)


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu2109.py / utils.py: prepare_quantity(None, ...) returns None and "
        "np.asarray(None, dtype=float) coerces it to NaN, so None inputs silently return NaN dB "
        "(and p=None bypasses the 0 < p < 100 check) instead of raising TypeError or ValueError."
    ),
    strict=True,
)
@pytest.mark.parametrize("arg_name", ["f", "el", "p"])
def test_none_input_returns_nan_xfail(arg_name: str) -> None:
    """Passing None for f, el, or p should raise TypeError/ValueError, not return NaN dB."""
    kwargs: dict[str, Any] = {"f": 10.0, "el": 0.0, "p": 50.0}
    kwargs[arg_name] = None
    with pytest.raises((TypeError, ValueError)):
        itu2109.building_entry_loss(**kwargs)


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu2109.py: no validation for f <= 0 or non-finite f; "
        "f=0, -0, -1, inf, -inf emit RuntimeWarning(s) and return NaN dB, and f=nan silently returns NaN dB."
    ),
    strict=True,
)
@pytest.mark.parametrize("bad_f", [0.0, -0.0, -1.0, np.nan, np.inf, -np.inf])
def test_non_positive_or_non_finite_frequency_unvalidated_xfail(bad_f: float) -> None:
    """Non-positive or non-finite frequencies should raise ValueError rather than returning NaN dB."""
    with pytest.raises(ValueError):
        itu2109.building_entry_loss(bad_f, 0.0, 50.0)


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu2109.py: no validation for non-finite el; el=+-inf produces inf - inf = NaN "
        "in the log-sum-exp shift with a RuntimeWarning, and el=nan silently returns NaN dB."
    ),
    strict=True,
)
@pytest.mark.parametrize("bad_el", [np.nan, np.inf, -np.inf])
def test_non_finite_elevation_returns_nan_xfail(bad_el: float) -> None:
    """Non-finite elevation angles should raise ValueError rather than returning NaN dB."""
    with pytest.raises(ValueError):
        itu2109.building_entry_loss(10.0, bad_el, 50.0)


@pytest.mark.xfail(
    reason=(
        "Confirmed model extrapolation bug in itu2109.py: sigma_1 = u + v*log10(f) and "
        "sigma_2 = y + z*log10(f) are unclamped. For f > 177.83 GHz (traditional, sigma_2 < 0) "
        "or f < 2.8e-4 GHz (TE, sigma_1 < 0) / f < 1.58e-5 GHz (traditional, sigma_1 < 0), "
        "L_BEL becomes non-monotone in probability p."
    ),
    strict=True,
)
@pytest.mark.parametrize(
    ("f_ghz", "building_type"),
    [
        (500.0, "traditional"),
        (1e-5, "traditional"),
        (1e-4, "thermally-efficient"),
    ],
)
def test_extrapolated_frequency_non_monotone_in_p_xfail(f_ghz: float, building_type: str) -> None:
    """Extrapolated frequencies with negative sigma_1 or sigma_2 violate CDF monotonicity in p."""
    ps = np.geomspace(1e-6, 100.0 - 1e-6, 4000)
    res = itu2109.building_entry_loss(f_ghz, 0.0, ps, building_type)
    assert_monotone(ps, res, direction="non_decreasing", atol=1e-9, label=f"{building_type} f={f_ghz}")


@pytest.mark.xfail(
    reason=(
        "Confirmed shared utils bug (itur/utils.py:prepare_output_array): squeezing singleton dimensions "
        "collapses a size-1 list or 1-D array input into a 0-D scalar np.float64 inside Quantity."
    ),
    strict=True,
)
@pytest.mark.parametrize(
    ("f_in", "el_in", "p_in"),
    [
        ([10.0], 0.0, 50.0),
        (10.0, [30.0], 50.0),
        (10.0, 0.0, [50.0]),
        (np.array([10.0]), 0.0, 50.0),
    ],
)
def test_size_one_sequence_squeezed_to_scalar_xfail(f_in: Any, el_in: Any, p_in: Any) -> None:
    """A size-1 list or 1-D array input should preserve shape (1,) rather than squeezing to ()."""
    res = itu2109.building_entry_loss(f_in, el_in, p_in)
    assert res.shape == (1,)


@pytest.mark.xfail(
    reason=(
        "Confirmed minor validation bug in itu2109.py __ITU2109__.__init__: equality checks "
        "`version == 2/1/0` accept bools (False -> 0, True -> 1) and floats (2.0 -> 2)."
    ),
    strict=True,
)
@pytest.mark.parametrize("bad_version", [False, True, 0.0, 1.0, 2.0])
def test_change_version_rejects_bool_and_float_xfail(bad_version: Any) -> None:
    """change_version should reject bool and float arguments rather than silently coercing them."""
    with pytest.raises((TypeError, ValueError)):
        itu2109.change_version(bad_version)
