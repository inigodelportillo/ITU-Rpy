"""Aggressive deterministic fuzz tests for ``itur.models.itu2108``.

Covers all Recommendation ITU-R P.2108 versions (0, 1, 2) and all public
model functions: ``clutter_loss_height_gain``, ``clutter_loss_terrestrial``,
``los_probability``, ``fresnel_clearance_probability``, and
``clutter_loss_earth_space``.

Confirmed implementation bugs are tracked with
``@pytest.mark.xfail(reason="...", strict=True)`` so CI stays green while
detecting when each issue is fixed. Spec-inherent mathematical quirks (such
as negative tail losses, the Eq. (1/2a) 0.00285 dB offset at ``h = R``, and
Table 6 discrete scenario steps) are documented and verified directly.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu2108

from .fuzz_utils import (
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

VERSIONS = [0, 1, 2]
CLUTTER_CODES = [1, 2, 3, 4, 5]
CLUTTER_DEFAULT_R = {1: 10.0, 2: 10.0, 3: 10.0, 4: 15.0, 5: 20.0}
HM_SCENARIOS = [5.0, 15.0, 25.0]


@pytest.fixture(autouse=True)
def _restore_default_version():
    """Restore default ITU-R P.2108 version (2) after each test."""
    yield
    itu2108.change_version(2)


# ---------------------------------------------------------------------------
# Version management and cross-version consistency
# ---------------------------------------------------------------------------


def test_version_switching_and_invalid_version() -> None:
    for v in VERSIONS:
        itu2108.change_version(v)
        assert itu2108.get_version() == v

    for bad_v in (-1, 3, 99, "2", None):
        with pytest.raises(ValueError, match="not implemented"):
            itu2108.change_version(bad_v)  # type: ignore[arg-type]


@pytest.mark.parametrize("version", [0, 1])
def test_v2_only_functions_raise_not_implemented_on_legacy(version: int) -> None:
    itu2108.change_version(version)
    with pytest.raises(NotImplementedError):
        itu2108.los_probability(30.0, 1.5, 15.0)
    with pytest.raises(NotImplementedError):
        itu2108.fresnel_clearance_probability(10.0, 30.0, 1.5, 15.0)


def test_cross_version_shared_implementations() -> None:
    """Verify documented equivalence across versions sharing model clauses."""
    # height gain (§3.1) is identical across v0, v1, v2.
    hg_results = []
    for v in VERSIONS:
        itu2108.change_version(v)
        hg_results.append(to_float_array(itu2108.clutter_loss_height_gain([0.1, 0.9, 2.5], [1.5, 5.0, 12.0], "urban")))
    np.testing.assert_array_equal(hg_results[0], hg_results[1])
    np.testing.assert_array_equal(hg_results[1], hg_results[2])

    # terrestrial (§3.2) is identical between v1 and v2, differs from v0.
    terr = {}
    for v in VERSIONS:
        itu2108.change_version(v)
        terr[v] = to_float_array(itu2108.clutter_loss_terrestrial([2.0, 10.0, 60.0], [0.5, 2.0, 10.0], 50.0))
    np.testing.assert_array_equal(terr[1], terr[2])
    assert not np.allclose(terr[0], terr[1])

    # Earth-space (§3.3) is identical between v0 and v1, ignores h and h_m.
    es_legacy = []
    for v in (0, 1):
        itu2108.change_version(v)
        a = to_float_array(itu2108.clutter_loss_earth_space([10.0, 30.0], [10.0, 60.0], 50.0, h=1.0, h_m=5.0))
        b = to_float_array(itu2108.clutter_loss_earth_space([10.0, 30.0], [10.0, 60.0], 50.0, h=50.0, h_m=25.0))
        np.testing.assert_array_equal(a, b)
        es_legacy.append(a)
    np.testing.assert_array_equal(es_legacy[0], es_legacy[1])


# ---------------------------------------------------------------------------
# Height-gain terminal correction model (§3.1, all versions)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
def test_height_gain_dense_sweep_invariants(version: int) -> None:
    """Height gain is finite, non-negative, smooth, monotone in f and h, warning-free."""
    itu2108.change_version(version)
    fs = np.geomspace(0.03, 3.0, 25)
    hs = np.linspace(0.05, 25.0, 250)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for ct in CLUTTER_CODES:
            res = itu2108.clutter_loss_height_gain(fs[:, None], hs[None, :], clutter_type=ct)
            assert res.unit == u.dB
            arr = assert_all_finite(res, label=f"v{version} hg ct={ct}")
            assert_non_negative(arr, label=f"v{version} hg ct={ct}")

            # Monotone non-increasing in h for each frequency.
            for i in range(fs.size):
                assert_monotone(
                    hs,
                    arr[i, :],
                    direction="non_increasing",
                    atol=1e-9,
                    label=f"v{version} hg ct={ct} f={fs[i]:.3f}",
                )
            # Monotone non-decreasing in f for each height.
            for j in (0, 25, 75, 150, 249):
                assert_monotone(
                    fs,
                    arr[:, j],
                    direction="non_decreasing",
                    atol=1e-9,
                    label=f"v{version} hg ct={ct} h={hs[j]:.2f}",
                )

            # Continuous across h = R (note P.2108 Eq. 1/2a has a 0.00285 dB rounding step).
            r_def = CLUTTER_DEFAULT_R[ct]
            assert_boundary_jump_free(
                lambda h, c=ct: itu2108.clutter_loss_height_gain(1.0, h, clutter_type=c),
                r_def,
                eps=1e-4,
                abs_tol=0.005,
                rel_tol=0.01,
                label=f"v{version} hg h=R ct={ct}",
            )
            # Strictly 0 for h >= R.
            assert_all_finite(itu2108.clutter_loss_height_gain(fs, r_def, clutter_type=ct))
            np.testing.assert_array_equal(
                to_float_array(itu2108.clutter_loss_height_gain(fs, r_def + np.array([0.0, 0.5, 50.0])[:, None], ct)),
                0.0,
            )

    assert caught == [], f"Unexpected warnings in v{version} height_gain: {[str(w.message) for w in caught]}"


def test_height_gain_clutter_type_aliases_and_validation() -> None:
    """All Table 3 string aliases resolve consistently; invalid types/values raise."""
    alias_groups = {
        1: ("water", "water/sea", "sea", "  SEA  "),
        2: ("open", "rural", "open/rural"),
        3: ("suburban", "SUBURBAN"),
        4: ("urban", "trees", "forest", "urban/trees/forest"),
        5: ("dense_urban", "dense urban", "  Dense Urban "),
    }
    for code, aliases in alias_groups.items():
        ref = to_float_array(itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=code))
        np.testing.assert_array_equal(
            to_float_array(itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=np.int64(code))),
            ref,
        )
        np.testing.assert_array_equal(
            to_float_array(itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=code, R=CLUTTER_DEFAULT_R[code])),
            ref,
        )
        for alias in aliases:
            got = to_float_array(itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=alias))
            np.testing.assert_array_equal(got, ref)

    for bad_type in (True, False, 3.0, None, []):
        with pytest.raises(TypeError, match="Invalid clutter_type"):
            itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=bad_type)  # type: ignore[arg-type]

    for bad_val in (0, 6, -1, "", "bogus"):
        with pytest.raises(ValueError, match="Invalid clutter_type"):
            itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=bad_val)


def test_height_gain_edge_and_offset_spec_behavior() -> None:
    """Verify exact Eq. (1/2a) boundary offset and degenerate/invalid edge cases."""
    # P.2108 Eq. (1/2a): J(0) - 6.03 ≈ +0.0028522 dB (tiny spec-inherent step at h = R-).
    just_below = float(to_float_array(itu2108.clutter_loss_height_gain(1.0, 10.0 - 1e-9, clutter_type=3)))
    at_r = float(to_float_array(itu2108.clutter_loss_height_gain(1.0, 10.0, clutter_type=3)))
    assert np.isclose(just_below, 0.0028522, atol=1e-5)
    assert at_r == 0.0

    # Eq. (2b) log singularity as h -> 0+ and NaN for h < 0.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        assert np.isposinf(float(to_float_array(itu2108.clutter_loss_height_gain(1.0, 0.0, clutter_type=1))))
        assert np.isnan(float(to_float_array(itu2108.clutter_loss_height_gain(1.0, -1.0, clutter_type=1))))
        assert np.isneginf(float(to_float_array(itu2108.clutter_loss_height_gain(0.0, 5.0, clutter_type=1))))
        assert np.isnan(float(to_float_array(itu2108.clutter_loss_height_gain(-1.0, 5.0, clutter_type=3))))
        assert np.isnan(float(to_float_array(itu2108.clutter_loss_height_gain(np.nan, 5.0, clutter_type=3))))
        assert np.isnan(float(to_float_array(itu2108.clutter_loss_height_gain(None, 5.0, clutter_type=3))))  # type: ignore[arg-type]
        assert np.isposinf(float(to_float_array(itu2108.clutter_loss_height_gain(np.inf, 5.0, clutter_type=3))))

    # Eq. (2e) arctan2 handles w_s = 0 and w_s = inf cleanly without NaN.
    assert np.isfinite(float(to_float_array(itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=3, w_s=0.0))))
    assert np.isclose(
        float(to_float_array(itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=3, w_s=np.inf))),
        0.0028522,
        atol=1e-5,
    )
    assert np.isnan(float(to_float_array(itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=3, w_s=np.nan))))
    # R <= 0 yields h >= R -> 0 dB.
    assert float(to_float_array(itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=1, R=0.0))) == 0.0
    assert float(to_float_array(itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type=3, R=-5.0))) == 0.0


# ---------------------------------------------------------------------------
# Terrestrial statistical clutter loss model (§3.2, all versions)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
def test_terrestrial_dense_sweep_invariants(version: int) -> None:
    """Terrestrial clutter loss is finite, smooth across d = 2 km, monotone in p."""
    itu2108.change_version(version)
    f_min = 2.0 if version == 0 else 0.5
    fs = np.geomspace(f_min, 67.0, 35)
    ds = np.geomspace(0.25, 100.0, 120)
    ps = np.array([1e-4, 0.01, 0.1, 1.0, 5.0, 25.0, 50.0, 75.0, 95.0, 99.0, 99.9, 99.99])

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = itu2108.clutter_loss_terrestrial(fs[:, None, None], ds[None, :, None], ps[None, None, :])
        assert res.unit == u.dB
        arr = assert_all_finite(res, label=f"v{version} terr")

        # Strict monotonicity in p across entire (f, d) grid.
        for i in range(0, fs.size, 5):
            for j in (0, 20, 60, 119):
                assert_monotone(
                    ps,
                    arr[i, j, :],
                    direction="non_decreasing",
                    atol=1e-9,
                    label=f"v{version} terr vs p f={fs[i]:.2f} d={ds[j]:.2f}",
                )

        # Continuity in d across the 2 km cap boundary (v1/v2) and full curve.
        for f in (f_min, 10.0, 67.0):
            for p in (0.1, 10.0, 50.0, 90.0, 99.9):
                assert_boundary_jump_free(
                    lambda d, fv=f, pv=p: itu2108.clutter_loss_terrestrial(fv, d, pv),
                    2.0,
                    eps=1e-3,
                    abs_tol=0.02,
                    rel_tol=0.01,
                    label=f"v{version} terr d=2km f={f} p={p}",
                )
            y_d = itu2108.clutter_loss_terrestrial(f, ds, 50.0)
            assert_continuous(ds, y_d, abs_tol=1.0, rel_tol=0.05, label=f"v{version} terr d curve f={f}")

        # Median (p = 50%) is monotone non-decreasing in f and d.
        y_med = itu2108.clutter_loss_terrestrial(fs[:, None], ds[None, :], 50.0)
        for j in (0, 30, 60, 119):
            assert_monotone(fs, y_med[:, j], direction="non_decreasing", atol=1e-9, label=f"v{version} terr med vs f")
        for i in range(0, fs.size, 7):
            assert_monotone(ds, y_med[i, :], direction="non_decreasing", atol=1e-9, label=f"v{version} terr med vs d")
            if version >= 1:
                # For p = 50%, d >= 2 km is strictly capped at d = 2 km value.
                v_at_2 = float(to_float_array(itu2108.clutter_loss_terrestrial(fs[i], 2.0, 50.0)))
                v_beyond = to_float_array(itu2108.clutter_loss_terrestrial(fs[i], [2.0, 5.0, 50.0], 50.0))
                np.testing.assert_allclose(v_beyond, v_at_2, rtol=0.0, atol=1e-12)

    assert caught == [], f"Unexpected warnings in v{version} terrestrial: {[str(w.message) for w in caught]}"


def test_terrestrial_spec_tail_quirks() -> None:
    """Document spec-inherent negative tail loss and v1/v2 sigma_cb non-monotonicity."""
    # Negative loss at very small p is inherent to -sigma * Q^-1(p/100).
    for v, f_lo in ((0, 2.0), (1, 0.5), (2, 0.5)):
        itu2108.change_version(v)
        assert float(to_float_array(itu2108.clutter_loss_terrestrial(f_lo, 0.25, 1e-4))) < -5.0

    # P.2108-1/-2 Eqs. (3)-(6): shrinking sigma_cb makes L_ctt slightly decrease past d = 2 km at high p.
    for v in (1, 2):
        itu2108.change_version(v)
        l_2 = float(to_float_array(itu2108.clutter_loss_terrestrial(10.0, 2.0, 99.99)))
        l_20 = float(to_float_array(itu2108.clutter_loss_terrestrial(10.0, 20.0, 99.99)))
        assert l_20 < l_2  # ~47.793 vs 47.856 dB

        # At very low p and short d, L_ctt can also decrease with f (e.g. -5.04 -> -5.25 dB).
        l_f_lo = float(to_float_array(itu2108.clutter_loss_terrestrial(0.5, 0.35, 1e-4)))
        l_f_hi = float(to_float_array(itu2108.clutter_loss_terrestrial(1.0, 0.35, 1e-4)))
        assert l_f_hi < l_f_lo


@pytest.mark.parametrize("version", [1, 2])
@pytest.mark.xfail(
    reason="v1/v2 terrestrial clutter_loss_terrestrial returns NaN instead of -inf at d=0 and f=0 due to inf/inf in sigma_cb",
    strict=True,
)
def test_terrestrial_zero_distance_and_frequency_no_nan_bug(version: int) -> None:
    """v1/v2 should not turn lim(d->0+) = -inf / lim(f->0+) = -inf into NaN via inf/inf."""
    itu2108.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        vd = float(to_float_array(itu2108.clutter_loss_terrestrial(10.0, 0.0, 50.0)))
        vf = float(to_float_array(itu2108.clutter_loss_terrestrial(0.0, 1.0, 50.0)))
    assert not np.isnan(vd) and not np.isnan(vf)


@pytest.mark.parametrize("version", VERSIONS)
def test_terrestrial_edge_inputs(version: int) -> None:
    """Check p=0/100, out-of-range p, NaN, Inf, None on terrestrial model."""
    itu2108.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        assert np.isneginf(float(to_float_array(itu2108.clutter_loss_terrestrial(10.0, 1.0, 0.0))))
        assert np.isposinf(float(to_float_array(itu2108.clutter_loss_terrestrial(10.0, 1.0, 100.0))))
        for bad_p in (-1.0, 101.0, np.nan, None):
            assert np.isnan(float(to_float_array(itu2108.clutter_loss_terrestrial(10.0, 1.0, bad_p))))  # type: ignore[arg-type]
        if version == 0:
            assert np.isneginf(float(to_float_array(itu2108.clutter_loss_terrestrial(0.0, 1.0, 50.0))))
            assert np.isneginf(float(to_float_array(itu2108.clutter_loss_terrestrial(10.0, 0.0, 50.0))))


# ---------------------------------------------------------------------------
# Earth-space statistical clutter loss model (§3.3, v0 & v1)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [0, 1])
def test_earth_space_legacy_dense_sweep(version: int) -> None:
    """v0/v1 Earth-space loss is finite, smooth, monotone in f and p, warning-free."""
    itu2108.change_version(version)
    fs = np.geomspace(10.0, 100.0, 25)
    els = np.linspace(0.0, 90.0, 91)
    ps = np.array([1e-4, 0.01, 0.1, 1.0, 10.0, 50.0, 90.0, 99.0, 99.9, 99.99])

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = itu2108.clutter_loss_earth_space(fs[:, None, None], els[None, :, None], ps[None, None, :])
        assert res.unit == u.dB
        arr = assert_all_finite(res, label=f"v{version} es")

        for i in (0, 12, 24):
            for j in (0, 15, 45, 90):
                assert_monotone(
                    ps,
                    arr[i, j, :],
                    direction="non_decreasing",
                    atol=1e-9,
                    label=f"v{version} es vs p f={fs[i]:.1f} el={els[j]}",
                )
        for j in (0, 15, 45, 89):
            for k in (0, 5, 9):
                assert_monotone(
                    fs,
                    arr[:, j, k],
                    direction="non_decreasing",
                    atol=1e-9,
                    label=f"v{version} es vs f el={els[j]} p={ps[k]}",
                )
        # Smooth/continuous across el in [0, 90] (steep smooth slope near el = 0 from cot).
        assert_continuous(els, arr[12, :, 5], abs_tol=2.0, rel_tol=0.1, neighbor_ratio=3.0, label=f"v{version} es vs el p=50")
        assert float(to_float_array(itu2108.clutter_loss_earth_space(30.0, 90.0, 50.0))) == 0.0
        # For p >= 50%, non-increasing over el in [0, 88 deg]; near zenith base < 1 bends slightly upward
        # toward -0.6 * Q^-1(p/100) (inherent to P.2108-0 Eq. 6 / P.2108-1 Eq. 7, see Fig. 2).
        for i in (0, 12, 24):
            for k in (5, 8):
                assert_monotone(
                    els[:89],
                    arr[i, :89, k],
                    direction="non_increasing",
                    atol=1e-9,
                    label=f"v{version} es vs el f={fs[i]:.1f} p={ps[k]}",
                )
        # At low p (e.g. p = 1%), base < 1 turnaround begins by el = 75 deg.
        assert arr[0, 90, 3] > arr[0, 75, 3]

    assert caught == [], f"Unexpected warnings in v{version} earth_space: {[str(w.message) for w in caught]}"


@pytest.mark.parametrize("version", [0, 1])
def test_earth_space_legacy_edge_inputs(version: int) -> None:
    itu2108.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        assert np.isneginf(float(to_float_array(itu2108.clutter_loss_earth_space(30.0, 30.0, 0.0))))
        assert np.isposinf(float(to_float_array(itu2108.clutter_loss_earth_space(30.0, 30.0, 100.0))))
        assert np.isnan(float(to_float_array(itu2108.clutter_loss_earth_space(30.0, 30.0, -1.0))))
        assert np.isnan(float(to_float_array(itu2108.clutter_loss_earth_space(30.0, 30.0, 101.0))))
        assert np.isnan(float(to_float_array(itu2108.clutter_loss_earth_space(30.0, 95.0, 50.0))))
        assert np.isnan(float(to_float_array(itu2108.clutter_loss_earth_space(30.0, 30.0, None))))  # type: ignore[arg-type]
        assert np.isclose(float(to_float_array(itu2108.clutter_loss_earth_space(0.0, 30.0, 50.0))), -1.0)


# ---------------------------------------------------------------------------
# P.2108-2 LoS probability, Fresnel clearance probability, and Earth-space loss
# ---------------------------------------------------------------------------


def test_v2_los_and_fresnel_probability_dense_sweep() -> None:
    """p_LoS and p_FcLoS stay within [0, 100]%, satisfy p_FcLoS <= p_LoS, and are monotone."""
    itu2108.change_version(2)
    fs = np.geomspace(0.5, 100.0, 20)
    els = np.linspace(0.0, 90.0, 91)
    hs = np.array([1.0, 1.5, 2.599, 2.6, 2.601, 5.0, 10.0, 25.0, 100.0, 500.0])

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for hm in HM_SCENARIOS:
            plos = itu2108.los_probability(els[:, None], hs[None, :], hm)
            assert plos.unit == u.pct
            plos_arr = assert_in_range(plos, 0.0, 100.0, label=f"v2 p_los hm={hm}")

            for j in range(hs.size):
                assert_monotone(
                    els,
                    plos_arr[:, j],
                    direction="non_decreasing",
                    atol=1e-9,
                    label=f"v2 p_los vs el hm={hm} h={hs[j]}",
                )
                assert_continuous(
                    els,
                    plos_arr[:, j],
                    abs_tol=5.0,
                    rel_tol=0.2,
                    neighbor_ratio=3.0,
                    label=f"v2 p_los cont el hm={hm} h={hs[j]}",
                )

            pfc = itu2108.fresnel_clearance_probability(
                fs[:, None, None],
                els[None, :, None],
                hs[None, None, :],
                hm,
            )
            assert pfc.unit == u.pct
            pfc_arr = assert_in_range(pfc, 0.0, 100.0, label=f"v2 p_fclos hm={hm}")

            # p_FcLoS <= p_LoS everywhere.
            assert np.all(pfc_arr <= plos_arr[None, :, :] + 1e-9)

            # Monotone non-decreasing in el and f (smaller Fresnel zone at higher f).
            for i in (0, 10, 19):
                for j in (0, 4, 7):
                    assert_monotone(
                        els,
                        pfc_arr[i, :, j],
                        direction="non_decreasing",
                        atol=1e-9,
                        label=f"v2 p_fclos vs el hm={hm} f={fs[i]:.2f} h={hs[j]}",
                    )
            for j in (0, 4, 7):
                for el_idx in (0, 30, 60, 90):
                    assert_monotone(
                        fs,
                        pfc_arr[:, el_idx, j],
                        direction="non_decreasing",
                        atol=1e-9,
                        label=f"v2 p_fclos vs f hm={hm} el={els[el_idx]} h={hs[j]}",
                    )

        # Continuity across the mid-rise k = 0 removable singularity at h = 2.6 m.
        assert_boundary_jump_free(
            lambda h: itu2108.los_probability(30.0, h, 15.0),
            2.6,
            eps=1e-4,
            abs_tol=1e-3,
            rel_tol=1e-3,
            label="v2 p_los mid-rise h=2.6 (k=0)",
        )

    assert caught == [], f"Unexpected warnings in v2 LoS/FcLoS sweep: {[str(w.message) for w in caught]}"


def test_v2_hm_scenario_aliases_and_table6_steps() -> None:
    """Verify scenario string aliases and Table 6 discrete steps at h_m = 8 and 20 m."""
    itu2108.change_version(2)
    scenario_groups = {
        5.0: ("low-rise", "low_rise", "LOW-RISE", "  Low-Rise "),
        15.0: ("mid-rise", "mid_rise", "MID_RISE"),
        25.0: ("high-rise", "high_rise", "HIGH-RISE"),
    }
    for hm_num, aliases in scenario_groups.items():
        ref_los = to_float_array(itu2108.los_probability(30.0, 1.5, hm_num))
        ref_fc = to_float_array(itu2108.fresnel_clearance_probability(10.0, 30.0, 1.5, hm_num))
        ref_es = to_float_array(itu2108.clutter_loss_earth_space(10.0, 30.0, 50.0, 1.5, hm_num))
        for alias in aliases:
            np.testing.assert_array_equal(to_float_array(itu2108.los_probability(30.0, 1.5, alias)), ref_los)
            np.testing.assert_array_equal(
                to_float_array(itu2108.fresnel_clearance_probability(10.0, 30.0, 1.5, alias)), ref_fc
            )
            np.testing.assert_array_equal(
                to_float_array(itu2108.clutter_loss_earth_space(10.0, 30.0, 50.0, 1.5, alias)), ref_es
            )

    with pytest.raises(ValueError, match="Invalid clutter scenario"):
        itu2108.los_probability(30.0, 1.5, "skyscraper")

    # Table 6 defines left-closed scenario bins (<= 8, (8, 20], > 20), so step jumps are expected.
    for hm_b in (8.0, 20.0):
        lo = float(to_float_array(itu2108.los_probability(30.0, 10.0, hm_b - 1e-4)))
        at = float(to_float_array(itu2108.los_probability(30.0, 10.0, hm_b)))
        hi = float(to_float_array(itu2108.los_probability(30.0, 10.0, hm_b + 1e-4)))
        assert lo == at
        assert abs(hi - at) > 5.0


def test_v2_earth_space_dense_sweep_and_piecewise_branches() -> None:
    """v2 L_ces is finite, monotone in p, bounded in FcLoS/FoLoS/NLoS, warning-free."""
    itu2108.change_version(2)
    fs = np.geomspace(0.5, 100.0, 18)
    els = np.array([0.0, 0.5, 5.0, 15.0, 30.0, 45.0, 60.0, 75.0, 89.0, 89.99, 90.0])
    ps = np.array([1e-4, 0.01, 0.1, 1.0, 5.0, 10.0, 25.0, 50.0, 75.0, 90.0, 95.0, 99.0, 99.9, 99.99])
    hs = np.array([1.0, 1.5, 2.6, 5.0, 10.0, 20.0, 50.0, 100.0])

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for hm in HM_SCENARIOS:
            res = itu2108.clutter_loss_earth_space(
                fs[:, None, None, None],
                els[None, :, None, None],
                ps[None, None, :, None],
                hs[None, None, None, :],
                hm,
            )
            assert res.unit == u.dB
            arr = assert_in_range(res, -4.602, 100.0, label=f"v2 L_ces hm={hm}")

            # Strictly non-decreasing in p everywhere.
            assert np.all(np.diff(arr, axis=2) >= -1e-9), f"v2 L_ces non-monotone in p for hm={hm}"

        # Spot-check piecewise boundaries at p_FcLoS and p_LoS (Table 10 offset ~ -0.00187 dB at p_FcLoS).
        p_los = float(to_float_array(itu2108.los_probability(30.0, 1.5, 15.0)))
        p_fc = float(to_float_array(itu2108.fresnel_clearance_probability(10.0, 30.0, 1.5, 15.0)))
        assert 0.0 < p_fc < p_los < 100.0
        l_at_fc = float(to_float_array(itu2108.clutter_loss_earth_space(10.0, 30.0, p_fc, 1.5, 15.0)))
        l_above_fc = float(to_float_array(itu2108.clutter_loss_earth_space(10.0, 30.0, p_fc + 1e-6, 1.5, 15.0)))
        assert np.isclose(l_at_fc, -0.001866, atol=1e-4)
        assert l_above_fc >= 0.0 and l_above_fc < 1e-3

        l_at_los = float(to_float_array(itu2108.clutter_loss_earth_space(10.0, 30.0, p_los, 1.5, 15.0)))
        l_above_los = float(to_float_array(itu2108.clutter_loss_earth_space(10.0, 30.0, p_los + 1e-6, 1.5, 15.0)))
        assert np.isclose(l_at_los, 6.0, atol=1e-9)
        assert l_above_los >= 6.0

        # p_los = 0, p_fclos = 0 degenerate case stays finite for 0 < p < 100.
        assert float(to_float_array(itu2108.los_probability(0.0, 1.0, 15.0))) == 0.0
        assert float(to_float_array(itu2108.clutter_loss_earth_space(0.5, 0.0, 1e-6, 1.0, 15.0))) == 6.0
        assert np.isfinite(float(to_float_array(itu2108.clutter_loss_earth_space(0.5, 0.0, 50.0, 1.0, 15.0))))

        # p_los = 100%, p = 100% stays finite (does not divide by zero).
        assert float(to_float_array(itu2108.los_probability(90.0, 50.0, 15.0))) == 100.0
        assert np.isfinite(float(to_float_array(itu2108.clutter_loss_earth_space(100.0, 90.0, 100.0, 50.0, 15.0))))

    assert caught == [], f"Unexpected warnings in v2 earth_space sweep: {[str(w.message) for w in caught]}"


def test_v2_spec_quirks_documented() -> None:
    """Document P.2108-2 spec-level non-monotonicities and steep high-f p_LoS cliff."""
    itu2108.change_version(2)

    # At el = 0..5 deg with p_los = 0, L_ces rises slightly with el (mu/sigma trade-off at low p).
    l0 = float(to_float_array(itu2108.clutter_loss_earth_space(8.129, 0.0, 0.1, 1.0, 15.0)))
    l5 = float(to_float_array(itu2108.clutter_loss_earth_space(8.129, 5.0, 0.1, 1.0, 15.0)))
    assert l5 > l0

    # At f = 100 GHz, el = 90 deg, p = p_los + 1e-6 gives a steep cliff from 6 dB to ~14.56 dB.
    p_los = float(to_float_array(itu2108.los_probability(90.0, 1.0, 15.0)))
    l_right = float(to_float_array(itu2108.clutter_loss_earth_space(100.0, 90.0, p_los + 1e-6, 1.0, 15.0)))
    assert l_right > 14.0

    # Mid-rise p_los dips very slightly between h = 1.0 and 2.6 m (k = ((h - 2.6)/6.6)^2).
    assert float(to_float_array(itu2108.los_probability(22.0, 1.5, 15.0))) < float(
        to_float_array(itu2108.los_probability(22.0, 1.0, 15.0))
    )


# ---------------------------------------------------------------------------
# Confirmed real bugs in ITU-R P.2108-2 implementation (xfail strict=True)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "fn_name, call",
    [
        ("los_probability", lambda hm: itu2108.los_probability(30.0, 1.5, hm)),
        ("fresnel_clearance_probability", lambda hm: itu2108.fresnel_clearance_probability(10.0, 30.0, 1.5, hm)),
        ("clutter_loss_earth_space", lambda hm: itu2108.clutter_loss_earth_space(10.0, 30.0, 50.0, 1.5, hm)),
    ],
)
@pytest.mark.xfail(
    reason="_table7_params/_table8_params silently fall through NaN/None h_m to high-rise instead of propagating NaN",
    strict=True,
)
def test_v2_hm_nan_and_none_propagate_nan_bug(fn_name: str, call) -> None:
    """NaN and None median clutter height should propagate NaN, not silently select high-rise."""
    itu2108.change_version(2)
    val_nan = float(to_float_array(call(np.nan)))
    val_none = float(to_float_array(call(None)))
    assert np.isnan(val_nan) and np.isnan(val_none), f"{fn_name}: got nan->{val_nan}, None->{val_none}"


@pytest.mark.xfail(
    reason="_table7_params silently maps NaN inside array h_m to high-rise instead of NaN",
    strict=True,
)
def test_v2_hm_array_nan_element_bug() -> None:
    itu2108.change_version(2)
    out = to_float_array(itu2108.los_probability(30.0, 1.5, [5.0, np.nan, 15.0]))
    assert np.isnan(out[1]), f"Expected NaN at index 1, got {out[1]!r} (high-rise value)"


@pytest.mark.xfail(
    reason="v2 clutter_loss_earth_space evaluates negative p in the FcLoS exp() branch, returning -2330 dB instead of NaN",
    strict=True,
)
def test_v2_earth_space_negative_p_returns_nan_bug() -> None:
    itu2108.change_version(2)
    val = float(to_float_array(itu2108.clutter_loss_earth_space(10.0, 30.0, -1.0, 1.5, 15.0)))
    assert np.isnan(val), f"Expected NaN for invalid p=-1.0, got {val!r} dB"


@pytest.mark.xfail(
    reason="v2 los/fresnel probability lack upper clamp at 100%, returning >100% for el > 90 or el = inf",
    strict=True,
)
def test_v2_los_and_fresnel_upper_bound_bug() -> None:
    itu2108.change_version(2)
    for bad_el in (180.0, np.inf):
        val_los = float(to_float_array(itu2108.los_probability(bad_el, 1.5, 15.0)))
        val_fc = float(to_float_array(itu2108.fresnel_clearance_probability(10.0, bad_el, 1.5, 15.0)))
        assert val_los <= 100.0 and val_fc <= 100.0, f"el={bad_el}: los={val_los}%, fresnel={val_fc}% (expected <= 100%)"


@pytest.mark.xfail(
    reason="v2 _fresnel_clearance_given_los emits RuntimeWarning overflow in np.exp for large valid h (e.g. h >= 10200 m)",
    strict=True,
)
def test_v2_fresnel_large_h_no_overflow_warning_bug() -> None:
    itu2108.change_version(2)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val = float(to_float_array(itu2108.fresnel_clearance_probability(10.0, 30.0, 10200.0, 5.0)))
    assert np.isfinite(val)
    assert caught == [], f"Unexpected overflow warnings: {[str(w.message) for w in caught]}"


# ---------------------------------------------------------------------------
# Scalar vs array, broadcasting, empty/0-d/slice arrays, and Astropy units
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
def test_scalar_vs_array_and_units(version: int) -> None:
    itu2108.change_version(version)

    # Height gain: scalar vs array + unit conversions (MHz, cm, ft).
    fs = np.array([0.05, 0.5, 2.5])
    hs = np.array([1.5, 5.0, 12.0])
    arr_hg = itu2108.clutter_loss_height_gain(fs, hs, clutter_type="urban")
    for i in range(3):
        sc_hg = itu2108.clutter_loss_height_gain(float(fs[i]), float(hs[i]), clutter_type="urban")
        assert_scalar_matches_array(sc_hg, arr_hg, index=i, label=f"v{version} hg[{i}]")
    np.testing.assert_allclose(
        to_float_array(
            itu2108.clutter_loss_height_gain(
                1000.0 * u.MHz,
                500.0 * u.cm,
                clutter_type="urban",
                R=0.015 * u.km,
                w_s=2700.0 * u.cm,
            )
        ),
        to_float_array(itu2108.clutter_loss_height_gain(1.0, 5.0, clutter_type="urban", R=15.0, w_s=27.0)),
        rtol=1e-12,
    )

    # Terrestrial: scalar vs array + unit conversions (MHz/Hz, m/Mm).
    f_t = np.array([2.0, 10.0, 40.0])
    d_t = np.array([0.5, 2.0, 15.0])
    p_t = np.array([10.0, 50.0, 90.0])
    arr_t = itu2108.clutter_loss_terrestrial(f_t, d_t, p_t)
    for i in range(3):
        sc_t = itu2108.clutter_loss_terrestrial(float(f_t[i]), float(d_t[i]), float(p_t[i]))
        assert_scalar_matches_array(sc_t, arr_t, index=i, label=f"v{version} terr[{i}]")
    np.testing.assert_allclose(
        to_float_array(itu2108.clutter_loss_terrestrial(10000.0 * u.MHz, 1000.0 * u.m, 50.0)),
        to_float_array(itu2108.clutter_loss_terrestrial(10.0, 1.0, 50.0)),
        rtol=1e-12,
    )
    with pytest.raises(u.UnitConversionError):
        itu2108.clutter_loss_terrestrial(10.0 * u.m, 1.0, 50.0)

    # Earth-space: scalar vs array + unit conversions (rad, cm).
    f_es = np.array([10.0, 30.0, 80.0])
    el_es = np.array([5.0, 30.0, 75.0])
    p_es = np.array([5.0, 50.0, 95.0])
    arr_es = itu2108.clutter_loss_earth_space(f_es, el_es, p_es, h=1.5, h_m=15.0)
    for i in range(3):
        sc_es = itu2108.clutter_loss_earth_space(float(f_es[i]), float(el_es[i]), float(p_es[i]), h=1.5, h_m=15.0)
        assert_scalar_matches_array(sc_es, arr_es, index=i, label=f"v{version} es[{i}]")
    np.testing.assert_allclose(
        to_float_array(
            itu2108.clutter_loss_earth_space(
                10e9 * u.Hz,
                (np.pi / 6.0) * u.rad,
                50.0,
                h=150.0 * u.cm,
                h_m=1500.0 * u.cm,
            )
        ),
        to_float_array(itu2108.clutter_loss_earth_space(10.0, 30.0, 50.0, h=1.5, h_m=15.0)),
        rtol=1e-12,
    )

    if version == 2:
        # LoS & FcLoS scalar vs array + unit conversions.
        h_m_arr = np.array([5.0, 15.0, 25.0])
        h_arr = np.array([1.5, 5.0, 12.0])
        arr_los = itu2108.los_probability(el_es, h_arr, h_m_arr)
        arr_fc = itu2108.fresnel_clearance_probability(f_es, el_es, h_arr, h_m_arr)
        for i in range(3):
            assert_scalar_matches_array(
                itu2108.los_probability(float(el_es[i]), float(h_arr[i]), float(h_m_arr[i])),
                arr_los,
                index=i,
                label=f"v2 los[{i}]",
            )
            assert_scalar_matches_array(
                itu2108.fresnel_clearance_probability(float(f_es[i]), float(el_es[i]), float(h_arr[i]), float(h_m_arr[i])),
                arr_fc,
                index=i,
                label=f"v2 fc[{i}]",
            )
        with pytest.raises(u.UnitConversionError):
            itu2108.los_probability(30.0, 1.5, 15.0 * u.GHz)

    # Empty arrays, 0-d arrays, and non-contiguous slices.
    assert itu2108.clutter_loss_height_gain(np.array([]), np.array([])).shape == (0,)
    assert itu2108.clutter_loss_terrestrial(np.array([]), np.array([]), np.array([])).shape == (0,)
    assert itu2108.clutter_loss_earth_space(np.array([]), np.array([]), np.array([])).shape == (0,)
    assert itu2108.clutter_loss_earth_space(np.array([10.0, 20.0, 30.0, 40.0])[::2], 30.0, 50.0).shape == (2,)
    assert itu2108.clutter_loss_earth_space(np.array(10.0), np.array(30.0), np.array(50.0)).shape == ()


def test_deterministic_randomized_fuzz_all_versions() -> None:
    """Randomized valid-domain fuzz across all versions and functions."""
    rng = make_rng()
    n = 400

    for version in VERSIONS:
        itu2108.change_version(version)
        f_hg = 10.0 ** rng.uniform(np.log10(0.03), np.log10(3.0), size=n)
        h_hg = rng.uniform(0.05, 30.0, size=n)
        r_hg = rng.uniform(5.0, 30.0, size=n)
        ws_hg = rng.uniform(5.0, 80.0, size=n)
        out_hg = itu2108.clutter_loss_height_gain(f_hg, h_hg, clutter_type="urban", R=r_hg, w_s=ws_hg)
        assert_non_negative(assert_all_finite(out_hg, label=f"v{version} rand hg"), label=f"v{version} rand hg")

        f_t_lo = 2.0 if version == 0 else 0.5
        f_t = 10.0 ** rng.uniform(np.log10(f_t_lo), np.log10(67.0), size=n)
        d_t = 10.0 ** rng.uniform(np.log10(0.25), np.log10(100.0), size=n)
        p_t = rng.uniform(1e-3, 100.0 - 1e-3, size=n)
        out_t = itu2108.clutter_loss_terrestrial(f_t, d_t, p_t)
        assert_all_finite(out_t, label=f"v{version} rand terr")

        f_es_lo = 0.5 if version == 2 else 10.0
        f_es = 10.0 ** rng.uniform(np.log10(f_es_lo), np.log10(100.0), size=n)
        el_es = rng.uniform(0.0, 90.0, size=n)
        p_es = rng.uniform(1e-3, 100.0 - 1e-3, size=n)
        h_es = 10.0 ** rng.uniform(0.0, 3.0, size=n)  # [1, 1000] m
        hm_es = rng.uniform(1.0, 50.0, size=n)
        out_es = itu2108.clutter_loss_earth_space(f_es, el_es, p_es, h_es, hm_es)
        assert_all_finite(out_es, label=f"v{version} rand es")

        if version == 2:
            out_los = itu2108.los_probability(el_es, h_es, hm_es)
            out_fc = itu2108.fresnel_clearance_probability(f_es, el_es, h_es, hm_es)
            los_arr = assert_in_range(out_los, 0.0, 100.0, label="v2 rand los")
            fc_arr = assert_in_range(out_fc, 0.0, 100.0, label="v2 rand fc")
            assert np.all(fc_arr <= los_arr + 1e-9)
