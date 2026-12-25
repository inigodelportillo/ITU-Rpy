"""Deterministic fuzz and invariant tests for ITU-Rpy model itu676 (P.676-0..13).

Covers all 14 versions (0..13) and all 11 public functions in ``itur.models.itu676``:
- ``gamma0_approx``, ``gammaw_approx``, ``gamma0_exact``, ``gammaw_exact``, ``gamma_exact``
- ``slant_inclined_path_equivalent_height``
- ``water_vapour_mass_absorption_coefficient`` (v13+)
- ``zenit_water_vapour_attenuation`` (v3+)
- ``gaseous_attenuation_terrestrial_path``
- ``gaseous_attenuation_slant_path``
- ``gaseous_attenuation_inclined_path``

Confirmed real ITU-Rpy bugs are marked ``xfail(strict=True)`` so CI stays green
while strictly tracking each issue.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from astropy import units as u

from itur.models import itu676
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

ALL_VERSIONS = list(range(14))
V_WITH_ZENIT_WV = list(range(3, 14))
V_WITH_TREF_BUG = list(range(6, 13))
V_WITH_VT_IGNORED = list(range(6, 13))

# Frequencies avoiding intentional gap bands (57-63 GHz in v0-2, 50-70 GHz in v3)
SAFE_APPROX_FREQS = np.array([1.0, 5.0, 10.0, 15.0, 20.0, 22.235, 30.0, 45.0, 75.0, 90.0, 118.75, 150.0, 183.31, 250.0, 350.0])
EXACT_FREQS = np.array([1.0, 10.0, 22.235, 50.0, 57.0, 60.0, 63.0, 90.0, 118.75, 183.31, 325.153, 557.0, 752.0, 1000.0])

# Realistic atmospheric regimes (name, P_hPa, rho_g_m3, T_K)
STD_REGIMES = [
    ("sea_std", 1013.25, 7.5, 288.15),
    ("sea_dry", 1013.25, 0.0, 288.15),
    ("hot_humid", 1013.25, 25.0, 313.15),
    ("cold_dry", 1013.25, 0.2, 230.0),
    ("alt_5km", 540.0, 1.0, 255.65),
    ("alt_10km", 265.0, 0.05, 223.15),
]


def _in_gamma0_approx_gap(version: int, f: np.ndarray) -> np.ndarray:
    if version <= 2:
        return (f >= 57.0) & (f <= 63.0)
    return np.zeros(f.shape, dtype=bool)


def _in_h0_gap(version: int, f: np.ndarray) -> np.ndarray:
    if version <= 2:
        return (f >= 57.0) & (f <= 63.0)
    if version == 3:
        return (f >= 50.0) & (f <= 70.0)
    return np.zeros(f.shape, dtype=bool)


# ---------------------------------------------------------------------------
# 1. Specific attenuation (exact & approx) across all versions [0..13]
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_gamma_exact_finite_nonneg_and_additive(version: int) -> None:
    """Line-by-line gamma0, gammaw, and gamma_exact stay finite, non-negative, and additive."""
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for name, P, rho, T in STD_REGIMES:
            g0 = itu676.gamma0_exact(EXACT_FREQS, P, rho, T)
            gw = itu676.gammaw_exact(EXACT_FREQS, P, rho, T)
            gt = itu676.gamma_exact(EXACT_FREQS, P, rho, T)
            g0_a = assert_all_finite(g0, label=f"v{version} gamma0_exact {name}")
            gw_a = assert_all_finite(gw, label=f"v{version} gammaw_exact {name}")
            gt_a = assert_all_finite(gt, label=f"v{version} gamma_exact {name}")
            assert_non_negative(g0_a, atol=1e-12, label=f"v{version} gamma0_exact {name}")
            assert_non_negative(gw_a, atol=1e-12, label=f"v{version} gammaw_exact {name}")
            assert_non_negative(gt_a, atol=1e-12, label=f"v{version} gamma_exact {name}")
            np.testing.assert_allclose(gt_a, g0_a + gw_a, rtol=1e-12, atol=1e-15)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_gamma_approx_finite_and_nonneg_realistic(version: int) -> None:
    """Approximate specific attenuation is finite and non-negative across realistic P/rho/T."""
    itu676.change_version(version)
    rng = make_rng(20261225 + version)
    n = 120
    fs = rng.uniform(1.0, 350.0, n)
    Ps = rng.uniform(150.0, 1050.0, n)
    rhos = rng.uniform(0.0, 25.0, n)
    Ts = rng.uniform(220.0, 320.0, n)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        g0 = to_float_array(itu676.gamma0_approx(fs, Ps, rhos, Ts))
        gw = to_float_array(itu676.gammaw_approx(fs, Ps, rhos, Ts))

    gap = _in_gamma0_approx_gap(version, fs)
    assert_all_finite(g0[~gap], label=f"v{version} gamma0_approx fuzz")
    assert_non_negative(g0[~gap], atol=1e-12, label=f"v{version} gamma0_approx fuzz")
    assert_all_finite(gw, label=f"v{version} gammaw_approx fuzz")
    assert_non_negative(gw, atol=1e-12, label=f"v{version} gammaw_approx fuzz")


@pytest.mark.parametrize("version", [0, 1, 2])
def test_gamma0_approx_documented_gap_nan(version: int) -> None:
    """P.676-0..2 gamma0_approx intentionally returns NaN with RuntimeWarning in 57-63 GHz."""
    itu676.change_version(version)
    with pytest.warns(RuntimeWarning, match="57-63 GHz"):
        val = to_float_array(itu676.gamma0_approx(np.array([57.0, 60.0, 63.0]), 1013.25, 7.5, 288.15))
    assert np.all(np.isnan(val))


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_gamma_exact_zero_frequency(version: int) -> None:
    """At f = 0 GHz, line-by-line specific attenuation is exactly 0 dB/km."""
    itu676.change_version(version)
    assert float(to_float_array(itu676.gamma0_exact(0.0, 1013.25, 7.5, 288.15))) == 0.0
    assert float(to_float_array(itu676.gammaw_exact(0.0, 1013.25, 7.5, 288.15))) == 0.0


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            v,
            marks=pytest.mark.xfail(
                reason="gamma0_exact divides by d=0 at vacuum P=0, rho=0 (itur676.py:55,1639,2205)",
                strict=True,
            ),
        )
        for v in ALL_VERSIONS
    ],
)
def test_gamma0_exact_vacuum_no_zero_division(version: int) -> None:
    """Vacuum (P=0, rho=0) should yield 0 dB/km rather than raising ZeroDivisionError."""
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = float(to_float_array(itu676.gamma0_exact(20.0, 0.0, 0.0, 288.15)))
    assert val == 0.0


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            v,
            marks=pytest.mark.xfail(
                reason="gamma0_approx raises ZeroDivisionError at vacuum P=0, rho=0",
                strict=True,
            ),
        )
        for v in range(3, 14)
    ],
)
def test_gamma0_approx_vacuum_no_zero_division(version: int) -> None:
    """Vacuum (P=0, rho=0) should yield 0 dB/km rather than raising ZeroDivisionError."""
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = float(to_float_array(itu676.gamma0_approx(20.0, 0.0, 0.0, 288.15)))
    assert val == 0.0


@pytest.mark.xfail(
    reason="P.676-3 gammaw_approx divides by rp=P/1013 at P=0 (itur676.py:1969)",
    strict=True,
)
def test_v3_gammaw_approx_vacuum_no_zero_division() -> None:
    """P.676-3 gammaw_approx should yield 0 dB/km at P=0, rho=0 rather than crashing."""
    itu676.change_version(3)
    val = float(to_float_array(itu676.gammaw_approx(20.0, 0.0, 0.0, 288.15)))
    assert val == 0.0


# ---------------------------------------------------------------------------
# 2. Piecewise frequency boundary continuity (gamma0_approx, h0, hw)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [4, 5, 6, 7, 8, 9, 10, 11, 12, 13])
def test_gamma0_approx_piecewise_boundaries(version: int) -> None:
    """gamma0_approx is continuous within tolerance across piecewise frequency junctions."""
    itu676.change_version(version)
    boundaries = [54.0, 57.0, 60.0, 62.0, 63.0, 66.0, 118.75, 120.0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for b in boundaries:
            assert_boundary_jump_free(
                lambda f: itu676.gamma0_approx(f, 1013.25, 7.5, 288.15),
                b,
                eps=1e-4,
                abs_tol=0.05,
                rel_tol=0.015,
                label=f"v{version} gamma0_approx f={b}",
            )


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_equivalent_height_finite_and_positive(version: int) -> None:
    """Equivalent heights h0 and hw are finite and strictly positive in standard conditions."""
    itu676.change_version(version)
    fs = np.array([1.0, 10.0, 22.235, 35.0, 48.0, 55.0, 60.0, 65.0, 75.0, 98.5, 118.75, 183.31, 300.0, 350.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        h0, hw = to_float_array(itu676.slant_inclined_path_equivalent_height(fs, 1013.25, 7.5, 288.15))

    gap = _in_h0_gap(version, fs)
    assert_all_finite(h0[~gap], label=f"v{version} h0")
    assert_non_negative(h0[~gap] - 0.1, label=f"v{version} h0 > 0.1")
    assert_all_finite(hw, label=f"v{version} hw")
    assert_non_negative(hw - 0.1, label=f"v{version} hw > 0.1")


@pytest.mark.parametrize("version", [0, 1, 2, 3])
def test_equivalent_height_documented_gap_nan(version: int) -> None:
    """P.676-0..2 (57-63 GHz) and P.676-3 (50-70 GHz) return NaN with RuntimeWarning for h0."""
    itu676.change_version(version)
    f_gap = np.array([58.0, 60.0, 62.0])
    with pytest.warns(RuntimeWarning, match="oxygen band"):
        h0, hw = to_float_array(itu676.slant_inclined_path_equivalent_height(f_gap, 1013.25, 7.5, 288.15))
    assert np.all(np.isnan(h0))
    assert_all_finite(hw, label=f"v{version} hw in gap")


@pytest.mark.parametrize("version", [4, 5, 6, 7, 8, 9, 10, 11, 12, 13])
def test_equivalent_height_piecewise_boundaries(version: int) -> None:
    """h0 and hw remain free of large step jumps across piecewise frequency boundaries."""
    itu676.change_version(version)
    boundaries = [56.7, 63.3, 70.0, 98.5, 118.75]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for b in boundaries:
            assert_boundary_jump_free(
                lambda f: itu676.slant_inclined_path_equivalent_height(f, 1013.25, 7.5, 288.15)[0],
                b,
                eps=1e-4,
                abs_tol=0.1,
                rel_tol=0.015,
                label=f"v{version} h0 f={b}",
            )
            assert_boundary_jump_free(
                lambda f: itu676.slant_inclined_path_equivalent_height(f, 1013.25, 7.5, 288.15)[1],
                b,
                eps=1e-4,
                abs_tol=0.05,
                rel_tol=0.01,
                label=f"v{version} hw f={b}",
            )


def test_v13_water_vapour_mass_absorption_coefficient() -> None:
    """P.676-13 K_V is finite, strictly positive, and continuous across 1-350 GHz."""
    itu676.change_version(13)
    fs = np.linspace(1.0, 350.0, 700)
    for name, P, rho, T in STD_REGIMES:
        kv = itu676.water_vapour_mass_absorption_coefficient(fs, P, rho, T)
        kv_a = assert_all_finite(kv, label=f"v13 K_V {name}")
        assert_non_negative(kv_a, label=f"v13 K_V {name}")
    kv_std = to_float_array(itu676.water_vapour_mass_absorption_coefficient(fs, 1013.25, 7.5, 288.15))
    assert_continuous(fs, kv_std, abs_tol=0.5, rel_tol=0.25, neighbor_ratio=10.0, neighbor_floor=0.05, label="v13 K_V")


@pytest.mark.parametrize("version", range(13))
def test_kv_not_implemented_before_v13(version: int) -> None:
    """water_vapour_mass_absorption_coefficient raises NotImplementedError before P.676-13."""
    itu676.change_version(version)
    with pytest.raises(NotImplementedError):
        itu676.water_vapour_mass_absorption_coefficient(20.0, 1013.25)


# ---------------------------------------------------------------------------
# 3. zenit_water_vapour_attenuation (v3..13)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [0, 1, 2])
def test_zenit_wv_not_implemented_before_v3(version: int) -> None:
    """zenit_water_vapour_attenuation raises NotImplementedError before P.676-3."""
    itu676.change_version(version)
    with pytest.raises(NotImplementedError):
        itu676.zenit_water_vapour_attenuation(40.0, -75.0, 1.0, 30.0)


@pytest.mark.parametrize("version", V_WITH_ZENIT_WV)
def test_zenit_wv_lat_lon_wrap_poles_and_p_monotone(version: int) -> None:
    """zenit_water_vapour_attenuation is finite at poles, wraps at +-180/0/360 deg, and decreases with p."""
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        # Poles
        poles = itu676.zenit_water_vapour_attenuation(np.array([-90.0, 90.0]), np.array([0.0, 0.0]), 1.0, 30.0)
        poles_a = assert_all_finite(poles, label=f"v{version} zenit_wv poles")
        assert_non_negative(poles_a, label=f"v{version} zenit_wv poles")

        # Longitude wrap-around
        lons = np.array([-180.0, 180.0, 0.0, 360.0])
        lats = np.full_like(lons, 35.0)
        wrap = to_float_array(itu676.zenit_water_vapour_attenuation(lats, lons, 1.0, 30.0))
        np.testing.assert_allclose(wrap[0], wrap[1], rtol=1e-6, atol=1e-9)
        np.testing.assert_allclose(wrap[2], wrap[3], rtol=1e-6, atol=1e-9)

        # Monotone non-increasing with exceedance probability p
        ps = np.array([0.01, 0.1, 1.0, 5.0, 10.0, 50.0, 90.0, 99.0])
        aw_p = itu676.zenit_water_vapour_attenuation(40.0, -75.0, ps, 30.0)
        assert_monotone(ps, aw_p, direction="non_increasing", atol=1e-6, label=f"v{version} zenit_wv vs p")


@pytest.mark.parametrize("version", range(3, 13))
def test_zenit_wv_zero_and_negative_vt_clamped(version: int) -> None:
    """P.676-3..12 clamp V_t <= 0 to 0.0 dB."""
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        vals = to_float_array(itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=np.array([-5.0, 0.0]), h=0.0))
    np.testing.assert_array_equal(vals, 0.0)


@pytest.mark.xfail(
    reason="P.676-13 zenit_water_vapour_attenuation lacks V_t <= 0 guard (itur676.py:807)",
    strict=True,
)
def test_v13_zenit_wv_negative_vt_clamped_to_zero() -> None:
    """P.676-13 zenit_water_vapour_attenuation should not return negative dB for negative V_t."""
    itu676.change_version(13)
    val = float(to_float_array(itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=-5.0, h=0.0)))
    assert val >= 0.0


@pytest.mark.xfail(
    reason="P.676-11 uses np.minimum(h, 4) instead of np.clip(h, 0, 4), producing NaN for h < 0 (itur676.py:1102)",
    strict=True,
)
def test_v11_zenit_wv_negative_altitude_finite() -> None:
    """Negative terrestrial altitude (e.g. Dead Sea -0.43 km) should produce finite attenuation."""
    itu676.change_version(11)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=10.0, h=-0.43)
    assert_all_finite(val, label="v11 zenit_wv h=-0.43")


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            11,
            marks=pytest.mark.xfail(
                reason="P.676-11 Eq. (37) specifies f <= 20 GHz but code uses f < 20 (itur676.py:1113)",
                strict=True,
            ),
        ),
        pytest.param(
            12,
            marks=pytest.mark.xfail(
                reason="P.676-12 Eq. (49) specifies f <= 20 GHz but code uses f < 20 (itur676.py:526)",
                strict=True,
            ),
        ),
    ],
)
def test_zenit_wv_f20_branch_uses_le(version: int) -> None:
    """At f = 20.0 GHz, Aw must stay on the 1 <= f <= 20 GHz branch (continuous from below)."""
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        left, at = to_float_array(
            itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, np.array([19.9999, 20.0]), V_t=10.0, h=4.0)
        )
    assert np.isclose(left, at, rtol=1e-3)


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            v,
            marks=pytest.mark.xfail(
                reason="t_ref+273.15 <= 0 K for tiny V_t gives NaN in theta**b (itu676.py:505,1092,1443)",
                strict=True,
            ),
        )
        for v in V_WITH_TREF_BUG
    ],
)
def test_zenit_wv_tiny_positive_vt_finite(version: int) -> None:
    """Tiny positive V_t (e.g. 1e-10 kg/m^2) should return finite non-negative attenuation."""
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=1e-10, h=0.0)
    assert_all_finite(val, label=f"v{version} zenit_wv V_t=1e-10")


# ---------------------------------------------------------------------------
# 4. Path attenuation: terrestrial, slant, and inclined
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_terrestrial_path_invariants(version: int) -> None:
    """Terrestrial attenuation is 0 at r=0, monotone in r, finite, non-negative, and matches exact/approx."""
    itu676.change_version(version)
    rs = np.array([0.0, 0.5, 1.0, 5.0, 20.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a_approx = itu676.gaseous_attenuation_terrestrial_path(rs, 20.0, 0.0, 7.5, 1013.25, 288.15, mode="approx")
        a_exact = itu676.gaseous_attenuation_terrestrial_path(rs, 20.0, 0.0, 7.5, 1013.25, 288.15, mode="exact")
        a_el = itu676.gaseous_attenuation_terrestrial_path(5.0, 20.0, np.array([0.0, 30.0, 90.0]), 7.5, 1013.25, 288.15)

    for lbl, arr in [("approx", a_approx), ("exact", a_exact)]:
        vals = assert_all_finite(arr, label=f"v{version} terrestrial {lbl}")
        assert_non_negative(vals, label=f"v{version} terrestrial {lbl}")
        assert vals[0] == 0.0
        assert_monotone(rs, vals, direction="non_decreasing", label=f"v{version} terrestrial {lbl}")

    # Linear in r and elevation-independent
    np.testing.assert_allclose(to_float_array(a_el), to_float_array(a_approx)[3], rtol=1e-12)
    assert np.isclose(to_float_array(a_approx)[3], to_float_array(a_exact)[3], rtol=0.15)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_slant_path_approx_and_exact_invariants(version: int) -> None:
    """Slant-path attenuation is finite, positive, decreasing with elevation, and approx tracks exact."""
    itu676.change_version(version)
    els_approx = np.array([5.0, 10.0, 30.0, 60.0, 90.0])
    els_exact = np.array([0.0, 30.0, 90.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a_approx = itu676.gaseous_attenuation_slant_path(20.0, els_approx, 7.5, 1013.25, 288.15, mode="approx")
        a_exact = itu676.gaseous_attenuation_slant_path(20.0, els_exact, 7.5, 1013.25, 288.15, mode="exact")
        a_above = itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, h=120.0, mode="exact")

    aa = assert_all_finite(a_approx, label=f"v{version} slant approx")
    ae = assert_all_finite(a_exact, label=f"v{version} slant exact")
    assert_non_negative(aa, label=f"v{version} slant approx")
    assert_non_negative(ae, label=f"v{version} slant exact")
    assert_monotone(els_approx, aa, direction="non_increasing", label=f"v{version} slant approx vs el")
    assert_monotone(els_exact, ae, direction="non_increasing", label=f"v{version} slant exact vs el")
    assert float(to_float_array(a_above)) == 0.0
    # At f=20 GHz, el=30 deg, approx and exact agree within ~15% across all versions
    np.testing.assert_allclose(aa[2], ae[1], rtol=0.15)


@pytest.mark.parametrize("version", [0, 1, 2, 3, 4])
def test_slant_path_low_el_approx_finite(version: int) -> None:
    """P.676-0..4 slant approx supports 0 <= el < 10 deg via spherical-Earth formula."""
    itu676.change_version(version)
    els = np.array([0.0, 1.0, 5.0, 9.9])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        vals = itu676.gaseous_attenuation_slant_path(20.0, els, 7.5, 1013.25, 288.15, mode="approx")
    arr = assert_all_finite(vals, label=f"v{version} slant low el")
    assert_non_negative(arr, label=f"v{version} slant low el")
    assert_monotone(els, arr, direction="non_increasing", label=f"v{version} slant low el")


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            v,
            marks=pytest.mark.xfail(
                reason="Single remaining layer at h=99.5 km causes scalar zip TypeError (v0-2) or n_n[1:] IndexError (v3-13)",
                strict=True,
            ),
        )
        for v in ALL_VERSIONS
    ],
)
def test_slant_exact_single_layer_no_crash(version: int) -> None:
    """gaseous_attenuation_slant_path(mode='exact') must not crash when only 1 layer remains (h=99.5 km)."""
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, h=99.5, mode="exact")
    arr = assert_all_finite(val, label=f"v{version} slant exact h=99.5")
    assert_non_negative(arr, label=f"v{version} slant exact h=99.5")


@pytest.mark.parametrize("version", [0, 1, 2])
def test_slant_path_vt_not_implemented_before_v3(version: int) -> None:
    """Slant-path approx raises NotImplementedError when V_t is passed in P.676-0..2."""
    itu676.change_version(version)
    with pytest.raises(NotImplementedError):
        itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, V_t=25.0, mode="approx")


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            v,
            marks=pytest.mark.xfail(
                reason="P.676-6..12 check `if V_t is not None and h is not None`, silently ignoring V_t when h=None",
                strict=True,
            ),
        )
        for v in V_WITH_VT_IGNORED
    ],
)
def test_slant_approx_vt_without_h_used(version: int) -> None:
    """Passing V_t=50.0 with h=None should affect slant-path attenuation rather than being silently ignored."""
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        with_vt = float(to_float_array(itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, V_t=50.0)))
        without_vt = float(to_float_array(itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, V_t=None)))
    assert not np.isclose(with_vt, without_vt, rtol=1e-3)


def test_v13_slant_path_statistical_mean_params() -> None:
    """P.676-13 slant approx accepts V_t without h and distinct rho_mean/P_mean/T_mean."""
    itu676.change_version(13)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a_inst = float(to_float_array(itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, V_t=25.0)))
        a_stat = float(
            to_float_array(
                itu676.gaseous_attenuation_slant_path(
                    20.0, 30.0, 7.5, 1013.25, 288.15, V_t=25.0, rho_mean=5.0, P_mean=1000.0, T_mean=280.0
                )
            )
        )
    assert np.isfinite(a_inst) and a_inst > 0
    assert np.isfinite(a_stat) and a_stat > 0
    assert not np.isclose(a_inst, a_stat, rtol=1e-4)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_inclined_path_invariants(version: int) -> None:
    """Inclined-path attenuation is symmetric in (h1, h2), zero at h1==h2, finite/positive for el in [0, 90]."""
    itu676.change_version(version)
    h_hi = 2.0 if version <= 5 else 5.0
    els = np.array([0.0, 2.0, 5.0, 10.0, 30.0, 90.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a_12 = itu676.gaseous_attenuation_inclined_path(20.0, els, 7.5, 1013.25, 288.15, 0.0, h_hi, mode="approx")
        a_21 = itu676.gaseous_attenuation_inclined_path(20.0, els, 7.5, 1013.25, 288.15, h_hi, 0.0, mode="approx")
        a_eq = itu676.gaseous_attenuation_inclined_path(20.0, els, 7.5, 1013.25, 288.15, 1.0, 1.0, mode="approx")
        a_ex = itu676.gaseous_attenuation_inclined_path(20.0, els, 7.5, 1013.25, 288.15, 0.0, h_hi, mode="exact")

    arr_12 = assert_all_finite(a_12, label=f"v{version} inclined h1<h2")
    arr_21 = assert_all_finite(a_21, label=f"v{version} inclined h1>h2")
    arr_eq = assert_all_finite(a_eq, label=f"v{version} inclined h1==h2")
    arr_ex = assert_all_finite(a_ex, label=f"v{version} inclined exact")

    assert_non_negative(arr_12, label=f"v{version} inclined h1<h2")
    assert_non_negative(arr_ex, label=f"v{version} inclined exact")
    np.testing.assert_allclose(arr_12, arr_21, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(arr_eq, 0.0, atol=1e-12)
    assert_monotone(els, arr_12, direction="non_increasing", label=f"v{version} inclined vs el")


@pytest.mark.parametrize("version", [3, 5, 6, 13])
def test_inclined_path_altitude_limit_raises(version: int) -> None:
    """Inclined-path raises ValueError above 2 km (v3-5) or 10 km (v6-13)."""
    itu676.change_version(version)
    h_max = 2.0 if version <= 5 else 10.0
    with pytest.raises(ValueError, match="altitude"):
        itu676.gaseous_attenuation_inclined_path(20.0, 30.0, 7.5, 1013.25, 288.15, 0.0, h_max + 0.1)


# ---------------------------------------------------------------------------
# 5. Scalar vs array consistency & Astropy unit conversions
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [0, 3, 5, 8, 11, 12, 13])
def test_scalar_vs_array_and_astropy_units(version: int) -> None:
    """Scalar calls match vectorized slices, and equivalent Astropy units produce identical outputs."""
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        s_g0 = itu676.gamma0_exact(20.0, 1013.25, 7.5, 288.15)
        a_g0 = itu676.gamma0_exact(np.array([10.0, 20.0, 30.0]), 1013.25, 7.5, 288.15)
        assert_scalar_matches_array(s_g0, a_g0, index=1, label=f"v{version} gamma0_exact")

        base_t = itu676.gaseous_attenuation_terrestrial_path(1.0, 20.0, 10.0, 7.5, 1013.25, 288.15)
        conv_t = itu676.gaseous_attenuation_terrestrial_path(
            1000.0 * u.m,
            20000.0 * u.MHz,
            np.deg2rad(10.0) * u.rad,
            0.0075 * u.kg / u.m**3,
            101325.0 * u.Pa,
            288.15 * u.K,
        )
        np.testing.assert_allclose(to_float_array(base_t), to_float_array(conv_t), rtol=1e-6)

        g_k = itu676.gamma0_exact(20.0, 1013.25, 7.5, 288.15 * u.K)
        g_c = itu676.gamma0_exact(20.0, 1013.25, 7.5, 15.0 * u.deg_C)
        np.testing.assert_allclose(to_float_array(g_k), to_float_array(g_c), rtol=1e-6)
