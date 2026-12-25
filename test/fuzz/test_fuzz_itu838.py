"""Aggressive deterministic fuzz tests for ``itur.models.itu838``.

Covers all Recommendation ITU-R P.838 versions (0, 1, 2, 3) and all public
model functions (``rain_specific_attenuation_coefficients`` and
``rain_specific_attenuation``).

Confirmed bugs / inconsistencies are tracked with
``@pytest.mark.xfail(reason="...", strict=True)`` so CI stays green while
detecting when each issue is fixed.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu838

from .fuzz_utils import (
    assert_all_finite,
    assert_boundary_jump_free,
    assert_continuous,
    assert_in_range,
    assert_monotone,
    assert_scalar_matches_array,
    make_rng,
    to_float_array,
)

VERSIONS = [0, 1, 2, 3]

# Table 1 frequency knots in P.838-0 and P.838-1 (GHz).
TABLE_KNOTS_V01 = [
    1,
    2,
    4,
    6,
    7,
    8,
    10,
    12,
    15,
    20,
    25,
    30,
    35,
    40,
    45,
    50,
    60,
    70,
    80,
    90,
    100,
    120,
    150,
    200,
    300,
    400,
]


def _f_max(version: int) -> float:
    return 1000.0 if version >= 2 else 400.0


# ---------------------------------------------------------------------------
# Dense valid-domain sweeps, continuity, and table-knot boundaries
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
def test_dense_frequency_sweep_invariants(version: int) -> None:
    """Coefficients remain finite, positive, bounded, smooth, and warning-free."""
    itu838.change_version(version)
    f_hi = _f_max(version)
    fs = np.geomspace(1.0, f_hi, 2000)
    # P.838-2's curve fit exceeds 2.0 above 400 GHz (tracked separately as xfail).
    k_upper = 6.0 if version == 2 else 2.0

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for el in (0.0, 30.0, 60.0, 90.0):
            for tau in (0.0, 45.0, 90.0):
                k, alpha = itu838.rain_specific_attenuation_coefficients(fs, el, tau)
                assert_in_range(k, 1e-5, k_upper, label=f"v{version} k el={el} tau={tau}")
                assert_in_range(alpha, 0.5, 2.0, label=f"v{version} alpha el={el} tau={tau}")
                assert_continuous(fs, k, abs_tol=0.05, rel_tol=0.05, label=f"v{version} k el={el} tau={tau}")
                assert_continuous(fs, alpha, abs_tol=0.02, rel_tol=0.02, label=f"v{version} alpha el={el} tau={tau}")

                gamma = itu838.rain_specific_attenuation(25.0, fs, el, tau)
                assert gamma.unit == u.dB / u.km
                assert_all_finite(gamma, label=f"v{version} gamma el={el} tau={tau}")
                assert_in_range(gamma, 0.0, 100.0, label=f"v{version} gamma el={el} tau={tau}")
                assert_continuous(fs, gamma, abs_tol=0.5, rel_tol=0.05, label=f"v{version} gamma el={el} tau={tau}")

    assert caught == [], f"Unexpected warning(s) inside [1, {f_hi}] GHz for v{version}: {[str(w.message) for w in caught]}"


@pytest.mark.parametrize("version", [0, 1])
def test_table_knot_boundary_continuity_v01(version: int) -> None:
    """Log-log / log-lin interpolation is continuous across every Table 1 knot."""
    itu838.change_version(version)
    for knot in TABLE_KNOTS_V01[1:-1]:
        for tau, pol in ((0.0, "H"), (90.0, "V")):
            assert_boundary_jump_free(
                lambda f, t=tau: itu838.rain_specific_attenuation_coefficients(f, 0.0, t)[0],
                float(knot),
                eps=1e-4,
                abs_tol=1e-4,
                rel_tol=1e-3,
                label=f"v{version} k{pol} knot={knot}",
            )
            assert_boundary_jump_free(
                lambda f, t=tau: itu838.rain_specific_attenuation_coefficients(f, 0.0, t)[1],
                float(knot),
                eps=1e-4,
                abs_tol=1e-4,
                rel_tol=1e-3,
                label=f"v{version} alpha{pol} knot={knot}",
            )


def test_v0_matches_v1_bit_identical() -> None:
    """P.838-0 delegates to P.838-1 and must match exactly across [1, 400] GHz."""
    fs = np.geomspace(1.0, 400.0, 500)
    itu838.change_version(0)
    k0, a0 = itu838.rain_specific_attenuation_coefficients(fs, 25.0, 30.0)
    g0 = itu838.rain_specific_attenuation(12.5, fs, 25.0, 30.0).value

    itu838.change_version(1)
    k1, a1 = itu838.rain_specific_attenuation_coefficients(fs, 25.0, 30.0)
    g1 = itu838.rain_specific_attenuation(12.5, fs, 25.0, 30.0).value

    np.testing.assert_array_equal(k0, k1)
    np.testing.assert_array_equal(a0, a1)
    np.testing.assert_array_equal(g0, g1)


@pytest.mark.parametrize("version", VERSIONS)
def test_reference_table_spot_checks(version: int) -> None:
    """Spot-check computed H/V coefficients against published ITU-R P.838 tables."""
    itu838.change_version(version)
    if version in (0, 1):
        # P.838-0 / P.838-1 Table 1
        samples = [
            (1.0, 0.0000387, 0.912, 0.0000352, 0.880),
            (10.0, 0.0101, 1.276, 0.00887, 1.264),
            (40.0, 0.350, 0.939, 0.310, 0.929),
            (100.0, 1.12, 0.743, 1.06, 0.744),
            (400.0, 1.32, 0.683, 1.31, 0.684),
        ]
        rtol = 1e-12
    elif version == 2:
        # P.838-2 Table 1 (1..400 GHz) vs eqs. (2)-(3) curve fit
        samples = [
            (1.0, 0.0000387, 0.9122, 0.0000352, 0.8801),
            (10.0, 0.01006, 1.2747, 0.008853, 1.2636),
            (40.0, 0.3504, 0.9394, 0.3104, 0.9293),
            (100.0, 1.1142, 0.7434, 1.0603, 0.7434),
            (400.0, 1.3163, 0.6840, 1.3059, 0.6849),
        ]
        rtol = 1e-3
    else:
        # P.838-3 Table 5 (1..1000 GHz) vs eqs. (2)-(3) curve fit
        samples = [
            (1.0, 0.0000259, 0.9691, 0.0000308, 0.8592),
            (10.0, 0.01217, 1.2571, 0.01129, 1.2156),
            (40.0, 0.4431, 0.8673, 0.4274, 0.8421),
            (100.0, 1.3671, 0.6815, 1.3680, 0.6765),
            (1000.0, 1.3795, 0.6396, 1.3822, 0.6365),
        ]
        rtol = 1e-3

    for f, kH_exp, aH_exp, kV_exp, aV_exp in samples:
        kH, aH = itu838.rain_specific_attenuation_coefficients(f, 0.0, 0.0)
        kV, aV = itu838.rain_specific_attenuation_coefficients(f, 0.0, 90.0)
        assert np.isclose(kH, kH_exp, rtol=rtol), f"v{version} kH({f}): {kH} vs {kH_exp}"
        assert np.isclose(aH, aH_exp, rtol=rtol), f"v{version} aH({f}): {aH} vs {aH_exp}"
        assert np.isclose(kV, kV_exp, rtol=rtol), f"v{version} kV({f}): {kV} vs {kV_exp}"
        assert np.isclose(aV, aV_exp, rtol=rtol), f"v{version} aV({f}): {aV} vs {aV_exp}"


# ---------------------------------------------------------------------------
# Randomized fuzzing, convex-hull, power-law, and monotonicity invariants
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
def test_random_fuzz_convex_hull_and_power_law(version: int) -> None:
    """Randomized valid inputs obey convex-hull bounds and gamma_R = k * R**alpha."""
    itu838.change_version(version)
    rng = make_rng(20261225 + version)
    n = 1000
    fs = 10.0 ** rng.uniform(0.0, np.log10(_f_max(version)), n)
    els = rng.uniform(-90.0, 90.0, n)
    taus = rng.uniform(-180.0, 180.0, n)
    Rs = np.where(rng.random(n) < 0.05, 0.0, 10.0 ** rng.uniform(-4.0, np.log10(500.0), n))

    kH, aH = itu838.rain_specific_attenuation_coefficients(fs, 0.0, 0.0)
    kV, aV = itu838.rain_specific_attenuation_coefficients(fs, 0.0, 90.0)
    k, alpha = itu838.rain_specific_attenuation_coefficients(fs, els, taus)

    assert_all_finite(k, label=f"v{version} k")
    assert_all_finite(alpha, label=f"v{version} alpha")
    assert np.all(k > 0.0)
    assert np.all(alpha > 0.0)

    k_lo, k_hi = np.minimum(kH, kV), np.maximum(kH, kV)
    a_lo, a_hi = np.minimum(aH, aV), np.maximum(aH, aV)
    assert np.all((k >= k_lo - 1e-15) & (k <= k_hi + 1e-15))
    assert np.all((alpha >= a_lo - 1e-15) & (alpha <= a_hi + 1e-15))

    gamma = itu838.rain_specific_attenuation(Rs, fs, els, taus)
    assert gamma.unit == u.dB / u.km
    gamma_vals = assert_all_finite(gamma, label=f"v{version} gamma")
    assert np.all(gamma_vals >= 0.0)
    expected = np.where(Rs == 0.0, 0.0, k * np.power(Rs, alpha))
    np.testing.assert_allclose(gamma_vals, expected, rtol=1e-12, atol=1e-15)

    # Identities at R = 0 and R = 1.
    g0 = itu838.rain_specific_attenuation(0.0, fs, els, taus)
    g1 = itu838.rain_specific_attenuation(1.0, fs, els, taus)
    np.testing.assert_array_equal(g0.value, 0.0)
    np.testing.assert_allclose(g1.value, k, rtol=1e-14, atol=1e-15)


@pytest.mark.parametrize("version", VERSIONS)
def test_monotonicity_vs_rain_rate(version: int) -> None:
    """Specific attenuation increases monotonically with rain rate R >= 0."""
    itu838.change_version(version)
    Rs = np.concatenate(([0.0], np.geomspace(1e-6, 500.0, 200)))
    for f in (1.0, 4.0, 10.0, 30.0, 100.0, _f_max(version)):
        for el, tau in ((0.0, 0.0), (0.0, 90.0), (35.0, 45.0), (90.0, 0.0)):
            gamma = itu838.rain_specific_attenuation(Rs, f, el, tau)
            assert_monotone(
                Rs,
                gamma,
                direction="non_decreasing",
                atol=1e-15,
                label=f"v{version} f={f} el={el} tau={tau}",
            )


# ---------------------------------------------------------------------------
# Polarization and elevation symmetries
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
def test_polarization_and_elevation_symmetries(version: int) -> None:
    """Verify exact symmetries of eqs. (4)-(5) over el and tau."""
    itu838.change_version(version)
    fs = np.array([1.5, 5.0, 10.0, 20.0, 35.0, 60.0, 150.0, _f_max(version)])

    kH, aH = itu838.rain_specific_attenuation_coefficients(fs, 0.0, 0.0)
    kV, aV = itu838.rain_specific_attenuation_coefficients(fs, 0.0, 90.0)

    # tau = 180 == 0 (H), tau = -90 == 90 (V)
    for tau, exp in ((180.0, (kH, aH)), (-180.0, (kH, aH)), (-90.0, (kV, aV)), (270.0, (kV, aV))):
        k, a = itu838.rain_specific_attenuation_coefficients(fs, 0.0, tau)
        np.testing.assert_allclose(k, exp[0], rtol=1e-13, atol=1e-15)
        np.testing.assert_allclose(a, exp[1], rtol=1e-13, atol=1e-15)

    # Circular polarization (tau = 45, -45, 135) is independent of elevation.
    k_ref, a_ref = itu838.rain_specific_attenuation_coefficients(fs, 0.0, 45.0)
    for el in (-90.0, -30.0, 17.5, 60.0, 90.0):
        for tau in (-45.0, 45.0, 135.0):
            k, a = itu838.rain_specific_attenuation_coefficients(fs, el, tau)
            np.testing.assert_allclose(k, k_ref, rtol=1e-13, atol=1e-15)
            np.testing.assert_allclose(a, a_ref, rtol=1e-13, atol=1e-15)

    # Zenith / nadir (el = +-90) is independent of tau and equals circular pol.
    for el in (-90.0, 90.0):
        for tau in (0.0, 15.0, 45.0, 73.0, 90.0):
            k, a = itu838.rain_specific_attenuation_coefficients(fs, el, tau)
            np.testing.assert_allclose(k, k_ref, rtol=1e-13, atol=1e-15)
            np.testing.assert_allclose(a, a_ref, rtol=1e-13, atol=1e-15)

    # Elevation evenness, reflection about 90 deg, and 360 deg periodicity; tau evenness and 180 deg periodicity.
    k_base, a_base = itu838.rain_specific_attenuation_coefficients(fs, 32.0, 27.0)
    for el, tau in ((-32.0, 27.0), (148.0, 27.0), (392.0, 27.0), (32.0, -27.0), (32.0, 207.0), (32.0, -153.0)):
        k, a = itu838.rain_specific_attenuation_coefficients(fs, el, tau)
        np.testing.assert_allclose(k, k_base, rtol=1e-13, atol=1e-15)
        np.testing.assert_allclose(a, a_base, rtol=1e-13, atol=1e-15)


# ---------------------------------------------------------------------------
# Scalar vs array, broadcasting, return types, and Astropy units
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
def test_scalar_vs_array_and_broadcasting(version: int) -> None:
    """Scalar, 0D, 1D, 2D, list, tuple, and broadcast calls agree identically."""
    itu838.change_version(version)

    fs = np.array([2.5, 10.0, 35.0, 120.0])
    els = np.array([0.0, 25.0, 60.0, 90.0])
    taus = np.array([0.0, 30.0, 45.0, 90.0])
    Rs = np.array([0.0, 5.0, 25.0, 100.0])

    k_arr, a_arr = itu838.rain_specific_attenuation_coefficients(fs, els, taus)
    g_arr = itu838.rain_specific_attenuation(Rs, fs, els, taus)

    for i in range(fs.size):
        k_s, a_s = itu838.rain_specific_attenuation_coefficients(float(fs[i]), float(els[i]), float(taus[i]))
        assert isinstance(k_s, float)
        assert isinstance(a_s, float)
        assert_scalar_matches_array(k_s, k_arr, index=i, rtol=1e-12, atol=1e-15, label=f"v{version} k[{i}]")
        assert_scalar_matches_array(a_s, a_arr, index=i, rtol=1e-12, atol=1e-15, label=f"v{version} a[{i}]")

        g_s = itu838.rain_specific_attenuation(float(Rs[i]), float(fs[i]), float(els[i]), float(taus[i]))
        assert isinstance(g_s, u.Quantity)
        assert g_s.unit == u.dB / u.km
        assert g_s.shape == ()
        assert_scalar_matches_array(g_s, g_arr, index=i, rtol=1e-12, atol=1e-15, label=f"v{version} g[{i}]")

    # 2D broadcast shapes.
    kb, ab = itu838.rain_specific_attenuation_coefficients(fs[:, None], els[None, :], 15.0)
    gb = itu838.rain_specific_attenuation(Rs[:, None, None], fs[None, :, None], els[None, None, :], 15.0)
    assert kb.shape == (4, 4)
    assert ab.shape == (4, 4)
    assert gb.shape == (4, 4, 4)
    assert_scalar_matches_array(
        itu838.rain_specific_attenuation(float(Rs[2]), float(fs[1]), float(els[3]), 15.0),
        gb,
        index=(2, 1, 3),
        rtol=1e-12,
        atol=1e-15,
    )

    # Empty, 0D, length-1, list, tuple, float32, and int64 inputs.
    ke, ae = itu838.rain_specific_attenuation_coefficients(np.array([]), 30.0, 45.0)
    ge = itu838.rain_specific_attenuation(np.array([]), 10.0, 30.0, 45.0)
    assert ke.shape == (0,) and ae.shape == (0,) and ge.shape == (0,)

    k0, a0 = itu838.rain_specific_attenuation_coefficients(np.array(10.0), np.array(30.0), np.array(45.0))
    assert isinstance(k0, float) and isinstance(a0, float)

    k1, a1 = itu838.rain_specific_attenuation_coefficients(np.array([10.0]), 30.0, 45.0)
    assert k1.shape == (1,) and a1.shape == (1,)
    assert_scalar_matches_array(k0, k1, index=0, rtol=1e-12)
    assert_scalar_matches_array(a0, a1, index=0, rtol=1e-12)

    kt, at = itu838.rain_specific_attenuation_coefficients((10.0, 35.0), (30, 60), [0, 45])
    assert kt.shape == (2,) and at.shape == (2,)

    kf32, af32 = itu838.rain_specific_attenuation_coefficients(np.float32(10.0), np.float32(30.0), np.float32(45.0))
    assert np.isclose(kf32, k0, rtol=1e-6)
    assert np.isclose(af32, a0, rtol=1e-6)


@pytest.mark.parametrize("version", VERSIONS)
def test_astropy_unit_conversions_and_rejections(version: int) -> None:
    """Equivalent Astropy units agree; incompatible units raise UnitConversionError."""
    itu838.change_version(version)
    k_ref, a_ref = itu838.rain_specific_attenuation_coefficients(10.0, 30.0, 45.0)
    g_ref = itu838.rain_specific_attenuation(10.0, 10.0, 30.0, 45.0)

    for f_q in (1e10 * u.Hz, 1e7 * u.kHz, 1e4 * u.MHz, 10.0 * u.GHz, 0.01 * u.THz):
        for el_q in (30.0 * u.deg, (np.pi / 6.0) * u.rad, 1800.0 * u.arcmin):
            for tau_q in (45.0 * u.deg, (np.pi / 4.0) * u.rad, 3.0 * u.hourangle):
                k, a = itu838.rain_specific_attenuation_coefficients(f_q, el_q, tau_q)
                assert np.isclose(k, k_ref, rtol=1e-12)
                assert np.isclose(a, a_ref, rtol=1e-12)

    for r_q in (
        10.0 * u.mm / u.hr,
        (10.0 / 3600.0) * u.mm / u.s,
        240.0 * u.mm / u.d,
        (10.0 / 3.6e6) * u.m / u.s,
        10.0 * u.L / (u.m**2 * u.hr),
        (10.0 / 25.4) * u.imperial.inch / u.hr,
    ):
        g = itu838.rain_specific_attenuation(r_q, 10000.0 * u.MHz, (np.pi / 6.0) * u.rad, (np.pi / 4.0) * u.rad)
        assert g.unit == u.dB / u.km
        assert np.isclose(g.value, g_ref.value, rtol=1e-12)

    # Mixed-unit sequence of Quantities.
    km, am = itu838.rain_specific_attenuation_coefficients([10.0 * u.GHz, 20000.0 * u.MHz], 30.0 * u.deg, 45.0 * u.deg)
    k2, a2 = itu838.rain_specific_attenuation_coefficients(20.0, 30.0, 45.0)
    np.testing.assert_allclose(km, [k_ref, k2], rtol=1e-12)
    np.testing.assert_allclose(am, [a_ref, a2], rtol=1e-12)

    # Incompatible units must fail loudly.
    with pytest.raises(u.UnitConversionError):
        itu838.rain_specific_attenuation_coefficients(10.0 * u.m, 30.0, 45.0)
    with pytest.raises(u.UnitConversionError):
        itu838.rain_specific_attenuation_coefficients(10.0 * u.dimensionless_unscaled, 30.0, 45.0)
    with pytest.raises(u.UnitConversionError):
        itu838.rain_specific_attenuation_coefficients(10.0 * u.GHz, 30.0 * u.deg_C, 45.0)
    with pytest.raises(u.UnitConversionError):
        itu838.rain_specific_attenuation_coefficients(10.0 * u.GHz, 30.0, 45.0 * u.GHz)
    with pytest.raises(u.UnitConversionError):
        itu838.rain_specific_attenuation(10.0 * u.km, 10.0 * u.GHz, 30.0, 45.0)


# ---------------------------------------------------------------------------
# Invalid inputs, warnings, and version selection
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", VERSIONS)
def test_invalid_inputs_return_nan_cleanly(version: int) -> None:
    """Invalid f, R, el, tau return NaN cleanly without corrupting valid array entries."""
    itu838.change_version(version)

    for bad_f in (0.0, -0.0, -5.0, np.nan, np.inf, -np.inf):
        k, a = itu838.rain_specific_attenuation_coefficients(bad_f, 30.0, 45.0)
        assert np.isnan(k) and np.isnan(a)
        assert np.isnan(itu838.rain_specific_attenuation(10.0, bad_f, 30.0, 45.0).value)
        assert np.isnan(itu838.rain_specific_attenuation(0.0, bad_f, 30.0, 45.0).value)

    for bad_r in (-1.0, np.nan, np.inf, -np.inf):
        assert np.isnan(itu838.rain_specific_attenuation(bad_r, 10.0, 30.0, 45.0).value)

    for bad_ang in (np.nan, np.inf, -np.inf):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            k1, a1 = itu838.rain_specific_attenuation_coefficients(10.0, bad_ang, 45.0)
            k2, a2 = itu838.rain_specific_attenuation_coefficients(10.0, 30.0, bad_ang)
            g1 = itu838.rain_specific_attenuation(0.0, 10.0, bad_ang, 45.0).value
            g2 = itu838.rain_specific_attenuation(0.0, 10.0, 30.0, bad_ang).value
        assert np.isnan(k1) and np.isnan(a1) and np.isnan(k2) and np.isnan(a2)
        assert np.isnan(g1) and np.isnan(g2)

    # Mixed array preserves valid entries and matches scalar calls element-wise.
    f_mix = np.array([10.0, -5.0, 0.0, np.nan, np.inf, 20.0])
    k_mix, a_mix = itu838.rain_specific_attenuation_coefficients(f_mix, 30.0, 45.0)
    assert np.isfinite(k_mix[0]) and np.isfinite(k_mix[5])
    assert np.all(np.isnan(k_mix[1:5])) and np.all(np.isnan(a_mix[1:5]))


@pytest.mark.parametrize("version", [0, 1, 3])
def test_out_of_range_frequency_warns(version: int) -> None:
    """Frequencies outside the documented band emit a RuntimeWarning."""
    itu838.change_version(version)
    f_hi = _f_max(version)
    for f_bad in (0.5, f_hi + 1.0):
        with pytest.warns(RuntimeWarning, match="only valid for frequencies"):
            itu838.rain_specific_attenuation_coefficients(f_bad, 30.0, 45.0)


@pytest.mark.parametrize("bad_version", [-1, 4, 3.5, "3"])
def test_change_version_rejects_invalid(bad_version: object) -> None:
    """Invalid version numbers raise ValueError."""
    with pytest.raises(ValueError, match="not implemented"):
        itu838.change_version(bad_version)  # type: ignore[arg-type]


# ---------------------------------------------------------------------------
# Confirmed bugs / inconsistencies (strict xfail)
# ---------------------------------------------------------------------------


@pytest.mark.xfail(
    reason=(
        "BUG itu838.py:49: P.838-2 sets f_max=1000 GHz, but Rec. ITU-R P.838-2 "
        "Table 1 and Figures 1-4 stop at 400 GHz; no warning is emitted for 400 < f <= 1000 GHz."
    ),
    strict=True,
)
def test_v2_warns_above_400ghz() -> None:
    """P.838-2 should warn when frequency exceeds its 400 GHz table/figure limit."""
    itu838.change_version(2)
    with pytest.warns(RuntimeWarning, match="only valid for frequencies"):
        itu838.rain_specific_attenuation_coefficients(1000.0, 0.0, 0.0)


@pytest.mark.xfail(
    reason=(
        "BUG itu838.py:49,172-214: P.838-2 curve fit diverges above 400 GHz "
        "(kH=5.3438, kV=2.9928 at 1000 GHz vs Table 1 kH=1.3163 at 400 GHz and "
        "P.838-3 kH=1.3795 at 1000 GHz) while claiming validity to 1000 GHz."
    ),
    strict=True,
)
def test_v2_no_wild_divergence_in_400_to_1000ghz() -> None:
    """P.838-2 kH and kV should stay physically bounded (<= 2.0) across its allowed range."""
    itu838.change_version(2)
    fs = np.linspace(400.0, 1000.0, 200)
    kH, _ = itu838.rain_specific_attenuation_coefficients(fs, 0.0, 0.0)
    kV, _ = itu838.rain_specific_attenuation_coefficients(fs, 0.0, 90.0)
    assert_in_range(kH, 0.0, 2.0, label="v2 kH [400, 1000] GHz")
    assert_in_range(kV, 0.0, 2.0, label="v2 kV [400, 1000] GHz")


@pytest.mark.xfail(
    reason=(
        "BUG itu838.py:229-231: In P.838-2, extreme low positive frequency (f <= 1e-165 GHz) "
        "underflows KH/KV to 0.0, dividing 0/0 in alpha -> NaN with RuntimeWarning; "
        "rain_specific_attenuation then returns gamma_R(0)=NaN, gamma_R(1)=0.0, gamma_R(2)=NaN."
    ),
    strict=True,
)
def test_extreme_low_freq_v2_no_nan_or_divzero() -> None:
    """Extreme positive low frequency in v2 should not divide by zero or break R=0."""
    itu838.change_version(2)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        k, alpha = itu838.rain_specific_attenuation_coefficients(1e-170, 0.0, 0.0)
        g0 = float(to_float_array(itu838.rain_specific_attenuation(0.0, 1e-170, 0.0, 0.0)))
    assert not any("divide" in str(w.message).lower() for w in caught)
    assert np.isfinite(k) and np.isfinite(alpha) and np.isfinite(g0)


@pytest.mark.xfail(
    reason=(
        "BUG itu838.py:207-231: In P.838-2, extreme high finite frequency (f >= 1e160 GHz) "
        "overflows KH/KV to inf, yielding inf-inf -> NaN for both k and alpha."
    ),
    strict=True,
)
def test_extreme_high_freq_v2_no_overflow_nan() -> None:
    """Extreme high finite frequency in v2 should not overflow into NaN."""
    itu838.change_version(2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        k, alpha = itu838.rain_specific_attenuation_coefficients(1e160, 0.0, 0.0)
    assert np.isfinite(k) and np.isfinite(alpha)


@pytest.mark.parametrize(
    ("version", "f", "tau"),
    [
        pytest.param(
            2,
            1e100,
            0.0,
            marks=pytest.mark.xfail(
                reason=(
                    "BUG itu838.py:216-231: v2 extrapolation at f=1e100 GHz yields "
                    "alphaH=-7.12 < 0 (gamma_R decreases with R)."
                ),
                strict=True,
            ),
        ),
        pytest.param(
            3,
            1e-10,
            0.0,
            marks=pytest.mark.xfail(
                reason=(
                    "BUG itu838.py:142-157: v3 extrapolation at f=1e-10 GHz yields "
                    "alphaH=-8.38 < 0 (gamma_R decreases with R)."
                ),
                strict=True,
            ),
        ),
        pytest.param(
            3,
            1e50,
            90.0,
            marks=pytest.mark.xfail(
                reason=(
                    "BUG itu838.py:142-157: v3 extrapolation at f=1e50 GHz yields alphaV=-1.85 < 0 (gamma_R decreases with R)."
                ),
                strict=True,
            ),
        ),
    ],
)
def test_extreme_freq_no_negative_alpha(version: int, f: float, tau: float) -> None:
    """Extrapolated frequencies should not produce negative alpha or decreasing gamma_R(R)."""
    itu838.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        _, alpha = itu838.rain_specific_attenuation_coefficients(f, 0.0, tau)
    assert alpha > 0.0


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.xfail(
    reason=(
        "BUG itu838.py:71: np.asarray(R, dtype=float) silently strips numpy.ma.MaskedArray "
        "masks, computing rain attenuation from masked entries instead of preserving mask or NaN."
    ),
    strict=True,
)
def test_masked_array_preserves_mask(version: int) -> None:
    """Masked entries in a numpy MaskedArray must remain masked or become NaN."""
    itu838.change_version(version)
    R = np.ma.array([10.0, 20.0], mask=[False, True])
    res = itu838.rain_specific_attenuation(R, 10.0, 30.0, 45.0)
    is_masked = np.ma.isMaskedArray(res.value) and bool(np.ma.getmaskarray(res.value)[1])
    assert is_masked or np.isnan(float(res.value[1]))


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.xfail(
    reason=(
        "BUG itu838.py:45,71 & itur/utils.py:264-265: prepare_quantity(None, ...) returns None "
        "and np.asarray(None, dtype=float) silently turns it into NaN instead of raising TypeError/ValueError."
    ),
    strict=True,
)
def test_none_input_raises(version: int) -> None:
    """Passing None for required numeric inputs should raise TypeError or ValueError."""
    itu838.change_version(version)
    with pytest.raises((TypeError, ValueError)):
        itu838.rain_specific_attenuation_coefficients(None, 30.0, 45.0)  # type: ignore[arg-type]
