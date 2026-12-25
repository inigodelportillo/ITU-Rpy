"""Deterministic fuzz and invariant tests for ITU-R P.1623 (versions 0 and 1).

Covers all seven public model functions in ``itur.models.itu1623``:
- ``fade_duration_probability``
- ``fade_duration_cummulative_probability``
- ``fade_duration_number_fades``
- ``fade_duration_total_exceedance_time``
- ``fade_duration``
- ``fade_slope``
- ``fade_depth``

Every confirmed real defect in ``itur/models/itu1623.py`` is tracked with
``@pytest.mark.xfail(strict=True)`` so CI stays green while alerting as soon
as a bug is fixed. Spec-faithful quirks (such as ``p > 1`` for ``D < 1 s``,
``F < p`` near ``D = 1 s``, and ``gamma > 1`` / pole behavior above 50 GHz)
are characterized directly and documented in ``findings_itu1623.md``.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu1623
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

ALL_VERSIONS = [0, 1]

# Reference attenuation CDF from ITU-Rpy's fade_depth docstring example.
REF_POFA = np.array(
    [50.0, 30.0, 20.0, 10.0, 5.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001]
)
REF_A = np.array(
    [0.4, 0.6, 0.8, 1.8, 2.7, 3.5, 4.2, 5.7, 7.4, 9.0, 10.6, 14.0, 18.3, 22.3, 25.8, 32.6, 40.1, 46.1, 50.8, 58.8]
)


def _set_version(version: int) -> None:
    itu1623.change_version(version)
    assert itu1623.get_version() == version


def _compute_dt(A: float, el: float, f: float) -> float:
    """Compute P.1623-1 boundary duration Dt (Eqs. 1-6) for discontinuity tests."""
    D_0 = 80.0 * (el**-0.4) * (f**1.4) * (A**-0.39)
    sigma = 1.85 * (f**-0.05) * (A**-0.027)
    gamma = 0.055 * (f**0.65) * (A**-0.003)
    p1 = 0.885 * gamma - 0.814
    p2 = -1.05 * (gamma**2) + 2.23 * gamma - 1.61
    return float(D_0 * np.exp(p1 * sigma**2 + p2 * sigma - 0.39))


@pytest.fixture(autouse=True)
def _restore_default_version():
    yield
    itu1623.change_version(1)


# ---------------------------------------------------------------------------
# Version parity (P.1623-0 vs P.1623-1)
# ---------------------------------------------------------------------------


def test_version_0_and_1_parity() -> None:
    """Confirm v0 and v1 produce identical outputs across all 7 public functions."""
    D = np.array([1.0, 10.0, 60.0, 300.0])
    A, el, f, T_tot = 10.0, 30.0, 20.0, 1.0e4
    z = np.array([-0.2, 0.0, 0.05, 0.2])

    results: dict[int, tuple] = {}
    for v in ALL_VERSIONS:
        _set_version(v)
        results[v] = (
            itu1623.fade_duration(D, A, el, f, T_tot),
            itu1623.fade_duration_probability(D, A, el, f).value,
            itu1623.fade_duration_cummulative_probability(D, A, el, f).value,
            itu1623.fade_duration_number_fades(D, A, el, f, T_tot).value,
            itu1623.fade_duration_total_exceedance_time(D, A, el, f, T_tot).value,
            itu1623.fade_slope(z, A, 0.02, 2.0),
            itu1623.fade_depth(25.0, 60.0, REF_A, REF_POFA, 38.5, 28.0),
        )

    for idx in range(5):
        np.testing.assert_array_equal(results[0][idx], results[1][idx])
    for s0, s1 in zip(results[0][5], results[1][5], strict=True):
        np.testing.assert_array_equal(s0, s1)
    assert results[0][6] == results[1][6]


def test_invalid_version_raises() -> None:
    with pytest.raises(ValueError, match="not implemented"):
        itu1623.change_version(2)


# ---------------------------------------------------------------------------
# Fade duration: randomized domain fuzzing, bounds, units, and identities
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_duration_random_valid_domain(version: int) -> None:
    """In the recommended domain, p, F in [0, 1], N >= 0, and 0 <= T <= T_tot."""
    _set_version(version)
    rng = make_rng(162300 + version)
    n = 1000
    D = 10.0 ** rng.uniform(0.0, 5.0, size=n)
    A = 10.0 ** rng.uniform(-2.0, 2.5, size=n)
    el = rng.uniform(5.0, 60.0, size=n)
    f = rng.uniform(10.0, 50.0, size=n)
    T_tot = 10.0 ** rng.uniform(-1.0, 8.0, size=n)

    p, F, N, T = itu1623.fade_duration(D, A, el, f, T_tot)

    assert_in_range(p, 0.0, 1.0, label=f"v{version} p")
    assert_in_range(F, 0.0, 1.0, label=f"v{version} F")
    assert_non_negative(assert_all_finite(N, label=f"v{version} N"), label=f"v{version} N")
    assert_in_range(T / T_tot, 0.0, 1.0, atol=1e-12, label=f"v{version} T/T_tot")
    np.testing.assert_allclose(T, T_tot * F, rtol=1e-12, atol=0.0)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_duration_wrappers_match_core_and_units(version: int) -> None:
    """All four convenience wrappers match fade_duration and return proper units."""
    _set_version(version)
    D = np.array([1.0, 5.0, 33.15, 120.0, 1000.0])
    A, el, f, T_tot = 10.0, 30.0, 20.0, 1.5e4

    p_ref, F_ref, N_ref, T_ref = itu1623.fade_duration(D, A, el, f, T_tot)

    p_q = itu1623.fade_duration_probability(D, A, el, f)
    F_q = itu1623.fade_duration_cummulative_probability(D, A, el, f)
    N_q = itu1623.fade_duration_number_fades(D, A, el, f, T_tot)
    T_q = itu1623.fade_duration_total_exceedance_time(D, A, el, f, T_tot)

    assert p_q.unit == u.dimensionless_unscaled
    assert F_q.unit == u.dimensionless_unscaled
    assert N_q.unit == u.dimensionless_unscaled
    assert T_q.unit == u.s

    np.testing.assert_allclose(p_q.value, p_ref, rtol=1e-12, atol=0.0)
    np.testing.assert_allclose(F_q.value, F_ref, rtol=1e-12, atol=0.0)
    np.testing.assert_allclose(N_q.value, N_ref, rtol=1e-12, atol=0.0)
    np.testing.assert_allclose(T_q.value, T_ref, rtol=1e-12, atol=0.0)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_duration_unit_conversions(version: int) -> None:
    """Equivalent Astropy Quantity units yield identical numerical results."""
    _set_version(version)
    ref_p = itu1623.fade_duration_probability(60.0, 10.0, 30.0, 20.0)
    ref_F = itu1623.fade_duration_cummulative_probability(60.0, 10.0, 30.0, 20.0)
    ref_N = itu1623.fade_duration_number_fades(60.0, 10.0, 30.0, 20.0, 3600.0)
    ref_T = itu1623.fade_duration_total_exceedance_time(60.0, 10.0, 30.0, 20.0, 3600.0)
    ref_all = itu1623.fade_duration(60.0, 10.0, 30.0, 20.0, 3600.0)

    q_args = (1.0 * u.min, 10.0 * u.dB, np.deg2rad(30.0) * u.rad, 20000.0 * u.MHz)
    q_t = 1.0 * u.h

    assert np.isclose(itu1623.fade_duration_probability(*q_args).value, ref_p.value, rtol=1e-12)
    assert np.isclose(itu1623.fade_duration_cummulative_probability(*q_args).value, ref_F.value, rtol=1e-12)
    assert np.isclose(itu1623.fade_duration_number_fades(*q_args, q_t).value, ref_N.value, rtol=1e-12)
    assert np.isclose(itu1623.fade_duration_total_exceedance_time(*q_args, q_t).to_value(u.s), ref_T.to_value(u.s), rtol=1e-12)
    np.testing.assert_allclose(itu1623.fade_duration(*q_args, q_t), ref_all, rtol=1e-12)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_duration_scalar_matches_array_and_shapes(version: int) -> None:
    """Scalar calls match vectorized calls across list, tuple, 1D, 2D, and empty inputs."""
    _set_version(version)
    D_vals = [1.0, 10.0, 100.0]
    D_2d = np.array([[1.0, 10.0], [100.0, 1000.0]])
    A, el, f, T_tot = 10.0, 30.0, 20.0, 1.0e4

    for fn_name, extra in (
        ("fade_duration_probability", ()),
        ("fade_duration_cummulative_probability", ()),
        ("fade_duration_number_fades", (T_tot,)),
        ("fade_duration_total_exceedance_time", (T_tot,)),
    ):
        fn = getattr(itu1623, fn_name)
        arr = fn(np.array(D_vals), A, el, f, *extra)
        lst = fn(D_vals, A, el, f, *extra)
        tup = fn(tuple(D_vals), A, el, f, *extra)
        np.testing.assert_allclose(lst.value, arr.value, rtol=1e-12)
        np.testing.assert_allclose(tup.value, arr.value, rtol=1e-12)
        for i, d_i in enumerate(D_vals):
            s = fn(d_i, A, el, f, *extra)
            assert_scalar_matches_array(s, arr, index=i, rtol=1e-12, label=f"v{version} {fn_name}")
        out_2d = fn(D_2d, A, el, f, *extra)
        assert out_2d.shape == (2, 2)
        assert fn([], A, el, f, *extra).shape == (0,)
        assert fn(np.array([]), A, el, f, *extra).shape == (0,)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_duration_monotonicity_and_derivative_identity(version: int) -> None:
    """p, F, N, T are non-increasing in D and satisfy dT/dD == D * dN/dD."""
    _set_version(version)
    D_grid = np.logspace(0.0, 4.5, 400)
    for f_val, el_val, A_val in ((10.0, 5.0, 0.5), (20.0, 30.0, 10.0), (50.0, 60.0, 50.0)):
        p, F, N, T = itu1623.fade_duration(D_grid, A_val, el_val, f_val, 1.0e4)
        assert_monotone(D_grid, p, direction="non_increasing", atol=1e-12, label=f"p D (f={f_val})")
        assert_monotone(D_grid, F, direction="non_increasing", atol=1e-12, label=f"F D (f={f_val})")
        assert_monotone(D_grid, N, direction="non_increasing", atol=1e-12, label=f"N D (f={f_val})")
        assert_monotone(D_grid, T, direction="non_increasing", atol=1e-12, label=f"T D (f={f_val})")

    # Verify differential identity dT/dD == D * dN/dD both below and above Dt.
    A, el, f, T_tot = 10.0, 30.0, 20.0, 1.0e4
    D_t = _compute_dt(A, el, f)
    for D in (2.0, 10.0, 0.5 * D_t, 1.5 * D_t, 100.0, 500.0):
        h = D * 1e-6
        _, _, Np, Tp = itu1623.fade_duration(D + h, A, el, f, T_tot)
        _, _, Nm, Tm = itu1623.fade_duration(D - h, A, el, f, T_tot)
        dT = (Tp - Tm) / (2.0 * h)
        DdN = D * (Np - Nm) / (2.0 * h)
        assert np.isclose(dT, DdN, rtol=1e-6), f"v{version} D={D}: dT/dD={dT}, D*dN/dD={DdN}"


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_duration_continuity_across_dt_and_sweeps(version: int) -> None:
    """All four outputs are continuous across the short/long transition Dt and parameter sweeps."""
    _set_version(version)
    rng = make_rng(162320 + version)
    for _ in range(30):
        f_i = float(rng.uniform(10.0, 50.0))
        el_i = float(rng.uniform(5.0, 60.0))
        A_i = float(10.0 ** rng.uniform(-1.0, 2.0))
        D_t = _compute_dt(A_i, el_i, f_i)
        eps = D_t * 1e-6
        for idx, name in enumerate(("p", "F", "N", "T")):
            assert_boundary_jump_free(
                lambda d, idx=idx, A_i=A_i, el_i=el_i, f_i=f_i: itu1623.fade_duration(d, A_i, el_i, f_i, 1.0e4)[idx],
                D_t,
                eps=eps,
                abs_tol=1e-4,
                rel_tol=1e-4,
                label=f"v{version} {name} at Dt={D_t:.3g}",
            )

    # Smoothness across A, el, and f sweeps at fixed D = 60 s.
    A_grid = np.logspace(-1.0, 2.0, 150)
    el_grid = np.linspace(5.0, 60.0, 150)
    f_grid = np.linspace(10.0, 50.0, 150)
    for x, label, call in (
        (A_grid, "A", lambda g: itu1623.fade_duration(60.0, g, 30.0, 20.0, 1.0e4)),
        (el_grid, "el", lambda g: itu1623.fade_duration(60.0, 10.0, g, 20.0, 1.0e4)),
        (f_grid, "f", lambda g: itu1623.fade_duration(60.0, 10.0, 30.0, g, 1.0e4)),
    ):
        outs = call(x)
        for idx, name in enumerate(("p", "F", "N", "T")):
            assert_continuous(
                x,
                outs[idx],
                abs_tol=1e-2,
                rel_tol=0.05,
                neighbor_ratio=10.0,
                label=f"v{version} {name} vs {label}",
            )


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_duration_warnings_and_spec_quirks(version: int) -> None:
    """Characterize recommended-range warnings and documented P.1623-1 formula quirks."""
    _set_version(version)

    # Warnings for out-of-range f, el, and D < 1.
    with pytest.warns(RuntimeWarning, match="10-50GHz"):
        itu1623.fade_duration(10.0, 10.0, 30.0, 5.0, 1.0e4)
    with pytest.warns(RuntimeWarning, match="5-60deg"):
        itu1623.fade_duration(10.0, 10.0, 3.0, 20.0, 1.0e4)
    with pytest.warns(RuntimeWarning, match="D >= 1 s"):
        p_sub1, _, _, _ = itu1623.fade_duration(0.5, 10.0, 30.0, 20.0, 1.0e4)
    # Spec-faithful power law extrapolates p = 0.5**-gamma > 1.0 for D < 1 s.
    assert float(p_sub1) > 1.0

    # Spec-faithful quirk: at D = 1 s, P(d > 1) = 1.0 while F(d > 1) < 1.0 (Eqs. 10 & 12).
    p1, F1, _, _ = itu1623.fade_duration(1.0, 10.0, 30.0, 20.0, 1.0e4)
    assert np.isclose(float(p1), 1.0, atol=1e-12)
    assert 0.9 < float(F1) < 1.0

    # Out-of-range f where gamma > 1 drives k > 1, F < 0, N < 0, T < 0.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        _, F_hi, N_hi, T_hi = itu1623.fade_duration(10.0, 10.0, 30.0, 90.0, 1.0e4)
        assert float(F_hi) < 0.0 and float(N_hi) < 0.0 and float(T_hi) < 0.0

        # Pole in k denominator around f ~ 197.02 GHz (A=10, el=30) produces F >> 1.
        _, F_pole, _, _ = itu1623.fade_duration(10.0, 10.0, 30.0, 200.0, 1.0e4)
        assert float(F_pole) > 1000.0

        # Extreme D=1e30 underflows cleanly to 0; D=+inf/0/-1/nan/None are masked to NaN.
        np.testing.assert_array_equal(itu1623.fade_duration(1e30, 10.0, 30.0, 20.0, 1.0e4), np.zeros(4))
        for bad_d in (0.0, -5.0, np.nan, np.inf, -np.inf, None):
            assert np.all(np.isnan(itu1623.fade_duration(bad_d, 10.0, 30.0, 20.0, 1.0e4)))

        # Tiny A underflows D_2 and D_t to 0 -> log(0) - log(0) = NaN.
        assert np.all(np.isnan(itu1623.fade_duration(10.0, 1e-46, 30.0, 20.0, 1.0e4)))


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_duration_invalid_T_tot_and_broadcast_mismatch(version: int) -> None:
    """Verify T_tot edge values and incompatible shape rejection."""
    _set_version(version)
    p0, F0, N0, T0 = itu1623.fade_duration(10.0, 10.0, 30.0, 20.0, 0.0)
    assert np.isfinite(p0) and np.isfinite(F0) and N0 == 0.0 and T0 == 0.0
    assert np.isnan(itu1623.fade_duration(10.0, 10.0, 30.0, 20.0, np.nan)[2])
    assert np.isinf(itu1623.fade_duration(10.0, 10.0, 30.0, 20.0, np.inf)[3])
    # Incompatible D and A shapes raise ValueError from NumPy broadcasting.
    with pytest.raises(ValueError, match="broadcast"):
        itu1623.fade_duration(np.array([1.0, 10.0, 100.0]), np.array([5.0, 10.0]), 30.0, 20.0, 1.0e4)


@pytest.mark.xfail(
    reason="np.array([p, F, N, T]) raises ValueError when T_tot is an array and D, A, el, f are scalar or length-1",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize("D_in", [10.0, np.array([10.0])])
def test_fade_duration_T_tot_array_broadcast_bug(version: int, D_in: float | np.ndarray) -> None:
    """fade_duration should broadcast p, F, N, T when only T_tot is an array."""
    _set_version(version)
    out = itu1623.fade_duration(D_in, 10.0, 30.0, 20.0, np.array([100.0, 200.0]))
    assert out.shape == (4, 2)


@pytest.mark.xfail(
    reason="Scalar Python float A=0, el=0, or f=0 raises ZeroDivisionError in power expression",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize("kwargs", [{"A": 0.0}, {"el": 0.0}, {"f": 0.0}])
def test_fade_duration_zero_scalar_raises_zerodivision(version: int, kwargs: dict[str, float]) -> None:
    """Zero A, el, or f should return NaN or ValueError consistently, not ZeroDivisionError."""
    _set_version(version)
    params = {"D": 10.0, "A": 10.0, "el": 30.0, "f": 20.0, "T_tot": 1.0e4}
    params.update(kwargs)
    out = itu1623.fade_duration(**params)
    assert np.all(np.isnan(out))


@pytest.mark.xfail(
    reason="el=[0, 30] returns finite el-independent p[0] because D_t=inf forces D<=D_t, while F/N/T are NaN",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_duration_zero_el_in_array_returns_finite_p(version: int) -> None:
    """An invalid el=0 element should yield NaN for p just like F, N, and T."""
    _set_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        p, F, N, T = itu1623.fade_duration(10.0, 10.0, np.array([0.0, 30.0]), 20.0, 1.0e4)
    assert np.isnan(p[0]) and np.isnan(F[0]) and np.isnan(N[0]) and np.isnan(T[0])


@pytest.mark.xfail(
    reason="Negative scalar A, el, or f produces complex128 outputs instead of NaN or ValueError",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize("kwargs", [{"A": -1.0}, {"el": -10.0}, {"f": -20.0}])
def test_fade_duration_negative_inputs_produce_complex(version: int, kwargs: dict[str, float]) -> None:
    """Negative A, el, or f must not return complex-valued probabilities."""
    _set_version(version)
    params = {"D": 10.0, "A": 10.0, "el": 30.0, "f": 20.0, "T_tot": 1.0e4}
    params.update(kwargs)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out = itu1623.fade_duration(**params)
    assert not np.iscomplexobj(out)


# ---------------------------------------------------------------------------
# Fade slope: randomized domain fuzzing, mathematical identities, units, bugs
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_slope_random_valid_domain_and_identities(version: int) -> None:
    """Check finiteness, bounds, symmetry, and P2 == 2*P(|z|) across random valid inputs."""
    _set_version(version)
    rng = make_rng(162340 + version)
    n = 1000
    z = rng.uniform(-5.0, 5.0, size=n)
    A = rng.uniform(0.01, 20.0, size=n)
    f_B = 10.0 ** rng.uniform(-3.0, 0.0, size=n)  # 0.001 to 1 Hz
    delta_t = rng.uniform(2.0, 200.0, size=n)

    p, P, P2, sigma_z = itu1623.fade_slope(z, A, f_B, delta_t)

    assert_non_negative(assert_all_finite(p, label=f"v{version} slope p"), label=f"v{version} slope p")
    assert_in_range(P, 0.0, 1.0, label=f"v{version} slope P")
    assert_in_range(P2, 0.0, 1.0, label=f"v{version} slope P2")
    assert_non_negative(assert_all_finite(sigma_z, label=f"v{version} sigma_z"), label=f"v{version} sigma_z")

    # Symmetry and complementary CDF identities.
    p_neg, P_neg, P2_neg, _ = itu1623.fade_slope(-z, A, f_B, delta_t)
    np.testing.assert_allclose(p, p_neg, rtol=1e-12, atol=0.0)
    np.testing.assert_allclose(P + P_neg, 1.0, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(P2, P2_neg, rtol=1e-12, atol=0.0)

    _, P_abs, _, _ = itu1623.fade_slope(np.abs(z), A, f_B, delta_t)
    np.testing.assert_allclose(P2, 2.0 * P_abs, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_slope_monotonicity_normalization_and_derivative(version: int) -> None:
    """Verify PDF normalization, p = -dP/dz, and monotonicity in z, A, f_B, delta_t."""
    _set_version(version)
    A, f_B, delta_t = 10.0, 0.02, 2.0
    zs = np.linspace(-2.0, 2.0, 2001)
    p, P, P2, sz = itu1623.fade_slope(zs, A, f_B, delta_t)

    assert_monotone(zs, P, direction="non_increasing", atol=1e-12, label="P vs z")
    assert_monotone(zs[zs >= 0.0], p[zs >= 0.0], direction="non_increasing", atol=1e-12, label="p vs z>=0")
    assert_monotone(zs[zs >= 0.0], P2[zs >= 0.0], direction="non_increasing", atol=1e-12, label="P2 vs z>=0")

    # Integral of PDF on [-2, 2] plus exact remaining tail 2*P(2) == 1.
    tail = float(itu1623.fade_slope(2.0, A, f_B, delta_t)[1])
    total = float(np.trapezoid(p, zs)) + 2.0 * tail
    assert np.isclose(total, 1.0, atol=1e-5)

    # Numerical derivative -dP/dz == p.
    for z0 in (-0.3, -0.05, 0.0, 0.05, 0.3):
        h = 1e-6
        P_p = float(itu1623.fade_slope(z0 + h, A, f_B, delta_t)[1])
        P_m = float(itu1623.fade_slope(z0 - h, A, f_B, delta_t)[1])
        p0 = float(itu1623.fade_slope(z0, A, f_B, delta_t)[0])
        assert np.isclose(-(P_p - P_m) / (2.0 * h), p0, rtol=1e-6)

    # Monotonicity of sigma_z wrt A, f_B, delta_t.
    assert_monotone(
        np.linspace(0.1, 20.0, 50),
        itu1623.fade_slope(0.1, np.linspace(0.1, 20.0, 50), f_B, delta_t)[3],
        direction="non_decreasing",
        label="sigma_z vs A",
    )
    assert_monotone(
        np.logspace(-3.0, 0.0, 50),
        itu1623.fade_slope(0.1, A, np.logspace(-3.0, 0.0, 50), delta_t)[3],
        direction="non_decreasing",
        label="sigma_z vs f_B",
    )
    assert_monotone(
        np.linspace(2.0, 200.0, 50),
        itu1623.fade_slope(0.1, A, f_B, np.linspace(2.0, 200.0, 50))[3],
        direction="non_increasing",
        label="sigma_z vs delta_t",
    )
    assert np.isfinite(sz)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_slope_units_shapes_and_scalar_zero_A(version: int) -> None:
    """Verify Astropy unit conversions, array shapes, and exact degenerate A=0 scalar output."""
    _set_version(version)
    ref = itu1623.fade_slope(0.1, 10.0, 0.02, 2.0)
    qty = itu1623.fade_slope(6.0 * u.dB / u.min, 10.0 * u.dB, 20.0 * u.mHz, (1.0 / 30.0) * u.min)
    for r, q in zip(ref, qty, strict=True):
        assert np.isclose(r, q, rtol=1e-12)

    z_arr = np.array([-0.1, 0.0, 0.1])
    arr_out = itu1623.fade_slope(z_arr, 10.0, 0.02, 2.0)
    for i, z_i in enumerate(z_arr):
        s_out = itu1623.fade_slope(float(z_i), 10.0, 0.02, 2.0)
        for k in range(3):
            assert_scalar_matches_array(s_out[k], arr_out[k], index=i, rtol=1e-12)

    assert itu1623.fade_slope(np.array([]), 10.0, 0.02, 2.0)[0].shape == (0,)
    assert itu1623.fade_slope(np.zeros((2, 3)), 10.0, 0.02, 2.0)[0].shape == (2, 3)

    # Scalar A=0 degenerate point-mass distribution.
    assert itu1623.fade_slope(0.0, 0.0, 0.02, 2.0)[:3] == (np.inf, 0.5, 1.0)
    assert itu1623.fade_slope(0.1, 0.0, 0.02, 2.0)[:3] == (0.0, 0.0, 0.0)
    assert itu1623.fade_slope(-0.1, 0.0, 0.02, 2.0)[:3] == (0.0, 1.0, 0.0)

    # Very large finite z where only z^2 overflows gives clean asymptotic limits.
    p_big, P_big, P2_big, _ = itu1623.fade_slope(1e200, 10.0, 0.02, 2.0)
    assert (p_big, P_big, P2_big) == (0.0, 0.0, 0.0)


@pytest.mark.xfail(
    reason="Mixed A array containing both 0 and positive values divides by zero instead of using the point-mass branch",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_slope_mixed_zero_A_array_bug(version: int) -> None:
    """Element A=0 in A=[0, 10] should match scalar A=0 instead of returning NaN."""
    _set_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        p, P, P2, _ = itu1623.fade_slope(0.0, np.array([0.0, 10.0]), 0.02, 2.0)
    assert np.isinf(p[0]) and P[0] == 0.5 and P2[0] == 1.0


@pytest.mark.xfail(
    reason="A=0 branch uses np.where comparisons that evaluate False for NaN, masking NaN as p=0.0, P=0.5, P2=0.0",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_slope_zero_A_nan_z_bug(version: int) -> None:
    """fade_slope(NaN, A=0, ...) should propagate NaN to p, P, and P2."""
    _set_version(version)
    p, P, P2, _ = itu1623.fade_slope(np.nan, 0.0, 0.02, 2.0)
    assert np.isnan(p) and np.isnan(P) and np.isnan(P2)


@pytest.mark.xfail(
    reason="z_over_sigmaz / (1 + z_over_sigmaz**2) evaluates inf/inf=NaN when z is +/-inf or z/sigma_z overflows",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(("z", "A", "expected_P"), [(np.inf, 10.0, 0.0), (-np.inf, 10.0, 1.0), (1e300, 1e-300, 0.0)])
def test_fade_slope_infinite_or_overflowing_z_bug(version: int, z: float, A: float, expected_P: float) -> None:
    """Asymptotic limits of P and P2 must be finite 0.0/1.0 rather than NaN."""
    _set_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        p, P, P2, _ = itu1623.fade_slope(z, A, 0.02, 2.0)
    assert p == 0.0 and P == expected_P and P2 == 0.0


@pytest.mark.xfail(
    reason="Scalar Python float f_B=1e300/delta_t=1e300 raise OverflowError and f_B=1e-300 raises ZeroDivisionError",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(("f_B", "delta_t"), [(1e300, 2.0), (0.02, 1e300), (1e-300, 2.0)])
def test_fade_slope_scalar_float_extreme_exponent_bug(version: int, f_B: float, delta_t: float) -> None:
    """Python float extremes should match np.float64 behavior without raising OverflowError/ZeroDivisionError."""
    _set_version(version)
    p, P, P2, sz = itu1623.fade_slope(0.1, 10.0, f_B, delta_t)
    assert all(np.isfinite([p, P, P2, sz]))


@pytest.mark.xfail(
    reason="A=0 branch checks only np.ndim(z)==0, returning scalar p/P/P2 even when sigma_z is an array",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_slope_all_zero_A_array_scalar_z_shape_bug(version: int) -> None:
    """When z is scalar and A=[0, 0], p, P, P2 should broadcast to shape (2,) like sigma_z."""
    _set_version(version)
    p, P, P2, sz = itu1623.fade_slope(0.0, np.array([0.0, 0.0]), 0.02, 2.0)
    assert np.shape(p) == np.shape(sz) == (2,)
    assert np.shape(P) == np.shape(P2) == (2,)


@pytest.mark.xfail(
    reason="Negative A yields negative sigma_z/p and P2 > 1; negative f_B or delta_t yields complex128; f_B=0 crashes",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(
    ("A", "f_B", "delta_t"),
    [(-5.0, 0.02, 2.0), (10.0, -0.02, 2.0), (10.0, 0.02, -2.0), (10.0, 0.0, 2.0)],
)
def test_fade_slope_invalid_domain_inputs_bug(version: int, A: float, f_B: float, delta_t: float) -> None:
    """Invalid negative A/f_B/delta_t or zero f_B should not produce P2>1, complex values, or ZeroDivisionError."""
    _set_version(version)
    p, P, P2, sz = itu1623.fade_slope(0.1, A, f_B, delta_t)
    assert not np.iscomplexobj(p) and not np.iscomplexobj(sz)
    assert float(P2) <= 1.0 and float(P) <= 1.0 and float(p) >= 0.0


# ---------------------------------------------------------------------------
# Fade depth: round-trip fuzzing, broadcasting, units, edge cases, and bugs
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_depth_random_round_trips(version: int) -> None:
    """Round-trip fade_depth back through fade_duration across random CDF curves."""
    _set_version(version)
    rng = make_rng(162360 + version)
    solved = 0
    for _ in range(60):
        n_pts = int(rng.integers(5, 20))
        A_grid = np.sort(rng.uniform(0.2, 60.0, size=n_pts))
        logP = np.sort(rng.uniform(-4.0, 1.8, size=n_pts))[::-1]
        P_grid = 10.0**logP
        el_i = float(rng.uniform(5.0, 60.0))
        f_i = float(rng.uniform(10.0, 50.0))
        D_t = float(10.0 ** rng.uniform(1.0, 3.0))  # D >= 10 s avoids low-D non-monotone peaks

        a_true = float(rng.uniform(A_grid[0] * 1.05, A_grid[-1] * 0.95))
        p_true = 10.0 ** np.interp(a_true, A_grid, logP)
        T_true = (p_true / 100.0) * 365.25 * 86400.0
        N_true = float(itu1623.fade_duration(D_t, a_true, el_i, f_i, T_true)[2])

        a_est = itu1623.fade_depth(N_true, D_t, A_grid, P_grid, el_i, f_i)
        if np.isnan(a_est):
            continue
        assert A_grid[0] <= a_est <= A_grid[-1]
        p_est = 10.0 ** np.interp(a_est, A_grid, logP)
        T_est = (p_est / 100.0) * 365.25 * 86400.0
        N_est = float(itu1623.fade_duration(D_t, a_est, el_i, f_i, T_est)[2])
        assert np.isclose(N_est, N_true, rtol=1e-9, atol=1e-9)
        solved += 1

    assert solved >= 55


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_depth_units_broadcast_monotonicity_and_boundaries(version: int) -> None:
    """Verify unit conversions, sorting invariance, broadcasting, monotonicity, and unreachable warnings."""
    _set_version(version)
    ref = itu1623.fade_depth(25.0, 60.0, REF_A, REF_POFA, 38.5, 28.0)
    assert np.isclose(ref, 21.692228046836142, rtol=1e-10)

    # Equivalent Astropy units including dimensionless fraction for PofA.
    qty_pct = itu1623.fade_depth(
        25.0, 1.0 * u.min, REF_A * u.dB, REF_POFA * u.percent, np.deg2rad(38.5) * u.rad, 28000.0 * u.MHz
    )
    qty_dim = itu1623.fade_depth(
        25.0, 1.0 * u.min, REF_A * u.dB, (REF_POFA / 100.0) * u.dimensionless_unscaled, 38.5 * u.deg, 28.0 * u.GHz
    )
    assert np.isclose(qty_pct, ref, rtol=1e-12)
    assert np.isclose(qty_dim, ref, rtol=1e-12)

    # Sorting invariance (reversed and shuffled A/PofA).
    rng = make_rng(162380 + version)
    perm = rng.permutation(len(REF_A))
    assert np.isclose(itu1623.fade_depth(25.0, 60.0, REF_A[::-1], REF_POFA[::-1], 38.5, 28.0), ref, rtol=1e-12)
    assert np.isclose(itu1623.fade_depth(25.0, 60.0, REF_A[perm], REF_POFA[perm], 38.5, 28.0), ref, rtol=1e-12)

    # Broadcasting 2D grids and empty target arrays.
    grid = itu1623.fade_depth(np.array([[25.0], [50.0]]), np.array([[10.0, 60.0, 120.0]]), REF_A, REF_POFA, 38.5, 28.0)
    assert grid.shape == (2, 3)
    assert np.isclose(grid[0, 1], ref, rtol=1e-12)
    assert itu1623.fade_depth([], 60.0, REF_A, REF_POFA, 38.5, 28.0).shape == (0,)

    # Monotonicity: larger N_target requires smaller attenuation threshold A.
    n_targets = np.array([1.0, 5.0, 25.0, 100.0, 500.0])
    a_sols = itu1623.fade_depth(n_targets, 60.0, REF_A, REF_POFA, 38.5, 28.0)
    assert_monotone(n_targets, a_sols, direction="non_increasing", label="fade_depth vs N_target")

    # Exact endpoint roots and unreachable targets.
    T_lo = (REF_POFA[0] / 100.0) * 365.25 * 86400.0
    T_hi = (REF_POFA[-1] / 100.0) * 365.25 * 86400.0
    N_lo = float(itu1623.fade_duration(60.0, REF_A[0], 38.5, 28.0, T_lo)[2])
    N_hi = float(itu1623.fade_duration(60.0, REF_A[-1], 38.5, 28.0, T_hi)[2])
    assert np.isclose(itu1623.fade_depth(N_lo, 60.0, REF_A, REF_POFA, 38.5, 28.0), REF_A[0], rtol=1e-12)
    assert np.isclose(itu1623.fade_depth(N_hi, 60.0, REF_A, REF_POFA, 38.5, 28.0), REF_A[-1], rtol=1e-12)

    for bad_n in (0.0, -1.0, 1e9, np.nan, np.inf):
        with pytest.warns(RuntimeWarning, match="outside the reachable"):
            assert np.isnan(itu1623.fade_depth(bad_n, 60.0, REF_A, REF_POFA, 38.5, 28.0))
    for bad_d in (0.0, -5.0, np.nan, np.inf):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            assert np.isnan(itu1623.fade_depth(25.0, bad_d, REF_A, REF_POFA, 38.5, 28.0))

    # A=0 at lower edge clamps a_lo safely to 1e-12 and matches.
    a_with_zero = itu1623.fade_depth(
        25.0, 60.0, np.concatenate(([0.0], REF_A)), np.concatenate(([100.0], REF_POFA)), 38.5, 28.0
    )
    assert np.isclose(a_with_zero, ref, rtol=1e-10)

    # Mixed reachable/unreachable target array returns NaN only for unreachable entries.
    with pytest.warns(RuntimeWarning, match="outside the reachable"):
        mixed = itu1623.fade_depth([25.0, 1e9], 60.0, REF_A, REF_POFA, 38.5, 28.0)
    assert np.isclose(mixed[0], ref, rtol=1e-12) and np.isnan(mixed[1])

    # Single-point CDF, all-negative A, negative PofA, and duplicate A return NaN with warning.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        assert np.isnan(itu1623.fade_depth(25.0, 60.0, np.array([10.0]), np.array([1.0]), 38.5, 28.0))
        assert np.isnan(itu1623.fade_depth(25.0, 60.0, np.array([-10.0, -5.0, -1.0]), np.array([1.0, 5.0, 10.0]), 38.5, 28.0))
        assert np.isnan(itu1623.fade_depth(25.0, 60.0, REF_A, np.where(REF_POFA < 0.005, -0.001, REF_POFA), 38.5, 28.0))
        assert np.isnan(itu1623.fade_depth(25.0, 60.0, np.array([10.0, 10.0]), np.array([1.0, 1.0]), 38.5, 28.0))


@pytest.mark.xfail(
    reason="PofA containing 0 produces log10(0)=-inf discontinuity so brentq returns a spurious root near the jump",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_depth_zero_pofa_spurious_root_bug(version: int) -> None:
    """When PofA contains 0, fade_depth must not return a false root where N(a_est) != N_target."""
    _set_version(version)
    pofa_trunc = np.where(np.arange(len(REF_POFA)) >= 10, 0.0, REF_POFA)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a_est = itu1623.fade_depth(25.0, 60.0, REF_A, pofa_trunc, 38.5, 28.0)
    assert np.isnan(a_est) or a_est > REF_A[9] + 1e-3


@pytest.mark.xfail(
    reason="Endpoint-only bracket check misses reachable interior roots on non-monotone N(A) curves",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_depth_non_monotone_missed_root_bug(version: int) -> None:
    """fade_depth should find a valid root when N(A) peaks above N_target inside the domain."""
    _set_version(version)
    A_flat = np.array([0.01, 0.1, 0.2, 0.5, 1.0, 5.0, 10.0, 20.0])
    P_flat = np.array([10.0, 9.9, 9.8, 9.5, 9.0, 5.0, 1.0, 0.1])
    # Sanity: interior point A=1.29 exceeds N_target=20000 while endpoints are < 13000.
    p_mid = 10.0 ** np.interp(1.29, A_flat, np.log10(P_flat))
    N_mid = float(itu1623.fade_duration(1.0, 1.29, 38.5, 28.0, (p_mid / 100.0) * 365.25 * 86400.0)[2])
    assert N_mid > 20000.0

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a_est = itu1623.fade_depth(20000.0, 1.0, A_flat, P_flat, 38.5, 28.0)
    assert np.isfinite(a_est)


@pytest.mark.xfail(
    reason="fade_depth does not validate len(A) == len(PofA): silently truncates PofA when len(A) < len(PofA)",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_fade_depth_mismatched_A_PofA_lengths_bug(version: int) -> None:
    """Mismatched A and PofA lengths must raise ValueError instead of silently dropping elements."""
    _set_version(version)
    with pytest.raises(ValueError):
        itu1623.fade_depth(25.0, 60.0, REF_A[:-1], REF_POFA, 38.5, 28.0)


@pytest.mark.xfail(
    reason="N_it.item() raises ValueError when el or f is a multi-element array",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize("mode", ["el", "f"])
def test_fade_depth_array_el_or_f_bug(version: int, mode: str) -> None:
    """fade_depth should broadcast array el or f instead of crashing in .item()."""
    _set_version(version)
    el = np.array([20.0, 38.5]) if mode == "el" else 38.5
    f = np.array([20.0, 28.0]) if mode == "f" else 28.0
    out = itu1623.fade_depth(25.0, 60.0, REF_A, REF_POFA, el, f)
    assert to_float_array(out).shape == (2,)


@pytest.mark.xfail(
    reason="fade_depth raises IndexError on empty or 0-D scalar A/PofA instead of ValueError",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(("A_in", "P_in"), [(np.array([]), np.array([])), (10.0, 1.0)])
def test_fade_depth_empty_or_scalar_cdf_bug(version: int, A_in: float | np.ndarray, P_in: float | np.ndarray) -> None:
    """Empty or scalar (A, PofA) should raise a clear ValueError rather than IndexError."""
    _set_version(version)
    with pytest.raises(ValueError):
        itu1623.fade_depth(25.0, 60.0, A_in, P_in, 38.5, 28.0)
