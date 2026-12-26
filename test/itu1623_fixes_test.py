"""Standalone regression tests for ITU-R P.1623 fuzz-discovered bugs."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from itur.models import itu1623

REF_POFA = np.array([50, 30, 20, 10, 5, 3, 2, 1, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
REF_A = np.array([0.4, 0.6, 0.8, 1.8, 2.70, 3.5, 4.20, 5.7, 7.4, 9, 10.60, 14, 18.3, 22.3, 25.8, 32.6, 40.1, 46.1, 50.8, 58.8])


@pytest.fixture(params=[0, 1])
def version(request):
    prev = itu1623.get_version()
    itu1623.change_version(request.param)
    try:
        yield request.param
    finally:
        itu1623.change_version(prev)


# ---------------------------------------------------------------------------
# fade_duration fixes (Bugs 1-4)
# ---------------------------------------------------------------------------


def test_fade_duration_T_tot_array_broadcast(version):
    T_arr = np.array([100.0, 200.0])

    out_scalar_D = itu1623.fade_duration(10.0, 10.0, 30.0, 20.0, T_arr)
    assert out_scalar_D.shape == (4, 2)
    for i, t_val in enumerate(T_arr):
        ref = itu1623.fade_duration(10.0, 10.0, 30.0, 20.0, t_val)
        np.testing.assert_allclose(out_scalar_D[:, i], ref, rtol=1e-12)

    out_len1_D = itu1623.fade_duration(np.array([10.0]), 10.0, 30.0, 20.0, T_arr)
    assert out_len1_D.shape == (4, 2)
    np.testing.assert_allclose(out_len1_D, out_scalar_D, rtol=1e-12)

    n_fades = itu1623.fade_duration_number_fades(10.0, 10.0, 30.0, 20.0, T_arr)
    t_exc = itu1623.fade_duration_total_exceedance_time(10.0, 10.0, 30.0, 20.0, T_arr)
    assert n_fades.shape == (2,)
    assert t_exc.shape == (2,)
    np.testing.assert_allclose(n_fades.value, out_scalar_D[2], rtol=1e-12)
    np.testing.assert_allclose(t_exc.value, out_scalar_D[3], rtol=1e-12)


@pytest.mark.parametrize(
    ("A", "el", "f"),
    [
        (0.0, 30.0, 20.0),
        (10.0, 0.0, 20.0),
        (10.0, 30.0, 0.0),
    ],
)
def test_fade_duration_zero_scalar_returns_nan(version, A, el, f):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out = itu1623.fade_duration(10.0, A, el, f, 1e4)
    assert np.isrealobj(out)
    assert out.dtype == np.float64
    assert np.all(np.isnan(out))


@pytest.mark.parametrize("param", ["A", "el", "f"])
def test_fade_duration_zero_in_array_masks_all_outputs(version, param):
    kwargs = {"D": 10.0, "A": 10.0, "el": 30.0, "f": 20.0, "T_tot": 1e4}
    ref = itu1623.fade_duration(**kwargs)
    kwargs[param] = np.array([0.0, kwargs[param]])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out = itu1623.fade_duration(**kwargs)
    assert out.shape == (4, 2)
    assert np.all(np.isnan(out[:, 0]))
    np.testing.assert_allclose(out[:, 1], ref, rtol=1e-12)


@pytest.mark.parametrize(
    ("A", "el", "f"),
    [
        (-1.0, 30.0, 20.0),
        (10.0, -5.0, 20.0),
        (10.0, 30.0, -20.0),
    ],
)
def test_fade_duration_negative_inputs_return_real_nan(version, A, el, f):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out = itu1623.fade_duration(10.0, A, el, f, 1e4)
    assert np.isrealobj(out)
    assert out.dtype == np.float64
    assert np.all(np.isnan(out))


# ---------------------------------------------------------------------------
# fade_slope fixes (Bugs 5-10)
# ---------------------------------------------------------------------------


def test_fade_slope_mixed_zero_and_positive_A(version):
    p, P, P2, sigma_z = itu1623.fade_slope(0.0, np.array([0.0, 10.0]), 0.02, 2.0)
    assert p.shape == P.shape == P2.shape == sigma_z.shape == (2,)
    assert np.isposinf(p[0])
    assert P[0] == 0.5
    assert P2[0] == 1.0
    assert sigma_z[0] == 0.0

    ref = itu1623.fade_slope(0.0, 10.0, 0.02, 2.0)
    np.testing.assert_allclose([p[1], P[1], P2[1], sigma_z[1]], ref, rtol=1e-12)

    p_arr, P_arr, P2_arr, s_arr = itu1623.fade_slope(np.array([-0.1, 0.0, 0.1]), np.array([[0.0], [10.0]]), 0.02, 2.0)
    assert p_arr.shape == (2, 3)
    assert s_arr.shape == (2, 1)
    np.testing.assert_array_equal(p_arr[0], [0.0, np.inf, 0.0])
    np.testing.assert_array_equal(P_arr[0], [1.0, 0.5, 0.0])
    np.testing.assert_array_equal(P2_arr[0], [0.0, 1.0, 0.0])


def test_fade_slope_zero_A_preserves_nan_z(version):
    p, P, P2, sigma_z = itu1623.fade_slope(np.nan, 0.0, 0.02, 2.0)
    assert np.isnan(p)
    assert np.isnan(P)
    assert np.isnan(P2)
    assert sigma_z == 0.0

    p_a, P_a, P2_a, s_a = itu1623.fade_slope(np.array([-0.1, np.nan, 0.0, 0.1]), 0.0, 0.02, 2.0)
    assert s_a == 0.0
    assert np.isnan(p_a[1]) and np.isnan(P_a[1]) and np.isnan(P2_a[1])
    assert p_a[0] == 0.0 and np.isposinf(p_a[2]) and p_a[3] == 0.0
    assert P_a[0] == 1.0 and P_a[2] == 0.5 and P_a[3] == 0.0
    assert P2_a[0] == 0.0 and P2_a[2] == 1.0 and P2_a[3] == 0.0


@pytest.mark.parametrize(
    ("z", "A", "expected_P"),
    [
        (np.inf, 10.0, 0.0),
        (-np.inf, 10.0, 1.0),
        (1e300, 1e-300, 0.0),
        (-1e300, 1e-300, 1.0),
        (1e307, 1.0, 0.0),
        (-1e307, 1.0, 1.0),
    ],
)
def test_fade_slope_infinite_and_overflowing_z(version, z, A, expected_P):
    p, P, P2, sigma_z = itu1623.fade_slope(z, A, 0.02, 2.0)
    assert p == 0.0
    assert P == expected_P
    assert P2 == 0.0
    assert np.isfinite(sigma_z) and sigma_z > 0.0


@pytest.mark.parametrize(
    ("f_B", "delta_t"),
    [
        (1e300, 2.0),
        (0.02, 1e300),
        (1e-300, 2.0),
    ],
)
def test_fade_slope_scalar_extreme_exponents(version, f_B, delta_t):
    res_py = itu1623.fade_slope(0.0, 10.0, f_B, delta_t)
    res_np = itu1623.fade_slope(0.0, 10.0, np.float64(f_B), np.float64(delta_t))
    np.testing.assert_array_equal(res_py, res_np)


def test_fade_slope_all_zero_A_array_scalar_z_shapes(version):
    p, P, P2, sigma_z = itu1623.fade_slope(0.0, np.array([0.0, 0.0]), 0.02, 2.0)
    assert p.shape == (2,)
    assert P.shape == (2,)
    assert P2.shape == (2,)
    assert sigma_z.shape == (2,)
    np.testing.assert_array_equal(p, [np.inf, np.inf])
    np.testing.assert_array_equal(P, [0.5, 0.5])
    np.testing.assert_array_equal(P2, [1.0, 1.0])
    np.testing.assert_array_equal(sigma_z, [0.0, 0.0])


@pytest.mark.parametrize(
    ("A", "f_B", "delta_t"),
    [
        (-5.0, 0.02, 2.0),
        (10.0, -0.02, 2.0),
        (10.0, 0.02, -2.0),
        (10.0, 0.0, 2.0),
        (0.0, 0.0, 2.0),
    ],
)
def test_fade_slope_invalid_domain_inputs_return_real_nan(version, A, f_B, delta_t):
    out = itu1623.fade_slope(0.0, A, f_B, delta_t)
    for val in out:
        assert np.isrealobj(val)
        assert np.isnan(val)


# ---------------------------------------------------------------------------
# fade_depth fixes (Bugs 11-13)
# ---------------------------------------------------------------------------


def test_fade_depth_zero_pofa_no_spurious_root(version):
    pofa_trunc = REF_POFA.copy()
    pofa_trunc[10:] = 0.0

    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        res = itu1623.fade_depth(25.0, 60.0, REF_A, pofa_trunc, 38.5, 28.0)
    assert np.isnan(res)
    assert any(issubclass(x.category, RuntimeWarning) for x in w)

    # N_target = 0 should also not return a spurious endpoint match at A[19]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        res_zero = itu1623.fade_depth(0.0, 60.0, REF_A, pofa_trunc, 38.5, 28.0)
    assert np.isnan(res_zero)
    assert any(issubclass(x.category, RuntimeWarning) for x in w)

    # Reachable target on the positive portion [0.4, 9.0] still solves accurately
    p_5 = 10 ** np.interp(5.0, REF_A[:10], np.log10(pofa_trunc[:10]))
    _, _, N_5, _ = itu1623.fade_duration(60.0, 5.0, 38.5, 28.0, (p_5 / 100.0) * 365.25 * 86400.0)
    root = itu1623.fade_depth(float(N_5), 60.0, REF_A, pofa_trunc, 38.5, 28.0)
    assert np.isclose(root, 5.0, atol=1e-8)

    # All-zero PofA returns NaN with RuntimeWarning
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        res_all_zero = itu1623.fade_depth(25.0, 60.0, REF_A, np.zeros_like(REF_POFA), 38.5, 28.0)
    assert np.isnan(res_all_zero)
    assert any(issubclass(x.category, RuntimeWarning) for x in w)

    # All-negative A does not emit an inverted bracket message
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        res_neg_A = itu1623.fade_depth(25.0, 60.0, np.array([-10.0, -1.0]), np.array([10.0, 1.0]), 38.5, 28.0)
    assert np.isnan(res_neg_A)
    assert any(issubclass(x.category, RuntimeWarning) for x in w)
    assert not any("1e-12, -1.0" in str(x.message) for x in w)

    # Negative PofA returns NaN with RuntimeWarning
    pofa_neg = REF_POFA.copy()
    pofa_neg[-1] = -0.1
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        res_neg_p = itu1623.fade_depth(25.0, 60.0, REF_A, pofa_neg, 38.5, 28.0)
    assert np.isnan(res_neg_p)
    assert any(issubclass(x.category, RuntimeWarning) for x in w)


def test_fade_depth_non_monotone_interior_root(version):
    A = np.array([0.01, 0.1, 0.2, 0.5, 1.0, 5.0, 10.0, 20.0])
    P = np.array([10.0, 9.9, 9.8, 9.5, 9.0, 5.0, 1.0, 0.1])
    D, el, f, N_target = 1.0, 38.5, 28.0, 20000.0

    a_min = itu1623.fade_depth(N_target, D, A, P, el, f)
    assert np.isfinite(a_min)
    assert A[0] < a_min < A[-1]

    # Verify the returned attenuation satisfies N(a_min) == N_target
    p_at = 10 ** np.interp(a_min, A, np.log10(P))
    _, _, N_at, _ = itu1623.fade_duration(D, a_min, el, f, (p_at / 100.0) * 365.25 * 86400.0)
    assert np.isclose(N_at, N_target, rtol=1e-8)

    # Verify it chose the falling-limb root (N(a_min + eps) < N_target)
    a_plus = a_min + 1e-3
    p_plus = 10 ** np.interp(a_plus, A, np.log10(P))
    _, _, N_plus, _ = itu1623.fade_duration(D, a_plus, el, f, (p_plus / 100.0) * 365.25 * 86400.0)
    assert N_plus < N_target


def test_fade_depth_non_monotone_random_round_trips(version):
    rng = np.random.default_rng(1623)
    A = np.array([0.01, 0.1, 0.2, 0.5, 1.0, 5.0, 10.0, 20.0])
    P = np.array([10.0, 9.9, 9.8, 9.5, 9.0, 5.0, 1.0, 0.1])
    log10_P = np.log10(P)

    for _ in range(30):
        D = float(rng.uniform(1.0, 5.0))
        el = float(rng.uniform(5.0, 60.0))
        f = float(rng.uniform(10.0, 50.0))
        a_true = float(rng.uniform(0.05, 18.0))
        p_true = 10 ** np.interp(a_true, A, log10_P)
        _, _, N_true, _ = itu1623.fade_duration(D, a_true, el, f, (p_true / 100.0) * 365.25 * 86400.0)

        a_sol = itu1623.fade_depth(float(N_true), D, A, P, el, f)
        assert np.isfinite(a_sol)
        p_sol = 10 ** np.interp(a_sol, A, log10_P)
        _, _, N_sol, _ = itu1623.fade_duration(D, a_sol, el, f, (p_sol / 100.0) * 365.25 * 86400.0)
        assert np.isclose(N_sol, N_true, rtol=1e-7)


def test_fade_depth_input_shape_validation(version):
    with pytest.raises(ValueError, match="same shape"):
        itu1623.fade_depth(25.0, 60.0, REF_A[:5], REF_POFA[:10], 38.5, 28.0)

    with pytest.raises(ValueError, match="same shape"):
        itu1623.fade_depth(25.0, 60.0, REF_A[:10], REF_POFA[:5], 38.5, 28.0)

    with pytest.raises(ValueError, match="scalar"):
        itu1623.fade_depth(25.0, 60.0, REF_A, REF_POFA, np.array([30.0, 40.0]), 28.0)

    with pytest.raises(ValueError, match="scalar"):
        itu1623.fade_depth(25.0, 60.0, REF_A, REF_POFA, 38.5, np.array([20.0, 30.0]))

    with pytest.raises(ValueError, match="non-empty"):
        itu1623.fade_depth(25.0, 60.0, np.array([]), np.array([]), 38.5, 28.0)

    with pytest.raises(ValueError, match="1-D"):
        itu1623.fade_depth(25.0, 60.0, 10.0, 1.0, 38.5, 28.0)

    with pytest.raises(ValueError, match="1-D"):
        itu1623.fade_depth(25.0, 60.0, REF_A.reshape(2, 10), REF_POFA.reshape(2, 10), 38.5, 28.0)
