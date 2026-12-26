"""Regression tests for confirmed fuzz-testing bugs in itur.models.itu841."""

import warnings

import numpy as np
import pytest
from astropy import units as u

from itur.models import itu841


@pytest.mark.parametrize("Q_1,beta", [(2.85, 0.13), (1.0, 0.13), (6.7, 0.10)])
def test_conversion_factor_nan_propagates(Q_1, beta):
    """NaN probability inputs must propagate as NaN rather than finite values."""
    res_scalar = itu841.conversion_factor(np.nan, Q_1=Q_1, beta=beta)
    assert res_scalar.unit == u.dimensionless_unscaled
    assert np.isnan(res_scalar.value)

    res_arr = itu841.conversion_factor(np.array([np.nan, 1.0]), Q_1=Q_1, beta=beta)
    assert np.isnan(res_arr.value[0])
    assert np.isclose(res_arr.value[1], Q_1, rtol=0.0, atol=1e-15)


@pytest.mark.parametrize("Q_1,beta", [(2.85, 0.13), (1.0, 0.13), (6.7, 0.10)])
@pytest.mark.parametrize("cumulative", [False, True])
def test_worst_month_to_annual_nan_propagates(Q_1, beta, cumulative):
    """NaN probability inputs must propagate as NaN in worst_month_to_annual."""
    res_scalar = itu841.worst_month_to_annual(np.nan, Q_1=Q_1, beta=beta, cumulative=cumulative)
    assert res_scalar.unit == u.pct
    assert np.isnan(res_scalar.value)

    pw_arr = np.array([np.nan, 1.0])
    res_arr = itu841.worst_month_to_annual(pw_arr, Q_1=Q_1, beta=beta, cumulative=cumulative)
    assert np.isnan(res_arr.value[0])
    expected = itu841.worst_month_to_annual(1.0, Q_1=Q_1, beta=beta, cumulative=cumulative).value
    assert np.isclose(res_arr.value[1], expected, rtol=0.0, atol=1e-15)


@pytest.mark.parametrize("Q_1,beta", [(2.85, 0.13), (1.0, 0.13)])
@pytest.mark.parametrize("cumulative", [False, True])
def test_annual_to_worst_month_nan_propagates(Q_1, beta, cumulative):
    """NaN probability inputs must propagate as NaN in annual_to_worst_month."""
    res = itu841.annual_to_worst_month(np.nan, Q_1=Q_1, beta=beta, cumulative=cumulative)
    assert res.unit == u.pct
    assert np.isnan(res.value)

    res_arr = itu841.annual_to_worst_month(np.array([np.nan, 1.0]), Q_1=Q_1, beta=beta, cumulative=cumulative)
    assert np.isnan(res_arr.value[0])
    expected = itu841.annual_to_worst_month(1.0, Q_1=Q_1, beta=beta, cumulative=cumulative).value
    assert np.isclose(res_arr.value[1], expected, rtol=0.0, atol=1e-15)


@pytest.mark.parametrize(
    "func",
    [
        itu841.conversion_factor,
        itu841.annual_to_worst_month,
        itu841.worst_month_to_annual,
    ],
)
def test_none_input_raises_type_error(func):
    """None probability inputs must raise TypeError instead of becoming NaN."""
    with pytest.raises(TypeError, match="None"):
        func(None)


@pytest.mark.parametrize(
    "Q_1,beta",
    [
        (1.0, 0.13),
        (2.0, 0.70),
        (1.0, 0.99),
        (1.5, 0.50),
        (2.5, 0.95),
    ],
)
def test_worst_month_to_annual_clamps_q_ge_1_when_q3_below_1(Q_1, beta):
    """When Q_3 < 1, worst_month_to_annual must enforce Q >= 1 (p <= p_w) and invert accurately."""
    Q_3 = Q_1 * (3.0 ** (-beta))
    assert Q_3 < 1.0

    p_grid = np.array([0.0, 1e-6, 1e-3, 0.05, 0.2, 0.5, 1.0, 1.5, 2.5, 3.0, 10.0, 30.0, 60.0, 100.0])
    pw = itu841.annual_to_worst_month(p_grid, Q_1=Q_1, beta=beta)
    p_back = itu841.worst_month_to_annual(pw, Q_1=Q_1, beta=beta)

    np.testing.assert_allclose(p_back.value, p_grid, rtol=1e-10, atol=1e-10)
    assert np.all(p_back.value <= pw.value + 1e-12)

    # Also verify cumulative mode
    qw = itu841.annual_to_worst_month(100.0 - p_grid, Q_1=Q_1, beta=beta, cumulative=True)
    q_back = itu841.worst_month_to_annual(qw, Q_1=Q_1, beta=beta, cumulative=True)
    np.testing.assert_allclose(q_back.value, 100.0 - p_grid, rtol=1e-10, atol=1e-10)


def test_worst_month_to_annual_random_q3_below_1_roundtrip():
    """Random valid (Q_1, beta) pairs with Q_3 < 1 must round-trip cleanly and satisfy p <= p_w."""
    rng = np.random.default_rng(841)
    p_grid = np.geomspace(1e-6, 100.0, 50)
    checked = 0
    while checked < 40:
        beta = float(rng.uniform(0.01, 0.99))
        Q_1 = float(rng.uniform(1.0, min(12.0, 3.0**beta)))
        if Q_1 * (3.0 ** (-beta)) >= 1.0:
            continue
        pw = itu841.annual_to_worst_month(p_grid, Q_1=Q_1, beta=beta)
        p_back = itu841.worst_month_to_annual(pw, Q_1=Q_1, beta=beta)
        np.testing.assert_allclose(p_back.value, p_grid, rtol=1e-9, atol=1e-9)
        assert np.all(p_back.value <= pw.value + 1e-12)
        checked += 1


@pytest.mark.parametrize("version", [5, 6, 7])
@pytest.mark.parametrize("effect", ["trans_horizon_land", "trans_horizon_sea"])
@pytest.mark.parametrize("N_s", [381.0, 400.0, 1e6])
def test_global_trans_horizon_high_ns_clamped_without_warning(version, effect, N_s):
    """High finite N_s must clamp Q_1 to [1, 12] without overflow warnings."""
    itu841.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        Q_1, beta = itu841.get_parameters("global", effect, N_s=N_s)
    assert not caught
    assert type(Q_1) is float
    assert type(beta) is float
    assert Q_1 == 1.0
    assert beta == 0.13
    # Must be directly usable by conversion_factor
    assert np.isfinite(itu841.conversion_factor(1.0, Q_1=Q_1, beta=beta).value)


@pytest.mark.parametrize("version", [5, 6, 7])
@pytest.mark.parametrize("effect", ["trans_horizon_land", "trans_horizon_sea"])
@pytest.mark.parametrize("N_s", [np.nan, np.inf, -np.inf])
def test_global_trans_horizon_nonfinite_ns_raises(version, effect, N_s):
    """Non-finite N_s values must raise ValueError."""
    itu841.change_version(version)
    with pytest.raises(ValueError, match="finite"):
        itu841.get_parameters("global", effect, N_s=N_s)


def test_global_trans_horizon_boundary_ns_returns_float():
    """Nominal and near-boundary N_s return plain float Q_1 in [1, 12]."""
    itu841.change_version(7)
    ns_crit = 75.0 * np.log(160.0)
    q_lo, b_lo = itu841.get_parameters("global", "trans_horizon_land", N_s=ns_crit - 1e-4)
    assert type(q_lo) is float
    assert 1.0 <= q_lo <= 12.0
    assert b_lo == 0.13

    q_300, _ = itu841.get_parameters("global", "trans_horizon_land", N_s=300.0)
    assert type(q_300) is float
    assert np.isclose(q_300, 5.8 - 0.03 * np.exp(4.0), rtol=0.0, atol=1e-15)


@pytest.mark.parametrize("eps", [1e-8, 1e-10, 1e-12, 1e-14, 1e-15])
def test_worst_month_to_annual_no_cancellation_near_q3_ten_thirds(eps):
    """As Q_3 approaches (10/3)-, worst_month_to_annual must not suffer catastrophic cancellation."""
    beta = 0.13
    Q_3 = 10.0 / 3.0 - eps
    Q_1 = Q_3 * (3.0**beta)

    p_100 = itu841.worst_month_to_annual(100.0, Q_1=Q_1, beta=beta).value
    assert p_100 == 100.0

    pw_30 = 30.0 * Q_3
    pw_mid = 0.5 * (pw_30 + 100.0)
    p_mid = itu841.worst_month_to_annual(pw_mid, Q_1=Q_1, beta=beta).value
    # As Q_3 -> 10/3-, p(pw_mid) -> sqrt(30 * 100) ≈ 54.77225575
    assert np.isclose(p_mid, np.sqrt(3000.0), rtol=0.05)


def test_worst_month_to_annual_and_conversion_factor_no_overflow_warning():
    """Eager branch evaluations must not emit RuntimeWarning for extreme valid parameters."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        p_out = itu841.worst_month_to_annual(np.array([0.0, 1.0, 50.0, 100.0]), Q_1=2.85, beta=0.999)
        q_out = itu841.conversion_factor(np.array([0.0, 1e-320, 1.0, 100.0]), Q_1=2.85, beta=0.99)
    assert not caught
    assert np.all(np.isfinite(p_out.value))
    assert np.all(np.isfinite(q_out.value))
