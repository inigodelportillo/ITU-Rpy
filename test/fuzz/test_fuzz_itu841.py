"""Deterministic fuzz and invariant test suite for ITU-R P.841 (versions 0–7).

Covers all four model-specific public functions (``get_parameters``,
``conversion_factor``, ``annual_to_worst_month``, ``worst_month_to_annual``)
across all implemented versions (P.841-0 through P.841-7).

Checks:
- Finitedness, range bounds (``1 <= Q <= 12``, ``0 <= p, p_w <= 100``), and ``p <= p_w``
- Monotonicity of ``Q(p)``, ``annual_to_worst_month(p)``, and ``worst_month_to_annual(p_w)``
- Continuity across all piecewise boundaries (``p_0``, ``3%``, ``30%``, ``pw_0``, ``pw_3``, ``pw_30``)
- Exact round-trip ``worst_month_to_annual(annual_to_worst_month(p)) == p`` (exceedance & cumulative)
- Table 1 lookups across all versions (0–7), case/whitespace/hyphen normalization, and ``N_s`` formula
- Scalar-vs-array consistency and Astropy unit conversions (``u.pct``, ``u.percent``, ``u.one``, ``1e-6``, ``u.dB``)
- Edge and invalid inputs (``0``, ``100``, ``<0``, ``>100``, ``-inf``, ``inf``, ``NaN``, ``None``, bad params)
- Confirmed real bugs tracked with ``@pytest.mark.xfail(..., strict=True)``
"""

from __future__ import annotations

import warnings
from collections.abc import Generator

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu841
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

VERSIONS = [0, 1, 2, 3, 4, 5, 6, 7]
EXPECTED_TABLE_COUNTS = {
    0: 28,
    1: 33,
    2: 35,
    3: 46,
    4: 53,
    5: 51,
    6: 51,
    7: 51,
}
# Representative (Q_1, beta) pairs spanning Table 1 (including Q_3 < 10/3 and Q_3 > 10/3)
TABLE_REPRESENTATIVE_PARAMS = [
    (2.85, 0.13),  # global planning (Q_3 = 2.47 < 10/3)
    (2.82, 0.15),  # tropical_temperate_frequent_rain
    (4.48, 0.11),  # dry_temperate_polar_desert (Q_3 = 3.97 > 10/3)
    (1.5, 0.25),  # congo (smallest Q_1 in Table 1, Q_3 = 1.14 >= 1)
    (6.7, 0.10),  # kyrgyzstan_mountainous (largest Q_1 in Table 1, Q_3 = 6.00)
    (3.7, 0.19),  # europe_north_west_11ghz
    (4.3, 0.08),  # canada_prairie_north (smallest beta in Table 1)
    (2.25, 0.21),  # brazil_tropical_maritime
    (5.0, 0.11),  # europe_north_west trans_horizon_sea (v0 only)
]


@pytest.fixture(autouse=True)
def _restore_default_version() -> Generator[None, None, None]:
    """Always restore P.841-7 after each test so ordering cannot leak state."""
    yield
    itu841.change_version(7)


def _version_table(version: int) -> dict[tuple[str, str], tuple[float, float]]:
    cls = getattr(itu841, f"_ITU841_{version}")
    return dict(cls._table_1)


@pytest.mark.parametrize("version", VERSIONS)
def test_version_table_sizes_and_all_entries_valid(version: int) -> None:
    """Every Table 1 entry in every version (0–7) matches expected count and parameter bounds."""
    itu841.change_version(version)
    assert itu841.get_version() == version

    tbl = _version_table(version)
    assert len(tbl) == EXPECTED_TABLE_COUNTS[version]

    p_grid = np.concatenate([[0.0], np.geomspace(1e-8, 100.0, 500)])
    for (region, effect), (exp_q1, exp_beta) in tbl.items():
        q1, beta = itu841.get_parameters(region, effect)
        assert (q1, beta) == (exp_q1, exp_beta)
        assert 1.0 <= q1 <= 12.0
        assert 0.0 < beta < 1.0
        # All real Table 1 entries satisfy Q_3 >= 1.0
        q3 = q1 * (3.0 ** (-beta))
        assert q3 >= 1.0, f"Unexpected Q_3 < 1 in v{version} Table 1: ({region}, {effect}) -> {q3}"

        Q = assert_in_range(
            itu841.conversion_factor(p_grid, Q_1=q1, beta=beta),
            1.0,
            12.0,
            label=f"v{version} Q ({region}, {effect})",
        )
        pw = assert_in_range(
            itu841.annual_to_worst_month(p_grid, Q_1=q1, beta=beta),
            0.0,
            100.0,
            label=f"v{version} pw ({region}, {effect})",
        )
        assert np.all(pw >= p_grid - 1e-12), f"pw < p for v{version} ({region}, {effect})"
        assert_monotone(p_grid, Q, direction="non_increasing", atol=1e-12, label=f"v{version} Q mono")
        assert_monotone(p_grid, pw, direction="non_decreasing", atol=1e-12, label=f"v{version} pw mono")

        p_rt = assert_in_range(
            itu841.worst_month_to_annual(pw, Q_1=q1, beta=beta),
            0.0,
            100.0,
            label=f"v{version} p_rt ({region}, {effect})",
        )
        unsat = pw < 100.0 - 1e-12
        np.testing.assert_allclose(
            p_rt[unsat],
            p_grid[unsat],
            rtol=1e-12,
            atol=1e-12,
            err_msg=f"Round-trip failed for v{version} ({region}, {effect})",
        )


@pytest.mark.parametrize("version", VERSIONS)
def test_version_specific_table_evolution(version: int) -> None:
    """Verify documented Table 1 presence/absence and N_s behavior across versions 0–7."""
    itu841.change_version(version)

    # Global rain_rate: absent in v0 and v4..v7, present in v1..v3
    if version in (1, 2, 3):
        assert itu841.get_parameters("global", "rain_rate") == (2.85, 0.13)
    else:
        with pytest.raises(ValueError, match="No Table 1 entry"):
            itu841.get_parameters("global", "rain_rate")

    # Europe North West sea trans-horizon: unsplit in v0, split into 1.3/11 GHz in v1..v7
    if version == 0:
        assert itu841.get_parameters("europe_north_west", "trans_horizon_sea") == (5.0, 0.11)
        with pytest.raises(ValueError, match="No Table 1 entry"):
            itu841.get_parameters("europe_north_west_1.3ghz", "trans_horizon_sea")
    else:
        assert itu841.get_parameters("europe_north_west_1.3ghz", "trans_horizon_sea") == (4.9, 0.11)
        assert itu841.get_parameters("europe_north_west_11ghz", "trans_horizon_sea") == (3.7, 0.19)
        with pytest.raises(ValueError, match="No Table 1 entry"):
            itu841.get_parameters("europe_north_west", "trans_horizon_sea")

    # UK 40/50 GHz & South Korea added in v2
    if version >= 2:
        assert itu841.get_parameters("europe_uk_40_50ghz", "rain_slant") == (2.54, 0.13)
        assert itu841.get_parameters("south_korea", "rain_rate") == (4.6, 0.12)
    else:
        with pytest.raises(ValueError, match="No Table 1 entry"):
            itu841.get_parameters("europe_uk_40_50ghz", "rain_slant")

    # Russia/Brazil rain_rate added in v3; Australia updated in v3
    if version >= 3:
        assert itu841.get_parameters("australia_temperate_coastal", "rain_rate") == (2.65, 0.17)
        assert itu841.get_parameters("brazil_equatorial", "rain_rate") == (2.85, 0.13)
    elif version in (1, 2):
        assert itu841.get_parameters("australia_temperate_coastal", "rain_rate") == (2.25, 0.21)
        with pytest.raises(ValueError, match="No Table 1 entry"):
            itu841.get_parameters("brazil_equatorial", "rain_rate")

    # Global rain_rate subregions, Kyrgyzstan, China added in v4
    if version >= 4:
        assert itu841.get_parameters("tropical_temperate_frequent_rain", "rain_rate") == (2.82, 0.15)
        assert itu841.get_parameters("dry_temperate_polar_desert", "rain_rate") == (4.48, 0.11)
        assert itu841.get_parameters("kyrgyzstan_mountainous", "rain_rate") == (6.70, 0.10)
        assert itu841.get_parameters("china_desert", "rain_rate") == (5.40, 0.10)
    else:
        with pytest.raises(ValueError, match="No Table 1 entry"):
            itu841.get_parameters("kyrgyzstan_mountainous", "rain_rate")

    # Global trans-horizon paths: constant (2.85, 0.13) in v0..v4, N_s-dependent in v5..v7
    for eff in ("trans_horizon_land", "trans_horizon_sea"):
        if version <= 4:
            assert itu841.get_parameters("global", eff) == (2.85, 0.13)
            assert itu841.get_parameters("global", eff, N_s=300.0) == (2.85, 0.13)
        else:
            with pytest.raises(ValueError, match="N_s is required"):
                itu841.get_parameters("global", eff)
            for ns in (200.0, 280.0, 300.0, 350.0, 375.0):
                q1, beta = itu841.get_parameters("global", eff, N_s=ns)
                expected_q1 = 5.8 - 0.03 * np.exp(ns / 75.0)
                assert np.isclose(q1, expected_q1, rtol=0.0, atol=1e-12)
                assert beta == 0.13
                assert 1.0 <= q1 <= 12.0


def test_get_parameters_normalization_and_errors() -> None:
    """Case, whitespace, and hyphen normalization work; unknown keys and invalid versions fail."""
    assert itu841.get_parameters("  Global  ", "  Rain-Slant ") == (2.85, 0.13)
    assert itu841.get_parameters("EUROPE NORTH-WEST", "trans-horizon land") == (3.3, 0.18)
    assert itu841.get_parameters("europe_north_west_1.3ghz", "trans horizon sea") == (4.9, 0.11)
    assert itu841.get_parameters("global", "trans_horizon_land", N_s=300.0 * u.dimensionless_unscaled)[1] == 0.13

    with pytest.raises(ValueError, match="No Table 1 entry"):
        itu841.get_parameters("atlantis", "rain_slant")
    with pytest.raises(ValueError, match="No Table 1 entry"):
        itu841.get_parameters("global", "fog")
    with pytest.raises(ValueError, match="not implemented"):
        itu841.change_version(99)
    with pytest.raises(ValueError, match="not implemented"):
        itu841.change_version(-1)


@pytest.mark.parametrize("version", VERSIONS)
def test_numeric_equivalence_across_all_versions(version: int) -> None:
    """All versions 0–7 share numerically identical conversion equations."""
    p = np.concatenate([[0.0], np.geomspace(1e-8, 100.0, 300)])
    itu841.change_version(7)
    ref_q = to_float_array(itu841.conversion_factor(p, Q_1=2.85, beta=0.13))
    ref_pw = to_float_array(itu841.annual_to_worst_month(p, Q_1=2.85, beta=0.13))
    ref_p = to_float_array(itu841.worst_month_to_annual(p, Q_1=2.85, beta=0.13))
    ref_qw = to_float_array(itu841.annual_to_worst_month(p, Q_1=2.85, beta=0.13, cumulative=True))
    ref_q_rt = to_float_array(itu841.worst_month_to_annual(ref_qw, Q_1=2.85, beta=0.13, cumulative=True))

    itu841.change_version(version)
    np.testing.assert_array_equal(to_float_array(itu841.conversion_factor(p, 2.85, 0.13)), ref_q)
    np.testing.assert_array_equal(to_float_array(itu841.annual_to_worst_month(p, 2.85, 0.13)), ref_pw)
    np.testing.assert_array_equal(to_float_array(itu841.worst_month_to_annual(p, 2.85, 0.13)), ref_p)
    np.testing.assert_array_equal(to_float_array(itu841.annual_to_worst_month(p, 2.85, 0.13, cumulative=True)), ref_qw)
    np.testing.assert_array_equal(to_float_array(itu841.worst_month_to_annual(ref_qw, 2.85, 0.13, cumulative=True)), ref_q_rt)


def test_random_fuzz_valid_parameters_q3_ge_1() -> None:
    """Fuzz 400 random (Q_1, beta) pairs with Q_3 >= 1 for bounds, monotonicity, and round-trip."""
    rng = make_rng(84101)
    p_grid = np.concatenate([[0.0], np.geomspace(1e-8, 100.0, 250)])
    pw_grid = np.linspace(0.0, 100.0, 251)

    tested = 0
    while tested < 400:
        beta = float(rng.uniform(1e-3, 0.99))
        q1_min = max(1.0, 3.0**beta)  # ensures Q_3 = Q_1 * 3^(-beta) >= 1.0
        q1 = float(rng.uniform(q1_min, 12.0))
        q3 = q1 * (3.0 ** (-beta))
        # Avoid ultra-tight neighborhood of Q_3 == 10/3 tested separately below
        if abs(q3 - 10.0 / 3.0) < 1e-6:
            continue

        Q = assert_in_range(itu841.conversion_factor(p_grid, q1, beta), 1.0, 12.0, label=f"Q({q1:.3f},{beta:.3f})")
        pw = assert_in_range(itu841.annual_to_worst_month(p_grid, q1, beta), 0.0, 100.0, label=f"pw({q1:.3f},{beta:.3f})")
        p_from_pw = assert_in_range(
            itu841.worst_month_to_annual(pw_grid, q1, beta), 0.0, 100.0, label=f"w2a({q1:.3f},{beta:.3f})"
        )

        assert_monotone(p_grid, Q, direction="non_increasing", atol=1e-12, label=f"Q mono ({q1:.3f},{beta:.3f})")
        assert_monotone(p_grid, pw, direction="non_decreasing", atol=1e-12, label=f"pw mono ({q1:.3f},{beta:.3f})")
        assert_monotone(pw_grid, p_from_pw, direction="non_decreasing", atol=1e-12, label=f"w2a mono ({q1:.3f},{beta:.3f})")
        assert np.all(pw >= p_grid - 1e-12)
        assert np.all(p_from_pw <= pw_grid + 1e-12)

        p_rt = to_float_array(itu841.worst_month_to_annual(pw, q1, beta))
        assert_all_finite(p_rt, label=f"p_rt({q1:.3f},{beta:.3f})")
        unsat = pw < 100.0 - 1e-12
        np.testing.assert_allclose(p_rt[unsat], p_grid[unsat], rtol=1e-8, atol=1e-10)
        tested += 1


@pytest.mark.parametrize("q1,beta", TABLE_REPRESENTATIVE_PARAMS)
def test_piecewise_boundaries_and_dense_continuity(q1: float, beta: float) -> None:
    """Q(p), annual_to_worst_month(p), and worst_month_to_annual(p_w) are continuous across all regimes."""
    p_0 = (q1 / 12.0) ** (1.0 / beta)
    q3 = q1 * (3.0 ** (-beta))
    pw_0 = 12.0 * p_0
    pw_3 = 3.0 * q3
    pw_30 = 30.0 * q3

    # Forward boundaries: p_0, 3%, 30%
    for bnd in (p_0, 3.0, 30.0):
        eps = min(1e-6, bnd * 1e-4)
        assert_boundary_jump_free(
            lambda x: itu841.conversion_factor(x, q1, beta),
            bnd,
            eps=eps,
            abs_tol=1e-3,
            rel_tol=1e-3,
            label=f"Q({q1},{beta}) at p={bnd}",
        )
        assert_boundary_jump_free(
            lambda x: itu841.annual_to_worst_month(x, q1, beta),
            bnd,
            eps=eps,
            abs_tol=1e-3,
            rel_tol=1e-3,
            label=f"a2w({q1},{beta}) at p={bnd}",
        )

    # Inverse boundaries: pw_0, pw_3, and pw_30 (when < 100)
    inv_bnds = [pw_0, pw_3] + ([pw_30] if pw_30 < 100.0 else [])
    for bnd in inv_bnds:
        eps = min(1e-6, bnd * 1e-4)
        assert_boundary_jump_free(
            lambda x: itu841.worst_month_to_annual(x, q1, beta),
            bnd,
            eps=eps,
            abs_tol=1e-3,
            rel_tol=1e-3,
            label=f"w2a({q1},{beta}) at pw={bnd}",
        )

    # Dense global sweeps (log + linear merged)
    p_dense = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, 100.0, 800), np.linspace(0.0, 100.0, 800)]))
    Q_dense = itu841.conversion_factor(p_dense, q1, beta)
    pw_dense = itu841.annual_to_worst_month(p_dense, q1, beta)
    assert_continuous(p_dense, Q_dense, abs_tol=0.15, rel_tol=0.05, label=f"Q dense ({q1},{beta})")
    assert_continuous(p_dense, pw_dense, abs_tol=0.6, rel_tol=0.05, label=f"a2w dense ({q1},{beta})")

    pw_dense_in = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, 100.0, 800), np.linspace(0.0, 100.0, 800)]))
    p_inv_dense = itu841.worst_month_to_annual(pw_dense_in, q1, beta)
    assert_continuous(pw_dense_in, p_inv_dense, abs_tol=0.35, rel_tol=0.05, label=f"w2a dense ({q1},{beta})")


def test_cumulative_mode_exact_duality_and_round_trip() -> None:
    """Cumulative mode satisfies q_w = 100 - a2w(100 - q) and round-trips cleanly."""
    q = np.unique(np.concatenate([[0.0, 1e-12, 1e-6], np.linspace(0.0, 100.0, 500), [100.0 - 1e-12, 100.0]]))
    for q1, beta in [(2.85, 0.13), (2.82, 0.15), (4.48, 0.11), (1.5, 0.25)]:
        qw = assert_in_range(
            itu841.annual_to_worst_month(q, Q_1=q1, beta=beta, cumulative=True),
            0.0,
            100.0,
            label=f"qw ({q1},{beta})",
        )
        expected_qw = 100.0 - to_float_array(itu841.annual_to_worst_month(100.0 - q, Q_1=q1, beta=beta, cumulative=False))
        np.testing.assert_allclose(qw, expected_qw, rtol=0.0, atol=1e-13)
        assert_monotone(q, qw, direction="non_decreasing", atol=1e-12, label=f"qw mono ({q1},{beta})")
        assert np.all(qw <= q + 1e-12)

        q_rt = assert_in_range(
            itu841.worst_month_to_annual(qw, Q_1=q1, beta=beta, cumulative=True),
            0.0,
            100.0,
            label=f"q_rt ({q1},{beta})",
        )
        unsat = qw > 0.0 + 1e-12
        np.testing.assert_allclose(q_rt[unsat], q[unsat], rtol=1e-10, atol=1e-12)


def test_p841_7_documented_power_law_formulas() -> None:
    """Verify inverse matches P.841-7 Annex 1 Eqs. (7), (8), and (9) within their rounded precision."""
    checks = [
        ("global", "rain_slant", 0.30, 1.15, 1.9e-4, 7.4),
        ("tropical_temperate_frequent_rain", "rain_rate", 0.30, 1.18, 7.7e-4, 7.17),
        ("dry_temperate_polar_desert", "rain_rate", 0.19, 1.12, 1.55e-3, 11.91),
    ]
    for region, effect, coef, exponent, pw_lo, pw_hi in checks:
        q1, beta = itu841.get_parameters(region, effect)
        pw = np.geomspace(pw_lo, pw_hi, 100)
        actual = to_float_array(itu841.worst_month_to_annual(pw, Q_1=q1, beta=beta))
        exact = (pw / q1) ** (1.0 / (1.0 - beta))
        approx = coef * (pw**exponent)
        np.testing.assert_allclose(actual, exact, rtol=1e-12, atol=0.0)
        np.testing.assert_allclose(actual, approx, rtol=0.05, atol=1e-4)


def test_scalar_vs_array_and_shape_handling() -> None:
    """Scalar calls match vectorized ndarray/list/tuple calls and preserve return units."""
    p_vals = np.array([0.0, 1e-7, 1e-3, 0.1, 1.0, 3.0, 10.0, 30.0, 60.0, 100.0])
    for fn, expected_unit in (
        (itu841.conversion_factor, u.dimensionless_unscaled),
        (itu841.annual_to_worst_month, u.pct),
        (itu841.worst_month_to_annual, u.pct),
    ):
        arr_out = fn(p_vals)
        list_out = fn(p_vals.tolist())
        tuple_out = fn(tuple(p_vals.tolist()))
        grid_out = fn(p_vals.reshape(2, 5))
        empty_out = fn(np.array([]))

        assert arr_out.unit == expected_unit
        assert list_out.unit == expected_unit
        assert tuple_out.unit == expected_unit
        assert grid_out.shape == (2, 5)
        assert empty_out.shape == (0,)
        np.testing.assert_array_equal(arr_out.value, np.asarray(list_out.value))
        np.testing.assert_array_equal(arr_out.value, np.asarray(tuple_out.value))
        np.testing.assert_array_equal(arr_out.value, grid_out.value.ravel())

        for i, pv in enumerate(p_vals):
            s_out = fn(float(pv))
            assert s_out.unit == expected_unit
            assert_scalar_matches_array(s_out, arr_out, index=i, rtol=0.0, atol=1e-15, label=f"{fn.__name__}[{i}]")


def test_astropy_unit_conversions() -> None:
    """Equivalent Astropy units yield identical outputs; incompatible units raise UnitConversionError."""
    for fn in (itu841.conversion_factor, itu841.annual_to_worst_month, itu841.worst_month_to_annual):
        ref = to_float_array(fn(1.0 * u.pct))
        for equiv in (
            1.0,
            1.0 * u.percent,
            0.01 * u.dimensionless_unscaled,
            10000.0 * u.Unit("1e-6"),
        ):
            np.testing.assert_allclose(to_float_array(fn(equiv)), ref, rtol=1e-13, atol=1e-15)

        with pytest.raises(u.UnitConversionError):
            fn(1.0 * u.dB)
        with pytest.raises(u.UnitConversionError):
            fn(1.0 * u.K)

    # Dimensionless Quantities for Q_1 / beta are accepted cleanly
    assert np.isclose(
        float(itu841.conversion_factor(1.0, Q_1=2.85 * u.dimensionless_unscaled, beta=0.13 * u.dimensionless_unscaled).value),
        2.85,
        rtol=0.0,
        atol=1e-15,
    )
    assert np.isclose(
        float(itu841.conversion_factor(1.0, Q_1=285.0 * u.pct, beta=13.0 * u.pct).value),
        2.85,
        rtol=0.0,
        atol=1e-15,
    )


def test_endpoint_and_invalid_domain_enforcement() -> None:
    """Endpoints 0/100 are exact; out-of-range probabilities, Inf, strings, and bad Q_1/beta raise."""
    for fn in (itu841.conversion_factor, itu841.annual_to_worst_month, itu841.worst_month_to_annual):
        for bad in (-1e-12, -1.0, -100.0, 100.0 + 1e-12, 101.0, np.inf, -np.inf):
            with pytest.raises(ValueError):
                fn(bad)
        with pytest.raises(ValueError):
            fn(np.array([1.0, -0.01]))
        with pytest.raises(ValueError):
            fn(np.array([1.0, 100.01]))
        with pytest.raises(ValueError):
            fn("1.0")
        with pytest.raises(TypeError):
            fn(1.0 + 0.0j)

    # Exact endpoints
    assert float(itu841.conversion_factor(0.0).value) == 12.0
    assert float(itu841.conversion_factor(-0.0).value) == 12.0
    assert float(itu841.conversion_factor(100.0).value) == 1.0
    assert float(itu841.annual_to_worst_month(0.0).value) == 0.0
    assert float(itu841.annual_to_worst_month(100.0).value) == 100.0
    assert float(itu841.worst_month_to_annual(0.0).value) == 0.0
    assert np.isclose(float(itu841.worst_month_to_annual(100.0).value), 100.0, rtol=1e-13, atol=0.0)

    # Invalid Q_1 and beta values
    for bad_q1, bad_beta in (
        (0.99, 0.13),
        (12.01, 0.13),
        (-2.85, 0.13),
        (np.nan, 0.13),
        (np.inf, 0.13),
        (2.85, 0.0),
        (2.85, -0.1),
        (2.85, 1.0),
        (2.85, 1.5),
        (2.85, np.nan),
        (2.85, np.inf),
    ):
        with pytest.raises(ValueError):
            itu841.conversion_factor(1.0, Q_1=bad_q1, beta=bad_beta)
        with pytest.raises(ValueError):
            itu841.worst_month_to_annual(1.0, Q_1=bad_q1, beta=bad_beta)


# ---------------------------------------------------------------------------
# Confirmed real bugs tracked with strict xfail
# ---------------------------------------------------------------------------


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu841.py:245-262: conversion_factor skips NaN in its [0, 100] range check "
        "and falls through all np.where branches to q_hi with p_pos=np.where(p>0, p, 1.0)=1.0, "
        "silently returning 12.0 (for Q_1=2.85, beta=0.13) instead of NaN or ValueError"
    ),
    strict=True,
)
@pytest.mark.parametrize("p_in", [np.nan, np.array([np.nan, 1.0])])
def test_bug_conversion_factor_nan_becomes_finite(p_in: float | np.ndarray) -> None:
    """NaN input to conversion_factor must not silently become a finite number."""
    try:
        out = to_float_array(itu841.conversion_factor(p_in))
    except ValueError:
        return
    assert np.all(np.isnan(np.atleast_1d(out)[:1]))


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu841.py:279-307: worst_month_to_annual skips NaN in its [0, 100] range check "
        "and replaces NaN with pw_pos=1.0 in p_branch4, silently returning 9.1075e-7 % (or 99.999999 % "
        "with cumulative=True) instead of NaN or ValueError"
    ),
    strict=True,
)
@pytest.mark.parametrize("cumulative", [False, True])
def test_bug_worst_month_to_annual_nan_becomes_finite(cumulative: bool) -> None:
    """NaN input to worst_month_to_annual must not silently become a finite probability."""
    try:
        out = float(to_float_array(itu841.worst_month_to_annual(np.nan, cumulative=cumulative)))
    except ValueError:
        return
    assert np.isnan(out)


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu841.py:244,266,278 via prepare_quantity: None passes through "
        "prepare_quantity(None, u.pct) unchanged and becomes np.asarray(None, float)=NaN; "
        "conversion_factor(None)->12.0, annual_to_worst_month(None)->nan%, "
        "worst_month_to_annual(None)->9.1075e-7% instead of raising TypeError/ValueError"
    ),
    strict=True,
)
@pytest.mark.parametrize("fn_name", ["conversion_factor", "annual_to_worst_month", "worst_month_to_annual"])
def test_bug_none_input_not_rejected(fn_name: str) -> None:
    """Passing None as probability should raise TypeError or ValueError."""
    fn = getattr(itu841, fn_name)
    with pytest.raises((TypeError, ValueError)):
        fn(None)


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu841.py:285-307: worst_month_to_annual omits the 1 <= Q <= 12 lower-bound "
        "clamp enforced by conversion_factor; whenever Q_3 = Q_1 * 3^(-beta) < 1.0 (valid domain "
        "1 <= Q_1 <= 12, 0 < beta < 1), it returns p > p_w and breaks round-trip by up to 23.1 pp"
    ),
    strict=True,
)
@pytest.mark.parametrize("q1,beta", [(1.0, 0.13), (2.0, 0.7), (1.0, 0.99)])
def test_bug_worst_month_to_annual_missing_q_ge_1_clamp(q1: float, beta: float) -> None:
    """For valid (Q_1, beta) with Q_3 < 1, worst_month_to_annual must still satisfy p <= p_w and round-trip."""
    p = np.array([0.0, 0.1, 1.0, 3.0, 10.0, 30.0, 50.0, 100.0])
    pw = to_float_array(itu841.annual_to_worst_month(p, Q_1=q1, beta=beta))
    p_rt = to_float_array(itu841.worst_month_to_annual(pw, Q_1=q1, beta=beta))
    assert np.all(p_rt <= pw + 1e-12), f"Got p_rt > pw: p_rt={p_rt}, pw={pw}"
    np.testing.assert_allclose(p_rt, p, rtol=1e-9, atol=1e-12)


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu841.py:229-233: in P.841-5/6/7, get_parameters('global', "
        "'trans_horizon_land'|'trans_horizon_sea', N_s=...) computes Q_1 = 5.8 - 0.03*exp(N_s/75) "
        "with no bounds check or clamping; N_s >= 381 N-units (realistic tropical values) yields Q_1 < 1 "
        "(negative at N_s >= 395, -inf on overflow, NaN on NaN) which conversion_factor immediately rejects"
    ),
    strict=True,
)
@pytest.mark.parametrize("ns", [381.0, 400.0, 1e6, np.nan])
@pytest.mark.parametrize("effect", ["trans_horizon_land", "trans_horizon_sea"])
def test_bug_global_trans_horizon_ns_produces_invalid_q1(ns: float, effect: str) -> None:
    """N_s-derived global trans-horizon Q_1 must be valid for conversion_factor or raise ValueError."""
    itu841.change_version(7)
    try:
        q1, beta = itu841.get_parameters("global", effect, N_s=ns)
    except ValueError:
        return
    q_val = to_float_array(itu841.conversion_factor(1.0, Q_1=q1, beta=beta))
    assert_in_range(q_val, 1.0, 12.0, label=f"{effect} N_s={ns}")


@pytest.mark.xfail(
    reason=(
        "Confirmed numerical bug in itu841.py:288,295: as Q_3 approaches 10/3 from below, "
        "alpha = log(Q_3)/log(0.3) -> -1 and exponent 1/(1+alpha) suffers catastrophic cancellation, "
        "returning 99.9055% at Q_3=10/3-1e-12 and 58.4320% at Q_3=10/3-1e-15 instead of 100.0%"
    ),
    strict=True,
)
def test_bug_worst_month_to_annual_cancellation_near_q3_ten_thirds() -> None:
    """When Q_3 is slightly below 10/3, p_w=100% must invert accurately to p=100%."""
    beta = 0.13
    q3 = 10.0 / 3.0 - 1e-12
    q1 = q3 * (3.0**beta)
    p_inv = float(to_float_array(itu841.worst_month_to_annual(100.0, Q_1=q1, beta=beta)))
    assert np.isclose(p_inv, 100.0, rtol=0.0, atol=1e-6), f"Got {p_inv!r} instead of 100.0"


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu841.py:293: p_branch2 = (pw_pos / Q_1) ** (1.0 / (1.0 - beta)) "
        "is evaluated eagerly over all elements including pw=100% before np.where selection, "
        "emitting RuntimeWarning: overflow encountered in power for beta near 1 (e.g. 0.999)"
    ),
    strict=True,
)
def test_bug_worst_month_to_annual_eager_branch2_overflow_warning() -> None:
    """Valid inputs with beta=0.999 should not trigger RuntimeWarning from unselected branch 2."""
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        out = to_float_array(itu841.worst_month_to_annual(np.array([0.0, 1.0, 50.0, 100.0]), Q_1=2.85, beta=0.999))
    assert_all_finite(out, label="beta=0.999")
