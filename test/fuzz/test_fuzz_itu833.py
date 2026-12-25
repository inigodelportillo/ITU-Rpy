"""Fuzz and invariant test suite for ITU-R P.833 (versions 2 through 10).

Covers every public function and version-specific behavior of
``itur.models.itu833`` with deterministic fuzzing, dense 1D sweeps, piecewise
branch-boundary checks, monotonicity checks, scalar-vs-array checks, and
Astropy unit-conversion checks.

Confirmed defects and unguarded formula/domain failures are encoded with
``@pytest.mark.xfail(..., strict=True)`` so CI stays green while strictly
tracking each issue.
"""

from __future__ import annotations

import warnings
from collections.abc import Iterator

import astropy.units as u
import numpy as np
import pytest
from scipy.special import erf

from itur.models import itu833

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

ALL_VERSIONS = [2, 3, 4, 5, 6, 7, 8, 9, 10]
V5_SPECIES = ["common_lime", "horse_chestnut", "london_plane", "silver_maple", "sycamore_maple"]
V6_NEW_SPECIES = [
    "american_plane",
    "dawn_redwood",
    "ginkgo",
    "himalayan_cedar",
    "japanese_cherry",
    "korean_pine",
    "trident_maple",
]
ALL_RET_SPECIES = sorted(V5_SPECIES + V6_NEW_SPECIES)
RET_TABLE_ENTRIES = sorted(itu833._RET_TABLES.items())
TABLE11_ENTRIES = sorted(itu833._TABLE11_WEIBULL_60GHZ.items())
TABLE12_ENTRIES = sorted(itu833._TABLE12_AOA_60GHZ.items())
TABLE14_SPECIES = sorted(itu833._TABLE14_DELAY_SPREAD)


@pytest.fixture(autouse=True)
def _restore_itu833_version() -> Iterator[None]:
    """Ensure every test leaves ``itu833`` on its previous active version."""
    prev = itu833.get_version()
    yield
    itu833.change_version(prev)


# ---------------------------------------------------------------------------
# Version matrix & module tables
# ---------------------------------------------------------------------------


def test_public_tables_are_finite_and_positive() -> None:
    """Validate bundled Table 1 and Table 13 constants."""
    assert len(itu833.WOODLAND_TABLE1_PARAMETERS) == 5
    for freq_mhz, row in itu833.WOODLAND_TABLE1_PARAMETERS.items():
        assert freq_mhz > 0
        assert np.isfinite(row["gamma"]) and row["gamma"] > 0
        assert np.isfinite(row["A_m"]) and row["A_m"] > 0
        assert row["polarization"] in {"horizontal", "slant"}

    assert len(itu833.WIND_FADE_TABLE13) == 3
    for row in itu833.WIND_FADE_TABLE13.values():
        for key in ("diameter_m", "no_wind_mean_dB", "no_wind_std_dB", "strong_wind_mean_dB", "strong_wind_std_dB"):
            assert np.isfinite(row[key]) and row[key] > 0


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_version_matrix_all_public_functions(version: int) -> None:
    """Every public function must either succeed cleanly or raise NotImplementedError."""
    itu833.change_version(version)
    assert itu833.get_version() == version

    # Available in all versions [2..10]
    assert_non_negative(assert_all_finite(itu833.maximum_woodland_attenuation(1.0)))
    assert_non_negative(assert_all_finite(itu833.woodland_attenuation(10.0, 0.2, 20.0)))
    assert_non_negative(assert_all_finite(itu833.single_tree_attenuation_below_1ghz(10.0, 0.2, A_max=5.0)))

    # Site-specific non-seasonal slant woodland: v7..10
    if version >= 7:
        assert_non_negative(assert_all_finite(itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0)))
    else:
        with pytest.raises(NotImplementedError):
            itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0)

    # Seasonal slant woodland, site-general, and 60.5 GHz CDFs: v10 only
    if version >= 10:
        assert_all_finite(itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="japan_cedar", month=7))
        assert_non_negative(assert_all_finite(itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0)))
        assert_in_range(itu833.seasonal_60ghz_attenuation_cdf(25.0, "birch", "summer"), 0.0, 1.0)
        assert_in_range(itu833.seasonal_60ghz_angle_of_arrival_cdf(0.0, "birch", "summer"), 0.0, 1.0)
    else:
        with pytest.raises(NotImplementedError):
            itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="japan_cedar", month=7)
        with pytest.raises(NotImplementedError):
            itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0)
        with pytest.raises(NotImplementedError):
            itu833.seasonal_60ghz_attenuation_cdf(25.0, "birch", "summer")
        with pytest.raises(NotImplementedError):
            itu833.seasonal_60ghz_angle_of_arrival_cdf(0.0, "birch", "summer")

    # Empirical single-tree model & geometry helpers: v2 (W), v3..4 (A_min)
    if version == 2:
        assert_non_negative(assert_all_finite(itu833.single_tree_attenuation_empirical(10.0, 10.0, W=5.0)))
        assert_non_negative(assert_all_finite(itu833.illumination_width(10.0, 5.0, 4.0, 10.0, 15.0, 6.0)))
        with pytest.raises(NotImplementedError):
            itu833.minimum_illumination_area(10.0, 5.0, 10.0, 15.0, 10.0, 15.0, 8.0, 6.0)
        with pytest.raises(ValueError):
            itu833.single_tree_attenuation_empirical(10.0, 10.0, A_min=10.0)
    elif version in (3, 4):
        assert_non_negative(assert_all_finite(itu833.single_tree_attenuation_empirical(10.0, 10.0, A_min=10.0)))
        assert_non_negative(assert_all_finite(itu833.minimum_illumination_area(10.0, 5.0, 10.0, 15.0, 10.0, 15.0, 8.0, 6.0)))
        with pytest.raises(NotImplementedError):
            itu833.illumination_width(10.0, 5.0, 4.0, 10.0, 15.0, 6.0)
        with pytest.raises(ValueError):
            itu833.single_tree_attenuation_empirical(10.0, 10.0, W=5.0)
    else:
        with pytest.raises(NotImplementedError):
            itu833.single_tree_attenuation_empirical(10.0, 10.0, A_min=10.0)
        with pytest.raises(NotImplementedError):
            itu833.illumination_width(10.0, 5.0, 4.0, 10.0, 15.0, 6.0)
        with pytest.raises(NotImplementedError):
            itu833.minimum_illumination_area(10.0, 5.0, 10.0, 15.0, 10.0, 15.0, 8.0, 6.0)

    # RET, loss combiner, and wind fade: v5..10
    if version >= 5:
        params = itu833.ret_vegetation_parameters("london_plane", 11.0, in_leaf=True)
        assert params["species"] == "london_plane"
        assert_non_negative(assert_all_finite(itu833.ret_scattered_attenuation(10.0, 0.7, 100.0, 0.95, 0.75, 10.0)))
        assert_all_finite(itu833.combine_single_tree_losses(20.0, 20.0, 20.0, 20.0, 10.0))
        assert_non_negative(assert_all_finite(itu833.wind_fade_std(10.0)))
    else:
        with pytest.raises(NotImplementedError):
            itu833.ret_vegetation_parameters("london_plane", 11.0)
        with pytest.raises(NotImplementedError):
            itu833.ret_scattered_attenuation(10.0, 0.7, 100.0, 0.95, 0.75, 10.0)
        with pytest.raises(NotImplementedError):
            itu833.combine_single_tree_losses(20.0, 20.0, 20.0, 20.0, 10.0)
        with pytest.raises(NotImplementedError):
            itu833.wind_fade_std(10.0)

    # Delay spread: v6..10
    if version >= 6:
        depth, ds = itu833.vegetation_delay_spread("ginkgo")
        assert depth.unit == u.m and depth.value > 0
        assert ds.unit == u.ns and ds.value > 0
    else:
        with pytest.raises(NotImplementedError):
            itu833.vegetation_delay_spread("ginkgo")


# ---------------------------------------------------------------------------
# maximum_woodland_attenuation & woodland_attenuation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_maximum_woodland_attenuation_sweeps_and_environments(version: int) -> None:
    """Verify environment gating, continuity, positivity, monotonicity, and units."""
    itu833.change_version(version)
    expected_envs = (
        ("rio_de_janeiro",)
        if version <= 3
        else (("rio_de_janeiro", "mulhouse") if version <= 6 else ("rio_de_janeiro", "mulhouse", "st_petersburg"))
    )
    freqs_ghz = np.geomspace(0.01, 100.0, 200)

    for env in expected_envs:
        am = itu833.maximum_woodland_attenuation(freqs_ghz, environment=env)
        assert am.unit == u.dB
        assert_non_negative(assert_all_finite(am, label=f"v{version}/{env}"), label=f"v{version}/{env}")
        assert_monotone(freqs_ghz, am, direction="non_decreasing", label=f"v{version}/{env}")
        assert_continuous(freqs_ghz, am, abs_tol=2.0, rel_tol=0.15, label=f"v{version}/{env}")
        assert_scalar_matches_array(
            itu833.maximum_woodland_attenuation(float(freqs_ghz[75]), environment=env),
            am,
            index=75,
            label=f"v{version}/{env}",
        )

    for disallowed in {"rio_de_janeiro", "mulhouse", "st_petersburg"} - set(expected_envs):
        with pytest.raises(ValueError):
            itu833.maximum_woodland_attenuation(1.0, environment=disallowed)

    # Unit equivalence: Hz / MHz / GHz / THz
    ref = itu833.maximum_woodland_attenuation(1.5 * u.GHz).value
    for q in (1.5e9 * u.Hz, 1500.0 * u.MHz, 1.5e-3 * u.THz):
        assert np.isclose(itu833.maximum_woodland_attenuation(q).value, ref, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(
    ("a1", "alpha"),
    [
        pytest.param(1.37 * u.dB, 0.42, id="A1_quantity"),
        pytest.param(np.array([1.0, 1.5]), 0.42, id="A1_array"),
        pytest.param(1.37, np.array([0.4, 0.5]), id="alpha_array"),
    ],
)
@pytest.mark.xfail(
    reason=(
        "maximum_woodland_attenuation annotates A1/alpha as NumberLike | None "
        "but casts them with float(), raising TypeError on Quantity or array inputs"
    ),
    strict=True,
)
def test_maximum_woodland_attenuation_override_numberlike_xfail(a1: object, alpha: object) -> None:
    itu833.change_version(10)
    res = itu833.maximum_woodland_attenuation(np.array([1.0, 2.0]), A1=a1, alpha=alpha)  # type: ignore[arg-type]
    assert_all_finite(res)


@pytest.mark.parametrize("version", [2, 5, 10])
def test_woodland_attenuation_sweeps_and_bounds(version: int) -> None:
    """Verify 0 <= A_ev <= A_m, monotonicity, continuity, units, and scalar/array match."""
    itu833.change_version(version)
    depths = np.linspace(0.0, 500.0, 250)
    a_m = 26.5
    gamma = 0.17
    att = itu833.woodland_attenuation(depths, gamma, a_m)
    assert att.unit == u.dB
    assert_in_range(att, 0.0, a_m, atol=1e-12, label=f"v{version} woodland_attenuation")
    assert_monotone(depths, att, direction="non_decreasing", label=f"v{version} d sweep")
    assert_continuous(depths, att, abs_tol=1.0, rel_tol=0.1, label=f"v{version} d sweep")
    assert np.isclose(att.value[0], 0.0, atol=1e-15)
    assert np.isclose(itu833.woodland_attenuation(1e6, gamma, a_m).value, a_m, rtol=1e-12)
    assert_scalar_matches_array(itu833.woodland_attenuation(float(depths[100]), gamma, a_m), att, index=100)

    # Unit conversion consistency
    u_val = itu833.woodland_attenuation(0.05 * u.km, 200.0 * u.dB / u.km, 20.0 * u.dB).value
    p_val = itu833.woodland_attenuation(50.0, 0.2, 20.0).value
    assert np.isclose(u_val, p_val, rtol=1e-12, atol=1e-12)

    # Randomized fuzz over valid positive inputs
    rng = make_rng()
    d_fuzz = rng.uniform(0.0, 1000.0, size=200)
    g_fuzz = rng.uniform(0.0, 5.0, size=200)
    am_fuzz = rng.uniform(1e-3, 100.0, size=200)
    res = itu833.woodland_attenuation(d_fuzz, g_fuzz, am_fuzz)
    assert_all_finite(res)
    assert_non_negative(res)
    assert np.all(res.value <= am_fuzz + 1e-12)


@pytest.mark.xfail(
    reason="woodland_attenuation does not validate gamma >= 0, returning negative excess attenuation",
    strict=True,
)
def test_woodland_attenuation_negative_gamma_xfail() -> None:
    itu833.change_version(10)
    with pytest.raises(ValueError):
        itu833.woodland_attenuation(10.0, -0.5, 20.0)


# ---------------------------------------------------------------------------
# slant_woodland_attenuation_site_specific & site_general
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [7, 8, 9, 10])
def test_slant_woodland_site_specific_austria_pine(version: int) -> None:
    """Verify Austria pine Eq. (3)-(4) continuity, monotonicity, units, and scalar match."""
    itu833.change_version(version)
    freqs = np.geomspace(0.1, 30.0, 120)
    depths = np.geomspace(0.1, 200.0, 120)
    els = np.linspace(1.0, 90.0, 120)

    lf = itu833.slant_woodland_attenuation_site_specific(freqs, 10.0, 25.0)
    ld = itu833.slant_woodland_attenuation_site_specific(2.0, depths, 25.0)
    le = itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, els)

    for label, x, y in (("f", freqs, lf), ("d", depths, ld), ("el", els, le)):
        assert_non_negative(assert_all_finite(y, label=label), label=label)
        assert_monotone(x, y, direction="non_decreasing", label=label)
        assert_continuous(x, y, abs_tol=1.5, rel_tol=0.15, label=label)

    assert_scalar_matches_array(itu833.slant_woodland_attenuation_site_specific(2.0, float(depths[50]), 25.0), ld, index=50)
    u_val = itu833.slant_woodland_attenuation_site_specific(2000.0 * u.MHz, 0.01 * u.km, np.deg2rad(25.0) * u.rad).value
    p_val = itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0).value
    assert np.isclose(u_val, p_val, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("species", ["japan_cedar", "kenya_juniperus"])
def test_slant_woodland_site_specific_seasonal_v10(species: str) -> None:
    """Verify seasonal Eq. (5) hemisphere symmetry, Dec-Jan wrap, and d/el sweeps."""
    itu833.change_version(10)
    months = np.arange(1, 13, dtype=float)
    ln = itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type=species, month=months, hemisphere="north")
    ls = itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type=species, month=months, hemisphere="south")
    assert_all_finite(ln)
    assert_all_finite(ls)
    assert np.allclose(ln.value, np.roll(ls.value, 6), rtol=1e-12, atol=1e-12)
    # Dec-Jan wrap equality
    assert np.isclose(ln.value[0], ln.value[-1], rtol=1e-12, atol=1e-12)

    depths = np.linspace(10.0, 200.0, 120)
    els = np.linspace(0.5, 90.0, 120)
    ld = itu833.slant_woodland_attenuation_site_specific(2.0, depths, 25.0, tree_type=species, month=7)
    le = itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, els, tree_type=species, month=7)
    assert_non_negative(ld)
    assert_monotone(depths, ld, direction="non_decreasing")
    assert_continuous(depths, ld, abs_tol=1.0, rel_tol=0.1)
    assert_monotone(els, le, direction="non_increasing")
    assert_scalar_matches_array(
        itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type=species, month=7),
        ln,
        index=6,
    )


@pytest.mark.parametrize(
    ("tree_type", "month", "el"),
    [
        pytest.param("austria_pine", None, -5.0, id="pine_neg_el_nan"),
        pytest.param("japan_cedar", 7, -0.01, id="seasonal_el_singularity_inf"),
        pytest.param("japan_cedar", 7, -1.0, id="seasonal_neg_el_nan"),
    ],
)
@pytest.mark.xfail(
    reason="slant_woodland_attenuation_site_specific does not validate el >= 0, producing inf/NaN at el <= -E",
    strict=True,
)
def test_slant_woodland_site_specific_negative_elevation_xfail(tree_type: str, month: int | None, el: float) -> None:
    itu833.change_version(10)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        res = itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, el, tree_type=tree_type, month=month)
    assert_all_finite(res)


@pytest.mark.xfail(
    reason=(
        "Seasonal slant_woodland_attenuation_site_specific (Eq. 5) subtracts 4 dB without clamping, "
        "producing negative attenuation at small valid depths (e.g. d=1 m -> -4 dB) and low frequencies"
    ),
    strict=True,
)
def test_slant_woodland_site_specific_seasonal_negative_loss_xfail() -> None:
    itu833.change_version(10)
    res = itu833.slant_woodland_attenuation_site_specific(2.0, 1.0, 25.0, tree_type="japan_cedar", month=7)
    assert_non_negative(res)


@pytest.mark.parametrize("species", ["japan_cedar", "kenya_juniperus"])
def test_slant_woodland_site_general_sweeps_v10(species: str) -> None:
    """Verify Eq. (6) monotonicity in p and el, finiteness, units, and scalar match."""
    itu833.change_version(10)
    ps = np.geomspace(0.01, 100.0, 200)
    els = np.linspace(0.5, 90.0, 200)
    for el in (0.0, 15.0, 30.0, 90.0):
        lp = itu833.slant_woodland_attenuation_site_general(2.0, el, ps, tree_type=species)
        assert lp.unit == u.dB
        assert_non_negative(assert_all_finite(lp, label=f"{species}/el={el}"), label=f"{species}/el={el}")
        assert_monotone(ps, lp, direction="non_decreasing", label=f"{species}/p/el={el}")
        assert_continuous(ps, lp, abs_tol=2.0, rel_tol=0.15, label=f"{species}/p/el={el}")

    le = itu833.slant_woodland_attenuation_site_general(2.0, els, 50.0, tree_type=species)
    assert_non_negative(assert_all_finite(le))
    assert_monotone(els, le, direction="non_increasing")
    assert_scalar_matches_array(
        itu833.slant_woodland_attenuation_site_general(2.0, 30.0, float(ps[80]), tree_type=species),
        itu833.slant_woodland_attenuation_site_general(2.0, 30.0, ps, tree_type=species),
        index=80,
    )
    u_val = itu833.slant_woodland_attenuation_site_general(
        2000.0 * u.MHz, np.deg2rad(30.0) * u.rad, 0.5 * u.dimensionless_unscaled, tree_type=species
    ).value
    p_val = itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0, tree_type=species).value
    assert np.isclose(u_val, p_val, rtol=1e-12, atol=1e-12)


@pytest.mark.xfail(
    reason="slant_woodland_attenuation_site_general does not validate el >= 0, producing inf at el=-0.01 and NaN below",
    strict=True,
)
def test_slant_woodland_site_general_negative_elevation_xfail() -> None:
    itu833.change_version(10)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        res = itu833.slant_woodland_attenuation_site_general(2.0, -0.01, 50.0)
    assert_all_finite(res)


@pytest.mark.xfail(
    reason=(
        "slant_woodland_attenuation_site_general (Eq. 6) returns negative loss for valid low-f / high-el / high-p "
        "inputs (e.g. f=0.1 GHz, el=90 deg, p=100% -> -0.576 dB)"
    ),
    strict=True,
)
def test_slant_woodland_site_general_negative_loss_xfail() -> None:
    itu833.change_version(10)
    res = itu833.slant_woodland_attenuation_site_general(0.1, 90.0, 100.0)
    assert_non_negative(res)


# ---------------------------------------------------------------------------
# single_tree_attenuation_below_1ghz
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [2, 5, 10])
def test_single_tree_below_1ghz_cap_boundary(version: int) -> None:
    """Verify linear ramp, cap boundary continuity, monotonicity, and unit conversion."""
    itu833.change_version(version)
    gamma = 0.25
    a_max = 6.0
    depths = np.linspace(0.0, 60.0, 200)
    att = itu833.single_tree_attenuation_below_1ghz(depths, gamma, A_max=a_max)
    assert_in_range(att, 0.0, a_max, atol=1e-12)
    assert_monotone(depths, att, direction="non_decreasing")
    assert_continuous(depths, att, abs_tol=0.2, rel_tol=0.05)
    assert_boundary_jump_free(
        lambda d: itu833.single_tree_attenuation_below_1ghz(d, gamma, A_max=a_max),
        a_max / gamma,
        eps=1e-4,
        abs_tol=1e-3,
        rel_tol=1e-3,
        label="A_max cap boundary",
    )
    assert_scalar_matches_array(
        itu833.single_tree_attenuation_below_1ghz(float(depths[120]), gamma, A_max=a_max), att, index=120
    )
    u_val = itu833.single_tree_attenuation_below_1ghz(0.01 * u.km, 250.0 * u.dB / u.km, A_max=2.0 * u.dB).value
    assert np.isclose(u_val, 2.0, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(
    ("gamma", "a_max"),
    [
        pytest.param(-0.5, None, id="negative_gamma"),
        pytest.param(0.5, -5.0, id="negative_A_max"),
    ],
)
@pytest.mark.xfail(
    reason="single_tree_attenuation_below_1ghz does not validate gamma >= 0 or A_max >= 0",
    strict=True,
)
def test_single_tree_below_1ghz_negative_params_xfail(gamma: float, a_max: float | None) -> None:
    itu833.change_version(10)
    with pytest.raises(ValueError):
        itu833.single_tree_attenuation_below_1ghz(10.0, gamma, A_max=a_max)


# ---------------------------------------------------------------------------
# single_tree_attenuation_empirical, illumination_width, minimum_illumination_area
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("in_leaf", [True, False])
def test_single_tree_empirical_v2_and_illumination_width(in_leaf: bool) -> None:
    """Verify P.833-2 dual-slope empirical model and illumination width W."""
    itu833.change_version(2)
    depths = np.linspace(0.0, 100.0, 200)
    widths = np.linspace(1.0, 50.0, 100)
    freqs = np.geomspace(3.0, 100.0, 120)

    ad = itu833.single_tree_attenuation_empirical(10.0, depths, in_leaf=in_leaf, W=5.0)
    aw = itu833.single_tree_attenuation_empirical(10.0, 10.0, in_leaf=in_leaf, W=widths)
    af = itu833.single_tree_attenuation_empirical(freqs, 10.0, in_leaf=in_leaf, W=5.0)

    assert_non_negative(assert_all_finite(ad))
    assert_monotone(depths, ad, direction="non_decreasing")
    assert_continuous(depths, ad, abs_tol=2.0, rel_tol=0.1, neighbor_ratio=3.0)

    assert_non_negative(assert_all_finite(aw))
    assert_monotone(widths, aw, direction="non_increasing")
    assert_continuous(widths, aw, abs_tol=2.0, rel_tol=0.1, neighbor_ratio=3.0)

    assert_non_negative(assert_all_finite(af))
    assert_monotone(freqs, af, direction="non_increasing")
    assert_continuous(freqs, af, abs_tol=2.0, rel_tol=0.1, neighbor_ratio=3.0)

    assert np.isclose(
        itu833.single_tree_attenuation_empirical(10000.0 * u.MHz, 0.01 * u.km, in_leaf=in_leaf, W=500.0 * u.cm).value,
        itu833.single_tree_attenuation_empirical(10.0, 10.0, in_leaf=in_leaf, W=5.0).value,
        rtol=1e-12,
        atol=1e-12,
    )

    # Geometry helper illumination_width: branch crossovers across omega & distances
    omegas = np.linspace(0.1, 20.0, 150)
    ws = itu833.illumination_width(10.0, 5.0, 4.0, 10.0, 15.0, omegas)
    assert ws.unit == u.m
    assert_non_negative(assert_all_finite(ws))
    assert np.all(ws.value <= omegas + 1e-12)
    assert_monotone(omegas, ws, direction="non_decreasing")
    assert_continuous(omegas, ws, abs_tol=0.5, rel_tol=0.1)
    assert_boundary_jump_free(
        lambda om: itu833.illumination_width(10.0, 5.0, 4.0, 10.0, 15.0, om),
        float(ws.value[-1]),
        eps=1e-4,
        abs_tol=1e-3,
        rel_tol=1e-3,
        label="v2 illumination_width omega cap",
    )
    assert np.isclose(
        itu833.illumination_width(
            0.01 * u.km, 500.0 * u.cm, 4000.0 * u.mm, np.deg2rad(10.0) * u.rad, np.deg2rad(15.0) * u.rad, 0.006 * u.km
        ).value,
        itu833.illumination_width(10.0, 5.0, 4.0, 10.0, 15.0, 6.0).value,
        rtol=1e-12,
        atol=1e-12,
    )


@pytest.mark.parametrize("version", [3, 4])
@pytest.mark.parametrize("in_leaf", [True, False])
def test_single_tree_empirical_v3_v4_and_minimum_illumination_area(version: int, in_leaf: bool) -> None:
    """Verify P.833-3/4 dual-slope model across valid 5..57.6 GHz range and A_min."""
    itu833.change_version(version)
    depths = np.linspace(0.0, 100.0, 150)
    freqs = np.linspace(5.0, 57.6, 120)
    for amin in (0.1, 1.0, 10.0, 100.0):
        ad = itu833.single_tree_attenuation_empirical(20.0, depths, in_leaf=in_leaf, A_min=amin)
        assert_non_negative(assert_all_finite(ad))
        assert_monotone(depths, ad, direction="non_decreasing")
        assert_continuous(depths, ad, abs_tol=2.0, rel_tol=0.1, neighbor_ratio=3.0)
    af = itu833.single_tree_attenuation_empirical(freqs, 10.0, in_leaf=in_leaf, A_min=10.0)
    assert_non_negative(assert_all_finite(af))
    assert_continuous(freqs, af, abs_tol=2.0, rel_tol=0.1, neighbor_ratio=3.0)

    assert np.isclose(
        itu833.single_tree_attenuation_empirical(10000.0 * u.MHz, 0.01 * u.km, in_leaf=in_leaf, A_min=1e5 * u.cm**2).value,
        itu833.single_tree_attenuation_empirical(10.0, 10.0, in_leaf=in_leaf, A_min=10.0).value,
        rtol=1e-12,
        atol=1e-12,
    )

    # minimum_illumination_area sweeps and branch crossover
    hvs = np.linspace(0.1, 20.0, 120)
    areas = itu833.minimum_illumination_area(10.0, 5.0, 10.0, 15.0, 12.0, 18.0, hvs, 6.0)
    assert areas.unit == u.m**2
    assert_non_negative(assert_all_finite(areas))
    assert np.all(areas.value <= hvs * 6.0 + 1e-12)
    assert_monotone(hvs, areas, direction="non_decreasing")
    assert_continuous(hvs, areas, abs_tol=1.0, rel_tol=0.1)
    assert np.isclose(
        itu833.minimum_illumination_area(
            0.01 * u.km,
            500.0 * u.cm,
            np.deg2rad(10.0) * u.rad,
            np.deg2rad(15.0) * u.rad,
            np.deg2rad(12.0) * u.rad,
            np.deg2rad(18.0) * u.rad,
            800.0 * u.cm,
            6000.0 * u.mm,
        ).value,
        itu833.minimum_illumination_area(10.0, 5.0, 10.0, 15.0, 12.0, 18.0, 8.0, 6.0).value,
        rtol=1e-12,
        atol=1e-12,
    )


@pytest.mark.parametrize("version", [3, 4])
@pytest.mark.parametrize(
    ("f_ghz", "in_leaf", "a_min"),
    [
        pytest.param(1.0, False, 10.0, id="below_5ghz_R0_lt_Rinf_explosion"),
        pytest.param(5000.0, True, 1e4, id="high_f_negative_k_inf"),
    ],
)
@pytest.mark.xfail(
    reason=(
        "P.833-3/4 single_tree_attenuation_empirical has no upper/lower frequency domain guard: "
        "below ~3.1/4.5 GHz R0 < R_inf diverges to huge negative dB, and above ~3025 GHz (in_leaf=True) "
        "turnover k <= 0 overflows to +inf"
    ),
    strict=True,
)
def test_single_tree_empirical_v3_v4_domain_blowup_xfail(version: int, f_ghz: float, in_leaf: bool, a_min: float) -> None:
    itu833.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        res = itu833.single_tree_attenuation_empirical(f_ghz, 100.0, in_leaf=in_leaf, A_min=a_min)
    assert_non_negative(assert_all_finite(res))


# ---------------------------------------------------------------------------
# RET parameter lookup & scattered attenuation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [5, 6, 7, 8, 9, 10])
def test_ret_vegetation_parameters_version_gating_and_ranges(version: int) -> None:
    """Verify species availability by version, parameter bounds, aliases, and units."""
    itu833.change_version(version)
    for (species, in_leaf), freq_table in RET_TABLE_ENTRIES:
        f_test = next(iter(freq_table))
        if version == 5 and species not in V5_SPECIES:
            with pytest.raises(ValueError):
                itu833.ret_vegetation_parameters(species, f_test, in_leaf=in_leaf)
            continue
        p = itu833.ret_vegetation_parameters(species, f_test, in_leaf=in_leaf)
        assert p["species"] == species
        assert p["in_leaf"] is in_leaf
        assert p["frequency_GHz"] == f_test
        assert 0.0 <= p["alpha"] <= 1.0
        assert p["beta"] > 0.0
        assert 0.0 <= p["albedo"] < 1.0
        assert p["sigma_tau"] > 0.0

    # Unit equivalence: MHz vs GHz
    assert itu833.ret_vegetation_parameters("london_plane", 11000.0 * u.MHz) == itu833.ret_vegetation_parameters(
        "london_plane", 11.0
    )
    if version >= 6:
        assert itu833.ret_vegetation_parameters("Cherry, Japanese", 3.5)["species"] == "japanese_cherry"
        assert itu833.ret_vegetation_parameters("Plane tree, American", 3.5)["species"] == "american_plane"
        assert itu833.ret_vegetation_parameters("Dawn-redwood", 3.5)["species"] == "dawn_redwood"


@pytest.mark.parametrize("f_ghz", [-5.0, 0.0, float("nan"), float("inf")])
@pytest.mark.xfail(
    reason=(
        "ret_vegetation_parameters does not validate f > 0 or finite f; "
        "non-positive, NaN, and Inf silently return the lowest tabulated frequency row"
    ),
    strict=True,
)
def test_ret_vegetation_parameters_invalid_frequency_xfail(f_ghz: float) -> None:
    itu833.change_version(10)
    with pytest.raises(ValueError):
        itu833.ret_vegetation_parameters("ginkgo", f_ghz)


def test_ret_scattered_attenuation_all_tables_and_fuzz() -> None:
    """Sweep all Table 5-8 entries for bw <= 90 deg plus randomized valid fuzz."""
    itu833.change_version(10)
    depths = np.unique(np.concatenate([np.linspace(0.0, 10.0, 40), np.linspace(10.0, 100.0, 40)]))
    for (species, in_leaf), freq_table in RET_TABLE_ENTRIES:
        for freq, (alpha, beta, albedo, sigma_tau) in freq_table.items():
            for bw in (1.0, 10.0, 30.0, 60.0, 90.0):
                label = f"{species}/leaf={in_leaf}/f={freq}/bw={bw}"
                att = itu833.ret_scattered_attenuation(depths, alpha, beta, albedo, sigma_tau, bw)
                assert att.unit == u.dB
                assert_non_negative(assert_all_finite(att, label=label), atol=1e-9, label=label)
                assert np.isclose(att.value[0], 0.0, atol=1e-9)
                assert_monotone(depths, att, direction="non_decreasing", atol=1e-5, label=label)
                assert_continuous(depths, att, abs_tol=3.0, rel_tol=0.25, neighbor_ratio=3.0, label=label)

    # Scalar vs array & unit equivalence
    arr = itu833.ret_scattered_attenuation(np.array([1.0, 5.0, 10.0]), 0.7, 50.0, 0.9, 0.5, 10.0)
    sc = itu833.ret_scattered_attenuation(10.0, 0.7, 50.0, 0.9, 0.5, 10.0)
    assert_scalar_matches_array(sc, arr, index=2)
    u_val = itu833.ret_scattered_attenuation(
        0.01 * u.km, 0.7, np.deg2rad(50.0) * u.rad, 0.9, 0.5, np.deg2rad(10.0) * u.rad
    ).value
    assert np.isclose(u_val, sc.value, rtol=1e-12, atol=1e-12)

    # Extreme valid solver stability (W -> 1, alpha=0/1, sigma_tau=0, beta=0, tiny bw)
    assert_non_negative(
        assert_all_finite(itu833.ret_scattered_attenuation(10.0, 0.0, 30.0, 1.0 - 1e-12, 0.5, 10.0, N=21)), atol=1e-9
    )
    assert_non_negative(assert_all_finite(itu833.ret_scattered_attenuation(10.0, 1.0, 30.0, 0.99, 0.5, 10.0)))
    assert np.isclose(itu833.ret_scattered_attenuation(10.0, 0.7, 30.0, 0.9, 0.0, 10.0).value, 0.0, atol=1e-12)
    assert_non_negative(assert_all_finite(itu833.ret_scattered_attenuation(10.0, 0.7, 0.0, 0.9, 0.5, 10.0)))
    assert_non_negative(assert_all_finite(itu833.ret_scattered_attenuation(10.0, 0.7, 30.0, 0.9, 0.5, 1e-6)))

    # Randomized fuzz over valid parameter space
    rng = make_rng()
    ds = np.array([0.0, 0.1, 1.0, 10.0, 50.0])
    for _ in range(40):
        alpha = float(rng.uniform(0.0, 1.0))
        beta = float(rng.uniform(0.1, 180.0))
        albedo = float(rng.uniform(0.0, 0.9999))
        sigma = float(10.0 ** rng.uniform(-3.0, 1.5))
        bw = float(rng.uniform(0.1, 60.0))
        n_quad = int(rng.choice([3, 5, 11, 21]))
        m_ord = int(rng.choice([1, 5, 10, 20]))
        vals = itu833.ret_scattered_attenuation(ds, alpha, beta, albedo, sigma, bw, N=n_quad, M=m_ord)
        assert_non_negative(assert_all_finite(vals), atol=1e-6)
        assert_monotone(ds, vals, direction="non_decreasing", atol=1e-4)


@pytest.mark.parametrize("sigma_q", [0.5 / u.m, 500.0 / u.km, 0.005 / u.cm])
@pytest.mark.xfail(
    reason="ret_scattered_attenuation calls float(sigma_tau) without prepare_quantity, crashing on Quantity inputs",
    strict=True,
)
def test_ret_scattered_attenuation_sigma_tau_quantity_xfail(sigma_q: u.Quantity) -> None:
    itu833.change_version(10)
    res = itu833.ret_scattered_attenuation(10.0, 0.7, 50.0, 0.9, sigma_q, 10.0)
    assert_all_finite(res)


@pytest.mark.xfail(
    reason=(
        "RET Eq. (12) small-angle approximation breaks down at wide beamwidths on valid Table 5-8 parameters "
        "(e.g. dawn_redwood 12.5 GHz, bw_3db=120 deg, d=5 m -> -0.617 dB) with no clamping or bw_3db guard"
    ),
    strict=True,
)
def test_ret_scattered_attenuation_wide_beamwidth_negative_xfail() -> None:
    itu833.change_version(10)
    p = itu833.ret_vegetation_parameters("dawn_redwood", 12.5, in_leaf=True)
    res = itu833.ret_scattered_attenuation(5.0, p["alpha"], p["beta"], p["albedo"], p["sigma_tau"], 120.0)
    assert_non_negative(res)


@pytest.mark.parametrize(
    "kwargs",
    [
        pytest.param({"beta": -30.0}, id="negative_beta"),
        pytest.param({"bw_3db": 300.0}, id="bw_ge_180"),
        pytest.param({"M": True}, id="bool_M"),
        pytest.param({"N": 11.0}, id="float_N"),
    ],
)
@pytest.mark.xfail(
    reason="ret_scattered_attenuation lacks validation for beta < 0, bw_3db >= 180, bool M, and float N",
    strict=True,
)
def test_ret_scattered_attenuation_invalid_args_xfail(kwargs: dict[str, object]) -> None:
    itu833.change_version(10)
    params: dict[str, object] = {"d": 10.0, "alpha": 0.7, "beta": 30.0, "albedo": 0.9, "sigma_tau": 0.5, "bw_3db": 10.0}
    params.update(kwargs)
    with pytest.raises((ValueError, TypeError)):
        itu833.ret_scattered_attenuation(**params)  # type: ignore[arg-type]


# ---------------------------------------------------------------------------
# combine_single_tree_losses
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [5, 8, 10])
def test_combine_single_tree_losses_invariants(version: int) -> None:
    """Verify power-sum identity, dominance bound, inf-path ignoring, and fuzz."""
    itu833.change_version(version)
    l_eq = itu833.combine_single_tree_losses(10.0, 10.0, 10.0, 10.0, 10.0)
    assert l_eq.unit == u.dB
    assert np.isclose(l_eq.value, 10.0 - 10.0 * np.log10(5.0), rtol=1e-12, atol=1e-12)
    assert_all_finite(itu833.combine_single_tree_losses(np.inf, 20.0, 20.0, 20.0, 15.0))

    rng = make_rng()
    vals = rng.uniform(0.0, 200.0, size=(5, 150))
    combined = itu833.combine_single_tree_losses(*vals)
    assert_all_finite(combined)
    assert np.all(combined.value <= np.min(vals, axis=0) + 1e-12)
    assert np.all(combined.value >= np.min(vals, axis=0) - 10.0 * np.log10(5.0) - 1e-12)
    assert_scalar_matches_array(itu833.combine_single_tree_losses(*vals[:, 10]), combined, index=10)


@pytest.mark.parametrize("loss", [3240.0, -3100.0])
@pytest.mark.xfail(
    reason="combine_single_tree_losses computes 10**(-L/10) directly instead of log-sum-exp, under/overflowing to +-inf",
    strict=True,
)
def test_combine_single_tree_losses_extreme_logsumexp_xfail(loss: float) -> None:
    itu833.change_version(10)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        res = itu833.combine_single_tree_losses(loss, loss, loss, loss, loss)
    expected = loss - 10.0 * np.log10(5.0)
    assert np.isclose(res.value, expected, rtol=1e-9, atol=1e-9)


# ---------------------------------------------------------------------------
# 60.5 GHz seasonal CDFs (v10)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("tree_type", "season"), [k for k, _ in TABLE11_ENTRIES])
def test_seasonal_60ghz_attenuation_cdf_invariants(tree_type: str, season: str) -> None:
    """Verify Weibull CDF bounds, continuity across x=0, monotonicity, and anchor points."""
    itu833.change_version(10)
    _, a, _ = dict(TABLE11_ENTRIES)[(tree_type, season)]
    xs = np.linspace(-10.0, 100.0, 300)
    cdf = itu833.seasonal_60ghz_attenuation_cdf(xs, tree_type, season=season)
    assert_in_range(cdf, 0.0, 1.0, atol=1e-15)
    assert_monotone(xs, cdf, direction="non_decreasing", atol=1e-15)
    assert_continuous(xs, cdf, abs_tol=0.1, rel_tol=0.2)
    assert_boundary_jump_free(
        lambda x: itu833.seasonal_60ghz_attenuation_cdf(x, tree_type, season=season),
        0.0,
        eps=1e-4,
        abs_tol=1e-6,
        rel_tol=0.0,
        label=f"{tree_type}/{season} x=0",
    )
    assert itu833.seasonal_60ghz_attenuation_cdf(0.0, tree_type, season=season) == 0.0
    assert np.isclose(itu833.seasonal_60ghz_attenuation_cdf(a, tree_type, season=season), 1.0 - np.exp(-1.0), rtol=1e-12)
    assert itu833.seasonal_60ghz_attenuation_cdf(np.inf, tree_type, season=season) == 1.0
    assert itu833.seasonal_60ghz_attenuation_cdf(-np.inf, tree_type, season=season) == 0.0
    assert_scalar_matches_array(
        itu833.seasonal_60ghz_attenuation_cdf(float(xs[150]), tree_type, season=season), cdf, index=150
    )


@pytest.mark.xfail(
    reason="seasonal_60ghz_attenuation_cdf overflows in (x/a)**b for large finite x (e.g. english_oak summer, b=14.91)",
    strict=True,
)
def test_seasonal_60ghz_attenuation_cdf_overflow_warning_xfail() -> None:
    itu833.change_version(10)
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        val = itu833.seasonal_60ghz_attenuation_cdf(1e25, "english_oak", "summer")
    assert val == 1.0
    assert not any(issubclass(w.category, RuntimeWarning) for w in ws)


@pytest.mark.parametrize(("tree_type", "season"), [k for k, _ in TABLE12_ENTRIES])
def test_seasonal_60ghz_aoa_cdf_invariants(tree_type: str, season: str) -> None:
    """Verify Normal AoA CDF bounds, continuity, monotonicity, units, and anchor points."""
    itu833.change_version(10)
    _, mu, sigma = dict(TABLE12_ENTRIES)[(tree_type, season)]
    xs = np.linspace(-30.0, 30.0, 300)
    cdf = itu833.seasonal_60ghz_angle_of_arrival_cdf(xs, tree_type, season=season)
    assert_in_range(cdf, 0.0, 1.0, atol=1e-15)
    assert_monotone(xs, cdf, direction="non_decreasing", atol=1e-15)
    assert_continuous(xs, cdf, abs_tol=0.1, rel_tol=0.2)
    assert np.isclose(itu833.seasonal_60ghz_angle_of_arrival_cdf(mu, tree_type, season=season), 0.5, atol=1e-12)
    assert np.isclose(
        itu833.seasonal_60ghz_angle_of_arrival_cdf(mu + sigma, tree_type, season=season),
        0.5 * (1.0 + erf(1.0 / np.sqrt(2.0))),
        rtol=1e-12,
    )
    assert itu833.seasonal_60ghz_angle_of_arrival_cdf(np.inf, tree_type, season=season) == 1.0
    assert itu833.seasonal_60ghz_angle_of_arrival_cdf(-np.inf, tree_type, season=season) == 0.0
    assert np.isclose(
        itu833.seasonal_60ghz_angle_of_arrival_cdf(np.deg2rad(mu) * u.rad, tree_type, season=season), 0.5, atol=1e-12
    )
    assert_scalar_matches_array(
        itu833.seasonal_60ghz_angle_of_arrival_cdf(float(xs[150]), tree_type, season=season), cdf, index=150
    )


@pytest.mark.parametrize(
    "fn_name",
    ["seasonal_60ghz_attenuation_cdf", "seasonal_60ghz_angle_of_arrival_cdf"],
)
@pytest.mark.xfail(
    reason="prepare_output_array calls .tolist() on a squeezed 0-D ndarray, returning float instead of list for size-1 lists",
    strict=True,
)
def test_seasonal_60ghz_size_one_list_type_xfail(fn_name: str) -> None:
    itu833.change_version(10)
    res = getattr(itu833, fn_name)([20.0], "birch", "summer")
    assert isinstance(res, list)


# ---------------------------------------------------------------------------
# wind_fade_std & vegetation_delay_spread
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", [5, 7, 10])
def test_wind_fade_std_invariants(version: int) -> None:
    """Verify wind fade std linearity, monotonicity, scalar/array match, and units."""
    itu833.change_version(version)
    vs = np.linspace(0.0, 100.0, 200)
    sigma = itu833.wind_fade_std(vs)
    assert sigma.unit == u.dB
    assert_non_negative(assert_all_finite(sigma))
    assert_monotone(vs, sigma, direction="non_decreasing")
    assert_continuous(vs, sigma, abs_tol=0.5, rel_tol=0.05)
    assert_scalar_matches_array(itu833.wind_fade_std(float(vs[80])), sigma, index=80)
    assert np.isclose(itu833.wind_fade_std(36.0 * u.km / u.hr).value, 2.5, rtol=1e-12, atol=1e-12)
    assert np.isclose(itu833.wind_fade_std(10.0 * u.m / u.s).value, 2.5, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("version", [6, 7, 8, 9, 10])
def test_vegetation_delay_spread_all_species(version: int) -> None:
    """Verify Table 14 delay-spread entries and aliases across versions 6..10."""
    itu833.change_version(version)
    for species in TABLE14_SPECIES:
        depth, ds = itu833.vegetation_delay_spread(species)
        assert depth.unit == u.m and float(to_float_array(depth)) > 0
        assert ds.unit == u.ns and float(to_float_array(ds)) > 0
    assert itu833.vegetation_delay_spread("Cherry, Japanese") == itu833.vegetation_delay_spread("japanese_cherry")
    assert itu833.vegetation_delay_spread("Plane tree, American") == itu833.vegetation_delay_spread("american_plane")
    assert itu833.vegetation_delay_spread("Dawn-redwood") == itu833.vegetation_delay_spread("dawn_redwood")


# ---------------------------------------------------------------------------
# NaN validation bypasses across public API
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("label", "call"),
    [
        ("maximum_woodland_attenuation", lambda: itu833.maximum_woodland_attenuation(np.nan)),
        ("woodland_attenuation_d", lambda: itu833.woodland_attenuation(np.nan, 0.2, 20.0)),
        ("woodland_attenuation_Am", lambda: itu833.woodland_attenuation(10.0, 0.2, np.nan)),
        ("site_specific_f", lambda: itu833.slant_woodland_attenuation_site_specific(np.nan, 10.0, 25.0)),
        ("site_specific_d", lambda: itu833.slant_woodland_attenuation_site_specific(2.0, np.nan, 25.0)),
        (
            "site_specific_month",
            lambda: itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="japan_cedar", month=np.nan),
        ),
        ("site_general_f", lambda: itu833.slant_woodland_attenuation_site_general(np.nan, 30.0, 50.0)),
        ("site_general_p", lambda: itu833.slant_woodland_attenuation_site_general(2.0, 30.0, np.nan)),
        ("ret_scattered_d", lambda: itu833.ret_scattered_attenuation(np.nan, 0.7, 50.0, 0.9, 0.5, 10.0)),
        ("ret_scattered_sigma", lambda: itu833.ret_scattered_attenuation(10.0, 0.7, 50.0, 0.9, np.nan, 10.0)),
        ("ret_scattered_bw", lambda: itu833.ret_scattered_attenuation(10.0, 0.7, 50.0, 0.9, 0.5, np.nan)),
        ("wind_fade_std", lambda: itu833.wind_fade_std(np.nan)),
    ],
)
@pytest.mark.xfail(
    reason="NaN bypasses strict-positivity / range ValueError checks (e.g. `nan <= 0` is False)",
    strict=True,
)
def test_nan_bypasses_validation_xfail(label: str, call: object) -> None:
    itu833.change_version(10)
    with pytest.raises(ValueError):
        call()  # type: ignore[operator]
