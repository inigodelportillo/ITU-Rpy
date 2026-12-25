"""Deterministic fuzz and invariant test suite for top-level ``itur`` API.

Covers:
- ``itur.atmospheric_attenuation_slant_path`` across both P.618-14 (default)
  and P.618-13 (legacy) code paths, ``mode="approx"`` / ``"exact"``,
  ``rain_rate_mode="approx"`` / ``"exact"``, ``return_contributions=True/False``,
  all 16 ``include_*`` toggle combinations, and custom ``T`` / ``H`` / ``P`` /
  ``rho`` / ``V_t`` / ``R001`` / ``hs`` / ``Ls`` / ``tau`` / ``eta`` / ``hL`` /
  ``D`` overrides.
- ``itur._total_to_dry_pressure`` across normal, unit-converted, high-``rho``,
  low-``P``, and array inputs.
- All 13 top-level re-exported propagation/climatology functions and metadata
  symbols in ``itur.__all__``.

Confirmed real bugs are marked with ``@pytest.mark.xfail(strict=True)``.
Inherent ITU-R Recommendation characteristics (e.g., P.618-14 Eqs. (65)-(66)
step drop at ``p=5%``, P.618 Eq. (1)/(2) step at ``el=5 deg``, and the
52-55 GHz oxygen absorption ramp) are tested explicitly and documented in
``findings_itur.md``.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

import itur
from itur.models import (
    itu453,
    itu618,
    itu676,
    itu678,
    itu835,
    itu836,
    itu837,
    itu838,
    itu839,
    itu840,
    itu1510,
    itu1511,
)
from test.fuzz.fuzz_utils import (
    assert_all_finite,
    assert_boundary_jump_free,
    assert_continuous,
    assert_non_negative,
    make_rng,
    to_float_array,
)


def _ensure_version(mod, target: int) -> None:
    """Switch model version only if needed to avoid reloading large data tables."""
    if mod.get_version() != target:
        mod.change_version(target)


@pytest.fixture(autouse=True)
def _restore_defaults():
    """Ensure dependency versions are pinned cleanly and restored after tests."""
    _ensure_version(itu453, 14)
    _ensure_version(itu676, 13)
    _ensure_version(itu678, 3)
    _ensure_version(itu835, 7)
    _ensure_version(itu836, 6)
    _ensure_version(itu837, 8)
    _ensure_version(itu838, 3)
    _ensure_version(itu839, 4)
    _ensure_version(itu840, 9)
    _ensure_version(itu1510, 1)
    _ensure_version(itu1511, 3)
    yield
    _ensure_version(itu618, 14)


def _check_total_consistency(Ag: u.Quantity, Ac: u.Quantity, Ar: u.Quantity, As: u.Quantity, A: u.Quantity) -> None:
    """Assert units are dB, shapes match, all finite/non-negative, and P.618 Eq. (65) holds."""
    for label, comp in (("Ag", Ag), ("Ac", Ac), ("Ar", Ar), ("As", As), ("A", A)):
        assert comp.unit == u.dB, f"{label} unit={comp.unit!r}, expected dB"
        assert_all_finite(comp, label=label)
        assert_non_negative(comp, label=label)
    shapes = {np.shape(x.value) for x in (Ag, Ac, Ar, As, A)}
    assert len(shapes) == 1, f"Component shape mismatch: {[np.shape(x.value) for x in (Ag, Ac, Ar, As, A)]}"
    expected = Ag.value + np.sqrt((Ar.value + Ac.value) ** 2 + As.value**2)
    np.testing.assert_allclose(A.value, expected, rtol=1e-12, atol=1e-12)


# ---------------------------------------------------------------------------
# 1. Top-level re-exports & __all__ integrity
# ---------------------------------------------------------------------------

EXPECTED_REEXPORTS = [
    ("rain_attenuation", itu618.rain_attenuation),
    ("scintillation_attenuation", itu618.scintillation_attenuation),
    ("gaseous_attenuation_inclined_path", itu676.gaseous_attenuation_inclined_path),
    ("gaseous_attenuation_slant_path", itu676.gaseous_attenuation_slant_path),
    ("gaseous_attenuation_terrestrial_path", itu676.gaseous_attenuation_terrestrial_path),
    ("inter_annual_variability", itu678.inter_annual_variability),
    ("risk_of_exceedance", itu678.risk_of_exceedance),
    ("standard_pressure", itu835.standard_pressure),
    ("surface_water_vapour_density", itu836.surface_water_vapour_density),
    ("total_water_vapour_content", itu836.total_water_vapour_content),
    ("cloud_attenuation", itu840.cloud_attenuation),
    ("surface_mean_temperature", itu1510.surface_mean_temperature),
    ("topographic_altitude", itu1511.topographic_altitude),
]


def test_reexports_identity_and_all():
    for name, source_fn in EXPECTED_REEXPORTS:
        assert name in itur.__all__, f"{name} missing from itur.__all__"
        assert getattr(itur, name) is source_fn, f"itur.{name} is not identical to source"
    for sym in ("atmospheric_attenuation_slant_path", "__version__", "models", "plotting", "utils"):
        assert sym in itur.__all__
        assert hasattr(itur, sym)


def test_reexports_integration_smoke():
    _ensure_version(itu618, 14)
    vals = {
        "rain": itur.rain_attenuation(40.0, -3.0, 20.0, 30.0, p=1.0),
        "scin": itur.scintillation_attenuation(40.0, -3.0, 20.0, 30.0, 1.0, 1.0),
        "cloud": itur.cloud_attenuation(40.0, -3.0, 30.0, 20.0, 1.0),
        "gas_slant": itur.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1003.25, 288.15),
        "gas_inclined": itur.gaseous_attenuation_inclined_path(20.0, 30.0, 7.5, 1003.25, 288.15, 0.0, 2.0),
        "gas_terr": itur.gaseous_attenuation_terrestrial_path(1.0, 20.0, 30.0, 7.5, 1003.25, 288.15),
        "iav": itur.inter_annual_variability(0.01, 40.0, -3.0),
        "risk": itur.risk_of_exceedance(0.01, 0.05, 40.0, -3.0),
        "std_p": itur.standard_pressure(0.0),
        "t_mean": itur.surface_mean_temperature(40.0, -3.0),
        "rho": itur.surface_water_vapour_density(40.0, -3.0, 1.0),
        "v_t": itur.total_water_vapour_content(40.0, -3.0, 1.0),
        "hs": itur.topographic_altitude(40.0, -3.0),
    }
    for name, val in vals.items():
        assert isinstance(val, u.Quantity), f"{name} did not return a Quantity"
        assert_all_finite(val, label=name)
        assert_non_negative(val, label=name)


# ---------------------------------------------------------------------------
# 2. _total_to_dry_pressure unit & domain fuzzing
# ---------------------------------------------------------------------------


def test_total_to_dry_pressure_units_and_formula():
    p_ref = itur._total_to_dry_pressure(1013.25, 7.5, 288.15)
    assert p_ref.unit == u.hPa
    expected = 1013.25 - 7.5 * 288.15 / 216.7
    assert np.isclose(p_ref.value, expected, rtol=1e-12, atol=1e-12)

    p_qty = itur._total_to_dry_pressure(101325.0 * u.Pa, 7.5 * u.g / u.m**3, 15.0 * u.deg_C)
    p_k = itur._total_to_dry_pressure(1.01325 * u.bar, 7.5 * u.g / u.m**3, 288.15 * u.K)
    assert np.isclose(p_qty.value, p_ref.value, rtol=1e-12)
    assert np.isclose(p_k.value, p_ref.value, rtol=1e-12)

    # Bare numeric T is treated as Kelvin (NOT deg_C)
    p_bare_15 = itur._total_to_dry_pressure(1013.25, 7.5, 15.0)
    assert np.isclose(p_bare_15.value, 1013.25 - 7.5 * 15.0 / 216.7, rtol=1e-12)
    assert abs(p_bare_15.value - p_ref.value) > 9.0

    # Zero vapour density returns total pressure unchanged
    p_zero_rho = itur._total_to_dry_pressure(850.0, 0.0, 270.0)
    assert np.isclose(p_zero_rho.value, 850.0, rtol=1e-12)

    # Array input matches element-wise scalar computation
    Ps = np.array([1013.25, 800.0, 500.0])
    rhos = np.array([7.5, 3.0, 1.0])
    Ts = np.array([288.15, 273.15, 250.0])
    p_arr = itur._total_to_dry_pressure(Ps, rhos, Ts)
    np.testing.assert_allclose(p_arr.value, Ps - rhos * Ts / 216.7, rtol=1e-12)


@pytest.mark.parametrize(
    "P,rho,T",
    [
        (10.0, 50.0, 310.0),
        (0.0, 10.0, 288.15),
        (500.0, 400.0, 300.0),
        (40.0, 30.0, 298.15),
    ],
)
@pytest.mark.xfail(
    reason=(
        "Bug in itur._total_to_dry_pressure (itur/__init__.py:92): "
        "does not clamp or validate P_dry = P_total - rho*T/216.7 >= 0, "
        "returning negative dry air pressure at low P or high rho/T."
    ),
    strict=True,
)
def test_total_to_dry_pressure_non_negative(P, rho, T):
    p_dry = itur._total_to_dry_pressure(P, rho, T)
    assert_non_negative(p_dry, label=f"P={P}, rho={rho}, T={T}")


@pytest.mark.xfail(
    reason=(
        "Bug in itur.atmospheric_attenuation_slant_path (itur/__init__.py:92 -> itu676.py:55): "
        "when P=0.0 and mode='approx', dry pressure <= 0 causes d=0 -> 0*inf=NaN in N_d_pp, "
        "yielding Ag=NaN and A=NaN (mode='exact' remains finite)."
    ),
    strict=True,
)
def test_zero_pressure_approx_not_nan():
    _ensure_version(itu618, 14)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        Ag, _Ac, _Ar, _As, A = itur.atmospheric_attenuation_slant_path(
            40.0, -3.0, 20.0, 30.0, 1.0, 1.0, P=0.0, rho=10.0, T=15.0, mode="approx", return_contributions=True
        )
    assert_all_finite(Ag, label="Ag at P=0")
    assert_all_finite(A, label="A at P=0")


def test_negative_dry_pressure_exact_mode_finite():
    _ensure_version(itu618, 14)
    # In exact mode, P_dry <= 0 still produces finite non-negative attenuation.
    for P, rho, T in ((10.0, 50.0, 30.0), (0.0, 10.0, 15.0), (0.0, 0.0, 15.0)):
        Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(
            40.0, -3.0, 20.0, 30.0, 1.0, 1.0, P=P, rho=rho, T=T, mode="exact", return_contributions=True
        )
        _check_total_consistency(Ag, Ac, Ar, As, A)


# ---------------------------------------------------------------------------
# 3. P.618-14 (default) fuzzing
# ---------------------------------------------------------------------------


def test_v14_random_grid_invariants():
    _ensure_version(itu618, 14)
    rng = make_rng(20261225)
    n = 60
    lats = rng.uniform(-89.9, 89.9, n)
    lons = rng.uniform(-180.0, 180.0, n)
    fs = rng.uniform(1.0, 55.0, n)
    els = rng.uniform(5.0, 90.0, n)
    ps = 10.0 ** rng.uniform(-3.0, np.log10(50.0), n)
    Ds = rng.uniform(0.1, 30.0, n)

    for i in range(n):
        Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(
            lats[i], lons[i], fs[i], els[i], ps[i], Ds[i], return_contributions=True
        )
        _check_total_consistency(Ag, Ac, Ar, As, A)
        if ps[i] > 5.0:
            assert Ar.value == 0.0
        a_only = itur.atmospheric_attenuation_slant_path(
            lats[i], lons[i], fs[i], els[i], ps[i], Ds[i], return_contributions=False
        )
        assert a_only.unit == u.dB
        assert np.isclose(a_only.value, A.value, rtol=1e-12, atol=1e-12)


def test_v14_all_16_include_toggles():
    _ensure_version(itu618, 14)
    for mask in range(16):
        ir = bool(mask & 1)
        ig = bool(mask & 2)
        is_ = bool(mask & 4)
        ic = bool(mask & 8)
        Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(
            40.0,
            -3.0,
            20.0,
            30.0,
            1.0,
            1.0,
            include_rain=ir,
            include_gas=ig,
            include_scintillation=is_,
            include_clouds=ic,
            return_contributions=True,
        )
        _check_total_consistency(Ag, Ac, Ar, As, A)
        assert (Ar.value == 0.0) if not ir else (Ar.value > 0.0)
        assert (Ag.value == 0.0) if not ig else (Ag.value > 0.0)
        assert (As.value == 0.0) if not is_ else (As.value > 0.0)
        assert (Ac.value == 0.0) if not ic else (Ac.value > 0.0)


def test_v14_modes_and_overrides_and_quantity_equivalence():
    _ensure_version(itu618, 14)
    # mode="approx" vs "exact", rain_rate_mode="approx" vs "exact"
    for mode in ("approx", "exact"):
        for rrm in ("approx", "exact"):
            Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(
                40.0, -3.0, 20.0, 30.0, 1.0, 1.0, mode=mode, rain_rate_mode=rrm, return_contributions=True
            )
            _check_total_consistency(Ag, Ac, Ar, As, A)

    # Full bare numeric overrides must match equivalent Astropy Quantity overrides
    res_bare = itur.atmospheric_attenuation_slant_path(
        40.0,
        -3.0,
        20.0,
        30.0,
        1.0,
        1.0,
        hs=0.5,
        rho=7.5,
        R001=25.0,
        eta=0.6,
        T=20.0,
        H=60.0,
        P=1013.25,
        hL=1200.0,
        Ls=5.0,
        tau=0.0,
        V_t=15.0,
        return_contributions=True,
    )
    res_qty = itur.atmospheric_attenuation_slant_path(
        40.0 * u.deg,
        -3.0 * u.deg,
        20000.0 * u.MHz,
        30.0 * u.deg,
        1.0,
        100.0 * u.cm,
        hs=500.0 * u.m,
        rho=7.5 * u.g / u.m**3,
        R001=25.0 * u.mm / u.h,
        eta=0.6,
        T=293.15 * u.K,
        H=60.0 * u.percent,
        P=101325.0 * u.Pa,
        hL=1.2 * u.km,
        Ls=5000.0 * u.m,
        tau=0.0 * u.deg,
        V_t=15.0 * u.kg / u.m**2,
        return_contributions=True,
    )
    for b, q in zip(res_bare, res_qty, strict=True):
        assert np.isclose(b.value, q.value, rtol=1e-12, atol=1e-12)


def test_v14_temperature_and_pressure_unit_equivalence():
    _ensure_version(itu618, 14)
    # T in bare numeric (deg_C), Quantity deg_C, Quantity K, and Quantity deg_F
    t_variants = [15.0, 15.0 * u.deg_C, 288.15 * u.K, 59.0 * u.imperial.deg_F]
    t_results = [
        itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, 1.0, 1.0, T=t, H=50.0, return_contributions=True)
        for t in t_variants
    ]
    for res in t_results[1:]:
        for ref_c, c in zip(t_results[0], res, strict=True):
            assert np.isclose(ref_c.value, c.value, rtol=1e-10, atol=1e-10)

    # P in bare numeric (hPa), Quantity hPa, Quantity Pa, Quantity bar (with H set so P_scin is used)
    p_variants = [1013.25, 1013.25 * u.hPa, 101325.0 * u.Pa, 1.01325 * u.bar]
    p_results = [
        itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, 1.0, 1.0, P=p, H=50.0, return_contributions=True)
        for p in p_variants
    ]
    for res in p_results[1:]:
        for ref_c, c in zip(p_results[0], res, strict=True):
            assert np.isclose(ref_c.value, c.value, rtol=1e-10, atol=1e-10)

    # Setting include_gas=False with H!=None must still use the same T_scin / P_scin
    r_gas_on = itur.atmospheric_attenuation_slant_path(
        40.0, -3.0, 20.0, 30.0, 0.01, 1.0, H=50.0, include_gas=True, return_contributions=True
    )
    r_gas_off = itur.atmospheric_attenuation_slant_path(
        40.0, -3.0, 20.0, 30.0, 0.01, 1.0, H=50.0, include_gas=False, return_contributions=True
    )
    assert np.isclose(r_gas_on[3].value, r_gas_off[3].value, rtol=1e-12)


def test_v14_discontinuities_and_frequency_sweep():
    _ensure_version(itu618, 14)

    # P.618-14 Eq. (65)/(66): spec-mandated step drop to Ar=0 for p > 5%
    ps = np.array([4.9999, 5.0, 5.0001])
    Ag, Ac, Ar, _As, A = itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, ps, 1.0, return_contributions=True)
    assert Ar.value[0] > 0.2
    assert Ar.value[1] > 0.2
    assert Ar.value[2] == 0.0
    assert A.value[1] - A.value[2] > 0.2  # ~0.227 dB step drop per spec

    # P.618-14 Eqs. (67)/(68): Ag and Ac are capped at p=5% for p < 5%
    assert np.isclose(Ag.value[0], Ag.value[1], rtol=0, atol=1e-12)
    assert np.isclose(Ac.value[0], Ac.value[1], rtol=0, atol=1e-12)

    # Continuous across p=1% in P.618-14
    assert_boundary_jump_free(
        lambda pv: itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, pv, 1.0),
        1.0,
        eps=1e-4,
        abs_tol=1e-2,
        rel_tol=0.02,
        label="v14 p=1%",
    )

    # P.618 Eq. (1)/(2): known slant-path step at el=5 deg (~0.04 dB)
    el_vals = np.array([4.999, 5.0, 5.001])
    _, _, Ar_el, _, _ = itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, el_vals, 1.0, 1.0, return_contributions=True)
    assert 0.01 < (Ar_el.value[1] - Ar_el.value[0]) < 0.1

    # Continuous across |lat|=36 deg at el=10 deg
    for lat0 in (-36.0, 36.0):
        assert_boundary_jump_free(
            lambda lv: itur.atmospheric_attenuation_slant_path(lv, -3.0, 20.0, 10.0, 1.0, 1.0),
            lat0,
            eps=1e-3,
            abs_tol=1e-2,
            rel_tol=0.02,
            label=f"v14 lat={lat0}",
        )

    # Frequency sweep 1..55 GHz (both approx and exact): smooth below 50 GHz, finite & consistent up to 55 GHz
    fs = np.linspace(1.0, 55.0, 55)
    for mode in ("approx", "exact"):
        Ag_f, Ac_f, Ar_f, As_f, A_f = itur.atmospheric_attenuation_slant_path(
            40.0, -3.0, fs, 30.0, 1.0, 1.0, mode=mode, return_contributions=True
        )
        _check_total_consistency(Ag_f, Ac_f, Ar_f, As_f, A_f)
        # Below 50 GHz (before the steep 60 GHz O2 band ramp) steps are < 3 dB/GHz
        assert_continuous(fs[:50], A_f.value[:50], abs_tol=3.0, label=f"v14 f 1-50 GHz ({mode})")
        # Strong O2 absorption ramp at 54 -> 55 GHz
        assert A_f.value[-1] - A_f.value[-2] > 20.0


def test_v14_wrap_around_and_poles():
    _ensure_version(itu618, 14)
    pairs = [(-180.0, 180.0), (0.0, 360.0), (-10.0, 350.0)]
    for lon_a, lon_b in pairs:
        res_a = itur.atmospheric_attenuation_slant_path(40.0, lon_a, 20.0, 30.0, 1.0, 1.0, return_contributions=True)
        res_b = itur.atmospheric_attenuation_slant_path(40.0, lon_b, 20.0, 30.0, 1.0, 1.0, return_contributions=True)
        for ca, cb in zip(res_a, res_b, strict=True):
            assert np.isclose(ca.value, cb.value, rtol=1e-12, atol=1e-12)

    for lat_pole in (-90.0, -89.99, 89.99, 90.0):
        res = itur.atmospheric_attenuation_slant_path(lat_pole, 0.0, 20.0, 30.0, 1.0, 1.0, return_contributions=True)
        _check_total_consistency(*res)


def test_v14_warnings_and_validation():
    _ensure_version(itu618, 14)
    for bad_p in (0.0005, 55.0):
        with pytest.warns(RuntimeWarning, match=r"0\.001% and 50 %"):
            val = itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, bad_p, 1.0)
        assert_all_finite(val, label=f"p={bad_p}")

    for bad_f in (0.0, -1.0):
        with pytest.raises(ValueError, match="strictly positive"):
            itur.atmospheric_attenuation_slant_path(40.0, -3.0, bad_f, 30.0, 1.0, 1.0)

    with pytest.raises(ValueError, match="Invalid mode"):
        itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, 1.0, 1.0, rain_rate_mode="invalid")


# ---------------------------------------------------------------------------
# 4. Confirmed broadcasting / shape / Quantity-p bugs (strict xfail)
# ---------------------------------------------------------------------------


@pytest.mark.xfail(
    reason=(
        "CRITICAL bug in itur/__init__.py:456: rain_attenuation returns shape (len(p), len(lat)) "
        "with p on axis 0, but np.where(p_arr > 5, 0.0, Ar.value) broadcasts 1D p_arr along the "
        "TRAILING axis (lat). For lat=[0,60], p=[0.1,10.0], it silently zeroes Ar at (lat=60, p=0.1) "
        "(2.3586 dB -> 0.0 dB) and retains Ar(5%) at (lat=0, p=10.0) (0.0 dB -> 1.5420 dB)."
    ),
    strict=True,
)
def test_v14_mixed_p_crossing_5_with_array_lat_values_silent_corruption():
    _ensure_version(itu618, 14)
    lat2 = np.array([0.0, 60.0])
    p2 = np.array([0.1, 10.0])
    _Ag, _Ac, Ar, _As, _A = itur.atmospheric_attenuation_slant_path(lat2, -3.0, 20.0, 30.0, p2, 1.0, return_contributions=True)
    # Row 0 (p=0.1%) at lat=60 must match scalar call (~2.3586 dB), row 1 (p=10%) must be 0.0 dB
    expected_01_60 = float(
        itur.atmospheric_attenuation_slant_path(60.0, -3.0, 20.0, 30.0, 0.1, 1.0, return_contributions=True)[2].value
    )
    assert np.isclose(Ar.value[0, 1], expected_01_60, rtol=1e-6)
    assert np.all(Ar.value[1, :] == 0.0)


@pytest.mark.xfail(
    reason=(
        "Bug in itur/__init__.py:456: same axis-broadcasting bug as above; when len(p) != len(lat) "
        "and p crosses 5% (e.g., lat=(2,), p=(3,)), np.where(p_arr > 5, 0.0, Ar.value) crashes "
        "with ValueError: operands could not be broadcast together with shapes (3,) () (3,2)."
    ),
    strict=True,
)
def test_v14_mixed_p_crossing_5_incompatible_len_crashes():
    _ensure_version(itu618, 14)
    _Ag, _Ac, Ar, _As, A = itur.atmospheric_attenuation_slant_path(
        np.array([0.0, 60.0]), -3.0, 20.0, 30.0, np.array([0.1, 1.0, 10.0]), 1.0, return_contributions=True
    )
    assert Ar.shape == (3, 2)
    assert A.shape == (3, 2)


@pytest.mark.parametrize(
    "label,kwargs,expected_shape",
    [
        (
            "all_off_f_array",
            {
                "f": np.array([10.0, 20.0, 30.0]),
                "include_rain": False,
                "include_gas": False,
                "include_scintillation": False,
                "include_clouds": False,
            },
            (3,),
        ),
        (
            "all_off_p_array",
            {
                "p": np.array([0.1, 1.0, 10.0]),
                "include_rain": False,
                "include_gas": False,
                "include_scintillation": False,
                "include_clouds": False,
            },
            (3,),
        ),
        (
            "rain_only_p_gt_5_array",
            {
                "p": np.array([6.0, 10.0]),
                "include_rain": True,
                "include_gas": False,
                "include_scintillation": False,
                "include_clouds": False,
            },
            (2,),
        ),
        (
            "rain_only_p_gt_5_f_array",
            {
                "f": np.array([10.0, 20.0, 30.0]),
                "p": 6.0,
                "include_rain": True,
                "include_gas": False,
                "include_scintillation": False,
                "include_clouds": False,
            },
            (3,),
        ),
    ],
)
@pytest.mark.xfail(
    reason=(
        "Bug in itur/__init__.py:501-505: base_shape only broadcasts (lat, lon, el) and ignores "
        "f, p, and other array-valued parameters when all active components return scalar 0 dB."
    ),
    strict=True,
)
def test_base_shape_ignores_f_and_p_arrays(label, kwargs, expected_shape):
    _ensure_version(itu618, 14)
    params = {"lat": 40.0, "lon": -3.0, "f": 20.0, "el": 30.0, "p": 1.0, "D": 1.0, "return_contributions": True}
    params.update(kwargs)
    Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(**params)
    for comp in (Ag, Ac, Ar, As, A):
        assert comp.shape == expected_shape, f"{label}: got shape {comp.shape}, expected {expected_shape}"


@pytest.mark.parametrize("p_qty", [1.0 * u.percent, np.array([1.0, 10.0]) * u.percent, 1.0 * u.one])
@pytest.mark.xfail(
    reason=(
        "Bug in itur/__init__.py:416 (no prepare_quantity on p): passing p as an Astropy Quantity "
        "crashes inside np.vectorize with TypeError: unknown ufunc func (vectorized)."
    ),
    strict=True,
)
def test_quantity_p_supported(p_qty):
    _ensure_version(itu618, 14)
    res = itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, p_qty, 1.0)
    assert_all_finite(res, label=f"p={p_qty!r}")


@pytest.mark.xfail(
    reason=(
        "Bug in v14 broadcasting (itu2145 vs itu1511 inside itu676.py:186): "
        "lat shape (2,1) and f shape (1,3) with scalar lon crashes with ValueError "
        "operands could not be broadcast together with shapes (1,3) (1,1) (2,2) ... (2,) ..."
    ),
    strict=True,
)
def test_v14_broadcast_lat_2x1_with_f_1x3():
    _ensure_version(itu618, 14)
    res = itur.atmospheric_attenuation_slant_path(
        np.array([[10.0], [40.0]]), -3.0, np.array([[10.0, 20.0, 30.0]]), 30.0, 1.0, 1.0
    )
    assert res.shape == (2, 3)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"lat": np.array([]), "lon": np.array([])},
        {"f": np.array([])},
        {"p": np.array([])},
    ],
)
@pytest.mark.xfail(
    reason=(
        "Bug: empty input arrays crash inside np.vectorize with "
        "ValueError: cannot call `vectorize` on size 0 inputs unless `otypes` is set."
    ),
    strict=True,
)
def test_empty_arrays_return_empty_quantity(kwargs):
    _ensure_version(itu618, 14)
    params = {"lat": 40.0, "lon": -3.0, "f": 20.0, "el": 30.0, "p": 1.0, "D": 1.0}
    params.update(kwargs)
    res = itur.atmospheric_attenuation_slant_path(**params)
    assert res.size == 0


# ---------------------------------------------------------------------------
# 5. P.618-13 (legacy) fuzzing
# ---------------------------------------------------------------------------


def test_v13_random_grid_invariants():
    _ensure_version(itu618, 13)
    rng = make_rng(20261226)
    n = 40
    lats = rng.uniform(-89.9, 89.9, n)
    lons = rng.uniform(-180.0, 180.0, n)
    fs = rng.uniform(1.0, 55.0, n)
    els = rng.uniform(5.0, 90.0, n)
    ps = 10.0 ** rng.uniform(-3.0, np.log10(50.0), n)
    Ds = rng.uniform(0.1, 30.0, n)

    for i in range(n):
        Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(
            lats[i], lons[i], fs[i], els[i], ps[i], Ds[i], return_contributions=True
        )
        _check_total_consistency(Ag, Ac, Ar, As, A)
        # In P.618-13, rain attenuation is computed for p > 5% as well
        if ps[i] > 5.0:
            assert Ar.value >= 0.0


def test_v13_all_16_include_toggles():
    _ensure_version(itu618, 13)
    for mask in range(16):
        ir = bool(mask & 1)
        ig = bool(mask & 2)
        is_ = bool(mask & 4)
        ic = bool(mask & 8)
        Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(
            40.0,
            -3.0,
            20.0,
            30.0,
            1.0,
            1.0,
            include_rain=ir,
            include_gas=ig,
            include_scintillation=is_,
            include_clouds=ic,
            return_contributions=True,
        )
        _check_total_consistency(Ag, Ac, Ar, As, A)


def test_v13_discontinuities_and_modes_and_overrides():
    _ensure_version(itu618, 13)
    # Continuous across both p=1% and p=5% in P.618-13
    for p0 in (1.0, 5.0):
        assert_boundary_jump_free(
            lambda pv: itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, pv, 1.0),
            p0,
            eps=1e-4,
            abs_tol=1e-2,
            rel_tol=0.02,
            label=f"v13 p={p0}%",
        )

    # P.618-13 Eqs. (61)/(62): Ag and Ac capped at p=1% for p < 1%
    ps = np.array([0.5, 1.0, 2.0])
    Ag, Ac, _Ar, _As, _A = itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, ps, 1.0, return_contributions=True)
    assert np.isclose(Ag.value[0], Ag.value[1], rtol=0, atol=1e-12)
    assert np.isclose(Ac.value[0], Ac.value[1], rtol=0, atol=1e-12)

    # P.618-13 mode="approx"/"exact" and rain_rate_mode="approx"/"exact"
    for mode in ("approx", "exact"):
        res = itur.atmospheric_attenuation_slant_path(
            40.0, -3.0, 20.0, 30.0, 1.0, 1.0, mode=mode, rain_rate_mode=mode, return_contributions=True
        )
        _check_total_consistency(*res)

    # Frequency sweep 1..55 GHz in P.618-13
    fs = np.linspace(1.0, 55.0, 55)
    Ag_f, Ac_f, Ar_f, As_f, A_f = itur.atmospheric_attenuation_slant_path(
        40.0, -3.0, fs, 30.0, 1.0, 1.0, mode="approx", return_contributions=True
    )
    _check_total_consistency(Ag_f, Ac_f, Ar_f, As_f, A_f)
    assert_continuous(fs[:50], A_f.value[:50], abs_tol=3.0, label="v13 f 1-50 GHz")

    # T and P unit equivalence in P.618-13
    r_bare = itur.atmospheric_attenuation_slant_path(
        40.0, -3.0, 20.0, 30.0, 1.0, 1.0, T=15.0, P=1013.25, H=50.0, return_contributions=True
    )
    r_qty = itur.atmospheric_attenuation_slant_path(
        40.0, -3.0, 20.0, 30.0, 1.0, 1.0, T=288.15 * u.K, P=101325.0 * u.Pa, H=50.0 * u.percent, return_contributions=True
    )
    for b, q in zip(r_bare, r_qty, strict=True):
        assert np.isclose(b.value, q.value, rtol=1e-10, atol=1e-10)

    # Wrap-around & poles in P.618-13
    for lon_a, lon_b in ((-180.0, 180.0), (0.0, 360.0), (-10.0, 350.0)):
        a = to_float_array(itur.atmospheric_attenuation_slant_path(40.0, lon_a, 20.0, 30.0, 1.0, 1.0))
        b = to_float_array(itur.atmospheric_attenuation_slant_path(40.0, lon_b, 20.0, 30.0, 1.0, 1.0))
        assert np.isclose(a, b, rtol=1e-12, atol=1e-12)

    for lat_pole in (-90.0, 90.0):
        res = itur.atmospheric_attenuation_slant_path(lat_pole, 0.0, 20.0, 30.0, 1.0, 1.0, return_contributions=True)
        _check_total_consistency(*res)

    # Vectorized lat=(2,), p=(2,) is consistent in P.618-13 (no p>5 masking step)
    lat2 = np.array([0.0, 60.0])
    p2 = np.array([0.1, 10.0])
    res_v = itur.atmospheric_attenuation_slant_path(lat2, -3.0, 20.0, 30.0, p2, 1.0, return_contributions=True)
    _check_total_consistency(*res_v)
    assert res_v[2].shape == (2, 2)
    expected_01_60 = float(
        itur.atmospheric_attenuation_slant_path(60.0, -3.0, 20.0, 30.0, 0.1, 1.0, return_contributions=True)[2].value
    )
    assert np.isclose(res_v[2].value[0, 1], expected_01_60, rtol=1e-6)


@pytest.mark.xfail(
    reason=(
        "Discrepancy in itur/__init__.py:475: docstring documents P as total (barometric) pressure "
        "(hPa) and P.618-14 converts it via _total_to_dry_pressure, but P.618-13 passes P directly "
        "to gaseous_attenuation_slant_path as dry air pressure without subtracting water vapour pressure."
    ),
    strict=True,
)
def test_v13_explicit_P_converted_to_dry_pressure():
    _ensure_version(itu618, 13)
    Ag_top = itur.atmospheric_attenuation_slant_path(
        40.0, -3.0, 20.0, 30.0, 1.0, 1.0, P=1013.25, rho=7.5, T=15.0, return_contributions=True
    )[0]
    p_dry = itur._total_to_dry_pressure(1013.25, 7.5, 15.0 * u.deg_C)
    v_t = itur.total_water_vapour_content(40.0, -3.0, 1.0)
    hs = itur.topographic_altitude(40.0, -3.0)
    Ag_expected = itur.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, p_dry, 288.15, v_t, hs, "approx")
    assert np.isclose(Ag_top.value, Ag_expected.value, rtol=1e-10)
