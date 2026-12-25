"""Property-based and fuzz tests for Recommendation ITU-R P.453 (itur.models.itu453).

Covers all implemented versions (4 through 14) and all public model functions:
  - wet_term_radio_refractivity
  - dry_term_radio_refractivity
  - radio_refractive_index
  - water_vapour_pressure
  - saturation_vapour_pressure
  - map_wet_term_radio_refractivity
  - DN65
  - DN1
  - surface_refractivity
  - modified_refractivity
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu453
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

ALL_VERSIONS = list(range(4, 15))
MAP_NWET_VERSIONS = list(range(8, 15))
MAP_NWET_LOGP_VERSIONS = [13, 14]
MAP_NWET_ANNUAL_VERSIONS = list(range(8, 13))
MAP_DN_VERSIONS = list(range(11, 15))
MOD_REFR_VERSIONS = list(range(8, 15))

_DN_KNOTS = np.array(
    [0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 95.0, 98.0, 99.0, 99.5, 99.8, 99.9]
)
_NWET_KNOTS = np.array([0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 30.0, 50.0, 60.0, 70.0, 80.0, 90.0, 95.0, 99.0])


# ---------------------------------------------------------------------------
# Version availability and NotImplementedError boundaries
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_version_availability_contracts(version: int) -> None:
    """Verify get_version() and NotImplementedError boundaries for v4..v14."""
    itu453.change_version(version)
    assert itu453.get_version() == version

    if version < 8:
        with pytest.raises(NotImplementedError):
            itu453.map_wet_term_radio_refractivity(40.0, -3.0, 50)
        with pytest.raises(NotImplementedError):
            itu453.modified_refractivity(300.0, 0.5)
    else:
        assert_all_finite(itu453.modified_refractivity(300.0, 0.5), label=f"v{version} M(h)")

    if version < 11:
        with pytest.raises(NotImplementedError):
            itu453.DN65(40.0, -3.0, 10)
        with pytest.raises(NotImplementedError):
            itu453.DN1(40.0, -3.0, 10)


# ---------------------------------------------------------------------------
# Analytical refractivity functions (all versions v4..v14)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_refractivity_formulas_fuzz_and_consistency(version: int) -> None:
    """Fuzz wet/dry refractivity and refractive index across physical domains."""
    itu453.change_version(version)
    rng = make_rng(20261225 + version)

    Pd = rng.uniform(0.0, 1200.0, 250)
    e = rng.uniform(0.0, 120.0, 250)
    T = rng.uniform(150.0, 350.0, 250)

    n_dry = itu453.dry_term_radio_refractivity(Pd, T)
    n_wet = itu453.wet_term_radio_refractivity(e, T)
    n = itu453.radio_refractive_index(Pd, e, T)

    assert n_dry.unit == u.dimensionless_unscaled
    assert n_wet.unit == u.dimensionless_unscaled
    assert n.unit == u.dimensionless_unscaled

    nd_arr = assert_non_negative(assert_all_finite(n_dry, label=f"v{version} N_dry"), label=f"v{version} N_dry")
    nw_arr = assert_non_negative(assert_all_finite(n_wet, label=f"v{version} N_wet"), label=f"v{version} N_wet")
    n_arr = assert_in_range(n, 1.0, 1.01, label=f"v{version} n")

    # Consistency between refractive index and dry + wet terms
    if version >= 11:
        np.testing.assert_allclose(n_arr, 1.0 + (nd_arr + nw_arr) * 1e-6, rtol=0.0, atol=1e-14)
    else:
        # P.453-4..10 define dry term using total pressure P = Pd + e and round 77.6*4810 -> 3.732e5
        nd_tot = to_float_array(itu453.dry_term_radio_refractivity(Pd + e, T))
        np.testing.assert_allclose(n_arr, 1.0 + (nd_tot + nw_arr) * 1e-6, rtol=0.0, atol=5e-7)

    # Zero vapour pressure reduces wet term to 0 and matches dry-only refractive index
    assert float(to_float_array(itu453.wet_term_radio_refractivity(0.0, 288.15))) == 0.0
    assert float(to_float_array(itu453.dry_term_radio_refractivity(0.0, 288.15))) == 0.0
    assert float(to_float_array(itu453.radio_refractive_index(0.0, 0.0, 288.15))) == 1.0

    # Monotonicity sweeps
    T_sweep = np.linspace(180.0, 340.0, 200)
    assert_monotone(T_sweep, itu453.dry_term_radio_refractivity(1013.25, T_sweep), direction="non_increasing")
    assert_monotone(T_sweep, itu453.wet_term_radio_refractivity(15.0, T_sweep), direction="non_increasing")
    assert_monotone(T_sweep, itu453.radio_refractive_index(1000.0, 15.0, T_sweep), direction="non_increasing")

    e_sweep = np.linspace(0.0, 100.0, 200)
    assert_monotone(e_sweep, itu453.wet_term_radio_refractivity(e_sweep, 290.0), direction="non_decreasing")
    assert_monotone(e_sweep, itu453.radio_refractive_index(1000.0, e_sweep, 290.0), direction="non_decreasing")

    Pd_sweep = np.linspace(0.0, 1200.0, 200)
    assert_monotone(Pd_sweep, itu453.dry_term_radio_refractivity(Pd_sweep, 290.0), direction="non_decreasing")
    assert_monotone(Pd_sweep, itu453.radio_refractive_index(Pd_sweep, 10.0, 290.0), direction="non_decreasing")

    # Scalar vs array & list consistency
    assert_scalar_matches_array(
        itu453.dry_term_radio_refractivity(float(Pd[0]), float(T[0])),
        n_dry,
        index=0,
        rtol=1e-12,
        atol=1e-12,
        label=f"v{version} N_dry",
    )
    assert_scalar_matches_array(
        itu453.wet_term_radio_refractivity(float(e[0]), float(T[0])),
        n_wet,
        index=0,
        rtol=1e-12,
        atol=1e-12,
        label=f"v{version} N_wet",
    )
    assert_scalar_matches_array(
        itu453.radio_refractive_index(float(Pd[0]), float(e[0]), float(T[0])),
        n,
        index=0,
        rtol=1e-12,
        atol=1e-12,
        label=f"v{version} n",
    )
    np.testing.assert_allclose(
        to_float_array(itu453.wet_term_radio_refractivity([5.0, 15.0], [280.0, 300.0])),
        to_float_array(itu453.wet_term_radio_refractivity(np.array([5.0, 15.0]), np.array([280.0, 300.0]))),
        rtol=1e-12,
    )

    # Astropy unit conversions
    nd_ref = float(to_float_array(itu453.dry_term_radio_refractivity(1013.25, 293.15)))
    nd_units = float(to_float_array(itu453.dry_term_radio_refractivity(101.325 * u.kPa, 20.0 * u.deg_C)))
    np.testing.assert_allclose(nd_units, nd_ref, rtol=1e-10)

    nw_ref = float(to_float_array(itu453.wet_term_radio_refractivity(10.0, 293.15)))
    nw_units = float(to_float_array(itu453.wet_term_radio_refractivity(1000.0 * u.Pa, 68.0 * u.imperial.deg_F)))
    np.testing.assert_allclose(nw_units, nw_ref, rtol=1e-10)

    n_ref = float(to_float_array(itu453.radio_refractive_index(1000.0, 10.0, 293.15)))
    n_units = float(to_float_array(itu453.radio_refractive_index(1.0 * u.bar, 1000.0 * u.Pa, 20.0 * u.deg_C)))
    np.testing.assert_allclose(n_units, n_ref, rtol=1e-12)

    # Empty array support
    assert to_float_array(itu453.wet_term_radio_refractivity(np.array([]), np.array([]))).size == 0


# ---------------------------------------------------------------------------
# Saturation and water vapour pressure (all versions v4..v14)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_vapour_pressure_fuzz_monotonicity_and_units(version: int) -> None:
    """Fuzz saturation_vapour_pressure and water_vapour_pressure across valid domains."""
    itu453.change_version(version)
    rng = make_rng(20261300 + version)

    for hyd, t_lo, t_hi in [("water", -40.0, 50.0), ("ice", -80.0, 0.0)]:
        T_sweep = np.linspace(t_lo, t_hi, 300)
        for P_val in (100.0, 500.0, 1013.25, 1100.0):
            es = itu453.saturation_vapour_pressure(T_sweep, P_val, type_hydrometeor=hyd)
            assert es.unit == u.hPa
            es_arr = assert_non_negative(assert_all_finite(es, label=f"v{version} e_s({hyd})"), label=hyd)
            assert np.all(es_arr > 0.0)
            assert_monotone(T_sweep, es_arr, direction="non_decreasing", atol=0.0, label=f"v{version} e_s({hyd}, T)")
            assert_continuous(
                T_sweep,
                es_arr,
                abs_tol=0.05,
                rel_tol=0.05,
                neighbor_ratio=10.0,
                label=f"v{version} e_s({hyd}, T)",
            )

            ew = itu453.water_vapour_pressure(T_sweep, P_val, 50.0, type_hydrometeor=hyd)
            assert ew.unit == u.hPa
            np.testing.assert_allclose(to_float_array(ew), 0.5 * es_arr, rtol=1e-12)

        # Pressure dependence: v10+ has enhancement factor EF increasing with P; v4..9 omits EF
        es_low_p = to_float_array(itu453.saturation_vapour_pressure(T_sweep, 100.0, type_hydrometeor=hyd))
        es_hi_p = to_float_array(itu453.saturation_vapour_pressure(T_sweep, 1100.0, type_hydrometeor=hyd))
        if version >= 10:
            assert np.all(es_hi_p > es_low_p)
        else:
            np.testing.assert_allclose(es_hi_p, es_low_p, rtol=0.0, atol=0.0)

        # Random paired points & scalar-vs-array check
        Tr = rng.uniform(t_lo, t_hi, 100)
        Pr = rng.uniform(50.0, 1150.0, 100)
        Hr = rng.uniform(0.0, 100.0, 100)
        ew_r = itu453.water_vapour_pressure(Tr, Pr, Hr, type_hydrometeor=hyd)
        es_r = itu453.saturation_vapour_pressure(Tr, Pr, type_hydrometeor=hyd)
        assert_all_finite(ew_r, label=f"v{version} random e_w({hyd})")
        assert_non_negative(ew_r, label=f"v{version} random e_w({hyd})")
        assert np.all(to_float_array(ew_r) <= to_float_array(es_r) * (1.0 + 1e-12))

        assert_scalar_matches_array(
            itu453.saturation_vapour_pressure(float(Tr[0]), float(Pr[0]), type_hydrometeor=hyd),
            es_r,
            index=0,
            rtol=1e-12,
            label=f"v{version} e_s({hyd})",
        )
        assert_scalar_matches_array(
            itu453.water_vapour_pressure(float(Tr[0]), float(Pr[0]), float(Hr[0]), type_hydrometeor=hyd),
            ew_r,
            index=0,
            rtol=1e-12,
            label=f"v{version} e_w({hyd})",
        )

    # Scalar T with array P broadcasting (notably checks v4..9 broadcast_to branch)
    es_bcast = itu453.saturation_vapour_pressure(20.0, np.array([900.0, 1013.25]), type_hydrometeor="water")
    assert to_float_array(es_bcast).shape == (2,)
    assert_all_finite(es_bcast, label=f"v{version} e_s scalar/array broadcast")

    # Astropy unit conversions (K, deg_F, Pa, kPa, dimensionless humidity)
    es_ref = float(to_float_array(itu453.saturation_vapour_pressure(20.0, 1013.25, "water")))
    np.testing.assert_allclose(
        float(to_float_array(itu453.saturation_vapour_pressure(293.15 * u.K, 101325.0 * u.Pa, "water"))),
        es_ref,
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        float(to_float_array(itu453.saturation_vapour_pressure(68.0 * u.imperial.deg_F, 101.325 * u.kPa, "water"))),
        es_ref,
        rtol=1e-10,
    )
    ew_ref = float(to_float_array(itu453.water_vapour_pressure(20.0, 1013.25, 50.0, "water")))
    np.testing.assert_allclose(
        float(to_float_array(itu453.water_vapour_pressure(20.0 * u.deg_C, 1013.25 * u.hPa, 0.5 * u.dimensionless_unscaled))),
        ew_ref,
        rtol=1e-10,
    )

    # Invalid hydrometeor must raise ValueError
    with pytest.raises(ValueError, match="Invalid type_hydrometeor"):
        itu453.saturation_vapour_pressure(20.0, 1013.25, type_hydrometeor="snow")


@pytest.mark.parametrize(
    ("version", "hyd", "t_pole"),
    [
        pytest.param(
            14,
            "water",
            -257.14,
            marks=pytest.mark.xfail(
                reason=(
                    "Scalar T=-257.14 C (16.01 K, above 0 K, though outside [-40, 50] C) raises "
                    "ZeroDivisionError in itu453.py:237 while 1-element array returns [0.0]."
                ),
                strict=True,
            ),
        ),
        pytest.param(
            10,
            "water",
            -257.14,
            marks=pytest.mark.xfail(
                reason=(
                    "Scalar T=-257.14 C (16.01 K, above 0 K, though outside [-40, 50] C) raises "
                    "ZeroDivisionError in itu453.py:317 while 1-element array returns [0.0]."
                ),
                strict=True,
            ),
        ),
        pytest.param(
            9,
            "water",
            -240.97,
            marks=pytest.mark.xfail(
                reason=(
                    "Scalar T=-240.97 C (32.18 K, above 0 K, though outside [-40, 50] C) raises "
                    "ZeroDivisionError in itu453.py:374 while 1-element array returns [0.0]."
                ),
                strict=True,
            ),
        ),
        pytest.param(
            9,
            "ice",
            -272.55,
            marks=pytest.mark.xfail(
                reason=(
                    "Scalar T=-272.55 C (0.60 K, above 0 K, though outside [-80, 0] C) raises "
                    "ZeroDivisionError in itu453.py:374 while 1-element array returns [0.0]."
                ),
                strict=True,
            ),
        ),
    ],
)
def test_saturation_vapour_pressure_pole_scalar_matches_array(version: int, hyd: str, t_pole: float) -> None:
    """Scalar and array calls should agree instead of scalar crashing with ZeroDivisionError."""
    itu453.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        arr_val = itu453.saturation_vapour_pressure(np.array([t_pole]), 1013.25, type_hydrometeor=hyd)
        scalar_val = itu453.saturation_vapour_pressure(t_pole, 1013.25, type_hydrometeor=hyd)
    assert_scalar_matches_array(scalar_val, arr_val, index=0, label=f"v{version} {hyd} T={t_pole}")


# ---------------------------------------------------------------------------
# Surface refractivity and modified refractivity
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_surface_refractivity_fuzz(version: int) -> None:
    """Fuzz surface_refractivity across altitudes, defaults, units, and monotonicity."""
    itu453.change_version(version)
    hs_sweep = np.linspace(-0.5, 50.0, 200)
    ns = itu453.surface_refractivity(hs_sweep)
    assert ns.unit == u.dimensionless_unscaled
    ns_arr = assert_non_negative(assert_all_finite(ns, label=f"v{version} Ns"), label=f"v{version} Ns")
    assert_monotone(hs_sweep, ns_arr, direction="non_increasing", atol=0.0, label=f"v{version} Ns(hs)")

    # At sea level hs=0, Ns == N0
    np.testing.assert_allclose(float(to_float_array(itu453.surface_refractivity(0.0))), 315.0, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(float(to_float_array(itu453.surface_refractivity(0.0, N0=325.0))), 325.0, atol=1e-12)

    # Unit conversion (m -> km) and scalar-vs-array match
    ns_km = float(to_float_array(itu453.surface_refractivity(2.5, N0=315.0, h0=7.35)))
    ns_m = float(to_float_array(itu453.surface_refractivity(2500.0 * u.m, N0=315.0, h0=7350.0 * u.m)))
    np.testing.assert_allclose(ns_m, ns_km, rtol=1e-12)
    assert_scalar_matches_array(
        itu453.surface_refractivity(float(hs_sweep[10])),
        ns,
        index=10,
        rtol=1e-12,
        label=f"v{version} Ns",
    )


@pytest.mark.parametrize("version", MOD_REFR_VERSIONS)
def test_modified_refractivity_fuzz(version: int) -> None:
    """Fuzz modified_refractivity across heights, units, and linearity."""
    itu453.change_version(version)
    h_sweep = np.linspace(0.0, 20.0, 200)
    m = itu453.modified_refractivity(300.0, h_sweep)
    assert m.unit == u.dimensionless_unscaled
    m_arr = assert_all_finite(m, label=f"v{version} M(h)")
    assert_monotone(h_sweep, m_arr, direction="non_decreasing", atol=0.0, label=f"v{version} M(h)")
    np.testing.assert_allclose(m_arr, 300.0 + 157.0 * h_sweep, rtol=0.0, atol=1e-12)

    # Unit conversion (m -> km) and list input
    np.testing.assert_allclose(
        float(to_float_array(itu453.modified_refractivity(300.0, 500.0 * u.m))),
        378.5,
        rtol=0.0,
        atol=1e-12,
    )
    assert_scalar_matches_array(
        itu453.modified_refractivity(300.0, float(h_sweep[5])),
        m,
        index=5,
        rtol=1e-12,
        label=f"v{version} M(h)",
    )


# ---------------------------------------------------------------------------
# Digital map functions: map_wet_term_radio_refractivity, DN65, DN1
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", MAP_NWET_VERSIONS)
def test_map_functions_global_wrap_monotonicity_and_units(version: int) -> None:
    """Fuzz digital map functions for global finiteness, seams, poles, p-monotonicity, and units."""
    itu453.change_version(version)
    rng = make_rng(20261400 + version)

    lats = rng.uniform(-90.0, 90.0, 200)
    lons = rng.uniform(-540.0, 540.0, 200)
    glat, glon = np.meshgrid(np.linspace(-90.0, 90.0, 19), np.linspace(-180.0, 180.0, 37))

    # --- map_wet_term_radio_refractivity ---
    nw_default = itu453.map_wet_term_radio_refractivity(40.0, -3.0)
    nw_p50 = itu453.map_wet_term_radio_refractivity(40.0, -3.0, 50)
    np.testing.assert_allclose(to_float_array(nw_default), to_float_array(nw_p50), rtol=0.0, atol=0.0)

    nw_grid = itu453.map_wet_term_radio_refractivity(glat, glon, 50)
    assert nw_grid.unit == u.dimensionless_unscaled
    assert_non_negative(assert_all_finite(nw_grid, label=f"v{version} N_wet grid"), label=f"v{version} N_wet grid")

    nw_rand = itu453.map_wet_term_radio_refractivity(lats, lons, 10)
    assert_non_negative(assert_all_finite(nw_rand, label=f"v{version} N_wet rand"), label=f"v{version} N_wet rand")

    # Periodicity (lon + 360) and exact seam equality (-180 == +180, 0 == 360)
    nw_shift = itu453.map_wet_term_radio_refractivity(lats, lons + 360.0, 10)
    np.testing.assert_allclose(to_float_array(nw_rand), to_float_array(nw_shift), rtol=1e-12, atol=1e-12)
    for lat_s in (-89.25, -45.0, 0.0, 45.0, 89.25):
        np.testing.assert_allclose(
            float(to_float_array(itu453.map_wet_term_radio_refractivity(lat_s, -180.0, 10))),
            float(to_float_array(itu453.map_wet_term_radio_refractivity(lat_s, 180.0, 10))),
            rtol=0.0,
            atol=1e-12,
        )
        np.testing.assert_allclose(
            float(to_float_array(itu453.map_wet_term_radio_refractivity(lat_s, 0.0, 10))),
            float(to_float_array(itu453.map_wet_term_radio_refractivity(lat_s, 360.0, 10))),
            rtol=0.0,
            atol=1e-12,
        )
    # Pole invariance across longitudes
    for plat in (-90.0, 90.0):
        pv = to_float_array(itu453.map_wet_term_radio_refractivity(plat, np.linspace(-180.0, 180.0, 25), 10))
        assert float(np.max(pv) - np.min(pv)) < 1e-6

    # Wrap-around continuity across antimeridian and prime meridian
    assert_boundary_jump_free(
        lambda x: itu453.map_wet_term_radio_refractivity(40.0, x, 10),
        180.0,
        eps=1e-4,
        abs_tol=0.1,
        label=f"v{version} N_wet lon=180",
    )
    assert_boundary_jump_free(
        lambda x: itu453.map_wet_term_radio_refractivity(40.0, x, 10),
        0.0,
        eps=1e-4,
        abs_tol=0.1,
        label=f"v{version} N_wet lon=0",
    )

    # p <= 0 and non-finite p return NaN; out-of-range latitude returns NaN
    for bad_p in (0.0, -5.0, np.nan, np.inf):
        assert np.isnan(float(to_float_array(itu453.map_wet_term_radio_refractivity(40.0, -3.0, bad_p))))
    for bad_lat in (-90.1, 90.1):
        assert np.isnan(float(to_float_array(itu453.map_wet_term_radio_refractivity(bad_lat, 0.0, 10))))

    # Unit conversion (rad -> deg, dimensionless -> pct) and scalar-vs-array match
    nw_deg = float(to_float_array(itu453.map_wet_term_radio_refractivity(40.0, -3.0, 10)))
    nw_rad = float(
        to_float_array(
            itu453.map_wet_term_radio_refractivity(
                (40.0 * u.deg).to(u.rad), (-3.0 * u.deg).to(u.rad), 0.1 * u.dimensionless_unscaled
            )
        )
    )
    np.testing.assert_allclose(nw_rad, nw_deg, rtol=1e-12)
    assert_scalar_matches_array(
        itu453.map_wet_term_radio_refractivity(float(lats[0]), float(lons[0]), 10),
        nw_rand,
        index=0,
        rtol=1e-12,
        label=f"v{version} N_wet",
    )

    # Log-p interpolation monotonicity & knot continuity (v13, v14 only)
    if version in MAP_NWET_LOGP_VERSIONS:
        p_sweep = np.sort(
            np.unique(
                np.concatenate(
                    [
                        _NWET_KNOTS,
                        np.geomspace(0.1, 99.0, 80),
                    ]
                )
            )
        )
        p_sweep = np.clip(p_sweep, 0.1, 99.0)
        nw_p = itu453.map_wet_term_radio_refractivity(np.array([40.0, -3.0, 25.0]), np.array([-3.0, -60.0, 10.0]), p_sweep)
        nw_p_arr = assert_non_negative(assert_all_finite(nw_p, label=f"v{version} N_wet p-sweep"))
        for col in range(nw_p_arr.shape[1]):
            assert_monotone(
                p_sweep, nw_p_arr[:, col], direction="non_increasing", atol=1e-9, label=f"v{version} N_wet(p) col={col}"
            )
        for knot in _NWET_KNOTS[1:-1]:
            assert_boundary_jump_free(
                lambda x: itu453.map_wet_term_radio_refractivity(40.0, -3.0, x),
                float(knot),
                eps=1e-5,
                abs_tol=0.05,
                label=f"v{version} N_wet knot={knot}",
            )

    # --- DN65 and DN1 (v11..v14) ---
    if version in MAP_DN_VERSIONS:
        dn_p_sweep = np.sort(
            np.unique(
                np.concatenate(
                    [
                        _DN_KNOTS,
                        np.geomspace(0.1, 99.9, 80),
                    ]
                )
            )
        )
        dn_p_sweep = np.clip(dn_p_sweep, 0.1, 99.9)
        sample_lats = np.array([40.0, -3.0, 25.0])
        sample_lons = np.array([-3.0, -60.0, 10.0])

        for fn_name in ("DN65", "DN1"):
            fn = getattr(itu453, fn_name)
            grid_val = fn(glat, glon, 10)
            assert grid_val.unit == (1 / u.km)
            assert_all_finite(grid_val, label=f"v{version} {fn_name} grid")

            rand_val = fn(lats, lons, 10)
            assert_all_finite(rand_val, label=f"v{version} {fn_name} rand")

            # Periodicity and wrap-around continuity
            shift_val = fn(lats, lons + 360.0, 10)
            np.testing.assert_allclose(to_float_array(rand_val), to_float_array(shift_val), rtol=1e-12, atol=1e-12)
            assert_boundary_jump_free(
                lambda x, f=fn: f(40.0, x, 10),
                180.0,
                eps=1e-4,
                abs_tol=0.1,
                label=f"v{version} {fn_name} lon=180",
            )
            assert_boundary_jump_free(
                lambda x, f=fn: f(40.0, x, 10),
                0.0,
                eps=1e-4,
                abs_tol=0.1,
                label=f"v{version} {fn_name} lon=0",
            )

            # Pole invariance
            for plat in (-90.0, 90.0):
                pv = to_float_array(fn(plat, np.linspace(-180.0, 180.0, 25), 10))
                assert float(np.max(pv) - np.min(pv)) < 1e-6

            # p <= 0, non-finite p, and out-of-range lat return NaN
            for bad_p in (0.0, -5.0, np.nan, np.inf):
                assert np.isnan(float(to_float_array(fn(40.0, -3.0, bad_p))))
            for bad_lat in (-90.1, 90.1):
                assert np.isnan(float(to_float_array(fn(bad_lat, 0.0, 10))))

            # Unit conversion and scalar-vs-array match
            v_deg = float(to_float_array(fn(40.0, -3.0, 10)))
            v_rad = float(
                to_float_array(fn((40.0 * u.deg).to(u.rad), (-3.0 * u.deg).to(u.rad), 0.1 * u.dimensionless_unscaled))
            )
            np.testing.assert_allclose(v_rad, v_deg, rtol=1e-12)
            assert_scalar_matches_array(
                fn(float(lats[0]), float(lons[0]), 10),
                rand_val,
                index=0,
                rtol=1e-12,
                label=f"v{version} {fn_name}",
            )

            # Monotonicity (non-decreasing in p "not exceeded") and knot continuity
            p_vals = to_float_array(fn(sample_lats, sample_lons, dn_p_sweep))
            assert_all_finite(p_vals, label=f"v{version} {fn_name} p-sweep")
            for col in range(p_vals.shape[1]):
                assert_monotone(
                    dn_p_sweep,
                    p_vals[:, col],
                    direction="non_decreasing",
                    atol=1e-9,
                    label=f"v{version} {fn_name}(p) col={col}",
                )
            for knot in _DN_KNOTS[1:-1]:
                assert_boundary_jump_free(
                    lambda x, f=fn: f(40.0, -3.0, x),
                    float(knot),
                    eps=1e-5,
                    abs_tol=0.05,
                    label=f"v{version} {fn_name} knot={knot}",
                )


# ---------------------------------------------------------------------------
# Confirmed bugs (strict xfail)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", MAP_DN_VERSIONS)
@pytest.mark.parametrize("fn_name", ["DN65", "DN1"])
@pytest.mark.xfail(
    reason=(
        "Unbounded log(p) extrapolation for physically invalid p > 100% in _interpolate_log_p "
        "(itu453.py:111-137): DN65(40, -3, 150) returns +5119.03 N-units/km and "
        "DN1(40, -3, 150) returns +165.97 N-units/km instead of NaN."
    ),
    strict=True,
)
def test_dn_maps_reject_p_over_100(version: int, fn_name: str) -> None:
    """Physically invalid probabilities p > 100% should return NaN like p <= 0%."""
    itu453.change_version(version)
    fn = getattr(itu453, fn_name)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = float(to_float_array(fn(40.0, -3.0, 150.0)))
    assert np.isnan(val), f"v{version} {fn_name}(40, -3, 150) returned {val!r} instead of NaN"


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            v,
            marks=pytest.mark.xfail(
                reason=(
                    "v13/v14 _interpolate_log_p (itu453.py:111-140) does not reject p > 100%: "
                    "p=150% extrapolates negative and is silently clamped to 0.0 instead of NaN."
                ),
                strict=True,
            ),
        )
        for v in MAP_NWET_LOGP_VERSIONS
    ]
    + [
        pytest.param(
            v,
            marks=pytest.mark.xfail(
                reason=(
                    "v8..v12 _ITU453_12_.map_wet_term_radio_refractivity (itu453.py:284-287) "
                    "checks p <= 0 but silently ignores p > 100%, returning 33.37 with no warning."
                ),
                strict=True,
            ),
        )
        for v in MAP_NWET_ANNUAL_VERSIONS
    ],
)
def test_map_wet_term_rejects_p_over_100(version: int) -> None:
    """Physically invalid probabilities p > 100% should return NaN like p <= 0%."""
    itu453.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = float(to_float_array(itu453.map_wet_term_radio_refractivity(40.0, -3.0, 150.0)))
    assert np.isnan(val), f"v{version} map_wet_term_radio_refractivity(40, -3, 150) returned {val!r} instead of NaN"


@pytest.mark.parametrize("fn_name", ["DN65", "DN1"])
@pytest.mark.xfail(
    reason=(
        "Exact-equality check `p in available_p` in _interpolate_log_p (itu453.py:124) fails for "
        "np.float32(99.9) (widened to 99.9000015258789), emitting a spurious out-of-range warning "
        "and extrapolating past 99.9% (DN65 drift 2.007e-3, DN1 drift 7.219e-5)."
    ),
    strict=True,
)
def test_dn_maps_float32_upper_knot_exact_match(fn_name: str) -> None:
    """np.float32(99.9) should match the 99.9% knot without warning or extrapolation drift."""
    itu453.change_version(14)
    fn = getattr(itu453, fn_name)
    v64 = float(to_float_array(fn(40.0, -3.0, np.float64(99.9))))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        v32 = float(to_float_array(fn(40.0, -3.0, np.float32(99.9))))
    assert not caught, f"Unexpected warning for float32(99.9): {caught[0].message}"
    np.testing.assert_allclose(v32, v64, rtol=0.0, atol=1e-6)
