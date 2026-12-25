"""Deterministic fuzz and invariant test suite for ITU-R P.835 (all versions 1..7)."""

from __future__ import annotations

from pathlib import Path

import astropy.units as u
import numpy as np
import pytest

from itur.data_manager import DataUnavailableError
from itur.models import itu835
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

ALL_VERSIONS = [1, 2, 3, 4, 5, 6, 7]
V1_TO_V5 = [1, 2, 3, 4, 5]
V2_TO_V6 = [2, 3, 4, 5, 6]
V2_TO_V7 = [2, 3, 4, 5, 6, 7]
V6_TO_V7 = [6, 7]
SEASONS = ["summer", "winter"]

# U.S. Standard Atmosphere 1976 geopotential layer boundaries (km') and corresponding geometric heights (km).
EARTH_R0 = 6356.766
GP_BOUNDARIES_KM = [11.0, 20.0, 32.0, 47.0, 51.0, 71.0]
GEOM_FROM_GP_BOUNDARIES_KM = [EARTH_R0 * hp / (EARTH_R0 - hp) for hp in GP_BOUNDARIES_KM]


def _make_synthetic_era5_dir(root: Path, *, surface_override_corner: tuple[int, int, float] | None = None) -> Path:
    """Create tiny sparse (0-block) Annex 3 binary files populated along equatorial dateline columns."""
    for fname in itu835.ERA5_FILENAMES:
        with (root / fname).open("wb") as f:
            f.truncate(itu835.ERA5_FILE_BYTES)

    z_col = np.linspace(80.0, 0.0, itu835.ERA5_N_LEVELS, dtype="<f4")
    t_col = (288.0 - 1.5 * z_col).astype("<f4")
    p_col = (1013.25 * np.exp(-z_col / 7.0)).astype("<f4")
    wv_col = np.where(z_col <= 15.0, 10.0 * np.exp(-z_col / 2.0), 0.0).astype("<f4")

    for fname, arr in (("Z.bin", z_col), ("T.bin", t_col), ("P.bin", p_col), ("WV.bin", wv_col)):
        mm = np.memmap(
            root / fname,
            dtype="<f4",
            mode="r+",
            shape=(itu835.ERA5_N_LEVELS, itu835.ERA5_N_LAT, itu835.ERA5_N_LON),
            order="F",
        )
        for ilat in (360, 361):
            for ilon in (0, 1, 1439, 1440):
                mm[:, ilat, ilon] = arr
        if fname == "Z.bin" and surface_override_corner is not None:
            o_lat, o_lon, z_surf = surface_override_corner
            mm[:, o_lat, o_lon] = np.linspace(80.0, z_surf, itu835.ERA5_N_LEVELS, dtype="<f4")
        mm.flush()
        del mm
    return root


# ---------------------------------------------------------------------------
# 1. Global standard atmosphere (v1..v7)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_standard_atmosphere_random_fuzz_valid_domain(version: int) -> None:
    """Randomized valid-domain fuzzing of all four standard atmosphere functions."""
    itu835.change_version(version)
    rng = make_rng(83500 + version)
    h_max = 85.0 if version <= 5 else 100.0
    h = rng.uniform(0.0, h_max, size=400)

    T = itu835.standard_temperature(h)
    P = itu835.standard_pressure(h)
    rho = itu835.standard_water_vapour_density(h)
    e = itu835.standard_water_vapour_pressure(h)

    assert T.unit == u.Kelvin
    assert P.unit == u.hPa
    assert rho.unit == u.g / u.m**3
    assert e.unit == u.hPa

    assert_in_range(T, 170.0, 300.0, label=f"v{version} std_T")
    P_arr = assert_in_range(P, 1e-6, 1020.0, label=f"v{version} std_P")
    assert_in_range(rho, 0.0, 7.6, label=f"v{version} std_rho")
    e_arr = assert_in_range(e, 0.0, 11.0, label=f"v{version} std_e")
    assert_non_negative(P_arr, label=f"v{version} std_P>0")
    assert np.all(P_arr > 0.0)
    # ITU-R P.835 §1.2 mixing ratio floor: e(h) / P(h) >= 2e-6
    assert np.all(e_arr / P_arr >= 2e-6 * (1.0 - 1e-12))


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_standard_atmosphere_dense_sweep_monotonicity_and_continuity(version: int) -> None:
    """Dense 1D altitude sweep verifying monotonicity and absence of unexpected jumps."""
    itu835.change_version(version)
    h_max = 85.0 if version <= 5 else 100.0
    h = np.linspace(0.0, h_max, 2001)

    T = itu835.standard_temperature(h)
    P = itu835.standard_pressure(h)
    rho = itu835.standard_water_vapour_density(h)
    e = itu835.standard_water_vapour_pressure(h)

    assert_all_finite(T, label=f"v{version} std_T")
    P_arr = assert_all_finite(P, label=f"v{version} std_P")
    assert_all_finite(rho, label=f"v{version} std_rho")
    assert_all_finite(e, label=f"v{version} std_e")

    assert_monotone(h, P_arr, direction="non_increasing", atol=0.0, label=f"v{version} std_P")
    assert_monotone(h, np.log(P_arr), direction="non_increasing", atol=0.0, label=f"v{version} log(std_P)")
    assert_monotone(h, rho, direction="non_increasing", atol=0.0, label=f"v{version} std_rho")
    assert_monotone(h, e, direction="non_increasing", atol=0.0, label=f"v{version} std_e")

    # Max |dT| over 0.05 km step is <= 0.325 K (6.5 K/km) plus the 0.079 K published jump at 86 km in v6/v7.
    assert_continuous(h, T, abs_tol=0.45, label=f"v{version} std_T")
    assert_continuous(h, np.log(P_arr), abs_tol=0.02, label=f"v{version} log(std_P)")


@pytest.mark.parametrize("version", V1_TO_V5)
def test_standard_layer_boundaries_v1_to_v5(version: int) -> None:
    """Check left/at/right continuity at all geometric layer boundaries in P.835-1..5."""
    itu835.change_version(version)
    for b in [11.0, 20.0, 32.0, 47.0, 51.0, 71.0]:
        assert_boundary_jump_free(
            itu835.standard_temperature, b, eps=1e-4, abs_tol=1e-2, rel_tol=1e-4, label=f"v{version} std_T"
        )
        assert_boundary_jump_free(itu835.standard_pressure, b, eps=1e-4, abs_tol=1e-6, rel_tol=1e-3, label=f"v{version} std_P")
    # Exact boundary at h=0 and h=85
    assert np.isclose(itu835.standard_temperature(0.0).value, 288.15)
    assert np.isclose(itu835.standard_pressure(0.0).value, 1013.25)
    assert np.isclose(itu835.standard_temperature(85.0).value, 186.65)
    assert np.isfinite(itu835.standard_pressure(85.0).value)


@pytest.mark.parametrize("version", V6_TO_V7)
def test_standard_layer_boundaries_v6_to_v7(version: int) -> None:
    """Check left/at/right continuity at all geopotential and geometric layer boundaries in P.835-6..7."""
    itu835.change_version(version)
    for hp, z in zip(GP_BOUNDARIES_KM, GEOM_FROM_GP_BOUNDARIES_KM, strict=True):
        assert_boundary_jump_free(
            itu835.standard_temperature,
            z,
            eps=1e-4,
            abs_tol=1e-2,
            rel_tol=1e-4,
            label=f"v{version} std_T gp={hp}",
        )
        assert_boundary_jump_free(
            itu835.standard_pressure,
            z,
            eps=1e-4,
            abs_tol=1e-6,
            rel_tol=1e-3,
            label=f"v{version} std_P gp={hp}",
        )

    # Boundary at Z = 91 km (Eq. 4a <-> 4b) is continuous.
    assert_boundary_jump_free(
        itu835.standard_temperature, 91.0, eps=1e-4, abs_tol=1e-2, rel_tol=1e-4, label=f"v{version} std_T z=91"
    )
    assert_boundary_jump_free(
        itu835.standard_pressure, 91.0, eps=1e-4, abs_tol=1e-6, rel_tol=1e-3, label=f"v{version} std_P z=91"
    )
    # Boundary at Z = 86 km has a small published 0.0788 K mismatch between Eq. (2g) (186.946 K)
    # and Eq. (4a) (186.8673 K) in ITU-R P.835-6 and P.835-7, while pressure is continuous.
    t_left = float(itu835.standard_temperature(86.0 - 1e-4).value)
    t_at = float(itu835.standard_temperature(86.0).value)
    assert np.isclose(t_left, 186.946, atol=1e-3)
    assert np.isclose(t_at, 186.8673, atol=1e-6)
    assert_boundary_jump_free(
        itu835.standard_pressure, 86.0, eps=1e-4, abs_tol=1e-6, rel_tol=1e-3, label=f"v{version} std_P z=86"
    )

    # Outside upper bound (> 100 km) must return NaN.
    assert np.isnan(itu835.standard_temperature(100.01).value)
    assert np.isnan(itu835.standard_pressure(100.01).value)
    assert np.isnan(itu835.standard_water_vapour_density(100.01).value)
    assert np.isnan(itu835.standard_water_vapour_pressure(100.01).value)


@pytest.mark.parametrize("version", V6_TO_V7)
def test_standard_pressure_custom_surface_params_v6_v7(version: int) -> None:
    """Verify custom T_0/P_0 scaling, monotonicity, and agreement with the default branch."""
    itu835.change_version(version)
    h = np.linspace(0.0, 100.0, 501)

    P_def = to_float_array(itu835.standard_pressure(h, T_0=288.15, P_0=1013.25))
    P_eps = to_float_array(itu835.standard_pressure(h, T_0=288.15 + 1e-9, P_0=1013.25))
    # Tabulated P11..P71 constants vs recomputed chain agree within 1e-4 relative.
    assert np.allclose(P_def, P_eps, rtol=1e-4)

    for T0, P0 in [(230.0, 950.0), (260.0, 1000.0), (310.0, 1030.0), (330.0, 1013.25)]:
        P_c = itu835.standard_pressure(h, T_0=T0, P_0=P0)
        T_c = itu835.standard_temperature(h, T_0=T0)
        assert_all_finite(T_c, label=f"v{version} custom T_0={T0}")
        assert_monotone(h, P_c, direction="non_increasing", atol=0.0, label=f"v{version} custom T_0={T0}")
        assert_boundary_jump_free(
            lambda z, _t0=T0, _p0=P0: itu835.standard_pressure(z, T_0=_t0, P_0=_p0),
            86.0,
            eps=1e-4,
            abs_tol=1e-8,
            rel_tol=1e-3,
            label=f"v{version} custom z=86",
        )

    # Array T_0 and P_0 broadcasting must work in v6/v7.
    T_arr = itu835.standard_temperature(np.array([5.0, 10.0]), T_0=np.array([280.0, 295.0]))
    P_arr = itu835.standard_pressure(np.array([5.0, 86.0]), T_0=np.array([280.0, 295.0]), P_0=np.array([1000.0, 1020.0]))
    assert T_arr.shape == (2,)
    assert P_arr.shape == (2,)
    assert_all_finite(T_arr)
    assert_all_finite(P_arr)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_standard_atmosphere_scalar_vs_array_and_units(version: int) -> None:
    """Scalar vs vectorized agreement and Astropy unit conversions for standard atmosphere."""
    itu835.change_version(version)
    h_vals = np.array([0.0, 5.0, 11.0, 25.0, 50.0, 80.0])

    for fn in (
        itu835.standard_temperature,
        itu835.standard_pressure,
        itu835.standard_water_vapour_density,
        itu835.standard_water_vapour_pressure,
    ):
        arr = fn(h_vals)
        assert arr.shape == h_vals.shape
        for i, hv in enumerate(h_vals):
            s = fn(float(hv))
            assert s.shape == ()
            assert_scalar_matches_array(s, arr, index=i, rtol=1e-12, atol=0.0, label=f"v{version} {fn.__name__}")
        assert fn(np.array([])).shape == (0,)

    # Unit conversion checks
    assert np.isclose(
        itu835.standard_temperature(5000.0 * u.m, T_0=15.0 * u.deg_C).value,
        itu835.standard_temperature(5.0, T_0=288.15).value,
        rtol=1e-12,
    )
    assert np.isclose(
        itu835.standard_pressure(5000.0 * u.m, T_0=15.0 * u.deg_C, P_0=101325.0 * u.Pa).value,
        itu835.standard_pressure(5.0, T_0=288.15, P_0=1013.25).value,
        rtol=1e-12,
    )
    assert np.isclose(
        itu835.standard_water_vapour_density(5000.0 * u.m, h_0=2000.0 * u.m, rho_0=0.0075 * u.kg / u.m**3).value,
        itu835.standard_water_vapour_density(5.0, h_0=2.0, rho_0=7.5).value,
        rtol=1e-12,
    )
    assert np.isclose(
        itu835.standard_water_vapour_pressure(5000.0 * u.m, h_0=2000.0 * u.m, rho_0=0.0075 * u.kg / u.m**3).value,
        itu835.standard_water_vapour_pressure(5.0, h_0=2.0, rho_0=7.5).value,
        rtol=1e-12,
    )


# ---------------------------------------------------------------------------
# 2. Regional / seasonal atmospheres (v1 NotImplementedError; v2..v7)
# ---------------------------------------------------------------------------


def test_v1_seasonal_functions_raise_not_implemented() -> None:
    """ITU-R PN.835-1 defines only the global reference atmosphere."""
    itu835.change_version(1)
    for fn in (itu835.temperature, itu835.pressure, itu835.water_vapour_density):
        with pytest.raises(NotImplementedError):
            fn(45.0, 5.0)


@pytest.mark.parametrize("version", V2_TO_V7)
@pytest.mark.parametrize("season", SEASONS)
def test_regional_random_fuzz_and_symmetry(version: int, season: str) -> None:
    """Random (lat, h) fuzzing, physical bounds, and N/S hemisphere symmetry."""
    itu835.change_version(version)
    rng = make_rng(835100 + version * 10 + (0 if season == "summer" else 1))
    lats = rng.uniform(-90.0, 90.0, size=500)
    hs = rng.uniform(0.0, 100.0, size=500)

    T = itu835.temperature(lats, hs, season=season)
    P = itu835.pressure(lats, hs, season=season)
    rho = itu835.water_vapour_density(lats, hs, season=season)

    assert T.unit == u.Kelvin
    assert P.unit == u.hPa
    assert rho.unit == u.g / u.m**3

    assert_in_range(T, 160.0, 310.0, label=f"v{version} {season} T")
    P_arr = assert_in_range(P, 1e-6, 1025.0, label=f"v{version} {season} P")
    assert np.all(P_arr > 0.0)
    assert_in_range(rho, 0.0, 20.5, label=f"v{version} {season} rho")

    # Hemisphere symmetry
    np.testing.assert_allclose(T.value, itu835.temperature(-lats, hs, season=season).value, rtol=1e-12)
    np.testing.assert_allclose(P.value, itu835.pressure(-lats, hs, season=season).value, rtol=1e-12)
    np.testing.assert_allclose(rho.value, itu835.water_vapour_density(-lats, hs, season=season).value, rtol=1e-12)


@pytest.mark.parametrize("version", V2_TO_V7)
@pytest.mark.parametrize("season", SEASONS)
def test_regional_pressure_monotone_and_continuous(version: int, season: str) -> None:
    """Pressure must strictly decrease and remain continuous across 0..100 km for all regimes."""
    itu835.change_version(version)
    h = np.linspace(0.0, 100.0, 1001)
    for lat in (0.0, 15.0, 30.0, 45.0, 60.0, 90.0):
        P = itu835.pressure(lat, h, season=season)
        P_arr = assert_all_finite(P, label=f"v{version} lat={lat} {season} P")
        assert_monotone(h, P_arr, direction="non_increasing", atol=0.0, label=f"v{version} lat={lat} {season} P")
        assert_continuous(h, np.log(P_arr), abs_tol=0.03, label=f"v{version} lat={lat} {season} log(P)")
        for b in (10.0, 72.0):
            assert_boundary_jump_free(
                lambda z, _lat=lat: itu835.pressure(_lat, z, season=season),
                b,
                eps=1e-4,
                abs_tol=1e-6,
                rel_tol=1e-3,
                label=f"v{version} lat={lat} {season} P",
            )


def test_v7_regional_latitude_interpolation_continuity_and_bounds() -> None:
    """P.835-7 Annex 2 linearly interpolates across 15, 45, 60 deg and returns NaN outside [-90, 90]."""
    itu835.change_version(7)
    lats = np.linspace(-90.0, 90.0, 1801)
    for season in SEASONS:
        for hh in (0.0, 5.0, 12.0, 30.0, 50.0, 80.0):
            assert_continuous(lats, itu835.temperature(lats, hh, season=season), abs_tol=0.35, label=f"v7 T h={hh} {season}")
            assert_continuous(lats, itu835.pressure(lats, hh, season=season), abs_tol=0.5, label=f"v7 P h={hh} {season}")
            assert_continuous(
                lats,
                itu835.water_vapour_density(lats, hh, season=season),
                abs_tol=0.1,
                label=f"v7 rho h={hh} {season}",
            )
        # NaN and |lat| > 90 must yield NaN in v7.
        for fn in (itu835.temperature, itu835.pressure, itu835.water_vapour_density):
            out = fn(np.array([-91.0, np.nan, np.inf, -np.inf, 91.0]), 5.0, season=season).value
            assert np.all(np.isnan(out))
        # Mid-latitude summer T(h=80 km) jump was fixed in P.835-7 (Eq. 12e -> 12f).
        assert_boundary_jump_free(
            lambda z, _s=season: itu835.temperature(45.0, z, season=_s),
            80.0,
            eps=1e-4,
            abs_tol=0.05,
            rel_tol=1e-3,
            label=f"v7 mid T h=80 {season}",
        )


@pytest.mark.parametrize("version", V2_TO_V7)
def test_regional_published_profile_characteristics(version: int) -> None:
    """Lock down documented ITU-R P.835 published anomalies so regressions are caught immediately."""
    itu835.change_version(version)
    # High-latitude winter moisture inversion near 0..0.4 km (published polynomial).
    assert float(itu835.water_vapour_density(70.0, 0.3, season="winter").value) > float(
        itu835.water_vapour_density(70.0, 0.0, season="winter").value
    )
    # Mid-latitude winter T(h=10 km) published jump (~0.92 K).
    mid_lat = 45.0 if version == 7 else 35.0
    t_l = float(itu835.temperature(mid_lat, 10.0 - 1e-4, season="winter").value)
    t_r = float(itu835.temperature(mid_lat, 10.0, season="winter").value)
    assert np.isclose(t_l - t_r, 0.917, atol=0.01)
    # P.835-2 published sign/operator typos vs P.835-3..6 published 80 km summer jump.
    if version == 2:
        t13_l = float(itu835.temperature(35.0, 13.0 - 1e-4, season="summer").value)
        t13_r = float(itu835.temperature(35.0, 13.0, season="summer").value)
        assert t13_l - t13_r > 23.0
        t48_l = float(itu835.temperature(60.0, 48.0 - 1e-4, season="summer").value)
        t48_r = float(itu835.temperature(60.0, 48.0, season="summer").value)
        assert t48_r - t48_l > 50.0
    if 2 <= version <= 6:
        t80_l = float(itu835.temperature(35.0, 80.0 - 1e-4, season="summer").value)
        t80_r = float(itu835.temperature(35.0, 80.0, season="summer").value)
        assert t80_l - t80_r > 18.0


@pytest.mark.parametrize("version", V2_TO_V7)
def test_regional_scalar_array_broadcast_units_and_invalid_season(version: int) -> None:
    """Broadcasting, scalar-vs-array, unit conversions, and invalid season validation."""
    itu835.change_version(version)
    lat_grid = np.array([[0.0], [35.0], [70.0]])
    h_grid = np.array([[0.0, 5.0, 12.0, 50.0]])
    for fn in (itu835.temperature, itu835.pressure, itu835.water_vapour_density):
        res = fn(lat_grid, h_grid, season="summer")
        assert res.shape == (3, 4)
        for i, lv in enumerate(lat_grid.ravel()):
            for j, hv in enumerate(h_grid.ravel()):
                assert_scalar_matches_array(
                    fn(float(lv), float(hv), season="summer"),
                    res,
                    index=(i, j),
                    rtol=1e-12,
                    atol=0.0,
                    label=f"v{version} {fn.__name__}",
                )
        assert np.isclose(
            fn(np.pi / 4.0 * u.rad, 5000.0 * u.m, season="winter").value,
            fn(45.0, 5.0, season="winter").value,
            rtol=1e-12,
        )
        assert fn(np.array([]), np.array([])).shape == (0,)
        with pytest.raises(ValueError, match="season"):
            fn(30.0, 5.0, season="autumn")


# ---------------------------------------------------------------------------
# 3. Height conversions (version-independent)
# ---------------------------------------------------------------------------


def test_geometric_geopotential_roundtrip_and_invariants() -> None:
    """Round-trip accuracy, monotonicity, unit conversions, and physical bounds."""
    rng = make_rng(835200)
    z = rng.uniform(-50.0, 1000.0, size=500)
    hp = itu835.geometric_to_geopotential_height(z)
    z_rt = itu835.geopotential_to_geometric_height(hp)
    assert hp.unit == u.km
    assert z_rt.unit == u.km
    np.testing.assert_allclose(z_rt.value, z, rtol=1e-12, atol=1e-12)

    z_sorted = np.linspace(0.0, 500.0, 501)
    hp_sorted = itu835.geometric_to_geopotential_height(z_sorted)
    assert_monotone(z_sorted, hp_sorted, direction="non_decreasing", atol=0.0, label="g2gp")
    assert np.all(hp_sorted.value <= z_sorted)
    assert np.isclose(itu835.geometric_to_geopotential_height(86.0).value, 84.85204585, atol=1e-7)
    assert np.isclose(
        itu835.geometric_to_geopotential_height(5000.0 * u.m).value,
        itu835.geometric_to_geopotential_height(5.0).value,
        rtol=1e-12,
    )
    assert np.isclose(
        itu835.geopotential_to_geometric_height(5000.0 * u.m).value,
        itu835.geopotential_to_geometric_height(5.0).value,
        rtol=1e-12,
    )
    assert_scalar_matches_array(
        itu835.geometric_to_geopotential_height(100.0),
        itu835.geometric_to_geopotential_height(np.array([0.0, 100.0])),
        index=1,
        rtol=1e-15,
    )
    assert_scalar_matches_array(
        itu835.geopotential_to_geometric_height(100.0),
        itu835.geopotential_to_geometric_height(np.array([0.0, 100.0])),
        index=1,
        rtol=1e-15,
    )
    with np.errstate(divide="ignore"):
        assert np.isinf(itu835.geometric_to_geopotential_height(-EARTH_R0).value)
        assert np.isinf(itu835.geopotential_to_geometric_height(EARTH_R0).value)


# ---------------------------------------------------------------------------
# 4. ERA5 Annex 3 functions (v7 with sparse fixtures; v1..v6 NotImplementedError)
# ---------------------------------------------------------------------------


def test_era5_byte_offset_fuzz_and_validation() -> None:
    """Validate Table 1/Eq. (24)-(27) bounds, stride monotonicity, units, and error handling."""
    assert itu835.era5_byte_offset(1, -90.0, -180.0) == 1
    assert itu835.era5_byte_offset(138, 90.0, 180.0) == itu835.ERA5_FILE_BYTES - 3
    assert itu835.era5_byte_offset(1, -np.pi / 2.0 * u.rad, -np.pi * u.rad) == 1

    rng = make_rng(835300)
    seen = set()
    for _ in range(200):
        lvl = int(rng.integers(1, 139))
        lat = float(rng.integers(-360, 361) * 0.25)
        lon = float(rng.integers(-720, 721) * 0.25)
        ipos = itu835.era5_byte_offset(lvl, lat, lon)
        assert 1 <= ipos <= itu835.ERA5_FILE_BYTES - 3
        assert (ipos - 1) % 4 == 0
        seen.add((lvl, lat, lon, ipos))
    assert len({x[3] for x in seen}) == len({x[:3] for x in seen})

    for bad_args in (
        (0, 0.0, 0.0),
        (139, 0.0, 0.0),
        (1, -90.25, 0.0),
        (1, 90.25, 0.0),
        (1, 0.0, -180.25),
        (1, 0.0, 180.25),
        (1, 0.1, 0.0),
        (1, 0.0, 0.1),
        (1, np.nan, 0.0),
        (1, 0.0, np.inf),
    ):
        with pytest.raises(ValueError):
            itu835.era5_byte_offset(*bad_args)


@pytest.mark.parametrize("version", [1, 2, 3, 4, 5, 6])
def test_era5_not_implemented_before_v7(version: int) -> None:
    """Annex 3 ERA5 functions are only implemented for ITU-R P.835-7."""
    itu835.change_version(version)
    with pytest.raises(NotImplementedError):
        itu835.era5_vertical_profile(0.0, 0.0)
    with pytest.raises(NotImplementedError):
        itu835.era5_atmosphere(0.0, 0.0, 5.0)


def test_era5_missing_data_raises_unavailable(tmp_path: Path) -> None:
    """Missing Annex 3 binaries raise DataUnavailableError with instructions."""
    itu835.change_version(7)
    with pytest.raises(DataUnavailableError):
        itu835.era5_vertical_profile(0.0, 0.0, period="annual", data_dir=tmp_path)
    with pytest.raises(DataUnavailableError):
        itu835.era5_atmosphere(0.0, 0.0, 5.0, period="jan", data_dir=tmp_path)


def test_era5_period_resolution_and_vertical_interpolation() -> None:
    """Fuzz period specifier parsing and vertical column interpolation edge cases."""
    assert itu835._resolve_era5_period(1) == (1, "month_01")
    assert itu835._resolve_era5_period("JANUARY") == (1, "month_01")
    assert itu835._resolve_era5_period("Part_13") == (13, "annual")
    assert itu835._resolve_era5_period("year") == (13, "annual")
    for bad in (0, 14, -1, "", "part0", "spring"):
        with pytest.raises(ValueError):
            itu835._resolve_era5_period(bad)

    z_col = np.linspace(80.0, 0.0, itu835.ERA5_N_LEVELS)
    t_col = 288.0 - 1.5 * z_col
    p_col = 1013.25 * np.exp(-z_col / 7.0)
    wv_col = np.where(z_col <= 15.0, 10.0 * np.exp(-z_col / 2.0), 0.0)
    h_q = np.array([-0.1, 0.0, 5.0, 14.9, 15.1, 40.0, 80.0, 80.1])
    t_out, p_out, wv_out = itu835._interp_vertical_column(h_q, z_col, t_col, p_col, wv_col)
    assert np.isnan(t_out[0]) and np.isnan(t_out[-1])
    assert_all_finite(t_out[1:-1], label="era5 T")
    assert_monotone(h_q[1:-1], p_out[1:-1], direction="non_increasing", atol=0.0, label="era5 P")
    assert_non_negative(wv_out[1:-1], label="era5 WV")

    # Duplicate altitude values must remain finite (no divide-by-zero).
    z_dup = z_col.copy()
    z_dup[50] = z_dup[51]
    t_d, p_d, wv_d = itu835._interp_vertical_column(np.array([z_dup[50]]), z_dup, t_col, p_col, wv_col)
    assert_all_finite(t_d)
    assert_all_finite(p_d)
    assert_all_finite(wv_d)


def test_era5_profile_and_atmosphere_sparse_wraparound_and_partial_surface(tmp_path: Path) -> None:
    """Exercise full v7 memmap code paths, +-180 deg wrap-around, scalar/array, and nearest/bilinear."""
    itu835.change_version(7)
    data_dir = _make_synthetic_era5_dir(tmp_path, surface_override_corner=(360, 1, 2.0))

    z_w, p_w, t_w, wv_w = itu835.era5_vertical_profile(0.0, -180.0, data_dir=data_dir)
    z_e, p_e, t_e, wv_e = itu835.era5_vertical_profile(0.0, 180.0, data_dir=data_dir)
    assert z_w.shape == (138,)
    np.testing.assert_allclose(z_w.value, z_e.value, rtol=1e-12)
    np.testing.assert_allclose(p_w.value, p_e.value, rtol=1e-12)
    np.testing.assert_allclose(t_w.value, t_e.value, rtol=1e-12)
    np.testing.assert_allclose(wv_w.value, wv_e.value, rtol=1e-12)

    # Scalar vs array consistency
    ts, ps, ws = itu835.era5_atmosphere(0.0, 179.9, 5.0, data_dir=data_dir)
    ta, pa, wa = itu835.era5_atmosphere(0.0, 179.9, np.array([5.0, 10.0, -1.0, 81.0]), data_dir=data_dir)
    assert_scalar_matches_array(ts, ta, index=0, rtol=1e-12)
    assert_scalar_matches_array(ps, pa, index=0, rtol=1e-12)
    assert_scalar_matches_array(ws, wa, index=0, rtol=1e-12)
    assert np.isnan(ta.value[2]) and np.isnan(ta.value[3])

    # Partial below-surface corner: bilinear yields NaN at h=1 km, nearest uses valid neighbor at -180.0.
    t_b, _, _ = itu835.era5_atmosphere(0.0, -179.9, np.array([1.0, 3.0]), data_dir=data_dir, interpolation="bilinear")
    t_n, _, _ = itu835.era5_atmosphere(0.0, -179.9, np.array([1.0, 3.0]), data_dir=data_dir, interpolation="nearest")
    assert np.isnan(t_b.value[0]) and np.isfinite(t_b.value[1])
    assert_all_finite(t_n)


# ---------------------------------------------------------------------------
# 5. Confirmed real bugs (tracked strictly with xfail)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", V2_TO_V6)
@pytest.mark.parametrize("fn_name", ["temperature", "pressure", "water_vapour_density"])
@pytest.mark.xfail(
    reason="Bug: _ITU835_5/_ITU835_6 nested np.where sends NaN, ±inf, and |lat|>90 to high-latitude branch instead of NaN",
    strict=True,
)
def test_bug_v2_to_v6_invalid_latitude_returns_high_lat_instead_of_nan(version: int, fn_name: str) -> None:
    """In v2..v6, NaN, inf, and |lat| > 90 silently evaluate to the high-latitude profile."""
    itu835.change_version(version)
    fn = getattr(itu835, fn_name)
    out = fn(np.array([-95.0, np.nan, np.inf, -np.inf, 95.0]), 5.0).value
    assert np.all(np.isnan(out))


@pytest.mark.parametrize("version", V1_TO_V5)
@pytest.mark.xfail(
    reason="Bug: _ITU835_5.standard_temperature fails to broadcast array T_0 against shape-(8,) layer offsets",
    strict=True,
)
def test_bug_v1_to_v5_standard_temperature_array_t0_crash(version: int) -> None:
    """v1..v5 standard_temperature crashes with ValueError on array-valued T_0."""
    itu835.change_version(version)
    out = itu835.standard_temperature(5.0, T_0=np.array([280.0, 290.0]))
    assert out.shape == (2,)


@pytest.mark.parametrize("version", V1_TO_V5)
@pytest.mark.xfail(
    reason="Bug: _ITU835_5.standard_pressure crashes with ValueError on array-valued T_0 or P_0",
    strict=True,
)
def test_bug_v1_to_v5_standard_pressure_array_surface_params_crash(version: int) -> None:
    """v1..v5 standard_pressure crashes on array-valued T_0 or P_0 (unlike v6/v7)."""
    itu835.change_version(version)
    out = itu835.standard_pressure(5.0, T_0=np.array([280.0, 290.0]), P_0=np.array([1000.0, 1020.0]))
    assert out.shape == (2,)


@pytest.mark.parametrize("version", V1_TO_V5)
@pytest.mark.xfail(
    reason="Bug: _ITU835_5.standard_pressure extrapolates h>85 km producing 0/NaN/+inf (and disagrees with clamped T)",
    strict=True,
)
def test_bug_v1_to_v5_standard_pressure_extrapolates_past_85km_to_inf_and_nan(version: int) -> None:
    """v1..v5 standard_pressure yields NaN at h=200 km and +inf at h=+inf instead of NaN or clamping."""
    itu835.change_version(version)
    p_inf = float(itu835.standard_pressure(np.inf).value)
    assert np.isnan(p_inf)


@pytest.mark.parametrize("version", V6_TO_V7)
@pytest.mark.xfail(
    reason="Bug: _ITU835_6/_ITU835_7 omit lower-bound guard so h < -6356.766 km wraps h_p > 71 into mesosphere",
    strict=True,
)
def test_bug_v6_to_v7_negative_height_pole_wraparound(version: int) -> None:
    """For h = -7000 km, h_p wraps to +69177.6 km, triggering 71 < h_p and h < 86 (T = -137998 K)."""
    itu835.change_version(version)
    assert np.isnan(float(itu835.standard_temperature(-7000.0).value))


@pytest.mark.xfail(
    reason="Bug: _normalize_era5_lat_lon omits finiteness check on longitude (NaN/inf pass silently)",
    strict=True,
)
def test_bug_era5_normalize_accepts_nonfinite_longitude() -> None:
    """Non-finite longitudes should be rejected in _normalize_era5_lat_lon rather than crashing in int(floor(...))."""
    for bad_lon in (np.nan, np.inf, -np.inf):
        with pytest.raises(ValueError, match="Longitude"):
            itu835._normalize_era5_lat_lon(0.0, bad_lon)
