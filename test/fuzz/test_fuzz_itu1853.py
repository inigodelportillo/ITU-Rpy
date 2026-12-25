"""Deterministic fuzz and invariant test suite for ITU-R P.1853 (all versions 0, 1, 2)."""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu1853
from test.fuzz.fuzz_utils import (
    assert_all_finite,
    assert_continuous,
    assert_in_range,
    assert_monotone,
    assert_non_negative,
    assert_scalar_matches_array,
    make_rng,
    to_float_array,
)

ALL_VERSIONS = [0, 1, 2]
V1_V2 = [1, 2]
V0_V1 = [0, 1]

# Matrix of public functions implemented in each version of ITU-R P.1853.
VERSION_MATRIX: dict[str, tuple[list[int], tuple, dict]] = {
    "annual_mean_surface_pressure": ([2], (40.0, -3.0), {}),
    "annual_mean_water_vapour_density": ([2], (40.0, -3.0), {}),
    "oxygen_attenuation": ([2], (40.0, -3.0, 20.0, 35.0), {}),
    "water_vapour_attenuation_synthesis": ([2], (40.0, -3.0, 20.0, 35.0, 5), {"Ts": 10000}),
    "cloud_attenuation_synthesis": ([2], (40.0, -3.0, 20.0, 35.0, 5), {"Ts": 10000}),
    "rain_attenuation_synthesis": ([0, 1, 2], (40.0, -3.0, 20.0, 35.0, 0.5, 5), {"Ts": 10000}),
    "terrestrial_rain_attenuation_synthesis": ([2], (40.0, -3.0, 5.0, 20.0, 0.0, 5), {"Ts": 10000}),
    "cloud_liquid_water_synthesis": ([1, 2], (40.0, -3.0, 5), {"Ts": 10000}),
    "integrated_water_vapour_synthesis": ([1, 2], (40.0, -3.0, 5), {"Ts": 10000}),
    "scintillation_attenuation_synthesis": ([0, 1, 2], (5,), {"Ts": 10}),
    "multi_site_correlation_matrix": ([2], (np.array([[0.0, 10.0], [10.0, 0.0]]),), {}),
}


def _ensure_version(version: int) -> None:
    if itu1853.get_version() != version:
        itu1853.change_version(version)


@pytest.fixture(autouse=True)
def _restore_default_version():
    yield
    _ensure_version(2)


# ---------------------------------------------------------------------------
# Version management and version gates
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bad_version", [-1, 3, 99, None, "2", 2.5])
def test_invalid_version_raises_value_error(bad_version):
    with pytest.raises(ValueError):
        itu1853.change_version(bad_version)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_version_gate_matrix(version):
    _ensure_version(version)
    assert itu1853.get_version() == version
    itu1853.set_seed(101)
    for name, (supported, args, kwargs) in VERSION_MATRIX.items():
        fn = getattr(itu1853, name)
        if version in supported:
            result = fn(*args, **kwargs)
            assert result is not None
        else:
            with pytest.raises(NotImplementedError):
                fn(*args, **kwargs)


def test_total_attenuation_synthesis_v0_not_implemented():
    _ensure_version(0)
    with pytest.raises(NotImplementedError):
        itu1853.total_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 1.0, 1.2, Ns=2)


# ---------------------------------------------------------------------------
# _prepare_sample_count validation (Ns / Ts)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bad_ns", [0, -1, -100, 1.5, np.nan, np.array([10]), False])
def test_invalid_ns_raises_value_error(bad_ns):
    _ensure_version(2)
    with pytest.raises(ValueError):
        itu1853.scintillation_attenuation_synthesis(bad_ns, Ts=1)


@pytest.mark.parametrize("bad_ts", [0, -1, 1.5, np.nan, np.array([1]), 500 * u.ms, False])
def test_invalid_ts_raises_value_error(bad_ts):
    _ensure_version(2)
    with pytest.raises(ValueError):
        itu1853.scintillation_attenuation_synthesis(5, Ts=bad_ts)


def test_ts_unit_conversions_accepted():
    _ensure_version(2)
    for ts in (1 * u.s, 1.0 * u.s, 1 * u.min, 0.5 * u.min):
        itu1853.set_seed(7)
        out = itu1853.scintillation_attenuation_synthesis(4, Ts=ts)
        assert len(out) == 4
        assert_all_finite(out, label=f"Ts={ts}")
    with pytest.raises(u.UnitConversionError):
        itu1853.scintillation_attenuation_synthesis(4, Ts=1 * u.m)


@pytest.mark.xfail(
    reason="itu1853._prepare_sample_count raises OverflowError on +inf instead of ValueError (lines 45-47).",
    strict=True,
)
@pytest.mark.parametrize("arg_name", ["Ns", "Ts"])
def test_inf_sample_count_raises_value_error(arg_name):
    _ensure_version(2)
    kwargs = {"Ns": np.inf, "Ts": 1} if arg_name == "Ns" else {"Ns": 5, "Ts": np.inf}
    with pytest.raises(ValueError):
        itu1853.scintillation_attenuation_synthesis(**kwargs)


@pytest.mark.xfail(
    reason="itu1853._prepare_sample_count uses units=None for Ns, silently stripping arbitrary units like u.m (line 41).",
    strict=True,
)
def test_ns_rejects_incompatible_unit():
    _ensure_version(2)
    with pytest.raises((ValueError, u.UnitConversionError)):
        itu1853.scintillation_attenuation_synthesis(5 * u.m, Ts=1)


@pytest.mark.xfail(
    reason="itu1853._prepare_sample_count accepts bool True as 1 because bool subclasses int (lines 45-47).",
    strict=True,
)
def test_ns_rejects_bool():
    _ensure_version(2)
    with pytest.raises((TypeError, ValueError)):
        itu1853.scintillation_attenuation_synthesis(True, Ts=1)


# ---------------------------------------------------------------------------
# Annual mean digital maps (v2)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("fn_name", "expected_unit", "low", "high"),
    [
        ("annual_mean_surface_pressure", u.hPa, 400.0, 1100.0),
        ("annual_mean_water_vapour_density", u.g / u.m**3, 0.0, 35.0),
    ],
)
def test_annual_mean_maps_global_grid_and_bounds(fn_name, expected_unit, low, high):
    _ensure_version(2)
    fn = getattr(itu1853, fn_name)
    lats = np.linspace(-90.0, 90.0, 181)
    lons = np.linspace(-180.0, 180.0, 361)
    lat_grid, lon_grid = np.meshgrid(lats, lons, indexing="ij")
    out = fn(lat_grid, lon_grid)
    assert out.unit == expected_unit
    assert_in_range(out, low, high, label=fn_name)


@pytest.mark.parametrize(
    "fn_name",
    ["annual_mean_surface_pressure", "annual_mean_water_vapour_density"],
)
def test_annual_mean_maps_poles_and_wraparound(fn_name):
    _ensure_version(2)
    fn = getattr(itu1853, fn_name)
    lons_pole = np.linspace(-180.0, 360.0, 73)
    for pole in (-90.0, 90.0):
        vals = to_float_array(fn(np.full_like(lons_pole, pole), lons_pole))
        assert_all_finite(vals, label=f"{fn_name}_pole_{pole}")
        assert np.ptp(vals) < 1e-9, f"{fn_name} not constant at pole {pole}: span={np.ptp(vals)}"

    lats = np.linspace(-89.0, 89.0, 179)
    for seam_a, seam_b in ((0.0, 360.0), (-180.0, 180.0), (-720.0, 720.0)):
        va = to_float_array(fn(lats, np.full_like(lats, seam_a)))
        vb = to_float_array(fn(lats, np.full_like(lats, seam_b)))
        np.testing.assert_allclose(va, vb, rtol=0.0, atol=1e-9)

    # Check continuity across 0/360 and 180 seams at a smooth mid-latitude slice.
    for seam in (0.0, 180.0, 360.0):
        lon_slice = seam + np.linspace(-2.0, 2.0, 41)
        vals = to_float_array(fn(np.full_like(lon_slice, 20.0), lon_slice))
        assert_continuous(lon_slice, vals, abs_tol=2.0, rel_tol=0.05, neighbor_ratio=10.0, label=f"{fn_name}_seam_{seam}")


@pytest.mark.parametrize(
    "fn_name",
    ["annual_mean_surface_pressure", "annual_mean_water_vapour_density"],
)
def test_annual_mean_maps_scalar_matches_array(fn_name):
    _ensure_version(2)
    fn = getattr(itu1853, fn_name)
    lats = np.array([-60.0, 0.0, 40.0, 75.0])
    lons = np.array([-170.0, -3.0, 10.0, 175.0])
    arr_vals = fn(lats, lons)
    for i, (la, lo) in enumerate(zip(lats, lons, strict=True)):
        s_val = fn(float(la), float(lo))
        assert_scalar_matches_array(s_val, arr_vals, index=i, label=f"{fn_name}[{i}]")


@pytest.mark.parametrize(
    "fn_name",
    ["annual_mean_surface_pressure", "annual_mean_water_vapour_density"],
)
def test_annual_mean_maps_out_of_range_and_extreme_coords(fn_name):
    _ensure_version(2)
    fn = getattr(itu1853, fn_name)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for lat_bad in (-91.0, 91.0, np.nan, np.inf):
            assert np.isnan(to_float_array(fn(lat_bad, 0.0)).ravel()[0])
    for lon_huge in (-1e6, 1e6):
        assert_all_finite(fn(0.0, lon_huge), label=f"{fn_name}_lon_{lon_huge}")


@pytest.mark.xfail(
    reason=(
        "itu1853.annual_mean_surface_pressure / annual_mean_water_vapour_density do not call "
        "prepare_quantity on lat/lon before np.mod(lon, 360), raising UnitConversionError on Quantities."
    ),
    strict=True,
)
@pytest.mark.parametrize(
    "fn_name",
    ["annual_mean_surface_pressure", "annual_mean_water_vapour_density"],
)
def test_annual_mean_maps_accept_astropy_quantities(fn_name):
    _ensure_version(2)
    fn = getattr(itu1853, fn_name)
    ref = fn(40.0, -3.0)
    q_deg = fn(40.0 * u.deg, -3.0 * u.deg)
    q_rad = fn(np.deg2rad(40.0) * u.rad, np.deg2rad(-3.0) * u.rad)
    np.testing.assert_allclose(q_deg.value, ref.value, rtol=1e-9, atol=1e-9)
    np.testing.assert_allclose(q_rad.value, ref.value, rtol=1e-6, atol=1e-6)


# ---------------------------------------------------------------------------
# oxygen_attenuation (v2)
# ---------------------------------------------------------------------------


def test_oxygen_attenuation_fuzz_and_invariants():
    _ensure_version(2)
    rng = make_rng(185301)
    for _ in range(40):
        lat = float(rng.uniform(-89.5, 89.5))
        lon = float(rng.uniform(-180.0, 180.0))
        f = float(10.0 ** rng.uniform(0.0, 2.5))  # 1 .. ~316 GHz
        el = float(rng.uniform(5.0, 90.0))
        ao = itu1853.oxygen_attenuation(lat, lon, f, el)
        assert ao.unit == u.dB
        assert_all_finite(ao, label="oxygen_attenuation")
        assert_non_negative(ao, label="oxygen_attenuation")

    # Elevation monotonicity: higher elevation -> shorter slant path -> lower attenuation.
    els = np.linspace(5.0, 90.0, 18)
    ao_els = [float(itu1853.oxygen_attenuation(40.0, -3.0, 20.0, float(el)).value) for el in els]
    assert_monotone(els, ao_els, direction="non_increasing", label="oxygen_attenuation_vs_el")

    # 60 GHz oxygen absorption band >> 20 GHz.
    assert itu1853.oxygen_attenuation(40.0, -3.0, 60.0, 35.0) > 10.0 * itu1853.oxygen_attenuation(40.0, -3.0, 20.0, 35.0)

    # Poles and wrap-around.
    for pole in (-90.0, 90.0):
        a0 = itu1853.oxygen_attenuation(pole, 0.0, 20.0, 35.0).value
        a1 = itu1853.oxygen_attenuation(pole, 180.0, 20.0, 35.0).value
        np.testing.assert_allclose(a0, a1, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(
        itu1853.oxygen_attenuation(40.0, -180.0, 20.0, 35.0).value,
        itu1853.oxygen_attenuation(40.0, 180.0, 20.0, 35.0).value,
        rtol=1e-9,
        atol=1e-12,
    )

    # Astropy unit conversions match bare numeric call.
    ref = itu1853.oxygen_attenuation(40.0, -3.0, 20.0, 35.0, T=290.0, P=1000.0, rho=7.5).value
    conv = itu1853.oxygen_attenuation(
        np.deg2rad(40.0) * u.rad,
        np.deg2rad(-3.0) * u.rad,
        20000.0 * u.MHz,
        np.deg2rad(35.0) * u.rad,
        T=(290.0 - 273.15) * u.deg_C,
        P=100000.0 * u.Pa,
        rho=0.0075 * u.kg / u.m**3,
    ).value
    np.testing.assert_allclose(conv, ref, rtol=1e-6, atol=1e-9)


def test_oxygen_attenuation_out_of_range_lat_returns_nan():
    _ensure_version(2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        assert np.isnan(itu1853.oxygen_attenuation(91.0, 0.0, 20.0, 35.0).value)


@pytest.mark.xfail(
    reason="itu1853._ITU1853_2.oxygen_attenuation accepts and converts `hs` but never uses it (lines 198-209).",
    strict=True,
)
def test_oxygen_attenuation_uses_hs_parameter():
    _ensure_version(2)
    a0 = itu1853.oxygen_attenuation(40.0, -3.0, 20.0, 35.0, hs=0.0).value
    a5 = itu1853.oxygen_attenuation(40.0, -3.0, 20.0, 35.0, hs=5.0).value
    assert not np.isclose(a0, a5, rtol=1e-6, atol=1e-9)


@pytest.mark.xfail(
    reason=(
        "itu1853._ITU1853_2.oxygen_attenuation does not guard Pd = P - e < 0, yielding negative attenuation (lines 205-209)."
    ),
    strict=True,
)
def test_oxygen_attenuation_non_negative_when_p_less_than_e():
    _ensure_version(2)
    ao = itu1853.oxygen_attenuation(40.0, -3.0, 20.0, 35.0, P=10.0, rho=20.0)
    assert_non_negative(ao, label="oxygen_attenuation_Pd_neg")


@pytest.mark.xfail(
    reason="itu1853._ITU1853_2.oxygen_attenuation divides by sin(0)=0 at el=0 and returns +inf (line 209).",
    strict=True,
)
def test_oxygen_attenuation_el_zero_raises_or_finite():
    _ensure_version(2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        with pytest.raises(ValueError):
            itu1853.oxygen_attenuation(40.0, -3.0, 20.0, 0.0)


# ---------------------------------------------------------------------------
# multi_site_correlation_matrix (v2)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "component",
    ["rain", "ra", "total", "cloud", "cl", "water_vapour", "water_vapor", "wv"],
)
def test_multi_site_correlation_matrix_properties(component):
    _ensure_version(2)
    rng = make_rng(185302)
    for m in (1, 2, 5):
        pts = rng.uniform(0.0, 200.0, size=(m, 2))
        d_mat = np.sqrt(((pts[:, None, :] - pts[None, :, :]) ** 2).sum(axis=-1))
        rn, c = itu1853.multi_site_correlation_matrix(d_mat, component=component, Ts=1)
        assert rn.shape == (m, m)
        assert c.shape == (m, m)
        assert_all_finite(rn, label=f"Rn_{component}")
        assert_all_finite(c, label=f"C_{component}")
        np.testing.assert_allclose(np.diag(rn), np.ones(m), atol=1e-12)
        np.testing.assert_allclose(rn, rn.T, atol=1e-12)
        assert_in_range(rn, 0.0, 1.0, atol=1e-12, label=f"Rn_{component}")
        np.testing.assert_allclose(c, np.tril(c), atol=1e-12)
        np.testing.assert_allclose(c @ c.T, rn, atol=1e-12)
        evals = np.linalg.eigvalsh(rn)
        assert np.all(evals > 0.0), f"Non-PD R_n for {component}: min eig={evals.min()}"

    # Monotonicity of off-diagonal correlation vs distance.
    ds = np.array([0.1, 1.0, 5.0, 20.0, 100.0, 500.0, 5000.0])
    corrs = [
        float(itu1853.multi_site_correlation_matrix(np.array([[0.0, d], [d, 0.0]]), component=component)[0][0, 1]) for d in ds
    ]
    assert_monotone(ds, corrs, direction="non_increasing", label=f"corr_vs_D_{component}")


def test_multi_site_correlation_matrix_units_and_validation():
    _ensure_version(2)
    d_km = np.array([[0.0, 5.0], [5.0, 0.0]])
    rn_km, c_km = itu1853.multi_site_correlation_matrix(d_km, component="rain")
    rn_m, c_m = itu1853.multi_site_correlation_matrix(d_km * 1000.0 * u.m, component="rain")
    np.testing.assert_allclose(rn_km, rn_m, atol=1e-12)
    np.testing.assert_allclose(c_km, c_m, atol=1e-12)

    # 0x0 and extreme large finite distances.
    rn0, c0 = itu1853.multi_site_correlation_matrix(np.zeros((0, 0)), component="rain")
    assert rn0.shape == (0, 0) and c0.shape == (0, 0)
    rn_far, _ = itu1853.multi_site_correlation_matrix(np.array([[0.0, 1e6], [1e6, 0.0]]), component="rain")
    np.testing.assert_allclose(rn_far, np.eye(2), atol=1e-12)

    # Invalid inputs.
    with pytest.raises(ValueError):
        itu1853.multi_site_correlation_matrix(np.array([0.0, 1.0]))
    with pytest.raises(ValueError):
        itu1853.multi_site_correlation_matrix(np.zeros((2, 3)))
    with pytest.raises(ValueError):
        itu1853.multi_site_correlation_matrix(d_km, component="unknown")
    with pytest.raises(u.UnitConversionError):
        itu1853.multi_site_correlation_matrix(d_km * u.s, component="rain")


def test_multi_site_correlation_matrix_colocated_water_vapour():
    _ensure_version(2)
    # Co-located distinct sites produce rank-1 [[1, 1], [1, 1]] which is PSD, not strictly PD.
    with pytest.raises(np.linalg.LinAlgError):
        itu1853.multi_site_correlation_matrix(np.zeros((2, 2)), component="water_vapour", Ts=1)


@pytest.mark.xfail(
    reason=(
        "itu1853._ITU1853_2.multi_site_correlation_matrix yields denom=0.999912<1.0 for 'cloud' at Ts=1..60 "
        "(rounded P.1853-2 constants), so valid positive separations D<3.73 m give r_n>1 and LinAlgError."
    ),
    strict=True,
)
@pytest.mark.parametrize("ts", [1, 10, 60])
def test_multi_site_correlation_matrix_cloud_short_distance_pd(ts):
    _ensure_version(2)
    d_mat = np.array([[0.0, 0.001], [0.001, 0.0]])  # 1 m apart
    rn, c = itu1853.multi_site_correlation_matrix(d_mat, component="cloud", Ts=ts)
    assert_in_range(rn, 0.0, 1.0, atol=1e-12)
    np.testing.assert_allclose(c @ c.T, rn, atol=1e-12)


@pytest.mark.xfail(
    reason="itu1853._ITU1853_2.multi_site_correlation_matrix does not validate symmetry of D_km, breaking C @ C.T == R_n.",
    strict=True,
)
def test_multi_site_correlation_matrix_rejects_asymmetric_d():
    _ensure_version(2)
    d_asym = np.array([[0.0, 5.0], [50.0, 0.0]])
    with pytest.raises(ValueError):
        itu1853.multi_site_correlation_matrix(d_asym, component="rain")


@pytest.mark.xfail(
    reason="itu1853._ITU1853_2.multi_site_correlation_matrix does not reject NaN in D_km, returning NaN matrices.",
    strict=True,
)
def test_multi_site_correlation_matrix_rejects_nan_d():
    _ensure_version(2)
    d_nan = np.array([[0.0, np.nan], [np.nan, 0.0]])
    with pytest.raises(ValueError):
        itu1853.multi_site_correlation_matrix(d_nan, component="rain")


@pytest.mark.xfail(
    reason=(
        "itu1853._ITU1853_2.multi_site_correlation_matrix does not validate D_km >= 0 "
        "(raises LinAlgError instead of a descriptive ValueError)."
    ),
    strict=True,
)
def test_multi_site_correlation_matrix_rejects_negative_d():
    _ensure_version(2)
    d_neg = np.array([[0.0, -5.0], [-5.0, 0.0]])
    with pytest.raises(ValueError) as exc_info:
        itu1853.multi_site_correlation_matrix(d_neg, component="rain")
    assert not isinstance(exc_info.value, np.linalg.LinAlgError)


# ---------------------------------------------------------------------------
# scintillation_attenuation_synthesis (v0, v1, v2)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_scintillation_determinism(version):
    _ensure_version(version)
    itu1853.set_seed(2026)
    s1 = itu1853.scintillation_attenuation_synthesis(12, f_c=0.1, Ts=1)
    itu1853.set_seed(2026)
    s2 = itu1853.scintillation_attenuation_synthesis(12, f_c=0.1, Ts=1)
    assert s1.unit == u.dimensionless_unscaled
    assert len(s1) == 12
    assert_all_finite(s1, label=f"scint_v{version}")
    np.testing.assert_array_equal(s1.value, s2.value)


def test_scintillation_edges_and_units():
    _ensure_version(2)
    # SeedSequence input to set_seed and Ns=1.
    itu1853.set_seed(np.random.SeedSequence(99))
    a = itu1853.scintillation_attenuation_synthesis(1, f_c=0.1, Ts=1)
    itu1853.set_seed(np.random.SeedSequence(99))
    b = itu1853.scintillation_attenuation_synthesis(1, f_c=0.1, Ts=1)
    assert len(a) == 1
    np.testing.assert_array_equal(a.value, b.value)

    # Extreme valid cut-off frequencies and Astropy unit conversion.
    for fc in (1e-10, 1e10):
        itu1853.set_seed(5)
        assert_all_finite(itu1853.scintillation_attenuation_synthesis(6, f_c=fc, Ts=1), label=f"scint_fc_{fc}")
    itu1853.set_seed(5)
    f_ref = itu1853.scintillation_attenuation_synthesis(6, f_c=0.1, Ts=1)
    itu1853.set_seed(5)
    f_mhz = itu1853.scintillation_attenuation_synthesis(6, f_c=100.0 * u.mHz, Ts=1)
    itu1853.set_seed(5)
    f_khz = itu1853.scintillation_attenuation_synthesis(6, f_c=0.0001 * u.kHz, Ts=1)
    np.testing.assert_allclose(f_mhz.value, f_ref.value, rtol=1e-12)
    np.testing.assert_allclose(f_khz.value, f_ref.value, rtol=1e-12)

    for bad_fc in (0.0, -0.1, np.nan, np.inf):
        with pytest.raises(ValueError):
            itu1853.scintillation_attenuation_synthesis(5, f_c=bad_fc)
    with pytest.raises(u.UnitConversionError):
        itu1853.scintillation_attenuation_synthesis(5, f_c=1.0 * u.m)


# ---------------------------------------------------------------------------
# water_vapour_attenuation_synthesis (v2)
# ---------------------------------------------------------------------------


def test_water_vapour_attenuation_synthesis_fuzz_and_invariants():
    _ensure_version(2)
    rng = make_rng(185303)
    n_seq = rng.normal(0.0, 1.0, 20)

    for _ in range(15):
        lat = float(rng.uniform(-89.0, 89.0))
        lon = float(rng.uniform(-180.0, 180.0))
        f = float(rng.uniform(1.0, 100.0))
        el = float(rng.uniform(5.0, 90.0))
        hs = float(rng.uniform(0.0, 5.0))
        out = itu1853.water_vapour_attenuation_synthesis(lat, lon, f, el, 20, hs=hs, n=n_seq)
        assert out.unit == u.dB
        assert len(out) == 20
        assert_all_finite(out, label="wv_att")
        assert_non_negative(out, label="wv_att")

    # 22.235 GHz water vapour line >> 10 GHz.
    a22 = itu1853.water_vapour_attenuation_synthesis(40.0, -3.0, 22.235, 35.0, 20, n=n_seq).value.mean()
    a10 = itu1853.water_vapour_attenuation_synthesis(40.0, -3.0, 10.0, 35.0, 20, n=n_seq).value.mean()
    assert a22 > a10

    # Empty n, Ns=1, extreme spikes, poles, wrap-around, and units.
    assert len(itu1853.water_vapour_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 5, n=np.array([]))) == 0
    assert len(itu1853.water_vapour_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 1, n=np.array([0.0]))) == 1
    spike = itu1853.water_vapour_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 2, n=np.array([50.0, 500.0]))
    assert_all_finite(spike, label="wv_att_spike")
    assert_non_negative(spike, label="wv_att_spike")
    for pole in (-90.0, 90.0):
        np.testing.assert_allclose(
            itu1853.water_vapour_attenuation_synthesis(pole, 0.0, 20.0, 35.0, 20, n=n_seq).value,
            itu1853.water_vapour_attenuation_synthesis(pole, 180.0, 20.0, 35.0, 20, n=n_seq).value,
            rtol=1e-9,
        )
    ref = itu1853.water_vapour_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 20, hs=0.5, n=n_seq).value
    conv = itu1853.water_vapour_attenuation_synthesis(
        np.deg2rad(40.0) * u.rad,
        np.deg2rad(-3.0) * u.rad,
        20000.0 * u.MHz,
        np.deg2rad(35.0) * u.rad,
        20,
        hs=500.0 * u.m,
        n=n_seq,
    ).value
    np.testing.assert_allclose(conv, ref, rtol=1e-6)

    # Determinism with internal RNG (large Ts keeps transient tiny).
    itu1853.set_seed(314)
    d1 = itu1853.water_vapour_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 8, Ts=10000)
    itu1853.set_seed(314)
    d2 = itu1853.water_vapour_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 8, Ts=10000)
    np.testing.assert_array_equal(d1.value, d2.value)


@pytest.mark.xfail(
    reason=(
        "itu1853._ITU1853_2.water_vapour_attenuation_synthesis divides by sin(0)=0 at el=0 and returns NaN (lines 221-232)."
    ),
    strict=True,
)
def test_water_vapour_attenuation_synthesis_el_zero_finite():
    _ensure_version(2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out = itu1853.water_vapour_attenuation_synthesis(40.0, -3.0, 20.0, 0.0, 5, n=np.zeros(5))
    assert_all_finite(out, label="wv_att_el0")


# ---------------------------------------------------------------------------
# integrated_water_vapour_synthesis (v1, v2)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", V1_V2)
def test_integrated_water_vapour_synthesis_fuzz_and_determinism(version):
    _ensure_version(version)
    rng = make_rng(185304 + version)
    n_seq = rng.normal(0.0, 1.0, 20)

    for _ in range(10):
        lat = float(rng.uniform(-90.0, 90.0))
        lon = float(rng.uniform(-180.0, 180.0))
        out = itu1853.integrated_water_vapour_synthesis(lat, lon, 20, n=n_seq)
        assert out.unit == u.kg / u.m**2
        assert len(out) == 20
        assert_all_finite(out, label=f"iwv_v{version}")
        assert_non_negative(out, label=f"iwv_v{version}")

    # Extreme spikes, empty n, Ns=1, poles, and unit conversion.
    spike = itu1853.integrated_water_vapour_synthesis(40.0, -3.0, 2, n=np.array([50.0, 500.0]))
    assert_all_finite(spike, label=f"iwv_spike_v{version}")
    assert_non_negative(spike, label=f"iwv_spike_v{version}")
    assert len(itu1853.integrated_water_vapour_synthesis(40.0, -3.0, 5, n=np.array([]))) == 0
    assert len(itu1853.integrated_water_vapour_synthesis(40.0, -3.0, 1, n=np.array([0.0]))) == 1
    np.testing.assert_allclose(
        itu1853.integrated_water_vapour_synthesis(40.0, -180.0, 20, n=n_seq).value,
        itu1853.integrated_water_vapour_synthesis(40.0, 180.0, 20, n=n_seq).value,
        rtol=1e-9,
    )
    np.testing.assert_allclose(
        itu1853.integrated_water_vapour_synthesis(np.deg2rad(40.0) * u.rad, np.deg2rad(-3.0) * u.rad, 20, n=n_seq).value,
        itu1853.integrated_water_vapour_synthesis(40.0, -3.0, 20, n=n_seq).value,
        rtol=1e-6,
    )

    # Determinism with internal RNG.
    itu1853.set_seed(271)
    d1 = itu1853.integrated_water_vapour_synthesis(40.0, -3.0, 6, Ts=10000)
    itu1853.set_seed(271)
    d2 = itu1853.integrated_water_vapour_synthesis(40.0, -3.0, 6, Ts=10000)
    np.testing.assert_array_equal(d1.value, d2.value)


# ---------------------------------------------------------------------------
# cloud_liquid_water_synthesis (v1, v2) and cloud_attenuation_synthesis (v2)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", V1_V2)
def test_cloud_liquid_water_synthesis_fuzz_and_determinism(version):
    _ensure_version(version)
    rng = make_rng(185305 + version)
    n_seq = rng.normal(0.0, 1.0, 20)

    for lat, lon in ((0.0, 0.0), (23.0, 10.0), (40.0, -3.0), (-90.0, 0.0), (90.0, 0.0)):
        out = itu1853.cloud_liquid_water_synthesis(lat, lon, 20, n=n_seq)
        assert out.unit == u.kg / u.m**2
        assert len(out) == 20
        assert_all_finite(out, label=f"clw_v{version}")
        assert_non_negative(out, label=f"clw_v{version}")

    # Positive spike yields positive finite CLW; empty n and Ns=1 work.
    spike = itu1853.cloud_liquid_water_synthesis(40.0, -3.0, 6, n=np.array([0.0, 10.0, 20.0, 40.0, -40.0, 0.0]))
    assert_all_finite(spike, label=f"clw_spike_v{version}")
    assert_non_negative(spike, label=f"clw_spike_v{version}")
    assert np.max(spike.value) > 0.0
    assert len(itu1853.cloud_liquid_water_synthesis(40.0, -3.0, 5, n=np.array([]))) == 0
    assert len(itu1853.cloud_liquid_water_synthesis(40.0, -3.0, 1, n=np.array([0.0]))) == 1

    # Determinism with internal RNG.
    itu1853.set_seed(555)
    d1 = itu1853.cloud_liquid_water_synthesis(0.0, 0.0, 6, Ts=10000)
    itu1853.set_seed(555)
    d2 = itu1853.cloud_liquid_water_synthesis(0.0, 0.0, 6, Ts=10000)
    np.testing.assert_array_equal(d1.value, d2.value)


@pytest.mark.xfail(
    reason=(
        "itu1853._ITU1853_1.cloud_liquid_water_synthesis does not clip sf(G_c)/Pcwl (line 698), yielding +inf on extreme n."
    ),
    strict=True,
)
def test_cloud_liquid_water_synthesis_v1_extreme_spike_finite():
    _ensure_version(1)
    out = itu1853.cloud_liquid_water_synthesis(40.0, -3.0, 2, n=np.array([1500.0, 2000.0]))
    assert_all_finite(out, label="clw_v1_huge")


def test_cloud_attenuation_synthesis_v2_fuzz_and_determinism():
    _ensure_version(2)
    rng = make_rng(185306)
    n_seq = rng.normal(0.0, 1.0, 20)

    for _ in range(15):
        lat = float(rng.uniform(-90.0, 90.0))
        lon = float(rng.uniform(-180.0, 180.0))
        f = float(rng.uniform(1.0, 200.0))
        el = float(rng.uniform(5.0, 90.0))
        out = itu1853.cloud_attenuation_synthesis(lat, lon, f, el, 20, n=n_seq)
        assert out.unit == u.dB
        assert len(out) == 20
        assert_all_finite(out, label="cloud_att")
        assert_non_negative(out, label="cloud_att")

    # Huge spike is clipped and finite in v2.
    huge = itu1853.cloud_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 2, n=np.array([1500.0, 2000.0]))
    assert_all_finite(huge, label="cloud_att_huge")
    assert np.max(huge.value) > 0.0

    # Unit conversion consistency.
    ref = itu1853.cloud_attenuation_synthesis(0.0, 0.0, 30.0, 40.0, 20, n=n_seq).value
    conv = itu1853.cloud_attenuation_synthesis(
        0.0 * u.deg, 0.0 * u.deg, 30000.0 * u.MHz, np.deg2rad(40.0) * u.rad, 20, n=n_seq
    ).value
    np.testing.assert_allclose(conv, ref, rtol=1e-6)

    # Determinism with internal RNG.
    itu1853.set_seed(666)
    d1 = itu1853.cloud_attenuation_synthesis(0.0, 0.0, 20.0, 35.0, 6, Ts=10000)
    itu1853.set_seed(666)
    d2 = itu1853.cloud_attenuation_synthesis(0.0, 0.0, 20.0, 35.0, 6, Ts=10000)
    np.testing.assert_array_equal(d1.value, d2.value)


@pytest.mark.xfail(
    reason=(
        "itu1853._ITU1853_2.cloud_attenuation_synthesis divides by sin(0)=0 at el=0, "
        "returning +inf on positive exceedance (line 333)."
    ),
    strict=True,
)
def test_cloud_attenuation_synthesis_el_zero_finite():
    _ensure_version(2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out = itu1853.cloud_attenuation_synthesis(40.0, -3.0, 20.0, 0.0, 1, n=np.array([50.0]))
    assert_all_finite(out, label="cloud_att_el0")


# ---------------------------------------------------------------------------
# rain_attenuation_synthesis (v0, v1, v2) and terrestrial (v2)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_rain_attenuation_synthesis_fuzz_and_determinism(version):
    _ensure_version(version)
    rng = make_rng(185307 + version)
    n_seq = rng.normal(0.0, 1.0, 20)

    cases = [
        (40.0, -3.0, 20.0, 35.0, 0.5, 45.0),
        (40.0, -3.0, 20.0, 35.0, None, 45.0),
        (0.0, 10.0, 4.0, 5.0, 0.1, 0.0),
        (23.0, 10.0, 55.0, 90.0, 0.5, 90.0),
        (-90.0, 0.0, 20.0, 35.0, 2.8, 45.0),
        (40.0, -3.0, 20.0, 35.0, 10.0, 45.0),
    ]
    for lat, lon, f, el, hs, tau in cases:
        out = itu1853.rain_attenuation_synthesis(lat, lon, f, el, hs, 20, tau=tau, n=n_seq)
        assert out.unit == u.dB
        assert len(out) == 20
        assert_all_finite(out, label=f"rain_v{version}")
        assert_non_negative(out, label=f"rain_v{version}")

    # Positive spike yields positive finite attenuation; empty n and Ns=1 work.
    spike = itu1853.rain_attenuation_synthesis(0.0, 10.0, 20.0, 35.0, 0.1, 4, n=np.array([0.0, 50.0, 200.0, 0.0]))
    assert_all_finite(spike, label=f"rain_spike_v{version}")
    assert_non_negative(spike, label=f"rain_spike_v{version}")
    assert np.max(spike.value) > 0.0
    assert len(itu1853.rain_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 0.5, 5, n=np.array([]))) == 0
    assert len(itu1853.rain_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 0.5, 1, n=np.array([0.0]))) == 1

    # Astropy unit conversion consistency.
    ref = itu1853.rain_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 0.5, 20, tau=45.0, n=n_seq).value
    conv = itu1853.rain_attenuation_synthesis(
        np.deg2rad(40.0) * u.rad,
        np.deg2rad(-3.0) * u.rad,
        20000.0 * u.MHz,
        np.deg2rad(35.0) * u.rad,
        500.0 * u.m,
        20,
        tau=np.deg2rad(45.0) * u.rad,
        n=n_seq,
    ).value
    np.testing.assert_allclose(conv, ref, rtol=1e-6)

    # Determinism with internal RNG.
    itu1853.set_seed(777)
    d1 = itu1853.rain_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 0.5, 6, Ts=10000)
    itu1853.set_seed(777)
    d2 = itu1853.rain_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 0.5, 6, Ts=10000)
    np.testing.assert_array_equal(d1.value, d2.value)


@pytest.mark.xfail(
    reason=(
        "itu1853._ITU1853_1.rain_attenuation_synthesis (shared by v0 and v1) overflows exp() to +inf on extreme n (line 615)."
    ),
    strict=True,
)
@pytest.mark.parametrize("version", V0_V1)
def test_rain_attenuation_synthesis_v0_v1_extreme_spike_finite(version):
    _ensure_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out = itu1853.rain_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 0.5, 1, n=np.array([50000.0]))
    assert_all_finite(out, label=f"rain_v{version}_huge")


def test_terrestrial_rain_attenuation_synthesis_v2_fuzz_and_determinism():
    _ensure_version(2)
    rng = make_rng(185308)
    n_seq = rng.normal(0.0, 1.0, 20)

    cases = [
        (40.0, -3.0, 5.0, 20.0, 0.0, 45.0, None),
        (40.0, -3.0, 0.0, 20.0, 0.0, 45.0, None),
        (40.0, -3.0, 0.01, 1.0, 0.0, 0.0, None),
        (40.0, -3.0, 60.0, 100.0, 45.0, 90.0, None),
        (40.0, -3.0, 5.0, 20.0, 0.0, 45.0, 0.0),
        (40.0, -3.0, 5.0, 20.0, 0.0, 45.0, 200.0),
        (-90.0, 0.0, 5.0, 20.0, 0.0, 45.0, None),
    ]
    for lat, lon, d, f, el, tau, r001 in cases:
        out = itu1853.terrestrial_rain_attenuation_synthesis(lat, lon, d, f, el, 20, tau=tau, R001=r001, n=n_seq)
        assert out.unit == u.dB
        assert len(out) == 20
        assert_all_finite(out, label="terr_rain")
        assert_non_negative(out, label="terr_rain")

    # Huge spike is clipped and finite; empty n and Ns=1 work.
    huge = itu1853.terrestrial_rain_attenuation_synthesis(40.0, -3.0, 5.0, 20.0, 0.0, 2, n=np.array([1500.0, 2000.0]))
    assert_all_finite(huge, label="terr_rain_huge")
    assert np.max(huge.value) > 0.0
    assert len(itu1853.terrestrial_rain_attenuation_synthesis(40.0, -3.0, 5.0, 20.0, 0.0, 5, n=np.array([]))) == 0
    assert len(itu1853.terrestrial_rain_attenuation_synthesis(40.0, -3.0, 5.0, 20.0, 0.0, 1, n=np.array([0.0]))) == 1

    # Astropy unit conversion consistency.
    ref = itu1853.terrestrial_rain_attenuation_synthesis(40.0, -3.0, 5.0, 20.0, 0.0, 20, tau=45.0, R001=36.0, n=n_seq).value
    conv = itu1853.terrestrial_rain_attenuation_synthesis(
        np.deg2rad(40.0) * u.rad,
        np.deg2rad(-3.0) * u.rad,
        5000.0 * u.m,
        20000.0 * u.MHz,
        0.0 * u.rad,
        20,
        tau=np.deg2rad(45.0) * u.rad,
        R001=(36.0 * u.mm / u.hr).to(u.m / u.s),
        n=n_seq,
    ).value
    np.testing.assert_allclose(conv, ref, rtol=1e-6)

    # Determinism with internal RNG.
    itu1853.set_seed(888)
    d1 = itu1853.terrestrial_rain_attenuation_synthesis(40.0, -3.0, 5.0, 20.0, 0.0, 6, Ts=10000)
    itu1853.set_seed(888)
    d2 = itu1853.terrestrial_rain_attenuation_synthesis(40.0, -3.0, 5.0, 20.0, 0.0, 6, Ts=10000)
    np.testing.assert_array_equal(d1.value, d2.value)


# ---------------------------------------------------------------------------
# total_attenuation_synthesis (v1, v2)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("version", V1_V2)
def test_total_attenuation_synthesis_contributions_and_determinism(version):
    _ensure_version(version)
    itu1853.set_seed(42)
    ag, ac, ar, as_, a_tot = itu1853.total_attenuation_synthesis(
        40.0, -3.0, 20.0, 35.0, 1.0, 1.2, Ns=6, Ts=1, return_contributions=True
    )
    for name, q in (("Ag", ag), ("Ac", ac), ("Ar", ar), ("As", as_), ("A", a_tot)):
        assert q.unit == u.dB
        assert len(q) == 6
        assert_all_finite(q, label=f"tot_v{version}_{name}")
    assert_non_negative(ag, label=f"tot_v{version}_Ag")
    assert_non_negative(ac, label=f"tot_v{version}_Ac")
    assert_non_negative(ar, label=f"tot_v{version}_Ar")
    np.testing.assert_allclose((ag + ac + ar + as_).value, a_tot.value, rtol=1e-12, atol=1e-12)

    if version == 2:
        itu1853.set_seed(42)
        a_only = itu1853.total_attenuation_synthesis(40.0, -3.0, 20.0, 35.0, 1.0, 1.2, Ns=6, Ts=1, return_contributions=False)
        np.testing.assert_array_equal(a_only.value, a_tot.value)


def test_total_attenuation_synthesis_v2_edges_and_downsampling():
    _ensure_version(2)
    itu1853.set_seed(99)
    ag, ac, ar, as_, a_tot = itu1853.total_attenuation_synthesis(
        40.0, -3.0, 20.0, 35.0, 1.0, 1.2, Ns=4, Ts=5, return_contributions=True
    )
    assert all(len(q) == 4 for q in (ag, ac, ar, as_, a_tot))
    np.testing.assert_allclose((ag + ac + ar + as_).value, a_tot.value, rtol=1e-12, atol=1e-12)

    # Ns=1 polar extreme valid call.
    itu1853.set_seed(100)
    a1 = itu1853.total_attenuation_synthesis(-90.0, 0.0, 20.0, 35.0, 1.0, 1.2, Ns=1, Ts=1)
    assert len(a1) == 1
    assert_all_finite(a1, label="tot_v2_south_pole")
