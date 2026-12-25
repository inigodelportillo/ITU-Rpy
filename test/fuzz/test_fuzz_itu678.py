"""Deterministic fuzz and invariant test suite for ITU-R P.678 (versions 2 and 3).

Covers both public functions (``inter_annual_variability`` and ``risk_of_exceedance``)
across P.678-2 and P.678-3, checking numerical stability, domain enforcement,
monotonicity, continuity, wrap-around/polar behavior, scalar-vs-array consistency,
Astropy unit conversions, and exactness on gridded digital map nodes.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest
from scipy.special import erfc

from itur.models import itu678
from itur.utils import dataset_dir, load_data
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

VERSIONS = [2, 3]
LAND_POINTS = [
    (40.4, -3.7),  # Madrid
    (51.5, -0.14),  # London
    (40.7, -74.0),  # New York
    (13.0, 25.0),  # Sahel
    (26.75, 30.75),  # Sahara max r_c cell (~6.17)
    (-33.9, 151.2),  # Sydney
]


def _load_maps() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    lats = load_data(dataset_dir / "678/v3_lat.npz")[:, 0]
    lons = load_data(dataset_dir / "678/v3_lon.npz")[0, :]
    v2_map = load_data(dataset_dir / "678/v2_climatic_ratio.npz")
    v3_map = load_data(dataset_dir / "678/v3_climatic_ratio.npz")
    return lats, lons, v2_map, v3_map


@pytest.mark.parametrize("version", VERSIONS)
def test_valid_domain_random_fuzz(version: int) -> None:
    """Random valid inputs produce finite (or documented NaN in v2), physically bounded outputs."""
    itu678.change_version(version)
    rng = make_rng(67800 + version)
    n = 1500
    p = 10.0 ** rng.uniform(-4.0, np.log10(0.02), size=n)
    pr = rng.uniform(0.0, 1.0, size=n)
    lat = rng.uniform(-90.0, 90.0, size=n)
    lon = rng.uniform(-180.0, 360.0, size=n)

    var = to_float_array(itu678.inter_annual_variability(p, lat, lon))
    risk = to_float_array(itu678.risk_of_exceedance(p, pr, lat, lon))
    risk_eq = to_float_array(itu678.risk_of_exceedance(p, p, lat, lon))

    assert not np.any(np.isinf(var)), f"Inf in variance (v{version})"
    assert not np.any(np.isinf(risk)), f"Inf in risk (v{version})"
    assert not np.any(np.isinf(risk_eq)), f"Inf in risk(pr=p) (v{version})"

    if version == 3:
        assert_all_finite(var, label="v3 var")
        assert_all_finite(risk, label="v3 risk")
        assert_all_finite(risk_eq, label="v3 risk(pr=p)")
    else:
        assert np.all(np.isnan(var) == np.isnan(risk)), "NaN mask mismatch between var and risk in v2"
        assert np.all(np.isnan(var) == np.isnan(risk_eq)), "NaN mask mismatch between var and risk(pr=p) in v2"

    fin = np.isfinite(var)
    assert np.sum(fin) > 100
    assert np.all(var[fin] > 0.0)
    assert_in_range(risk[fin], 0.0, 100.0, atol=0.0, label=f"v{version} risk")
    np.testing.assert_allclose(risk_eq[fin], 50.0, rtol=0.0, atol=1e-12)

    # Estimation variance alone is a strict lower bound on total variance (sigma_C^2 >= 0)
    inst = itu678._ITU678_3_() if version == 3 else itu678._ITU678_2_()
    sigma2_e = np.asarray(inst.variance_of_estimation(p[:100]), dtype=float)
    var_sub = var[:100]
    fin_sub = np.isfinite(var_sub)
    assert np.all(var_sub[fin_sub] >= sigma2_e[fin_sub])


@pytest.mark.parametrize(
    "version",
    [
        pytest.param(
            2,
            marks=pytest.mark.xfail(
                reason=(
                    "Confirmed bug in itu678.py:83-88,93: RegularGridInterpolator linear mode "
                    "multiplies zero-weighted NaN ocean neighbors by 0.0, returning NaN on "
                    "5132/65542 (7.83%) exact finite land grid nodes in P.678-2"
                ),
                strict=True,
            ),
        ),
        3,
    ],
)
def test_exact_grid_nodes_match_map_all_finite(version: int) -> None:
    """Every exact finite node in the climatic ratio map must return its exact finite variance."""
    itu678.change_version(version)
    lats, lons, v2_map, v3_map = _load_maps()
    rc_map = (v2_map if version == 2 else v3_map)[:, 1:-1]
    lon_grid, lat_grid = np.meshgrid(lons[1:-1], lats)
    finite_mask = np.isfinite(rc_map)

    p_val = 0.01
    out = to_float_array(itu678.inter_annual_variability(p_val, lat_grid[finite_mask], lon_grid[finite_mask]))
    inst = itu678._ITU678_2_() if version == 2 else itu678._ITU678_3_()
    expected = (rc_map[finite_mask] * p_val) ** 2 + float(inst.variance_of_estimation(p_val))

    assert_all_finite(out, label=f"v{version} exact finite grid nodes")
    np.testing.assert_allclose(out, expected, rtol=1e-12, atol=0.0)


@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu678.py:83-88,93: exact P.678-2 land nodes adjacent to NaN ocean cells "
        "return NaN due to IEEE-754 0.0 * NaN in RegularGridInterpolator(method='linear')"
    ),
    strict=True,
)
def test_v2_coastal_node_exact_lookup() -> None:
    """Minimal reproducer: exact finite P.678-2 coastal nodes must not return NaN."""
    itu678.change_version(2)
    # (44.75, 12.75) has r_c = 0.17555282 (Adriatic coast, Italy); east neighbor is NaN
    # (83.25, 281.75) has r_c = 0.14149246; north/east neighbors are NaN
    for lat, lon in [(44.75, 12.75), (83.25, 281.75)]:
        val = to_float_array(itu678.inter_annual_variability(0.01, lat, lon))
        assert np.isfinite(val), f"Exact finite P.678-2 node ({lat}, {lon}) returned {val!r}"


@pytest.mark.parametrize("version", VERSIONS)
def test_dense_p_sweep_continuity_and_monotonicity(version: int) -> None:
    """Dense log sweep of p in [1e-4, 0.02] is finite, smooth, and monotone."""
    itu678.change_version(version)
    ps = np.geomspace(1e-4, 0.02, 200)
    points = LAND_POINTS if version == 2 else [*LAND_POINTS, (30.0, -40.0), (-30.0, -140.0), (0.0, 0.0)]

    for lat, lon in points:
        var = to_float_array(itu678.inter_annual_variability(ps, lat, lon))
        assert_all_finite(var, label=f"v{version} var(p) at ({lat},{lon})")
        assert np.all(var > 0.0)
        assert_monotone(ps, var, direction="non_decreasing", atol=0.0, label=f"v{version} var(p) at ({lat},{lon})")
        assert_continuous(
            ps,
            var,
            abs_tol=1e-9,
            rel_tol=0.10,
            neighbor_ratio=5.0,
            neighbor_floor=1e-8,
            label=f"v{version} var(p) at ({lat},{lon})",
        )

    for pr in (0.0005, 0.001, 0.005, 0.01, 0.015):
        for lat, lon in [(40.4, -3.7), (26.75, 30.75)]:
            rk = to_float_array(itu678.risk_of_exceedance(ps, pr, lat, lon))
            assert_in_range(rk, 0.0, 100.0, label=f"v{version} risk(p) pr={pr}")
            assert_monotone(ps, rk, direction="non_decreasing", atol=1e-12, label=f"v{version} risk(p) pr={pr}")
            assert_continuous(
                ps,
                rk,
                abs_tol=15.0,
                rel_tol=0.0,
                neighbor_ratio=10.0,
                neighbor_floor=1.0,
                label=f"v{version} risk(p) pr={pr}",
            )


@pytest.mark.parametrize("version", VERSIONS)
def test_dense_pr_sweep_monotonicity_symmetry_identity(version: int) -> None:
    """Dense sweeps of pr check range, monotonicity, continuity, Annex 3 identity, and symmetry."""
    itu678.change_version(version)
    prs_wide = np.linspace(0.0, 1.0, 251)

    for p in (1e-4, 0.001, 0.01, 0.02):
        for lat, lon in [(40.4, -3.7), (26.75, 30.75)]:
            rk = to_float_array(itu678.risk_of_exceedance(p, prs_wide, lat, lon))
            assert_in_range(rk, 0.0, 100.0, label=f"v{version} risk(pr) p={p}")
            assert_monotone(prs_wide, rk, direction="non_increasing", atol=1e-12, label=f"v{version} risk(pr) p={p}")

            # Zoomed sweep around pr = p checks smoothness & exact symmetry about 50%
            var = float(to_float_array(itu678.inter_annual_variability(p, lat, lon)))
            sigma = np.sqrt(var)
            deltas = np.linspace(0.0, min(p, 3.0 * sigma), 60)
            rk_minus = to_float_array(itu678.risk_of_exceedance(p, p - deltas, lat, lon))
            rk_plus = to_float_array(itu678.risk_of_exceedance(p, p + deltas, lat, lon))
            assert_continuous(deltas, rk_plus, abs_tol=5.0, label=f"v{version} risk(p+d) p={p}")
            np.testing.assert_allclose(rk_minus + rk_plus, 100.0, rtol=0.0, atol=1e-11)
            np.testing.assert_allclose(rk_plus[0], 50.0, rtol=0.0, atol=1e-12)

            # Direct formula cross-check against Eq. (8): 0.5 * erfc((pr - p) / (sqrt(2) * sigma))
            expected = 50.0 * erfc((prs_wide - p) / (sigma * np.sqrt(2.0)))
            np.testing.assert_allclose(rk, expected, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("version", VERSIONS)
def test_variance_of_estimation_truncation_clamping_and_warnings(version: int) -> None:
    """Truncated Eq. (2)-(5) sum matches full sum and stays continuous across N-1 clamping."""
    itu678.change_version(version)
    inst = itu678._ITU678_2_() if version == 2 else itu678._ITU678_3_()

    a, dt, n_min, b1, b2 = 0.0265, 60.0, 525960, -0.0396, 0.286
    i_all = np.arange(0, n_min, dtype=float)

    for p in (1e-4, 1e-3, 0.01, 0.02, 0.5):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            v_est = float(inst.variance_of_estimation(p))
        b = b1 * np.log(p) + b2
        cu = np.exp(-a * np.abs(i_all * dt) ** b)
        c_full = 2.0 * np.sum(cu) - cu[0]
        v_full = p * (1.0 - p) * c_full / n_min
        np.testing.assert_allclose(v_est, v_full, rtol=1e-10, atol=0.0)

    # Check continuity across p_crit where truncation index hits N - 1 (~0.046821)
    b_crit = np.log(30.0 / a) / np.log((n_min - 1) * dt)
    p_crit = float(np.exp((b_crit - b2) / b1))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert_boundary_jump_free(
            inst.variance_of_estimation,
            p_crit,
            eps=5e-4,
            abs_tol=1e-6,
            rel_tol=0.05,
            label=f"v{version} variance_of_estimation max_i clamp",
        )

    # Exact warning boundary at [1e-4, 0.02]
    for p_ok in (1e-4, 0.02):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            inst.variance_of_estimation(p_ok)
            assert len(caught) == 0, f"Unexpected warning at boundary p={p_ok}"
    for p_out in (np.nextafter(1e-4, 0.0), np.nextafter(0.02, 1.0)):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            inst.variance_of_estimation(p_out)
            assert len(caught) == 1
            assert f"P.678-{version}" in str(caught[0].message)


def test_v2_v3_estimation_variance_identical_and_shared_land_close() -> None:
    """P.678-2 and P.678-3 share identical sigma_E^2(p) and agree closely on shared land nodes."""
    inst2 = itu678._ITU678_2_()
    inst3 = itu678._ITU678_3_()
    for p in (1e-4, 5e-4, 1e-3, 5e-3, 0.01, 0.02):
        assert inst2.variance_of_estimation(p) == inst3.variance_of_estimation(p)

    lats, lons, v2_map, v3_map = _load_maps()
    lon_grid, lat_grid = np.meshgrid(lons[1:-1], lats)
    itu678.change_version(2)
    out2 = to_float_array(itu678.inter_annual_variability(0.01, lat_grid, lon_grid))
    itu678.change_version(3)
    out3 = to_float_array(itu678.inter_annual_variability(0.01, lat_grid, lon_grid))

    both = np.isfinite(out2) & np.isfinite(out3)
    assert np.sum(both) > 60000
    rel_diff = np.abs(out2[both] - out3[both]) / np.maximum(out3[both], 1e-30)
    assert float(np.max(rel_diff)) < 5e-4
    assert np.all(np.isfinite(v3_map))
    assert np.any(np.isnan(v2_map))


@pytest.mark.parametrize("version", VERSIONS)
def test_lat_lon_wrap_around_and_polar_continuity(version: int) -> None:
    """Longitude wrap-around is exact and continuous; v3 polar guard rows are continuous."""
    itu678.change_version(version)
    lats_test = np.linspace(-89.0, 89.0, 179)

    v_0 = to_float_array(itu678.inter_annual_variability(0.01, lats_test, 0.0))
    v_360 = to_float_array(itu678.inter_annual_variability(0.01, lats_test, 360.0))
    v_m360 = to_float_array(itu678.inter_annual_variability(0.01, lats_test, -360.0))
    v_720 = to_float_array(itu678.inter_annual_variability(0.01, lats_test, 720.0))
    np.testing.assert_allclose(v_0, v_360, rtol=0.0, atol=0.0, equal_nan=True)
    np.testing.assert_allclose(v_0, v_m360, rtol=0.0, atol=0.0, equal_nan=True)
    np.testing.assert_allclose(v_0, v_720, rtol=0.0, atol=0.0, equal_nan=True)

    v_m180 = to_float_array(itu678.inter_annual_variability(0.01, lats_test, -180.0))
    v_p180 = to_float_array(itu678.inter_annual_variability(0.01, lats_test, 180.0))
    np.testing.assert_allclose(v_m180, v_p180, rtol=0.0, atol=0.0, equal_nan=True)

    v_neg = to_float_array(itu678.inter_annual_variability(0.01, lats_test, -0.25))
    v_pos = to_float_array(itu678.inter_annual_variability(0.01, lats_test, 359.75))
    np.testing.assert_allclose(v_neg, v_pos, rtol=0.0, atol=0.0, equal_nan=True)

    # Continuity across +/- eps around 0/360 and -180/180
    eps = 1e-4
    a = to_float_array(itu678.inter_annual_variability(0.01, lats_test, -eps))
    b = to_float_array(itu678.inter_annual_variability(0.01, lats_test, eps))
    assert np.array_equal(np.isfinite(a), np.isfinite(b))
    fin = np.isfinite(a)
    if np.any(fin):
        assert float(np.max(np.abs(a[fin] - b[fin]))) < 1e-6

    # Tiny negative longitude (-1e-16 -> mod 360 == 360.0) matches lon=0.0
    assert_scalar_matches_array(
        itu678.inter_annual_variability(0.01, 40.0, -1e-16),
        itu678.inter_annual_variability(0.01, 40.0, np.array([0.0, 10.0])),
        index=0,
        rtol=1e-12,
        atol=0.0,
        label=f"v{version} lon=-1e-16 wrap",
    )

    # Out-of-bounds |lat| > 90 returns NaN
    for lat_oob in (-90.0001, 90.0001, -120.0, 120.0):
        assert np.isnan(to_float_array(itu678.inter_annual_variability(0.01, lat_oob, 0.0)))
        assert np.isnan(to_float_array(itu678.risk_of_exceedance(0.01, 0.01, lat_oob, 0.0)))

    if version == 3:
        # Polar guard rows at +/- 89.75 and azimuthal constancy at +/- 90.0
        lons_pole = np.linspace(-180.0, 180.0, 73)
        for pole in (-90.0, 90.0):
            vals_pole = to_float_array(itu678.inter_annual_variability(0.01, pole, lons_pole))
            assert_all_finite(vals_pole, label=f"v3 pole {pole}")
            assert float(np.ptp(vals_pole)) == 0.0
        for edge in (-89.75, 89.75):
            assert_boundary_jump_free(
                lambda la: itu678.inter_annual_variability(0.01, la, 0.0),
                edge,
                eps=1e-4,
                abs_tol=1e-7,
                rel_tol=1e-3,
                label=f"v3 polar guard boundary {edge}",
            )
    else:
        for pole in (-90.0, -89.75, 89.75, 90.0):
            assert np.isnan(to_float_array(itu678.inter_annual_variability(0.01, pole, 0.0)))


def test_v3_spatial_sweep_continuity() -> None:
    """Dense meridian and parallel sweeps in P.678-3 stay finite, positive, and smooth."""
    itu678.change_version(3)
    lats_sweep = np.linspace(-90.0, 90.0, 721)
    lons_sweep = np.linspace(-180.0, 360.0, 1081)

    for lon in (-74.0, 0.0, 139.7):
        var = to_float_array(itu678.inter_annual_variability(0.01, lats_sweep, lon))
        assert_all_finite(var, label=f"v3 meridian lon={lon}")
        assert np.all(var > 0.0)
        assert_continuous(
            lats_sweep,
            var,
            abs_tol=5e-4,
            rel_tol=0.6,
            neighbor_ratio=15.0,
            neighbor_floor=1e-5,
            label=f"v3 meridian lon={lon}",
        )

    for lat in (-33.9, 0.0, 40.4):
        var = to_float_array(itu678.inter_annual_variability(0.01, lat, lons_sweep))
        assert_all_finite(var, label=f"v3 parallel lat={lat}")
        assert np.all(var > 0.0)
        assert_continuous(
            lons_sweep,
            var,
            abs_tol=5e-4,
            rel_tol=0.6,
            neighbor_ratio=15.0,
            neighbor_floor=1e-5,
            label=f"v3 parallel lat={lat}",
        )


@pytest.mark.parametrize("version", VERSIONS)
def test_scalar_vs_array_broadcasting_and_nan_isolation(version: int) -> None:
    """Scalar calls match vectorized/broadcasted calls; NaN entries stay isolated."""
    itu678.change_version(version)
    ps = np.array([0.0005, 0.002, 0.01])
    prs = np.array([0.001, 0.002, 0.015])
    lats = np.array([40.4, 51.5, 40.7])
    lons = np.array([-3.7, -0.14, -74.0])

    var_vec = itu678.inter_annual_variability(ps, lats, lons)
    rk_vec = itu678.risk_of_exceedance(ps, prs, lats, lons)
    assert var_vec.shape == (3,)
    assert rk_vec.shape == (3,)

    for i in range(3):
        assert_scalar_matches_array(
            itu678.inter_annual_variability(float(ps[i]), float(lats[i]), float(lons[i])),
            var_vec,
            index=i,
            rtol=1e-12,
            atol=0.0,
            label=f"v{version} var scalar vs array[{i}]",
        )
        assert_scalar_matches_array(
            itu678.risk_of_exceedance(float(ps[i]), float(prs[i]), float(lats[i]), float(lons[i])),
            rk_vec,
            index=i,
            rtol=1e-12,
            atol=0.0,
            label=f"v{version} risk scalar vs array[{i}]",
        )

    # 2D broadcast: p (2,1) vs lat (1,3)
    p2d = np.array([[0.001], [0.01]])
    lat2d = np.array([[40.4, 51.5, 40.7]])
    var_2d = itu678.inter_annual_variability(p2d, lat2d, -3.7)
    rk_2d = itu678.risk_of_exceedance(p2d, 0.005, lat2d, -3.7)
    assert var_2d.shape == (2, 3)
    assert rk_2d.shape == (2, 3)
    assert_scalar_matches_array(
        itu678.inter_annual_variability(0.01, 51.5, -3.7),
        var_2d,
        index=(1, 1),
        rtol=1e-12,
        atol=0.0,
    )

    # Lists, tuples, 0-d arrays, and empty arrays
    assert itu678.inter_annual_variability([0.001, 0.01], 40.4, -3.7).shape == (2,)
    assert itu678.inter_annual_variability((0.001, 0.01), 40.4, -3.7).shape == (2,)
    assert itu678.risk_of_exceedance(0.01, [0.005, 0.01], 40.4, -3.7).shape == (2,)
    assert itu678.inter_annual_variability(np.array(0.01), 40.4, -3.7).shape == ()
    assert itu678.inter_annual_variability(np.array([]), 40.4, -3.7).shape == (0,)
    assert itu678.risk_of_exceedance(0.01, np.array([]), 40.4, -3.7).shape == (0,)

    # Float32 dtype (input quantization introduces ~1e-6 relative delta in var)
    v_ref = float(to_float_array(itu678.inter_annual_variability(0.01, 40.4, -3.7)))
    v_f32 = float(to_float_array(itu678.inter_annual_variability(np.float32(0.01), np.float32(40.4), np.float32(-3.7))))
    np.testing.assert_allclose(v_f32, v_ref, rtol=1e-5)

    # NaN in p or pr array stays isolated
    var_nan = to_float_array(itu678.inter_annual_variability([np.nan, 0.01], 40.4, -3.7))
    assert np.isnan(var_nan[0]) and np.isfinite(var_nan[1])
    rk_nan = to_float_array(itu678.risk_of_exceedance(0.01, [np.nan, 0.01], 40.4, -3.7))
    assert np.isnan(rk_nan[0]) and rk_nan[1] == pytest.approx(50.0, abs=1e-12)


@pytest.mark.parametrize("version", VERSIONS)
def test_astropy_unit_conversions(version: int) -> None:
    """Astropy units convert cleanly for valid dimensions and reject incompatible units."""
    itu678.change_version(version)
    v_ref = itu678.inter_annual_variability(0.01, 40.0, -3.0)
    r_ref = itu678.risk_of_exceedance(0.01, 0.005, 40.0, -3.0)

    assert v_ref.unit == u.dimensionless_unscaled
    assert r_ref.unit == u.pct

    v_pct = itu678.inter_annual_variability(1.0 * u.pct, 40.0 * u.deg, -3.0 * u.deg)
    v_rad = itu678.inter_annual_variability(
        0.01 * u.dimensionless_unscaled,
        np.deg2rad(40.0) * u.rad,
        np.deg2rad(-3.0) * u.rad,
    )
    v_arc = itu678.inter_annual_variability(0.01, 2400.0 * u.arcmin, -180.0 * u.arcmin)
    np.testing.assert_allclose(v_pct.value, v_ref.value, rtol=1e-12)
    np.testing.assert_allclose(v_rad.value, v_ref.value, rtol=1e-12)
    np.testing.assert_allclose(v_arc.value, v_ref.value, rtol=1e-12)

    r_pct = itu678.risk_of_exceedance(1.0 * u.pct, 0.5 * u.pct, 40.0 * u.deg, 357.0 * u.deg)
    np.testing.assert_allclose(r_pct.value, r_ref.value, rtol=1e-12)

    # Incompatible units raise UnitConversionError
    with pytest.raises(u.UnitConversionError):
        itu678.inter_annual_variability(0.01 * u.m, 40.0, -3.0)
    with pytest.raises(u.UnitConversionError):
        itu678.risk_of_exceedance(0.01, 0.01 * u.m, 40.0, -3.0)
    with pytest.raises(u.UnitConversionError):
        itu678.inter_annual_variability(0.01, 40.0 * u.m, -3.0)
    with pytest.raises(u.UnitConversionError):
        itu678.inter_annual_variability(0.01, 40.0, -3.0 * u.m)

    # 100% converts to 1.0 and is rejected as out of domain (0, 1)
    with pytest.raises(ValueError, match="outside the valid domain"):
        itu678.inter_annual_variability(100.0 * u.pct, 40.0, -3.0)


@pytest.mark.parametrize("version", VERSIONS)
def test_invalid_inputs_and_version_validation(version: int) -> None:
    """Invalid p values, complex types, non-finite coords, and bad versions behave consistently."""
    itu678.change_version(version)
    inst = itu678._ITU678_2_() if version == 2 else itu678._ITU678_3_()

    for bad_p in (0.0, -0.0, -1e-12, 1.0, 1.0 + 1e-15, 1.5, np.inf, -np.inf, True, False):
        with pytest.raises(ValueError, match="outside the valid domain"):
            itu678.inter_annual_variability(bad_p, 40.0, -3.0)
        with pytest.raises(ValueError, match="outside the valid domain"):
            itu678.risk_of_exceedance(bad_p, 0.01, 40.0, -3.0)
        assert bad_p not in inst._variance_of_estimation_cache

    with pytest.raises(TypeError):
        itu678.inter_annual_variability(0.01 + 0j, 40.0, -3.0)

    # Non-finite coordinates return NaN without crashing
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for lat, lon in [(np.nan, 0.0), (40.0, np.nan), (np.inf, 0.0), (40.0, np.inf), (40.0, -np.inf)]:
            assert np.isnan(to_float_array(itu678.inter_annual_variability(0.01, lat, lon)))
            assert np.isnan(to_float_array(itu678.risk_of_exceedance(0.01, 0.01, lat, lon)))

    # Largest float64 strictly below 1.0 remains finite and satisfies pr=p -> 50%
    p_hi = float(np.nextafter(1.0, 0.0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert np.isfinite(to_float_array(itu678.inter_annual_variability(p_hi, 40.0, -3.0)))
        assert float(to_float_array(itu678.risk_of_exceedance(p_hi, p_hi, 40.0, -3.0))) == pytest.approx(50.0, abs=1e-12)

    for bad_ver in (0, 1, 4, -1, 2.5, "3", None, True, False):
        with pytest.raises(ValueError, match="not implemented"):
            itu678.change_version(bad_ver)  # type: ignore[arg-type]


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu678.py:98-132,232-233: subnormal positive p (e.g. 1e-320) passes "
        "(0, 1) validation, underflows sigma^2 to 0.0, and causes 0.0 / 0.0 = NaN in "
        "risk_of_exceedance(p, p, lat, lon) instead of the Annex 3 identity 50%"
    ),
    strict=True,
)
def test_subnormal_p_risk_identity_underflow(version: int) -> None:
    """When p is accepted inside (0, 1) and pr == p, Annex 3 identity requires risk == 50%."""
    itu678.change_version(version)
    p = 1e-320
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rk = float(to_float_array(itu678.risk_of_exceedance(p, p, 40.0, -3.0)))
    assert np.isfinite(rk) and rk == pytest.approx(50.0, abs=1e-12)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.xfail(
    reason=(
        "Confirmed bug in itu678.py:227-233,382-399: risk_of_exceedance documents pr as a "
        "fraction in [0, 1] but performs no domain validation, silently accepting pr < 0, "
        "pr > 1, and +/-inf (inconsistent with p validation)"
    ),
    strict=True,
)
def test_risk_out_of_domain_pr_rejected(version: int) -> None:
    """Out-of-domain pr outside [0, 1] should raise ValueError, consistent with p."""
    itu678.change_version(version)
    for bad_pr in (-10.0, -0.01, 1.01, 10.0, np.inf, -np.inf):
        with pytest.raises(ValueError):
            itu678.risk_of_exceedance(0.01, bad_pr, 40.0, -3.0)
