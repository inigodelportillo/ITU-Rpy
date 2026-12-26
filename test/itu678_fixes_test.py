import warnings

import numpy as np
import pytest
from astropy import units as u
from scipy.interpolate import RegularGridInterpolator

from itur.models import itu678
from itur.utils import dataset_dir, load_data


@pytest.fixture(autouse=True)
def _restore_itu678_version():
    prev = itu678.get_version()
    yield
    itu678.change_version(prev)


@pytest.mark.parametrize("version", [2, 3])
def test_exact_grid_nodes_match_map_all_finite(version):
    itu678.change_version(version)
    inst = itu678._ITU678_2_() if version == 2 else itu678._ITU678_3_()

    lats = load_data(dataset_dir / "678/v3_lat.npz")
    lons = load_data(dataset_dir / "678/v3_lon.npz")
    vals = load_data(dataset_dir / inst._climatic_ratio_file)

    # Exclude the two wrapped longitude guard columns (col 0 and col -1)
    unique_lats = lats[:, 1:-1]
    unique_lons = lons[:, 1:-1]
    unique_vals = vals[:, 1:-1]
    finite_mask = np.isfinite(unique_vals)

    rc = inst.climatic_ratio(unique_lats[finite_mask], unique_lons[finite_mask])
    assert np.all(np.isfinite(rc))
    np.testing.assert_allclose(rc, unique_vals[finite_mask], rtol=1e-12, atol=0.0)


def test_v2_coastal_nodes_and_edges_not_poisoned_by_nan():
    itu678.change_version(2)
    inst = itu678._ITU678_2_()
    p = 0.01
    sigma2_e = inst.variance_of_estimation(p)

    # Exact finite coastal nodes adjacent to NaN ocean/polar cells
    for lat, lon, expected_rc in (
        (44.75, 12.75, 0.17555282),
        (83.25, 281.75, 0.14149246),
    ):
        v = itu678.inter_annual_variability(p, lat, lon).value
        assert np.isfinite(v)
        np.testing.assert_allclose(v, (expected_rc * p) ** 2 + sigma2_e, rtol=1e-6)

    # Exact finite latitude edge between two finite nodes adjacent to NaN row
    lats = load_data(dataset_dir / "678/v3_lat.npz")
    lons = load_data(dataset_dir / "678/v3_lon.npz")
    vals = load_data(dataset_dir / "678/v2_climatic_ratio.npz")
    lat_1d = np.flipud(lats[:, 0])
    lon_1d = lons[0, :]
    vals_asc = np.flipud(vals)
    # Find a horizontal edge where row i has adjacent finite cells and row i+1 has NaN
    found_edge = False
    for i in range(len(lat_1d) - 1):
        fin_pair = np.isfinite(vals_asc[i, 1:-2]) & np.isfinite(vals_asc[i, 2:-1])
        nan_above = np.isnan(vals_asc[i + 1, 1:-2]) | np.isnan(vals_asc[i + 1, 2:-1])
        hits = np.flatnonzero(fin_pair & nan_above)
        if hits.size > 0:
            j = int(hits[0]) + 1
            mid_lon = 0.5 * (lon_1d[j] + lon_1d[j + 1])
            expected = 0.5 * (vals_asc[i, j] + vals_asc[i, j + 1])
            got = float(inst.climatic_ratio(lat_1d[i], mid_lon))
            assert np.isfinite(got)
            np.testing.assert_allclose(got, expected, rtol=1e-12)
            found_edge = True
            break
    assert found_edge

    # True ocean and polar cells in P.678-2 remain NaN
    for lat, lon in ((30.0, -40.0), (-80.0, 0.0), (90.0, 0.0), (-90.0, 0.0)):
        assert np.isnan(itu678.inter_annual_variability(p, lat, lon).value)
        assert np.isnan(itu678.risk_of_exceedance(p, p, lat, lon).value)


def test_v3_masked_bilinear_matches_regular_grid_interpolator():
    inst = itu678._ITU678_3_()
    lats = load_data(dataset_dir / "678/v3_lat.npz")
    lons = load_data(dataset_dir / "678/v3_lon.npz")
    vals = load_data(dataset_dir / "678/v3_climatic_ratio.npz")
    lats_1d = np.flipud(lats[:, 0])
    vals_asc = np.flipud(vals)
    south_pole = np.full((1, vals_asc.shape[1]), np.mean(vals_asc[0, 1:-1]))
    north_pole = np.full((1, vals_asc.shape[1]), np.mean(vals_asc[-1, 1:-1]))
    lats_pad = np.concatenate(([-90.0], lats_1d, [90.0]))
    vals_pad = np.vstack((south_pole, vals_asc, north_pole))
    ref_interp = RegularGridInterpolator((lats_pad, lons[0, :]), vals_pad, method="linear", bounds_error=False)

    rng = np.random.default_rng(42)
    q_lat = rng.uniform(-90.0, 90.0, size=200)
    q_lon = rng.uniform(-180.0, 360.0, size=200)
    expected = ref_interp(np.column_stack((q_lat, np.mod(q_lon, 360.0))))
    got = inst.climatic_ratio(q_lat, q_lon)
    np.testing.assert_allclose(got, expected, rtol=1e-13, atol=0.0)


@pytest.mark.parametrize("version", [2, 3])
@pytest.mark.parametrize("p", [5e-324, 1e-320, 1e-318])
def test_subnormal_p_risk_identity_and_limits(version, p):
    itu678.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r_eq = itu678.risk_of_exceedance(p, p, 40.0, -3.0)
        r_hi = itu678.risk_of_exceedance(p, 2.0 * p, 40.0, -3.0)
        r_lo = itu678.risk_of_exceedance(p, 0.0, 40.0, -3.0)

    assert r_eq.value == pytest.approx(50.0, abs=1e-12)
    assert r_hi.value == pytest.approx(0.0, abs=1e-12)
    assert r_lo.value == pytest.approx(100.0, abs=1e-12)
    # No spurious divide-by-zero or invalid-value warnings
    bad_warnings = [w for w in caught if "divide" in str(w.message).lower() or "invalid" in str(w.message).lower()]
    assert bad_warnings == []


@pytest.mark.parametrize("version", [2, 3])
def test_subnormal_p_preserves_nan_and_broadcasting(version):
    itu678.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        # Out-of-bounds latitude still yields NaN even when p is subnormal
        assert np.isnan(itu678.risk_of_exceedance(1e-320, 1e-320, 95.0, 0.0).value)
        if version == 2:
            # Ocean cell in P.678-2 still yields NaN
            assert np.isnan(itu678.risk_of_exceedance(1e-320, 1e-320, 30.0, -40.0).value)

        # Array broadcasting with subnormal p and mixed pr (including NaN)
        pr = np.array([0.0, 1e-320, 1e-319, np.nan])
        res = itu678.risk_of_exceedance(1e-320, pr, 40.0, -3.0).value
        assert res.shape == (4,)
        np.testing.assert_allclose(res[:3], [100.0, 50.0, 0.0], atol=1e-12)
        assert np.isnan(res[3])


@pytest.mark.parametrize("version", [2, 3])
@pytest.mark.parametrize("bad_pr", [-10.0, -0.01, 1.01, 10.0, np.inf, -np.inf])
def test_risk_out_of_domain_pr_rejected(version, bad_pr):
    itu678.change_version(version)
    with pytest.raises(ValueError, match="pr"):
        itu678.risk_of_exceedance(0.01, bad_pr, 40.0, -3.0)


@pytest.mark.parametrize("version", [2, 3])
def test_risk_pr_array_quantity_bounds_and_nan(version):
    itu678.change_version(version)
    inst = itu678._ITU678_2_() if version == 2 else itu678._ITU678_3_()

    # Invalid element inside array or Quantity percentage raises ValueError
    with pytest.raises(ValueError, match="pr"):
        itu678.risk_of_exceedance(0.01, [0.005, 1.05], 40.0, -3.0)
    with pytest.raises(ValueError, match="pr"):
        inst.risk_of_exceedance(0.01, np.array([0.01, -1e-6]), 40.0, -3.0)
    with pytest.raises(ValueError, match="pr"):
        itu678.risk_of_exceedance(0.01, 101.0 * u.pct, 40.0, -3.0)
    with pytest.raises(ValueError, match="pr"):
        itu678.risk_of_exceedance(0.01, -1.0 * u.pct, 40.0, -3.0)

    # Boundaries [0, 1] and NaN propagation remain valid
    r_bounds = itu678.risk_of_exceedance(0.01, [0.0, 0.01, 1.0, np.nan], 40.0, -3.0).value
    assert np.isfinite(r_bounds[0]) and r_bounds[0] > 50.0
    assert r_bounds[1] == pytest.approx(50.0, abs=1e-8)
    assert np.isfinite(r_bounds[2]) and r_bounds[2] < 50.0
    assert np.isnan(r_bounds[3])
    assert np.isnan(itu678.risk_of_exceedance(0.01, np.nan, 40.0, -3.0).value)
    assert np.isfinite(itu678.risk_of_exceedance(0.01, 0.0 * u.pct, 40.0, -3.0).value)
    assert np.isfinite(itu678.risk_of_exceedance(0.01, 100.0 * u.pct, 40.0, -3.0).value)
    assert itu678.risk_of_exceedance(0.01, np.array([]), 40.0, -3.0).value.shape == (0,)
