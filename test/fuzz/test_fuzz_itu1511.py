"""Deterministic fuzz and invariant test suite for ITU-R P.1511 (versions 0, 1, 2, 3).

Covers both public functions belonging to ``itu1511``:
  - ``topographic_altitude`` (km above mean sea level)
  - ``wgs84_geoid_undulation`` (km, EGM2008 geoid undulation; P.1511-2+ only)

Version tests are grouped via a module-scoped ``version`` fixture ordered
``(3, 2, 1, 0)`` so each version's digital maps (including the 1/12-deg
Earth2014 and EGM2008 grids with ~9.36M points each) are loaded at most once.

Confirmed bugs and data/interpolation anomalies are encoded with
``@pytest.mark.xfail(..., strict=True)`` so CI stays green while strictly
tracking every detected issue.
"""

from __future__ import annotations

import warnings
from typing import Any

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu1511
from itur.utils import dataset_dir, load_data
from itur.versioning import VersionContext
from test.fuzz.fuzz_utils import (
    assert_all_finite,
    assert_continuous,
    assert_in_range,
    assert_scalar_matches_array,
    make_rng,
    to_float_array,
)

# Order versions so each version loads its own grid strictly once and v2 reuses
# OS page cache warmed by v3; tiny v0/v1 grids run last.
VERSIONS = (3, 2, 1, 0)
ALL_V_FNS = {
    3: ("topographic_altitude", "wgs84_geoid_undulation"),
    2: ("topographic_altitude", "wgs84_geoid_undulation"),
    1: ("topographic_altitude",),
    0: ("topographic_altitude",),
}

# Official ITU-R P.1511-3 CSV reference points (from test/test_data/1511/).
P1511_3_TOPO_REF = (
    (0.0, 0.0, 0.0),
    (0.0, -179.5, 0.0),
    (0.0, 179.5, 0.0),
    (89.5, -179.5, 0.0),
    (89.5, 179.5, 0.0),
    (-89.5, -179.5, 2.92493359375),
    (-89.5, 179.5, 2.9271171875),
    (51.0, 10.0, 0.334367187500004),
    (-51.0, -10.0, 0.0),
    (51.5, -0.14, 0.031382983999998997),
    (41.9, 12.49, 0.046122988010001496),
    (33.94, 18.43, 0.0),
    (3.133, 101.7, 0.0512514559528945),
    (28.717, 77.3, 0.209383698952704),
    (9.05, 38.7, 2.5398618775),
)

P1511_3_EGM_REF = (
    (0.0, 0.0, 0.0172),
    (0.0, -179.5, 0.021),
    (0.0, 179.5, 0.0217),
    (89.5, -179.5, 0.013699999999999999),
    (89.5, 179.5, 0.013699999999999999),
    (-89.5, -179.5, -0.0303),
    (-89.5, 179.5, -0.0303),
    (51.0, 10.0, 0.047),
    (-51.0, -10.0, 0.0269),
    (51.5, -0.14, 0.046068),
    (41.9, 12.49, 0.048387729408),
    (33.94, 18.43, 0.027480010706944),
    (3.133, 101.7, -0.0030005076841215497),
    (28.717, 77.3, -0.0525176511895552),
    (9.05, 38.7, -0.00685034880000006),
)


@pytest.fixture(scope="module", autouse=True)
def _restore_global_version():
    """Preserve global ITU-R P.1511 version after this module finishes."""
    with VersionContext(itu1511, itu1511.get_version()):
        yield


@pytest.fixture(scope="module")
def raw_grid_samples() -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Extract small deterministic samples of exact interior grid points once."""
    rng = make_rng(20261511)
    samples: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}

    v1_lat = load_data(dataset_dir / "1511/v1_lat.npz")
    v1_lon = load_data(dataset_dir / "1511/v1_lon.npz")
    v1_topo = load_data(dataset_dir / "1511/v1_topo_0dot5.npz")
    r1 = rng.integers(2, v1_topo.shape[0] - 2, size=60)
    c1 = rng.integers(2, v1_topo.shape[1] - 2, size=60)
    samples["v1_topo"] = (v1_lat[r1, c1].copy(), v1_lon[r1, c1].copy(), v1_topo[r1, c1].copy())
    del v1_lat, v1_lon, v1_topo

    v2_topo = load_data(dataset_dir / "1511/v2_topo.npz")
    lat2 = np.linspace(90.0 + 1.5 / 12.0, -90.0 - 1.5 / 12.0, v2_topo.shape[0])
    lon2 = np.linspace(-180.0 - 1.5 / 12.0, 180.0 + 1.5 / 12.0, v2_topo.shape[1])
    r2 = rng.integers(2, v2_topo.shape[0] - 2, size=60)
    c2 = rng.integers(2, v2_topo.shape[1] - 2, size=60)
    samples["v2_topo"] = (lat2[r2].copy(), lon2[c2].copy(), (v2_topo[r2, c2] / 1000.0).copy())
    del v2_topo

    v2_egm = load_data(dataset_dir / "1511/v2_egm2008.npz")
    lat_e = np.linspace(90.0 + 2.0 / 12.0, -90.0 - 2.0 / 12.0, v2_egm.shape[0])
    lon_e = np.linspace(-180.0 - 2.0 / 12.0, 180.0 + 2.0 / 12.0, v2_egm.shape[1])
    re = rng.integers(2, v2_egm.shape[0] - 2, size=60)
    ce = rng.integers(2, v2_egm.shape[1] - 2, size=60)
    samples["v2_egm"] = (lat_e[re].copy(), lon_e[ce].copy(), (v2_egm[re, ce] / 1000.0).copy())
    del v2_egm

    return samples


@pytest.fixture(scope="module", params=VERSIONS, ids=lambda v: f"v{v}")
def version(request: pytest.FixtureRequest) -> int:
    """Activate each ITU-R P.1511 version once per module."""
    ver = int(request.param)
    if itu1511.get_version() != ver:
        itu1511.change_version(ver)
    return ver


def _call(fn_name: str, lat: Any, lon: Any) -> u.Quantity:
    return getattr(itu1511, fn_name)(lat, lon)


# ---------------------------------------------------------------------------
# 1. Raw digital map grid inspection
# ---------------------------------------------------------------------------


def test_raw_v1_grid_integrity() -> None:
    """Inspect v1/v0 0.5-deg coordinate and topography grids for finiteness and padding."""
    v1_lat = load_data(dataset_dir / "1511/v1_lat.npz")
    v1_lon = load_data(dataset_dir / "1511/v1_lon.npz")
    v1_topo = load_data(dataset_dir / "1511/v1_topo_0dot5.npz")

    assert v1_lat.shape == (363, 723)
    assert v1_lon.shape == (363, 723)
    assert v1_topo.shape == (363, 723)
    assert_all_finite(v1_lat, label="v1_lat")
    assert_all_finite(v1_lon, label="v1_lon")
    assert_all_finite(v1_topo, label="v1_topo_0dot5")

    # Coordinate spacing and padding extents
    np.testing.assert_allclose(v1_lat[:, 0], np.linspace(90.5, -90.5, 363), atol=1e-12)
    np.testing.assert_allclose(v1_lon[0, :], np.linspace(-0.5, 360.5, 723), atol=1e-12)

    # Periodic longitude wrap padding
    np.testing.assert_array_equal(v1_topo[:, 0], v1_topo[:, -3])
    np.testing.assert_array_equal(v1_topo[:, 1], v1_topo[:, -2])
    np.testing.assert_array_equal(v1_topo[:, 2], v1_topo[:, -1])

    # Exact antipodal pole padding (excluding duplicate endpoint column -2)
    np.testing.assert_array_equal(v1_topo[0, 1:-2], np.roll(v1_topo[2, 1:-2], 360))
    np.testing.assert_array_equal(v1_topo[-1, 1:-2], np.roll(v1_topo[-3, 1:-2], 360))

    # North Pole row is constant 0.0 km (Arctic Ocean); range matches raw map
    assert float(np.ptp(v1_topo[1, :])) == 0.0
    assert float(v1_topo[1, 0]) == 0.0
    assert np.isclose(float(np.max(v1_topo)), 6.01, atol=1e-12)
    assert np.isclose(float(np.min(v1_topo)), -0.009, atol=1e-12)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Data anomaly: raw 1511/v1_topo_0dot5.npz contains 1292 negative coastal entries down to "
        "-0.009 km (-9 m), e.g. at (83.0, 335.5) and (-19.5, 149.0), while the Dead Sea basin is "
        "strictly positive (+0.079 km at (31.5, 35.5))."
    ),
)
def test_raw_v1_topo_non_negative() -> None:
    v1_topo = load_data(dataset_dir / "1511/v1_topo_0dot5.npz")
    assert float(np.min(v1_topo)) >= 0.0


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Data anomaly: raw 1511/v1_topo_0dot5.npz row -2 (lat=-90.0 deg, South Pole) is not "
        "longitude-invariant; it contains 10 unique values spanning 2.783..2.851 km (68.0 m)."
    ),
)
def test_raw_v1_south_pole_constant() -> None:
    v1_topo = load_data(dataset_dir / "1511/v1_topo_0dot5.npz")
    assert float(np.ptp(v1_topo[-2, :])) == 0.0


def test_raw_v2_topo_grid_integrity() -> None:
    """Inspect v2/v3 1/12-deg pixel-registered Earth2014 grid for finiteness and padding."""
    v2_topo = load_data(dataset_dir / "1511/v2_topo.npz")
    assert v2_topo.shape == (2164, 4324)
    assert_all_finite(v2_topo, label="v2_topo")

    # 4-column periodic longitude wrap padding
    for k in range(4):
        np.testing.assert_array_equal(v2_topo[:, k], v2_topo[:, -4 + k])

    # Antipodal pole padding across pixel-registered North and South Poles
    np.testing.assert_array_equal(v2_topo[0, 2:-2], np.roll(v2_topo[3, 2:-2], 2160))
    np.testing.assert_array_equal(v2_topo[-1, 2:-2], np.roll(v2_topo[-4, 2:-2], 2160))
    np.testing.assert_array_equal(v2_topo[-2, 2:-2], np.roll(v2_topo[-3, 2:-2], 2160))

    # Arctic rows are all 0.0 m; global extrema reflect Dead Sea (-415 m) and Himalayas (6573 m)
    assert float(np.max(np.abs(v2_topo[:3, :]))) == 0.0
    assert float(np.min(v2_topo)) == -415.0
    assert float(np.max(v2_topo)) == 6573.0

    # Dead Sea depression check (31.54 N, 35.46 E) and open oceans == 0 m
    lat2 = np.linspace(90.0 + 1.5 / 12.0, -90.0 - 1.5 / 12.0, v2_topo.shape[0])
    lon2 = np.linspace(-180.0 - 1.5 / 12.0, 180.0 + 1.5 / 12.0, v2_topo.shape[1])
    assert v2_topo[int(np.argmin(np.abs(lat2 - 0.0))), int(np.argmin(np.abs(lon2 + 30.0)))] == 0.0
    assert v2_topo[int(np.argmin(np.abs(lat2 - 0.0))), int(np.argmin(np.abs(lon2 + 150.0)))] == 0.0
    assert v2_topo[int(np.argmin(np.abs(lat2 - 31.5417))), int(np.argmin(np.abs(lon2 - 35.4583)))] == -415.0


def test_raw_v2_egm2008_grid_integrity() -> None:
    """Inspect v2/v3 1/12-deg gridline-registered EGM2008 grid for finiteness and padding."""
    v2_egm = load_data(dataset_dir / "1511/v2_egm2008.npz")
    assert v2_egm.shape == (2165, 4325)
    assert_all_finite(v2_egm, label="v2_egm2008")

    # 5-column periodic longitude wrap padding
    for k in range(5):
        np.testing.assert_array_equal(v2_egm[:, k], v2_egm[:, -5 + k])

    # Antipodal pole padding (excluding duplicate endpoint column -3)
    np.testing.assert_array_equal(v2_egm[0, 2:-3], np.roll(v2_egm[4, 2:-3], 2160))
    np.testing.assert_array_equal(v2_egm[1, 2:-3], np.roll(v2_egm[3, 2:-3], 2160))
    np.testing.assert_array_equal(v2_egm[-2, 2:-3], np.roll(v2_egm[-4, 2:-3], 2160))
    np.testing.assert_array_equal(v2_egm[-1, 2:-3], np.roll(v2_egm[-5, 2:-3], 2160))

    # Exact poles are longitude-invariant constants
    assert float(np.ptp(v2_egm[2, 2:-2])) == 0.0
    assert np.isclose(float(v2_egm[2, 2]), 14.9, atol=1e-12)
    assert float(np.ptp(v2_egm[-3, 2:-2])) == 0.0
    assert np.isclose(float(v2_egm[-3, 2]), -30.1, atol=1e-12)

    # Physical range (~+-100 m per P.1511-2/-3 Annex 1 §2.2)
    assert np.isclose(float(np.min(v2_egm)), -106.9, atol=1e-12)
    assert np.isclose(float(np.max(v2_egm)), 85.7, atol=1e-12)


# ---------------------------------------------------------------------------
# 2. Versioned global fuzzing, gates, reference vectors & grid reproduction
# ---------------------------------------------------------------------------


def test_wgs84_geoid_undulation_version_gate(version: int) -> None:
    if version < 2:
        with pytest.raises(NotImplementedError, match="1511-2"):
            itu1511.wgs84_geoid_undulation(0.0, 0.0)
    else:
        out = itu1511.wgs84_geoid_undulation(0.0, 0.0)
        assert isinstance(out, u.Quantity)
        assert out.unit == u.km
        assert np.isclose(float(out.value), 0.0172, atol=1e-12)


def test_global_grid_and_random_fuzz_finite_bounds(version: int) -> None:
    lats = np.linspace(-90.0, 90.0, 37)
    lons = np.linspace(-180.0, 180.0, 73)
    lat_g, lon_g = np.meshgrid(lats, lons, indexing="ij")

    rng = make_rng(20261511 + version)
    r_lat = rng.uniform(-90.0, 90.0, size=500)
    r_lon = rng.uniform(-360.0, 720.0, size=500)

    for fn_name in ALL_V_FNS[version]:
        lo_bound, hi_bound = (-0.5, 7.0) if fn_name == "topographic_altitude" else (-0.12, 0.10)
        out_g = _call(fn_name, lat_g, lon_g)
        assert isinstance(out_g, u.Quantity)
        assert out_g.unit == u.km
        assert out_g.shape == lat_g.shape
        assert_in_range(out_g, lo_bound, hi_bound, label=f"v{version} {fn_name} grid")

        out_r = _call(fn_name, r_lat, r_lon)
        assert isinstance(out_r, u.Quantity)
        assert out_r.unit == u.km
        assert out_r.shape == r_lat.shape
        assert_in_range(out_r, lo_bound, hi_bound, label=f"v{version} {fn_name} rng")


def test_official_csv_reference_vectors(version: int) -> None:
    if version < 2:
        pytest.skip("P.1511-3 CSV reference vectors apply to v2/v3 only.")
    lats = np.array([row[0] for row in P1511_3_TOPO_REF])
    lons = np.array([row[1] for row in P1511_3_TOPO_REF])
    exp_topo = np.array([row[2] for row in P1511_3_TOPO_REF])
    got_topo = to_float_array(itu1511.topographic_altitude(lats, lons))
    np.testing.assert_allclose(got_topo, exp_topo, rtol=1e-9, atol=1e-9)

    lats_e = np.array([row[0] for row in P1511_3_EGM_REF])
    lons_e = np.array([row[1] for row in P1511_3_EGM_REF])
    exp_egm = np.array([row[2] for row in P1511_3_EGM_REF])
    got_egm = to_float_array(itu1511.wgs84_geoid_undulation(lats_e, lons_e))
    np.testing.assert_allclose(got_egm, exp_egm, rtol=1e-9, atol=1e-9)


def test_exact_grid_point_reproduction(
    version: int,
    raw_grid_samples: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
) -> None:
    topo_key = "v2_topo" if version >= 2 else "v1_topo"
    lats, lons, expected = raw_grid_samples[topo_key]
    got = to_float_array(itu1511.topographic_altitude(lats, lons))
    np.testing.assert_allclose(got, expected, rtol=0.0, atol=1e-12)

    if version >= 2:
        lats_e, lons_e, expected_e = raw_grid_samples["v2_egm"]
        got_e = to_float_array(itu1511.wgs84_geoid_undulation(lats_e, lons_e))
        np.testing.assert_allclose(got_e, expected_e, rtol=0.0, atol=1e-12)


# ---------------------------------------------------------------------------
# 3. Wrap-around, seam continuity, grid-cell boundaries & poles
# ---------------------------------------------------------------------------


def test_longitude_wraparound_and_seam_continuity(version: int) -> None:
    lats = np.array([-89.9, -45.0, 0.0, 31.5, 45.0, 89.9])
    lons = np.array([-180.0, -120.3, -1e-12, 0.0, 45.7, 179.99999, 180.0])
    lat_g, lon_g = np.meshgrid(lats, lons, indexing="ij")
    seam_lats = np.linspace(-89.9, 89.9, 360)

    for fn_name in ALL_V_FNS[version]:
        ref = to_float_array(_call(fn_name, lat_g, lon_g))
        for shift in (-720.0, -360.0, 360.0, 720.0):
            shifted = to_float_array(_call(fn_name, lat_g, lon_g + shift))
            np.testing.assert_allclose(shifted, ref, rtol=0.0, atol=1e-12)

        # -180 == +180, 0 == 360, -1e-16 == 0, -0.0 == +0.0
        np.testing.assert_allclose(
            to_float_array(_call(fn_name, lats, -180.0)),
            to_float_array(_call(fn_name, lats, 180.0)),
            rtol=0.0,
            atol=1e-12,
        )
        np.testing.assert_allclose(
            to_float_array(_call(fn_name, lats, 0.0)),
            to_float_array(_call(fn_name, lats, 360.0)),
            rtol=0.0,
            atol=1e-12,
        )
        np.testing.assert_allclose(
            to_float_array(_call(fn_name, lats, -1e-16)),
            to_float_array(_call(fn_name, lats, 0.0)),
            rtol=0.0,
            atol=1e-12,
        )
        np.testing.assert_allclose(
            to_float_array(_call(fn_name, lats, -0.0)),
            to_float_array(_call(fn_name, lats, 0.0)),
            rtol=0.0,
            atol=1e-12,
        )

        # Large finite longitudes wrap without error
        assert_all_finite(_call(fn_name, 40.0, np.array([-1e6, 1e6, 1e9])), label=f"v{version} {fn_name} big lon")

        # Continuous across prime meridian (0 deg) and antimeridian (180 deg)
        max_tol = 1e-3 if fn_name == "topographic_altitude" else 1e-5
        eps = 1e-4
        for seam in (0.0, 180.0):
            vl = to_float_array(_call(fn_name, seam_lats, seam - eps))
            vm = to_float_array(_call(fn_name, seam_lats, seam))
            vr = to_float_array(_call(fn_name, seam_lats, seam + eps))
            max_jump = float(np.max(np.maximum(np.abs(vm - vl), np.abs(vr - vm))))
            assert max_jump < max_tol, f"v{version} {fn_name} seam={seam} max_jump={max_jump:.3e} km"


def test_grid_cell_boundary_continuity(version: int) -> None:
    """Verify bicubic interpolation has no jumps across native grid cell lines."""
    eps = 1e-5
    if version >= 2:
        step = 1.0 / 12.0
        lat_bs = np.linspace(-89.95833333333333, 89.95833333333333, 180)
        lon_bs = np.arange(-180.0 + 0.5 * step, 180.0, 2.0)
    else:
        lat_bs = np.arange(-89.5, 90.0, 1.0)
        lon_bs = np.arange(0.0, 360.0, 2.0)

    for fn_name in ALL_V_FNS[version]:
        lat_pts = np.stack([lat_bs - eps, lat_bs, lat_bs + eps], axis=1)
        lat_vals = to_float_array(_call(fn_name, lat_pts, 12.34))
        assert_all_finite(lat_vals, label=f"v{version} {fn_name} lat boundaries")
        assert float(np.max(np.ptp(lat_vals, axis=1))) < 1e-3

        lon_pts = np.stack([lon_bs - eps, lon_bs, lon_bs + eps], axis=1)
        lon_vals = to_float_array(_call(fn_name, 40.123, lon_pts))
        assert_all_finite(lon_vals, label=f"v{version} {fn_name} lon boundaries")
        assert float(np.max(np.ptp(lon_vals, axis=1))) < 1e-3

    # Dense curve across the steep Andes coastal cliff must remain continuous
    lons_cliff = np.linspace(-71.0, -69.5, 500)
    vals_cliff = itu1511.topographic_altitude(-19.0, lons_cliff)
    assert_continuous(
        lons_cliff,
        vals_cliff,
        abs_tol=0.05,
        rel_tol=0.05,
        neighbor_ratio=5.0,
        label=f"v{version} Andes cliff",
    )


def test_north_pole_longitude_constancy_and_continuity(version: int) -> None:
    lons = np.linspace(-180.0, 180.0, 361)
    for fn_name in ALL_V_FNS[version]:
        vals = to_float_array(_call(fn_name, np.full_like(lons, 90.0), lons))
        assert float(np.ptp(vals)) == 0.0
        for lon0 in (0.0, 45.0, 123.4, -77.8):
            eps = 1e-4
            va = float(to_float_array(_call(fn_name, 90.0 - eps, lon0)))
            vp = float(to_float_array(_call(fn_name, 90.0, lon0)))
            vb = float(to_float_array(_call(fn_name, 90.0 - eps, lon0 + 180.0)))
            assert max(va, vp, vb) - min(va, vp, vb) < 1e-4


def test_south_pole_geoid_constancy_and_continuity(version: int) -> None:
    if version < 2:
        pytest.skip("wgs84_geoid_undulation requires P.1511-2 or later.")
    lons = np.linspace(-180.0, 180.0, 361)
    vals = to_float_array(itu1511.wgs84_geoid_undulation(np.full_like(lons, -90.0), lons))
    assert float(np.ptp(vals)) < 1e-12
    assert np.isclose(float(vals[0]), -0.0301, atol=1e-12)
    for lon0 in (0.0, 45.0, 123.4, -77.8):
        eps = 1e-4
        va = float(to_float_array(itu1511.wgs84_geoid_undulation(-90.0 + eps, lon0)))
        vp = float(to_float_array(itu1511.wgs84_geoid_undulation(-90.0, lon0)))
        vb = float(to_float_array(itu1511.wgs84_geoid_undulation(-90.0 + eps, lon0 + 180.0)))
        assert max(va, vp, vb) - min(va, vp, vb) < 1e-4


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bug/data anomaly: topographic_altitude(-90.0, lon) is not longitude-invariant at the "
        "South Pole. In v0/v1, raw v1_topo_0dot5.npz varies by 0.068 km (68.0 m) across lon; "
        "in v2/v3, bicubic interpolation over the pixel-registered Earth2014 grid varies by "
        "0.001625 km (1.625 m) across lon."
    ),
)
def test_south_pole_topo_longitude_invariance(version: int) -> None:
    lons = np.linspace(-180.0, 180.0, 361)
    vals = to_float_array(itu1511.topographic_altitude(np.full_like(lons, -90.0), lons))
    spread = float(np.ptp(vals))
    assert spread < 1e-5, f"v{version} South Pole spread={spread:.6f} km ({spread * 1000:.3f} m)"


# ---------------------------------------------------------------------------
# 4. Bicubic overshoot / ringing checks
# ---------------------------------------------------------------------------


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Unclamped P.1144 bicubic interpolation over steep coastlines causes severe negative "
        "altitudes over 0 m ocean cells: v0/v1 plunges to -0.1431 km (-143.1 m) at Scoresby Sund "
        "(70.75, 334.25) and -0.1584 km on the Andes coast; v2/v3 plunges to -0.1028 km "
        "(-102.8 m) at Scoresby Sund (70.1778, -27.2083) and -0.0666 km on the Andes coast."
    ),
)
def test_bicubic_coastal_ocean_no_deep_negative_ringing(version: int) -> None:
    if version >= 2:
        # Scoresby Sund fjord (0 m water between 1176-1449 m cliffs in v2_topo.npz)
        val = float(to_float_array(itu1511.topographic_altitude(70.17777777777778, -27.208333333333343)))
    else:
        # Scoresby Sund fjord cell center (0 km water between 0.9-1.6 km cliffs in v1_topo_0dot5.npz)
        val = float(to_float_array(itu1511.topographic_altitude(70.75, 334.25)))
    assert val >= -0.005, f"v{version} coastal ocean ringing: {val:.6f} km ({val * 1000:.2f} m)"


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Bicubic ringing overshoots below the raw Earth2014 global minimum (-0.415 km at the "
        "Dead Sea): interpolated altitude reaches -0.4665 km (-466.5 m, -51.5 m overshoot) near "
        "(31.54, 35.46)."
    ),
)
def test_bicubic_dead_sea_min_no_overshoot(version: int) -> None:
    if version < 2:
        pytest.skip("Dead Sea depression is only present in the v2/v3 Earth2014 grid.")
    lats = np.linspace(31.2, 31.8, 73)
    lons = np.linspace(35.3, 35.7, 49)
    lat_g, lon_g = np.meshgrid(lats, lons, indexing="ij")
    min_val = float(np.min(to_float_array(itu1511.topographic_altitude(lat_g, lon_g))))
    assert min_val >= -0.415, f"v{version} Dead Sea min={min_val:.6f} km (< -0.415 km)"


def test_bicubic_global_extrema_bounds(version: int) -> None:
    """Confirm slight overshoot at Everest / EGM2008 extrema stays tightly bounded."""
    if version < 2:
        pytest.skip("Applies to v2/v3 Earth2014 and EGM2008 grids.")
    # Everest neighborhood (raw max 6.573 km -> bicubic max ~6.573854 km, +0.85 m)
    lats_h = np.linspace(27.5, 28.0, 61)
    lons_h = np.linspace(87.9, 88.4, 61)
    gl, gn = np.meshgrid(lats_h, lons_h, indexing="ij")
    max_topo = float(np.max(to_float_array(itu1511.topographic_altitude(gl, gn))))
    assert 6.573 <= max_topo <= 6.575

    # EGM2008 extrema neighborhoods (raw [-106.9, 85.7] m -> overshoot < 0.2 m)
    lats_em = np.linspace(4.5, 5.0, 61)
    lons_em = np.linspace(78.5, 79.0, 61)
    gle, gne = np.meshgrid(lats_em, lons_em, indexing="ij")
    min_egm = float(np.min(to_float_array(itu1511.wgs84_geoid_undulation(gle, gne))))
    assert -0.1072 <= min_egm <= -0.1069

    lats_ex = np.linspace(-8.6, -8.1, 61)
    lons_ex = np.linspace(147.1, 147.6, 61)
    glx, gnx = np.meshgrid(lats_ex, lons_ex, indexing="ij")
    max_egm = float(np.max(to_float_array(itu1511.wgs84_geoid_undulation(glx, gnx))))
    assert 0.0857 <= max_egm <= 0.0860


# ---------------------------------------------------------------------------
# 5. Out-of-bounds, non-finite, None, scalar/array, broadcasting & units
# ---------------------------------------------------------------------------


def test_out_of_bounds_lat_and_nonfinite_inputs(version: int) -> None:
    for fn_name in ALL_V_FNS[version]:
        for bad_lat in (-1e9, -180.0, -91.0, -90.0001, 90.0001, 91.0, 180.0, 1e9, np.nan):
            val = to_float_array(_call(fn_name, bad_lat, 0.0))
            assert np.isnan(val).all(), f"v{version} {fn_name} lat={bad_lat!r} -> {val!r}"

        val_nan_lon = to_float_array(_call(fn_name, 40.0, np.nan))
        assert np.isnan(val_nan_lon).all()

        # Inf / -Inf return NaN (emitting RuntimeWarning from bicubic arithmetic / np.mod)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            for bad_val in (np.inf, -np.inf):
                assert np.isnan(to_float_array(_call(fn_name, bad_val, 0.0))).all()
                assert np.isnan(to_float_array(_call(fn_name, 40.0, bad_val))).all()
            mixed = to_float_array(_call(fn_name, np.array([0.0, 10.0, 91.0]), np.array([0.0, np.inf, 0.0])))
            assert np.isfinite(mixed[0]) and np.isnan(mixed[1]) and np.isnan(mixed[2])

        # None inputs raise TypeError
        with pytest.raises(TypeError):
            _call(fn_name, None, 0.0)
        with pytest.raises(TypeError):
            _call(fn_name, 0.0, None)


def test_scalar_array_broadcasting_and_dtypes(version: int) -> None:
    lats = np.array([28.717, 40.0, -22.5])
    lons = np.array([77.3, -3.0, 294.75])

    for fn_name in ALL_V_FNS[version]:
        arr_out = _call(fn_name, lats, lons)
        assert arr_out.unit == u.km
        assert arr_out.shape == (3,)
        for i in range(3):
            s_out = _call(fn_name, float(lats[i]), float(lons[i]))
            assert s_out.unit == u.km
            assert np.shape(s_out) == ()
            assert_scalar_matches_array(s_out, arr_out, index=i, label=f"v{version} {fn_name} i={i}")

        # Scalar/array broadcasting in both directions
        lon_out = _call(fn_name, 40.0, np.array([-3.0, 0.0, 3.0]))
        assert lon_out.shape == (3,)
        assert_scalar_matches_array(_call(fn_name, 40.0, 0.0), lon_out, index=1)

        lat_out = _call(fn_name, np.array([40.0, 41.0]), 0.0)
        assert lat_out.shape == (2,)
        assert_scalar_matches_array(_call(fn_name, 41.0, 0.0), lat_out, index=1)

        # 2D broadcast, 3D, 0D, list, tuple, empty
        out_bcast = _call(fn_name, np.array([[40.0], [41.0]]), np.array([[0.0, 1.0, 2.0]]))
        assert out_bcast.shape == (2, 3)
        assert_scalar_matches_array(_call(fn_name, 41.0, 2.0), out_bcast, index=(1, 2))

        out_3d = _call(fn_name, np.zeros((2, 2, 2)), np.zeros((2, 2, 2)))
        assert out_3d.shape == (2, 2, 2)

        assert np.shape(_call(fn_name, np.array(40.0), np.array(-3.0))) == ()
        assert np.shape(_call(fn_name, np.array([]), np.array([]))) == (0,)
        list_out = to_float_array(_call(fn_name, [40.0, 41.0], [-3.0, -2.0]))
        tuple_out = to_float_array(_call(fn_name, (40.0, 41.0), (-3.0, -2.0)))
        np.testing.assert_allclose(list_out, tuple_out, rtol=1e-12)

        # Singleton dimensions are squeezed by prepare_output_array
        assert _call(fn_name, np.array([[40.0, 41.0]]), np.array([[-3.0, -2.0]])).shape == (2,)
        assert _call(fn_name, np.array([[40.0]]), np.array([[-3.0]])).shape == ()
        assert _call(fn_name, np.array([40.0]), np.array([0.0])).shape == ()
        assert _call(fn_name, [40.0], [-3.0]).shape == ()

        # Incompatible shapes raise ValueError
        with pytest.raises(ValueError, match="shape mismatch"):
            _call(fn_name, np.array([40.0, 41.0]), np.array([0.0, 1.0, 2.0]))

        # Numeric dtype variants (int, float32, bool)
        ref = float(to_float_array(_call(fn_name, 40.0, -3.0)))
        f32 = float(to_float_array(_call(fn_name, np.float32(40.0), np.float32(-3.0))))
        assert np.isclose(f32, ref, rtol=1e-6, atol=1e-6)
        assert np.isclose(
            float(to_float_array(_call(fn_name, True, False))),
            float(to_float_array(_call(fn_name, 1.0, 0.0))),
            rtol=1e-12,
            atol=1e-12,
        )


def test_astropy_unit_conversions_and_invalid_units(version: int) -> None:
    for fn_name in ALL_V_FNS[version]:
        ref = float(to_float_array(_call(fn_name, 40.0, -3.0)))
        for la, lo in (
            (40.0 * u.deg, -3.0 * u.deg),
            (np.deg2rad(40.0) * u.rad, np.deg2rad(-3.0) * u.rad),
            (2400.0 * u.arcmin, -180.0 * u.arcmin),
            (144000.0 * u.arcsec, -10800.0 * u.arcsec),
            (40.0 * u.deg, (-3.0 / 15.0) * u.hourangle),
            (40.0 * u.deg, -3.0),
            (40.0, -3.0 * u.deg),
        ):
            got = float(to_float_array(_call(fn_name, la, lo)))
            assert np.isclose(got, ref, rtol=1e-6, atol=1e-6)

        # Mixed-unit array and list inputs
        mixed = to_float_array(_call(fn_name, [0.0 * u.deg, 45.0 * u.deg], [0.0 * u.deg, (np.pi / 2) * u.rad]))
        expected = to_float_array(_call(fn_name, np.array([0.0, 45.0]), np.array([0.0, 90.0])))
        np.testing.assert_allclose(mixed, expected, rtol=1e-9, atol=1e-9)

        # Incompatible units and string inputs raise
        for bad_la, bad_lo in (
            (40.0 * u.m, 0.0),
            (40.0, 10.0 * u.km),
            (40.0 * u.dimensionless_unscaled, 0.0),
        ):
            with pytest.raises(u.UnitConversionError):
                _call(fn_name, bad_la, bad_lo)

        with pytest.raises(ValueError, match="Latitude"):
            _call(fn_name, "40.0", 0.0)
        with pytest.raises(ValueError, match="Longitude"):
            _call(fn_name, 40.0, "0.0")


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Inconsistent complex input handling: complex latitude (40+10j) silently returns "
        "<Quantity nan km>, whereas complex longitude (10+5j) raises TypeError inside np.mod."
    ),
)
def test_complex_input_rejected_consistently(version: int) -> None:
    with pytest.raises(TypeError):
        itu1511.topographic_altitude(40.0 + 10j, 0.0)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "prepare_input_array converts np.ma.MaskedArray via np.atleast_2d, silently dropping "
        "the mask and returning a finite altitude for masked coordinates."
    ),
)
def test_masked_array_preserves_mask(version: int) -> None:
    lat_m = np.ma.array([40.0, 41.0], mask=[False, True])
    out = itu1511.topographic_altitude(lat_m, np.array([-3.0, -2.0]))
    assert np.ma.isMaskedArray(out) or np.isnan(float(to_float_array(out)[1]))


# ---------------------------------------------------------------------------
# 6. change_version validation (runs outside version fixture; no grid reloads)
# ---------------------------------------------------------------------------


def test_invalid_version_rejected() -> None:
    for bad in (-1, 4, 1.5, None, "3"):
        with pytest.raises(ValueError, match="not implemented"):
            itu1511.change_version(bad)  # type: ignore[arg-type]


@pytest.mark.xfail(
    strict=True,
    reason=(
        "__ITU1511.__init__ compares version with == without checking type, so bool and float "
        "values (True->1, False->0, 1.0->1, 3.0->3) are silently accepted."
    ),
)
def test_change_version_rejects_bool_and_float() -> None:
    orig = itu1511.get_version()
    try:
        for bad in (True, False, 1.0, 3.0):
            with pytest.raises((TypeError, ValueError)):
                itu1511.change_version(bad)  # type: ignore[arg-type]
    finally:
        itu1511.change_version(orig)
