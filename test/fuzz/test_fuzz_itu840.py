"""Deterministic fuzz and invariant tests for ITU-R P.840 (versions 1 through 9).

Covers all public model functions of ``itur.models.itu840``:
- ``specific_attenuation_coefficients``
- ``columnar_content_reduced_liquid``
- ``cloud_attenuation``
- ``cloud_attenuation_lognormal``
- ``lognormal_approximation_coefficient``

Every confirmed real defect in ``itur/models/itu840.py`` is tracked with
``@pytest.mark.xfail(strict=True)`` so CI stays green while alerting as soon
as a bug is fixed. Spec-faithful behavior (such as v1 constant 0.5 kg/m^2,
v2/v3 ``NotImplementedError`` for missing ITU maps, v9 four-corner
``PL <= 0.02`` zeroing, and legacy map artifacts) is verified directly and
documented in ``findings_itu840.md``.

Tests touching digital maps are ordered by version with ``_ensure_version`` so
each version's NPZ cache is loaded at most once.
"""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest
from scipy.stats import norm

from itur.models import itu840
from itur.utils import dataset_dir, load_data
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

ALL_VERSIONS = [1, 2, 3, 4, 5, 6, 7, 8, 9]
MAP_VERSIONS = [4, 5, 6, 7, 8, 9]
NO_MAP_VERSIONS = [2, 3]
NO_LOGNORMAL_VERSIONS = [1, 2, 3]
LEGACY_MAP_VERSIONS = [4, 5, 6, 7, 8]
DATA_DIR_840 = dataset_dir / "840"


def _ensure_version(version: int) -> None:
    """Switch to ``version`` only if needed so loaded NPZ caches stay warm."""
    if itu840.get_version() != version:
        itu840.change_version(version)
    assert itu840.get_version() == version


def _check_grid_version(version: int) -> None:
    """Run core spatial, probability, unit, and edge checks for one map version."""
    _ensure_version(version)
    rng = make_rng(84000 + version)

    # 1. Random global finiteness, non-negativity, and output units
    lats = rng.uniform(-90.0, 90.0, size=400)
    lons = rng.uniform(-360.0, 360.0, size=400)
    els = rng.uniform(5.0, 90.0, size=400)
    fs = rng.uniform(1.0, 200.0, size=400)
    ps = 10.0 ** rng.uniform(-1.0, 1.99, size=400)

    lred = itu840.columnar_content_reduced_liquid(lats, lons, 1.0)
    ca = itu840.cloud_attenuation(lats, lons, els, fs, 1.0)
    assert lred.unit == u.kg / u.m**2
    assert ca.unit == u.dB
    assert_non_negative(assert_all_finite(lred, label=f"v{version} Lred rand"), label=f"v{version} Lred")
    assert_non_negative(assert_all_finite(ca, label=f"v{version} ca rand"), label=f"v{version} ca")

    # Random p vector (scalar lat/lon) for lognormal attenuation
    caln = itu840.cloud_attenuation_lognormal(lats, lons, els, fs, ps)
    assert caln.unit == u.dB
    assert_non_negative(assert_all_finite(caln, label=f"v{version} caln rand"), label=f"v{version} caln")

    # Lognormal coefficients
    m, sigma, pclw = itu840.lognormal_approximation_coefficient(lats, lons)
    assert m.unit == u.dimensionless_unscaled
    assert sigma.unit == u.dimensionless_unscaled
    assert pclw.unit == u.dimensionless_unscaled
    pclw_arr = assert_all_finite(pclw, label=f"v{version} pclw rand")
    assert_non_negative(pclw_arr, label=f"v{version} pclw rand")
    sigma_arr = to_float_array(sigma)
    finite_sig = sigma_arr[np.isfinite(sigma_arr)]
    assert_non_negative(finite_sig, label=f"v{version} sigma finite")
    if version == 9:
        assert_in_range(pclw_arr, 0.0, 100.0, label="v9 pclw range")
    else:
        # Legacy ESA map (v4-v8) contains 82 cells with Pclw > 100% (max 126.9988%).
        assert_in_range(pclw_arr, 0.0, 127.0, label=f"v{version} pclw legacy range")

    # 2. Coarse full-globe grid check (no NaN Lred, including repaired row 1 in v4-v8)
    g_lat = np.linspace(-90.0, 90.0, 37)
    g_lon = np.linspace(0.0, 360.0, 73)
    lat_g, lon_g = np.meshgrid(g_lat, g_lon, indexing="ij")
    lred_g = itu840.columnar_content_reduced_liquid(lat_g, lon_g, 1.0)
    assert_non_negative(assert_all_finite(lred_g, label=f"v{version} Lred grid"), label=f"v{version} Lred grid")

    if version < 9:
        row1_lat = np.full(321, 88.875)
        row1_lon = np.linspace(0.0, 360.0, 321)
        row1_vals = itu840.columnar_content_reduced_liquid(row1_lat, row1_lon, 1.0)
        assert_non_negative(assert_all_finite(row1_vals, label=f"v{version} row1 repaired"), label=f"v{version} row1")

    # 3. Longitude wrap-around invariance
    wrap_pairs = [(0.0, 360.0), (-180.0, 180.0), (-70.0, 290.0), (-0.1, 359.9)]
    for lon_a, lon_b in wrap_pairs:
        la = float(itu840.columnar_content_reduced_liquid(40.0, lon_a, 1.0).value)
        lb = float(itu840.columnar_content_reduced_liquid(40.0, lon_b, 1.0).value)
        assert np.isclose(la, lb, rtol=1e-12, atol=1e-12), f"v{version} Lred wrap {lon_a} vs {lon_b}: {la} vs {lb}"

        ca_a = float(itu840.cloud_attenuation_lognormal(40.0, lon_a, 30.0, 20.0, 1.0).value)
        ca_b = float(itu840.cloud_attenuation_lognormal(40.0, lon_b, 30.0, 20.0, 1.0).value)
        assert np.isclose(ca_a, ca_b, rtol=1e-12, atol=1e-12), f"v{version} caln wrap {lon_a} vs {lon_b}"

    # 4. Pole constancy
    pole_lons = np.linspace(-180.0, 180.0, 37)
    sp_vals = assert_all_finite(
        itu840.columnar_content_reduced_liquid(np.full_like(pole_lons, -90.0), pole_lons, 1.0),
        label=f"v{version} south pole",
    )
    np_vals = assert_all_finite(
        itu840.columnar_content_reduced_liquid(np.full_like(pole_lons, 90.0), pole_lons, 1.0),
        label=f"v{version} north pole",
    )
    assert np.ptp(sp_vals) < 1e-12
    if version == 9:
        assert np.ptp(np_vals) < 1e-12
    else:
        # Legacy v4-v8 North Pole grid row has small (~1e-3 kg/m^2) longitude variation.
        assert np.ptp(np_vals) < 2e-3

    # 5. Monotonicity and continuity vs exceedance probability p
    p_lo = 0.01 if version == 9 else 0.1
    p_sweep = np.geomspace(p_lo, 99.0, 250)
    lred_p = itu840.columnar_content_reduced_liquid(40.0, -70.0, p_sweep)
    assert_monotone(p_sweep, lred_p, direction="non_increasing", atol=1e-9, label=f"v{version} Lred(p)")
    assert_continuous(p_sweep, lred_p, abs_tol=0.05, rel_tol=0.1, neighbor_ratio=5.0, label=f"v{version} Lred(p) cont")

    p_ln = np.geomspace(p_lo, 40.0, 200)
    caln_p = itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, p_ln)
    assert_monotone(p_ln, caln_p, direction="non_increasing", atol=1e-9, label=f"v{version} caln(p)")

    # 6. Monotonicity vs elevation angle el in [5, 90] and frequency f in [1, 200]
    el_sweep = np.linspace(5.0, 90.0, 120)
    assert_monotone(
        el_sweep,
        itu840.cloud_attenuation(40.0, -70.0, el_sweep, 20.0, 1.0),
        direction="non_increasing",
        atol=1e-9,
        label=f"v{version} ca(el)",
    )
    assert_monotone(
        el_sweep,
        itu840.cloud_attenuation_lognormal(40.0, -70.0, el_sweep, 20.0, 1.0),
        direction="non_increasing",
        atol=1e-9,
        label=f"v{version} caln(el)",
    )
    f_sweep = np.linspace(1.0, 200.0, 120)
    assert_monotone(
        f_sweep,
        itu840.cloud_attenuation(40.0, -70.0, 30.0, f_sweep, 1.0),
        direction="non_decreasing",
        atol=1e-9,
        label=f"v{version} ca(f)",
    )
    assert_monotone(
        f_sweep,
        itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, f_sweep, 1.0),
        direction="non_decreasing",
        atol=1e-9,
        label=f"v{version} caln(f)",
    )

    # 7. Scalar vs array consistency
    s_lred = itu840.columnar_content_reduced_liquid(40.0, -70.0, 1.0)
    a_lred = itu840.columnar_content_reduced_liquid([40.0, 45.0], [-70.0, -75.0], 1.0)
    assert_scalar_matches_array(s_lred, a_lred, index=0, label=f"v{version} Lred scalar/array")

    s_ca = itu840.cloud_attenuation(40.0, -70.0, 30.0, 20.0, 1.0)
    a_ca = itu840.cloud_attenuation([40.0, 45.0], [-70.0, -75.0], 30.0, 20.0, 1.0)
    assert_scalar_matches_array(s_ca, a_ca, index=0, label=f"v{version} ca scalar/array")

    s_caln = itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 1.0)
    a_caln = itu840.cloud_attenuation_lognormal([40.0, 45.0], [-70.0, -75.0], 30.0, 20.0, 1.0)
    assert_scalar_matches_array(s_caln, a_caln, index=0, label=f"v{version} caln scalar/array")

    # 8. Out-of-range coordinate / p / el handling
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(40.0, -70.0, 0.0).value))
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(40.0, -70.0, -1.0).value))
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(40.0, -70.0, np.nan).value))
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(40.0, -70.0, np.inf).value))
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(95.0, 0.0, 1.0).value))
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(np.nan, 0.0, 1.0).value))
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(40.0, np.nan, 1.0).value))
    assert np.isnan(float(itu840.cloud_attenuation_lognormal(95.0, 0.0, 30.0, 20.0, 1.0).value))
    assert np.isnan(float(itu840.cloud_attenuation_lognormal(40.0, np.inf, 30.0, 20.0, 1.0).value))
    assert np.isnan(float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 0.0).value))
    assert np.isnan(float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, -1.0).value))
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        assert np.isnan(float(itu840.cloud_attenuation(40.0, -70.0, 0.0, 20.0, 1.0).value))
        assert np.isnan(float(itu840.cloud_attenuation(40.0, -70.0, -10.0, 20.0, 1.0).value))
        assert np.isnan(float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 0.0, 20.0, 1.0).value))
        assert np.isnan(float(itu840.cloud_attenuation_lognormal(40.0, -70.0, -10.0, 20.0, 1.0).value))
    assert any(issubclass(w.category, RuntimeWarning) for w in rec)


# ---------------------------------------------------------------------------
# Version management & analytic / non-map versions (1, 2, 3)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bad_version", [0, 10, -1, 9.5, "9"])
def test_change_version_rejects_invalid(bad_version: object) -> None:
    """Invalid version identifiers must raise ValueError."""
    with pytest.raises(ValueError, match="not implemented"):
        itu840.change_version(bad_version)  # type: ignore[arg-type]


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_kl_valid_domain_properties(version: int) -> None:
    """Kl(f, T) is finite, positive, continuous, and monotone in f for valid inputs."""
    _ensure_version(version)
    fs = np.geomspace(0.01, 1000.0, 300)
    for temp in (-40.0, -20.0, 0.0, 20.0, 40.0):
        kl = itu840.specific_attenuation_coefficients(fs, temp)
        assert_non_negative(assert_all_finite(kl, label=f"v{version} Kl T={temp}"), label=f"v{version} Kl T={temp}")
        assert_monotone(fs, kl, direction="non_decreasing", atol=1e-9, label=f"v{version} Kl(f) T={temp}")
        assert_continuous(fs, kl, abs_tol=0.5, rel_tol=0.2, neighbor_ratio=5.0, label=f"v{version} Kl(f) T={temp}")

    # Scalar vs array consistency
    s_kl = itu840.specific_attenuation_coefficients(20.0, 0.0)
    a_kl = itu840.specific_attenuation_coefficients([20.0, 30.0], 0.0)
    assert_scalar_matches_array(s_kl, a_kl, index=0, label=f"v{version} Kl scalar/array")

    # Frequency bounds enforcement
    with pytest.raises(ValueError, match="strictly positive"):
        itu840.specific_attenuation_coefficients(0.0, 0.0)
    with pytest.raises(ValueError, match="strictly positive"):
        itu840.specific_attenuation_coefficients(-1.0, 0.0)
    with pytest.raises(ValueError, match="strictly positive"):
        itu840.specific_attenuation_coefficients([10.0, -1.0], 0.0)
    with pytest.raises(ValueError, match="1000 GHz"):
        itu840.specific_attenuation_coefficients(1000.01, 0.0)
    with pytest.raises(ValueError, match="1000 GHz"):
        itu840.specific_attenuation_coefficients(np.inf, 0.0)
    with pytest.raises(ValueError, match="strictly positive"):
        itu840.specific_attenuation_coefficients(-np.inf, 0.0)
    assert np.isnan(float(to_float_array(itu840.specific_attenuation_coefficients(np.nan, 0.0)).ravel()[0]))


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_astropy_unit_conversions_kl(version: int) -> None:
    """Kl(f, T) produces identical results under equivalent frequency/temperature units."""
    _ensure_version(version)
    ref = float(to_float_array(itu840.specific_attenuation_coefficients(20.0, 0.0)).ravel()[0])
    assert np.isclose(
        float(to_float_array(itu840.specific_attenuation_coefficients(20000.0 * u.MHz, 0.0 * u.deg_C)).ravel()[0]),
        ref,
        rtol=1e-12,
    )
    assert np.isclose(
        float(to_float_array(itu840.specific_attenuation_coefficients(0.02 * u.THz, 273.15 * u.K)).ravel()[0]),
        ref,
        rtol=1e-12,
    )
    assert np.isclose(
        float(to_float_array(itu840.specific_attenuation_coefficients(20.0 * u.GHz, 32.0 * u.imperial.deg_F)).ravel()[0]),
        ref,
        rtol=1e-12,
    )


def test_v1_constant_lred_and_no_lognormal() -> None:
    """P.840-1 returns constant 0.5 kg/m^2 for valid inputs and rejects lognormal calls."""
    _ensure_version(1)
    rng = make_rng(84001)
    lats = rng.uniform(-90.0, 90.0, size=100)
    lons = rng.uniform(-360.0, 360.0, size=100)
    lred = itu840.columnar_content_reduced_liquid(lats, lons, 1.0)
    assert lred.unit == u.kg / u.m**2
    assert np.allclose(to_float_array(lred), 0.5, atol=0.0)

    # Invalid inputs yield NaN
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(40.0, -70.0, 0.0).value))
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(40.0, -70.0, -1.0).value))
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(40.0, -70.0, np.nan).value))
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(40.0, -70.0, np.inf).value))
    assert np.isnan(float(itu840.columnar_content_reduced_liquid(95.0, 0.0, 1.0).value))

    # cloud_attenuation works both with default Lred=None and explicit Lred
    ca_def = itu840.cloud_attenuation(40.0, -70.0, 30.0, 20.0, 1.0)
    ca_exp = itu840.cloud_attenuation(40.0, -70.0, 30.0, 20.0, 1.0, Lred=0.5 * u.kg / u.m**2)
    assert np.isclose(float(ca_def.value), float(ca_exp.value), rtol=1e-12)

    with pytest.raises(NotImplementedError):
        itu840.lognormal_approximation_coefficient(40.0, -70.0)
    with pytest.raises(NotImplementedError):
        itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 1.0)


@pytest.mark.parametrize("version", NO_MAP_VERSIONS)
def test_v2_v3_missing_maps_and_explicit_lred(version: int) -> None:
    """P.840-2/-3 raise NotImplementedError for map calls but support explicit Lred."""
    _ensure_version(version)
    with pytest.raises(NotImplementedError):
        itu840.columnar_content_reduced_liquid(40.0, -70.0, 1.0)
    with pytest.raises(NotImplementedError):
        itu840.cloud_attenuation(40.0, -70.0, 30.0, 20.0, 1.0)
    with pytest.raises(NotImplementedError):
        itu840.lognormal_approximation_coefficient(40.0, -70.0)
    with pytest.raises(NotImplementedError):
        itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 1.0)

    # Explicit Lred succeeds with unit conversions
    ca_ref = float(itu840.cloud_attenuation(40.0, -70.0, 30.0, 20.0, 1.0, Lred=1.0).value)
    ca_g = float(itu840.cloud_attenuation(40.0, -70.0, 30.0, 20.0, 1.0, Lred=0.1 * u.g / u.cm**2).value)
    ca_u = float(
        itu840.cloud_attenuation(
            np.deg2rad(40.0) * u.rad,
            np.deg2rad(-70.0) * u.rad,
            np.deg2rad(30.0) * u.rad,
            20000.0 * u.MHz,
            1.0 * u.percent,
            Lred=1000.0 * u.g / u.m**2,
        ).value
    )
    assert ca_ref > 0.0
    assert np.isclose(ca_ref, ca_g, rtol=1e-12)
    assert np.isclose(ca_ref, ca_u, rtol=1e-12)


# ---------------------------------------------------------------------------
# Map versions ordered 9 -> 8 -> 7 -> 6 -> 5 -> 4 to keep NPZ caches warm
# ---------------------------------------------------------------------------


def test_v9_full_fuzz_and_spec_checks() -> None:
    """Comprehensive fuzz checks for P.840-9 including units, KL(f), and PL<=0.02 rule."""
    _check_grid_version(9)

    # Equivalent Astropy units across all map functions
    ref_lred = float(itu840.columnar_content_reduced_liquid(40.0, -70.0, 0.5).value)
    assert np.isclose(
        float(
            itu840.columnar_content_reduced_liquid(np.deg2rad(40.0) * u.rad, np.deg2rad(-70.0) * u.rad, 0.5 * u.percent).value
        ),
        ref_lred,
        rtol=1e-12,
    )
    assert np.isclose(
        float(itu840.columnar_content_reduced_liquid(40.0, -70.0, 0.005 * u.dimensionless_unscaled).value),
        ref_lred,
        rtol=1e-12,
    )
    ref_caln = float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 1.0).value)
    assert np.isclose(
        float(
            itu840.cloud_attenuation_lognormal(
                np.deg2rad(40.0) * u.rad,
                np.deg2rad(-70.0) * u.rad,
                np.deg2rad(30.0) * u.rad,
                20000.0 * u.MHz,
                1.0 * u.percent,
            ).value
        ),
        ref_caln,
        rtol=1e-12,
    )
    m_deg, s_deg, pl_deg = itu840.lognormal_approximation_coefficient(40.0, -70.0)
    m_rad, s_rad, pl_rad = itu840.lognormal_approximation_coefficient(np.deg2rad(40.0) * u.rad, np.deg2rad(-70.0) * u.rad)
    assert np.isclose(float(m_deg.value), float(m_rad.value), rtol=1e-12)
    assert np.isclose(float(s_deg.value), float(s_rad.value), rtol=1e-12)
    assert np.isclose(float(pl_deg.value), float(pl_rad.value), rtol=1e-12)

    # Empty arrays handled cleanly for all map functions
    assert itu840.columnar_content_reduced_liquid(np.array([]), np.array([]), 1.0).shape == (0,)
    assert itu840.cloud_attenuation(np.array([]), np.array([]), 30.0, 20.0, 1.0).shape == (0,)
    assert itu840.cloud_attenuation_lognormal(np.array([]), np.array([]), 30.0, 20.0, 1.0).shape == (0,)
    m_e, s_e, pl_e = itu840.lognormal_approximation_coefficient(np.array([]), np.array([]))
    assert m_e.shape == s_e.shape == pl_e.shape == (0,)

    # Broadcasting: 2D (lat, lon) + 1D p in Lred returns shape p.shape + lat.shape
    lat2 = np.array([[40.0, 41.0], [42.0, 43.0]])
    lon2 = np.array([[-70.0, -71.0], [-72.0, -73.0]])
    assert itu840.columnar_content_reduced_liquid(lat2, lon2, [1.0, 5.0]).shape == (2, 2, 2)

    # Rec. P.840-9 §3.3 NOTE: any surrounding corner with PL <= 0.02 zeroes Ac
    assert float(itu840.cloud_attenuation_lognormal(-69.75, 94.25, 30.0, 20.0, 0.01).value) > 0.0
    assert float(itu840.cloud_attenuation_lognormal(-69.875, 94.25, 30.0, 20.0, 0.01).value) == 0.0
    assert float(itu840.cloud_attenuation_lognormal(-70.0, 94.25, 30.0, 20.0, 0.01).value) == 0.0

    # v9 KL(f) within its documented 1..200 GHz range is positive, finite, and monotone
    kl9 = itu840._ITU840_9_.cloud_liquid_mass_absorption_coefficient
    fs_valid = np.linspace(0.5, 200.0, 400)
    vals = np.array([kl9(float(f)) for f in fs_valid])
    assert_non_negative(assert_all_finite(vals, label="v9 KL(f<=200)"), label="v9 KL(f<=200)")
    assert_monotone(fs_valid, vals, direction="non_decreasing", atol=1e-9, label="v9 KL(f<=200)")
    with pytest.raises(ValueError, match="strictly positive"):
        kl9(0.0)

    # p=0.01..100 boundary knot continuity on Lred(p)
    for knot in (0.1, 1.0, 10.0, 50.0, 95.0):
        assert_boundary_jump_free(
            lambda p_val: itu840.columnar_content_reduced_liquid(40.0, -70.0, p_val),
            knot,
            eps=1e-3,
            abs_tol=1e-3,
            rel_tol=0.02,
            label=f"v9 Lred knot p={knot}",
        )

    # Extrapolation warning outside [0.01%, 100%]
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        itu840.columnar_content_reduced_liquid(40.0, -70.0, 0.001)
    assert any(issubclass(w.category, RuntimeWarning) for w in rec)


def test_v9_raw_lred_monotonic_in_p() -> None:
    """Every cell in the 23 archived P.840-9 L(p) grids is non-increasing with p."""
    stems = [
        "001",
        "002",
        "003",
        "005",
        "01",
        "02",
        "03",
        "05",
        "1",
        "2",
        "3",
        "5",
        "10",
        "20",
        "30",
        "50",
        "60",
        "70",
        "80",
        "90",
        "95",
        "99",
        "100",
    ]
    prev = None
    for stem in stems:
        arr = load_data(DATA_DIR_840 / f"v9_l_{stem}.npz")
        assert np.all(np.isfinite(arr))
        assert np.all(arr >= 0.0)
        if prev is not None:
            assert np.all(arr <= prev + 1e-12), f"v9 L(p) increased at stem={stem}"
        prev = arr


def test_v9_pclw_clip_plateau_characterized() -> None:
    """Documented ratio=1e-12 clip in cloud_attenuation_lognormal plateaus ultra-low p."""
    _ensure_version(9)
    a_12 = float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 1e-12).value)
    a_15 = float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 1e-15).value)
    assert np.isclose(a_12, a_15, rtol=1e-12)
    assert a_12 > 10.0


@pytest.mark.xfail(
    reason="Bug: np.vectorize in __ITU840__.specific_attenuation_coefficients omits otypes, "
    "crashing on empty arrays with ValueError.",
    strict=True,
)
def test_bug_kl_empty_array_crashes() -> None:
    _ensure_version(9)
    res = itu840.specific_attenuation_coefficients(np.array([]), 0.0)
    assert np.asarray(res).shape == (0,)


@pytest.mark.xfail(
    reason="Bug: specific_attenuation_coefficients lacks validation for T <= -273.15 C; "
    "T=-273.15 produces div-by-zero/NaN (ZeroDivisionError on Python float).",
    strict=True,
)
def test_bug_kl_absolute_zero_unvalidated() -> None:
    _ensure_version(9)
    with pytest.raises(ValueError):
        itu840.specific_attenuation_coefficients(10.0, -273.15)


@pytest.mark.xfail(
    reason="Bug: specific_attenuation_coefficients returns negative values for unphysical "
    "temperatures (e.g. T=-300 C or T=1000 C) without raising ValueError or returning NaN.",
    strict=True,
)
@pytest.mark.parametrize("temp", [-300.0, 1000.0])
def test_bug_kl_negative_for_extreme_temperature_v9(temp: float) -> None:
    _ensure_version(9)
    val = float(to_float_array(itu840.specific_attenuation_coefficients(10.0, temp)).ravel()[0])
    assert np.isnan(val) or val >= 0.0


@pytest.mark.xfail(
    reason="Bug: P.840-9 Eq. (12) KL(f) goes negative above 725.0 GHz (KL(1000) = -43.18) "
    "and cloud_attenuation / cloud_attenuation_lognormal silently clamp it to 0.0 dB.",
    strict=True,
)
def test_bug_v9_kl_negative_above_725_ghz() -> None:
    _ensure_version(9)
    kl9 = itu840._ITU840_9_.cloud_liquid_mass_absorption_coefficient
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert kl9(1000.0) > 0.0


@pytest.mark.xfail(
    reason="Bug: cloud_attenuation_lognormal broadcasts 1D p against the trailing axis of 2D "
    "(lat, lon) instead of p.shape + lat.shape as columnar_content_reduced_liquid and "
    "cloud_attenuation do.",
    strict=True,
)
def test_bug_caln_2d_latlon_1d_p_broadcast_mismatch() -> None:
    _ensure_version(9)
    lat2 = np.array([[40.0, 40.0], [40.0, 40.0]])
    lon2 = np.array([[-70.0, -70.0], [-70.0, -70.0]])
    res = itu840.cloud_attenuation_lognormal(lat2, lon2, 30.0, 20.0, [1.0, 5.0])
    assert res.shape == (2, 2, 2)


@pytest.mark.xfail(
    reason="Bug: cloud_attenuation and cloud_attenuation_lognormal do not validate el > 90 deg; "
    "el=180 returns ~1e15 dB and el=200 silently clamps negative sin(el) to 0.0 dB.",
    strict=True,
)
@pytest.mark.parametrize("fn_name,el", [("ca", 180.0), ("ca", 200.0), ("caln", 180.0)])
def test_bug_elevation_above_90_unvalidated_v9(fn_name: str, el: float) -> None:
    _ensure_version(9)
    fn = itu840.cloud_attenuation if fn_name == "ca" else itu840.cloud_attenuation_lognormal
    val = float(fn(40.0, -70.0, el, 20.0, 1.0).value)
    assert np.isnan(val)


@pytest.mark.xfail(
    reason="Bug: cloud_attenuation silently clamps negative explicit Lred to 0.0 dB instead "
    "of raising ValueError or returning NaN.",
    strict=True,
)
def test_bug_ca_negative_explicit_lred_clamped() -> None:
    _ensure_version(9)
    val = float(itu840.cloud_attenuation(40.0, -70.0, 30.0, 20.0, 1.0, Lred=-5.0).value)
    assert np.isnan(val)


@pytest.mark.xfail(
    reason="Bug: __ITU840__.cloud_attenuation_lognormal omits ~np.isfinite(f) from bad_input "
    "and replaces np.isnan(A) with 0.0, returning 0.0 dB for f=NaN instead of NaN.",
    strict=True,
)
def test_bug_caln_nan_frequency_returns_zero_v9() -> None:
    _ensure_version(9)
    val = float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, np.nan, 1.0).value)
    assert np.isnan(val)


@pytest.mark.xfail(
    reason="Bug: impossible exceedance probability p > 100% is not rejected (no NaN, no warning) "
    "in cloud_attenuation_lognormal (v4-v9).",
    strict=True,
)
def test_bug_p_above_100_unvalidated_v9() -> None:
    _ensure_version(9)
    val = float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 150.0).value)
    assert np.isnan(val)


def test_v8_full_fuzz() -> None:
    _check_grid_version(8)


def test_v7_full_fuzz() -> None:
    _check_grid_version(7)


def test_v7_raw_lred_monotonic_and_seam_clean() -> None:
    """Every valid cell in P.840-7/8 Lred(p) grids is non-increasing with p and seam-exact."""
    stems = ["01", "02", "03", "05", "1", "2", "3", "5", "10", "20", "30", "50", "60", "70", "80", "90", "95", "99"]
    prev = None
    for stem in stems:
        arr = load_data(DATA_DIR_840 / f"v7_lred_{stem}.npz")
        valid = np.isfinite(arr)
        assert np.all(arr[valid] >= 0.0)
        seam_ok = np.isfinite(arr[:, 0]) & np.isfinite(arr[:, -1])
        assert np.allclose(arr[seam_ok, 0], arr[seam_ok, -1], atol=0.0)
        if prev is not None:
            both = valid & np.isfinite(prev)
            assert np.all(arr[both] <= prev[both] + 1e-12), f"v7 Lred increased at stem={stem}"
        prev = arr


@pytest.mark.xfail(
    reason="Bug: __ITU840__.cloud_attenuation_lognormal omits ~np.isfinite(f) from bad_input "
    "and replaces np.isnan(A) with 0.0, returning 0.0 dB for f=NaN instead of NaN.",
    strict=True,
)
def test_bug_caln_nan_frequency_returns_zero_v7() -> None:
    _ensure_version(7)
    val = float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, np.nan, 1.0).value)
    assert np.isnan(val)


@pytest.mark.xfail(
    reason="Bug: cloud_attenuation_lognormal maps NaN mL/sigma grid cells to 0.0 dB via "
    "np.isnan(mL) -> 0.0 even where Pclw > 50% (24 cells in v4-v8, e.g. (-18.0, 274.5)).",
    strict=True,
)
def test_bug_caln_v4_v8_nan_m_high_pclw_returns_zero() -> None:
    _ensure_version(7)
    m, _s, pl = itu840.lognormal_approximation_coefficient(-18.0, 274.5)
    assert np.isnan(float(m.value)) and float(pl.value) > 50.0
    caln = float(itu840.cloud_attenuation_lognormal(-18.0, 274.5, 30.0, 20.0, 1.0).value)
    assert np.isnan(caln)


@pytest.mark.xfail(
    reason="Bug (TODO at itu840.py:486): P.840-4..8 cloud_attenuation_lognormal interpolates "
    "(m, sigma, Pclw) before evaluating exp(m + s*Q^-1(p/PL)) instead of interpolating Lred_i "
    "from the four corners per P.840-4..8 §3.1/§4; NaN-adjacent cells collapse to 0.0 dB.",
    strict=True,
)
def test_bug_caln_v4_v8_wrong_interpolation_order() -> None:
    _ensure_version(7)
    v7_m = load_data(DATA_DIR_840 / "v7_m.npz")
    v7_s = load_data(DATA_DIR_840 / "v7_sigma.npz")
    v7_pclw = load_data(DATA_DIR_840 / "v7_pclw.npz")
    v7_lat = load_data(DATA_DIR_840 / "v7_lat.npz")
    v7_lon = load_data(DATA_DIR_840 / "v7_lon.npz")

    # Find the exact cell enclosing (-17.4375, 273.9375) where 1 corner has NaN m and all have Pclw > 50
    r = int(np.argmin(np.abs(v7_lat[:, 0] - (-16.875))))
    c = int(np.argmin(np.abs(v7_lon[0, :] - 273.375)))
    lat_mid = 0.5 * (float(v7_lat[r, c]) + float(v7_lat[r + 1, c]))
    lon_mid = 0.5 * (float(v7_lon[r, c]) + float(v7_lon[r, c + 1]))

    kl = float(to_float_array(itu840.specific_attenuation_coefficients(20.0, 0.0)).ravel()[0])
    corner_lred = []
    for dr, dc in ((0, 0), (0, 1), (1, 0), (1, 1)):
        m_i, s_i, pl_i = v7_m[r + dr, c + dc], v7_s[r + dr, c + dc], v7_pclw[r + dr, c + dc]
        if np.isnan(m_i) or 1.0 >= pl_i:
            corner_lred.append(0.0)
        else:
            corner_lred.append(float(np.exp(m_i + s_i * norm.ppf(1.0 - 1.0 / pl_i))))
    spec_val = kl * 0.25 * sum(corner_lred)
    impl_val = float(itu840.cloud_attenuation_lognormal(lat_mid, lon_mid, 90.0, 20.0, 1.0).value)
    assert np.isclose(impl_val, spec_val, rtol=1e-4, atol=1e-4)


@pytest.mark.xfail(
    reason="Bug: legacy v4-v8 Pclw map contains 82 cells with Pclw > 100% (up to 126.9988%); "
    "combined with p >= 100.0 -> 0.0 in cloud_attenuation_lognormal this creates a >0.5 dB cliff "
    "between p=99.9% and p=100.0% at (6.75, 282.375).",
    strict=True,
)
def test_bug_v4_v8_caln_cliff_at_p_100() -> None:
    _ensure_version(7)
    assert_boundary_jump_free(
        lambda p_val: itu840.cloud_attenuation_lognormal(6.75, 282.375, 30.0, 20.0, p_val),
        100.0,
        eps=0.1,
        abs_tol=0.05,
        rel_tol=0.05,
        label="v7 caln cliff at p=100",
    )


def test_v6_full_fuzz() -> None:
    _check_grid_version(6)


def test_v5_full_fuzz() -> None:
    _check_grid_version(5)


def test_v4_full_fuzz() -> None:
    _check_grid_version(4)


def test_v4_and_v6_raw_lred_monotonic() -> None:
    """Every valid cell in P.840-4/5/6 Lred(p) grids is non-increasing with p."""
    stems = ["01", "02", "03", "05", "1", "2", "3", "5", "10", "20", "30", "50", "60", "70", "80", "90", "95", "99"]
    for prefix in ("v4_esawred", "v6_lred"):
        prev = None
        for stem in stems:
            arr = load_data(DATA_DIR_840 / f"{prefix}_{stem}.npz")
            valid = np.isfinite(arr)
            assert np.all(arr[valid] >= 0.0)
            if prev is not None:
                both = valid & np.isfinite(prev)
                assert np.all(arr[both] <= prev[both] + 1e-12), f"{prefix} increased at stem={stem}"
            prev = arr


@pytest.mark.xfail(
    reason="Bug: specific_attenuation_coefficients returns negative values for unphysical "
    "temperatures (e.g. T=-300 C or T=1000 C) without raising ValueError or returning NaN.",
    strict=True,
)
@pytest.mark.parametrize("temp", [-300.0, 1000.0])
def test_bug_kl_negative_for_extreme_temperature_v4(temp: float) -> None:
    _ensure_version(4)
    val = float(to_float_array(itu840.specific_attenuation_coefficients(10.0, temp)).ravel()[0])
    assert np.isnan(val) or val >= 0.0


@pytest.mark.xfail(
    reason="Bug: in P.840-1..5, secondary relaxation frequency fs = 590 - 1500*(theta - 1) "
    "hits 0 at T ~ -57.838995 C, causing div-by-zero/NaN (ZeroDivisionError on Python float).",
    strict=True,
)
def test_bug_kl_v1_v5_fs_zero_singularity() -> None:
    _ensure_version(4)
    t_fs0 = 300.0 / (1.0 + 590.0 / 1500.0) - 273.15
    val = float(to_float_array(itu840.specific_attenuation_coefficients(30.0, t_fs0)).ravel()[0])
    assert np.isfinite(val) and val > 0.0


@pytest.mark.xfail(
    reason="Bug: __ITU840__.cloud_attenuation_lognormal omits ~np.isfinite(f) from bad_input "
    "and replaces np.isnan(A) with 0.0, returning 0.0 dB for f=NaN instead of NaN.",
    strict=True,
)
def test_bug_caln_nan_frequency_returns_zero_v4() -> None:
    _ensure_version(4)
    val = float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, np.nan, 1.0).value)
    assert np.isnan(val)


@pytest.mark.xfail(
    reason="Bug: impossible exceedance probability p > 100% is not rejected (no NaN, no warning) "
    "in cloud_attenuation_lognormal (v4-v9) and v1 columnar_content_reduced_liquid.",
    strict=True,
)
@pytest.mark.parametrize("version,kind", [(4, "caln"), (1, "lred")])
def test_bug_p_above_100_unvalidated_v4_v1(version: int, kind: str) -> None:
    _ensure_version(version)
    if kind == "lred":
        val = float(itu840.columnar_content_reduced_liquid(40.0, -70.0, 150.0).value)
    else:
        val = float(itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 150.0).value)
    assert np.isnan(val)
