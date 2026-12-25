"""Regression tests for top-level ``itur`` slant-path fuzz findings."""

from __future__ import annotations

import warnings

import astropy.units as u
import numpy as np
import pytest

import itur
from itur.models import itu618, itu676, itu835, itu836, itu1510


def test_total_to_dry_pressure_clamped_non_negative() -> None:
    """Dry air pressure must never become negative for low P or high rho/T."""
    assert itur._total_to_dry_pressure(10.0, 50.0, 310.0).value == 0.0
    assert itur._total_to_dry_pressure(0.0, 10.0, 288.15).value == 0.0
    assert itur._total_to_dry_pressure(500.0, 400.0, 300.0).value == 0.0
    assert itur._total_to_dry_pressure(40.0, 30.0, 298.15).value == 0.0
    # Valid atmospheric point remains exact.
    expected = 1013.25 - 7.5 * 288.15 / 216.7
    np.testing.assert_allclose(itur._total_to_dry_pressure(1013.25, 7.5, 288.15).value, expected, rtol=1e-12)


def test_v14_mixed_p_crossing_5_masks_leading_axis() -> None:
    """P.618-14 p > 5% masking must align with axis 0 (p), not trailing spatial axes."""
    itu618.change_version(14)
    lat = np.array([0.0, 60.0])
    lon = -3.0
    f = 20.0
    el = 30.0
    p = np.array([0.1, 10.0])

    Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(lat, lon, f, el, p, 1.0, return_contributions=True)
    assert Ar.shape == (2, 2)
    # Row 0 (p=0.1%) must retain non-zero rain attenuation for both latitudes.
    assert np.all(Ar.value[0, :] > 0.0)
    # Row 1 (p=10.0%) must be zero for both latitudes.
    np.testing.assert_array_equal(Ar.value[1, :], 0.0)

    # Compare every element against scalar ground truth.
    for i, pi in enumerate(p):
        for j, lj in enumerate(lat):
            _, _, ar_ij, _, a_ij = itur.atmospheric_attenuation_slant_path(lj, lon, f, el, pi, 1.0, return_contributions=True)
            np.testing.assert_allclose(Ar.value[i, j], ar_ij.value, rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(A.value[i, j], a_ij.value, rtol=1e-12, atol=1e-12)

    np.testing.assert_allclose(A.value, Ag.value + np.sqrt((Ar.value + Ac.value) ** 2 + As.value**2), rtol=1e-12)


def test_v14_mixed_p_crossing_5_incompatible_lengths() -> None:
    """P.618-14 p > 5% masking must work when len(p) != len(lat)."""
    itu618.change_version(14)
    lat = np.array([0.0, 60.0])
    p = np.array([0.1, 1.0, 10.0])
    _, _, Ar, _, _ = itur.atmospheric_attenuation_slant_path(lat, -3.0, 20.0, 30.0, p, 1.0, return_contributions=True)
    assert Ar.shape == (3, 2)
    assert np.all(Ar.value[0, :] > 0.0)
    assert np.all(Ar.value[1, :] > 0.0)
    np.testing.assert_array_equal(Ar.value[2, :], 0.0)


@pytest.mark.parametrize("version", [13, 14])
def test_quantity_p_supported(version: int) -> None:
    """Astropy Quantity inputs for p must match bare percentage floats."""
    itu618.change_version(version)
    ref = itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, 1.0, 1.0)
    q_pct = itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, 1.0 * u.percent, 1.0)
    q_one = itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, 0.01 * u.one, 1.0)
    np.testing.assert_allclose(q_pct.value, ref.value, rtol=1e-12)
    np.testing.assert_allclose(q_one.value, ref.value, rtol=1e-12)

    p_arr = np.array([1.0, 10.0])
    ref_arr = itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, p_arr, 1.0)
    q_arr = itur.atmospheric_attenuation_slant_path(40.0, -3.0, 20.0, 30.0, p_arr * u.percent, 1.0)
    np.testing.assert_allclose(q_arr.value, ref_arr.value, rtol=1e-12)


def test_base_shape_includes_f_and_p_arrays() -> None:
    """Zero-dB scalar shortcuts must broadcast to array f and p shapes."""
    itu618.change_version(14)
    f_arr = np.array([10.0, 20.0, 30.0])
    p_arr = np.array([0.1, 1.0, 10.0])

    A_f = itur.atmospheric_attenuation_slant_path(
        40.0,
        -3.0,
        f_arr,
        30.0,
        1.0,
        1.0,
        include_rain=False,
        include_gas=False,
        include_clouds=False,
        include_scintillation=False,
    )
    assert A_f.shape == (3,)

    A_p = itur.atmospheric_attenuation_slant_path(
        40.0,
        -3.0,
        20.0,
        30.0,
        p_arr,
        1.0,
        include_rain=False,
        include_gas=False,
        include_clouds=False,
        include_scintillation=False,
    )
    assert A_p.shape == (3,)

    A_rain_gt5 = itur.atmospheric_attenuation_slant_path(
        40.0,
        -3.0,
        20.0,
        30.0,
        np.array([6.0, 10.0]),
        1.0,
        include_rain=True,
        include_gas=False,
        include_clouds=False,
        include_scintillation=False,
    )
    assert A_rain_gt5.shape == (2,)
    np.testing.assert_array_equal(A_rain_gt5.value, 0.0)


def test_v13_explicit_p_converted_to_dry_pressure() -> None:
    """P.618-13 must convert explicit total barometric pressure P to dry air pressure."""
    itu618.change_version(13)
    itu676.change_version(12)
    itu835.change_version(6)
    itu836.change_version(6)
    itu1510.change_version(1)

    lat, lon, f, el, p, hs = 40.0, -3.0, 20.0, 30.0, 1.0, 0.5
    P_total = 1013.25
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        Ag, _, _, _, _ = itur.atmospheric_attenuation_slant_path(
            lat, lon, f, el, p, 1.0, hs=hs, P=P_total, return_contributions=True
        )
        T_gas = itur.surface_mean_temperature(lat, lon)
        rho_gas = itur.surface_water_vapour_density(lat, lon, p, hs)
        V_t_gas = itur.total_water_vapour_content(lat, lon, p, hs)
        P_dry = itur._total_to_dry_pressure(P_total, rho_gas, T_gas)
        Ag_expected = itur.gaseous_attenuation_slant_path(f, el, rho_gas, P_dry, T_gas, V_t_gas, hs, "approx")

    np.testing.assert_allclose(Ag.value, Ag_expected.value, rtol=1e-12)
