"""Fuzz and invariant tests for Recommendation ITU-R P.525 (versions 0–5)."""

from __future__ import annotations

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu525
from test.fuzz.fuzz_utils import (
    assert_all_finite,
    assert_boundary_jump_free,
    assert_continuous,
    assert_monotone,
    assert_non_negative,
    assert_scalar_matches_array,
    make_rng,
    to_float_array,
)

ALL_VERSIONS = [0, 1, 2, 3, 4, 5]
RADAR_VERSIONS = [1, 2, 3, 4, 5]
SPEED_OF_LIGHT = 299792458.0


def _exact_lbf_db(f_ghz: float, d_km: float) -> float:
    return float(20.0 * (np.log10(4.0 * np.pi) + np.log10(f_ghz) + np.log10(d_km) + 12.0 - np.log10(SPEED_OF_LIGHT)))


def _exact_lbr_db(f_ghz: float, d_km: float, sigma_m2: float) -> float:
    return float(
        30.0 * np.log10(4.0 * np.pi)
        + 40.0 * (np.log10(d_km) + 3.0)
        + 20.0 * (np.log10(f_ghz) + 9.0 - np.log10(SPEED_OF_LIGHT))
        - 10.0 * np.log10(sigma_m2)
    )


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_version_parity_with_v5(version: int) -> None:
    rng = make_rng(52500 + version)
    f = 10.0 ** rng.uniform(-6, 4, size=200)
    d = 10.0 ** rng.uniform(-3, 9, size=200)
    eirp = 10.0 ** rng.uniform(-6, 9, size=200)
    sigma = 10.0 ** rng.uniform(-6, 6, size=200)

    itu525.change_version(5)
    ref_lbf = itu525.free_space_basic_transmission_loss(f, d).value
    ref_e = itu525.free_space_field_strength(eirp, d).value
    ref_s = itu525.free_space_power_flux_density(eirp, d).value
    ref_pr = itu525.free_space_received_power(eirp, f, d).value
    ref_lbr = itu525.free_space_radar_loss(f, d, sigma).value

    itu525.change_version(version)
    assert itu525.get_version() == version
    np.testing.assert_allclose(itu525.free_space_basic_transmission_loss(f, d).value, ref_lbf, rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(itu525.free_space_field_strength(eirp, d).value, ref_e, rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(itu525.free_space_power_flux_density(eirp, d).value, ref_s, rtol=0.0, atol=1e-14)
    np.testing.assert_allclose(itu525.free_space_received_power(eirp, f, d).value, ref_pr, rtol=0.0, atol=1e-14)

    if version == 0:
        with pytest.raises(NotImplementedError):
            itu525.free_space_radar_loss(f, d, sigma)
        with pytest.raises(NotImplementedError):
            itu525.free_space_radar_loss(-1.0, 1.0, 1.0)
    else:
        np.testing.assert_allclose(itu525.free_space_radar_loss(f, d, sigma).value, ref_lbr, rtol=0.0, atol=1e-14)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_random_valid_finiteness_units_and_ranges(version: int) -> None:
    itu525.change_version(version)
    rng = make_rng(52510 + version)
    n = 500
    f = 10.0 ** rng.uniform(-6, 4, size=n)  # 1 kHz to 10 THz
    d = 10.0 ** rng.uniform(-3, 9, size=n)  # 1 m to 1e9 km (~6.7 AU)
    eirp = 10.0 ** rng.uniform(-9, 12, size=n)
    sigma = 10.0 ** rng.uniform(-6, 6, size=n)

    lbf = itu525.free_space_basic_transmission_loss(f, d)
    e = itu525.free_space_field_strength(eirp, d)
    s = itu525.free_space_power_flux_density(eirp, d)
    pr = itu525.free_space_received_power(eirp, f, d)

    assert lbf.unit == u.dB
    assert e.unit == u.V / u.m
    assert s.unit == u.W / u.m**2
    assert pr.unit == u.W

    lbf_arr = assert_all_finite(lbf, label=f"v{version} L_bf")
    e_arr = assert_all_finite(e, label=f"v{version} e")
    s_arr = assert_all_finite(s, label=f"v{version} s")
    pr_arr = assert_all_finite(pr, label=f"v{version} p_r")

    assert_non_negative(e_arr, label=f"v{version} e")
    assert_non_negative(s_arr, label=f"v{version} s")
    assert_non_negative(pr_arr, label=f"v{version} p_r")
    assert np.all(e_arr > 0.0)
    assert np.all(s_arr > 0.0)
    assert np.all(pr_arr > 0.0)

    # In the far-field regime (4*pi*d > lambda), L_bf must be strictly positive.
    wavelength_km = (SPEED_OF_LIGHT / (f * 1e9)) * 1e-3
    far_field = 4.0 * np.pi * d > wavelength_km
    assert np.any(far_field)
    assert np.all(lbf_arr[far_field] > 0.0)

    # Zero EIRP yields exactly zero field strength, PFD, and received power for normal distances/frequencies.
    assert float(to_float_array(itu525.free_space_field_strength(0.0, 1.0)).item()) == 0.0
    assert float(to_float_array(itu525.free_space_power_flux_density(0.0, 1.0)).item()) == 0.0
    assert float(to_float_array(itu525.free_space_received_power(0.0, 1.0, 1.0)).item()) == 0.0

    if version in RADAR_VERSIONS:
        lbr = itu525.free_space_radar_loss(f, d, sigma)
        assert lbr.unit == u.dB
        assert_all_finite(lbr, label=f"v{version} L_br")


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_cross_equation_and_scaling_identities(version: int) -> None:
    itu525.change_version(version)
    rng = make_rng(52520 + version)
    f = 10.0 ** rng.uniform(-6, 4, size=300)
    d = 10.0 ** rng.uniform(-3, 9, size=300)
    p = 10.0 ** rng.uniform(-6, 9, size=300)
    sigma = 10.0 ** rng.uniform(-6, 6, size=300)

    lbf = itu525.free_space_basic_transmission_loss(f, d).value
    e = itu525.free_space_field_strength(p, d).value
    s = itu525.free_space_power_flux_density(p, d).value
    pr = itu525.free_space_received_power(p, f, d).value
    wl = SPEED_OF_LIGHT / (f * 1e9)

    # Eq. (3): plane-wave relation s = e^2 / (120*pi)
    np.testing.assert_allclose(s, e**2 / (120.0 * np.pi), rtol=1e-13, atol=0.0)
    # Eq. (4): isotropic reception p_r = s * lambda^2 / (4*pi)
    np.testing.assert_allclose(pr, s * wl**2 / (4.0 * np.pi), rtol=1e-13, atol=0.0)
    # Eq. (5): L_bf = 10*log10(eirp / p_r)
    np.testing.assert_allclose(lbf, 10.0 * np.log10(p / pr), rtol=1e-12, atol=1e-11)

    if version in RADAR_VERSIONS:
        lbr = itu525.free_space_radar_loss(f, d, sigma).value
        # Radar equation consistency with one-way basic transmission loss
        expected_lbr = 2.0 * lbf - 10.0 * np.log10(4.0 * np.pi * sigma / wl**2)
        np.testing.assert_allclose(lbr, expected_lbr, rtol=1e-12, atol=1e-11)

    # Exact scaling invariances
    k = 7.3
    np.testing.assert_allclose(
        itu525.free_space_basic_transmission_loss(k * f, d / k).value,
        lbf,
        rtol=1e-12,
        atol=1e-11,
    )
    np.testing.assert_allclose(itu525.free_space_field_strength(k**2 * p, k * d).value, e, rtol=1e-13, atol=0.0)
    np.testing.assert_allclose(itu525.free_space_power_flux_density(k**2 * p, k * d).value, s, rtol=1e-13, atol=0.0)
    np.testing.assert_allclose(itu525.free_space_received_power(k**2 * p, k * f, d).value, pr, rtol=1e-13, atol=0.0)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_printed_p525_practical_constants(version: int) -> None:
    itu525.change_version(version)
    f_ghz = 12.0
    f_mhz = f_ghz * 1e3
    d_km = 35786.0
    eirp_w = 100.0
    sigma_m2 = 25.0

    lbf = float(itu525.free_space_basic_transmission_loss(f_ghz, d_km).value)
    e_vm = float(itu525.free_space_field_strength(eirp_w, d_km).value)
    s_wm2 = float(itu525.free_space_power_flux_density(eirp_w, d_km).value)
    pr_w = float(itu525.free_space_received_power(eirp_w, f_ghz, d_km).value)

    # Eq. (2): e_{mV/m} ≈ 173 * sqrt(p_kW) / d_km
    e_mvm_approx = 173.0 * np.sqrt(eirp_w * 1e-3) / d_km
    np.testing.assert_allclose(e_vm * 1e3, e_mvm_approx, rtol=2e-3)

    # Eq. (6): L_bf ≈ 32.4 + 20*log10(f_MHz) + 20*log10(d_km)
    lbf_approx = 32.4 + 20.0 * np.log10(f_mhz) + 20.0 * np.log10(d_km)
    assert abs(lbf - lbf_approx) < 0.05

    if version in RADAR_VERSIONS:
        lbr = float(itu525.free_space_radar_loss(f_ghz, d_km, sigma_m2).value)
        # Eq. (7): L_br ≈ 103.4 + 20*log10(f_MHz) + 40*log10(d_km) - 10*log10(sigma)
        lbr_approx = 103.4 + 20.0 * np.log10(f_mhz) + 40.0 * np.log10(d_km) - 10.0 * np.log10(sigma_m2)
        assert abs(lbr - lbr_approx) < 0.05

    # §4 conversion Eqs. (8)–(11)
    pt_dbw = 10.0 * np.log10(eirp_w)
    pr_dbw = 10.0 * np.log10(pr_w)
    e_dbuvm = 20.0 * np.log10(e_vm * 1e6)
    s_dbwm2 = 10.0 * np.log10(s_wm2)
    assert abs(e_dbuvm - (pt_dbw - 20.0 * np.log10(d_km) + 74.8)) < 0.04
    assert abs(pr_dbw - (e_dbuvm - 20.0 * np.log10(f_ghz) - 167.2)) < 0.03
    assert abs(lbf - (pt_dbw - e_dbuvm + 20.0 * np.log10(f_ghz) + 167.2)) < 0.03
    assert abs(s_dbwm2 - (e_dbuvm - 145.8)) < 0.05


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_dense_1d_sweeps_monotonicity_and_continuity(version: int) -> None:
    itu525.change_version(version)

    # Log-spaced dense sweeps across 12 orders of magnitude
    f_grid = np.logspace(-6, 6, 600)
    d_grid = np.logspace(-6, 6, 600)
    p_grid = np.logspace(-6, 6, 600)
    sigma_grid = np.logspace(-6, 6, 600)

    lbf_f = itu525.free_space_basic_transmission_loss(f_grid, 10.0)
    lbf_d = itu525.free_space_basic_transmission_loss(10.0, d_grid)
    assert_monotone(f_grid, lbf_f, direction="non_decreasing", label=f"v{version} L_bf(f)")
    assert_monotone(d_grid, lbf_d, direction="non_decreasing", label=f"v{version} L_bf(d)")
    assert_continuous(f_grid, lbf_f, abs_tol=0.5, label=f"v{version} L_bf(f)")
    assert_continuous(d_grid, lbf_d, abs_tol=0.5, label=f"v{version} L_bf(d)")

    # Check smooth crossover across L_bf == 0 dB (d = lambda / (4*pi))
    f_cross = 1.0  # GHz
    d_cross_km = (SPEED_OF_LIGHT / (f_cross * 1e9)) / (4.0 * np.pi) * 1e-3
    assert_boundary_jump_free(
        lambda d_val: itu525.free_space_basic_transmission_loss(f_cross, d_val),
        d_cross_km,
        eps=1e-6 * d_cross_km,
        abs_tol=1e-3,
        label=f"v{version} L_bf 0 dB crossover",
    )

    # Smoothness across unit-decade boundaries (1 MHz, 1 GHz, 1 THz)
    for f_b in (1e-3, 1.0, 1e3):
        assert_boundary_jump_free(
            lambda f_val: itu525.free_space_basic_transmission_loss(f_val, 10.0),
            f_b,
            eps=1e-6 * f_b,
            abs_tol=1e-3,
            rel_tol=1e-4,
            label=f"v{version} L_bf boundary f={f_b}",
        )

    e_p = itu525.free_space_field_strength(p_grid, 10.0)
    e_d = itu525.free_space_field_strength(100.0, d_grid)
    assert_monotone(p_grid, e_p, direction="non_decreasing", label=f"v{version} e(p)")
    assert_monotone(d_grid, e_d, direction="non_increasing", label=f"v{version} e(d)")
    assert_continuous(p_grid, e_p, abs_tol=0.05, rel_tol=0.05, label=f"v{version} e(p)")
    assert_continuous(d_grid, e_d, abs_tol=0.05, rel_tol=0.05, label=f"v{version} e(d)")

    s_p = itu525.free_space_power_flux_density(p_grid, 10.0)
    s_d = itu525.free_space_power_flux_density(100.0, d_grid)
    assert_monotone(p_grid, s_p, direction="non_decreasing", label=f"v{version} s(p)")
    assert_monotone(d_grid, s_d, direction="non_increasing", label=f"v{version} s(d)")
    assert_continuous(p_grid, s_p, abs_tol=1e-6, rel_tol=0.10, label=f"v{version} s(p)")
    assert_continuous(d_grid, s_d, abs_tol=1e-6, rel_tol=0.10, label=f"v{version} s(d)")

    pr_p = itu525.free_space_received_power(p_grid, 10.0, 10.0)
    pr_f = itu525.free_space_received_power(100.0, f_grid, 10.0)
    pr_d = itu525.free_space_received_power(100.0, 10.0, d_grid)
    assert_monotone(p_grid, pr_p, direction="non_decreasing", label=f"v{version} p_r(p)")
    assert_monotone(f_grid, pr_f, direction="non_increasing", label=f"v{version} p_r(f)")
    assert_monotone(d_grid, pr_d, direction="non_increasing", label=f"v{version} p_r(d)")
    assert_continuous(p_grid, pr_p, abs_tol=1e-6, rel_tol=0.10, label=f"v{version} p_r(p)")
    assert_continuous(f_grid, pr_f, abs_tol=1e-6, rel_tol=0.10, label=f"v{version} p_r(f)")
    assert_continuous(d_grid, pr_d, abs_tol=1e-6, rel_tol=0.10, label=f"v{version} p_r(d)")

    if version in RADAR_VERSIONS:
        lbr_f = itu525.free_space_radar_loss(f_grid, 10.0, 1.0)
        lbr_d = itu525.free_space_radar_loss(10.0, d_grid, 1.0)
        lbr_s = itu525.free_space_radar_loss(10.0, 10.0, sigma_grid)
        assert_monotone(f_grid, lbr_f, direction="non_decreasing", label=f"v{version} L_br(f)")
        assert_monotone(d_grid, lbr_d, direction="non_decreasing", label=f"v{version} L_br(d)")
        assert_monotone(sigma_grid, lbr_s, direction="non_increasing", label=f"v{version} L_br(sigma)")
        assert_continuous(f_grid, lbr_f, abs_tol=0.5, label=f"v{version} L_br(f)")
        assert_continuous(d_grid, lbr_d, abs_tol=1.0, label=f"v{version} L_br(d)")
        assert_continuous(sigma_grid, lbr_s, abs_tol=0.5, label=f"v{version} L_br(sigma)")


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_scalar_array_broadcast_and_empty_consistency(version: int) -> None:
    itu525.change_version(version)
    f_arr = np.array([0.5, 2.4, 28.0])
    d_arr = np.array([1.0, 50.0, 35786.0])
    p_arr = np.array([0.0, 10.0, 500.0])
    sig_arr = np.array([0.1, 1.0, 100.0])

    lbf_vec = itu525.free_space_basic_transmission_loss(f_arr, d_arr)
    e_vec = itu525.free_space_field_strength(p_arr, d_arr)
    s_vec = itu525.free_space_power_flux_density(p_arr, d_arr)
    pr_vec = itu525.free_space_received_power(p_arr, f_arr, d_arr)
    for idx in range(3):
        assert_scalar_matches_array(
            itu525.free_space_basic_transmission_loss(float(f_arr[idx]), float(d_arr[idx])),
            lbf_vec,
            index=idx,
            label=f"v{version} L_bf",
        )
        assert_scalar_matches_array(
            itu525.free_space_field_strength(float(p_arr[idx]), float(d_arr[idx])),
            e_vec,
            index=idx,
            label=f"v{version} e",
        )
        assert_scalar_matches_array(
            itu525.free_space_power_flux_density(float(p_arr[idx]), float(d_arr[idx])),
            s_vec,
            index=idx,
            label=f"v{version} s",
        )
        assert_scalar_matches_array(
            itu525.free_space_received_power(float(p_arr[idx]), float(f_arr[idx]), float(d_arr[idx])),
            pr_vec,
            index=idx,
            label=f"v{version} p_r",
        )

    # 2D broadcasting
    f_2d = f_arr[:, None]
    d_2d = d_arr[None, :]
    lbf_2d = itu525.free_space_basic_transmission_loss(f_2d, d_2d)
    assert lbf_2d.shape == (3, 3)
    assert_scalar_matches_array(
        itu525.free_space_basic_transmission_loss(float(f_arr[1]), float(d_arr[2])),
        lbf_2d,
        index=(1, 2),
        label=f"v{version} L_bf 2D",
    )

    # Lists, tuples, int arrays, and empty arrays
    np.testing.assert_allclose(
        itu525.free_space_basic_transmission_loss(f_arr.tolist(), tuple(d_arr.tolist())).value,
        lbf_vec.value,
        rtol=1e-14,
    )
    np.testing.assert_allclose(
        itu525.free_space_basic_transmission_loss(np.array([1, 2], dtype=np.int64), np.array([1, 2])).value,
        itu525.free_space_basic_transmission_loss([1.0, 2.0], [1.0, 2.0]).value,
        rtol=1e-14,
    )
    empty = itu525.free_space_basic_transmission_loss(np.array([], dtype=float), np.array([], dtype=float))
    assert empty.unit == u.dB and empty.size == 0

    if version in RADAR_VERSIONS:
        lbr_vec = itu525.free_space_radar_loss(f_arr, d_arr, sig_arr)
        for idx in range(3):
            assert_scalar_matches_array(
                itu525.free_space_radar_loss(float(f_arr[idx]), float(d_arr[idx]), float(sig_arr[idx])),
                lbr_vec,
                index=idx,
                label=f"v{version} L_br",
            )


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_astropy_unit_conversions(version: int) -> None:
    itu525.change_version(version)
    ref_lbf = itu525.free_space_basic_transmission_loss(1.0, 1.0).value
    np.testing.assert_allclose(itu525.free_space_basic_transmission_loss(1e9 * u.Hz, 1e3 * u.m).value, ref_lbf, rtol=1e-13)
    np.testing.assert_allclose(itu525.free_space_basic_transmission_loss(1e6 * u.kHz, 1e-3 * u.Mm).value, ref_lbf, rtol=1e-13)
    np.testing.assert_allclose(itu525.free_space_basic_transmission_loss(1e3 * u.MHz, 1.0 * u.km).value, ref_lbf, rtol=1e-13)
    np.testing.assert_allclose(
        itu525.free_space_basic_transmission_loss(1e-3 * u.THz, 1000.0 * u.m).value, ref_lbf, rtol=1e-13
    )
    np.testing.assert_allclose(
        itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.AU).value,
        itu525.free_space_basic_transmission_loss(1.0, (1.0 * u.AU).to_value(u.km)).value,
        rtol=1e-13,
    )
    # Mixed compatible units inside a sequence
    np.testing.assert_allclose(
        itu525.free_space_basic_transmission_loss([1.0 * u.GHz, 500.0 * u.MHz], [1.0 * u.km, 500.0 * u.m]).value,
        itu525.free_space_basic_transmission_loss([1.0, 0.5], [1.0, 0.5]).value,
        rtol=1e-13,
    )
    # Logarithmic Astropy power units: dB(W) and dB(mW)
    ref_e = itu525.free_space_field_strength(10.0, 1.0).value
    ref_s = itu525.free_space_power_flux_density(10.0, 1.0).value
    ref_pr = itu525.free_space_received_power(10.0, 1.0, 1.0).value
    for p_qty in (0.01 * u.kW, 1e4 * u.mW, 10.0 * u.dB(u.W), 40.0 * u.dB(u.mW)):
        np.testing.assert_allclose(itu525.free_space_field_strength(p_qty, 1.0 * u.km).value, ref_e, rtol=1e-13)
        np.testing.assert_allclose(itu525.free_space_power_flux_density(p_qty, 1.0 * u.km).value, ref_s, rtol=1e-13)
        np.testing.assert_allclose(itu525.free_space_received_power(p_qty, 1.0 * u.GHz, 1.0 * u.km).value, ref_pr, rtol=1e-13)

    if version in RADAR_VERSIONS:
        ref_lbr = itu525.free_space_radar_loss(1.0, 10.0, 1.0).value
        np.testing.assert_allclose(
            itu525.free_space_radar_loss(1e3 * u.MHz, 1e4 * u.m, 1e4 * u.cm**2).value, ref_lbr, rtol=1e-13
        )
        np.testing.assert_allclose(
            itu525.free_space_radar_loss(1.0 * u.GHz, 10.0 * u.km, 1e-6 * u.km**2).value, ref_lbr, rtol=1e-13
        )

    # float32 Quantity input matches float64 within float32 precision
    np.testing.assert_allclose(
        itu525.free_space_basic_transmission_loss(u.Quantity(np.array([1.0, 2.0], dtype=np.float32), u.GHz), 1.0).value,
        itu525.free_space_basic_transmission_loss([1.0, 2.0], 1.0).value,
        rtol=1e-6,
    )

    # Incompatible units must raise UnitConversionError
    with pytest.raises(u.UnitConversionError):
        itu525.free_space_basic_transmission_loss(1.0 * u.km, 1.0 * u.GHz)
    with pytest.raises(u.UnitConversionError):
        itu525.free_space_basic_transmission_loss(u.Quantity(1.0, u.dimensionless_unscaled), 1.0)


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_domain_validation_rejects_invalid_inputs(version: int) -> None:
    itu525.change_version(version)

    for bad in (0.0, -0.0, -1.0, -np.inf, [1.0, -0.0], [1.0, -1.0]):
        with pytest.raises(ValueError):
            itu525.free_space_basic_transmission_loss(bad, 1.0)
        with pytest.raises(ValueError):
            itu525.free_space_basic_transmission_loss(1.0, bad)
        with pytest.raises(ValueError):
            itu525.free_space_field_strength(1.0, bad)
        with pytest.raises(ValueError):
            itu525.free_space_power_flux_density(1.0, bad)
        with pytest.raises(ValueError):
            itu525.free_space_received_power(1.0, bad, 1.0)
        with pytest.raises(ValueError):
            itu525.free_space_received_power(1.0, 1.0, bad)
        if version in RADAR_VERSIONS:
            with pytest.raises(ValueError):
                itu525.free_space_radar_loss(bad, 1.0, 1.0)
            with pytest.raises(ValueError):
                itu525.free_space_radar_loss(1.0, bad, 1.0)
            with pytest.raises(ValueError):
                itu525.free_space_radar_loss(1.0, 1.0, bad)

    for bad_p in (-1e-12, -1.0, -np.inf, [1.0, -0.1]):
        with pytest.raises(ValueError):
            itu525.free_space_field_strength(bad_p, 1.0)
        with pytest.raises(ValueError):
            itu525.free_space_power_flux_density(bad_p, 1.0)
        with pytest.raises(ValueError):
            itu525.free_space_received_power(bad_p, 1.0, 1.0)

    # Strings, shape mismatches, and scalar complex numbers
    with pytest.raises(ValueError):
        itu525.free_space_basic_transmission_loss("1.0", 1.0)
    with pytest.raises(ValueError):
        itu525.free_space_basic_transmission_loss(np.array([1.0, 2.0]), np.array([1.0, 2.0, 3.0]))
    with pytest.raises(TypeError):
        itu525.free_space_basic_transmission_loss(1.0 + 2.0j, 1.0)


@pytest.mark.parametrize("bad_version", [-1, 6, 99, 5.5, "5", None])
def test_invalid_change_version_raises(bad_version: object) -> None:
    with pytest.raises(ValueError):
        itu525.change_version(bad_version)  # type: ignore[arg-type]


# ---------------------------------------------------------------------------
# Confirmed real bugs (strict xfail so CI stays green while tracking them)
# ---------------------------------------------------------------------------


@pytest.mark.xfail(
    reason=(
        "itu525.py:85-88 computes f*1e9, d*1e3, c/f_hz, and 4*pi*d_m linearly before log10; "
        "overflows/underflows to +-inf when exact log-domain L_bf is finite"
    ),
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(
    ("f_ghz", "d_km"),
    [
        (1e300, 1.0),
        (1.0, 1e305),
        (1.0, 1e306),
        (1e-310, 1.0),
        (1e-300, 1e-300),
    ],
)
def test_xfail_lbf_log_domain_overflow_underflow(version: int, f_ghz: float, d_km: float) -> None:
    itu525.change_version(version)
    actual = float(itu525.free_space_basic_transmission_loss(f_ghz, d_km).value)
    expected = _exact_lbf_db(f_ghz, d_km)
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-9)


@pytest.mark.xfail(
    reason=(
        "itu525.py:105-108 computes f*1e9, d*1e3, and c/f_hz linearly before log10; "
        "overflows/underflows to +-inf when exact log-domain L_br is finite"
    ),
    strict=True,
)
@pytest.mark.parametrize("version", RADAR_VERSIONS)
@pytest.mark.parametrize(
    ("f_ghz", "d_km", "sigma_m2"),
    [
        (1e300, 1.0, 1.0),
        (1.0, 1e306, 1.0),
        (1e-310, 1.0, 1.0),
    ],
)
def test_xfail_lbr_log_domain_overflow_underflow(version: int, f_ghz: float, d_km: float, sigma_m2: float) -> None:
    itu525.change_version(version)
    actual = float(itu525.free_space_radar_loss(f_ghz, d_km, sigma_m2).value)
    expected = _exact_lbr_db(f_ghz, d_km, sigma_m2)
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-9)


@pytest.mark.xfail(
    reason=(
        "itu525.py:123 multiplies 30.0 * eirp before sqrt, "
        "overflowing to inf for eirp=1e308 W even though true e=5.477e148 V/m is finite"
    ),
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_xfail_field_strength_premature_overflow(version: int) -> None:
    itu525.change_version(version)
    actual = float(itu525.free_space_field_strength(1e308, 1e3).value)
    expected = np.sqrt(30.0) * np.sqrt(1e308) / 1e6
    np.testing.assert_allclose(actual, expected, rtol=1e-12)


@pytest.mark.xfail(
    reason=(
        "itu525.py:138 squares d_m before dividing eirp, "
        "overflowing denominator to inf and returning 0.0 instead of finite PFD"
    ),
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(
    ("eirp_w", "d_km", "expected"),
    [
        (1e300, 1e160, 1e300 / (4.0 * np.pi) / 1e163 / 1e163),
        (1e305, 1e155, 1e305 / (4.0 * np.pi) / 1e158 / 1e158),
    ],
)
def test_xfail_power_flux_density_premature_overflow(version: int, eirp_w: float, d_km: float, expected: float) -> None:
    itu525.change_version(version)
    actual = float(itu525.free_space_power_flux_density(eirp_w, d_km).value)
    np.testing.assert_allclose(actual, expected, rtol=1e-12)


@pytest.mark.xfail(
    reason=(
        "itu525.py:158 squares (wavelength / (4*pi*d_m)) before multiplying by eirp, "
        "causing premature underflow to 0.0 or overflow to inf"
    ),
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
@pytest.mark.parametrize(
    ("eirp_w", "f_ghz", "d_km", "expected"),
    [
        (1e300, 1.0, 1e160, 10.0 ** (300.0 + 2.0 * (np.log10(SPEED_OF_LIGHT) - 9.0 - np.log10(4.0 * np.pi) - 163.0))),
        (
            1e300,
            1e200,
            1.0,
            10.0 ** (300.0 + 2.0 * (np.log10(SPEED_OF_LIGHT) - 209.0 - np.log10(4.0 * np.pi) - 3.0)),
        ),
        (
            1e-200,
            1e-200,
            1.0,
            10.0 ** (-200.0 + 2.0 * (np.log10(SPEED_OF_LIGHT) + 191.0 - np.log10(4.0 * np.pi) - 3.0)),
        ),
    ],
)
def test_xfail_received_power_premature_overflow_underflow(
    version: int, eirp_w: float, f_ghz: float, d_km: float, expected: float
) -> None:
    itu525.change_version(version)
    actual = float(itu525.free_space_received_power(eirp_w, f_ghz, d_km).value)
    np.testing.assert_allclose(actual, expected, rtol=1e-11)


@pytest.mark.xfail(
    reason="itu525.py:138,158 produce 0/0 or 0*inf = NaN instead of 0.0 when eirp=0.0 and d or f is very small",
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_xfail_zero_eirp_returns_nan(version: int) -> None:
    itu525.change_version(version)
    assert float(itu525.free_space_power_flux_density(0.0, 1e-170).value) == 0.0
    assert float(itu525.free_space_received_power(0.0, 1e-160, 1.0).value) == 0.0
    assert float(itu525.free_space_received_power(0.0, 1.0, 1e-160).value) == 0.0


@pytest.mark.xfail(
    reason=(
        "itu525.py passes None through prepare_quantity -> np.asarray(None, dtype=float)=nan, "
        "which bypasses <=0/<0 checks and returns Quantity nan"
    ),
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_xfail_none_input_rejected(version: int) -> None:
    itu525.change_version(version)
    with pytest.raises((TypeError, ValueError)):
        itu525.free_space_basic_transmission_loss(1.0, None)  # type: ignore[arg-type]
    with pytest.raises((TypeError, ValueError)):
        itu525.free_space_field_strength(None, 1.0)  # type: ignore[arg-type]
    with pytest.raises((TypeError, ValueError)):
        itu525.free_space_power_flux_density(1.0, None)  # type: ignore[arg-type]
    with pytest.raises((TypeError, ValueError)):
        itu525.free_space_received_power(None, 1.0, 1.0)  # type: ignore[arg-type]
    if version in RADAR_VERSIONS:
        with pytest.raises((TypeError, ValueError)):
            itu525.free_space_radar_loss(1.0, 1.0, None)  # type: ignore[arg-type]


@pytest.mark.xfail(
    reason=(
        "itu525.py casts complex ndarrays with np.asarray(..., dtype=float), silently discarding imaginary parts "
        "with ComplexWarning (while scalar complex raises TypeError)"
    ),
    strict=True,
)
@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_xfail_complex_array_rejected(version: int) -> None:
    itu525.change_version(version)
    c_arr = np.array([1.0 + 2.0j, 2.0 - 3.0j])
    with pytest.raises((TypeError, ValueError)):
        itu525.free_space_basic_transmission_loss(c_arr, 1.0)
