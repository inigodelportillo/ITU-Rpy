"""Regression tests for ITU-R P.676 (itu676) fuzz findings."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from itur.models import itu676

ALL_VERSIONS = list(range(14))


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_slant_exact_single_layer_no_crash(version: int) -> None:
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, h=99.5, mode="exact")
    assert np.isfinite(val.value) and val.value >= 0.0


def test_v11_zenit_wv_negative_altitude_finite() -> None:
    itu676.change_version(11)
    val = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=10.0, h=-0.43)
    ref = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=10.0, h=0.0)
    assert np.isfinite(val.value)
    np.testing.assert_allclose(val.value, ref.value, rtol=1e-12)


@pytest.mark.parametrize("version", [11, 12])
def test_zenit_wv_f20_uses_le_branch(version: int) -> None:
    itu676.change_version(version)
    vals = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, np.array([19.9999, 20.0]), V_t=10.0, h=4.0).value
    # Per Eq. (37) / Eq. (49), 1 <= f <= 20 GHz uses Aw_term1 so 20.0 GHz is continuous with 19.9999 GHz.
    assert abs(vals[1] - vals[0]) / vals[0] < 1e-4


@pytest.mark.parametrize("version", list(range(6, 13)))
def test_zenit_wv_tiny_positive_vt_finite(version: int) -> None:
    itu676.change_version(version)
    val = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=1e-10, h=0.0)
    assert np.isfinite(val.value) and val.value >= 0.0


def test_v13_zenit_wv_negative_vt_clamped_to_zero() -> None:
    itu676.change_version(13)
    val = itu676.zenit_water_vapour_attenuation(0.0, 0.0, 1.0, 30.0, V_t=-5.0, h=0.0)
    assert val.value == 0.0


@pytest.mark.parametrize("version", list(range(6, 13)))
def test_slant_approx_vt_used_when_h_is_none(version: int) -> None:
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a_vt = itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, V_t=50.0)
        a_def = itu676.gaseous_attenuation_slant_path(20.0, 30.0, 7.5, 1013.25, 288.15, V_t=None)
    assert a_vt.value != a_def.value


@pytest.mark.parametrize("version", ALL_VERSIONS)
def test_gamma0_exact_vacuum_zero(version: int) -> None:
    itu676.change_version(version)
    val = itu676.gamma0_exact(20.0, 0.0, 0.0, 288.15)
    assert val.value == 0.0


@pytest.mark.parametrize("version", list(range(3, 14)))
def test_gamma0_approx_vacuum_zero(version: int) -> None:
    itu676.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        val = itu676.gamma0_approx(20.0, 0.0, 0.0, 288.15)
    assert val.value == 0.0


def test_v3_gammaw_approx_vacuum_zero() -> None:
    itu676.change_version(3)
    val = itu676.gammaw_approx(20.0, 0.0, 0.0, 288.15)
    assert val.value == 0.0
