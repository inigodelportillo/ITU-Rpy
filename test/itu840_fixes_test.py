"""Regression tests for ITU-R P.840 (itu840) fuzz findings."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from itur.models import itu840


@pytest.mark.parametrize("version", [1, 4, 6, 9])
def test_kl_empty_array(version: int) -> None:
    itu840.change_version(version)
    out = itu840.specific_attenuation_coefficients(np.array([]), 0.0)
    assert out.shape == (0,)


@pytest.mark.parametrize("version", [4, 6, 9])
@pytest.mark.parametrize("bad_temp", [-273.15, -300.0])
def test_kl_rejects_at_or_below_absolute_zero(version: int, bad_temp: float) -> None:
    itu840.change_version(version)
    with pytest.raises(ValueError, match="absolute zero"):
        itu840.specific_attenuation_coefficients(10.0, bad_temp)


def test_v4_kl_fs_zero_singularity_returns_nan() -> None:
    itu840.change_version(4)
    t_fs0 = 300.0 / (1.0 + 590.0 / 1500.0) - 273.15
    out = itu840.specific_attenuation_coefficients(30.0, t_fs0)
    assert np.isnan(out)


@pytest.mark.parametrize("version", [4, 7, 9])
def test_caln_nan_frequency_returns_nan(version: int) -> None:
    itu840.change_version(version)
    out = itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, np.nan, 1.0)
    assert np.isnan(out.value)


def test_caln_v4_nan_m_high_pclw_returns_nan() -> None:
    itu840.change_version(4)
    out = itu840.cloud_attenuation_lognormal(-18.0, 274.5, 30.0, 20.0, 1.0)
    assert np.isnan(out.value)


def test_caln_2d_latlon_1d_p_outer_broadcast() -> None:
    itu840.change_version(9)
    lat2 = np.array([[40.0, 41.0], [42.0, 43.0]])
    lon2 = np.array([[-70.0, -71.0], [-72.0, -73.0]])
    p_arr = np.array([1.0, 5.0])
    out = itu840.cloud_attenuation_lognormal(lat2, lon2, 30.0, 20.0, p_arr)
    assert out.shape == (2, 2, 2)
    p3 = np.array([1.0, 5.0, 10.0])
    out3 = itu840.cloud_attenuation_lognormal(lat2, lon2, 30.0, 20.0, p3)
    assert out3.shape == (3, 2, 2)


@pytest.mark.parametrize("version", [4, 9])
def test_elevation_above_90_returns_nan(version: int) -> None:
    itu840.change_version(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        ca = itu840.cloud_attenuation(40.0, -70.0, 180.0, 20.0, 1.0)
        caln = itu840.cloud_attenuation_lognormal(40.0, -70.0, 180.0, 20.0, 1.0)
    assert np.isnan(ca.value)
    assert np.isnan(caln.value)


def test_caln_p_above_100_returns_nan() -> None:
    itu840.change_version(9)
    out = itu840.cloud_attenuation_lognormal(40.0, -70.0, 30.0, 20.0, 150.0)
    assert np.isnan(out.value)
