"""Regression tests for ITU-R P.618 (itu618) fuzz findings."""

from __future__ import annotations

import numpy as np
import pytest

from itur.models import itu618


@pytest.mark.parametrize("version", [12, 13, 14])
@pytest.mark.parametrize(
    ("p0", "el"),
    [
        (1e-12, 5.0),
        (1e-13, 10.0),
        (1e-15, 30.0),
    ],
)
def test_rain_attenuation_probability_small_p0_finite(version: int, p0: float, el: float) -> None:
    itu618.change_version(version)
    val = itu618.rain_attenuation_probability(20.0, 0.0, el, hs=0.0, P0=p0)
    assert np.isfinite(val.value)
    assert p0 * 100.0 <= val.value <= 100.0


@pytest.mark.parametrize("version", [12, 13, 14])
@pytest.mark.parametrize("bad_p0", [-0.1, 1.1, -np.inf, np.inf])
def test_rain_attenuation_probability_invalid_p0_raises(version: int, bad_p0: float) -> None:
    itu618.change_version(version)
    with pytest.raises(ValueError, match="P0 must be between 0 and 1"):
        itu618.rain_attenuation_probability(20.0, 0.0, 30.0, hs=0.0, P0=bad_p0)


@pytest.mark.parametrize("version", [10, 11, 12, 13, 14])
def test_xpd_nan_frequency_returns_nan(version: int) -> None:
    itu618.change_version(version)
    val = itu618.rain_cross_polarization_discrimination(5.0, np.nan, 30.0, 0.01, 45.0)
    assert np.isnan(val.value)


def test_v5_rain_attenuation_nan_lat_returns_nan() -> None:
    itu618.change_version(5)
    val = itu618.rain_attenuation(np.nan, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=30.0)
    assert np.isnan(val.value)


@pytest.mark.parametrize("version", list(range(6, 15)))
def test_rain_attenuation_nan_ls_returns_nan(version: int) -> None:
    itu618.change_version(version)
    val = itu618.rain_attenuation(40.0, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=30.0, Ls=np.nan)
    assert np.isnan(val.value)


@pytest.mark.parametrize("version", list(range(9, 15)))
def test_lognormal_and_site_diversity_propagate_nan(version: int) -> None:
    itu618.change_version(version)
    s1, m1 = itu618.fit_rain_attenuation_to_lognormal(np.nan, 0.0, 20.0, 30.0, 0.0, 5.0, 45.0)
    assert np.isnan(s1) and np.isnan(m1)
    s2, m2 = itu618.fit_rain_attenuation_to_lognormal(40.0, 0.0, 20.0, 30.0, 0.0, np.nan, 45.0)
    assert np.isnan(s2) and np.isnan(m2)
    p1 = itu618.site_diversity_rain_outage_probability(np.nan, -3.0, 5.0, 30.0, 40.1, -3.1, 5.0, 30.0, 12.0)
    assert np.isnan(p1.value)
    p2 = itu618.site_diversity_rain_outage_probability(40.0, -3.0, 5.0, np.nan, 40.1, -3.1, 5.0, 30.0, 12.0)
    assert np.isnan(p2.value)


def test_v12_zero_rain_no_epsilon_offset() -> None:
    itu618.change_version(12)
    val = itu618.rain_attenuation(-85.0, 0.0, 20.0, 30.0, hs=0.0, p=0.01, R001=None)
    assert val.value == 0.0
