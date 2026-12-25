"""Regression tests for ITU-R P.530 (itu530) fuzz findings."""

from __future__ import annotations

import numpy as np
import pytest

from itur.models import itu530


@pytest.mark.parametrize("version", [18, 19])
def test_multipath_loss_for_a_and_multipath_loss_no_overflow_or_nan(version: int) -> None:
    itu530.change_version(version)
    p0 = itu530.multipath_loss_for_A(20.99, 51.86, 114.9, 371.5, 140.0, 33.5, 31.4, h_t=305.1)
    assert np.isfinite(p0.value) and p0.value >= 0.0

    pw = itu530.multipath_loss(20.99, 51.86, 114.9, 371.5, 140.0, 33.5, 31.4, h_t=305.1)
    assert np.isfinite(pw.value) and 0.0 <= pw.value <= 100.0


@pytest.mark.parametrize("version", [16, 17])
def test_v16_v17_rain_attenuation_exact_a001_branch(version: int) -> None:
    itu530.change_version(version)
    a001 = itu530._ITU530_17_._rain_attenuation_001(10.0, 0.0, 20.0, 40.0, 0.0, R001=50.0)
    ap = itu530.rain_attenuation(10.0, 0.0, 20.0, 40.0, 0.0, 0.01, R001=50.0)
    np.testing.assert_allclose(ap.value, a001, rtol=1e-12)
    p_inv = itu530.inverse_rain_attenuation(10.0, 0.0, 20.0, 40.0, 0.0, a001, R001=50.0)
    np.testing.assert_allclose(p_inv.value, 0.01, atol=1e-12)


@pytest.mark.parametrize("version", list(range(5, 20)))
def test_rain_attenuation_p_zero_not_zero_db(version: int) -> None:
    itu530.change_version(version)
    val = itu530.rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 0.0, R001=40.0)
    assert np.isposinf(val.value)
    val_dry = itu530.rain_attenuation(40.0, 0.0, 20.0, 15.0, 0.0, 0.0, R001=0.0)
    assert val_dry.value == 0.0
