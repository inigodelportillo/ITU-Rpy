"""Regression tests for ITU-R P.1815 (itu1815) fuzz findings."""

from __future__ import annotations

import astropy.units as u
import numpy as np
import pytest

from itur.models import itu1815

_P_GRID = np.array([5.0, 1.0, 0.1, 0.01])
_A_GRID = np.array([1.7, 5.2, 21.2, 48.2])


def _ref_params():
    return itu1815.lognormal_rain_parameters(P_rain=5.0, P_dist=_P_GRID, A_dist=_A_GRID)


def test_joint_prob_near_zero_distance_no_linalg_error() -> None:
    p = _ref_params()
    out = itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=1e-10, params1=p, params2=p)
    ref = itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=0.0, params1=p, params2=p)
    assert np.isfinite(out.value)
    np.testing.assert_allclose(out.value, ref.value, rtol=1e-4)


def test_nan_thresholds_propagate() -> None:
    p = _ref_params()
    assert np.isnan(itu1815.joint_rain_attenuation_probability(np.nan, 5.0, d=30.0, params1=p, params2=p).value)
    assert np.isnan(itu1815.joint_rain_attenuation_probability(np.nan, np.nan, d=30.0, params1=p, params2=p).value)
    assert np.isnan(itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=np.nan, d=30.0, params1=p, params2=p).value)
    assert np.isnan(
        itu1815.differential_rain_attenuation_probability(3.0, 7.0, d_threshold=np.nan, d=30.0, params1=p, params2=p).value
    )
    assert np.isnan(itu1815.differential_rain_attenuation_probability(np.nan, 7.0, c=2.0, d=30.0, params1=p, params2=p).value)


def test_params_quantity_unit_conversion() -> None:
    p = _ref_params()
    p3_pct = (p[0], p[1], 5.0 * u.percent)
    p3_one = (p[0], p[1], (5.0 * u.percent).to(u.dimensionless_unscaled))
    j_pct = itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.0, params1=p3_pct, params2=p3_pct)
    j_one = itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.0, params1=p3_one, params2=p3_one)
    np.testing.assert_allclose(j_one.value, j_pct.value, rtol=1e-12)

    d_pct = itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=2.0, d=30.0, params1=p3_pct, params2=p3_pct)
    d_one = itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=2.0, d=30.0, params1=p3_one, params2=p3_one)
    np.testing.assert_allclose(d_one.value, d_pct.value, rtol=1e-12)

    with pytest.raises(u.UnitConversionError):
        itu1815.joint_rain_attenuation_probability(
            3.0, 5.0, d=30.0, params1=(p[0], p[1], 5.0 * u.km), params2=(p[0], p[1], 5.0 * u.km)
        )


def test_negative_p_rain_rejected() -> None:
    with pytest.raises(ValueError, match="P_rain"):
        itu1815.lognormal_rain_parameters(P_rain=-5.0, P_dist=_P_GRID, A_dist=_A_GRID)


def test_negative_thresholds_handing() -> None:
    p = _ref_params()
    joint_neg = itu1815.joint_rain_attenuation_probability(3.0, -1.0, d=30.0, params1=p, params2=p)
    marginal = itu1815.joint_rain_attenuation_probability(3.0, -10.0, d=30.0, params1=p, params2=p)
    np.testing.assert_allclose(joint_neg.value, marginal.value, rtol=1e-12)
    assert joint_neg.value > itu1815.joint_rain_attenuation_probability(3.0, 0.0, d=30.0, params1=p, params2=p).value

    diff_neg_dt = itu1815.differential_rain_attenuation_probability(3.0, 7.0, d_threshold=-1.0, d=30.0, params1=p, params2=p)
    assert diff_neg_dt.value == 0.0

    diff_huge_c = itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=1e9, d=30.0, params1=p, params2=p)
    assert diff_huge_c.value == 0.0
