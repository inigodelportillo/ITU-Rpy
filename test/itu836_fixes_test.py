from __future__ import annotations

import warnings

import numpy as np
import pytest
from astropy import units as u

from itur.models import itu836

VERSIONS = [4, 5, 6]
FUNCTIONS = [
    itu836.surface_water_vapour_density,
    itu836.total_water_vapour_content,
]


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("fn", FUNCTIONS)
@pytest.mark.parametrize("alt", [0.0, None])
@pytest.mark.parametrize("bad_lon", [np.inf, -np.inf, np.nan])
def test_nonfinite_lon_returns_nan_without_warnings(version, fn, alt, bad_lon):
    itu836.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = fn(40.0, bad_lon, 1.0, alt=alt)
    assert np.isnan(result.value)
    assert caught == []


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("fn", FUNCTIONS)
@pytest.mark.parametrize("alt", [0.0, None])
def test_mixed_finite_and_nonfinite_lon_array_no_warnings(version, fn, alt):
    itu836.change_version(version)
    lons = np.array([10.0, np.inf, -370.0, -np.inf, np.nan, 360.0])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = fn(40.0, lons, 1.0, alt=alt).value
    assert caught == []
    assert result.shape == (6,)
    assert np.isnan(result[[1, 3, 4]]).all()
    assert np.isclose(result[0], fn(40.0, 10.0, 1.0, alt=alt).value, rtol=1e-12, atol=1e-12)
    assert np.isclose(result[2], fn(40.0, -10.0, 1.0, alt=alt).value, rtol=1e-12, atol=1e-12)
    assert np.isclose(result[5], fn(40.0, 0.0, 1.0, alt=alt).value, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("fn", FUNCTIONS)
def test_lon_wraparound_and_dtypes(fn):
    itu836.change_version(6)
    ref_0 = fn(40.0, 0.0, 1.0, alt=0.5).value
    for equiv_lon in [360.0, 720.0, -360.0, -1e-20, 0, np.float32(0.0), False, 0.0 * u.rad]:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            val = fn(40.0, equiv_lon, 1.0, alt=0.5).value
        assert caught == []
        assert np.isclose(val, ref_0, rtol=1e-12, atol=1e-12)

    ref_1 = fn(40.0, 1.0, 1.0, alt=0.5).value
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        val_bool = fn(40.0, True, 1.0, alt=0.5).value
    assert caught == []
    assert np.isclose(val_bool, ref_1, rtol=1e-12, atol=1e-12)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        empty = fn(np.array([]), np.array([]), 1.0, alt=0.5).value
    assert caught == []
    assert empty.shape == (0,)


@pytest.mark.parametrize("fn", FUNCTIONS)
def test_none_inputs_raise_type_error(fn):
    itu836.change_version(6)
    with pytest.raises(TypeError):
        fn(40.0, None, 1.0, alt=0.0)
    with pytest.raises(TypeError):
        fn(None, 0.0, 1.0, alt=0.0)
    with pytest.raises(TypeError):
        fn(40.0, 0.0, None, alt=0.0)
