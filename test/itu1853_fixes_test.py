import warnings

import numpy as np
import pytest
from astropy import units as u

from itur import models


@pytest.fixture(autouse=True)
def _restore_itu1853_version():
    prev = models.itu1853.get_version()
    yield
    models.itu1853.change_version(prev)


# 1. annual_mean_surface_pressure & annual_mean_water_vapour_density with Astropy Quantities
@pytest.mark.parametrize(
    "func_name",
    ["annual_mean_surface_pressure", "annual_mean_water_vapour_density"],
)
def test_annual_mean_maps_accept_astropy_quantities(func_name):
    models.itu1853.change_version(2)
    func = getattr(models.itu1853, func_name)

    expected = func(40.0, -3.0)
    got_deg = func(40.0 * u.deg, -3.0 * u.deg)
    got_rad = func(np.deg2rad(40.0) * u.rad, np.deg2rad(-3.0) * u.rad)

    assert got_deg.unit == expected.unit
    assert got_rad.unit == expected.unit
    np.testing.assert_allclose(got_deg.value, expected.value, rtol=1e-12)
    np.testing.assert_allclose(got_rad.value, expected.value, rtol=1e-12)

    with pytest.raises(u.UnitConversionError):
        func(40.0 * u.m, -3.0 * u.deg)


# 2. multi_site_correlation_matrix cloud short-distance positive definiteness
@pytest.mark.parametrize("ts", [1, 10, 60, 100])
def test_multi_site_correlation_matrix_cloud_short_distance_pd(ts):
    models.itu1853.change_version(2)
    D_2 = np.array([[0.0, 0.001], [0.001, 0.0]])
    rn, C = models.itu1853.multi_site_correlation_matrix(D_2, component="cloud", Ts=ts)
    assert np.all(np.isfinite(rn))
    assert np.all(np.isfinite(C))
    np.testing.assert_allclose(np.diag(rn), 1.0, atol=1e-12)
    np.testing.assert_allclose(C @ C.T, rn, atol=1e-12)

    # 3 closely spaced collinear sites remain strictly PD as well
    D_3 = np.array([[0.0, 0.001, 0.002], [0.001, 0.0, 0.001], [0.002, 0.001, 0.0]])
    rn3, C3 = models.itu1853.multi_site_correlation_matrix(D_3, component="cloud", Ts=ts)
    assert np.all(np.isfinite(C3))
    np.testing.assert_allclose(C3 @ C3.T, rn3, atol=1e-12)


# 3-5. multi_site_correlation_matrix input validation
def test_multi_site_correlation_matrix_rejects_asymmetric_d():
    models.itu1853.change_version(2)
    with pytest.raises(ValueError, match="symmetric"):
        models.itu1853.multi_site_correlation_matrix([[0.0, 5.0], [50.0, 0.0]])


@pytest.mark.parametrize("bad_val", [np.nan, np.inf, -np.inf])
def test_multi_site_correlation_matrix_rejects_non_finite_d(bad_val):
    models.itu1853.change_version(2)
    with pytest.raises(ValueError, match="finite"):
        models.itu1853.multi_site_correlation_matrix([[0.0, bad_val], [bad_val, 0.0]])


def test_multi_site_correlation_matrix_rejects_negative_d():
    models.itu1853.change_version(2)
    with pytest.raises(ValueError, match="non-negative") as exc_info:
        models.itu1853.multi_site_correlation_matrix([[0.0, -5.0], [-5.0, 0.0]])
    assert not isinstance(exc_info.value, np.linalg.LinAlgError)


# 6. oxygen_attenuation uses hs parameter without double-counting surface altitude
def test_oxygen_attenuation_uses_hs_parameter():
    models.itu1853.change_version(2)
    lat, lon, f, el = 40.4, -3.7, 20.0, 35.0
    ao_none = models.itu1853.oxygen_attenuation(lat, lon, f, el)
    h_surf = models.itu1511.topographic_altitude(lat, lon).to(u.km).value
    ao_surf = models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=h_surf)
    ao_0 = models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=0.0)
    ao_5 = models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=5.0)

    assert ao_5.value < ao_surf.value < ao_0.value
    np.testing.assert_allclose(ao_surf.value, ao_none.value, rtol=1e-12)

    # Explicit P uses P.676-12 Eq. (42) directly from sea level
    ao_p0 = models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=0.0, P=1013.25)
    ao_p5 = models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=5.0, P=1013.25)
    assert ao_p5.value < ao_p0.value

    with pytest.raises(ValueError, match="finite"):
        models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=np.nan)


# 7. oxygen_attenuation non-negative when P < e (Pd < 0)
def test_oxygen_attenuation_non_negative_when_p_less_than_e():
    models.itu1853.change_version(2)
    ao = models.itu1853.oxygen_attenuation(40.4, -3.7, 20.0, 35.0, P=10.0, rho=20.0)
    assert ao.unit == u.dB
    assert np.isfinite(ao.value)
    assert ao.value >= 0.0
    assert ao.value == 0.0


# 8. Slant-path functions reject invalid elevation angles (el <= 0, el > 90, NaN, Inf)
@pytest.mark.parametrize("bad_el", [0.0, -5.0, 91.0, np.nan, np.inf])
def test_v2_slant_path_functions_reject_invalid_el(bad_el):
    models.itu1853.change_version(2)
    with pytest.raises(ValueError, match="Elevation angle"):
        models.itu1853.oxygen_attenuation(40.4, -3.7, 20.0, bad_el)
    with pytest.raises(ValueError, match="Elevation angle"):
        models.itu1853.water_vapour_attenuation_synthesis(40.4, -3.7, 20.0, bad_el, Ns=4, n=np.zeros(4))
    with pytest.raises(ValueError, match="Elevation angle"):
        models.itu1853.cloud_attenuation_synthesis(40.4, -3.7, 20.0, bad_el, Ns=4, n=np.array([50.0, 50.0, 0.0, 0.0]))


def test_terrestrial_rain_still_allows_zero_el():
    models.itu1853.change_version(2)
    ar = models.itu1853.terrestrial_rain_attenuation_synthesis(40.4, -3.7, 5.0, 20.0, 0.0, Ns=5, R001=35.0, n=np.full(5, 10.0))
    assert np.all(np.isfinite(ar.value))


# 9. cloud_liquid_water_synthesis v1 finite on extreme Gaussian input
def test_cloud_liquid_water_synthesis_v1_extreme_spike_finite():
    models.itu1853.change_version(1)
    L = models.itu1853.cloud_liquid_water_synthesis(40.4, -3.7, Ns=2, n=np.array([1500.0, 2000.0]))
    assert L.unit == u.kg / u.m**2
    assert np.all(np.isfinite(L.value))
    assert np.all(L.value > 0.0)


# 10. rain_attenuation_synthesis v0/v1 finite and warning-free on extreme Gaussian input
@pytest.mark.parametrize("version", [0, 1])
def test_rain_attenuation_synthesis_v0_v1_extreme_spike_finite(version):
    models.itu1853.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ar = models.itu1853.rain_attenuation_synthesis(40.4, -3.7, 20.0, 35.0, 0.5, Ns=1, n=np.array([50000.0]))
    assert ar.unit == u.dB
    assert np.all(np.isfinite(ar.value))
    overflow_warnings = [w for w in caught if "overflow" in str(w.message).lower()]
    assert not overflow_warnings


# 11. _prepare_sample_count validation (inf, nan, bool, incompatible units, 0-d arrays)
@pytest.mark.parametrize("bad_count", [np.inf, -np.inf, np.nan])
def test_sample_count_rejects_non_finite_ns_and_ts(bad_count):
    models.itu1853.change_version(2)
    with pytest.raises(ValueError):
        models.itu1853.scintillation_attenuation_synthesis(Ns=bad_count, Ts=1)
    with pytest.raises(ValueError):
        models.itu1853.scintillation_attenuation_synthesis(Ns=10, Ts=bad_count)


@pytest.mark.parametrize("bad_count", [True, False, np.bool_(True), "5"])
def test_sample_count_rejects_invalid_types(bad_count):
    models.itu1853.change_version(2)
    with pytest.raises((TypeError, ValueError)):
        models.itu1853.scintillation_attenuation_synthesis(Ns=bad_count, Ts=1)
    with pytest.raises((TypeError, ValueError)):
        models.itu1853.scintillation_attenuation_synthesis(Ns=10, Ts=bad_count)


def test_ns_rejects_incompatible_unit_and_accepts_dimensionless():
    models.itu1853.change_version(2)
    with pytest.raises(u.UnitConversionError):
        models.itu1853.scintillation_attenuation_synthesis(Ns=5 * u.m, Ts=1)

    res_dim = models.itu1853.scintillation_attenuation_synthesis(Ns=5 * u.dimensionless_unscaled, Ts=1)
    assert len(res_dim) == 5

    res_0d = models.itu1853.scintillation_attenuation_synthesis(Ns=np.array(5), Ts=np.array(1))
    assert len(res_0d) == 5
