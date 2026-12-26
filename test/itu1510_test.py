import astropy.units as u
import numpy as np
import pytest

import itur
from itur import models
from itur.models import itu1510

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation1510(HermeticTestCase):
    MODEL_VERSIONS = {"itu1510": 1}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1]

    @staticmethod
    def test_all_functions_1510():
        lat = 51
        lon = -63

        models.itu1510.surface_mean_temperature(lat, lon)
        models.itu1510.surface_mean_temperature([lat, lat], [lon, lon])

        if models.itu1510.get_version() == 1:
            for m in range(1, 13):
                models.itu1510.surface_month_mean_temperature(lat, lon, m)
                models.itu1510.surface_month_mean_temperature([lat, lat], [lon, lon], m)
                models.itu1510.surface_month_mean_temperature([lat, lat], [lon, lon], [m, m])

    def test_1510(self):
        for version in self.versions:
            models.itu1510.change_version(version)
            self.test_all_functions_1510()
            self.assertEqual(models.itu1510.get_version(), version)

    def test_v0_bilinear_quantity_broadcast_and_month_validation(self):
        # P.1510-0 uses bilinear interpolation (no +39.8 K bicubic boundary blowup)
        models.itu1510.change_version(0)
        t_pole = models.itu1510.surface_mean_temperature(89.5, 0.5)
        self.assertAlmostEqual(t_pole.value, 258.7667, places=3)
        t_lon = models.itu1510.surface_mean_temperature(51.5, -0.14)
        self.assertAlmostEqual(t_lon.value, 282.7240, places=3)
        self.assertTrue(np.isnan(models.itu1510.surface_mean_temperature(np.nan, 0.0).value))

        # Quantity angles and scalar+array broadcasting
        models.itu1510.change_version(1)
        t_ref = models.itu1510.surface_mean_temperature(45.0, 90.0)
        t_deg = models.itu1510.surface_mean_temperature(45.0 * itur.u.deg, 90.0 * itur.u.deg)
        t_rad = models.itu1510.surface_mean_temperature((np.pi / 4) * itur.u.rad, (np.pi / 2) * itur.u.rad)
        self.assertAlmostEqual(t_deg.value, t_ref.value, places=10)
        self.assertAlmostEqual(t_rad.value, t_ref.value, places=10)

        t_mix = models.itu1510.surface_mean_temperature(51.5, np.array([-0.14, 12.49]))
        self.assertEqual(t_mix.shape, (2,))

        # Out-of-range integer month index m raises ValueError
        for bad_m in (0, 13, -1, np.int64(0), np.int64(13)):
            with self.assertRaises(ValueError):
                models.itu1510.surface_month_mean_temperature(51.5, -0.14, bad_m)

        # Invalid-type month index m raises TypeError (including bool/float/str/None)
        for bad_m in (1.5, True, False, np.bool_(True), "1", None):
            with self.assertRaises(TypeError):
                models.itu1510.surface_month_mean_temperature(51.5, -0.14, bad_m)

    def test_v0_month_not_implemented_and_scalar_lat_array_lon(self):
        # _ITU1510_1_.surface_mean_temperature direct call
        inst1 = models.itu1510._ITU1510_1_()
        t_dir = inst1.surface_mean_temperature(np.array([51.5]), np.array([-0.14]))
        self.assertEqual(t_dir.shape, (1,))

        # Scalar lat + array lon in surface_month_mean_temperature
        t_mix = models.itu1510.surface_month_mean_temperature(51.5, np.array([-0.14, 12.49]), 1)
        self.assertEqual(t_mix.shape, (2,))

        # P.1510-0 raises NotImplementedError for monthly mean temperature
        models.itu1510.change_version(0)
        with self.assertRaises(NotImplementedError):
            models.itu1510.surface_month_mean_temperature(51.5, -0.14, 1)


@pytest.fixture(autouse=True)
def _restore_itu1510_version():
    original_version = itu1510.get_version()
    yield
    itu1510.change_version(original_version)


@pytest.mark.parametrize("version", [0, 1])
@pytest.mark.parametrize(
    ("lat", "lon"),
    [
        (None, 0.0),
        ([40.0, None], [0.0, 10.0]),
        (np.array([None, 40.0], dtype=object), np.array([0.0, 10.0])),
        (40.0, None),
        ([40.0, 50.0], [0.0, None]),
        (np.array([40.0, 50.0]), np.array([None, 0.0], dtype=object)),
        ((None, None), (0.0, 10.0)),
        (40.0, (None, None)),
    ],
)
def test_none_coordinates_raise_type_error(version, lat, lon):
    itu1510.change_version(version)
    with pytest.raises(TypeError):
        itu1510.surface_mean_temperature(lat, lon)


@pytest.mark.parametrize("version", [0, 1])
@pytest.mark.parametrize(
    ("lat", "lon"),
    [
        (None, 0.0),
        ([40.0, None], [0.0, 10.0]),
        (np.array([None, 40.0], dtype=object), 0.0),
        (40.0, None),
        (40.0, [0.0, None]),
    ],
)
def test_monthly_none_coordinates_raise_type_error(version, lat, lon):
    itu1510.change_version(version)
    with pytest.raises(TypeError):
        itu1510.surface_month_mean_temperature(lat, lon, 1)


@pytest.mark.parametrize("empty_m", [[], (), np.array([], dtype=int)])
def test_v0_empty_month_raises_not_implemented(empty_m):
    itu1510.change_version(0)
    with pytest.raises(NotImplementedError):
        itu1510.surface_month_mean_temperature(40.0, -70.0, empty_m)


@pytest.mark.parametrize(
    "month_qty",
    [
        1 * u.one,
        12 * u.dimensionless_unscaled,
        np.array([1, 2]) * u.one,
        [1 * u.one, 2 * u.one],
        [1, 2 * u.one],
    ],
)
def test_v1_month_quantity_raises_clean_type_error(month_qty):
    itu1510.change_version(1)
    with pytest.raises(TypeError, match="Month index m must be an integer between 1 and 12"):
        itu1510.surface_month_mean_temperature(40.0, -70.0, month_qty)


def test_v0_month_quantity_raises_not_implemented():
    itu1510.change_version(0)
    with pytest.raises(NotImplementedError):
        itu1510.surface_month_mean_temperature(40.0, -70.0, 1 * u.one)


@pytest.mark.parametrize("bad_version", [True, False, np.bool_(True), 1.0, 0.0, np.float64(1.0), "1", None])
def test_change_version_rejects_non_integer_types(bad_version):
    with pytest.raises(TypeError):
        itu1510.change_version(bad_version)


@pytest.mark.parametrize("valid_version", [0, 1, np.int64(0), np.int64(1)])
def test_change_version_accepts_integer_types(valid_version):
    itu1510.change_version(valid_version)
    assert itu1510.get_version() == int(valid_version)


def test_change_version_rejects_unknown_integers():
    for bad_version in (-1, 2):
        with pytest.raises(ValueError):
            itu1510.change_version(bad_version)


@pytest.mark.parametrize("version", [0, 1])
@pytest.mark.parametrize(
    ("lat", "lon"),
    [
        (True, 0.0),
        (40.0, False),
        (np.bool_(True), 0.0),
        (np.array([True, False]), np.array([0.0, 10.0])),
        ([40.0, True], [0.0, 10.0]),
        (True * u.deg, 0.0 * u.deg),
        (40.0 + 5j, 0.0),
        (40.0, 10.0 + 0j),
        (np.array([40.0, 40.0 + 5j]), np.array([0.0, 10.0])),
        ((40.0 + 5j) * u.deg, 0.0 * u.deg),
        (np.array([40.0, True], dtype=object), np.array([0.0, 10.0])),
        (np.array([40.0, 1.0 + 2j], dtype=object), np.array([0.0, 10.0])),
        ([[40.0, 50.0], [60.0, True]], [[0.0, 10.0], [20.0, 30.0]]),
    ],
)
def test_bool_and_complex_coordinates_rejected(version, lat, lon):
    itu1510.change_version(version)
    with pytest.raises(TypeError):
        itu1510.surface_mean_temperature(lat, lon)


@pytest.mark.parametrize(
    ("lat", "lon"),
    [
        (True, 0.0),
        (40.0 + 5j, 0.0),
        (40.0, False),
        (40.0, 10.0 + 2j),
    ],
)
def test_monthly_bool_and_complex_coordinates_rejected(lat, lon):
    itu1510.change_version(1)
    with pytest.raises(TypeError):
        itu1510.surface_month_mean_temperature(lat, lon, 1)


def test_valid_coordinates_and_empty_inputs_still_work():
    itu1510.change_version(1)
    res_scalar = itu1510.surface_mean_temperature(40.0, -70.0)
    assert np.isfinite(res_scalar.value)
    assert res_scalar.unit == u.Kelvin

    res_qty = itu1510.surface_mean_temperature(np.array([40.0, 50.0]), np.array([0.0, 10.0]) * u.deg)
    assert res_qty.shape == (2,)
    assert np.all(np.isfinite(res_qty.value))

    res_obj = itu1510.surface_mean_temperature(np.array([40.0, 50.0], dtype=object), np.array([-70.0, -60.0], dtype=object))
    assert res_obj.shape == (2,)
    assert np.all(np.isfinite(res_obj.value))

    res_nan = itu1510.surface_mean_temperature(np.nan, 0.0)
    assert np.isnan(res_nan.value)

    res_empty_m = itu1510.surface_month_mean_temperature(40.0, -70.0, [])
    assert res_empty_m.shape == (0,)
    assert res_empty_m.unit == u.Kelvin

    res_empty_coords = itu1510.surface_month_mean_temperature(np.array([], dtype=float), np.array([], dtype=float), 1)
    assert res_empty_coords.shape == (0,)
    assert res_empty_coords.unit == u.Kelvin
