import importlib
import os
import sys
import unittest as test
import warnings
from pathlib import Path

import numpy as np
import pytest
from astropy import units as u

import itur
from itur import models
from itur.models import itu618, itu676, itu835, itu836, itu1510

try:
    from test.hermetic import SLANT_PATH_VERSIONS, HermeticTestCase
except ImportError:
    from hermetic import SLANT_PATH_VERSIONS, HermeticTestCase

basepath = Path(__file__).resolve().parent
test_data = basepath / "test_data"


def suite():
    """A test suite for the ITU-P Recommendations. Recommendations tested:"""
    suite = test.TestSuite()
    from test.itu453_test import TestFunctionsRecommendation453
    from test.itu525_test import TestFunctionsRecommendation525
    from test.itu530_test import TestFunctionsRecommendation530
    from test.itu618_test import TestFunctionsRecommendation618
    from test.itu676_test import TestFunctionsRecommendation676
    from test.itu833_test import TestFunctionsRecommendation833
    from test.itu835_test import TestFunctionsRecommendation835
    from test.itu836_test import TestFunctionsRecommendation836
    from test.itu837_test import TestFunctionsRecommendation837
    from test.itu838_test import TestFunctionsRecommendation838
    from test.itu839_test import TestFunctionsRecommendation839
    from test.itu840_test import TestFunctionsRecommendation840
    from test.itu841_test import TestFunctionsRecommendation841
    from test.itu1510_test import TestFunctionsRecommendation1510
    from test.itu1511_test import TestFunctionsRecommendation1511
    from test.itu1623_test import TestFunctionsRecommendation1623
    from test.itu1815_test import TestFunctionsRecommendation1815
    from test.itu1853_test import TestFunctionsRecommendation1853
    from test.itu2108_test import TestFunctionsRecommendation2108
    from test.itu2109_test import TestFunctionsRecommendation2109
    from test.itu2145_test import TestFunctionsRecommendation2145

    # Test valid versions
    suite.addTest(TestVersions("test_change_to_not_implemented_versions"))

    # For each version test all functions for vectorization and for
    suite.addTest(TestFunctionsRecommendation453("test_453"))
    suite.addTest(TestFunctionsRecommendation525("test_525"))
    suite.addTest(TestFunctionsRecommendation530("test_530"))
    suite.addTest(TestFunctionsRecommendation618("test_618"))
    suite.addTest(TestFunctionsRecommendation676("test_676"))
    suite.addTest(TestFunctionsRecommendation833("test_833"))
    suite.addTest(TestFunctionsRecommendation835("test_835"))
    suite.addTest(TestFunctionsRecommendation835("test_standard_pressure_integer_altitude"))
    suite.addTest(TestFunctionsRecommendation836("test_836"))
    suite.addTest(TestFunctionsRecommendation837("test_837"))
    suite.addTest(TestFunctionsRecommendation838("test_838"))
    suite.addTest(TestFunctionsRecommendation839("test_839"))
    suite.addTest(TestFunctionsRecommendation840("test_840"))
    suite.addTest(TestFunctionsRecommendation841("test_841"))
    suite.addTest(TestFunctionsRecommendation1510("test_1510"))
    suite.addTest(TestFunctionsRecommendation1511("test_1511"))
    suite.addTest(TestFunctionsRecommendation1623("test_1623"))
    suite.addTest(TestFunctionsRecommendation1623("test_fade_depth_array_targets"))
    suite.addTest(TestFunctionsRecommendation1815("test_1815"))
    suite.addTest(TestFunctionsRecommendation1853("test_1853"))
    suite.addTest(TestFunctionsRecommendation1853("test_sample_arguments_accept_quantities"))
    suite.addTest(TestFunctionsRecommendation2108("test_2108"))
    suite.addTest(TestFunctionsRecommendation2109("test_2109"))
    suite.addTest(TestFunctionsRecommendation2145("test_2145"))

    # Basic import module functionality
    suite.addTest(TestImportModules("test_import_itur"))
    suite.addTest(TestImportModules("test_import_itur_utils"))
    suite.addTest(TestImportModules("test_import_itur_plotting"))
    suite.addTest(TestImportModules("test_import_itur_models"))
    suite.addTest(TestImportModules("test_import_itur_models_2145"))
    suite.addTest(TestImportModules("test_import_itur_models_2109"))
    suite.addTest(TestImportModules("test_import_itur_models_2108"))
    suite.addTest(TestImportModules("test_import_itur_models_1853"))
    suite.addTest(TestImportModules("test_import_itur_models_1815"))
    suite.addTest(TestImportModules("test_import_itur_models_1623"))
    suite.addTest(TestImportModules("test_import_itur_models_1511"))
    suite.addTest(TestImportModules("test_import_itur_models_1510"))
    suite.addTest(TestImportModules("test_import_itur_models_1144"))
    suite.addTest(TestImportModules("test_import_itur_models_453"))
    suite.addTest(TestImportModules("test_import_itur_models_525"))
    suite.addTest(TestImportModules("test_import_itur_models_530"))
    suite.addTest(TestImportModules("test_import_itur_models_618"))
    suite.addTest(TestImportModules("test_import_itur_models_676"))
    suite.addTest(TestImportModules("test_import_itur_models_833"))
    suite.addTest(TestImportModules("test_import_itur_models_835"))
    suite.addTest(TestImportModules("test_import_itur_models_836"))
    suite.addTest(TestImportModules("test_import_itur_models_837"))
    suite.addTest(TestImportModules("test_import_itur_models_838"))
    suite.addTest(TestImportModules("test_import_itur_models_839"))
    suite.addTest(TestImportModules("test_import_itur_models_840"))
    suite.addTest(TestImportModules("test_import_itur_models_841"))

    # Test version of itur
    suite.addTest(TestImportModules("test_version"))

    # Test slant_path_attenuation calls
    suite.addTest(TestIturMainFunctions("test_slant_path_attenuation"))
    suite.addTest(TestIturMainFunctions("test_slant_path_attenuation_p_below"))
    suite.addTest(TestIturMainFunctions("test_slant_path_attenuation_p_above"))
    suite.addTest(TestIturMainFunctions("test_slant_path_attenuation_without_rain"))
    suite.addTest(TestIturMainFunctions("test_slant_path_attenuation_without_gas"))
    suite.addTest(TestIturMainFunctions("test_slant_path_attenuation_without_clouds"))
    suite.addTest(TestIturMainFunctions("test_slant_path_attenuation_without_scintillation"))

    # Test utils library
    suite.addTest(TestIturUtils("test_read_file_npz"))
    suite.addTest(TestIturUtils("test_read_file_npy"))
    suite.addTest(TestIturUtils("test_read_file_txt"))
    suite.addTest(TestIturUtils("test_read_file_txt_as_txt"))
    suite.addTest(TestIturUtils("test_distance_wsg84"))
    suite.addTest(TestIturUtils("test_distance_haversine"))
    suite.addTest(TestIturUtils("test_prepare_quantity"))
    suite.addTest(TestIturUtils("test_prepare_output_array"))
    suite.addTest(TestIturUtils("test_regular_lat_lon_grid"))

    return suite


class TestVersions(HermeticTestCase):
    def test_change_to_not_implemented_versions(self):

        for i in range(4):
            self.assertRaises(ValueError, models.itu453.change_version, i)
        self.assertRaises(ValueError, models.itu453.change_version, 15)

        self.assertRaises(ValueError, models.itu525.change_version, -1)
        self.assertRaises(ValueError, models.itu525.change_version, 6)

        for i in range(5):
            self.assertRaises(ValueError, models.itu530.change_version, i)
        self.assertRaises(ValueError, models.itu530.change_version, 20)

        for i in range(3):
            self.assertRaises(ValueError, models.itu618.change_version, i)
        self.assertRaises(ValueError, models.itu618.change_version, 15)

        self.assertRaises(ValueError, models.itu839.change_version, -1)
        self.assertRaises(ValueError, models.itu839.change_version, 5)

        self.assertRaises(ValueError, models.itu676.change_version, -1)
        self.assertRaises(ValueError, models.itu676.change_version, 14)

        for i in (0, 1, 11):
            self.assertRaises(ValueError, models.itu833.change_version, i)

        self.assertRaises(ValueError, models.itu835.change_version, 0)
        self.assertRaises(ValueError, models.itu835.change_version, 8)

        for i in range(1, 4):
            self.assertRaises(ValueError, models.itu836.change_version, i)

        for i in range(5):
            self.assertRaises(ValueError, models.itu837.change_version, i)
        self.assertRaises(ValueError, models.itu837.change_version, 9)

        for i in (0, 10):
            self.assertRaises(ValueError, models.itu840.change_version, i)

        self.assertRaises(ValueError, models.itu841.change_version, -1)
        self.assertRaises(ValueError, models.itu841.change_version, 8)

        for i in range(3):
            self.assertRaises(ValueError, models.itu1144.change_version, i)
        self.assertRaises(ValueError, models.itu1144.change_version, -1)
        self.assertRaises(ValueError, models.itu1144.change_version, 14)

        self.assertRaises(ValueError, models.itu678.change_version, 1)
        self.assertRaises(ValueError, models.itu678.change_version, 4)
        self.assertRaises(ValueError, models.itu1510.change_version, 2)
        self.assertRaises(ValueError, models.itu1511.change_version, 99)
        self.assertRaises(ValueError, models.itu1623.change_version, 2)
        self.assertRaises(ValueError, models.itu1815.change_version, 0)
        self.assertRaises(ValueError, models.itu1815.change_version, 2)
        self.assertRaises(ValueError, models.itu1853.change_version, 3)
        self.assertRaises(ValueError, models.itu2108.change_version, -1)
        self.assertRaises(ValueError, models.itu2108.change_version, 3)
        self.assertRaises(ValueError, models.itu2109.change_version, -1)
        self.assertRaises(ValueError, models.itu2109.change_version, 3)
        self.assertRaises(ValueError, models.itu2145.change_version, 1)

    def test_hermetic_version_isolation(self):
        # Verify every model listed in itur.models.__all__ is attached to models
        for name in models.__all__:
            self.assertTrue(hasattr(models, name), f"Missing models.{name}")

        # Verify HermeticTestCase restores all modified versions after a test
        before = {
            "itu676": models.itu676.get_version(),
            "itu840": models.itu840.get_version(),
            "itu1511": models.itu1511.get_version(),
        }

        class _MutatingCase(HermeticTestCase):
            MODEL_VERSIONS = {"itu676": 11, "itu840": 7, "itu1511": 1}

            def test_mutate(self):
                self.assertEqual(models.itu676.get_version(), 11)
                self.assertEqual(models.itu840.get_version(), 7)
                self.assertEqual(models.itu1511.get_version(), 1)
                models.itu676.change_version(12)

        res = test.TestResult()
        _MutatingCase("test_mutate").run(res)
        self.assertTrue(res.wasSuccessful())
        self.assertEqual(models.itu676.get_version(), before["itu676"])
        self.assertEqual(models.itu840.get_version(), before["itu840"])
        self.assertEqual(models.itu1511.get_version(), before["itu1511"])


class TestImportModules(HermeticTestCase):
    """Tests that all submodules are imporable."""

    @staticmethod
    def test_version():
        import itur as itu

        print(itu.__version__)

    @staticmethod
    def test_import_itur():
        mod = importlib.import_module("itur")
        assert mod is not None

    @staticmethod
    def test_import_itur_utils():
        mod = importlib.import_module("itur.utils")
        assert mod is not None

    @staticmethod
    def test_import_itur_plotting():
        mod = importlib.import_module("itur.plotting")
        assert mod is not None

    @staticmethod
    def test_import_itur_models():
        mod = importlib.import_module("itur.models")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_1144():
        mod = importlib.import_module("itur.models.itu1144")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_1510():
        mod = importlib.import_module("itur.models.itu1510")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_1511():
        mod = importlib.import_module("itur.models.itu1511")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_1623():
        mod = importlib.import_module("itur.models.itu1623")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_1815():
        mod = importlib.import_module("itur.models.itu1815")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_1853():
        mod = importlib.import_module("itur.models.itu1853")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_453():
        mod = importlib.import_module("itur.models.itu453")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_525():
        mod = importlib.import_module("itur.models.itu525")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_530():
        mod = importlib.import_module("itur.models.itu530")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_618():
        mod = importlib.import_module("itur.models.itu618")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_676():
        mod = importlib.import_module("itur.models.itu676")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_833():
        mod = importlib.import_module("itur.models.itu833")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_835():
        mod = importlib.import_module("itur.models.itu835")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_836():
        mod = importlib.import_module("itur.models.itu836")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_837():
        mod = importlib.import_module("itur.models.itu837")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_838():
        mod = importlib.import_module("itur.models.itu838")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_839():
        mod = importlib.import_module("itur.models.itu839")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_840():
        mod = importlib.import_module("itur.models.itu840")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_841():
        mod = importlib.import_module("itur.models.itu841")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_2108():
        mod = importlib.import_module("itur.models.itu2108")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_2109():
        mod = importlib.import_module("itur.models.itu2109")
        assert mod is not None

    @staticmethod
    def test_import_itur_models_2145():
        mod = importlib.import_module("itur.models.itu2145")
        assert mod is not None


class TestIturMainFunctions(HermeticTestCase):
    MODEL_VERSIONS = SLANT_PATH_VERSIONS

    def setUp(self):
        super().setUp()
        self.lat = 0
        self.lon = 0
        self.f = 22 * u.GHz
        self.el = 45
        self.p = 0.01
        self.D = 1

    def test_slant_path_attenuation(self):
        itur.atmospheric_attenuation_slant_path(lat=self.lat, lon=self.lon, f=self.f, el=self.el, p=self.p, D=self.D)

    @test.skipIf(sys.version_info[0] < 3, "Only supported in Python 3+")
    def test_slant_path_attenuation_p_below(self):
        with self.assertWarns(RuntimeWarning):
            itur.atmospheric_attenuation_slant_path(lat=self.lat, lon=self.lon, f=self.f, el=self.el, p=1e-4, D=self.D)

    @test.skipIf(sys.version_info[0] < 3, "Only supported in Python 3+")
    def test_slant_path_attenuation_p_above(self):
        with self.assertWarns(RuntimeWarning):
            itur.atmospheric_attenuation_slant_path(lat=self.lat, lon=self.lon, f=self.f, el=self.el, p=90, D=self.D)

    def test_slant_path_attenuation_without_rain(self):
        itur.atmospheric_attenuation_slant_path(
            lat=self.lat, lon=self.lon, f=self.f, el=self.el, p=self.p, D=self.D, include_rain=False
        )

    def test_slant_path_attenuation_without_clouds(self):
        itur.atmospheric_attenuation_slant_path(
            lat=self.lat, lon=self.lon, f=self.f, el=self.el, p=self.p, D=self.D, include_clouds=False
        )

    def test_slant_path_attenuation_without_gas(self):
        itur.atmospheric_attenuation_slant_path(
            lat=self.lat, lon=self.lon, f=self.f, el=self.el, p=self.p, D=self.D, include_gas=False
        )

    def test_slant_path_attenuation_without_scintillation(self):
        itur.atmospheric_attenuation_slant_path(
            lat=self.lat, lon=self.lon, f=self.f, el=self.el, p=self.p, D=self.D, include_scintillation=False
        )

    def test_import_does_not_mutate_numpy_errstate(self):
        import subprocess

        repo_root = str(Path(__file__).resolve().parent.parent)
        env = os.environ.copy()
        existing_pp = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = f"{repo_root}{os.pathsep}{existing_pp}" if existing_pp else repo_root
        code = (
            "import numpy as np; "
            "default_divide = np.geterr()['divide']; "
            "assert default_divide != 'ignore', f'unexpected default: {default_divide}'; "
            "import itur; "
            "after_divide = np.geterr()['divide']; "
            "assert after_divide == default_divide, "
            "f'import itur mutated np.geterr()[\"divide\"]: {default_divide} -> {after_divide}'"
        )
        result = subprocess.run(
            [sys.executable, "-c", code],
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            result.returncode,
            0,
            msg=f"Subprocess failed: stdout={result.stdout!r}, stderr={result.stderr!r}",
        )

    def test_public_exports_in_all(self):
        expected = {
            "__version__",
            "utils",
            "plotting",
            "models",
            "atmospheric_attenuation_slant_path",
            "download_data",
            "get_data_dir",
            "clear_data_cache",
            "DataUnavailableError",
        }
        self.assertTrue(expected.issubset(set(itur.__all__)))
        for name in itur.__all__:
            self.assertTrue(
                hasattr(itur, name),
                f"itur.__all__ lists {name!r}, which is missing from itur",
            )

    def test_slant_path_explicit_met_params_v14_and_v13(self):
        # Verify explicit bare numeric T (deg C), P (hPa), rho (g/m^3), H (%)
        # match astropy Quantity equivalents under both P.618-14 and P.618-13.
        for v618, v676 in [(14, 13), (13, 12)]:
            models.itu618.change_version(v618)
            models.itu676.change_version(v676)
            a_bare = itur.atmospheric_attenuation_slant_path(
                51.5,
                -0.14,
                20.0,
                30.0,
                1.0,
                1.0,
                T=15.0,
                P=1013.25,
                rho=7.5,
                H=60.0,
            )
            a_qty = itur.atmospheric_attenuation_slant_path(
                51.5,
                -0.14,
                20.0 * u.GHz,
                30.0 * u.deg,
                1.0,
                1.0 * u.m,
                T=288.15 * u.K,
                P=1013.25 * u.hPa,
                rho=7.5 * u.g / u.m**3,
                H=60.0 * u.percent,
            )
            self.assertAlmostEqual(a_bare.value, a_qty.value, places=10)
            self.assertTrue(np.isfinite(a_bare.value))
            self.assertGreater(a_bare.value, 0.0)


class TestIturUtils(HermeticTestCase):
    def test_read_file_npy(self):
        path = test_data / "v3_esalat.npy"
        itur.utils.load_data(path)

    def test_read_file_npz(self):
        path = test_data / "v3_esalat.npz"
        itur.utils.load_data(path)

    def test_read_file_txt(self):
        path = test_data / "v12_lines_oxygen.txt"
        itur.utils.load_data(path, skip_header=1)

    def test_read_file_txt_as_txt(self):
        path = test_data / "v12_lines_oxygen.txt"
        itur.utils.load_data(path, is_text=True)

    def test_load_data_unsupported_extension(self):
        import tempfile

        with tempfile.TemporaryDirectory() as tmpdir:
            bad_path = Path(tmpdir) / "unsupported.csv"
            with bad_path.open("w") as fh:
                fh.write("1,2,3\n")
            with self.assertRaisesRegex(ValueError, "Unsupported file extension"):
                itur.utils.load_data(bad_path)

    def test_distance_haversine(self):
        val = itur.utils.compute_distance_earth_to_earth_haversine(lat_p=0, lon_p=0, lat_grid=10, lon_grid=10)
        np.testing.assert_allclose(val, 1568.5205567985759)

        val = itur.utils.compute_distance_earth_to_earth_haversine(
            lat_p=0, lon_p=0, lat_grid=np.array([10, 20]), lon_grid=np.array([10, 20])
        )
        np.testing.assert_allclose(val, np.array([1568.5205567985759, 3112.445040079722]))

        val = itur.utils.compute_distance_earth_to_earth_haversine(
            lat_p=0, lon_p=0, lat_grid=np.array([[10], [20]]), lon_grid=np.array([[10], [20]])
        )
        np.testing.assert_allclose(val, np.array([[1568.5205567985759], [3112.445040079722]]))

    def test_distance_wsg84(self):
        val = itur.utils.compute_distance_earth_to_earth(lat_p=0, lon_p=0, lat_grid=10, lon_grid=10, method="WGS84")
        self.assertAlmostEqual(val, 1565.10909921789)

        val = itur.utils.compute_distance_earth_to_earth(
            lat_p=0, lon_p=0, lat_grid=np.array([10, 20]), lon_grid=np.array([10, 20]), method="WGS84"
        )
        np.testing.assert_allclose(val, np.array([1565.10909922, 3106.12677679]))

        val = itur.utils.compute_distance_earth_to_earth(
            lat_p=0, lon_p=0, lat_grid=np.array([[10], [20]]), lon_grid=np.array([[10], [20]]), method="WGS84"
        )
        np.testing.assert_allclose(val, np.array([[1565.10909922], [3106.12677679]]))

    def test_elevation_angle_against_vectors(self):
        """Compare with the angle between the local vertical and the line of sight, on both sides of the horizon."""

        def unit(lat, lon):
            lat, lon = np.deg2rad(lat), np.deg2rad(lon)
            return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)

        radius = 6371.0
        lat, lon = np.meshgrid(np.arange(-85, 86, 17.0), np.arange(-175, 176, 25.0))
        for h, lat_s, lon_s in ((550, 40, -3), (1200, -60, 150), (35786, 0, -77)):
            up = unit(lat, lon)
            sight = (radius + h) * unit(lat_s, lon_s) - radius * up
            expected = np.rad2deg(np.arcsin(np.sum(sight * up, axis=-1) / np.linalg.norm(sight, axis=-1)))
            self.assertTrue((expected < 0).any() and (expected > 0).any())
            np.testing.assert_allclose(itur.utils.elevation_angle(h, lat_s, lon_s, lat, lon), expected, atol=1e-6)

        # Overhead, and seen from the opposite side of the Earth
        np.testing.assert_allclose(itur.utils.elevation_angle(35786, 0, 0, [0, 0], [0, 180]), [90, -90], atol=1e-6)

        # A moving satellite and one station, with units
        el = itur.utils.elevation_angle(550 * itur.u.km, 0, np.array([0.0, 40.0]), 0, 0)
        self.assertTrue(el[0] > 89.9 and el[1] < 0)

    def test_distance_method_dispatch(self):
        from unittest import mock

        haversine_expected = 1568.5205567985759
        wgs84_expected = 1565.10909921789

        # Explicit Haversine on scalar and array inputs (case-insensitive)
        val_hav = itur.utils.compute_distance_earth_to_earth(lat_p=0, lon_p=0, lat_grid=10, lon_grid=10, method="Haversine")
        np.testing.assert_allclose(val_hav, haversine_expected)

        val_hav_lower = itur.utils.compute_distance_earth_to_earth(
            lat_p=0, lon_p=0, lat_grid=np.array([10, 20]), lon_grid=np.array([10, 20]), method="haversine"
        )
        np.testing.assert_allclose(val_hav_lower, np.array([1568.5205567985759, 3112.445040079722]))

        # Explicit WGS84 (case-insensitive)
        val_wgs = itur.utils.compute_distance_earth_to_earth(lat_p=0, lon_p=0, lat_grid=10, lon_grid=10, method="wgs84")
        np.testing.assert_allclose(val_wgs, wgs84_expected)

        # Invalid method raises ValueError
        with self.assertRaises(ValueError):
            itur.utils.compute_distance_earth_to_earth(lat_p=0, lon_p=0, lat_grid=10, lon_grid=10, method="invalid")
        with self.assertRaises(ValueError):
            itur.utils.compute_distance_earth_to_earth(lat_p=0, lon_p=0, lat_grid=10, lon_grid=10, method=123)

        # Automatic dispatch: small grid (< 100_000 points) uses WGS84
        val_auto_small = itur.utils.compute_distance_earth_to_earth(
            lat_p=0, lon_p=0, lat_grid=np.full((2, 2), 10.0), lon_grid=np.full((2, 2), 10.0), method=None
        )
        np.testing.assert_allclose(val_auto_small, wgs84_expected)

        # Automatic dispatch: large grid (np.size(lat_grid) >= 100_000) uses Haversine
        large_lat = np.full((500, 200), 10.0)
        large_lon = np.full((500, 200), 10.0)
        with mock.patch.object(
            itur.utils,
            "compute_distance_earth_to_earth_wgs84",
            side_effect=AssertionError("WGS84 should not be called for >= 100,000 points"),
        ):
            val_auto_large = itur.utils.compute_distance_earth_to_earth(
                lat_p=0, lon_p=0, lat_grid=large_lat, lon_grid=large_lon, method=None
            )
        self.assertEqual(val_auto_large.shape, (500, 200))
        np.testing.assert_allclose(val_auto_large[0, 0], haversine_expected)

        # __NUMERIC_TYPES__ is a tuple and supports numpy numeric types
        self.assertIsInstance(itur.utils.__NUMERIC_TYPES__, tuple)
        self.assertIsInstance(np.float32(1.0), itur.utils.__NUMERIC_TYPES__)
        self.assertEqual(
            itur.utils.prepare_quantity(np.float32(2.5), units=itur.u.m),
            np.float32(2.5),
        )

    def test_prepare_quantity(self):
        # Test temperature conversion
        val = itur.utils.prepare_quantity((273.15, 373.15) * itur.u.K, units=itur.u.Celsius)
        np.testing.assert_array_equal(val, np.array([0, 100]))

        # Test individual numbers
        val = itur.utils.prepare_quantity(1, units=itur.u.m)
        self.assertEqual(val, 1)

        val = itur.utils.prepare_quantity(1 * itur.u.km, units=itur.u.m)
        self.assertEqual(val, 1000)

        val = itur.utils.prepare_quantity(None, units=itur.u.m)
        self.assertEqual(val, None)

        # Test tuples of values
        val = itur.utils.prepare_quantity((1, 2), units=itur.u.m)
        np.testing.assert_array_equal(val, np.array([1, 2]))

        val = itur.utils.prepare_quantity((1, 2) * itur.u.km, units=itur.u.m)
        np.testing.assert_array_equal(val, np.array([1000, 2000]))

        # Test numpy arrays
        val = itur.utils.prepare_quantity(np.array([1, 2]), units=itur.u.m)
        np.testing.assert_array_equal(val, np.array([1, 2]))

        val = itur.utils.prepare_quantity(np.array([1, 2]) * itur.u.km, units=itur.u.m)
        np.testing.assert_array_equal(val, np.array([1000, 2000]))

        # Test lists of values
        val = itur.utils.prepare_quantity([1, 2], units=itur.u.m)
        np.testing.assert_array_equal(val, np.array([1, 2]))

        val = itur.utils.prepare_quantity([1, 2] * itur.u.km, units=itur.u.m)
        np.testing.assert_array_equal(val, np.array([1000, 2000]))

        # Check that invalid formats raise an exception
        with self.assertRaises(ValueError):
            itur.utils.prepare_quantity({}, units=itur.u.m)

    def test_prepare_output_array(self):
        out_array = np.array([[1, 2], [3, 4]])

        # Check values without units
        val = itur.utils.prepare_output_array(out_array, type_input=list)
        self.assertEqual(val, out_array.tolist())

        val = itur.utils.prepare_output_array(out_array, type_input=np.ndarray)
        np.testing.assert_array_equal(val, out_array)

        val = itur.utils.prepare_output_array(5, type_input=float)
        self.assertEqual(val, 5.0)

        val = itur.utils.prepare_output_array([5, 10], type_input=list)
        self.assertEqual(val, [5, 10])

        # Check values with units
        val = itur.utils.prepare_output_array(5 * itur.u.m, type_input=float)
        self.assertEqual(val, 5.0 * itur.u.m)

        val = itur.utils.prepare_output_array([5, 10] * itur.u.m, type_input=list)
        np.testing.assert_array_equal(val, [5, 10] * itur.u.m)

        val = itur.utils.prepare_output_array(out_array * itur.u.m, type_input=list)
        np.testing.assert_array_equal(val, out_array.tolist() * itur.u.m)

        val = itur.utils.prepare_output_array(out_array * itur.u.m, type_input=np.ndarray)
        np.testing.assert_array_equal(val, out_array.tolist() * itur.u.m)

    def test_regular_lat_lon_grid(self):
        itur.utils.regular_lat_lon_grid(lon_start_0=True)
        itur.utils.regular_lat_lon_grid(lon_start_0=False)

    def test_validate_real_numeric(self):
        itur.utils.validate_real_numeric(1.5, "x")
        itur.utils.validate_real_numeric([1.0, 2.0] * u.deg, "x")
        for bad in (None, True, np.bool_(False), 1 + 2j, [1.0, None], [1.0, True], [1.0, 1j], np.array([1.0, 2j])):
            with self.assertRaises(TypeError):
                itur.utils.validate_real_numeric(bad, "x")
        itur.utils.validate_real_numeric(True, "x", reject_bool=False)
        itur.utils.validate_real_numeric(None, "x", reject_none=False)

    def test_as_real_float_array(self):
        np.testing.assert_array_equal(itur.utils.as_real_float_array([1, 2], "x"), np.array([1.0, 2.0]))
        for bad in (None, 1 + 2j, [1.0, None], np.array([1.0, None], dtype=object), np.array([1.0, 2j])):
            with self.assertRaises(TypeError):
                itur.utils.as_real_float_array(bad, "x")
        with self.assertRaises(TypeError):
            itur.utils.as_real_float_array(True, "x", reject_bool=True)
        masked = np.ma.array([1.0, 2.0, 3.0], mask=[False, True, False])
        filled = itur.utils.as_real_float_array(masked, "x", fill_masked_nan=True)
        np.testing.assert_allclose(filled[[0, 2]], np.array([1.0, 3.0]))
        self.assertTrue(np.isnan(filled[1]))

    def test_normalize_longitude(self):
        with self.assertRaises(TypeError):
            itur.utils.normalize_longitude(None)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = itur.utils.normalize_longitude(np.array([-10.0, 0.0, 370.0, np.nan, np.inf, -np.inf]))
            res_signed = itur.utils.normalize_longitude(np.array([-180.0, 180.0, 190.0, 1e308, np.nan, np.inf]), signed=True)
        self.assertEqual(len(caught), 0)
        np.testing.assert_allclose(res[:3], np.array([350.0, 0.0, 10.0]))
        self.assertTrue(np.all(np.isnan(res[3:])))
        np.testing.assert_allclose(res_signed[:3], np.array([-180.0, -180.0, -170.0]))
        self.assertTrue(np.isfinite(res_signed[3]))
        self.assertTrue(np.all(np.isnan(res_signed[4:])))

    def test_require_int(self):
        self.assertEqual(itur.utils.require_int(3, "n"), 3)
        self.assertEqual(itur.utils.require_int(np.int64(5), "n", min_value=3, odd=True), 5)
        self.assertEqual(itur.utils.require_int(4.0, "n", allow_integral_float=True), 4)
        for bad in (True, False, np.bool_(True), 3.0, "3", None):
            with self.assertRaises(TypeError):
                itur.utils.require_int(bad, "n")
        for bad in (3.5, np.nan, np.inf):
            with self.assertRaises(ValueError):
                itur.utils.require_int(bad, "n", allow_integral_float=True)
        with self.assertRaises(ValueError):
            itur.utils.require_int(2, "n", min_value=3)
        with self.assertRaises(ValueError):
            itur.utils.require_int(4, "n", odd=True)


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


if __name__ == "__main__":
    # Create the test suite and run all the tests
    suite = suite()
    print("Test versioning of the code")
    print("------------------------")
    print(f"A total of {suite.countTestCases()} test-cases are going to be tested")
    sys.stdout.flush()
    test.TextTestRunner(verbosity=2).run(suite)
