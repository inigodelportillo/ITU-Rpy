import importlib
import os
import sys
import unittest as test
import warnings
from pathlib import Path

import numpy as np
from astropy import units as u

import itur
from itur import models

try:
    from test.hermetic import SLANT_PATH_VERSIONS, HermeticTestCase
except ImportError:
    from hermetic import SLANT_PATH_VERSIONS, HermeticTestCase

basepath = Path(__file__).resolve().parent
test_data = basepath / "test_data"


def suite():
    """A test suite for the ITU-P Recommendations. Recommendations tested:"""
    suite = test.TestSuite()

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


class TestFunctionsRecommendation453(HermeticTestCase):
    MODEL_VERSIONS = {"itu453": 14}

    def setUp(self):
        super().setUp()
        self.versions = [4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]

    @staticmethod
    def test_all_functions_453():
        version = models.itu453.get_version()

        T = 15 * itur.u.deg_C
        e = (T.value * 7.5 / 216.7) * u.hPa
        Pd = 1013.15 * itur.u.hPa
        P = 1013.15 * itur.u.hPa
        H = 60 * itur.u.percent
        lat = 51
        lon = -53
        p = 0.51
        p_exact = 0.5

        models.itu453.wet_term_radio_refractivity(e, T)
        models.itu453.wet_term_radio_refractivity([e, e], [T, T])
        models.itu453.wet_term_radio_refractivity(e, [T, T])

        models.itu453.radio_refractive_index(P, e, T)
        models.itu453.radio_refractive_index([P, P], [e, e], [T, T])
        models.itu453.radio_refractive_index([P, P], [e, e], T)
        models.itu453.radio_refractive_index([P, P], e, [T, T])
        models.itu453.radio_refractive_index(P, [e, e], [T, T])

        models.itu453.dry_term_radio_refractivity(Pd, T)
        models.itu453.dry_term_radio_refractivity([Pd, Pd], [T, T])

        models.itu453.water_vapour_pressure(T, P, H, type_hydrometeor="water")
        models.itu453.water_vapour_pressure(T, P, H, type_hydrometeor="ice")
        models.itu453.water_vapour_pressure([T, T], [P, P], [H, H], type_hydrometeor="water")
        models.itu453.water_vapour_pressure([T, T], [P, P], [H, H], type_hydrometeor="ice")
        models.itu453.water_vapour_pressure([T, T], P, [H, H], type_hydrometeor="water")
        models.itu453.water_vapour_pressure([T, T], P, [H, H], type_hydrometeor="ice")
        models.itu453.water_vapour_pressure([T, T], [P, P], H, type_hydrometeor="water")
        models.itu453.water_vapour_pressure([T, T], [P, P], H, type_hydrometeor="ice")

        models.itu453.saturation_vapour_pressure(T, P, type_hydrometeor="water")
        models.itu453.saturation_vapour_pressure(T, P, type_hydrometeor="ice")
        models.itu453.saturation_vapour_pressure([T, T], [P, P], type_hydrometeor="water")
        models.itu453.saturation_vapour_pressure([T, T], [P, P], type_hydrometeor="ice")
        models.itu453.saturation_vapour_pressure([T, T], P, type_hydrometeor="water")
        models.itu453.saturation_vapour_pressure([T, T], P, type_hydrometeor="ice")
        models.itu453.saturation_vapour_pressure(T, [P, P], type_hydrometeor="water")
        models.itu453.saturation_vapour_pressure(T, [P, P], type_hydrometeor="ice")

        if version >= 8:
            models.itu453.map_wet_term_radio_refractivity(lat, lon, p)
            models.itu453.map_wet_term_radio_refractivity([lat, lat], [lon, lon], [p, p])
            models.itu453.map_wet_term_radio_refractivity(lat, lon, [p, p])

        if version >= 11:
            models.itu453.DN65(lat, lon, p_exact)
            models.itu453.DN65([lat, lat], [lon, lon], [p_exact, p_exact])
            models.itu453.DN65(lat, lon, [p_exact, p_exact])

            models.itu453.DN1(lat, lon, p_exact)
            models.itu453.DN1([lat, lat], [lon, lon], [p_exact, p_exact])
            models.itu453.DN1(lat, lon, [p_exact, p_exact])

        models.itu453.surface_refractivity(0.5)
        if version >= 8:
            models.itu453.modified_refractivity(315.0, 0.5)

    def test_453(self):

        for version in self.versions:
            models.itu453.change_version(version)
            self.test_all_functions_453()
            self.assertEqual(models.itu453.get_version(), version)

    def test_surface_and_modified_refractivity(self):
        models.itu453.change_version(14)
        # Eq. 12: Ns = N0 * exp(-hs / h0)
        ns_0 = models.itu453.surface_refractivity(0.0)
        self.assertEqual(ns_0.unit, itur.u.dimensionless_unscaled)
        self.assertAlmostEqual(ns_0.value, 315.0, places=10)
        ns_1 = models.itu453.surface_refractivity(1000.0 * itur.u.m)
        self.assertAlmostEqual(ns_1.value, 315.0 * np.exp(-1.0 / 7.35), places=10)
        # Eq. 17: M(h) = N(h) + 157 * h
        m_val = models.itu453.modified_refractivity(300.0, 500.0 * itur.u.m)
        self.assertEqual(m_val.unit, itur.u.dimensionless_unscaled)
        self.assertAlmostEqual(m_val.value, 300.0 + 157.0 * 0.5, places=10)
        # Verify P.453-14 ValEx Nwet values (Kuala Lumpur, London)
        self.assertAlmostEqual(models.itu453.map_wet_term_radio_refractivity(3.133, 101.7, 50).value, 128.14080027, places=5)
        self.assertAlmostEqual(models.itu453.map_wet_term_radio_refractivity(25.78, -80.22, 50).value, 113.2738672, places=5)

    def test_map_units_and_bounds(self):
        models.itu453.change_version(13)
        n_wet = models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 50)
        dn65 = models.itu453.DN65(51.5, -0.14, 1)
        dn1 = models.itu453.DN1(51.5, -0.14, 1)
        self.assertEqual(n_wet.unit, itur.u.dimensionless_unscaled)
        self.assertEqual(dn65.unit, 1 / itur.u.km)
        self.assertEqual(dn1.unit, 1 / itur.u.km)

        # South Pole and North Pole must return finite values (no NaN)
        sp = models.itu453.map_wet_term_radio_refractivity(-90.0, 0.0, 50)
        np_val = models.itu453.map_wet_term_radio_refractivity(90.0, 0.0, 50)
        self.assertTrue(np.isfinite(sp.value))
        self.assertTrue(np.isfinite(np_val.value))

        # p > 99 warns and returns finite value (no 0/0 NaN); p <= 0 returns NaN
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            n_995 = models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 99.5)
            self.assertGreaterEqual(len(w), 1)
        self.assertTrue(np.isfinite(n_995.value))
        self.assertTrue(np.isnan(models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 0.0).value))

        # Quantity inputs for lat, lon, p
        n_q = models.itu453.map_wet_term_radio_refractivity(51.5 * itur.u.deg, -0.14 * itur.u.deg, 50.0 * itur.u.pct)
        self.assertAlmostEqual(n_q.value, n_wet.value, places=10)

        # Invalid type_hydrometeor raises ValueError (not UnboundLocalError)
        with self.assertRaises(ValueError):
            models.itu453.saturation_vapour_pressure(15.0, 1013.25, type_hydrometeor="snow")

    def test_dn_log_p_interp_clamping_and_broadcasting(self):
        for version in (13, 12, 11):
            models.itu453.change_version(version)
            # DN65 & DN1 log-p interpolation for non-tabulated and float32 p
            for fn in (models.itu453.DN65, models.itu453.DN1):
                v2 = fn(51.5, -0.14, 2.0).value
                v5 = fn(51.5, -0.14, 5.0).value
                v3 = fn(51.5, -0.14, 3.0).value
                expected = v2 + (v5 - v2) * ((np.log(3.0) - np.log(2.0)) / (np.log(5.0) - np.log(2.0)))
                self.assertAlmostEqual(v3, expected, places=10)

                v01_f64 = fn(51.5, -0.14, 0.1).value
                v01_f32 = fn(51.5, -0.14, np.float32(0.1)).value
                self.assertAlmostEqual(v01_f32, v01_f64, places=5)

                for bad_p in (0.0, -1.0, np.nan, np.inf):
                    self.assertTrue(np.isnan(fn(51.5, -0.14, bad_p).value))

            # Mixed scalar + array (lat, lon) broadcasting across all 3 maps
            lons = np.array([-0.14, 12.49])
            for fn, p_val in (
                (models.itu453.map_wet_term_radio_refractivity, 50.0),
                (models.itu453.DN65, 1.0),
                (models.itu453.DN1, 1.0),
            ):
                arr_lon = fn(51.5, lons, p_val)
                self.assertEqual(arr_lon.shape, (2,))
                for i, lon_i in enumerate(lons):
                    self.assertAlmostEqual(arr_lon.value[i], fn(51.5, lon_i, p_val).value, places=10)
                arr_lat = fn(np.array([51.5, 41.9]), -0.14, p_val)
                self.assertEqual(arr_lat.shape, (2,))
                self.assertAlmostEqual(arr_lat.value[0], fn(51.5, -0.14, p_val).value, places=10)
                self.assertAlmostEqual(arr_lat.value[1], fn(41.9, -0.14, p_val).value, places=10)

            # Invalid p <= 0 or non-finite p returns NaN on N_wet for v11, v12 & v13
            for bad_p in (0.0, -10.0, np.nan, np.inf):
                self.assertTrue(np.isnan(models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, bad_p).value))

        # P.453-13: N_wet extrapolated past 99% (e.g. p=100%, 150%) is clamped >= 0
        # while OOB latitude still returns NaN
        models.itu453.change_version(13)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            n_100 = models.itu453.map_wet_term_radio_refractivity(59.25, 135.0, 100.0).value
            n_150 = models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 150.0).value
            n_oob = models.itu453.map_wet_term_radio_refractivity(95.0, 0.0, 100.0).value
        self.assertGreaterEqual(n_100, 0.0)
        self.assertGreaterEqual(n_150, 0.0)
        self.assertTrue(np.isnan(n_oob))

    def test_version_11_enhancement_factor_and_parity(self):
        # P.453-11 Eq. (9) uses 0.00320 / 5.9e-7 (water) and 0.00382 / 6.4e-7 (ice)
        t_w, p_hpa, h_pct = 20.0, 1013.25, 60.0
        t_i = -10.0
        ef_w_11 = 1 + 1e-4 * (7.2 + p_hpa * (0.00320 + 5.9e-7 * t_w**2))
        es_w_11 = ef_w_11 * 6.1121 * np.exp((18.678 - t_w / 234.5) * t_w / (t_w + 257.14))
        ef_i_11 = 1 + 1e-4 * (2.2 + p_hpa * (0.00382 + 6.4e-7 * t_i**2))
        es_i_11 = ef_i_11 * 6.1115 * np.exp((23.036 - t_i / 333.7) * t_i / (t_i + 279.82))

        models.itu453.change_version(11)
        es_w = models.itu453.saturation_vapour_pressure(t_w, p_hpa, type_hydrometeor="water")
        es_i = models.itu453.saturation_vapour_pressure(t_i, p_hpa, type_hydrometeor="ice")
        e_w = models.itu453.water_vapour_pressure(t_w, p_hpa, h_pct, type_hydrometeor="water")
        self.assertAlmostEqual(es_w.value, es_w_11, places=10)
        self.assertAlmostEqual(es_i.value, es_i_11, places=10)
        self.assertAlmostEqual(e_w.value, h_pct * es_w_11 / 100.0, places=10)
        with self.assertRaises(ValueError):
            models.itu453.saturation_vapour_pressure(t_w, p_hpa, type_hydrometeor="snow")

        # Compare against P.453-12: EF differs while all other equations & maps match
        n_11 = models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value
        nd_11 = models.itu453.dry_term_radio_refractivity(1003.25, 293.15).value
        nw_11 = models.itu453.wet_term_radio_refractivity(10.0, 293.15).value
        ns_11 = models.itu453.surface_refractivity(0.5).value
        m_11 = models.itu453.modified_refractivity(300.0, 0.5).value
        map_nw_11 = models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 50).value
        dn65_11 = models.itu453.DN65(51.5, -0.14, 1.0).value
        dn1_11 = models.itu453.DN1(51.5, -0.14, 1.0).value

        models.itu453.change_version(12)
        self.assertNotAlmostEqual(es_w.value, models.itu453.saturation_vapour_pressure(t_w, p_hpa, "water").value, places=3)
        self.assertNotAlmostEqual(es_i.value, models.itu453.saturation_vapour_pressure(t_i, p_hpa, "ice").value, places=4)
        self.assertAlmostEqual(n_11, models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value, places=12)
        self.assertAlmostEqual(nd_11, models.itu453.dry_term_radio_refractivity(1003.25, 293.15).value, places=12)
        self.assertAlmostEqual(nw_11, models.itu453.wet_term_radio_refractivity(10.0, 293.15).value, places=12)
        self.assertAlmostEqual(ns_11, models.itu453.surface_refractivity(0.5).value, places=12)
        self.assertAlmostEqual(m_11, models.itu453.modified_refractivity(300.0, 0.5).value, places=12)
        self.assertAlmostEqual(map_nw_11, models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 50).value, places=12)
        self.assertAlmostEqual(dn65_11, models.itu453.DN65(51.5, -0.14, 1.0).value, places=12)
        self.assertAlmostEqual(dn1_11, models.itu453.DN1(51.5, -0.14, 1.0).value, places=12)

    def test_version_10_refractivity_and_maps(self):
        # P.453-10 Eq. (2): N = (77.6/T) * (P + 4810 * e/T), Eq. (4): N_wet = 3.732e5 * e / T**2
        models.itu453.change_version(10)
        nw_expected = 3.732e5 * 10.0 / 293.15**2
        self.assertAlmostEqual(models.itu453.wet_term_radio_refractivity(10, 293.15).value, nw_expected, places=10)
        self.assertAlmostEqual(
            models.itu453.wet_term_radio_refractivity(10 * u.hPa, 20 * u.deg_C).value, nw_expected, places=10
        )

        # Verify Eq. (2) with P = Pd + e matches P.453-11 within 0.02% over -50..+40 deg C
        for t_c in (-50.0, -10.0, 15.0, 40.0):
            t_k = t_c + 273.15
            e_val = 10.0 if t_c >= 0 else 0.5
            pd_val = 1013.25 - e_val
            models.itu453.change_version(10)
            n_10 = models.itu453.radio_refractive_index(pd_val, e_val, t_k).value
            expected_n_10 = 1.0 + 1e-6 * (77.6 / t_k) * ((pd_val + e_val) + 4810.0 * e_val / t_k)
            self.assertAlmostEqual(n_10, expected_n_10, places=12)
            models.itu453.change_version(11)
            n_11 = models.itu453.radio_refractive_index(pd_val, e_val, t_k).value
            rel_diff_N = abs((n_10 - 1.0) - (n_11 - 1.0)) / (n_11 - 1.0)
            self.assertLess(rel_diff_N, 2e-4)

        # EF & ESANWET parity with P.453-11
        models.itu453.change_version(10)
        es_w_10 = models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value
        es_i_10 = models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value
        map_nw_10 = models.itu453.map_wet_term_radio_refractivity(51.5, 359.86).value
        self.assertAlmostEqual(map_nw_10, 45.130667, places=5)
        self.assertTrue(np.isnan(models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 0.0).value))
        with self.assertRaises(NotImplementedError):
            models.itu453.DN65(51.5, -0.14, 1.0)
        with self.assertRaises(NotImplementedError):
            models.itu453.DN1(51.5, -0.14, 1.0)

        models.itu453.change_version(11)
        self.assertAlmostEqual(es_w_10, models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value, places=12)
        self.assertAlmostEqual(es_i_10, models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value, places=12)

    def test_version_9_magnus_saturation_vapour_pressure(self):
        # P.453-9 Eq. (6): e_s = a * exp(b * t / (t + c)), no EF or d term
        t_w, t_i, h_pct = 20.0, -10.0, 60.0
        es_w_exp = 6.1121 * np.exp(17.502 * t_w / (t_w + 240.97))
        es_i_exp = 6.1115 * np.exp(22.452 * t_i / (t_i + 272.55))

        models.itu453.change_version(9)
        es_w_1 = models.itu453.saturation_vapour_pressure(t_w, 1013.25, "water")
        es_w_2 = models.itu453.saturation_vapour_pressure(t_w, 500.0, "water")
        es_i = models.itu453.saturation_vapour_pressure(t_i, 1013.25, "ice")
        e_w = models.itu453.water_vapour_pressure(t_w, 1013.25, h_pct, "water")
        self.assertAlmostEqual(es_w_1.value, es_w_exp, places=10)
        self.assertAlmostEqual(es_w_2.value, es_w_exp, places=10)
        self.assertAlmostEqual(es_i.value, es_i_exp, places=10)
        self.assertAlmostEqual(e_w.value, h_pct * es_w_exp / 100.0, places=10)
        # Array P broadcasting matches v10..14 shape while ignoring P values
        es_arr = models.itu453.saturation_vapour_pressure(t_w, [500.0, 1013.25], "water")
        self.assertEqual(es_arr.shape, (2,))
        np.testing.assert_allclose(es_arr.value, [es_w_exp, es_w_exp], rtol=0, atol=1e-12)
        with self.assertRaises(ValueError):
            models.itu453.saturation_vapour_pressure(t_w, 1013.25, "snow")
        # ESANWET parity & DN65/DN1 NotImplementedError
        self.assertAlmostEqual(models.itu453.map_wet_term_radio_refractivity(51.5, 359.86).value, 45.130667, places=5)
        with self.assertRaises(NotImplementedError):
            models.itu453.DN65(51.5, -0.14, 1.0)
        with self.assertRaises(NotImplementedError):
            models.itu453.DN1(51.5, -0.14, 1.0)

        # Differs from P.453-10 Buck/EF formula
        models.itu453.change_version(10)
        es_w_10 = models.itu453.saturation_vapour_pressure(t_w, 1013.25, "water").value
        self.assertNotAlmostEqual(es_w_1.value, es_w_10, places=2)

    def test_version_8_parity_with_version_9(self):
        models.itu453.change_version(8)
        vals_8 = (
            models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value,
            models.itu453.dry_term_radio_refractivity(1013.25, 293.15).value,
            models.itu453.wet_term_radio_refractivity(10.0, 293.15).value,
            models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value,
            models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value,
            models.itu453.water_vapour_pressure(20.0, 1013.25, 60.0, "water").value,
            models.itu453.map_wet_term_radio_refractivity(51.5, 359.86).value,
            models.itu453.surface_refractivity(0.5).value,
            models.itu453.modified_refractivity(300.0, 0.5).value,
        )
        with self.assertRaises(NotImplementedError):
            models.itu453.DN65(51.5, -0.14, 1.0)
        with self.assertRaises(NotImplementedError):
            models.itu453.DN1(51.5, -0.14, 1.0)

        models.itu453.change_version(9)
        vals_9 = (
            models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value,
            models.itu453.dry_term_radio_refractivity(1013.25, 293.15).value,
            models.itu453.wet_term_radio_refractivity(10.0, 293.15).value,
            models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value,
            models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value,
            models.itu453.water_vapour_pressure(20.0, 1013.25, 60.0, "water").value,
            models.itu453.map_wet_term_radio_refractivity(51.5, 359.86).value,
            models.itu453.surface_refractivity(0.5).value,
            models.itu453.modified_refractivity(300.0, 0.5).value,
        )
        np.testing.assert_allclose(vals_8, vals_9, rtol=0, atol=1e-12)

    def test_pre_v8_analytical_and_not_implemented(self):
        models.itu453.change_version(8)
        vals_8 = (
            models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value,
            models.itu453.dry_term_radio_refractivity(1013.25, 293.15).value,
            models.itu453.wet_term_radio_refractivity(10.0, 293.15).value,
            models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value,
            models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value,
            models.itu453.water_vapour_pressure(20.0, 1013.25, 60.0, "water").value,
            models.itu453.surface_refractivity(0.5).value,
        )

        for version in (7, 6, 5, 4):
            models.itu453.change_version(version)
            vals = (
                models.itu453.radio_refractive_index(1003.25, 10.0, 293.15).value,
                models.itu453.dry_term_radio_refractivity(1013.25, 293.15).value,
                models.itu453.wet_term_radio_refractivity(10.0, 293.15).value,
                models.itu453.saturation_vapour_pressure(20.0, 1013.25, "water").value,
                models.itu453.saturation_vapour_pressure(-10.0, 1013.25, "ice").value,
                models.itu453.water_vapour_pressure(20.0, 1013.25, 60.0, "water").value,
                models.itu453.surface_refractivity(0.5).value,
            )
            np.testing.assert_allclose(vals, vals_8, rtol=0, atol=1e-12)
            with self.assertRaises(NotImplementedError):
                models.itu453.map_wet_term_radio_refractivity(51.5, -0.14, 50)
            with self.assertRaises(NotImplementedError):
                models.itu453.DN65(51.5, -0.14, 1.0)
            with self.assertRaises(NotImplementedError):
                models.itu453.DN1(51.5, -0.14, 1.0)
            with self.assertRaises(NotImplementedError):
                models.itu453.modified_refractivity(300.0, 0.5)


class TestFunctionsRecommendation530(HermeticTestCase):
    MODEL_VERSIONS = {
        "itu453": 13,
        "itu530": 17,
        "itu837": 7,
        "itu838": 3,
        "itu1510": 1,
    }

    def setUp(self):
        super().setUp()
        self.versions = [5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]

    @staticmethod
    def test_all_functions_530():

        d1 = d2 = d = 10 * itur.u.km
        f = 29 * itur.u.GHz
        h = h_e = h_r = 100 * itur.u.m
        A = Ap = 10 * itur.u.dB
        el = 45
        XPD_g = 20 * itur.u.dB
        C0_I = 20 * itur.u.dB
        lat = 51
        lon = -53
        p = 0.05

        ver = models.itu530.get_version()
        models.itu530.fresnel_ellipse_radius(d1, d2, f)
        models.itu530.diffraction_loss(d1, d2, h, f)
        if ver >= 9:
            models.itu530.geoclimatic_factor(lat, lon)
        if ver >= 18:
            models.itu530.refractivity_increase_75m(lat, lon)
        if ver >= 9:
            models.itu530.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A)
            models.itu530.multipath_loss(lat, lon, h_e, h_r, d, f, A)
            models.itu530.multipath_enhancement(lat, lon, h_e, h_r, d, f, 5.0 * itur.u.dB)
        models.itu530.rain_attenuation(lat, lon, d, f, el, p)
        models.itu530.inverse_rain_attenuation(lat, lon, d, f, el, Ap)

        if ver >= 14:
            models.itu530.rain_event_count(lat, lon, d, f, el, A)
        if ver >= 9:
            models.itu530.XPD_outage_clear_air(lat, lon, h_e, h_r, d, f, XPD_g, C0_I)
        if ver >= 7:
            models.itu530.XPD_outage_precipitation(lat, lon, d, f, el, C0_I)

    def test_530(self):

        for version in self.versions:
            models.itu530.change_version(version)
            self.test_all_functions_530()
            self.assertEqual(models.itu530.get_version(), version)

    def test_return_units_and_diffraction(self):
        models.itu530.change_version(17)
        F1 = models.itu530.fresnel_ellipse_radius(10, 10, 29)
        Ad = models.itu530.diffraction_loss(10, 10, -5, 29)
        self.assertEqual(F1.unit, itur.u.m)
        self.assertEqual(Ad.unit, itur.u.dB)
        self.assertAlmostEqual(Ad.value, -20.0 * (-5.0) / F1.value + 10.0, places=10)

        N10s = models.itu530.rain_event_count(51, -53, 10, 29, 45, 10)
        self.assertEqual(N10s.unit, itur.u.dimensionless_unscaled)
        self.assertGreater(N10s.value, 1.0)

    def test_rain_attenuation_eq32_and_inverse_roundtrip(self):
        models.itu530.change_version(17)
        # Negative Eq. (32) denominator case: must clamp r=2.5 (positive attenuation)
        A_low = models.itu530.rain_attenuation(40, -3, d=50, f=5, el=0, p=0.01, R001=1.0)
        self.assertEqual(A_low.unit, itur.u.dB)
        self.assertGreater(A_low.value, 0.0)

        # Quantity p and tau inputs
        A_ref = models.itu530.rain_attenuation(51, -53, 10, 29, 45, 0.05, tau=45)
        A_q = models.itu530.rain_attenuation(
            51, -53, 10 * itur.u.km, 29 * itur.u.GHz, 45 * itur.u.deg, 0.05 * itur.u.percent, tau=45 * itur.u.deg
        )
        self.assertEqual(A_q.unit, itur.u.dB)
        self.assertAlmostEqual(A_q.value, A_ref.value, places=10)

        # Closed-form inverse_rain_attenuation round-trip (scalar & array)
        for p_in in [0.001, 0.01, 0.05, 0.5, 1.0]:
            Ap = models.itu530.rain_attenuation(51, -53, 10, 29, 45, p_in)
            p_out = models.itu530.inverse_rain_attenuation(51, -53, 10, 29, 45, Ap)
            self.assertEqual(p_out.unit, itur.u.percent)
            self.assertAlmostEqual(p_out.value, p_in, places=8)

        # Vectorized array inverse_rain_attenuation
        p_vec = models.itu530.inverse_rain_attenuation([51, 40], [-53, -3], 10, 29, 45, 10)
        self.assertEqual(len(p_vec), 2)
        self.assertTrue(np.all(p_vec.value > 0))

    def test_xpd_outage_clear_air_and_precipitation(self):
        models.itu530.change_version(17)
        # Clear-air XPD: verify exact §4.1 formula with P0 = p_w(0) / 100 and % output
        p_w0 = models.itu530.multipath_loss_for_A(51, -53, 100, 100, 30, 10, 0).value
        P0 = p_w0 / 100.0
        eta = 1.0 - np.exp(-0.2 * P0**0.75)
        Q = -10.0 * np.log10(0.7 * eta / P0)
        XPD_0 = 35.0  # XPD_g=30 <= 35 => 35
        M_XPD = (XPD_0 + Q) - 20.0
        expected_pct = 100.0 * P0 * 10.0 ** (-M_XPD / 10.0)
        p_xp = models.itu530.XPD_outage_clear_air(51, -53, 100, 100, 30, 10, 30, 20)
        self.assertEqual(p_xp.unit, itur.u.percent)
        self.assertAlmostEqual(p_xp.value, expected_pct, places=10)

        # Precipitation XPD: el and tau must affect output, and array inputs must work
        p_el0 = models.itu530.XPD_outage_precipitation(51, -53, 10, 29, 0, 20, tau=0)
        p_el60 = models.itu530.XPD_outage_precipitation(51, -53, 10, 29, 60, 20, tau=0)
        self.assertEqual(p_el0.unit, itur.u.percent)
        self.assertNotAlmostEqual(p_el0.value, p_el60.value, places=6)

        p_arr = models.itu530.XPD_outage_precipitation([51, 40], [-53, -3], 10, 29, 0, 20)
        self.assertEqual(len(p_arr), 2)
        self.assertTrue(np.all(np.isfinite(p_arr.value)))

        # High p0 multipath_loss stays finite and _ITU530_16.s_a works directly
        mp_high = models.itu530.multipath_loss(25, 55, 10, 10, 200, 30, 10)
        self.assertTrue(np.isfinite(mp_high.value))
        sa_v16 = models.itu530._ITU530_16.s_a(np.array([[51.0]]), np.array([[0.0]]))
        self.assertTrue(np.isfinite(sa_v16).all())

    def test_itu_table2_c0_formula_and_smoothness(self):
        models.itu530.change_version(17)
        # Official ITU-R WP 3M P.530 Table 2 Case 2:
        # lat=1.17, lon=103.51, d=10 km, f=18 GHz, el=0, tau=0, R001=105.5145 mm/h
        A_0001 = models.itu530.rain_attenuation(1.17, 103.51, 10, 18, 0, 0.001, tau=0, R001=105.5145)
        self.assertAlmostEqual(A_0001.value, 109.8450, places=3)

        # Round-trip invertibility at f > 10 GHz (including f=18 and f=30 GHz)
        for f_ghz in [10.0, 18.0, 30.0]:
            for p_in in [0.001, 0.01, 0.1, 1.0]:
                Ap = models.itu530.rain_attenuation(1.17, 103.51, 10, f_ghz, 0, p_in, tau=0, R001=105.5145)
                p_out = models.itu530.inverse_rain_attenuation(1.17, 103.51, 10, f_ghz, 0, Ap, tau=0, R001=105.5145)
                self.assertAlmostEqual(p_out.value, p_in, places=8)

        # Smooth right-hand derivative of C0 at f=10 GHz (no (f-10)^(-0.2) spike)
        df = 1e-4
        a0 = models.itu530.rain_attenuation(40, -3, 10, 10.0, 0, 0.001, tau=0, R001=40.0).value
        a1 = models.itu530.rain_attenuation(40, -3, 10, 10.0 + df, 0, 0.001, tau=0, R001=40.0).value
        a2 = models.itu530.rain_attenuation(40, -3, 10, 10.0 + 2 * df, 0, 0.001, tau=0, R001=40.0).value
        slope1 = (a1 - a0) / df
        slope2 = (a2 - a1) / df
        self.assertAlmostEqual(slope1, slope2, delta=0.05)

    def test_array_lat_lon_with_scalar_r001_and_quantity_coords(self):
        models.itu530.change_version(17)
        lats = np.array([40.0, 50.0])
        lons = np.array([-3.0, 0.0])

        A_arr = models.itu530.rain_attenuation(lats, lons, 10, 20, 0, 0.01, R001=40.0)
        self.assertEqual(A_arr.shape, (2,))
        self.assertAlmostEqual(A_arr.value[0], A_arr.value[1], places=12)

        p_arr = models.itu530.inverse_rain_attenuation(lats, lons, 10, 20, 0, 10.0, R001=40.0)
        self.assertEqual(p_arr.shape, (2,))
        self.assertAlmostEqual(p_arr.value[0], p_arr.value[1], places=12)

        n_arr = models.itu530.rain_event_count(lats, lons, 10, 20, 0, 10.0, R001=40.0)
        self.assertEqual(n_arr.shape, (2,))

        # Quantity lat/lon in deg and rad must match plain degree floats
        ref_r = models.itu530.rain_attenuation(45.0, -3.0, 10, 20, 0, 0.01)
        deg_r = models.itu530.rain_attenuation(45.0 * itur.u.deg, -3.0 * itur.u.deg, 10, 20, 0, 0.01)
        rad_r = models.itu530.rain_attenuation((np.pi / 4) * itur.u.rad, np.deg2rad(-3.0) * itur.u.rad, 10, 20, 0, 0.01)
        self.assertAlmostEqual(deg_r.value, ref_r.value, places=10)
        self.assertAlmostEqual(rad_r.value, ref_r.value, places=10)

        ref_mp = models.itu530.multipath_loss(45.0, 0.0, 100, 150, 30, 12, 10)
        rad_mp = models.itu530.multipath_loss((np.pi / 4) * itur.u.rad, 0.0 * itur.u.deg, 100, 150, 30, 12, 10)
        self.assertAlmostEqual(rad_mp.value, ref_mp.value, places=10)

        # Mixed scalar lat + array lon broadcasting
        mixed = models.itu530.rain_attenuation(45.0, np.array([-3.0, 0.0]), 10, 20, 0, 0.01)
        self.assertEqual(mixed.shape, (2,))

    def test_v18_v19_digital_maps_multipath_enhancement_and_eq32_clamps(self):
        # Default version is now 19 (via __ITU530__)
        self.assertEqual(models.itu530.__ITU530__().__version__, 19)

        # Verify exact integral LogK.csv and dN75.csv grid-point values (0.25 deg grid)
        models.itu530.change_version(19)
        self.assertAlmostEqual(np.log10(models.itu530.geoclimatic_factor(0.0, 0.0).value), -4.4912, places=4)
        self.assertAlmostEqual(models.itu530.refractivity_increase_75m(0.0, 0.0).value, 9.597, places=4)
        self.assertAlmostEqual(np.log10(models.itu530.geoclimatic_factor(51.0, -53.0).value), -4.8793, places=4)
        self.assertAlmostEqual(models.itu530.refractivity_increase_75m(51.0, -53.0).value, 4.4106, places=4)
        # Positive and negative longitude representations match identically
        self.assertAlmostEqual(
            models.itu530.geoclimatic_factor(51.0, -53.0).value,
            models.itu530.geoclimatic_factor(51.0, 307.0).value,
            places=12,
        )

        # Exact Eqs. (5)-(9) analytical verification for multipath_loss_for_A
        lat, lon = 51.0, -53.0
        h_e, h_r, h_t, d, f, A = 120.0, 180.0, 40.0, 30.0, 10.0, 25.0
        K = 10.0**-4.8793
        dN75 = 4.4106
        e_p = abs(h_r - h_e) / d
        h_c = 0.5 * (h_r + h_e) - d**2 / 102.0 - h_t
        h_L = min(h_e, h_r)
        vsr = min((dN75 / 50.0) ** 1.8 * np.exp(-h_c / (2.5 * np.sqrt(d))), dN75 * d**1.5 * f**0.5 / 24730.0)
        exp_val = -0.376 * np.tanh((h_c - 147.0) / 125.0) - 0.334 * e_p**0.39 - 0.00027 * h_L + 17.85 * vsr - A / 10.0
        expected_pw = K * d**3.51 * (f**2 + 13.0) ** 0.447 * 10.0**exp_val
        got_pw = models.itu530.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A, h_t=h_t)
        self.assertAlmostEqual(got_pw.value, expected_pw, places=10)

        # Enhancement §2.3.3: monotonic on both branches and continuous to ~0.001% across E = 10 dB
        e_low = np.array([1.0, 5.0, 8.0, 10.0])
        e_high = np.array([10.001, 12.0, 15.0])
        pw_low = models.itu530.multipath_enhancement(lat, lon, h_e, h_r, d, f, e_low, h_t=h_t)
        pw_high = models.itu530.multipath_enhancement(lat, lon, h_e, h_r, d, f, e_high, h_t=h_t)
        self.assertEqual(pw_low.unit, itur.u.percent)
        self.assertTrue(np.all(np.diff(pw_low.value) > 0.0))
        self.assertTrue(np.all(np.diff(pw_high.value) > 0.0))
        self.assertAlmostEqual(pw_low.value[-1], pw_high.value[0], delta=0.005)

        # Official WP 3M Table 2 Case 2 (d=10 km <= 30, f=18 GHz >= 6, R001=105.5 >= 3 -> identical in v18 & v19)
        for ver in (18, 19):
            models.itu530.change_version(ver)
            A_0001 = models.itu530.rain_attenuation(1.17, 103.51, 10, 18, 0, 0.001, tau=0, R001=105.5145)
            self.assertAlmostEqual(A_0001.value, 109.8450, places=3)
            p_rt = models.itu530.inverse_rain_attenuation(1.17, 103.51, 10, 18, 0, A_0001, tau=0, R001=105.5145)
            self.assertAlmostEqual(p_rt.value, 0.001, places=8)

        # P.530-19 Eq. (32) clamps: f<6, d>30, R001<3 yield positive finite attenuation distinct from v18
        models.itu530.change_version(19)
        A19_low = models.itu530.rain_attenuation(40.0, -3.0, d=50.0, f=5.0, el=0.0, p=0.01, R001=1.0)
        A19_long = models.itu530.rain_attenuation(40.0, -3.0, d=50.0, f=15.0, el=0.0, p=0.01, R001=40.0)
        models.itu530.change_version(18)
        A18_low = models.itu530.rain_attenuation(40.0, -3.0, d=50.0, f=5.0, el=0.0, p=0.01, R001=1.0)
        A18_long = models.itu530.rain_attenuation(40.0, -3.0, d=50.0, f=15.0, el=0.0, p=0.01, R001=40.0)
        self.assertGreater(A19_low.value, 0.0)
        self.assertNotAlmostEqual(A19_low.value, A18_low.value, places=4)
        self.assertNotAlmostEqual(A19_long.value, A18_long.value, places=1)

        # v17 raises NotImplementedError for refractivity_increase_75m
        models.itu530.change_version(17)
        with self.assertRaises(NotImplementedError):
            models.itu530.refractivity_increase_75m(lat, lon)

    def test_edge_cases_multipath_and_xpd(self):
        models.itu530.change_version(17)
        # Small p_t multipath_loss must not cancel to NaN
        mp_tiny = models.itu530.multipath_loss(28, 87, 3000, 4500, 0.2, 1, 0)
        self.assertTrue(np.isfinite(mp_tiny.value))
        self.assertGreaterEqual(mp_tiny.value, 0.0)

        # Zero distance multipath_loss and clear-air XPD must be 0.0 (not NaN)
        self.assertEqual(models.itu530.multipath_loss_for_A(40.4, -3.7, 100, 100, 0.0, 12, 10).value, 0.0)
        self.assertEqual(models.itu530.multipath_loss(40.4, -3.7, 100, 100, 0.0, 12, 10).value, 0.0)
        self.assertEqual(models.itu530.XPD_outage_clear_air(40.4, -3.7, 100, 100, 0.0, 12, 30, 20).value, 0.0)

        # Large p0 / large C0_I must clamp to <= 100%
        mp_huge = models.itu530.multipath_loss(25, 55, 0, 0, 300, 40, 0)
        self.assertLessEqual(mp_huge.value, 100.0)
        xpd_ca_huge = models.itu530.XPD_outage_clear_air(40.4, -3.7, 100, 100, 50, 12, 20, 60)
        self.assertLessEqual(xpd_ca_huge.value, 100.0)
        xpd_pr_huge = models.itu530.XPD_outage_precipitation(1.17, 103.51, 10, 18, 0, 70, tau=0, R001=105.5145)
        self.assertLessEqual(xpd_pr_huge.value, 100.0)

        # Zero rain (R001=0, d=0, South Pole) -> 0.0% XPD outage (not 1.6015e-6%)
        self.assertEqual(models.itu530.XPD_outage_precipitation(40.4, -3.7, 10, 20, 0, 20, R001=0.0).value, 0.0)
        self.assertEqual(models.itu530.XPD_outage_precipitation(40.4, -3.7, 0.0, 20, 0, 20).value, 0.0)
        self.assertEqual(models.itu530.XPD_outage_precipitation(-90.0, 0.0, 10, 20, 0, 20).value, 0.0)

        # Official ITU-R WP 3M P.530 Table 4 Case 2 spot check with R001
        p_xpr_t4 = models.itu530.XPD_outage_precipitation(1.17, 103.51, 10, 18, 0, 20, tau=0, U0=15, XPIF=0, R001=105.5145)
        self.assertAlmostEqual(p_xpr_t4.value, 0.0469013, places=4)

    def test_v15_formulas_and_step4_exact_p001(self):
        # P.530-15 matches P.530-16/17 on diffraction, multipath, enhancement, XPD, and N_10s,
        # and uses exact Step 4 A_0.01 directly at p = 0.01% (matching P.530-18).
        lat, lon = 40.4, -3.7
        models.itu530.change_version(16)
        k16 = models.itu530.geoclimatic_factor(lat, lon).value
        mp16 = models.itu530.multipath_loss(lat, lon, 100, 150, 30, 12, 10).value
        enh16 = models.itu530.multipath_enhancement(lat, lon, 100, 150, 30, 12, 8).value
        xpd_ca16 = models.itu530.XPD_outage_clear_air(lat, lon, 100, 150, 30, 12, 30, 20).value
        xpd_pr16 = models.itu530.XPD_outage_precipitation(lat, lon, 10, 18, 0, 20, tau=0, R001=40.0).value
        n16 = models.itu530.rain_event_count(lat, lon, 10, 18, 0, 15.0, tau=0, R001=40.0).value

        models.itu530.change_version(15)
        self.assertEqual(models.itu530.get_version(), 15)
        self.assertAlmostEqual(models.itu530.geoclimatic_factor(lat, lon).value, k16, places=12)
        self.assertAlmostEqual(models.itu530.multipath_loss(lat, lon, 100, 150, 30, 12, 10).value, mp16, places=12)
        self.assertAlmostEqual(models.itu530.multipath_enhancement(lat, lon, 100, 150, 30, 12, 8).value, enh16, places=12)
        self.assertAlmostEqual(
            models.itu530.XPD_outage_clear_air(lat, lon, 100, 150, 30, 12, 30, 20).value, xpd_ca16, places=12
        )
        self.assertAlmostEqual(
            models.itu530.XPD_outage_precipitation(lat, lon, 10, 18, 0, 20, tau=0, R001=40.0).value, xpd_pr16, places=12
        )
        self.assertAlmostEqual(
            models.itu530.rain_event_count(lat, lon, 10, 18, 0, 15.0, tau=0, R001=40.0).value, n16, places=12
        )

        # Exact Step 4 A_0.01 at p = 0.01% and closed-form round-trip across [0.001, 1.0]%
        for p_in in [0.001, 0.01, 0.1, 1.0]:
            Ap = models.itu530.rain_attenuation(1.17, 103.51, 10, 18, 0, p_in, tau=0, R001=105.5145)
            p_out = models.itu530.inverse_rain_attenuation(1.17, 103.51, 10, 18, 0, Ap, tau=0, R001=105.5145)
            self.assertAlmostEqual(p_out.value, p_in, places=8)
        A001 = models.itu530.rain_attenuation(1.17, 103.51, 10, 18, 0, 0.01, tau=0, R001=105.5145)
        self.assertAlmostEqual(A001.value, 55.6038, places=3)

        with self.assertRaises(NotImplementedError):
            models.itu530.refractivity_increase_75m(lat, lon)

    def test_v14_wp3m_validation_examples(self):
        # Verify P.530-14 against official WP 3M P.530-14 validation examples (Tables 2 & 4)
        # and exact parity with P.530-15 across all implemented methods.
        models.itu530.change_version(14)
        self.assertEqual(models.itu530.get_version(), 14)

        # Table 2: all 3 links x 4 exceedance percentages (0.001, 0.01, 0.1, 1.0%)
        table2 = [
            (-22.5, 317.0, 20.0, 13.0, 90.0, 53.7662, [51.8956, 25.8058, 9.7859, 2.8463]),
            (1.17, 103.51, 10.0, 18.0, 0.0, 105.5145, [109.8449, 55.6038, 21.0394, 5.9851]),
            (48.52, 2.2, 8.0, 30.0, 90.0, 33.7179, [55.6883, 28.9890, 10.9312, 3.0032]),
        ]
        for lat, lon, d, f, tau, r001, expected in table2:
            for p_val, exp_a in zip([0.001, 0.01, 0.1, 1.0], expected, strict=True):
                got_a = models.itu530.rain_attenuation(lat, lon, d, f, 0.0, p_val, tau=tau, R001=r001).value
                self.assertAlmostEqual(got_a, exp_a, places=3)

        # Table 4: all 3 links for precipitation XPD outage (returned in %)
        table4 = [
            (-22.5, 317.0, 20.0, 13.0, 90.0, 15.0, 15.0, 12.0, 53.7662, 4.6169e-6),
            (1.17, 103.51, 10.0, 18.0, 0.0, 20.0, 15.0, 0.0, 105.5145, 4.6901e-2),
            (48.52, 2.2, 8.0, 30.0, 90.0, 25.0, 15.0, 0.0, 33.7179, 6.9736e-3),
        ]
        for lat, lon, d, f, tau, c0_i, u0, xpif, r001, exp_pct in table4:
            got_pct = models.itu530.XPD_outage_precipitation(
                lat, lon, d, f, 0.0, c0_i, tau=tau, U0=u0, XPIF=xpif, R001=r001
            ).value
            self.assertAlmostEqual(got_pct, exp_pct, delta=exp_pct * 1e-4)

        # Exact parity with P.530-15 on multipath, rain_event_count, clear-air XPD
        k14 = models.itu530.geoclimatic_factor(40.4, -3.7).value
        mp14 = models.itu530.multipath_loss(40.4, -3.7, 100, 150, 30, 12, 10).value
        n14 = models.itu530.rain_event_count(1.17, 103.51, 10, 18, 0, 25.0, tau=0, R001=105.5145).value
        xpd14 = models.itu530.XPD_outage_clear_air(40.4, -3.7, 100, 150, 30, 12, 40, 15).value

        models.itu530.change_version(15)
        self.assertAlmostEqual(k14, models.itu530.geoclimatic_factor(40.4, -3.7).value, places=12)
        self.assertAlmostEqual(mp14, models.itu530.multipath_loss(40.4, -3.7, 100, 150, 30, 12, 10).value, places=12)
        self.assertAlmostEqual(
            n14, models.itu530.rain_event_count(1.17, 103.51, 10, 18, 0, 25.0, tau=0, R001=105.5145).value, places=12
        )
        self.assertAlmostEqual(
            xpd14, models.itu530.XPD_outage_clear_air(40.4, -3.7, 100, 150, 30, 12, 40, 15).value, places=12
        )

    def test_v13_rain_d0_latitude_split_and_event_count(self):
        # P.530-13 uses d0 = 35*exp(-0.015*min(R001, 100)), r = 1/(1 + d/d0),
        # latitude-split scaling (|lat| >= 30 deg vs < 30 deg), v14 multipath, and no N_10s.
        models.itu530.change_version(13)
        self.assertEqual(models.itu530.get_version(), 13)

        # Analytical check of d0 distance factor and R001 > 100 mm/h cap
        d, f, el, tau = 20.0, 18.0, 0.0, 0.0
        for r001 in [40.0, 100.0, 140.0]:
            gamma_r = models.itu838.rain_specific_attenuation(r001, f, el, tau).value
            d0 = 35.0 * np.exp(-0.015 * min(r001, 100.0))
            expected_a001 = gamma_r * d / (1.0 + d / d0)
            got_a001 = models.itu530.rain_attenuation(45.0, 0.0, d, f, el, 0.01, tau=tau, R001=r001).value
            self.assertAlmostEqual(got_a001, expected_a001, places=10)

        # Latitude-split time-percentage scaling (vectorized North & South, low & high lat)
        lats = np.array([10.0, -25.0, 30.0, -45.0])
        lons = np.zeros_like(lats)
        r001 = 50.0
        a001_vec = models.itu530.rain_attenuation(lats, lons, d, f, el, 0.01, tau=tau, R001=r001).value
        for p_in in [0.001, 0.01, 0.1, 1.0]:
            ap_vec = models.itu530.rain_attenuation(lats, lons, d, f, el, p_in, tau=tau, R001=r001)
            low = np.abs(lats) < 30.0
            c1 = np.where(low, 0.07, 0.12)
            c2 = np.where(low, 0.855, 0.546)
            c3 = np.where(low, 0.139, 0.043)
            exp_vec = np.where(np.isclose(p_in, 0.01), a001_vec, a001_vec * c1 * p_in ** (-(c2 + c3 * np.log10(p_in))))
            np.testing.assert_allclose(ap_vec.value, exp_vec, rtol=1e-12)
            # Closed-form inverse round-trip on both latitude branches
            p_rt = models.itu530.inverse_rain_attenuation(lats, lons, d, f, el, ap_vec, tau=tau, R001=r001)
            np.testing.assert_allclose(p_rt.value, p_in, rtol=1e-8)

        # Low-lat vs high-lat differ for p != 0.01%
        a_low = models.itu530.rain_attenuation(10.0, 0.0, d, f, el, 0.001, tau=tau, R001=r001).value
        a_high = models.itu530.rain_attenuation(45.0, 0.0, d, f, el, 0.001, tau=tau, R001=r001).value
        self.assertNotAlmostEqual(a_low, a_high, places=1)

        # Multipath matches P.530-14 identically; XPD_outage_precipitation uses v13 A_0.01
        mp13 = models.itu530.multipath_loss(40.4, -3.7, 100, 150, 30, 12, 10).value
        xpd13 = models.itu530.XPD_outage_precipitation(1.17, 103.51, 10, 18, 0, 20, tau=0, R001=105.5145).value
        self.assertGreater(xpd13, 0.0)
        models.itu530.change_version(14)
        self.assertAlmostEqual(mp13, models.itu530.multipath_loss(40.4, -3.7, 100, 150, 30, 12, 10).value, places=12)
        xpd14 = models.itu530.XPD_outage_precipitation(1.17, 103.51, 10, 18, 0, 20, tau=0, R001=105.5145).value
        self.assertNotAlmostEqual(xpd13, xpd14, places=4)

        # rain_event_count and refractivity_increase_75m raise NotImplementedError in P.530-13
        models.itu530.change_version(13)
        with self.assertRaises(NotImplementedError):
            models.itu530.rain_event_count(40.4, -3.7, 10, 18, 0, 15.0, R001=40.0)
        with self.assertRaises(NotImplementedError):
            models.itu530.refractivity_increase_75m(40.4, -3.7)

    def test_v12_multipath_and_geoclimatic_eqs4_7(self):
        # P.530-12 (and P.530-9..11) uses K = 10^(-3.9 - 0.003*dN1) * max(s_a, 1)^(-0.42)
        # and pw = K * d^3.2 * (1 + |e_p|)^(-0.97) * 10^(0.032*f - 0.00085*h_L - A/10).
        lat, lon = 40.4, -3.7
        h_e, h_r, d, f, A = 100.0, 160.0, 30.0, 12.0, 25.0

        models.itu530.change_version(12)
        self.assertEqual(models.itu530.get_version(), 12)

        sa = float(np.maximum(models.itu530._ITU530_17_.s_a(np.array([[lat]]), np.array([[lon % 360.0]])), 1.0).item())
        dn1 = models.itu453.DN65(lat, lon, 1).value
        exp_k = 10.0 ** (-3.9 - 0.003 * dn1) * sa ** (-0.42)
        got_k = models.itu530.geoclimatic_factor(lat, lon).value
        self.assertAlmostEqual(got_k, exp_k, places=12)

        e_p = abs(h_r - h_e) / d
        h_l = min(h_e, h_r)
        exp_pw = exp_k * d**3.2 * (1.0 + e_p) ** (-0.97) * 10.0 ** (0.032 * f - 0.00085 * h_l - A / 10.0)
        got_pw = models.itu530.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A).value
        self.assertAlmostEqual(got_pw, exp_pw, places=12)
        self.assertEqual(models.itu530.multipath_loss_for_A(lat, lon, h_e, h_r, 0.0, f, A).value, 0.0)

        # Shallow fading, enhancement, and clear-air XPD dispatch through v12 multipath_loss_for_A
        mp_all = models.itu530.multipath_loss(lat, lon, h_e, h_r, d, f, 5.0).value
        enh = models.itu530.multipath_enhancement(lat, lon, h_e, h_r, d, f, 8.0).value
        xpd_ca = models.itu530.XPD_outage_clear_air(lat, lon, h_e, h_r, d, f, 30.0, 20.0).value
        self.assertTrue(0.0 < mp_all < 100.0)
        self.assertTrue(0.0 < enh < 100.0)
        self.assertTrue(0.0 < xpd_ca < 100.0)

        # Rain matches P.530-13 identically, while geoclimatic factor differs from P.530-13
        rain12 = models.itu530.rain_attenuation(lat, lon, 15.0, 18.0, 0.0, 0.05, R001=40.0).value
        models.itu530.change_version(13)
        self.assertNotAlmostEqual(got_k, models.itu530.geoclimatic_factor(lat, lon).value, places=6)
        self.assertAlmostEqual(
            rain12, models.itu530.rain_attenuation(lat, lon, 15.0, 18.0, 0.0, 0.05, R001=40.0).value, places=12
        )

        models.itu530.change_version(12)
        with self.assertRaises(NotImplementedError):
            models.itu530.rain_event_count(lat, lon, 15.0, 18.0, 0.0, 15.0, R001=40.0)

        # P.530-9, P.530-10, and P.530-11 match P.530-12 identically across all implemented methods
        for ver in [9, 10, 11]:
            models.itu530.change_version(ver)
            self.assertEqual(models.itu530.get_version(), ver)
            self.assertAlmostEqual(models.itu530.geoclimatic_factor(lat, lon).value, got_k, places=12)
            self.assertAlmostEqual(models.itu530.multipath_loss_for_A(lat, lon, h_e, h_r, d, f, A).value, got_pw, places=12)
            self.assertAlmostEqual(models.itu530.multipath_loss(lat, lon, h_e, h_r, d, f, 5.0).value, mp_all, places=12)
            self.assertAlmostEqual(
                models.itu530.rain_attenuation(lat, lon, 15.0, 18.0, 0.0, 0.05, R001=40.0).value, rain12, places=12
            )
            with self.assertRaises(NotImplementedError):
                models.itu530.rain_event_count(lat, lon, 15.0, 18.0, 0.0, 15.0, R001=40.0)
            with self.assertRaises(NotImplementedError):
                models.itu530.refractivity_increase_75m(lat, lon)

    def test_v8_analytical_and_pl_blocked_methods(self):
        # P.530-8 matches P.530-9 on diffraction, rain (d0 + latitude split), and precipitation XPD,
        # while raising NotImplementedError for p_L-dependent multipath/clear-air XPD and N_10s.
        models.itu530.change_version(9)
        f1_9 = models.itu530.fresnel_ellipse_radius(10, 10, 18).value
        ad_9 = models.itu530.diffraction_loss(10, 10, -5, 18).value
        r_hi_9 = models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        r_lo_9 = models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        xpd_pr_9 = models.itu530.XPD_outage_precipitation(45.0, 0.0, 15.0, 18.0, 0.0, 20.0, tau=0, R001=50.0).value

        models.itu530.change_version(8)
        self.assertEqual(models.itu530.get_version(), 8)
        self.assertAlmostEqual(models.itu530.fresnel_ellipse_radius(10, 10, 18).value, f1_9, places=12)
        self.assertAlmostEqual(models.itu530.diffraction_loss(10, 10, -5, 18).value, ad_9, places=12)
        self.assertAlmostEqual(
            models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value, r_hi_9, places=12
        )
        self.assertAlmostEqual(
            models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value, r_lo_9, places=12
        )
        self.assertNotAlmostEqual(r_hi_9, r_lo_9, places=1)
        p_rt = models.itu530.inverse_rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, r_lo_9, tau=0, R001=50.0).value
        self.assertAlmostEqual(p_rt, 0.001, places=8)
        self.assertAlmostEqual(
            models.itu530.XPD_outage_precipitation(45.0, 0.0, 15.0, 18.0, 0.0, 20.0, tau=0, R001=50.0).value,
            xpd_pr_9,
            places=12,
        )

        # Blocked / unavailable methods raise NotImplementedError
        with self.assertRaises(NotImplementedError):
            models.itu530.geoclimatic_factor(45.0, 0.0)
        with self.assertRaises(NotImplementedError):
            models.itu530.multipath_loss_for_A(45.0, 0.0, 100, 150, 30, 12, 20)
        with self.assertRaises(NotImplementedError):
            models.itu530.multipath_loss(45.0, 0.0, 100, 150, 30, 12, 10)
        with self.assertRaises(NotImplementedError):
            models.itu530.multipath_enhancement(45.0, 0.0, 100, 150, 30, 12, 8)
        with self.assertRaises(NotImplementedError):
            models.itu530.XPD_outage_clear_air(45.0, 0.0, 100, 150, 30, 12, 30, 20)
        with self.assertRaises(NotImplementedError):
            models.itu530.rain_event_count(45.0, 0.0, 15.0, 18.0, 0.0, 15.0, R001=50.0)
        with self.assertRaises(NotImplementedError):
            models.itu530.refractivity_increase_75m(45.0, 0.0)

    def test_v7_single_latitude_rain_and_xpd_precip(self):
        # P.530-7 uses the single all-latitude rain scaling law 0.12 * p^(-(0.546 + 0.043*log10(p)))
        # (no |lat| < 30 deg tropical branch), supports XPD_outage_precipitation, and blocks p_L methods.
        models.itu530.change_version(8)
        r_hi_8 = models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        r_lo_8 = models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        xpd_pr_8 = models.itu530.XPD_outage_precipitation(10.0, 0.0, 15.0, 18.0, 0.0, 20.0, tau=0, R001=50.0).value

        models.itu530.change_version(7)
        self.assertEqual(models.itu530.get_version(), 7)
        r_hi_7 = models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        r_lo_7 = models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        self.assertAlmostEqual(r_hi_7, r_hi_8, places=12)
        self.assertAlmostEqual(r_lo_7, r_hi_7, places=12)
        self.assertNotAlmostEqual(r_lo_7, r_lo_8, places=1)

        # Round-trip inversion across [0.001, 1.0]% for low and high latitudes
        lats = np.array([10.0, 45.0])
        lons = np.zeros_like(lats)
        for p_in in [0.001, 0.01, 0.1, 1.0]:
            ap = models.itu530.rain_attenuation(lats, lons, 20.0, 18.0, 0.0, p_in, tau=0, R001=50.0)
            self.assertAlmostEqual(ap.value[0], ap.value[1], places=12)
            p_rt = models.itu530.inverse_rain_attenuation(lats, lons, 20.0, 18.0, 0.0, ap, tau=0, R001=50.0)
            np.testing.assert_allclose(p_rt.value, p_in, rtol=1e-8)

        # Precipitation XPD matches P.530-8; multipath/clear-air XPD and N_10s raise NotImplementedError
        self.assertAlmostEqual(
            models.itu530.XPD_outage_precipitation(10.0, 0.0, 15.0, 18.0, 0.0, 20.0, tau=0, R001=50.0).value,
            xpd_pr_8,
            places=12,
        )
        with self.assertRaises(NotImplementedError):
            models.itu530.geoclimatic_factor(10.0, 0.0)
        with self.assertRaises(NotImplementedError):
            models.itu530.XPD_outage_clear_air(10.0, 0.0, 100, 150, 30, 12, 30, 20)
        with self.assertRaises(NotImplementedError):
            models.itu530.rain_event_count(10.0, 0.0, 15.0, 18.0, 0.0, 15.0, R001=50.0)

    def test_v5_v6_analytical_rain_diffraction_and_no_xpd_outage(self):
        # P.530-6 (and P.530-5) matches P.530-7 on diffraction, rain, and inverse rain,
        # while raising NotImplementedError on both XPD outage methods, multipath, and N_10s.
        models.itu530.change_version(7)
        f1_7 = models.itu530.fresnel_ellipse_radius(10, 10, 18).value
        ad_7 = models.itu530.diffraction_loss(10, 10, -5, 18).value
        r_lo_7 = models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value
        r_hi_7 = models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.1, tau=0, R001=50.0).value

        for ver in [5, 6]:
            models.itu530.change_version(ver)
            self.assertEqual(models.itu530.get_version(), ver)
            self.assertAlmostEqual(models.itu530.fresnel_ellipse_radius(10, 10, 18).value, f1_7, places=12)
            self.assertAlmostEqual(models.itu530.diffraction_loss(10, 10, -5, 18).value, ad_7, places=12)
            self.assertAlmostEqual(
                models.itu530.rain_attenuation(10.0, 0.0, 20.0, 18.0, 0.0, 0.001, tau=0, R001=50.0).value, r_lo_7, places=12
            )
            self.assertAlmostEqual(
                models.itu530.rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, 0.1, tau=0, R001=50.0).value, r_hi_7, places=12
            )
            p_rt = models.itu530.inverse_rain_attenuation(45.0, 0.0, 20.0, 18.0, 0.0, r_hi_7, tau=0, R001=50.0).value
            self.assertAlmostEqual(p_rt, 0.1, places=8)
            with self.assertRaises(NotImplementedError):
                models.itu530.XPD_outage_precipitation(10.0, 0.0, 15.0, 18.0, 0.0, 20.0, tau=0, R001=50.0)
            with self.assertRaises(NotImplementedError):
                models.itu530.XPD_outage_clear_air(10.0, 0.0, 100, 150, 30, 12, 30, 20)
            with self.assertRaises(NotImplementedError):
                models.itu530.geoclimatic_factor(10.0, 0.0)
            with self.assertRaises(NotImplementedError):
                models.itu530.multipath_loss(10.0, 0.0, 100, 150, 30, 12, 10)
            with self.assertRaises(NotImplementedError):
                models.itu530.rain_event_count(10.0, 0.0, 15.0, 18.0, 0.0, 15.0, R001=50.0)


class TestFunctionsRecommendation618(HermeticTestCase):
    MODEL_VERSIONS = SLANT_PATH_VERSIONS

    def setUp(self):
        super().setUp()
        self.versions = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]

    def test_all_functions_618(self, version=14):

        f = 29 * itur.u.GHz
        el = 31
        tau = 45
        Ls = 3 * itur.u.km
        hs = 0.05 * itur.u.km
        D = 1.2 * itur.u.m
        R001 = 34 * itur.u.mm / itur.u.hr
        lat = 51
        lon = -53
        p = 0.51

        a1 = 10
        a2 = 12
        lat1 = 51
        lon1 = -53
        lat2 = 52
        lon2 = -53
        el1 = 30
        el2 = 54

        Ap = 10

        P_k = P0 = 0.5

        models.itu618.rain_attenuation(lat, lon, f, el, p=p)
        models.itu618.rain_attenuation([lat, lat], [lon, lon], f, el, p=p)
        models.itu618.rain_attenuation([lat, lat], [lon, lon], [f, f], [el, el], p=p)
        models.itu618.rain_attenuation([lat, lat], [lon, lon], [f, f], [el, el], p=[p, p])

        models.itu618.rain_attenuation(lat, lon, f, el, hs=hs, p=p, R001=R001, tau=tau, Ls=Ls)
        models.itu618.rain_attenuation([lat, lat], [lon, lon], f, el, hs=hs, p=p, R001=R001, tau=tau, Ls=Ls)
        models.itu618.rain_attenuation([lat, lat], [lon, lon], [f, f], [el, el], hs=hs, p=p, R001=R001, tau=tau, Ls=Ls)
        models.itu618.rain_attenuation(
            [lat, lat], [lon, lon], [f, f], [el, el], hs=[hs, hs], p=[p, p], R001=[R001, R001], Ls=[Ls, Ls], tau=[tau, tau]
        )

        if version >= 12:
            models.itu618.rain_attenuation_probability(lat, lon, el)
            models.itu618.rain_attenuation_probability([lat, lat], [lon, lon], el)
            models.itu618.rain_attenuation_probability([lat, lat], [lon, lon], [el, el])

            models.itu618.rain_attenuation_probability(lat, lon, el, hs=hs, Ls=Ls, P0=P0)
            models.itu618.rain_attenuation_probability([lat, lat], [lon, lon], el, hs=hs, Ls=Ls, P0=P0)
            models.itu618.rain_attenuation_probability([lat, lat], [lon, lon], [el, el], hs=[hs, hs], Ls=[Ls, Ls], P0=[P0, P0])
        else:
            self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, lat, lon, el)

        if version >= 9:
            models.itu618.site_diversity_rain_outage_probability(
                lat1, lon1, a1, el1, lat2, lon2, a2, el2, f, tau=45, hs1=None, hs2=None
            )
        else:
            self.assertRaises(
                NotImplementedError,
                models.itu618.site_diversity_rain_outage_probability,
                lat1,
                lon1,
                a1,
                el1,
                lat2,
                lon2,
                a2,
                el2,
                f,
            )

        models.itu618.scintillation_attenuation(lat, lon, f, el, p, D)
        models.itu618.scintillation_attenuation([lat, lat], [lon, lon], [f, f], [el, el], p, D)
        models.itu618.scintillation_attenuation([lat, lat], [lon, lon], [f, f], [el, el], [p, p], [D, D])
        models.itu618.scintillation_attenuation_sigma(lat, lon, f, el, p, D)

        models.itu618.rain_cross_polarization_discrimination(Ap, f, el, p, tau=45)
        models.itu618.rain_cross_polarization_discrimination([Ap, Ap], [f, f], [el, el], [p, p], tau=45)
        models.itu618.rain_cross_polarization_discrimination([Ap, Ap], [f, f], [el, el], [p, p], tau=tau)
        models.itu618.rain_cross_polarization_discrimination([Ap, Ap], [f, f], [el, el], [p, p], tau=[tau, tau])

        if version >= 9:
            models.itu618.fit_rain_attenuation_to_lognormal(lat, lon, f, el, hs, P_k, tau)
            models.itu618.fit_rain_attenuation_to_lognormal([lat, lat], [lon, lon], [f, f], [el, el], hs, P_k, tau)
            models.itu618.fit_rain_attenuation_to_lognormal(
                [lat, lat], [lon, lon], [f, f], [el, el], [hs, hs], [P_k, P_k], [tau, tau]
            )
        else:
            self.assertRaises(
                NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, lat, lon, f, el, hs, P_k, tau
            )

    def test_618(self):

        for version in self.versions:
            models.itu618.change_version(version)
            self.test_all_functions_618(version)
            self.assertEqual(models.itu618.get_version(), version)

    def test_p618_14_eq66_and_plain_float_temperature(self):
        models.itu618.change_version(14)
        # Eq. (66): for 5% < p <= 50%, Ar is excluded and A = Ag + sqrt(Ac^2 + As^2)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(
                51.5, -0.14, 14.25, 30.0, 10.0, 1.0, return_contributions=True
            )
            rain_warnings = [x for x in w if "rain attenuation" in str(x.message)]
            self.assertEqual(len(rain_warnings), 0)
        self.assertEqual(Ar.value, 0.0)
        expected_A = Ag.value + np.sqrt(Ac.value**2 + As.value**2)
        self.assertAlmostEqual(A.value, expected_A, places=10)

        # Mixed array p crossing 5% threshold
        p_arr = np.array([1.0, 5.0, 10.0, 20.0])
        Ag_a, Ac_a, Ar_a, As_a, A_a = itur.atmospheric_attenuation_slant_path(
            51.5, -0.14, 14.25, 30.0, p_arr, 1.0, return_contributions=True
        )
        self.assertGreater(Ar_a.value[0], 0.0)
        self.assertGreater(Ar_a.value[1], 0.0)
        self.assertEqual(Ar_a.value[2], 0.0)
        self.assertEqual(Ar_a.value[3], 0.0)
        np.testing.assert_allclose(
            A_a.value[2:], Ag_a.value[2:] + np.sqrt(Ac_a.value[2:] ** 2 + As_a.value[2:] ** 2), rtol=1e-10
        )

        # Plain-float T (deg C) must match Quantity deg_C and Kelvin
        Ag_f, _, _, As_f, A_f = itur.atmospheric_attenuation_slant_path(
            51.5, -0.14, 20.0, 30.0, 1.0, 1.0, T=15.0, return_contributions=True
        )
        Ag_c, _, _, As_c, A_c = itur.atmospheric_attenuation_slant_path(
            51.5, -0.14, 20.0, 30.0, 1.0, 1.0, T=15.0 * itur.u.deg_C, return_contributions=True
        )
        Ag_k, _, _, _As_k, _A_k = itur.atmospheric_attenuation_slant_path(
            51.5, -0.14, 20.0, 30.0, 1.0, 1.0, T=288.15 * itur.u.K, return_contributions=True
        )
        self.assertGreater(Ag_f.value, 0.1)
        self.assertAlmostEqual(Ag_f.value, Ag_c.value, places=10)
        self.assertAlmostEqual(Ag_f.value, Ag_k.value, places=10)
        self.assertAlmostEqual(As_f.value, As_c.value, places=10)
        self.assertAlmostEqual(A_f.value, A_c.value, places=10)

    def test_rain_attenuation_edge_cases(self):
        models.itu618.change_version(14)
        # R001 == 0 => 0 dB (not NaN)
        A_zero_r = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.001, R001=0.0)
        self.assertEqual(A_zero_r.value, 0.0)

        # hs >= hr => 0 dB (even at el < 5 deg)
        A_high_hs = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 3.0, hs=6.0, p=0.01)
        self.assertEqual(A_high_hs.value, 0.0)

        # Step 10 el >= 25 deg continuity (no jump at el == 25)
        A_25 = models.itu618.rain_attenuation(25.0, -80.0, 20.0, 25.0, p=0.1, R001=50.0)
        A_25_eps = models.itu618.rain_attenuation(25.0, -80.0, 20.0, 25.0001, p=0.1, R001=50.0)
        self.assertAlmostEqual(A_25.value, A_25_eps.value, places=3)

        # tau as Quantity (u.deg)
        A_tau_q = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.01, tau=45.0 * itur.u.deg)
        A_tau_f = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.01, tau=45.0)
        self.assertAlmostEqual(A_tau_q.value, A_tau_f.value, places=10)

    def test_rain_probability_xpd_and_diversity_edge_cases(self):
        models.itu618.change_version(14)
        # el == 90 deg: P(A > 0) = P0 (no ZeroDivisionError)
        P_zenith = models.itu618.rain_attenuation_probability(51.5, -0.14, 90.0, P0=0.05)
        self.assertAlmostEqual(P_zenith.value, 5.0, places=10)

        # P0 as Quantity (% and dimensionless) matches raw float
        P_f = models.itu618.rain_attenuation_probability(51.5, -0.14, 30.0, P0=0.05)
        P_pct = models.itu618.rain_attenuation_probability(51.5, -0.14, 30.0, P0=5.0 * itur.u.pct)
        P_one = models.itu618.rain_attenuation_probability(51.5, -0.14, 30.0, P0=0.05 * itur.u.one)
        self.assertAlmostEqual(P_pct.value, P_f.value, places=10)
        self.assertAlmostEqual(P_one.value, P_f.value, places=10)
        self.assertEqual(models.itu618.rain_attenuation_probability(51.5, -0.14, 30.0, P0=0.0).value, 0.0)

        # XPD accepts Quantity Ap & tau, and returns NaN (not UnboundLocalError) for out-of-range f
        Ap_q = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.01)
        xpd_q = models.itu618.rain_cross_polarization_discrimination(Ap_q, 20.0, 30.0, 0.01, tau=45.0 * itur.u.deg)
        xpd_f = models.itu618.rain_cross_polarization_discrimination(Ap_q.value, 20.0, 30.0, 0.01, tau=45.0)
        self.assertAlmostEqual(xpd_q.value, xpd_f.value, places=10)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            xpd_oor = models.itu618.rain_cross_polarization_discrimination(10.0, 60.0, 30.0, 0.01)
        self.assertTrue(np.isnan(xpd_oor.value))

        # Site diversity: Quantity lon/tau and co-located sites (d == 0)
        p_div_q = models.itu618.site_diversity_rain_outage_probability(
            51.5 * itur.u.deg,
            -0.14 * itur.u.deg,
            10.0 * itur.u.dB,
            30.0 * itur.u.deg,
            51.5 * itur.u.deg,
            -0.14 * itur.u.deg,
            10.0 * itur.u.dB,
            30.0 * itur.u.deg,
            14.25 * itur.u.GHz,
            tau=45.0 * itur.u.deg,
        )
        self.assertTrue(np.isfinite(p_div_q.value))
        self.assertGreater(p_div_q.value, 0.0)

    def test_bivariate_normal_near_zenith_and_small_separation(self):
        models.itu618.change_version(14)
        # Near-zenith rain_attenuation_probability must converge smoothly to P(el=90)
        p_90 = models.itu618.rain_attenuation_probability(51.5, -0.14, 90.0, hs=0.1).value
        p_8999 = models.itu618.rain_attenuation_probability(51.5, -0.14, 89.99, hs=0.1).value
        p_89999 = models.itu618.rain_attenuation_probability(51.5, -0.14, 89.999, hs=0.1).value
        p_899999 = models.itu618.rain_attenuation_probability(51.5, -0.14, 89.9999, hs=0.1).value
        self.assertTrue(np.isfinite(p_899999))
        self.assertGreaterEqual(p_8999, p_89999)
        self.assertGreaterEqual(p_89999, p_899999)
        self.assertAlmostEqual(p_899999, p_90, delta=0.05)

        # Small separation site_diversity must converge smoothly to d=0 (no collapse to 0)
        p_d0 = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9, 52.4, 25.768, -80.205, 9, 52.4, 14.5, tau=0
        ).value
        p_d_tiny = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9, 52.4, 25.768 + 1e-6 / 111.195, -80.205, 9, 52.4, 14.5, tau=0
        ).value
        p_d_small = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9, 52.4, 25.768 + 1e-3 / 111.195, -80.205, 9, 52.4, 14.5, tau=0
        ).value
        self.assertAlmostEqual(p_d_tiny, p_d0, places=4)
        self.assertGreater(p_d_tiny, p_d_small)
        self.assertGreater(p_d_small, 0.04)

    def test_degenerate_diversity_xpd_quantity_and_v12_warnings(self):
        models.itu618.change_version(14)
        # hs >= hr -> site_diversity returns 0.0% (not NaN)
        p_high = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9, 52.4, 25.463, -80.486, 9, 52.4, 14.5, tau=0, hs1=10.0, hs2=10.0
        )
        self.assertEqual(p_high.value, 0.0)

        # Degenerate P_k <= 0.02 -> fit returns (0.0, 0.0) and preserves array shape
        sig, mu = models.itu618.fit_rain_attenuation_to_lognormal(51.5, -0.14, 20.0, 30.0, 0.1, 0.015, 45.0)
        self.assertEqual(sig, 0.0)
        self.assertEqual(mu, 0.0)
        sig_a, mu_a = models.itu618.fit_rain_attenuation_to_lognormal(
            [51.5, 41.9], [-0.14, 12.49], 20.0, [30.0, 40.0], None, 5.0, 45.0
        )
        self.assertEqual(len(sig_a), 2)
        self.assertEqual(len(mu_a), 2)

        # Ap == 0 -> XPD is +inf (not NaN)
        xpd_zero = models.itu618.rain_cross_polarization_discrimination(0.0, 14.25, 30.0, 0.01, 45.0)
        self.assertTrue(np.isposinf(xpd_zero.value))

        # Quantity lat/lon across P.618 wrappers & atmospheric_attenuation_slant_path
        r_ref = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.01)
        r_q = models.itu618.rain_attenuation(51.5 * itur.u.deg, -0.14 * itur.u.deg, 20.0, 30.0, p=0.01)
        self.assertAlmostEqual(r_q.value, r_ref.value, places=10)

        a_ref = itur.atmospheric_attenuation_slant_path(51.5, -0.14, 20.0, 30.0, 1.0, 1.0)
        a_q = itur.atmospheric_attenuation_slant_path(51.5 * itur.u.deg, -0.14 * itur.u.deg, 20.0, 30.0, 1.0, 1.0)
        self.assertAlmostEqual(a_q.value, a_ref.value, places=10)

        # 2D array with p > 5% and return_contributions=True must broadcast Ar shape
        lats = np.array([[51.5, 41.9], [40.4, 35.7]])
        lons = np.array([[-0.14, 12.49], [-3.7, 139.7]])
        els = np.full((2, 2), 30.0)
        Ag, Ac, Ar, As, A = itur.atmospheric_attenuation_slant_path(
            lats, lons, 20.0, els, 10.0, 1.0, return_contributions=True
        )
        for comp in (Ag, Ac, Ar, As, A):
            self.assertEqual(comp.shape, (2, 2))
        self.assertTrue(np.all(Ar.value == 0.0))

        # v12 hs >= hr at low elevation must not emit invalid sqrt RuntimeWarning
        models.itu618.change_version(12)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            a_v12 = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 1.0, hs=6.0, p=0.01, R001=30.0)
            sqrt_warnings = [x for x in w if "sqrt" in str(x.message)]
            self.assertEqual(len(sqrt_warnings), 0)
        self.assertEqual(a_v12.value, 0.0)

    def test_bivariate_normal_xpd_bands_zero_rain_and_v12_p_warnings(self):
        # __CDF_bivariate_normal__ edge cases: NaN, -inf, rho = -1
        bvn = models.itu618.__CDF_bivariate_normal__
        self.assertTrue(np.isnan(bvn(np.nan, 0.0, 0.5)))
        self.assertTrue(np.isnan(bvn(0.0, np.nan, 0.5)))
        self.assertTrue(np.isnan(bvn(0.0, 0.0, np.nan)))
        self.assertAlmostEqual(bvn(-np.inf, 0.0, 0.3), 0.5, places=12)
        self.assertAlmostEqual(bvn(0.0, -np.inf, 0.3), 0.5, places=12)
        self.assertAlmostEqual(bvn(0.0, 0.0, -1.0), 0.0, places=12)

        # site_diversity_rain_outage_probability with P_1 == 0 returns 0.0%
        models.itu618.change_version(14)
        p_zero = models.itu618.site_diversity_rain_outage_probability(
            -85.0, 37.2, 5.0, 30.0, -85.0, 37.5, 5.0, 30.0, 14.5, tau=45.0
        )
        self.assertEqual(p_zero.value, 0.0)

        # XPD in 4 <= f < 6 GHz (scaling branch) and 40 <= f <= 55 GHz
        xpd_5 = models.itu618.rain_cross_polarization_discrimination(5.0, 5.0, 30.0, 0.01, 45.0)
        xpd_45 = models.itu618.rain_cross_polarization_discrimination(5.0, 45.0, 30.0, 0.01, 45.0)
        self.assertTrue(np.isfinite(xpd_5.value))
        self.assertTrue(np.isfinite(xpd_45.value))

        # v12 rain_attenuation warns for p < 0.001 or p > 5
        models.itu618.change_version(12)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            a_low = models.itu618.rain_attenuation(51.5, -0.14, 20.0, 30.0, p=0.0005)
            self.assertTrue(any("P.618-12" in str(x.message) or "618-12" in str(x.message) for x in w))
        self.assertTrue(np.isfinite(a_low.value))

    def test_p618_11(self):
        # P.618-11 (2013-09): §2.2.1.2 rain_attenuation_probability did not exist yet;
        # rain attenuation, scintillation, XPD, and site diversity match P.618-13.
        models.itu618.change_version(13)
        r13 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value
        s13 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x13 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value
        d13 = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
        ).value

        models.itu618.change_version(11)
        self.assertEqual(models.itu618.get_version(), 11)
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertAlmostEqual(models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value, r13, places=12)
        self.assertAlmostEqual(
            models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s13, places=12
        )
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x13, places=12
        )
        d11 = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
        ).value
        self.assertAlmostEqual(d11, d13, places=12)

        # Cross-validate __CDF_bivariate_normal__ and site_diversity_rain_outage_probability
        # against official ITU-R SampleCode_P618-11_s2241.m equations (Eqs. 19-26).
        from scipy.special import erfcinv

        bvn = models.itu618.__CDF_bivariate_normal__
        # Symmetry and independent (rho=0) exact identities for bivnor(a, b, rho)
        self.assertAlmostEqual(bvn(1.2, 0.7, 0.45), bvn(0.7, 1.2, 0.45), places=12)
        self.assertAlmostEqual(bvn(0.0, 0.0, 0.0), 0.25, places=12)
        self.assertAlmostEqual(bvn(0.0, 0.0, 0.5), 1.0 / 3.0, places=12)  # 0.25 + arcsin(0.5)/(2*pi)

        lat1, lon1, el1, a1 = 25.768, -80.205, 52.4, 9.0
        lat2, lon2, el2, a2 = 25.463, -80.486, 52.5, 3.0
        dist = itur.utils.compute_distance_earth_to_earth(lat1, lon1, lat2, lon2)
        rho_r = 0.7 * np.exp(-dist / 60.0) + 0.3 * np.exp(-((dist / 700.0) ** 2))
        rho_a = 0.94 * np.exp(-dist / 30.0) + 0.06 * np.exp(-((dist / 500.0) ** 2))
        pr1 = models.itu837.rainfall_probability(lat1, lon1).value
        pr2 = models.itu837.rainfall_probability(lat2, lon2).value
        r1 = np.sqrt(2.0) * erfcinv(2.0 * pr1 / 100.0)
        r2 = np.sqrt(2.0) * erfcinv(2.0 * pr2 / 100.0)
        p_r = bvn(r1, r2, rho_r)
        sig1, m1 = models.itu618.fit_rain_attenuation_to_lognormal(lat1, lon1, 14.5, el1, None, pr1, 0)
        sig2, m2 = models.itu618.fit_rain_attenuation_to_lognormal(lat2, lon2, 14.5, el2, None, pr2, 0)
        p_a = bvn((np.log(a1) - m1) / sig1, (np.log(a2) - m2) / sig2, rho_a)
        self.assertAlmostEqual(d11, 100.0 * p_r * p_a, places=12)

    def test_p618_10(self):
        # P.618-10 (2009-10): mathematically identical to P.618-11 for all exposed methods
        # (including 6-55 GHz piecewise XPD introduced in v10 and site diversity from v9).
        models.itu618.change_version(11)
        r11 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value
        s11 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x11_lo = models.itu618.rain_cross_polarization_discrimination(5.0, 7.0, 35.0, 0.01, 45.0).value
        x11_hi = models.itu618.rain_cross_polarization_discrimination(10.0, 45.0, 35.0, 0.01, 0.0).value
        d11 = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
        ).value

        models.itu618.change_version(10)
        self.assertEqual(models.itu618.get_version(), 10)
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertAlmostEqual(models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value, r11, places=12)
        self.assertAlmostEqual(
            models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s11, places=12
        )
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(5.0, 7.0, 35.0, 0.01, 45.0).value, x11_lo, places=12
        )
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 45.0, 35.0, 0.01, 0.0).value, x11_hi, places=12
        )
        self.assertAlmostEqual(
            models.itu618.site_diversity_rain_outage_probability(
                25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
            ).value,
            d11,
            places=12,
        )

    def test_p618_9(self):
        # P.618-9 (2007-08): introduces §2.2.4.1 log-normal site diversity; uses pre-v10
        # XPD equations (8-35 GHz, Cf = 30 log10 f, V = 12.8 f^0.19 or 22.6, C_sigma = 0.0052 sigma^2).
        models.itu618.change_version(10)
        r10 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value
        s10 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        d10 = models.itu618.site_diversity_rain_outage_probability(
            25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
        ).value

        models.itu618.change_version(9)
        self.assertEqual(models.itu618.get_version(), 9)
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertAlmostEqual(models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value, r10, places=12)
        self.assertAlmostEqual(
            models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s10, places=12
        )
        self.assertAlmostEqual(
            models.itu618.site_diversity_rain_outage_probability(
                25.768, -80.205, 9.0, 52.4, 25.463, -80.486, 3.0, 52.5, 14.5, tau=0
            ).value,
            d10,
            places=12,
        )

        # Analytical XPD verification across 8-20 GHz, 20-35 GHz, and 4-8 GHz scaling
        for f_ghz, p_pct, tau_deg, el_deg, ap_db in [
            (12.0, 0.01, 45.0, 30.0, 8.0),
            (28.0, 0.001, 0.0, 40.0, 15.0),
            (14.25, 0.1, 22.5, 25.0, 5.0),
            (20.0, 1.0, 90.0, 50.0, 3.0),
        ]:
            cf = 30.0 * np.log10(f_ghz)
            v_f = 12.8 * f_ghz**0.19 if f_ghz <= 20.0 else 22.6
            ca = v_f * np.log10(ap_db)
            c_tau = -10.0 * np.log10(1.0 - 0.484 * (1.0 + np.cos(np.deg2rad(4.0 * tau_deg))))
            c_theta = -40.0 * np.log10(np.cos(np.deg2rad(el_deg)))
            sigma_c = 15.0 if p_pct <= 0.001 else (10.0 if p_pct <= 0.01 else (5.0 if p_pct <= 0.1 else 0.0))
            xpd_rain = cf - ca + c_tau + c_theta + 0.0052 * sigma_c**2
            expected = xpd_rain * (1.0 - (0.3 + 0.1 * np.log10(p_pct)) / 2.0)
            got = models.itu618.rain_cross_polarization_discrimination(ap_db, f_ghz, el_deg, p_pct, tau_deg).value
            self.assertAlmostEqual(got, expected, places=10)

        # 4 <= f < 8 GHz scales from 8 GHz via §4.3: XPD(f) = XPD(8) - 20 log10(f / 8)
        xpd_8 = models.itu618.rain_cross_polarization_discrimination(5.0, 8.0, 30.0, 0.01, 45.0).value
        xpd_5 = models.itu618.rain_cross_polarization_discrimination(5.0, 5.0, 30.0, 0.01, 45.0).value
        self.assertAlmostEqual(xpd_5, xpd_8 - 20.0 * np.log10(5.0 / 8.0), places=10)

        # Ap <= 0 -> +inf; f > 35 or f < 4 -> NaN + warning; el > 60 -> warning
        self.assertTrue(np.isposinf(models.itu618.rain_cross_polarization_discrimination(0.0, 12.0, 30.0, 0.01, 45.0).value))
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            x_hi = models.itu618.rain_cross_polarization_discrimination(10.0, 40.0, 30.0, 0.01, 45.0).value
            x_lo = models.itu618.rain_cross_polarization_discrimination(10.0, 3.0, 30.0, 0.01, 45.0).value
            _ = models.itu618.rain_cross_polarization_discrimination(10.0, 12.0, 70.0, 0.01, 45.0).value
            self.assertGreaterEqual(len(w), 3)
        self.assertTrue(np.isnan(x_hi))
        self.assertTrue(np.isnan(x_lo))

    def test_p618_8(self):
        # P.618-8 (2003-04): log-normal site diversity (§2.2.4.1) and rain probability (§2.2.1.2)
        # do not exist yet; rain attenuation, scintillation, and XPD match P.618-9.
        models.itu618.change_version(9)
        r9 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value
        s9 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x9 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(8)
        self.assertEqual(models.itu618.get_version(), 8)
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError,
            models.itu618.site_diversity_rain_outage_probability,
            25.768,
            -80.205,
            9.0,
            52.4,
            25.463,
            -80.486,
            3.0,
            52.5,
            14.5,
        )
        self.assertRaises(
            NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, 40.4, -3.7, 20.0, 35.0, 0.1, 5.0, 45.0
        )
        self.assertAlmostEqual(models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value, r9, places=12)
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s9, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x9, places=12
        )

    def test_p618_7(self):
        # P.618-7 (2001-02): mathematically identical to P.618-8 for all exposed methods
        # (rain attenuation uses P.839 rain_height h_R, scintillation, and 8-35 GHz XPD).
        models.itu618.change_version(8)
        r8 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value
        s8 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x8 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(7)
        self.assertEqual(models.itu618.get_version(), 7)
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError,
            models.itu618.site_diversity_rain_outage_probability,
            25.768,
            -80.205,
            9.0,
            52.4,
            25.463,
            -80.486,
            3.0,
            52.5,
            14.5,
        )
        self.assertRaises(
            NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, 40.4, -3.7, 20.0, 35.0, 0.1, 5.0, 45.0
        )
        self.assertAlmostEqual(models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, p=0.01).value, r8, places=12)
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s8, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x8, places=12
        )

    def test_p618_6(self):
        # P.618-6 (1999-10): §2.2.1.1 Step 1 defines h'R = h0 (0°C isotherm height from P.839,
        # without the +0.36 km rain-height offset introduced in P.839-3 / P.618-7).
        models.itu839.change_version(4)
        models.itu618.change_version(7)
        # Under P.839-4, h_R = h_0 + 0.36 km, so P.618-6 at hs must equal P.618-7 at hs + 0.36 km
        r7_shifted = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, hs=0.5 + 0.36, p=0.01, R001=35.0).value
        r7_same_hs = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, hs=0.5, p=0.01, R001=35.0).value
        s7 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x7 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(6)
        self.assertEqual(models.itu618.get_version(), 6)
        r6 = models.itu618.rain_attenuation(40.4, -3.7, 20.0, 35.0, hs=0.5, p=0.01, R001=35.0).value
        self.assertAlmostEqual(r6, r7_shifted, places=12)
        self.assertLess(r6, r7_same_hs)

        # Also verify parity on scintillation & XPD and NotImplementedError on newer methods
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s7, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x7, places=12
        )
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError,
            models.itu618.site_diversity_rain_outage_probability,
            25.768,
            -80.205,
            9.0,
            52.4,
            25.463,
            -80.486,
            3.0,
            52.5,
            14.5,
        )
        self.assertRaises(
            NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, 40.4, -3.7, 20.0, 35.0, 0.1, 5.0, 45.0
        )

    def test_p618_5(self):
        # P.618-5 (1997-05): pre-1999 rain attenuation model (§2.2.1.1 Eqs. 4-11),
        # with 5-piece asymmetric N/S h_R, L0 = 35 exp(-0.015 min(R001, 100)),
        # no vertical adjustment factor, and Ap/A001 = 0.12 p^(-(0.546 + 0.043 log10 p)).
        models.itu618.change_version(6)
        s6 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x6 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(5)
        self.assertEqual(models.itu618.get_version(), 5)

        # Verify all latitude branches of Eq. (4) against manual formula
        test_cases = [
            (45.0, 5.0 - 0.075 * (45.0 - 23.0), 30.0, 0.2, 40.0),  # phi > 23 (Northern)
            (10.0, 5.0, 25.0, 0.1, 60.0),  # 0 <= phi <= 23
            (-15.0, 5.0, 35.0, 0.1, 50.0),  # -21 <= phi <= 0
            (-40.0, 5.0 + 0.1 * (-40.0 + 21.0), 20.0, 0.1, 35.0),  # -71 <= phi < -21
            (35.0, 5.0 - 0.075 * (35.0 - 23.0), 3.0, 0.1, 120.0),  # el < 5 deg & R001 > 100 cap
        ]
        for lat, hr_exp, el, hs, r001 in test_cases:
            dh = hr_exp - hs
            if el >= 5.0:
                ls_exp = dh / np.sin(np.deg2rad(el))
            else:
                ls_exp = 2.0 * dh / (np.sqrt(np.sin(np.deg2rad(el)) ** 2 + 2.0 * dh / 8500.0) + np.sin(np.deg2rad(el)))
            lg_exp = ls_exp * np.cos(np.deg2rad(el))
            l0_exp = 35.0 * np.exp(-0.015 * min(r001, 100.0))
            r_fac = 1.0 / (1.0 + lg_exp / l0_exp)
            gamma_r = models.itu838.rain_specific_attenuation(r001, 14.25, el, 45.0).value
            a001_exp = gamma_r * ls_exp * r_fac
            got = models.itu618.rain_attenuation(lat, 0.0, 14.25, el, hs=hs, p=0.01, R001=r001, tau=45.0).value
            self.assertAlmostEqual(got, a001_exp, places=10)

        # Verify phi < -71 -> h_R = 0 -> A = 0 for hs >= 0, and R001 = 0 -> A = 0
        self.assertEqual(models.itu618.rain_attenuation(-75.0, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=20.0).value, 0.0)
        self.assertEqual(models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=0.0).value, 0.0)

        # Verify Eq. (11) scaling factors: 0.12, ~0.38, 1.0, ~2.14 for 1%, 0.1%, 0.01%, 0.001%
        a001 = models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=40.0).value
        a1 = models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=1.0, R001=40.0).value
        a01 = models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=0.1, R001=40.0).value
        a0001 = models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=0.001, R001=40.0).value
        self.assertAlmostEqual(a1 / a001, 0.12, places=10)
        self.assertAlmostEqual(a01 / a001, 0.12 * 0.1 ** (-(0.546 + 0.043 * (-1.0))), places=10)
        self.assertAlmostEqual(a0001 / a001, 0.12 * 0.001 ** (-(0.546 + 0.043 * (-3.0))), places=10)
        self.assertAlmostEqual(a01 / a001, 0.38, places=2)
        self.assertAlmostEqual(a0001 / a001, 2.14, places=2)

        # Warning when p > 1% or p < 0.001%
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            _ = models.itu618.rain_attenuation(45.0, 0.0, 14.25, 30.0, hs=0.1, p=2.0, R001=40.0)
            self.assertTrue(any("0.001% and 1%" in str(x.message) for x in w))

        # Scintillation & XPD parity with v6, and NotImplementedError on newer methods
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s6, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x6, places=12
        )
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError,
            models.itu618.site_diversity_rain_outage_probability,
            25.768,
            -80.205,
            9.0,
            52.4,
            25.463,
            -80.486,
            3.0,
            52.5,
            14.5,
        )

    def test_p618_4(self):
        # P.618-4 (1995-10): differs from P.618-5 only in Eq. (4) effective rain height h_R:
        # symmetric in |lat|: 3.0 + 0.028 |lat| (|lat| < 36°), 4.0 - 0.075 (|lat| - 36) (|lat| >= 36°).
        models.itu618.change_version(5)
        r5_eq = models.itu618.rain_attenuation(0.0, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=50.0).value
        s5 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x5 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(4)
        self.assertEqual(models.itu618.get_version(), 4)

        # Analytical verification at equator (h_R=3.0), mid-low (|lat|=20), boundary (36), high (50)
        for lat, hr_exp in [
            (0.0, 3.0),
            (20.0, 3.0 + 0.028 * 20.0),
            (-20.0, 3.0 + 0.028 * 20.0),
            (36.0, 4.0),
            (-36.0, 4.0),
            (50.0, 4.0 - 0.075 * (50.0 - 36.0)),
            (-50.0, 4.0 - 0.075 * (50.0 - 36.0)),
        ]:
            dh = hr_exp - 0.1
            ls_exp = dh / np.sin(np.deg2rad(30.0))
            lg_exp = ls_exp * np.cos(np.deg2rad(30.0))
            r_fac = 1.0 / (1.0 + lg_exp / (35.0 * np.exp(-0.015 * 50.0)))
            gamma_r = models.itu838.rain_specific_attenuation(50.0, 14.25, 30.0, 45.0).value
            expected = gamma_r * ls_exp * r_fac
            got = models.itu618.rain_attenuation(lat, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=50.0, tau=45.0).value
            self.assertAlmostEqual(got, expected, places=10)

        # Equator attenuation is lower in v4 (h_R = 3.0 km) than in v5 (h_R = 5.0 km)
        r4_eq = models.itu618.rain_attenuation(0.0, 0.0, 14.25, 30.0, hs=0.1, p=0.01, R001=50.0).value
        self.assertLess(r4_eq, r5_eq)

        # Symmetric across Northern and Southern hemispheres
        r4_n = models.itu618.rain_attenuation(42.0, 0.0, 14.25, 30.0, hs=0.1, p=0.1, R001=30.0).value
        r4_s = models.itu618.rain_attenuation(-42.0, 0.0, 14.25, 30.0, hs=0.1, p=0.1, R001=30.0).value
        self.assertAlmostEqual(r4_n, r4_s, places=12)

        # High polar latitude (|lat| = 90° -> h_R = -0.05 <= hs) -> 0.0 dB
        self.assertEqual(models.itu618.rain_attenuation(90.0, 0.0, 14.25, 30.0, hs=0.0, p=0.01, R001=20.0).value, 0.0)

        # Scintillation & XPD parity with v5 and NotImplementedError on newer methods
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s5, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x5, places=12
        )
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, 40.4, -3.7, 20.0, 35.0, 0.1, 5.0, 45.0
        )

    def test_p618_3(self):
        # P.618-3 (1994-08): mathematically identical to P.618-4 for all exposed methods
        # (rain attenuation §2.2.1.1, scintillation §2.4.1, and 8-35 GHz XPD §4.1).
        models.itu618.change_version(4)
        r4 = models.itu618.rain_attenuation([0.0, 20.0, 45.0], [0.0, 0.0, 0.0], 14.25, 30.0, hs=0.1, p=0.01, R001=40.0).value
        s4 = models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value
        x4 = models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value

        models.itu618.change_version(3)
        self.assertEqual(models.itu618.get_version(), 3)
        r3 = models.itu618.rain_attenuation([0.0, 20.0, 45.0], [0.0, 0.0, 0.0], 14.25, 30.0, hs=0.1, p=0.01, R001=40.0).value
        np.testing.assert_allclose(r3, r4, rtol=0, atol=1e-12)
        self.assertAlmostEqual(models.itu618.scintillation_attenuation(40.4, -3.7, 14.25, 35.0, 0.1, 1.2).value, s4, places=12)
        self.assertAlmostEqual(
            models.itu618.rain_cross_polarization_discrimination(10.0, 14.25, 35.0, 0.01, 45.0).value, x4, places=12
        )
        self.assertRaises(NotImplementedError, models.itu618.rain_attenuation_probability, 40.4, -3.7, 35.0)
        self.assertRaises(
            NotImplementedError,
            models.itu618.site_diversity_rain_outage_probability,
            25.768,
            -80.205,
            9.0,
            52.4,
            25.463,
            -80.486,
            3.0,
            52.5,
            14.5,
        )
        self.assertRaises(
            NotImplementedError, models.itu618.fit_rain_attenuation_to_lognormal, 40.4, -3.7, 20.0, 35.0, 0.1, 5.0, 45.0
        )


class TestFunctionsRecommendation676(HermeticTestCase):
    MODEL_VERSIONS = {
        "itu453": 13,
        "itu676": 13,
        "itu835": 6,
        "itu836": 6,
        "itu1510": 1,
        "itu1511": 3,
    }

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]

    @staticmethod
    def test_all_functions_676():

        r = 5 * itur.u.km
        f = 29 * itur.u.GHz
        el = 71
        el_low = 4
        rho = 7.5
        P = 1013 * itur.u.hPa
        T = 15 * itur.u.deg_C
        V_t = 20 * itur.u.kg / itur.u.m**2
        h = 0.05 * itur.u.km
        h1 = 0.05 * itur.u.km
        h2 = 0.15 * itur.u.km
        lat = 51
        lon = -53
        p = 0.51

        models.itu676.gaseous_attenuation_terrestrial_path(r, f, el, rho, P, T, "approx")
        models.itu676.gaseous_attenuation_terrestrial_path(r, f, el, rho, P, T, "exact")
        models.itu676.gaseous_attenuation_terrestrial_path(r, [f, f], [el, el], [rho, rho], [P, P], [T, T], "approx")
        models.itu676.gaseous_attenuation_terrestrial_path(r, [f, f], [el, el], [rho, rho], [P, P], [T, T], "exact")

        models.itu676.gaseous_attenuation_inclined_path(f, el, rho, P, T, h1=h1, h2=h2, mode="approx")
        models.itu676.gaseous_attenuation_inclined_path(f, el, rho, P, T, h1=h1, h2=h2, mode="exact")
        models.itu676.gaseous_attenuation_inclined_path(
            [f, f], [el, el], [rho, rho], [P, P], [T, T], h1=h1, h2=h2, mode="approx"
        )
        models.itu676.gaseous_attenuation_inclined_path(
            [f, f], [el, el], [rho, rho], [P, P], [T, T], h1=h1, h2=h2, mode="exact"
        )
        models.itu676.gaseous_attenuation_inclined_path(f, el, rho, P, T, h1=h1, h2=h2, mode="approx")
        models.itu676.gaseous_attenuation_inclined_path(f, el, rho, P, T, h1=h1, h2=h2, mode="exact")

        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            models.itu676.gaseous_attenuation_inclined_path(f, el_low, rho, P, T, h1=h1, h2=h2, mode="approx")
            models.itu676.gaseous_attenuation_inclined_path(f, el_low, rho, P, T, h1=h1, h2=h2, mode="exact")
            models.itu676.gaseous_attenuation_inclined_path(
                [f, f], [el_low, el_low], [rho, rho], [P, P], [T, T], h1=h1, h2=h2, mode="approx"
            )
            models.itu676.gaseous_attenuation_inclined_path(
                [f, f], [el_low, el_low], [rho, rho], [P, P], [T, T], h1=h1, h2=h2, mode="exact"
            )
            models.itu676.gaseous_attenuation_inclined_path(f, el_low, rho, P, T, h1=h1, h2=h2, mode="approx")
            models.itu676.gaseous_attenuation_inclined_path(f, el_low, rho, P, T, h1=h1, h2=h2, mode="exact")
        if models.itu676.get_version() >= 5:
            assert len(w) > 0

        models.itu676.gaseous_attenuation_slant_path(f, el, rho, P, T, V_t=None, h=None, mode="approx")
        models.itu676.gaseous_attenuation_slant_path(f, el, rho, P, T, V_t=None, h=None, mode="exact")
        models.itu676.gaseous_attenuation_slant_path(
            [f, f], [el, el], [rho, rho], [P, P], [T, T], V_t=None, h=None, mode="approx"
        )
        models.itu676.gaseous_attenuation_slant_path(
            [f, f], [el, el], [rho, rho], [P, P], [T, T], V_t=None, h=None, mode="exact"
        )
        models.itu676.gaseous_attenuation_slant_path(f, el, rho, P, T, V_t=V_t, h=h, mode="exact")
        models.itu676.gaseous_attenuation_slant_path(
            [f, f], [el, el], [rho, rho], [P, P], [T, T], V_t=[V_t, V_t], h=[h, h], mode="exact"
        )

        if models.itu676.get_version() >= 3:
            models.itu676.gaseous_attenuation_slant_path(f, el, rho, P, T, V_t=V_t, h=h, mode="approx")
            models.itu676.gaseous_attenuation_slant_path(
                [f, f], [el, el], [rho, rho], [P, P], [T, T], V_t=[V_t, V_t], h=[h, h], mode="approx"
            )

            models.itu676.zenit_water_vapour_attenuation(lat, lon, p, f, V_t=None, h=None)
            models.itu676.zenit_water_vapour_attenuation([lat, lat], [lon, lon], [p, p], [f, f], V_t=None, h=None)
            models.itu676.zenit_water_vapour_attenuation(lat, lon, p, f, V_t=V_t, h=h)
            models.itu676.zenit_water_vapour_attenuation([lat, lat], [lon, lon], [p, p], [f, f], V_t=[V_t, V_t], h=[h, h])

        models.itu676.gammaw_approx(f, P, rho, T)
        models.itu676.gammaw_approx([f, f], [P, P], [rho, rho], [T, T])

        models.itu676.gamma0_approx(f, P, rho, T)
        models.itu676.gamma0_approx([f, f], [P, P], [rho, rho], [T, T])

        if models.itu676.get_version() == 11:
            models.itu676.gamma0_exact(f, P, rho, T)
            models.itu676.gamma0_exact([f, f], [P, P], [rho, rho], [T, T])

            models.itu676.gammaw_exact(f, P, rho, T)
            models.itu676.gammaw_exact([f, f], [P, P], [rho, rho], [T, T])

    def test_676(self):

        for version in self.versions:
            models.itu676.change_version(version)
            self.test_all_functions_676()
            self.assertEqual(models.itu676.get_version(), version)

    def test_gamma_approx_delegation_and_v9_tables(self):
        # v12 and v13 gamma0_approx / gammaw_approx must return their own component
        for ver in (12, 13):
            models.itu676.change_version(ver)
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                g0_ap = models.itu676.gamma0_approx(183.31, 1003.28, 7.5, 288.15)
                gw_ap = models.itu676.gammaw_approx(60.0, 1003.28, 7.5, 288.15)
            g0_ex = models.itu676.gamma0_exact(183.31, 1003.28, 7.5, 288.15)
            gw_ex = models.itu676.gammaw_exact(60.0, 1003.28, 7.5, 288.15)
            self.assertAlmostEqual(g0_ap.value, g0_ex.value, places=12)
            self.assertAlmostEqual(gw_ap.value, gw_ex.value, places=12)
            self.assertLess(g0_ap.value, 0.1)
            self.assertLess(gw_ap.value, 1.0)

        # v9 path methods must use v9 spectroscopic tables (not v10)
        models.itu676.change_version(9)
        g_v9 = models.itu676.gamma_exact(60.0, 1003.28, 7.5, 288.15).value
        a_v9 = models.itu676.gaseous_attenuation_terrestrial_path(1.0, 60.0, 0.0, 7.5, 1003.28, 288.15, mode="exact").value
        self.assertAlmostEqual(a_v9, g_v9, places=10)

    def test_slant_exact_p_dry_and_vt_without_h(self):
        models.itu676.change_version(13)
        # Official ITU-R P.676-13 Annex 1 ValEx: f=28 GHz, el=30 deg, rho=7.5 -> 0.470811734728705 dB
        a_ex = models.itu676.gaseous_attenuation_slant_path(28.0, 30.0, 7.5, 1013.25, 288.15, mode="exact")
        self.assertAlmostEqual(a_ex.value, 0.470811734728705, places=10)

        # v13 slant_path approx must honor V_t even when h=None
        a_no_vt = models.itu676.gaseous_attenuation_slant_path(
            22.235, 30.0, 7.5, 1003.28, 288.15, V_t=None, h=None, mode="approx"
        )
        a_with_vt = models.itu676.gaseous_attenuation_slant_path(
            22.235, 30.0, 7.5, 1003.28, 288.15, V_t=40.0, h=None, mode="approx"
        )
        a_with_vt_h = models.itu676.gaseous_attenuation_slant_path(
            22.235, 30.0, 7.5, 1003.28, 288.15, V_t=40.0, h=0.0, mode="approx"
        )
        self.assertAlmostEqual(a_with_vt.value, a_with_vt_h.value, places=12)
        self.assertGreater(a_with_vt.value, a_no_vt.value * 1.5)

    def test_inclined_path_exact_symmetry_zenith_and_warnings(self):
        models.itu676.change_version(13)
        # mode='exact' must include water vapour attenuation (not gammaw=0)
        a_ex = models.itu676.gaseous_attenuation_inclined_path(22.235, 30.0, 7.5, 1003.28, 288.15, 0.5, 2.0, mode="exact")
        self.assertGreater(a_ex.value, 0.3)

        # h1 > h2 must be positive and symmetric with h1 < h2 (including low el)
        a_up = models.itu676.gaseous_attenuation_inclined_path(22.235, 30.0, 7.5, 1003.28, 288.15, 0.5, 2.0, mode="approx")
        a_dn = models.itu676.gaseous_attenuation_inclined_path(22.235, 30.0, 7.5, 1003.28, 288.15, 2.0, 0.5, mode="approx")
        self.assertAlmostEqual(a_up.value, a_dn.value, places=12)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            a_low_dn = models.itu676.gaseous_attenuation_inclined_path(
                22.235, 1.0, 7.5, 1003.28, 288.15, 2.0, 0.5, mode="approx"
            )
        self.assertTrue(np.isfinite(a_low_dn.value))
        self.assertGreater(a_low_dn.value, 0.0)

        # el == 90 deg and terrestrial el == 0 deg must emit no elevation warnings
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            a_zen = models.itu676.gaseous_attenuation_inclined_path(
                22.235, 90.0, 7.5, 1003.28, 288.15, 0.5, 2.0, mode="approx"
            )
            a_ter = models.itu676.gaseous_attenuation_terrestrial_path(1.0, 22.235, 0.0, 7.5, 1003.28, 288.15)
            el_warns = [x for x in w if "elevation" in str(x.message)]
            self.assertEqual(len(el_warns), 0)
        self.assertGreater(a_zen.value, 0.0)
        self.assertGreater(a_ter.value, 0.0)

        # V_t == 0 -> 0.0 dB (not NaN) across all versions
        for ver in (9, 10, 11, 12, 13):
            models.itu676.change_version(ver)
            aw0 = models.itu676.zenit_water_vapour_attenuation(40.0, -3.0, 50.0, 22.235, V_t=0.0, h=0.0)
            self.assertEqual(aw0.value, 0.0)

    def test_slant_exact_station_altitude_h(self):
        # Exact slant-path integration must honor station altitude h > 0
        # (monotonically decreasing with h, 0 dB above 100 km, unchanged at h=0)
        for ver in (10, 11, 12, 13):
            models.itu676.change_version(ver)
            a_none = models.itu676.gaseous_attenuation_slant_path(
                22.235, 30.0, 7.5, 1003.28, 288.15, h=None, mode="exact"
            ).value
            a_0 = models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1003.28, 288.15, h=0.0, mode="exact").value
            a_2 = models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1003.28, 288.15, h=2.0, mode="exact").value
            a_5 = models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1003.28, 288.15, h=5.0, mode="exact").value
            a_105 = models.itu676.gaseous_attenuation_slant_path(
                22.235, 30.0, 7.5, 1003.28, 288.15, h=105.0, mode="exact"
            ).value
            self.assertAlmostEqual(a_none, a_0, places=12)
            self.assertGreater(a_0, a_2)
            self.assertGreater(a_2, a_5)
            self.assertGreater(a_5, 0.0)
            self.assertEqual(a_105, 0.0)

    def test_v8_debye_and_118ghz_cutoff(self):
        # P.676-8 Eq. (9) uses dry pressure p only (vs p+e in P.676-9):
        # identical when rho=0, slightly smaller at 1-10 GHz when rho>0
        models.itu676.change_version(9)
        g0_v9_dry = models.itu676.gamma0_exact(10.0, 1013.0, 0.0, 288.15).value
        g0_v9_wet = models.itu676.gamma0_exact(10.0, 1003.0, 7.5, 288.15).value
        g0_v9_150 = models.itu676.gamma0_exact(150.0, 1003.0, 7.5, 288.15).value
        gw_v9_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value

        models.itu676.change_version(8)
        g0_v8_dry = models.itu676.gamma0_exact(10.0, 1013.0, 0.0, 288.15).value
        g0_v8_wet = models.itu676.gamma0_exact(10.0, 1003.0, 7.5, 288.15).value
        g0_v8_150 = models.itu676.gamma0_exact(150.0, 1003.0, 7.5, 288.15).value
        gw_v8_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value

        self.assertAlmostEqual(g0_v8_dry, g0_v9_dry, places=12)
        self.assertLess(g0_v8_wet, g0_v9_wet)
        self.assertAlmostEqual((g0_v8_wet - g0_v9_wet) / g0_v9_wet, -0.00856, places=4)
        # Water vapour exact is identical to v9
        self.assertAlmostEqual(gw_v8_22, gw_v9_22, places=12)
        # Above 118.75 GHz, omitting 60 GHz complex avoids negative Rosenkranz wings
        self.assertGreater(g0_v8_150, g0_v9_150 * 1.5)
        # Eq. (25c) uses 2.12*rp at 118.75 GHz
        h0_v8, hw_v8 = models.itu676.slant_inclined_path_equivalent_height(118.75, 1013.0).value
        self.assertGreater(h0_v8, 25.0)
        self.assertGreater(hw_v8, 1.6)

    def test_v7_all_oxygen_lines(self):
        # P.676-7 uses dry pressure p in Debye width (same as v8 for f <= 118.75 GHz),
        # but sums all 44 oxygen lines at all frequencies (no >118.75 GHz cutoff)
        models.itu676.change_version(8)
        g0_v8_60 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        g0_v8_150 = models.itu676.gamma0_exact(150.0, 1003.0, 7.5, 288.15).value

        models.itu676.change_version(7)
        g0_v7_60 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        g0_v7_150 = models.itu676.gamma0_exact(150.0, 1003.0, 7.5, 288.15).value

        self.assertAlmostEqual(g0_v7_60, g0_v8_60, places=12)
        self.assertLess(g0_v7_150, g0_v8_150)
        self.assertAlmostEqual(g0_v7_150, 0.009504440, places=5)

    def test_v6_water_vapour_841ghz_line(self):
        # P.676-6 differs from P.676-7 only in Table 2 row 26 (841.053937 vs 841.053973 GHz)
        models.itu676.change_version(7)
        g0_v7 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        gw_v7_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        gw_v7_841 = models.itu676.gammaw_exact(841.053937, 1.0, 0.01, 220.0).value

        models.itu676.change_version(6)
        g0_v6 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        gw_v6_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        gw_v6_841 = models.itu676.gammaw_exact(841.053937, 1.0, 0.01, 220.0).value

        self.assertAlmostEqual(g0_v6, g0_v7, places=12)
        self.assertAlmostEqual(gw_v6_22, gw_v7_22, places=12)
        # At low pressure right on the P.676-6 line centre, v6 peaks slightly higher than v7
        self.assertGreater(gw_v6_841, gw_v7_841)

    def test_v5_exact_and_approx(self):
        models.itu676.change_version(5)
        # Annex 1 exact vs Annex 2 approx agree within ~15% in window regions
        for f in (10.0, 30.0, 90.0, 150.0, 220.0):
            g0_ex = models.itu676.gamma0_exact(f, 1003.0, 7.5, 288.15).value
            g0_ap = models.itu676.gamma0_approx(f, 1013.0, 7.5, 288.15).value
            gw_ex = models.itu676.gammaw_exact(f, 1003.0, 7.5, 288.15).value
            gw_ap = models.itu676.gammaw_approx(f, 1013.0, 7.5, 288.15).value
            self.assertAlmostEqual(g0_ap, g0_ex, delta=max(0.15 * g0_ex, 0.005))
            self.assertAlmostEqual(gw_ap, gw_ex, delta=max(0.15 * gw_ex, 0.005))

        # 54-66 GHz oxygen band (both N=0 and N=-15 branches) is positive and peaks near 60 GHz
        g0_56 = models.itu676.gamma0_approx(56.0, 1013.0, 7.5, 288.0).value
        g0_60 = models.itu676.gamma0_approx(60.0, 1013.0, 7.5, 288.0).value
        g0_64 = models.itu676.gamma0_approx(64.0, 1013.0, 7.5, 288.0).value
        self.assertGreater(g0_60, g0_56)
        self.assertGreater(g0_60, g0_64)
        self.assertAlmostEqual(g0_60, 15.42, places=10)

        # Equivalent heights Eqs. (25)-(26): 10 km in 56.7-63.3 GHz, independent of pressure
        h0_60, hw_60 = models.itu676.slant_inclined_path_equivalent_height(60.0, 1013.0).value
        self.assertEqual(h0_60, 10.0)
        self.assertAlmostEqual(
            hw_60,
            1.65
            * (1 + 1.61 / ((60 - 22.23) ** 2 + 2.91) + 3.33 / ((60 - 183.3) ** 2 + 4.58) + 1.90 / ((60 - 325.1) ** 2 + 3.34)),
            places=10,
        )

        # Inclined path enforces 2 km altitude limit in P.676-5
        with self.assertRaises(ValueError):
            models.itu676.gaseous_attenuation_inclined_path(22.235, 30.0, 7.5, 1013.0, 288.15, 0.5, 3.0)

        # Annex 2 §2.3 Eq. (37): Aw = V_t * gamma_w(rho) / rho
        gw_22 = models.itu676.gammaw_approx(22.235, 1013.0, 7.5, 288.15).value
        aw_22 = models.itu676.zenit_water_vapour_attenuation(
            40.0, -3.0, 50.0, 22.235, V_t=20.0, h=0.0, P=1013.0, rho=7.5, T=288.15
        ).value
        self.assertAlmostEqual(aw_22, 20.0 * gw_22 / 7.5, places=10)
        self.assertEqual(models.itu676.zenit_water_vapour_attenuation(40.0, -3.0, 50.0, 22.235, V_t=0.0, h=0.0).value, 0.0)

    def test_v4_low_elevation_and_eq22o(self):
        # Eq. (22o) literal print rt**(-0.8491) matches v5 at T=288 K (rt=1) and differs at T=258 K
        models.itu676.change_version(5)
        g0_v5_288 = models.itu676.gamma0_approx(45.0, 1013.0, 7.5, 288.0).value
        g0_v5_258 = models.itu676.gamma0_approx(45.0, 1013.0, 7.5, 258.0).value
        with warnings.catch_warnings(record=True) as w_v5:
            warnings.simplefilter("always")
            a_v5_el3 = models.itu676.gaseous_attenuation_slant_path(22.235, 3.0, 7.5, 1013.0, 288.0, mode="approx").value
        self.assertGreater(len(w_v5), 0)

        models.itu676.change_version(4)
        g0_v4_288 = models.itu676.gamma0_approx(45.0, 1013.0, 7.5, 288.0).value
        g0_v4_258 = models.itu676.gamma0_approx(45.0, 1013.0, 7.5, 258.0).value
        self.assertAlmostEqual(g0_v4_288, g0_v5_288, places=12)
        self.assertGreater(g0_v4_258, g0_v5_258 * 1.10)

        # Eq. (32) low-elevation slant path (0 <= el < 10 deg) is finite, positive, and smaller than flat cosecant
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            a_v4_el3 = models.itu676.gaseous_attenuation_slant_path(22.235, 3.0, 7.5, 1013.0, 288.0, mode="approx").value
            a_v4_el0 = models.itu676.gaseous_attenuation_slant_path(22.235, 0.0, 7.5, 1013.0, 288.0, mode="approx").value
        self.assertEqual(len(w), 0)
        self.assertGreater(a_v4_el3, 0.0)
        self.assertLess(a_v4_el3, a_v5_el3)
        self.assertTrue(np.isfinite(a_v4_el0))
        self.assertGreater(a_v4_el0, a_v4_el3)

        # Negative elevation emits RuntimeWarning
        with warnings.catch_warnings(record=True) as w_neg:
            warnings.simplefilter("always")
            models.itu676.gaseous_attenuation_slant_path(22.235, -1.0, 7.5, 1013.0, 288.0, mode="approx")
        self.assertGreater(len(w_neg), 0)

    def test_v3_approx_and_50_70ghz_gap(self):
        models.itu676.change_version(3)
        # Annex 2 approx agrees with Annex 1 exact in window regions
        for f in (10.0, 30.0, 90.0, 150.0, 220.0):
            g0_ex = models.itu676.gamma0_exact(f, 1003.0, 7.5, 288.15).value
            g0_ap = models.itu676.gamma0_approx(f, 1013.0, 7.5, 288.15).value
            gw_ex = models.itu676.gammaw_exact(f, 1003.0, 7.5, 288.15).value
            gw_ap = models.itu676.gammaw_approx(f, 1013.0, 7.5, 288.15).value
            self.assertAlmostEqual(g0_ap, g0_ex, delta=max(0.20 * g0_ex, 0.01))
            self.assertAlmostEqual(gw_ap, gw_ex, delta=max(0.20 * gw_ex, 0.01))

        # Eq. (22c) quadratic bridge across 57-63 GHz
        g0_60 = models.itu676.gamma0_approx(60.0, 1013.0, 7.5, 288.0).value
        self.assertAlmostEqual(g0_60, 1.66 * 9.0, places=10)

        # Equivalent heights Eqs. (25)-(27): 6 km for f<50, Eq. 26 for f>70, NaN+warning in [50, 70]
        h0_30, hw_30 = models.itu676.slant_inclined_path_equivalent_height(30.0, 1013.0).value
        self.assertEqual(h0_30, 6.0)
        self.assertGreater(hw_30, 1.6)
        h0_118, _ = models.itu676.slant_inclined_path_equivalent_height(118.7, 1013.0).value
        self.assertAlmostEqual(h0_118, 46.0, places=10)

        with warnings.catch_warnings(record=True) as w_gap:
            warnings.simplefilter("always")
            h0_60, hw_60 = models.itu676.slant_inclined_path_equivalent_height(60.0, 1013.0).value
        self.assertGreater(len(w_gap), 0)
        self.assertTrue(np.isnan(h0_60))
        self.assertTrue(np.isfinite(hw_60))

    def test_v2_gibbins_inclined_and_1km_exact(self):
        models.itu676.change_version(2)
        # Gibbins (1986) approx agrees with Annex 1 exact in window regions
        for f in (10.0, 30.0, 90.0, 150.0, 220.0):
            g0_ex = models.itu676.gamma0_exact(f, 1003.0, 7.5, 288.15).value
            g0_ap = models.itu676.gamma0_approx(f, 1013.0, 7.5, 288.15).value
            gw_ex = models.itu676.gammaw_exact(f, 1003.0, 7.5, 288.15).value
            gw_ap = models.itu676.gammaw_approx(f, 1013.0, 7.5, 288.15).value
            self.assertAlmostEqual(g0_ap, g0_ex, delta=max(0.25 * g0_ex, 0.01))
            self.assertAlmostEqual(gw_ap, gw_ex, delta=max(0.25 * gw_ex, 0.01))

        # Temperature corrections: -1%/degC (dry air), -0.6%/degC (water vapour) from 15 degC
        g0_15 = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 288.15).value
        g0_25 = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 298.15).value
        self.assertAlmostEqual(g0_25 / g0_15, 0.90, places=10)
        gw_15 = models.itu676.gammaw_approx(30.0, 1013.0, 7.5, 288.15).value
        gw_25 = models.itu676.gammaw_approx(30.0, 1013.0, 7.5, 298.15).value
        self.assertAlmostEqual(gw_25 / gw_15, 0.94, places=10)

        # 57-63 GHz gap returns NaN + RuntimeWarning for both gamma0_approx and h0
        with warnings.catch_warnings(record=True) as w_gap:
            warnings.simplefilter("always")
            g0_60 = models.itu676.gamma0_approx(60.0, 1013.0, 7.5, 288.15).value
            h0_60, _ = models.itu676.slant_inclined_path_equivalent_height(60.0, 1013.0).value
        self.assertGreaterEqual(len(w_gap), 2)
        self.assertTrue(np.isnan(g0_60))
        self.assertTrue(np.isnan(h0_60))

        # 1 km exact slant path: both >=10 deg (Eq. 23) and <10 deg (Eqs. 24-25) are finite & monotonic in h
        a_30 = models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1003.0, 288.15, h=0.0, mode="exact").value
        a_30_h2 = models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1003.0, 288.15, h=2.0, mode="exact").value
        a_3 = models.itu676.gaseous_attenuation_slant_path(22.235, 3.0, 7.5, 1003.0, 288.15, h=0.0, mode="exact").value
        self.assertGreater(a_30, a_30_h2)
        self.assertGreater(a_3, a_30)

        # Inclined path low elevation (Eqs. 12-13b) is positive & symmetric in h1/h2
        a_inc_up = models.itu676.gaseous_attenuation_inclined_path(
            22.235, 3.0, 7.5, 1013.0, 288.15, 0.5, 2.0, mode="approx"
        ).value
        a_inc_dn = models.itu676.gaseous_attenuation_inclined_path(
            22.235, 3.0, 7.5, 1013.0, 288.15, 2.0, 0.5, mode="approx"
        ).value
        self.assertGreater(a_inc_up, 0.0)
        self.assertAlmostEqual(a_inc_up, a_inc_dn, places=12)

        # zenit_water_vapour_attenuation and V_t slant approx raise NotImplementedError on v2
        with self.assertRaises(NotImplementedError):
            models.itu676.zenit_water_vapour_attenuation(40.0, -3.0, 50.0, 22.235, V_t=20.0, h=0.0)
        with self.assertRaises(NotImplementedError):
            models.itu676.gaseous_attenuation_slant_path(22.235, 30.0, 7.5, 1013.0, 288.15, V_t=20.0, mode="approx")

    def test_v1_liebe1985_reduced_line_base(self):
        # P.676-1 uses Liebe (1985) 34 O2 + 3 H2O reduced line base, closely matching P.676-2 up to 350 GHz
        models.itu676.change_version(2)
        g0_v2_60 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        gw_v2_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        g0_v2_ap = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 288.15).value

        models.itu676.change_version(1)
        g0_v1_60 = models.itu676.gamma0_exact(60.0, 1003.0, 7.5, 288.15).value
        gw_v1_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        g0_v1_ap = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 288.15).value

        # Main-body Gibbins approx is identical to v2
        self.assertAlmostEqual(g0_v1_ap, g0_v2_ap, places=12)
        # Annex 1 reduced line base matches v2 within ~5% at 60 GHz and 22.235 GHz (confirming 22.235 GHz fix)
        self.assertAlmostEqual(g0_v1_60, g0_v2_60, delta=0.05 * g0_v2_60)
        self.assertAlmostEqual(gw_v1_22, gw_v2_22, delta=0.02 * gw_v2_22)
        # Eq. (4a) fixed: h0 = 6.0 km for f < 57 GHz
        h0_30, _ = models.itu676.slant_inclined_path_equivalent_height(30.0, 1013.0).value
        self.assertEqual(h0_30, 6.0)
        # Frequencies > 350 GHz emit RuntimeWarning in reduced Annex 1 model
        with warnings.catch_warnings(record=True) as w_hi:
            warnings.simplefilter("always")
            models.itu676.gamma0_exact(400.0, 1003.0, 7.5, 288.15)
        self.assertGreater(len(w_hi), 0)

    def test_v0_ccir_report_719_3(self):
        # CCIR Rec. 676 (1990-05) / Report 719-3 matches P.676-1 except Table 1 row 1 a4=5.60e-4 vs 6.60e-4
        models.itu676.change_version(1)
        g0_v1_51 = models.itu676.gamma0_exact(51.0, 1003.0, 7.5, 288.15).value
        gw_v1_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        g0_v1_ap = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 288.15).value

        models.itu676.change_version(0)
        self.assertEqual(models.itu676.get_version(), 0)
        g0_v0_51 = models.itu676.gamma0_exact(51.0, 1003.0, 7.5, 288.15).value
        gw_v0_22 = models.itu676.gammaw_exact(22.235, 1003.0, 7.5, 288.15).value
        g0_v0_ap = models.itu676.gamma0_approx(30.0, 1013.0, 7.5, 288.15).value

        self.assertAlmostEqual(gw_v0_22, gw_v1_22, places=12)
        self.assertAlmostEqual(g0_v0_ap, g0_v1_ap, places=12)
        # Smaller a4 (5.60e-4 vs 6.60e-4) changes interference term near the 51.5034 GHz line
        self.assertNotAlmostEqual(g0_v0_51, g0_v1_51, places=5)
        self.assertGreater(g0_v0_51, g0_v1_51)


class TestFunctionsRecommendation678(HermeticTestCase):
    MODEL_VERSIONS = {"itu678": 3}

    def test_poles_and_oob_latitude_678(self):
        # Poles and |lat| in (89.75, 90] must be finite, positive, and
        # azimuthally continuous at +-90 deg
        for lat_p in (90.0, -90.0, 89.9, -89.9):
            v = models.itu678.inter_annual_variability(0.01, lat_p, 0.0)
            r = models.itu678.risk_of_exceedance(0.01, 0.01, lat_p, 0.0)
            self.assertTrue(np.isfinite(v.value) and v.value > 0)
            self.assertAlmostEqual(r.value, 50.0, places=8)

        # Azimuthal constancy at North and South Poles
        v_np = models.itu678.inter_annual_variability(0.01, 90.0, np.array([0.0, 90.0, 180.0, 270.0])).value
        v_sp = models.itu678.inter_annual_variability(0.01, -90.0, np.array([-120.0, 0.0, 45.0, 180.0])).value
        self.assertAlmostEqual(np.ptp(v_np), 0.0, places=12)
        self.assertAlmostEqual(np.ptp(v_sp), 0.0, places=12)

        # Out-of-bounds |lat| > 90 returns NaN
        for lat_oob in (90.5, -90.5):
            self.assertTrue(np.isnan(models.itu678.inter_annual_variability(0.01, lat_oob, 0.0).value))

    def test_probability_bounds_and_cache_integrity_678(self):
        inst = models.itu678._ITU678_3_()
        # Direct variance_of_estimation matches reference and caches valid p
        ve = inst.variance_of_estimation(0.01)
        self.assertAlmostEqual(ve, 3.318670e-6, delta=1e-9)
        self.assertIn(0.01, inst._variance_of_estimation_cache)

        # Direct climatic_ratio wraps negative longitude cleanly
        rc_ny = inst.climatic_ratio(40.7, -74.0)
        rc_ny_360 = inst.climatic_ratio(40.7, 286.0)
        self.assertTrue(np.isfinite(rc_ny))
        self.assertAlmostEqual(float(rc_ny), float(rc_ny_360), places=12)

        # Out-of-domain p raises ValueError without polluting cache
        for bad_p in (0.0, -0.01, 1.0, 2.0, 1369.0, np.inf):
            with self.assertRaises(ValueError):
                inst.variance_of_estimation(bad_p)
            with self.assertRaises(ValueError):
                models.itu678.inter_annual_variability(bad_p, 51.5, -0.14)
            with self.assertRaises(ValueError):
                models.itu678.risk_of_exceedance(bad_p, 0.01, 51.5, -0.14)
            self.assertNotIn(bad_p, inst._variance_of_estimation_cache)

        # NaN p returns NaN without crashing or polluting cache
        self.assertTrue(np.isnan(inst.variance_of_estimation(np.nan)))
        self.assertTrue(np.isnan(models.itu678.inter_annual_variability(np.nan, 51.5, -0.14).value))
        self.assertTrue(all(np.isfinite(k) for k in inst._variance_of_estimation_cache))

        # Valid p in (0, 1) outside [1e-4, 0.02] warns and stays positive
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            v_hi = models.itu678.inter_annual_variability(0.05, 51.5, -0.14)
            self.assertGreaterEqual(len(w), 1)
        self.assertTrue(np.isfinite(v_hi.value) and v_hi.value > 0)

    def test_arrays_quantities_and_broadcasting_678(self):
        # Array and list p / pr support
        p_list = [0.001, 0.01]
        v_arr = models.itu678.inter_annual_variability(p_list, 51.5, -0.14)
        self.assertEqual(v_arr.shape, (2,))
        for i, p_i in enumerate(p_list):
            self.assertAlmostEqual(
                v_arr.value[i],
                models.itu678.inter_annual_variability(p_i, 51.5, -0.14).value,
                places=12,
            )

        r_list = models.itu678.risk_of_exceedance(0.01, [0.005, 0.01, 0.02], 51.5, -0.14)
        self.assertEqual(r_list.shape, (3,))
        self.assertGreater(r_list.value[0], 50.0)
        self.assertAlmostEqual(r_list.value[1], 50.0, places=8)
        self.assertLess(r_list.value[2], 50.0)

        # Astropy Quantity inputs for lat, lon (deg & rad), and p (pct)
        v_ref = models.itu678.inter_annual_variability(0.01, 51.5, -0.14)
        v_q_deg = models.itu678.inter_annual_variability(1.0 * itur.u.pct, 51.5 * itur.u.deg, -0.14 * itur.u.deg)
        v_q_rad = models.itu678.inter_annual_variability(0.01, np.deg2rad(51.5) * itur.u.rad, np.deg2rad(-0.14) * itur.u.rad)
        self.assertAlmostEqual(v_q_deg.value, v_ref.value, places=12)
        self.assertAlmostEqual(v_q_rad.value, v_ref.value, places=12)

        # Mixed scalar + array (lat, lon) broadcasting
        lons = np.array([-0.14, 10.0, 20.0])
        v_b = models.itu678.inter_annual_variability(0.01, 51.5, lons)
        r_b = models.itu678.risk_of_exceedance(0.01, 0.01, 51.5, lons)
        self.assertEqual(v_b.shape, (3,))
        self.assertEqual(r_b.shape, (3,))
        for i, lon_i in enumerate(lons):
            self.assertAlmostEqual(
                v_b.value[i],
                models.itu678.inter_annual_variability(0.01, 51.5, lon_i).value,
                places=12,
            )
            self.assertAlmostEqual(r_b.value[i], 50.0, places=8)

    def test_array_lat_and_p_wrappers_678(self):
        lats = [40.4, 51.5]
        v_lat = models.itu678.inter_annual_variability(0.01, lats, -0.14)
        r_lat = models.itu678.risk_of_exceedance(0.01, 0.01, lats, -0.14)
        self.assertEqual(v_lat.shape, (2,))
        self.assertEqual(r_lat.shape, (2,))
        np.testing.assert_allclose(r_lat.value, [50.0, 50.0], atol=1e-8)

        r_p = models.itu678.risk_of_exceedance([0.005, 0.01], 0.01, 51.5, -0.14)
        self.assertEqual(r_p.shape, (2,))
        self.assertLess(r_p.value[0], 50.0)
        self.assertAlmostEqual(r_p.value[1], 50.0, places=8)

    def test_version_2_metadata_and_land_vs_ocean_678(self):
        # Verify version switching and metadata for P.678-2
        models.itu678.change_version(2)
        self.assertEqual(models.itu678.get_version(), 2)
        inst2 = models.itu678._ITU678_2_()
        inst3 = models.itu678._ITU678_3_()
        self.assertEqual(inst2.__version__, 2)
        self.assertEqual(inst2.year, 2013)
        self.assertEqual(inst2.month, 9)
        self.assertEqual(inst2.link, "https://www.itu.int/rec/R-REC-P.678-2-201309-S/en")

        # Estimation variance is identical between P.678-2 and P.678-3
        for p in (0.0001, 0.001, 0.01, 0.02):
            self.assertEqual(inst2.variance_of_estimation(p), inst3.variance_of_estimation(p))

        # On land cells, P.678-2 (unrounded GPCC) and P.678-3 (4-decimal rounded GPCC)
        # agree within 5e-5 while differing slightly (proving distinct maps are loaded)
        land_points = [
            (51.5, -0.14),  # London
            (40.7, -74.0),  # New York
            (0.0, 36.8),  # Nairobi
            (-33.9, 151.2),  # Sydney
            (35.7, 139.7),  # Tokyo
            (40.4, -3.7),  # Madrid
            (13.0, 25.0),  # Sahel
        ]
        max_rc_diff = 0.0
        for lat, lon in land_points:
            rc2 = float(inst2.climatic_ratio(lat, lon))
            rc3 = float(inst3.climatic_ratio(lat, lon))
            self.assertTrue(np.isfinite(rc2) and rc2 > 0)
            diff = abs(rc2 - rc3)
            self.assertLessEqual(diff, 5.1e-5)
            max_rc_diff = max(max_rc_diff, diff)
        self.assertGreater(max_rc_diff, 0.0)

        # Over oceans, Antarctica, and polar caps, P.678-2 is NaN (land-only GPCC map)
        # whereas P.678-3 is finite (adds GPCP ocean coverage)
        ocean_and_polar = [
            (30.0, -40.0),  # Mid-Atlantic
            (-30.0, -140.0),  # South Pacific
            (-80.0, 0.0),  # Antarctica
            (90.0, 0.0),  # North Pole
            (-90.0, 0.0),  # South Pole
        ]
        for lat, lon in ocean_and_polar:
            self.assertTrue(np.isnan(models.itu678.inter_annual_variability(0.01, lat, lon).value))
            self.assertTrue(np.isnan(models.itu678.risk_of_exceedance(0.01, 0.01, lat, lon).value))
            self.assertTrue(np.isfinite(inst3.climatic_ratio(lat, lon)))

        # Warning text cites P.678-2 when p is outside [1e-4, 0.02]
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            v_hi = models.itu678.inter_annual_variability(0.05, 51.5, -0.14)
            self.assertGreaterEqual(len(w), 1)
            self.assertIn("P.678-2", str(w[0].message))
        self.assertTrue(np.isfinite(v_hi.value) and v_hi.value > 0)

        # Arrays, Quantities, and broadcasting work under P.678-2
        v_ref = models.itu678.inter_annual_variability(0.01, 51.5, -0.14)
        v_q = models.itu678.inter_annual_variability(1.0 * itur.u.pct, 51.5 * itur.u.deg, -0.14 * itur.u.deg)
        self.assertAlmostEqual(v_q.value, v_ref.value, places=12)
        v_arr = models.itu678.inter_annual_variability([0.001, 0.01], 51.5, -0.14)
        self.assertEqual(v_arr.shape, (2,))
        r_arr = models.itu678.risk_of_exceedance(0.01, [0.005, 0.01, 0.02], 51.5, -0.14)
        self.assertAlmostEqual(r_arr.value[1], 50.0, places=8)
        self.assertGreater(r_arr.value[0], 50.0)
        self.assertLess(r_arr.value[2], 50.0)


class TestFunctionsRecommendation833(HermeticTestCase):
    MODEL_VERSIONS = {"itu833": 10}

    def setUp(self):
        super().setUp()
        self.versions = [2, 3, 4, 5, 6, 7, 8, 9, 10]

    def test_all_functions_833(self, version=None):
        v = models.itu833.get_version() if version is None else version
        models.itu833.maximum_woodland_attenuation(1.0 * itur.u.GHz)
        models.itu833.woodland_attenuation(20.0 * itur.u.m, 0.17, 26.5)
        if v >= 7:
            models.itu833.slant_woodland_attenuation_site_specific(2.0, 15.0, 30.0)
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_specific(2.0, 15.0, 30.0)
        if v >= 10:
            models.itu833.slant_woodland_attenuation_site_specific(2.0, 15.0, 30.0, tree_type="japan_cedar", month=7)
            models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0)
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_specific(2.0, 15.0, 30.0, tree_type="japan_cedar", month=7)
            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0)
        models.itu833.single_tree_attenuation_below_1ghz(10.0, 0.12, A_max=15.0)
        if v == 2:
            w = models.itu833.illumination_width(100.0, 10.0, 20.0, 10.0, 5.0, 15.0)
            models.itu833.single_tree_attenuation_empirical(20.0, 20.0, in_leaf=True, W=w)
            with self.assertRaises(NotImplementedError):
                models.itu833.minimum_illumination_area(100.0, 10.0, 15.0, 10.0, 15.0, 10.0, 8.0, 6.0)
        elif v in (3, 4):
            a_min = models.itu833.minimum_illumination_area(100.0, 10.0, 15.0, 10.0, 15.0, 10.0, 8.0, 6.0)
            models.itu833.single_tree_attenuation_empirical(10.0, 20.0, in_leaf=True, A_min=a_min)
            with self.assertRaises(NotImplementedError):
                models.itu833.illumination_width(100.0, 10.0, 20.0, 10.0, 5.0, 15.0)
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.illumination_width(100.0, 10.0, 20.0, 10.0, 5.0, 15.0)
            with self.assertRaises(NotImplementedError):
                models.itu833.minimum_illumination_area(100.0, 10.0, 15.0, 10.0, 15.0, 10.0, 8.0, 6.0)
            with self.assertRaises(NotImplementedError):
                models.itu833.single_tree_attenuation_empirical(10.0, 20.0, in_leaf=True, A_min=1.0)
        if v >= 5:
            p = models.itu833.ret_vegetation_parameters("london_plane", 11.0, in_leaf=True)
            l_scat = models.itu833.ret_scattered_attenuation(10.0, p["alpha"], p["beta"], p["albedo"], p["sigma_tau"], 10.0)
            models.itu833.combine_single_tree_losses(30.0, 30.0, 35.0, 40.0, l_scat)
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.ret_vegetation_parameters("london_plane", 11.0, in_leaf=True)
            with self.assertRaises(NotImplementedError):
                models.itu833.ret_scattered_attenuation(10.0, 0.7, 100.0, 0.95, 0.75, 10.0)
            with self.assertRaises(NotImplementedError):
                models.itu833.combine_single_tree_losses(30.0, 30.0, 35.0, 40.0, 20.0)
        if v >= 10:
            models.itu833.seasonal_60ghz_attenuation_cdf(25.0, "birch", season="summer")
            models.itu833.seasonal_60ghz_angle_of_arrival_cdf(0.0, "birch", season="summer")
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.seasonal_60ghz_attenuation_cdf(25.0, "birch", season="summer")
            with self.assertRaises(NotImplementedError):
                models.itu833.seasonal_60ghz_angle_of_arrival_cdf(0.0, "birch", season="summer")
        if v >= 5:
            models.itu833.wind_fade_std(10.0)
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.wind_fade_std(10.0)
        if v >= 6:
            models.itu833.vegetation_delay_spread("ginkgo")
        else:
            with self.assertRaises(NotImplementedError):
                models.itu833.vegetation_delay_spread("ginkgo")

    def test_833(self):
        for version in self.versions:
            models.itu833.change_version(version)
            self.test_all_functions_833(version)
            self.assertEqual(models.itu833.get_version(), version)

    def test_version_2_dual_slope_and_gating(self):
        models.itu833.change_version(2)
        # Eq. (2): only Rio de Janeiro preset available
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0).value,
            0.18 * (1000.0**0.752),
            places=10,
        )
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="mulhouse")
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")

        # Eq. (5): illumination width W (rx-limited, physical-width-limited, joint-beam-limited, and unit conversions)
        w_rx = models.itu833.illumination_width(500.0, 10.0, 20.0, 15.0, 5.0, 50.0)
        self.assertEqual(w_rx.unit, itur.u.m)
        self.assertAlmostEqual(w_rx.value, (20.0 + 10.0) * np.tan(np.deg2rad(5.0)), places=10)
        w_omega = models.itu833.illumination_width(500.0, 100.0, 50.0, 30.0, 30.0, 4.5)
        self.assertAlmostEqual(w_omega.value, 4.5, places=10)
        w_joint = models.itu833.illumination_width(10.0, 10.0, 0.0, 10.0, 10.0, 50.0)
        self.assertAlmostEqual(w_joint.value, 20.0 * np.tan(np.deg2rad(10.0)) / 2.0, places=10)
        w_units = models.itu833.illumination_width(
            0.5 * itur.u.km,
            10.0 * itur.u.m,
            20.0 * itur.u.m,
            np.deg2rad(15.0) * itur.u.rad,
            np.deg2rad(5.0) * itur.u.rad,
            50.0 * itur.u.m,
        )
        self.assertAlmostEqual(w_units.value, w_rx.value, places=10)

        # Eq. (4) & Table 1: exact analytical check + P.833-2 Fig. 4 curves at d=0 and d=100 m
        def _expected_v2(f_ghz, d_m, w_m, in_leaf):
            a, b, c, k, r0, rinf = (0.7, 0.81, 0.37, 68.8, 16.7, 8.77) if in_leaf else (0.64, 0.43, 0.97, 114.7, 6.59, 3.89)
            return (rinf / (f_ghz**a * w_m**b)) * d_m + (k / w_m**c) * (1.0 - np.exp(-((r0 - rinf) * w_m**c / k) * d_m))

        self.assertAlmostEqual(
            models.itu833.single_tree_attenuation_empirical(20.0, 0.0, in_leaf=True, W=5.0).value,
            0.0,
            places=12,
        )
        # In leaf, W=10 m, d=100 m: 20/30/40 GHz -> ~46.0 / 41.9 / 39.6 dB (Fig. 4)
        for f_ghz, approx_db in ((20.0, 46.0), (30.0, 41.9), (40.0, 39.6)):
            att = models.itu833.single_tree_attenuation_empirical(f_ghz, 100.0, in_leaf=True, W=10.0)
            self.assertEqual(att.unit, itur.u.dB)
            self.assertAlmostEqual(att.value, _expected_v2(f_ghz, 100.0, 10.0, True), places=10)
            self.assertAlmostEqual(att.value, approx_db, places=1)
        # Out of leaf, W=10 m, d=100 m: 20/30/40 GHz -> ~33.5 / 28.7 / 25.9 dB (Fig. 4)
        for f_ghz, approx_db in ((20.0, 33.5), (30.0, 28.7), (40.0, 25.9)):
            att = models.itu833.single_tree_attenuation_empirical(f_ghz, 100.0, in_leaf=False, W=10.0)
            self.assertAlmostEqual(att.value, _expected_v2(f_ghz, 100.0, 10.0, False), places=10)
            self.assertAlmostEqual(att.value, approx_db, places=1)

        # Vectorized depth evaluation & monotonicity
        depths = np.array([0.0, 10.0, 50.0, 100.0]) * itur.u.m
        a_vec = models.itu833.single_tree_attenuation_empirical(30.0, depths, in_leaf=True, W=5.0 * itur.u.m)
        self.assertEqual(a_vec.shape, (4,))
        self.assertAlmostEqual(a_vec[0].value, 0.0, places=12)
        self.assertTrue(np.all(np.diff(a_vec.value) > 0.0))

        # Validation errors
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(20.0, 20.0, in_leaf=True)
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(20.0, 20.0, in_leaf=True, A_min=1.0)
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(20.0, 20.0, in_leaf=True, W=0.0)
        with self.assertRaises(ValueError):
            models.itu833.illumination_width(100.0, 10.0, 20.0, 90.0, 5.0, 15.0)
        with self.assertRaises(NotImplementedError):
            models.itu833.minimum_illumination_area(100.0, 10.0, 15.0, 10.0, 15.0, 10.0, 8.0, 6.0)

    def test_version_3_environment_and_parity(self):
        # Reference dual-slope result from P.833-4
        models.itu833.change_version(4)
        a_min_4 = models.itu833.minimum_illumination_area(500.0, 10.0, 20.0, 10.0, 20.0, 10.0, 15.0, 15.0).value
        a_scat_4 = models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=True, A_min=0.5).value

        # P.833-3: only Rio de Janeiro Eq. (2) preset; Mulhouse & St. Petersburg unavailable
        models.itu833.change_version(3)
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0).value,
            0.18 * (1000.0**0.752),
            places=10,
        )
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="mulhouse")
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0, A1=1.15, alpha=0.43).value,
            1.15 * (1000.0**0.43),
            places=10,
        )

        # Dual-slope above 5 GHz matches P.833-4 identically
        self.assertAlmostEqual(
            models.itu833.minimum_illumination_area(500.0, 10.0, 20.0, 10.0, 20.0, 10.0, 15.0, 15.0).value,
            a_min_4,
            places=12,
        )
        self.assertAlmostEqual(
            models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=True, A_min=0.5).value,
            a_scat_4,
            places=12,
        )

    def test_version_4_dual_slope_and_gating(self):
        models.itu833.change_version(4)
        # Eq. (2): Mulhouse (default) and Rio de Janeiro available; St. Petersburg unavailable
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0).value,
            1.15 * (1000.0**0.43),
            places=10,
        )
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0, environment="rio_de_janeiro").value,
            0.18 * (1000.0**0.752),
            places=10,
        )
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")

        # Eq. (8): minimum illumination area A_min (receiver-limited, canopy-limited, and unit conversion)
        a_min_rx = models.itu833.minimum_illumination_area(500.0, 10.0, 20.0, 10.0, 20.0, 10.0, 15.0, 15.0)
        expected_rx = (2.0 * 10.0 * np.tan(np.deg2rad(5.0))) ** 2
        self.assertEqual(a_min_rx.unit, itur.u.m**2)
        self.assertAlmostEqual(a_min_rx.value, expected_rx, places=10)
        a_min_canopy = models.itu833.minimum_illumination_area(500.0, 100.0, 30.0, 30.0, 30.0, 30.0, 3.0, 2.0)
        self.assertAlmostEqual(a_min_canopy.value, 6.0, places=10)
        a_min_rad = models.itu833.minimum_illumination_area(
            0.5 * itur.u.km,
            10.0 * itur.u.m,
            np.deg2rad(20.0) * itur.u.rad,
            np.deg2rad(10.0) * itur.u.rad,
            np.deg2rad(20.0) * itur.u.rad,
            np.deg2rad(10.0) * itur.u.rad,
            15.0 * itur.u.m,
            15.0 * itur.u.m,
        )
        self.assertAlmostEqual(a_min_rad.value, expected_rx, places=10)

        # Eqs. (4)-(7) & Table 1: exact verification against P.833-4 Fig. 4 curves at d=0 and d=100 m
        self.assertAlmostEqual(
            models.itu833.single_tree_attenuation_empirical(10.0, 0.0, in_leaf=True, A_min=0.5).value,
            0.0,
            places=12,
        )

        # In leaf, 40 GHz, d=100 m: A_min=0.5 m^2 (~43.1 dB), A_min=2.0 m^2 (~37.4 dB)
        def _expected_v4(f_ghz, d_m, a_min, in_leaf):
            a, b, c, k0, rf, a0 = (0.2, 1.27, 0.63, 6.57, 0.0002, 10.0) if in_leaf else (0.16, 2.59, 0.85, 12.6, 2.1, 10.0)
            r0, rinf = a * f_ghz, b / (f_ghz**c)
            k = k0 - 10.0 * np.log10(a0 * (1.0 - np.exp(-a_min / a0)) * (1.0 - np.exp(-rf * f_ghz)))
            return rinf * d_m + k * (1.0 - np.exp(-(r0 - rinf) * d_m / k))

        a_in_05 = models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=True, A_min=0.5)
        a_in_20 = models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=True, A_min=2.0)
        self.assertEqual(a_in_05.unit, itur.u.dB)
        self.assertAlmostEqual(a_in_05.value, _expected_v4(40.0, 100.0, 0.5, True), places=10)
        self.assertAlmostEqual(a_in_20.value, _expected_v4(40.0, 100.0, 2.0, True), places=10)
        self.assertAlmostEqual(a_in_05.value, 43.1, places=1)
        self.assertAlmostEqual(a_in_20.value, 37.4, places=1)
        self.assertGreater(a_in_05.value, a_in_20.value)

        # Out of leaf, 40 GHz, d=100 m: A_min=0.5 m^2 (~27.0 dB), A_min=2.0 m^2 (~21.3 dB)
        a_out_05 = models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=False, A_min=0.5)
        a_out_20 = models.itu833.single_tree_attenuation_empirical(40.0, 100.0, in_leaf=False, A_min=2.0)
        self.assertAlmostEqual(a_out_05.value, _expected_v4(40.0, 100.0, 0.5, False), places=10)
        self.assertAlmostEqual(a_out_20.value, _expected_v4(40.0, 100.0, 2.0, False), places=10)
        self.assertAlmostEqual(a_out_05.value, 27.0, places=1)
        self.assertAlmostEqual(a_out_20.value, 21.3, places=1)

        # Vectorized depth evaluation & monotonicity
        depths = np.array([0.0, 10.0, 50.0, 100.0]) * itur.u.m
        a_vec = models.itu833.single_tree_attenuation_empirical(10.0, depths, in_leaf=True, A_min=2.0 * itur.u.m**2)
        self.assertEqual(a_vec.shape, (4,))
        self.assertAlmostEqual(a_vec[0].value, 0.0, places=12)
        self.assertTrue(np.all(np.diff(a_vec.value) > 0.0))

        # Validation errors
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(10.0, 20.0, in_leaf=True)
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(10.0, 20.0, in_leaf=True, W=5.0)
        with self.assertRaises(ValueError):
            models.itu833.single_tree_attenuation_empirical(10.0, 20.0, in_leaf=True, A_min=0.0)
        with self.assertRaises(ValueError):
            models.itu833.minimum_illumination_area(100.0, 10.0, 180.0, 10.0, 15.0, 10.0, 8.0, 6.0)

    def test_version_5_ret_species_and_gating(self):
        models.itu833.change_version(5)
        # All 5 European species from P.833-5 Tables 1-4 are supported
        for sp in ("horse_chestnut", "silver_maple", "london_plane", "common_lime", "sycamore_maple"):
            params = models.itu833.ret_vegetation_parameters(sp, 11.0, in_leaf=True)
            self.assertEqual(params["species"], sp)
            l0 = models.itu833.ret_scattered_attenuation(
                0.0, params["alpha"], params["beta"], params["albedo"], params["sigma_tau"], 10.0
            )
            self.assertAlmostEqual(l0.value, 0.0, places=11)

        # The 7 Korean species added in P.833-6 must be rejected on P.833-5
        for sp in (
            "ginkgo",
            "japanese_cherry",
            "trident_maple",
            "korean_pine",
            "himalayan_cedar",
            "american_plane",
            "dawn_redwood",
        ):
            with self.assertRaises(ValueError):
                models.itu833.ret_vegetation_parameters(sp, 3.5, in_leaf=True)

        # Delay spread was added in P.833-6
        with self.assertRaises(NotImplementedError):
            models.itu833.vegetation_delay_spread("ginkgo")

        # Wind fade (Section 5) and Mulhouse/Rio presets are available
        self.assertAlmostEqual(models.itu833.wind_fade_std(12.0).value, 3.0, places=12)
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0).value,
            1.15 * (1000.0**0.43),
            places=10,
        )
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")

    def test_version_6_environments_and_gating(self):
        models.itu833.change_version(6)
        # Default environment resolves to Mulhouse on P.833-6; St. Petersburg is unavailable
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0).value,
            1.15 * (1000.0**0.43),
            places=10,
        )
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0, environment="rio_de_janeiro").value,
            0.18 * (1000.0**0.752),
            places=10,
        )
        self.assertAlmostEqual(
            models.itu833.maximum_woodland_attenuation(1.0, A1=1.37, alpha=0.42).value,
            1.37 * (1000.0**0.42),
            places=10,
        )
        with self.assertRaises(ValueError):
            models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")

        # Slant-path woodland models were added in P.833-7 / P.833-10
        with self.assertRaises(NotImplementedError):
            models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0)
        with self.assertRaises(NotImplementedError):
            models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0)

        # P.833-6 includes all 12 RET species (including Korean species) and delay spread
        gk = models.itu833.ret_vegetation_parameters("ginkgo", 3.5, in_leaf=True)
        self.assertAlmostEqual(gk["alpha"], 0.30)
        depth, ds = models.itu833.vegetation_delay_spread("ginkgo")
        self.assertAlmostEqual(depth.value, 5.4, places=6)
        self.assertAlmostEqual(ds.value, 7.27, places=6)
        self.assertAlmostEqual(models.itu833.wind_fade_std(12.0).value, 3.0, places=12)

    def test_version_9_parity_and_gating(self):
        # Reference values on P.833-10
        models.itu833.change_version(10)
        am_10 = models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg").value
        aev_10 = models.itu833.woodland_attenuation(25.0, 0.17, 26.5).value
        pine_10 = models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="austria_pine").value
        p_10 = models.itu833.ret_vegetation_parameters("ginkgo", 3.5, in_leaf=True)
        lscat_10 = models.itu833.ret_scattered_attenuation(
            10.0, p_10["alpha"], p_10["beta"], p_10["albedo"], p_10["sigma_tau"], 10.0
        ).value
        wind_10 = models.itu833.wind_fade_std(12.0).value
        ds_10 = models.itu833.vegetation_delay_spread("ginkgo")

        # P.833-7, P.833-8, and P.833-9 match P.833-10 on all shared models and gate P.833-10 additions
        for v in (9, 8, 7):
            models.itu833.change_version(v)
            self.assertAlmostEqual(
                models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg").value, am_10, places=12
            )
            self.assertAlmostEqual(models.itu833.woodland_attenuation(25.0, 0.17, 26.5).value, aev_10, places=12)
            self.assertAlmostEqual(
                models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="austria_pine").value,
                pine_10,
                places=12,
            )
            p_v = models.itu833.ret_vegetation_parameters("ginkgo", 3.5, in_leaf=True)
            self.assertEqual(p_v, p_10)
            lscat_v = models.itu833.ret_scattered_attenuation(
                10.0, p_v["alpha"], p_v["beta"], p_v["albedo"], p_v["sigma_tau"], 10.0
            ).value
            self.assertAlmostEqual(lscat_v, lscat_10, places=12)
            self.assertAlmostEqual(models.itu833.wind_fade_std(12.0).value, wind_10, places=12)
            self.assertEqual(models.itu833.vegetation_delay_spread("ginkgo"), ds_10)

            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="austria_pine", month=7)
            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="kenya_juniperus")
            with self.assertRaises(NotImplementedError):
                models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 50.0)
            with self.assertRaises(NotImplementedError):
                models.itu833.seasonal_60ghz_attenuation_cdf(25.0, "birch", season="summer")
            with self.assertRaises(NotImplementedError):
                models.itu833.seasonal_60ghz_angle_of_arrival_cdf(0.0, "birch", season="summer")

    def test_woodland_attenuation_section_2_1(self):
        # Eq. (1): asymptotics at d=0, small d, large d, and Quantity conversion
        self.assertAlmostEqual(models.itu833.woodland_attenuation(0.0, 0.17, 26.5).value, 0.0, places=12)
        d_vec = np.array([0.0, 10.0, 100.0, 10000.0]) * itur.u.m
        a_ev = models.itu833.woodland_attenuation(d_vec, 0.17, 26.5)
        self.assertEqual(a_ev.unit, itur.u.dB)
        self.assertAlmostEqual(a_ev[0].value, 0.0, places=12)
        self.assertAlmostEqual(a_ev[1].value, 26.5 * (1.0 - np.exp(-1.7 / 26.5)), places=10)
        self.assertAlmostEqual(a_ev[-1].value, 26.5, places=10)
        self.assertAlmostEqual(
            models.itu833.woodland_attenuation(0.05 * itur.u.km, 0.2, 20.0).value,
            models.itu833.woodland_attenuation(50.0, 0.2, 20.0).value,
            places=12,
        )

        # Eq. (2): Rio de Janeiro, Mulhouse, St. Petersburg presets
        am_rio = models.itu833.maximum_woodland_attenuation(1000.0 * itur.u.MHz, environment="rio_de_janeiro")
        self.assertAlmostEqual(am_rio.value, 0.18 * (1000.0**0.752), places=10)
        am_mul = models.itu833.maximum_woodland_attenuation(1.0, environment="mulhouse")
        self.assertAlmostEqual(am_mul.value, 1.15 * (1000.0**0.43), places=10)
        am_stp = models.itu833.maximum_woodland_attenuation(1.0, environment="st_petersburg")
        self.assertAlmostEqual(am_stp.value, 1.37 * (1000.0**0.42), places=10)
        self.assertEqual(len(models.itu833.WOODLAND_TABLE1_PARAMETERS), 5)

    def test_slant_woodland_section_2_2(self):
        # Eq. (4) Table 2: Austria pine
        loss_pine = models.itu833.slant_woodland_attenuation_site_specific(2.0, 10.0, 25.0, tree_type="austria_pine")
        expected_pine = 0.25 * (2000.0**0.39) * (10.0**0.25) * (25.0**0.05)
        self.assertEqual(loss_pine.unit, itur.u.dB)
        self.assertAlmostEqual(loss_pine.value, expected_pine, places=10)

        # Eq. (5) Table 3: seasonal hemisphere symmetry and summer > winter in northern hemisphere
        l_jul_n = models.itu833.slant_woodland_attenuation_site_specific(
            2.0, 20.0, 30.0, tree_type="japan_cedar", month=7, hemisphere="north"
        )
        l_jan_n = models.itu833.slant_woodland_attenuation_site_specific(
            2.0, 20.0, 30.0, tree_type="japan_cedar", month=1, hemisphere="north"
        )
        l_jan_s = models.itu833.slant_woodland_attenuation_site_specific(
            2.0, 20.0, 30.0, tree_type="japan_cedar", month=1, hemisphere="south"
        )
        # k_h(month=7, north) = |7 - 6.5| = 0.5 == k_h(month=1, south) = 6 - |1 - 6.5| = 0.5
        self.assertAlmostEqual(l_jul_n.value, l_jan_s.value, places=10)
        self.assertGreater(l_jul_n.value, l_jan_n.value)

        # Eq. (6) site-general statistical model: decreases with elevation, increases with p
        els = np.array([10.0, 30.0, 60.0])
        l_gen = models.itu833.slant_woodland_attenuation_site_general(2.0, els, 50.0)
        self.assertEqual(l_gen.shape, (3,))
        self.assertTrue(np.all(np.diff(l_gen.value) < 0.0))
        l_p10 = models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 10.0)
        l_p90 = models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 90.0)
        self.assertGreater(l_p90.value, l_p10.value)

    def test_single_tree_below_1ghz_section_3_1(self):
        # Eq. (7)
        a_uncapped = models.itu833.single_tree_attenuation_below_1ghz(10.0, 0.25)
        self.assertAlmostEqual(a_uncapped.value, 2.5, places=12)
        a_capped = models.itu833.single_tree_attenuation_below_1ghz(np.array([5.0, 50.0]), 0.25, A_max=6.0)
        np.testing.assert_allclose(a_capped.value, [1.25, 6.0], rtol=1e-12)

    def test_ret_scattered_attenuation_and_tables_section_3_2_1(self):
        # Verify Tables 4-8 exact parameter lookups
        lp_11 = models.itu833.ret_vegetation_parameters("london_plane", 11.0, in_leaf=True)
        self.assertAlmostEqual(lp_11["alpha"], 0.70)
        self.assertAlmostEqual(lp_11["beta"], 100.0)
        self.assertAlmostEqual(lp_11["albedo"], 0.95)
        self.assertAlmostEqual(lp_11["sigma_tau"], 0.750)
        self.assertAlmostEqual(lp_11["lai"], 1.930)
        self.assertAlmostEqual(lp_11["leaf_size_m"], 0.250)

        # Alias & nearest-frequency lookup
        jc = models.itu833.ret_vegetation_parameters("Cherry, Japanese", 5.4, in_leaf=True)
        self.assertEqual(jc["species"], "japanese_cherry")
        self.assertAlmostEqual(jc["frequency_GHz"], 5.5)
        self.assertAlmostEqual(jc["beta"], 229.18)

        # RET Eq. (12)-(15) exact boundary at d = 0 -> L_scat = 0 dB
        l0 = models.itu833.ret_scattered_attenuation(
            0.0, lp_11["alpha"], lp_11["beta"], lp_11["albedo"], lp_11["sigma_tau"], 10.0
        )
        self.assertAlmostEqual(l0.value, 0.0, places=11)

        # Pure absorption limit (W = 0): L_scat = 10 * sigma_tau * d / ln(10)
        depths = np.array([0.0, 5.0, 15.0, 40.0])
        l_abs = models.itu833.ret_scattered_attenuation(depths, 0.8, 50.0, 0.0, 0.35, 10.0)
        np.testing.assert_allclose(l_abs.value, 10.0 * 0.35 * depths / np.log(10.0), atol=1e-11)

        # Pure forward-scatter limit (alpha = 1 -> W_hat = 0)
        l_fwd = models.itu833.ret_scattered_attenuation(depths, 1.0, 30.0, 0.8, 0.4, 10.0)
        self.assertAlmostEqual(l_fwd[0].value, 0.0, places=11)
        self.assertTrue(np.all(np.diff(l_fwd.value) > 0.0))

        # Full RET curve: monotonically increasing, numerically stable at large depth, consistent N=11 vs N=21
        d_grid = np.array([0.0, 2.0, 5.0, 10.0, 20.0, 40.0, 150.0])
        l_n11 = models.itu833.ret_scattered_attenuation(
            d_grid, lp_11["alpha"], lp_11["beta"], lp_11["albedo"], lp_11["sigma_tau"], 10.0, N=11
        )
        l_n21 = models.itu833.ret_scattered_attenuation(
            d_grid, lp_11["alpha"], lp_11["beta"], lp_11["albedo"], lp_11["sigma_tau"], 10.0, N=21
        )
        self.assertTrue(np.all(np.isfinite(l_n11.value)))
        self.assertTrue(np.all(np.diff(l_n11.value) > 0.0))
        np.testing.assert_allclose(l_n11.value, l_n21.value, rtol=1e-2, atol=1e-12)

        # Eq. (16) power combination
        l_eq = models.itu833.combine_single_tree_losses(10.0, 10.0, 10.0, 10.0, 10.0)
        self.assertAlmostEqual(l_eq.value, 10.0 - 10.0 * np.log10(5.0), places=10)
        l_dom = models.itu833.combine_single_tree_losses(100.0, 100.0, 100.0, 100.0, 5.0)
        self.assertAlmostEqual(l_dom.value, 5.0, places=6)

    def test_seasonal_60ghz_wind_and_delay_spread_sections_3_2_3_5_6(self):
        # Table 11 & Eq. (55): Weibull CDF at x=0 and x=a (1 - 1/e), summer > winter attenuation
        self.assertAlmostEqual(models.itu833.seasonal_60ghz_attenuation_cdf(0.0, "birch", "summer"), 0.0, places=12)
        self.assertAlmostEqual(
            models.itu833.seasonal_60ghz_attenuation_cdf(27.53, "birch", "summer"), 1.0 - np.exp(-1.0), places=10
        )
        for tree in ("european_nettle", "birch", "english_oak"):
            f_sum = models.itu833.seasonal_60ghz_attenuation_cdf(25.0, tree, "summer")
            f_win = models.itu833.seasonal_60ghz_attenuation_cdf(25.0, tree, "winter")
            self.assertLess(f_sum, f_win)

        # Table 12 & Eq. (56): Normal AoA CDF at mu (0.5) and mu + sigma (~0.84134)
        self.assertAlmostEqual(
            models.itu833.seasonal_60ghz_angle_of_arrival_cdf(1.31, "english_oak", "summer"), 0.5, places=12
        )
        self.assertAlmostEqual(
            models.itu833.seasonal_60ghz_angle_of_arrival_cdf(1.31 + 4.37, "english_oak", "summer"),
            0.841344746,
            places=6,
        )

        # Eq. (57): wind fade standard deviation + unit conversion (36 km/h == 10 m/s)
        self.assertAlmostEqual(models.itu833.wind_fade_std(12.0).value, 3.0, places=12)
        self.assertAlmostEqual(models.itu833.wind_fade_std(36.0 * itur.u.km / itur.u.hr).value, 2.5, places=10)
        self.assertEqual(len(models.itu833.WIND_FADE_TABLE13), 3)

        # Table 14: delay spread lookup
        depth, ds = models.itu833.vegetation_delay_spread("ginkgo")
        self.assertAlmostEqual(depth.to(itur.u.m).value, 5.4, places=6)
        self.assertAlmostEqual(ds.to(itur.u.ns).value, 7.27, places=6)
        depth_ap, ds_ap = models.itu833.vegetation_delay_spread("Plane tree, American")
        self.assertAlmostEqual(depth_ap.value, 6.5, places=6)
        self.assertAlmostEqual(ds_ap.value, 2.56, places=6)

        # Validation error checks
        with self.assertRaises(ValueError):
            models.itu833.ret_scattered_attenuation(10.0, 0.7, 50.0, 0.9, 0.5, 10.0, N=12)
        with self.assertRaises(ValueError):
            models.itu833.slant_woodland_attenuation_site_general(2.0, 30.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu833.seasonal_60ghz_attenuation_cdf(20.0, "white_ash", "winter")
        with self.assertRaises(ValueError):
            models.itu833.wind_fade_std(-1.0)
        with self.assertRaises(ValueError):
            models.itu833.vegetation_delay_spread("unknown_tree")


class TestFunctionsRecommendation835(HermeticTestCase):
    MODEL_VERSIONS = {"itu835": 7}

    def setUp(self):
        super().setUp()
        self.versions = [1, 2, 3, 4, 5, 6, 7]

    @staticmethod
    def test_all_functions_835():

        T_0 = 15 * itur.u.deg_C
        h_0 = 2 * itur.u.km
        P_0 = 1013.25 * itur.u.hPa
        rho_0 = 7.5 * itur.u.g / itur.u.m**3
        h = 0.05 * itur.u.km
        lat = 51

        models.itu835.standard_water_vapour_pressure(h, h_0, rho_0)
        models.itu835.standard_water_vapour_density([h, h], h_0, rho_0)

        models.itu835.standard_pressure(h, T_0, P_0)
        models.itu835.standard_pressure([h, h], T_0, P_0)

        models.itu835.standard_temperature(h, T_0)
        models.itu835.standard_temperature([h, h], T_0)

        if models.itu835.get_version() >= 2:
            models.itu835.water_vapour_density(lat, h, season="summer")
            models.itu835.water_vapour_density(lat, h, season="winter")
            models.itu835.water_vapour_density([lat, lat], [h, h], season="summer")
            models.itu835.water_vapour_density([lat, lat], [h, h], season="winter")

            models.itu835.pressure(lat, h, season="summer")
            models.itu835.pressure(lat, h, season="winter")
            models.itu835.pressure([lat, lat], [h, h], season="summer")
            models.itu835.pressure([lat, lat], [h, h], season="winter")

            models.itu835.temperature(lat, h, season="summer")
            models.itu835.temperature(lat, h, season="winter")
            models.itu835.temperature([lat, lat], [h, h], season="summer")
            models.itu835.temperature([lat, lat], [h, h], season="winter")

    def test_835(self):

        for version in self.versions:
            models.itu835.change_version(version)
            self.test_all_functions_835()
            self.assertEqual(models.itu835.get_version(), version)

    def test_standard_pressure_integer_altitude(self):
        # Regression test: `_ITU835_5.standard_pressure` used to build its
        # output array with `np.ones_like(h) * P_0`, which inherits the
        # dtype of `h`. Passing an integral altitude array therefore
        # silently truncated the computed pressure to an integer. Verify
        # that integer and float altitudes now produce identical results.
        from itur.models.itu835 import _ITU835_5

        model = _ITU835_5()
        h_int = np.array([1, 2, 5, 10])
        h_float = np.array([1, 2, 5, 10], dtype=float)

        expected = np.array([886.9936534559513, 784.5578628975815, 533.136992664673, 260.9076739507232])

        p_int = model.standard_pressure(h_int, T_0=288.15, P_0=1000)
        p_float = model.standard_pressure(h_float, T_0=288.15, P_0=1000)

        np.testing.assert_allclose(p_int, expected)
        np.testing.assert_allclose(p_float, expected)
        np.testing.assert_array_equal(p_int, p_float)

    def test_water_vapour_mixing_ratio_floor(self):
        # P.835 §1.2: e(h) / P(h) must not drop below 2e-6 at high altitudes
        for version in self.versions:
            models.itu835.change_version(version)
            # Low altitude: exponential profile dominates
            rho_low = models.itu835.standard_water_vapour_density(np.array([0.0, 5.0, 10.0]))
            np.testing.assert_allclose(rho_low.value, 7.5 * np.exp(-np.array([0.0, 5.0, 10.0]) / 2.0), rtol=1e-12)

            # High altitude: constant mixing ratio e(h)/P(h) = 2e-6
            h_high = np.array([30.0, 50.0, 80.0])
            e_high = models.itu835.standard_water_vapour_pressure(h_high)
            P_high = models.itu835.standard_pressure(h_high)
            np.testing.assert_allclose((e_high / P_high).to(itur.u.dimensionless_unscaled).value, 2e-6, rtol=1e-12)

    def test_v6_altitude_gap_near_86km_and_upper_layer(self):
        models.itu835.change_version(6)
        # Previously (85.999953, 86.0) km fell through to T=195.08, P=1e-62
        T_gap = models.itu835.standard_temperature(85.99998).value
        P_gap = models.itu835.standard_pressure(85.99998).value
        self.assertAlmostEqual(T_gap, 186.946, delta=0.05)
        self.assertGreater(P_gap, 1e-3)
        self.assertLess(P_gap, 1e-2)

        # 91 < h <= 100 km must evaluate the upper elliptical temperature layer
        T_95 = models.itu835.standard_temperature(95.0).value
        self.assertGreater(T_95, 188.0)

    def test_v5_layers_and_multidimensional_pressure(self):
        models.itu835.change_version(5)
        H = np.array([0.0, 11.0, 20.0, 32.0, 47.0, 51.0, 71.0, 85.0])
        expected_T = np.array([288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65, 186.65])
        T_v5 = models.itu835.standard_temperature(H).value
        np.testing.assert_allclose(T_v5, expected_T, rtol=1e-12)

        # Verify isothermal 11->20 km ratio uses -34.163 and T=216.65 K
        P11 = models.itu835.standard_pressure(11.0).value
        P20 = models.itu835.standard_pressure(20.0).value
        self.assertAlmostEqual(P20 / P11, np.exp(-34.163 * 9.0 / 216.65), places=12)

        # Scalar and 2D array inputs must preserve shape without crashing
        h_2d = np.array([[1.0, 15.0], [35.0, 60.0]])
        P_2d = models.itu835.standard_pressure(h_2d)
        self.assertEqual(P_2d.shape, (2, 2))
        self.assertAlmostEqual(P_2d[0, 1].value, models.itu835.standard_pressure(15.0).value, places=12)

    def test_bounds_quantity_lat_and_season_validation(self):
        for version in self.versions:
            models.itu835.change_version(version)
            if version >= 2:
                # Low-latitude temperature must return NaN outside [0, 100] km
                self.assertTrue(np.isnan(models.itu835.temperature(10.0, -1.0).value))
                self.assertTrue(np.isnan(models.itu835.temperature(10.0, 105.0).value))

                # Invalid season raises ValueError in versions with seasonal profiles
                for fn in (models.itu835.temperature, models.itu835.pressure, models.itu835.water_vapour_density):
                    with self.assertRaises(ValueError):
                        fn(40.0, 1.0, season="autumn")

                # Quantity latitude in radians matches degrees
                T_deg = models.itu835.temperature(51.0, 2.0, season="summer")
                T_rad = models.itu835.temperature(np.deg2rad(51.0) * itur.u.rad, 2.0, season="summer")
                self.assertAlmostEqual(T_deg.value, T_rad.value, places=12)

            # Scalar h returns scalar Quantity on all standard_* wrappers
            for fn in (
                models.itu835.standard_temperature,
                models.itu835.standard_pressure,
                models.itu835.standard_water_vapour_density,
                models.itu835.standard_water_vapour_pressure,
            ):
                self.assertEqual(fn(5.0).shape, ())

    def test_v6_scalar_zerodiv_complex_overflow_and_bounds(self):
        models.itu835.change_version(6)
        # Previously raised ZeroDivisionError at h=44.64209394599363 and ComplexWarning for h>44.642
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            p_crit = models.itu835.standard_pressure(44.64209394599363)
            p_50 = models.itu835.standard_pressure(50.0)
            p_95 = models.itu835.standard_pressure(95.0)
            self.assertEqual(len(w), 0)
        self.assertTrue(np.isfinite(p_crit.value) and p_crit.value > 0)
        self.assertTrue(np.isfinite(p_50.value) and p_50.value > 0)
        self.assertTrue(np.isfinite(p_95.value) and p_95.value > 0)

        # h > 100 returns NaN (not 1e-62 hPa cliff)
        self.assertTrue(np.isnan(models.itu835.standard_pressure(105.0).value))
        self.assertTrue(np.isnan(models.itu835.standard_temperature(105.0).value))

        # Regional water_vapour_density emits no exp overflow warnings on valid [78, 100] km
        # and returns 0.0 inside (15, 100] km, NaN outside [0, 100] km
        for version in (v for v in self.versions if v >= 2):
            models.itu835.change_version(version)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                rho_hi_w = models.itu835.water_vapour_density(60.0, 80.0, season="winter")
                rho_mid_s = models.itu835.water_vapour_density(35.0, 99.5, season="summer")
                self.assertEqual(len(w), 0)
            self.assertEqual(rho_hi_w.value, 0.0)
            self.assertEqual(rho_mid_s.value, 0.0)
            self.assertTrue(np.isnan(models.itu835.water_vapour_density(35.0, -1.0).value))
            self.assertTrue(np.isnan(models.itu835.water_vapour_density(35.0, 105.0).value))

        # Low-latitude P72 continuity in v6
        models.itu835.change_version(6)
        p_72_lo = models.itu835.pressure(10.0, 72.0).value
        p_72_hi = models.itu835.pressure(10.0, 72.0 + 1e-9).value
        self.assertAlmostEqual(p_72_lo, p_72_hi, places=8)

    def test_v6_custom_surface_t0_p0(self):
        models.itu835.change_version(6)
        # Custom T_0 shifts profile and matches T_0 at h=0
        T0_custom = 300.0
        self.assertAlmostEqual(
            models.itu835.standard_temperature(0.0, T_0=T0_custom).value,
            T0_custom,
            places=10,
        )
        T_5_std = models.itu835.standard_temperature(5.0).value
        T_5_cust = models.itu835.standard_temperature(5.0, T_0=T0_custom).value
        self.assertAlmostEqual(T_5_cust - T_5_std, T0_custom - 288.15, places=10)

        # Custom P_0 scales pressure proportionally when T_0 is default
        P0_custom = 950.0
        self.assertAlmostEqual(
            models.itu835.standard_pressure(0.0, P_0=P0_custom).value,
            P0_custom,
            places=10,
        )
        for h_val in (5.0, 15.0, 40.0, 60.0, 90.0):
            p_std = models.itu835.standard_pressure(h_val).value
            p_cust = models.itu835.standard_pressure(h_val, P_0=P0_custom).value
            self.assertAlmostEqual(p_cust / p_std, P0_custom / 1013.25, places=4)

        # Custom (T_0, P_0) stays continuous across all layer boundaries incl. 86 km
        p_86_lo = models.itu835.standard_pressure(86.0 - 1e-7, T_0=300.0, P_0=980.0).value
        p_86_hi = models.itu835.standard_pressure(86.0, T_0=300.0, P_0=980.0).value
        self.assertAlmostEqual(p_86_lo, p_86_hi, delta=1e-6)
        # Higher surface T_0 increases scale height -> higher pressure aloft
        self.assertGreater(
            models.itu835.standard_pressure(10.0, T_0=305.0, P_0=1013.25).value,
            models.itu835.standard_pressure(10.0, T_0=275.0, P_0=1013.25).value,
        )

    def test_v7_mid_latitude_summer_eq12e_continuity(self):
        models.itu835.change_version(7)
        # Eq. (12e) in P.835-7 fixes the discontinuity at Z=80 km (approaches 175 K)
        T_53 = models.itu835.temperature(45.0, 53.0, season="summer").value
        T_79_999 = models.itu835.temperature(45.0, 79.999999, season="summer").value
        T_80 = models.itu835.temperature(45.0, 80.0, season="summer").value
        self.assertAlmostEqual(T_53, 275.0, places=10)
        self.assertAlmostEqual(T_80, 175.0, places=10)
        self.assertAlmostEqual(T_79_999, 175.0, delta=1e-2)

        # Verify v7 matches Eq. (12e) formula at midpoint Z=65 km and differs from v6
        T_65_v7 = models.itu835.temperature(45.0, 65.0, season="summer").value
        expected_65 = 275.0 + 111.57755 * (1.0 - np.exp(0.0237 * (65.0 - 53.0)))
        self.assertAlmostEqual(T_65_v7, expected_65, places=10)

        models.itu835.change_version(6)
        T_65_v6 = models.itu835.temperature(35.0, 65.0, season="summer").value
        self.assertNotAlmostEqual(T_65_v7, T_65_v6, places=1)

    def test_v7_annex2_latitude_interpolation(self):
        models.itu835.change_version(7)
        h = 2.0
        for season in ("summer", "winter"):
            for fn in (models.itu835.temperature, models.itu835.pressure, models.itu835.water_vapour_density):
                low = fn(0.0, h, season=season).value
                self.assertAlmostEqual(fn(15.0, h, season=season).value, low, places=12)
                self.assertAlmostEqual(fn(-15.0, h, season=season).value, low, places=12)

                mid = fn(45.0, h, season=season).value
                self.assertAlmostEqual(fn(-45.0, h, season=season).value, mid, places=12)

                high = fn(60.0, h, season=season).value
                self.assertAlmostEqual(fn(90.0, h, season=season).value, high, places=12)
                self.assertAlmostEqual(fn(-75.0, h, season=season).value, high, places=12)

                # Linear interpolation midpoint at 30 deg (halfway between 15 and 45)
                val_30 = fn(30.0, h, season=season).value
                self.assertAlmostEqual(val_30, 0.5 * (low + mid), places=12)
                self.assertAlmostEqual(fn(-30.0, h, season=season).value, val_30, places=12)

                # Linear interpolation midpoint at 52.5 deg (halfway between 45 and 60)
                val_52_5 = fn(52.5, h, season=season).value
                self.assertAlmostEqual(val_52_5, 0.5 * (mid + high), places=12)

                # Out-of-range latitude returns NaN
                self.assertTrue(np.isnan(fn(91.0, h, season=season).value))

        # Vectorized latitude evaluation
        lats = np.array([0.0, 15.0, 30.0, 45.0, 52.5, 60.0, 90.0])
        temps = models.itu835.temperature(lats, h, season="summer")
        self.assertEqual(temps.shape, lats.shape)
        self.assertAlmostEqual(temps[2].value, 0.5 * (temps[1].value + temps[3].value), places=12)
        self.assertAlmostEqual(temps[4].value, 0.5 * (temps[3].value + temps[5].value), places=12)

    def test_geometric_geopotential_height_conversion(self):
        # P.835-7 Annex 1: Z = 86 km corresponds to H = 84.852 km'
        h_p_86 = models.itu835.geometric_to_geopotential_height(86.0 * itur.u.km)
        self.assertAlmostEqual(h_p_86.to(itur.u.km).value, 84.852, places=3)

        # Roundtrip for scalar and array inputs (with unit conversion)
        z_vals = np.array([0.0, 10.0, 40.0, 86.0]) * itur.u.km
        h_p = models.itu835.geometric_to_geopotential_height(z_vals)
        z_back = models.itu835.geopotential_to_geometric_height(h_p)
        np.testing.assert_allclose(z_back.to(itur.u.km).value, z_vals.value, rtol=1e-12)
        self.assertEqual(models.itu835.geometric_to_geopotential_height(10.0).shape, ())
        self.assertAlmostEqual(
            models.itu835.geometric_to_geopotential_height(10000.0 * itur.u.m).to(itur.u.km).value,
            models.itu835.geometric_to_geopotential_height(10.0).to(itur.u.km).value,
            places=12,
        )

    def test_p835_7_annex3_byte_offset_table1_eqs_24_to_27(self):
        self.assertEqual(models.itu835.ERA5_FILE_BYTES, 573_506_472)
        # Eq. (24) range: ipos = 1 to 573,506,469
        self.assertEqual(models.itu835.era5_byte_offset(1, -90.0, -180.0), 1)
        self.assertEqual(models.itu835.era5_byte_offset(138, 90.0, 180.0), 573_506_469)

        # Spot-check intermediate point: ilevel=138, lat=40.5, lon=-3.75
        ilat = int((40.5 + 90.0) / 0.25) + 1
        ilon = int((-3.75 + 180.0) / 0.25) + 1
        expected = ((138 - 1) + (ilat - 1) * 138 + (ilon - 1) * 138 * 721) * 4 + 1
        self.assertEqual(models.itu835.era5_byte_offset(138, 40.5 * itur.u.deg, -3.75 * itur.u.deg), expected)

        with self.assertRaises(ValueError):
            models.itu835.era5_byte_offset(0, 0.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu835.era5_byte_offset(139, 0.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu835.era5_byte_offset(1, 0.1, 0.0)
        with self.assertRaises(ValueError):
            models.itu835.era5_byte_offset(1, 91.0, 0.0)

    def test_p835_7_annex3_binary_reader_and_interpolation(self):
        import struct
        import tempfile
        from pathlib import Path

        models.itu835.change_version(7)
        # Build synthetic 138-level profiles (top-down: ilevel=1 at 80 km -> ilevel=138 at surface)
        z_base = np.linspace(80.0, 0.5, 138, dtype=np.float32)

        def write_sparse_part(part_dir, corner_offsets):
            from contextlib import ExitStack

            part_dir.mkdir(parents=True, exist_ok=True)
            with ExitStack() as stack:
                files = {}
                for fname in ("P.bin", "T.bin", "WV.bin", "Z.bin"):
                    fh = stack.enter_context((part_dir / fname).open("wb"))
                    fh.truncate(models.itu835.ERA5_FILE_BYTES)
                    files[fname] = fh

                for (c_lat, c_lon), (z_shift, t0, p0, wv0) in corner_offsets.items():
                    z_col = (z_base + z_shift).astype(np.float32)
                    t_col = (t0 - 6.0 * (z_col - z_col[-1])).astype(np.float32)
                    p_col = (p0 * np.exp(-(z_col - z_col[-1]) / 8.0)).astype(np.float32)
                    wv_col = (wv0 * np.exp(-(z_col - z_col[-1]) / 2.0)).astype(np.float32)

                    # Write using exact Eq. (24) byte offsets independent of numpy Fortran layout
                    start_byte = models.itu835.era5_byte_offset(1, c_lat, c_lon) - 1
                    for fname, arr in (("Z.bin", z_col), ("T.bin", t_col), ("P.bin", p_col), ("WV.bin", wv_col)):
                        files[fname].seek(start_byte)
                        files[fname].write(struct.pack("<138f", *arr.tolist()))

        corners = {
            (40.00, -3.75): (0.0, 290.0, 1000.0, 10.0),
            (40.25, -3.75): (0.0, 292.0, 1004.0, 12.0),
            (40.00, -3.50): (0.0, 294.0, 1008.0, 14.0),
            (40.25, -3.50): (0.0, 296.0, 1012.0, 16.0),
        }

        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            write_sparse_part(root / "annual", corners)
            write_sparse_part(root / "month_07", {(40.00, -3.75): (0.0, 305.0, 1010.0, 15.0)})

            # Exact grid point query
            Z, P, T, rho = models.itu835.era5_vertical_profile(40.0, -3.75, period="annual", data_dir=root)
            self.assertEqual(Z.shape, (138,))
            self.assertEqual(Z.unit, itur.u.km)
            self.assertEqual(P.unit, itur.u.hPa)
            self.assertEqual(T.unit, itur.u.Kelvin)
            self.assertEqual(rho.unit, itur.u.g / itur.u.m**3)
            self.assertAlmostEqual(Z[-1].value, 0.5, places=5)
            self.assertAlmostEqual(Z[0].value, 80.0, places=5)
            self.assertAlmostEqual(T[-1].value, 290.0, places=4)
            self.assertAlmostEqual(P[-1].value, 1000.0, places=3)
            self.assertAlmostEqual(rho[-1].value, 10.0, places=4)

            # Longitude wraparound [0, 360) agrees with [-180, 180]
            _, P_wrap, T_wrap, _ = models.itu835.era5_vertical_profile(40.0, 356.25, period=13, data_dir=root)
            np.testing.assert_allclose(T_wrap.value, T.value, rtol=1e-6)
            np.testing.assert_allclose(P_wrap.value, P.value, rtol=1e-6)

            # Bilinear midpoint equals exact mean of the 4 corners
            _, P_mid, T_mid, rho_mid = models.itu835.era5_vertical_profile(40.125, -3.625, data_dir=root)
            self.assertAlmostEqual(T_mid[-1].value, 293.0, places=4)
            self.assertAlmostEqual(P_mid[-1].value, 1006.0, places=3)
            self.assertAlmostEqual(rho_mid[-1].value, 13.0, places=4)

            # Nearest interpolation snaps to closest corner
            _, _, T_near, _ = models.itu835.era5_vertical_profile(40.05, -3.70, data_dir=root, interpolation="nearest")
            self.assertAlmostEqual(T_near[-1].value, 290.0, places=4)

            # Vertical interpolation via era5_atmosphere (linear T, exponential P and WV)
            T_h, P_h, rho_h = models.itu835.era5_atmosphere(40.0, -3.75, 4500.0 * itur.u.m, data_dir=root)
            self.assertEqual(T_h.shape, ())
            self.assertAlmostEqual(T_h.value, 290.0 - 6.0 * (4.5 - 0.5), places=3)
            self.assertAlmostEqual(P_h.value, 1000.0 * np.exp(-(4.5 - 0.5) / 8.0), places=2)
            self.assertAlmostEqual(rho_h.value, 10.0 * np.exp(-(4.5 - 0.5) / 2.0), places=3)

            # Array height query including out-of-bounds (< surface and > top) -> NaN
            T_arr, P_arr, rho_arr = models.itu835.era5_atmosphere(40.125, -3.625, np.array([0.1, 4.5, 90.0]), data_dir=root)
            self.assertEqual(T_arr.shape, (3,))
            self.assertTrue(np.isnan(T_arr[0].value))
            self.assertTrue(np.isnan(T_arr[2].value))
            self.assertAlmostEqual(T_arr[1].value, 293.0 - 6.0 * (4.5 - 0.5), places=3)
            self.assertAlmostEqual(P_arr[1].value, 1006.0 * np.exp(-(4.5 - 0.5) / 8.0), places=2)
            self.assertAlmostEqual(rho_arr[1].value, 13.0 * np.exp(-(4.5 - 0.5) / 2.0), places=3)

            # Monthly period lookup via integer, full name, and abbreviation
            for period_spec in (7, "july", "jul", "part07"):
                _, _, T_jul, _ = models.itu835.era5_vertical_profile(40.0, -3.75, period=period_spec, data_dir=root)
                self.assertAlmostEqual(T_jul[-1].value, 305.0, places=4)

    def test_p835_7_annex3_errors_and_older_versions(self):
        import tempfile
        from pathlib import Path

        from itur.data_manager import DataUnavailableError

        models.itu835.change_version(7)
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            with self.assertRaises(DataUnavailableError):
                models.itu835.era5_vertical_profile(40.0, -3.75, period="annual", data_dir=root)

            # Wrong file size raises ValueError
            for fname in ("P.bin", "T.bin", "WV.bin", "Z.bin"):
                (root / fname).write_bytes(b"\x00" * 16)
            with self.assertRaises(ValueError):
                models.itu835.era5_vertical_profile(40.0, -3.75, period="annual", data_dir=root)

            with self.assertRaises(ValueError):
                models.itu835.era5_vertical_profile(40.0, -3.75, period="invalid", data_dir=root)
            with self.assertRaises(ValueError):
                models.itu835.era5_vertical_profile(40.0, -3.75, interpolation="cubic", data_dir=root)

        for old_ver in (6, 5):
            models.itu835.change_version(old_ver)
            with self.assertRaises(NotImplementedError):
                models.itu835.era5_vertical_profile(40.0, -3.75)
            with self.assertRaises(NotImplementedError):
                models.itu835.era5_atmosphere(40.0, -3.75, 1.0)

    def test_v4_mid_latitude_summer_and_parity(self):
        # P.835-4 §3.1 uses 215.5 K (vs 215.15 K in P.835-5) for 13 <= h < 47 km
        # and cuts off summer mid-latitude water vapour density at h > 10 km (vs 15 km in P.835-5).
        models.itu835.change_version(4)
        self.assertAlmostEqual(models.itu835.temperature(35.0, 15.0, season="summer").value, 215.5, places=12)
        self.assertAlmostEqual(
            models.itu835.temperature(35.0, 30.0, season="summer").value,
            215.5 * np.exp((30.0 - 17.0) * 0.008128),
            places=12,
        )
        rho_10_v4 = models.itu835.water_vapour_density(35.0, 10.0, season="summer").value
        expected_rho_10 = 14.3542 * np.exp(-0.4174 * 10.0 - 0.02290 * 100.0 + 0.001007 * 1000.0)
        self.assertAlmostEqual(rho_10_v4, expected_rho_10, places=12)
        self.assertEqual(models.itu835.water_vapour_density(35.0, 12.0, season="summer").value, 0.0)
        self.assertEqual(models.itu835.water_vapour_density(35.0, 15.0, season="summer").value, 0.0)

        # Verify differences vs P.835-5 and full parity on shared profiles/standard atmosphere
        h_grid = np.array([0.0, 5.0, 10.0, 20.0, 50.0, 72.0, 85.0])
        std_v4 = (
            models.itu835.standard_temperature(h_grid).value,
            models.itu835.standard_pressure(h_grid).value,
            models.itu835.standard_water_vapour_density(h_grid).value,
            models.itu835.standard_water_vapour_pressure(h_grid).value,
        )
        reg_v4 = (
            models.itu835.temperature(10.0, h_grid).value,
            models.itu835.pressure(35.0, h_grid, season="summer").value,
            models.itu835.temperature(35.0, h_grid, season="winter").value,
            models.itu835.water_vapour_density(60.0, h_grid, season="summer").value,
        )

        models.itu835.change_version(5)
        self.assertAlmostEqual(models.itu835.temperature(35.0, 15.0, season="summer").value, 215.15, places=12)
        self.assertGreater(models.itu835.water_vapour_density(35.0, 12.0, season="summer").value, 0.0)
        np.testing.assert_allclose(std_v4[0], models.itu835.standard_temperature(h_grid).value, rtol=1e-12)
        np.testing.assert_allclose(std_v4[1], models.itu835.standard_pressure(h_grid).value, rtol=1e-12)
        np.testing.assert_allclose(std_v4[2], models.itu835.standard_water_vapour_density(h_grid).value, rtol=1e-12)
        np.testing.assert_allclose(std_v4[3], models.itu835.standard_water_vapour_pressure(h_grid).value, rtol=1e-12)
        np.testing.assert_allclose(reg_v4[0], models.itu835.temperature(10.0, h_grid).value, rtol=1e-12)
        np.testing.assert_allclose(reg_v4[1], models.itu835.pressure(35.0, h_grid, season="summer").value, rtol=1e-12)
        np.testing.assert_allclose(reg_v4[2], models.itu835.temperature(35.0, h_grid, season="winter").value, rtol=1e-12)
        np.testing.assert_allclose(
            reg_v4[3], models.itu835.water_vapour_density(60.0, h_grid, season="summer").value, rtol=1e-12
        )

    def test_v3_annex1_parity_with_v4(self):
        # P.835-3 Annex 1 equations are mathematically identical to P.835-4.
        h_std = np.array([0.0, 5.0, 11.0, 20.0, 32.0, 47.0, 51.0, 71.0, 85.0])
        h_reg = np.array([0.0, 5.0, 10.0, 12.0, 15.0, 30.0, 50.0, 72.0, 90.0])

        models.itu835.change_version(3)
        std_v3 = [
            models.itu835.standard_temperature(h_std).value,
            models.itu835.standard_pressure(h_std).value,
            models.itu835.standard_water_vapour_density(h_std).value,
            models.itu835.standard_water_vapour_pressure(h_std).value,
        ]
        reg_v3 = {}
        for lat in (10.0, 35.0, 60.0):
            for season in ("summer", "winter"):
                reg_v3[(lat, season)] = (
                    models.itu835.temperature(lat, h_reg, season=season).value,
                    models.itu835.pressure(lat, h_reg, season=season).value,
                    models.itu835.water_vapour_density(lat, h_reg, season=season).value,
                )

        models.itu835.change_version(4)
        np.testing.assert_allclose(std_v3[0], models.itu835.standard_temperature(h_std).value, rtol=1e-12)
        np.testing.assert_allclose(std_v3[1], models.itu835.standard_pressure(h_std).value, rtol=1e-12)
        np.testing.assert_allclose(std_v3[2], models.itu835.standard_water_vapour_density(h_std).value, rtol=1e-12)
        np.testing.assert_allclose(std_v3[3], models.itu835.standard_water_vapour_pressure(h_std).value, rtol=1e-12)
        for (lat, season), vals in reg_v3.items():
            np.testing.assert_allclose(vals[0], models.itu835.temperature(lat, h_reg, season=season).value, rtol=1e-12)
            np.testing.assert_allclose(vals[1], models.itu835.pressure(lat, h_reg, season=season).value, rtol=1e-12)
            np.testing.assert_allclose(
                vals[2], models.itu835.water_vapour_density(lat, h_reg, season=season).value, rtol=1e-12
            )

    def test_v2_published_summer_profiles_and_parity(self):
        # P.835-2 §3.1 published `+ 0.07109 * h**2` for 0 <= h < 13 km and
        # §4.1 published `225 + exp[(h - 23) * 0.008317]` for 23 <= h < 48 km (both fixed in P.835-3).
        models.itu835.change_version(2)
        T_mid_10_v2 = models.itu835.temperature(35.0, 10.0, season="summer").value
        self.assertAlmostEqual(T_mid_10_v2, 294.9838 - 5.2159 * 10.0 + 0.07109 * 100.0, places=12)

        T_hi_35_v2 = models.itu835.temperature(60.0, 35.0, season="summer").value
        self.assertAlmostEqual(T_hi_35_v2, 225.0 + np.exp((35.0 - 23.0) * 0.008317), places=12)

        # Inherits 215.5 K and 10 km summer mid-latitude water vapour cutoff from P.835-3/4
        self.assertAlmostEqual(models.itu835.temperature(35.0, 15.0, season="summer").value, 215.5, places=12)
        self.assertEqual(models.itu835.water_vapour_density(35.0, 12.0, season="summer").value, 0.0)

        h_grid = np.array([0.0, 5.0, 10.0, 20.0, 50.0, 72.0, 85.0])
        std_v2 = [
            models.itu835.standard_temperature(h_grid).value,
            models.itu835.standard_pressure(h_grid).value,
            models.itu835.standard_water_vapour_density(h_grid).value,
            models.itu835.standard_water_vapour_pressure(h_grid).value,
        ]
        shared_v2 = [
            models.itu835.temperature(10.0, h_grid).value,
            models.itu835.temperature(35.0, h_grid, season="winter").value,
            models.itu835.temperature(60.0, h_grid, season="winter").value,
            models.itu835.pressure(35.0, h_grid, season="summer").value,
            models.itu835.water_vapour_density(60.0, h_grid, season="summer").value,
        ]

        models.itu835.change_version(3)
        self.assertNotAlmostEqual(T_mid_10_v2, models.itu835.temperature(35.0, 10.0, season="summer").value, places=1)
        self.assertNotAlmostEqual(T_hi_35_v2, models.itu835.temperature(60.0, 35.0, season="summer").value, places=1)
        np.testing.assert_allclose(std_v2[0], models.itu835.standard_temperature(h_grid).value, rtol=1e-12)
        np.testing.assert_allclose(std_v2[1], models.itu835.standard_pressure(h_grid).value, rtol=1e-12)
        np.testing.assert_allclose(std_v2[2], models.itu835.standard_water_vapour_density(h_grid).value, rtol=1e-12)
        np.testing.assert_allclose(std_v2[3], models.itu835.standard_water_vapour_pressure(h_grid).value, rtol=1e-12)
        np.testing.assert_allclose(shared_v2[0], models.itu835.temperature(10.0, h_grid).value, rtol=1e-12)
        np.testing.assert_allclose(shared_v2[1], models.itu835.temperature(35.0, h_grid, season="winter").value, rtol=1e-12)
        np.testing.assert_allclose(shared_v2[2], models.itu835.temperature(60.0, h_grid, season="winter").value, rtol=1e-12)
        np.testing.assert_allclose(shared_v2[3], models.itu835.pressure(35.0, h_grid, season="summer").value, rtol=1e-12)
        np.testing.assert_allclose(
            shared_v2[4], models.itu835.water_vapour_density(60.0, h_grid, season="summer").value, rtol=1e-12
        )

    def test_v1_global_atmosphere_and_regional_not_implemented(self):
        # P.835-1 (PN.835-1) defines only the 7-layer global standard atmosphere (Annex 1 §§1-3),
        # identical to P.835-5 §1; latitude-dependent seasonal profiles were introduced in P.835-2.
        H = np.array([0.0, 5.0, 11.0, 20.0, 32.0, 47.0, 51.0, 71.0, 85.0])
        expected_T = np.array([288.15, 255.65, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65, 186.65])

        models.itu835.change_version(1)
        T_v1 = models.itu835.standard_temperature(H).value
        P_v1 = models.itu835.standard_pressure(H).value
        rho_v1 = models.itu835.standard_water_vapour_density(H).value
        e_v1 = models.itu835.standard_water_vapour_pressure(H).value

        np.testing.assert_allclose(T_v1, expected_T, rtol=1e-12)
        self.assertAlmostEqual(P_v1[3] / P_v1[2], np.exp(-34.163 * 9.0 / 216.65), places=12)
        # Quantity inputs & custom surface values
        T_custom = models.itu835.standard_temperature(5000.0 * itur.u.m, T_0=20.0 * itur.u.deg_C)
        self.assertAlmostEqual(T_custom.to(itur.u.K).value, 293.15 - 6.5 * 5.0, places=12)

        # Regional seasonal functions must raise NotImplementedError on P.835-1
        for fn in (models.itu835.temperature, models.itu835.pressure, models.itu835.water_vapour_density):
            for season in ("summer", "winter"):
                with self.assertRaises(NotImplementedError):
                    fn(45.0, 2.0, season=season)

        # Verify exact parity of all 4 global standard_* functions with P.835-5
        models.itu835.change_version(5)
        np.testing.assert_allclose(T_v1, models.itu835.standard_temperature(H).value, rtol=1e-12)
        np.testing.assert_allclose(P_v1, models.itu835.standard_pressure(H).value, rtol=1e-12)
        np.testing.assert_allclose(rho_v1, models.itu835.standard_water_vapour_density(H).value, rtol=1e-12)
        np.testing.assert_allclose(e_v1, models.itu835.standard_water_vapour_pressure(H).value, rtol=1e-12)


class TestFunctionsRecommendation836(HermeticTestCase):
    MODEL_VERSIONS = {"itu836": 6, "itu1511": 3}

    def setUp(self):
        super().setUp()
        self.versions = [4, 5, 6]

    @staticmethod
    def test_all_functions_836():

        lat = 51
        lon = -63
        p = 0.51
        alt = 0.5

        models.itu836.surface_water_vapour_density(lat, lon, p)
        models.itu836.surface_water_vapour_density([lat, lat], [lon, lon], p)
        models.itu836.surface_water_vapour_density([lat, lat], [lon, lon], [p, p])

        models.itu836.surface_water_vapour_density(lat, lon, p, alt)
        models.itu836.surface_water_vapour_density([lat, lat], [lon, lon], p, [alt, alt])
        models.itu836.surface_water_vapour_density([lat, lat], [lon, lon], [p, p], [alt, alt])

        models.itu836.total_water_vapour_content(lat, lon, p)
        models.itu836.total_water_vapour_content([lat, lat], [lon, lon], p)
        models.itu836.total_water_vapour_content([lat, lat], [lon, lon], [p, p])

        models.itu836.total_water_vapour_content(lat, lon, p, alt)
        models.itu836.total_water_vapour_content([lat, lat], [lon, lon], p, [alt, alt])
        models.itu836.total_water_vapour_content([lat, lat], [lon, lon], [p, p], [alt, alt])

    def test_836(self):

        for version in self.versions:
            models.itu836.change_version(version)
            self.test_all_functions_836()
            self.assertEqual(models.itu836.get_version(), version)

    def test_alt_none_uses_p1511_topographic_altitude(self):
        models.itu836.change_version(6)
        # Mountainous locations where alt=None previously gave 37-43% error
        for lat, lon in [(29.65, 91.1), (-0.18, -78.47)]:
            hs = models.itu1511.topographic_altitude(lat, lon)
            rho_none = models.itu836.surface_water_vapour_density(lat, lon, 50)
            rho_exp = models.itu836.surface_water_vapour_density(lat, lon, 50, alt=hs)
            v_none = models.itu836.total_water_vapour_content(lat, lon, 50)
            v_exp = models.itu836.total_water_vapour_content(lat, lon, 50, alt=hs)
            self.assertAlmostEqual(rho_none.value, rho_exp.value, places=10)
            self.assertAlmostEqual(v_none.value, v_exp.value, places=10)

    def test_polar_and_arctic_no_nans(self):
        lats = [-90.0, 90.0, 88.875, 88.875, 88.0, 87.75]
        lons = [0.0, 180.0, 100.0, 250.0, 180.0, 120.0]
        for version in self.versions:
            models.itu836.change_version(version)
            rho = models.itu836.surface_water_vapour_density(lats, lons, 50, alt=0.0)
            v = models.itu836.total_water_vapour_content(lats, lons, 50, alt=0.0)
            self.assertTrue(np.all(np.isfinite(rho.value)))
            self.assertTrue(np.all(rho.value > 0))
            self.assertTrue(np.all(np.isfinite(v.value)))
            self.assertTrue(np.all(v.value > 0))

    def test_p_bounds_and_quantity_inputs_836(self):
        models.itu836.change_version(6)
        # Exact upper bound p=99
        rho_99 = models.itu836.surface_water_vapour_density(51.5, -0.14, 99)
        self.assertTrue(np.isfinite(rho_99.value))
        # p > 99 warns and stays finite instead of dividing by zero (NaN)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            rho_995 = models.itu836.surface_water_vapour_density(51.5, -0.14, 99.5)
            self.assertGreaterEqual(len(w), 1)
        self.assertTrue(np.isfinite(rho_995.value))
        # p <= 0 returns NaN
        self.assertTrue(np.isnan(models.itu836.surface_water_vapour_density(51.5, -0.14, 0.0).value))
        # Quantity inputs for lat, lon, p, alt
        rho_ref = models.itu836.surface_water_vapour_density(51.5, -0.14, 50.0, alt=0.5)
        rho_q = models.itu836.surface_water_vapour_density(
            51.5 * itur.u.deg, -0.14 * itur.u.deg, 50.0 * itur.u.pct, alt=500.0 * itur.u.m
        )
        self.assertEqual(rho_q.unit, itur.u.g / itur.u.m**3)
        self.assertAlmostEqual(rho_q.value, rho_ref.value, places=10)

    def test_broadcasting_clamping_and_nonfinite_p_836(self):
        models.itu836.change_version(6)
        # Mixed scalar + array (lat, lon) and 2D outer grid broadcasting
        for fn in (
            models.itu836.surface_water_vapour_density,
            models.itu836.total_water_vapour_content,
        ):
            arr_lat = fn(np.array([40.4, 51.5]), -3.7, 50.0, 0.5)
            self.assertEqual(arr_lat.shape, (2,))
            self.assertAlmostEqual(arr_lat.value[0], fn(40.4, -3.7, 50.0, 0.5).value, places=10)
            self.assertAlmostEqual(arr_lat.value[1], fn(51.5, -3.7, 50.0, 0.5).value, places=10)

            # Scalar lat/lon with array alt
            alts = np.array([0.0, 1.0, 2.0])
            arr_alt = fn(40.4, -3.7, 50.0, alts)
            self.assertEqual(arr_alt.shape, (3,))
            for i, a_i in enumerate(alts):
                self.assertAlmostEqual(arr_alt.value[i], fn(40.4, -3.7, 50.0, a_i).value, places=10)

            # 2D (2, 3) lat/lon with (2, 1) alt
            lat2 = np.full((2, 3), 40.4)
            lon2 = np.full((2, 3), -3.7)
            alt2 = np.array([[0.5], [1.0]])
            arr_2d = fn(lat2, lon2, 50.0, alt2)
            self.assertEqual(arr_2d.shape, (2, 3))
            self.assertAlmostEqual(arr_2d.value[0, 0], fn(40.4, -3.7, 50.0, 0.5).value, places=10)
            self.assertAlmostEqual(arr_2d.value[1, 2], fn(40.4, -3.7, 50.0, 1.0).value, places=10)

            # Extrapolation past 99% clamped >= 0 while OOB lat stays NaN
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                v_150 = fn(40.4, -3.7, 150.0, 0.0).value
                v_oob = fn(95.0, 0.0, 150.0, 0.0).value
            self.assertGreaterEqual(v_150, 0.0)
            self.assertTrue(np.isnan(v_oob))

            # Non-finite or non-positive p returns NaN
            for bad_p in (0.0, -5.0, np.nan, np.inf):
                self.assertTrue(np.isnan(fn(40.4, -3.7, bad_p, 0.0).value))

    def test_v4_v5_pin_0dot5_topography(self):
        # P.836-4 and P.836-5 must use the 0.5 deg TOPO_0DOT5 grid for corner
        # altitudes even when P.1511 defaults to v3 (avoiding -27% drift at Lhasa)
        models.itu1511.change_version(3)
        models.itu836.change_version(6)
        rho_v6 = models.itu836.surface_water_vapour_density(29.65, 91.1, 50.0, alt=3.65).value
        v_v6 = models.itu836.total_water_vapour_content(29.65, 91.1, 50.0, alt=3.65).value

        models.itu836.change_version(4)
        self.assertAlmostEqual(
            models.itu836.surface_water_vapour_density(29.65, 91.1, 50.0, alt=3.65).value,
            rho_v6,
            places=10,
        )
        self.assertAlmostEqual(
            models.itu836.total_water_vapour_content(29.65, 91.1, 50.0, alt=3.65).value,
            v_v6,
            places=10,
        )

        models.itu836.change_version(5)
        self.assertAlmostEqual(
            models.itu836.surface_water_vapour_density(29.65, 91.1, 50.0, alt=3.65).value,
            rho_v6,
            places=3,
        )
        self.assertAlmostEqual(
            models.itu836.total_water_vapour_content(29.65, 91.1, 50.0, alt=3.65).value,
            v_v6,
            places=3,
        )


class TestFunctionsRecommendation837(HermeticTestCase):
    MODEL_VERSIONS = {"itu837": 8, "itu1510": 1}

    def setUp(self):
        super().setUp()
        self.versions = [5, 6, 7, 8]

    @staticmethod
    def test_all_functions_837():
        lat = 51
        lon = -63
        p = 0.51
        R = 10

        models.itu837.rainfall_probability(lat, lon)
        models.itu837.rainfall_probability([lat, lat], [lon, lon])

        models.itu837.rainfall_rate(lat, lon, p)
        models.itu837.rainfall_rate([lat, lat], [lon, lon], p)
        models.itu837.rainfall_rate([lat, lat], [lon, lon], [p, p])

        models.itu837.unavailability_from_rainfall_rate(lat, lon, R)

        if models.itu837.get_version() >= 8:
            models.itu837.monthly_rainfall_probability(lat, lon, 1)
            models.itu837.monthly_rainfall_rate(lat, lon, p, 1)
            models.itu837.monthly_unavailability_from_rainfall_rate(lat, lon, R, 1)

    def test_837(self):

        for version in self.versions:
            models.itu837.change_version(version)
            self.test_all_functions_837()
            self.assertEqual(models.itu837.get_version(), version)

    def test_vectorized_rainfall_rate_matches_scalar(self):
        models.itu837.change_version(7)
        lats = [51.5, 25.78, 3.133]
        lons = [-0.14, -80.22, 101.7]

        for p, mode in [(0.1, "approx"), (0.01, "exact")]:
            R_vec = models.itu837.rainfall_rate(lats, lons, p, mode=mode)
            self.assertEqual(R_vec.unit, itur.u.mm / itur.u.hr)
            self.assertEqual(len(R_vec), 3)
            for i in range(3):
                R_s = models.itu837.rainfall_rate(lats[i], lons[i], p, mode=mode)
                self.assertAlmostEqual(R_vec.value[i], R_s.value, places=6)

        # 2D grid check
        lat_2d = np.array([[51.5, 25.78], [3.133, 40.4]])
        lon_2d = np.array([[-0.14, -80.22], [101.7, -3.7]])
        R_2d = models.itu837.rainfall_rate(lat_2d, lon_2d, 0.1)
        self.assertEqual(R_2d.shape, (2, 2))
        for r in range(2):
            for c in range(2):
                R_s = models.itu837.rainfall_rate(lat_2d[r, c], lon_2d[r, c], 0.1)
                self.assertAlmostEqual(R_2d.value[r, c], R_s.value, places=6)

    def test_mixed_dry_wet_array_no_int_truncation(self):
        # First point is arid (p > P0 => 0.0); second point must keep float precision
        models.itu837.change_version(7)
        R_vec = models.itu837.rainfall_rate([23.0, 51.5], [30.0, -0.14], 0.1)
        R_london = models.itu837.rainfall_rate(51.5, -0.14, 0.1)
        self.assertEqual(R_vec.value[0], 0.0)
        self.assertAlmostEqual(R_vec.value[1], R_london.value, places=6)
        self.assertGreater(R_vec.value[1] - np.floor(R_vec.value[1]), 0.1)

    def test_step8_tolerance_and_extreme_small_p(self):
        models.itu837.change_version(7)
        # Small Rref where absolute xtol=1e-5 previously violated 0.001% rel error
        p_target = 1.9135
        R_small = models.itu837.rainfall_rate(80.0, 0.0, p_target)
        p_check = models.itu837.unavailability_from_rainfall_rate(80.0, 0.0, R_small)
        rel_err_pct = 100.0 * abs(p_check.value / p_target - 1.0)
        self.assertLess(rel_err_pct, 0.001)

        # Very small p in tropical zone (R > 1000 mm/h) must not crash bisect
        R_extreme = models.itu837.rainfall_rate(3.133, 101.7, 1e-6)
        self.assertGreater(R_extreme.value, 1000.0)

        # Out-of-bounds lat returns NaN instead of crashing bisect
        self.assertTrue(np.isnan(models.itu837.rainfall_rate(91.0, 0.0, 0.1).value))

    def test_unavailability_from_rainfall_rate_roundtrip_and_arrays(self):
        for version in [7, 6, 5]:
            models.itu837.change_version(version)
            for p_in in [0.01, 0.1, 0.5]:
                R = models.itu837.rainfall_rate(51.5, -0.14, p_in, mode="exact")
                p_out = models.itu837.unavailability_from_rainfall_rate(51.5, -0.14, R)
                self.assertEqual(p_out.unit, itur.u.pct)
                self.assertAlmostEqual(p_out.value, p_in, places=5)

            # Vectorized locations & R array
            p_arr = models.itu837.unavailability_from_rainfall_rate([51.5, 25.78], [-0.14, -80.22], [10.0, 25.0])
            self.assertEqual(p_arr.unit, itur.u.pct)
            self.assertEqual(len(p_arr), 2)
            p_0 = models.itu837.unavailability_from_rainfall_rate(51.5, -0.14, 10.0)
            p_1 = models.itu837.unavailability_from_rainfall_rate(25.78, -80.22, 25.0)
            self.assertAlmostEqual(p_arr.value[0], p_0.value, places=8)
            self.assertAlmostEqual(p_arr.value[1], p_1.value, places=8)

        # Zero-rain cell (Antarctica) must return 0% without crashing
        models.itu837.change_version(7)
        p_zero = models.itu837.unavailability_from_rainfall_rate(-89.125, -173.125, 0.0)
        self.assertEqual(p_zero.value, 0.0)

    def test_quantity_inputs_837(self):
        models.itu837.change_version(7)
        R_ref = models.itu837.rainfall_rate(51.5, -0.14, 0.1)
        R_q = models.itu837.rainfall_rate(51.5 * itur.u.deg, -0.14 * itur.u.deg, 0.1 * itur.u.pct)
        self.assertAlmostEqual(R_q.value, R_ref.value, places=10)
        P0_ref = models.itu837.rainfall_probability(51.5, -0.14)
        P0_q = models.itu837.rainfall_probability(51.5 * itur.u.deg, -0.14 * itur.u.deg)
        self.assertAlmostEqual(P0_q.value, P0_ref.value, places=10)

    def test_nan_polar_boundary_and_broadcasting_837(self):
        # P.837-7: NaN p must return NaN without crashing bisect
        models.itu837.change_version(7)
        self.assertTrue(np.isnan(models.itu837.rainfall_rate(51.5, -0.14, np.nan).value))
        r_mix = models.itu837.rainfall_rate(51.5, -0.14, [0.1, np.nan]).value
        self.assertTrue(np.isfinite(r_mix[0]) and r_mix[0] > 0)
        self.assertTrue(np.isnan(r_mix[1]))

        # P.837-7: 90.0 < |lat| <= 90.125 polar OOB band must return NaN
        for lat_oob in (90.001, -90.001):
            self.assertTrue(np.isnan(models.itu837.rainfall_probability(lat_oob, 0.0).value))
            self.assertTrue(np.isnan(models.itu837.rainfall_rate(lat_oob, 0.0, 0.1, mode="exact").value))
            self.assertTrue(np.isnan(models.itu837.rainfall_rate(lat_oob, 0.0, 0.01, mode="approx").value))
            self.assertTrue(np.isnan(models.itu837.unavailability_from_rainfall_rate(lat_oob, 0.0, 10.0).value))

        # P.837-7: exact boundary p == P0 must return 0.0 (not 1e-10)
        p0 = models.itu837.rainfall_probability(51.5, -0.14).value
        self.assertEqual(
            models.itu837.rainfall_rate(51.5, -0.14, p0, mode="exact").value,
            0.0,
        )

        # P.837-5 / P.837-6: OOB/NaN lat, p <= 0, R = +inf, and invalid mode validation
        for version in (6, 5):
            models.itu837.change_version(version)
            for bad_lat in (91.0, -91.0, np.nan):
                self.assertTrue(np.isnan(models.itu837.rainfall_rate(bad_lat, 0.0, 0.1).value))
                self.assertTrue(np.isnan(models.itu837.unavailability_from_rainfall_rate(bad_lat, 0.0, 10.0).value))
            for bad_p in (0.0, -0.5, np.nan):
                self.assertTrue(np.isnan(models.itu837.rainfall_rate(51.5, -0.14, bad_p).value))
            self.assertEqual(
                models.itu837.unavailability_from_rainfall_rate(51.5, -0.14, np.inf).value,
                0.0,
            )
            with self.assertRaises(ValueError):
                models.itu837.rainfall_rate(51.5, -0.14, 0.1, mode="invalid")

        # Mixed scalar + array (lat, lon) broadcasting across v7, v6, and v5
        for version in (7, 6, 5):
            models.itu837.change_version(version)
            lons = np.array([-0.14, 10.0, 20.0])
            p0_arr = models.itu837.rainfall_probability(51.5, lons)
            r_arr = models.itu837.rainfall_rate(51.5, lons, 0.1)
            u_arr = models.itu837.unavailability_from_rainfall_rate(51.5, lons, 10.0)
            self.assertEqual(p0_arr.shape, (3,))
            self.assertEqual(r_arr.shape, (3,))
            self.assertEqual(u_arr.shape, (3,))
            for i, lon_i in enumerate(lons):
                self.assertAlmostEqual(
                    p0_arr.value[i],
                    models.itu837.rainfall_probability(51.5, lon_i).value,
                    places=10,
                )
                self.assertAlmostEqual(
                    r_arr.value[i],
                    models.itu837.rainfall_rate(51.5, lon_i, 0.1).value,
                    places=10,
                )
                self.assertAlmostEqual(
                    u_arr.value[i],
                    models.itu837.unavailability_from_rainfall_rate(51.5, lon_i, 10.0).value,
                    places=10,
                )

    def test_p837_5_matches_p837_6_annex1(self):
        # P.837-5 Annex 1 uses the exact same ERA-40 ESARAIN_*_v5 maps and Eqs. (1)-(2) as P.837-6
        coords = [(51.5, -0.14), (25.78, -80.22), (3.133, 101.7), (50.3, 150.5), (-33.86, 151.21)]
        probs = [0.001, 0.01, 0.1, 1.0, 2.0]

        models.itu837.change_version(6)
        p0_v6 = [models.itu837.rainfall_probability(lat, lon).value for lat, lon in coords]
        rp_v6 = [[models.itu837.rainfall_rate(lat, lon, p).value for p in probs] for lat, lon in coords]
        u_v6 = [models.itu837.unavailability_from_rainfall_rate(lat, lon, 15.0).value for lat, lon in coords]

        models.itu837.change_version(5)
        self.assertEqual(models.itu837.get_version(), 5)
        for idx, (lat, lon) in enumerate(coords):
            self.assertEqual(models.itu837.rainfall_probability(lat, lon).value, p0_v6[idx])
            self.assertEqual(models.itu837.unavailability_from_rainfall_rate(lat, lon, 15.0).value, u_v6[idx])
            for j, p in enumerate(probs):
                self.assertEqual(models.itu837.rainfall_rate(lat, lon, p).value, rp_v6[idx][j])

    def test_monthly_rainfall_837_8(self):
        models.itu837.change_version(8)

        # Weighted average of monthly P0ii equals annual P0
        days = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
        p0_months = models.itu837.monthly_rainfall_probability(51.5, -0.14, list(range(1, 13)))
        self.assertEqual(p0_months.unit, itur.u.pct)
        self.assertEqual(p0_months.shape, (12,))
        p0_ann = models.itu837.rainfall_probability(51.5, -0.14).value
        self.assertAlmostEqual(np.sum(days * p0_months.value) / 365.25, p0_ann, places=10)

        # Roundtrip monthly_rainfall_rate <-> monthly_unavailability_from_rainfall_rate
        for m in (1, 7):
            for p_in in (0.01, 0.1, 1.0):
                rp_m = models.itu837.monthly_rainfall_rate(51.5, -0.14, p_in, m)
                self.assertEqual(rp_m.unit, itur.u.mm / itur.u.hr)
                p_out = models.itu837.monthly_unavailability_from_rainfall_rate(51.5, -0.14, rp_m, m)
                self.assertEqual(p_out.unit, itur.u.pct)
                self.assertAlmostEqual(p_out.value, p_in, places=10)

        # Vectorized locations & 2D grids match scalar calls
        lats = np.array([[51.5, 25.78], [3.133, 28.717]])
        lons = np.array([[-0.14, -80.22], [101.7, 77.3]])
        r_2d = models.itu837.monthly_rainfall_rate(lats, lons, 0.1, 7)
        self.assertEqual(r_2d.shape, (2, 2))
        for r in range(2):
            for c in range(2):
                r_s = models.itu837.monthly_rainfall_rate(lats[r, c], lons[r, c], 0.1, 7)
                self.assertAlmostEqual(r_2d.value[r, c], r_s.value, places=10)

        # Quantity inputs
        rp_q = models.itu837.monthly_rainfall_rate(51.5 * itur.u.deg, -0.14 * itur.u.deg, 0.1 * itur.u.pct, 7)
        rp_f = models.itu837.monthly_rainfall_rate(51.5, -0.14, 0.1, 7)
        self.assertAlmostEqual(rp_q.value, rp_f.value, places=10)

        # Boundary & invalid inputs
        p0_jan = models.itu837.monthly_rainfall_probability(51.5, -0.14, 1).value
        self.assertEqual(models.itu837.monthly_rainfall_rate(51.5, -0.14, p0_jan, 1).value, 0.0)
        self.assertEqual(models.itu837.monthly_rainfall_rate(51.5, -0.14, p0_jan + 5.0, 1).value, 0.0)
        self.assertAlmostEqual(
            models.itu837.monthly_unavailability_from_rainfall_rate(51.5, -0.14, 0.0, 1).value, p0_jan, places=10
        )
        self.assertEqual(models.itu837.monthly_unavailability_from_rainfall_rate(51.5, -0.14, np.inf, 1).value, 0.0)
        self.assertTrue(np.isnan(models.itu837.monthly_rainfall_rate(51.5, -0.14, np.nan, 1).value))
        self.assertTrue(np.isnan(models.itu837.monthly_rainfall_rate(51.5, -0.14, 0.0, 1).value))
        self.assertTrue(np.isnan(models.itu837.monthly_rainfall_probability(90.5, 0.0, 1).value))
        self.assertTrue(np.isnan(models.itu837.monthly_rainfall_rate(90.5, 0.0, 0.1, 1).value))

        # Month validation
        for bad_m in (True, False, 1.5, "1"):
            with self.assertRaises(TypeError):
                models.itu837.monthly_rainfall_rate(51.5, -0.14, 0.1, bad_m)
        for oob_m in (0, 13, -1):
            with self.assertRaises(ValueError):
                models.itu837.monthly_rainfall_rate(51.5, -0.14, 0.1, oob_m)

        # Older versions raise NotImplementedError
        for old_v in (7, 6, 5):
            models.itu837.change_version(old_v)
            with self.assertRaises(NotImplementedError):
                models.itu837.monthly_rainfall_probability(51.5, -0.14, 1)
            with self.assertRaises(NotImplementedError):
                models.itu837.monthly_rainfall_rate(51.5, -0.14, 0.1, 1)
            with self.assertRaises(NotImplementedError):
                models.itu837.monthly_unavailability_from_rainfall_rate(51.5, -0.14, 10.0, 1)


class TestFunctionsRecommendation838(HermeticTestCase):
    MODEL_VERSIONS = {"itu838": 3}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2, 3]

    @staticmethod
    def test_all_functions_838():

        f = 29 * itur.u.GHz
        el = 32
        tau = 45
        R = 10 * itur.u.mm / itur.u.hr

        models.itu838.rain_specific_attenuation_coefficients(f, el, tau)
        models.itu838.rain_specific_attenuation_coefficients([f, f], [el, el], [tau, tau])
        models.itu838.rain_specific_attenuation_coefficients(f, [el, el], [tau, tau])

        models.itu838.rain_specific_attenuation(R, f, el, tau)
        models.itu838.rain_specific_attenuation(R, [f, f], el, [tau, tau])
        models.itu838.rain_specific_attenuation(R, [f, f], [el, el], [tau, tau])
        models.itu838.rain_specific_attenuation([R, R], [f, f], [el, el], [tau, tau])

    def test_838(self):
        for version in self.versions:
            models.itu838.change_version(version)
            self.test_all_functions_838()
            self.assertEqual(models.itu838.get_version(), version)

    def test_vectorization_matches_scalar_all_versions(self):
        freqs = [10.0, 14.25, 29.0]
        els = [15.0, 32.0, 60.0]
        taus = [0.0, 45.0, 90.0]
        rates = [5.0, 10.0, 50.0]

        for version in self.versions:
            models.itu838.change_version(version)

            # Length-2 arrays (previously silently corrupted k/alpha)
            k2, a2 = models.itu838.rain_specific_attenuation_coefficients(freqs[:2], els[:2], taus[:2])
            g2 = models.itu838.rain_specific_attenuation(rates[:2], freqs[:2], els[:2], taus[:2])
            self.assertEqual(g2.unit, itur.u.dB / itur.u.km)
            self.assertEqual(k2.shape, (2,))
            self.assertEqual(a2.shape, (2,))
            self.assertEqual(g2.shape, (2,))

            # Length-3 arrays (previously crashed with ValueError)
            k3, a3 = models.itu838.rain_specific_attenuation_coefficients(freqs, els, taus)
            g3 = models.itu838.rain_specific_attenuation(rates, freqs, els, taus)
            self.assertEqual(k3.shape, (3,))
            self.assertEqual(a3.shape, (3,))
            self.assertEqual(g3.shape, (3,))

            for i in range(3):
                ks, as_ = models.itu838.rain_specific_attenuation_coefficients(freqs[i], els[i], taus[i])
                gs = models.itu838.rain_specific_attenuation(rates[i], freqs[i], els[i], taus[i])
                self.assertAlmostEqual(k3[i], ks, places=12)
                self.assertAlmostEqual(a3[i], as_, places=12)
                self.assertAlmostEqual(g3.value[i], gs.value, places=12)
                if i < 2:
                    self.assertAlmostEqual(k2[i], ks, places=12)
                    self.assertAlmostEqual(a2[i], as_, places=12)
                    self.assertAlmostEqual(g2.value[i], gs.value, places=12)

    def test_2d_and_broadcasting(self):
        models.itu838.change_version(3)
        f_grid = np.array([[10.0, 20.0], [30.0, 40.0]])
        k_grid, a_grid = models.itu838.rain_specific_attenuation_coefficients(f_grid, 30.0, 45.0)
        self.assertEqual(k_grid.shape, (2, 2))
        self.assertEqual(a_grid.shape, (2, 2))
        g_grid = models.itu838.rain_specific_attenuation(25.0, f_grid, 30.0, 45.0)
        self.assertEqual(g_grid.shape, (2, 2))
        for r in range(2):
            for c in range(2):
                gs = models.itu838.rain_specific_attenuation(25.0, f_grid[r, c], 30.0, 45.0)
                self.assertAlmostEqual(g_grid.value[r, c], gs.value, places=12)

    def test_quantity_angle_and_frequency_inputs(self):
        models.itu838.change_version(3)
        g_ref = models.itu838.rain_specific_attenuation(25.0, 29.0, 32.0, 45.0)
        g_deg = models.itu838.rain_specific_attenuation(
            25.0 * itur.u.mm / itur.u.hr, 29000.0 * itur.u.MHz, 32.0 * itur.u.deg, 45.0 * itur.u.deg
        )
        g_rad = models.itu838.rain_specific_attenuation(
            25.0 * itur.u.mm / itur.u.hr, 29.0 * itur.u.GHz, np.deg2rad(32.0) * itur.u.rad, np.deg2rad(45.0) * itur.u.rad
        )
        self.assertAlmostEqual(g_deg.value, g_ref.value, places=12)
        self.assertAlmostEqual(g_rad.value, g_ref.value, places=12)

    def test_polarization_symmetry_and_v0_metadata(self):
        models.itu838.change_version(3)
        # Circular polarization at el=0 has k = (kH + kV) / 2
        kH, _ = models.itu838.rain_specific_attenuation_coefficients(20, 0, 0)
        kV, _ = models.itu838.rain_specific_attenuation_coefficients(20, 0, 90)
        kC, _ = models.itu838.rain_specific_attenuation_coefficients(20, 0, 45)
        self.assertAlmostEqual(kC, 0.5 * (kH + kV), places=12)

        # Zenith path (el=90) is independent of tilt angle tau
        k_z0, a_z0 = models.itu838.rain_specific_attenuation_coefficients(20, 90, 0)
        k_z90, a_z90 = models.itu838.rain_specific_attenuation_coefficients(20, 90, 90)
        self.assertAlmostEqual(k_z0, k_z90, places=12)
        self.assertAlmostEqual(a_z0, a_z90, places=12)

        # P.838-0 approval month is March (3)
        self.assertEqual(models.itu838._ITU838_0_().month, 3)

    def test_domain_validation_and_warnings_838(self):
        for version in self.versions:
            models.itu838.change_version(version)
            # Non-positive or non-finite frequency returns NaN cleanly
            for bad_f in (0.0, -5.0, np.nan, np.inf):
                k, alpha = models.itu838.rain_specific_attenuation_coefficients(bad_f, 30.0, 45.0)
                self.assertTrue(np.isnan(k))
                self.assertTrue(np.isnan(alpha))
                g = models.itu838.rain_specific_attenuation(10.0, bad_f, 30.0, 45.0)
                self.assertTrue(np.isnan(g.value))
                g0 = models.itu838.rain_specific_attenuation(0.0, bad_f, 30.0, 45.0)
                self.assertTrue(np.isnan(g0.value))

            # R == 0 -> 0.0; R < 0 or non-finite R -> NaN
            self.assertEqual(
                models.itu838.rain_specific_attenuation(0.0, 20.0, 30.0, 45.0).value,
                0.0,
            )
            for bad_r in (-1.0, np.nan, np.inf):
                self.assertTrue(np.isnan(models.itu838.rain_specific_attenuation(bad_r, 20.0, 30.0, 45.0).value))

            # Out-of-range frequency warns (f < 1 GHz or f > f_max)
            f_over = 1200.0 if version >= 2 else 500.0
            for f_oor in (0.5, f_over):
                with warnings.catch_warnings(record=True) as w:
                    warnings.simplefilter("always")
                    models.itu838.rain_specific_attenuation_coefficients(f_oor, 30.0, 45.0)
                    self.assertGreaterEqual(len(w), 1)

            # Mixed valid/invalid array preserves valid entries and NaNs invalid
            g_arr = models.itu838.rain_specific_attenuation([0.0, 10.0, -5.0], [20.0, -1.0, 20.0], 30.0, 45.0)
            self.assertEqual(g_arr.value[0], 0.0)
            self.assertTrue(np.isnan(g_arr.value[1]))
            self.assertTrue(np.isnan(g_arr.value[2]))


class TestFunctionsRecommendation839(HermeticTestCase):
    MODEL_VERSIONS = {"itu839": 4}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2, 3, 4]

    @staticmethod
    def test_all_functions_839():
        lat = 51
        lon = -63

        models.itu839.isoterm_0(lat, lon)
        models.itu839.isoterm_0([lat, lat], [lon, lon])

        models.itu839.rain_height(lat, lon)
        models.itu839.rain_height([lat, lat], [lon, lon])

    def test_839(self):

        for version in self.versions:
            models.itu839.change_version(version)
            self.test_all_functions_839()
            self.assertEqual(models.itu839.get_version(), version)

    def test_v0_analytical_and_diff_from_v1_v2(self):
        # P.839-0 metadata (CCIR Rec. 839, 1992-03)
        models.itu839.change_version(0)
        self.assertEqual(models.itu839.get_version(), 0)
        inst = getattr(models.itu839, "__model").instance
        self.assertEqual(inst.year, 1992)
        self.assertEqual(inst.month, 3)
        self.assertEqual(inst.link, "https://www.itu.int/rec/R-REC-P.839-0-199203-S/en")

        # Analytical verification of all 5 piecewise branches and inclusive breakpoints
        expected_by_lat = {
            90.0: 5.0 - 0.075 * (90.0 - 23.0),
            70.0: 5.0 - 0.075 * (70.0 - 23.0),
            51.5: 5.0 - 0.075 * (51.5 - 23.0),
            42.36: 5.0 - 0.075 * (42.36 - 23.0),
            35.0: 5.0 - 0.075 * (35.0 - 23.0),
            23.0: 5.0,
            10.0: 5.0,
            0.0: 5.0,
            -10.0: 5.0,
            -21.0: 5.0,
            -46.0: 5.0 + 0.1 * (-46.0 + 21.0),
            -71.0: 0.0,
            -80.0: 0.0,
            -90.0: 0.0,
        }
        lons = np.array([-180.0, -71.05, -0.14, 0.0, 10.0, 59.99, 60.0, 100.0, 180.0, 359.9])
        for lat_val, expected in expected_by_lat.items():
            h0_row = models.itu839.isoterm_0(lat_val, lons)
            hr_row = models.itu839.rain_height(lat_val, lons)
            # Complete longitude invariance and rain_height == isoterm_0 everywhere
            np.testing.assert_allclose(h0_row.value, expected, rtol=0, atol=1e-12)
            np.testing.assert_allclose(hr_row.value, expected, rtol=0, atol=1e-12)

        # Explicit contrast with P.839-1 / P.839-2: NO NA/Europe regional override
        # For 35 <= lat <= 70 west of 60 E, v0 exceeds v1/v2 by exactly 0.9 km
        for lat_val, lon_val in ((42.36, -71.05), (51.5, -0.14), (35.0, 10.0), (70.0, 10.0)):
            models.itu839.change_version(0)
            hr_v0 = models.itu839.rain_height(lat_val, lon_val).value
            models.itu839.change_version(1)
            hr_v1 = models.itu839.rain_height(lat_val, lon_val).value
            self.assertAlmostEqual(hr_v0 - hr_v1, 0.9, places=12)

        models.itu839.change_version(0)
        # Out-of-bounds |lat| > 90 -> NaN
        self.assertTrue(np.isnan(models.itu839.isoterm_0(95.0, 0.0).value))
        self.assertTrue(np.isnan(models.itu839.rain_height(-95.0, 0.0).value))

        # Quantity inputs (u.deg and u.rad) and scalar+array broadcasting
        hr_deg = models.itu839.rain_height(42.36 * itur.u.deg, -71.05 * itur.u.deg)
        hr_rad = models.itu839.rain_height(np.deg2rad(42.36) * itur.u.rad, np.deg2rad(-71.05) * itur.u.rad)
        self.assertEqual(hr_deg.unit, u.km)
        self.assertAlmostEqual(hr_rad.value, hr_deg.value, places=12)
        hr_mix = models.itu839.rain_height(np.array([-80.0, 0.0, 45.0]), -71.05)
        self.assertEqual(hr_mix.shape, (3,))
        np.testing.assert_allclose(hr_mix.value, [0.0, 5.0, 5.0 - 0.075 * 22.0], rtol=0, atol=1e-12)

    def test_v1_analytical_and_parity_with_v2(self):
        # P.839-1 metadata and mathematical parity with P.839-2
        lats = np.array([-85.0, -71.0, -50.0, -21.0, 0.0, 23.0, 35.0, 42.36, 51.5, 70.0, 75.0, 90.0])
        lons = np.array([-120.0, -71.05, -0.14, 0.0, 10.0, 59.99, 60.0, 100.0, 180.0, 290.0])
        lat_grid, lon_grid = np.meshgrid(lats, lons, indexing="ij")

        models.itu839.change_version(2)
        h0_v2 = models.itu839.isoterm_0(lat_grid, lon_grid)
        hr_v2 = models.itu839.rain_height(lat_grid, lon_grid)

        models.itu839.change_version(1)
        self.assertEqual(models.itu839.get_version(), 1)
        inst = getattr(models.itu839, "__model").instance
        self.assertEqual(inst.year, 1997)
        self.assertEqual(inst.month, 8)
        self.assertEqual(inst.link, "https://www.itu.int/rec/R-REC-P.839-1-199708-S/en")

        h0_v1 = models.itu839.isoterm_0(lat_grid, lon_grid)
        hr_v1 = models.itu839.rain_height(lat_grid, lon_grid)
        np.testing.assert_allclose(h0_v1.value, h0_v2.value, rtol=0, atol=1e-15)
        np.testing.assert_allclose(hr_v1.value, hr_v2.value, rtol=0, atol=1e-15)

        # Analytical spot checks: Recommends 1 (h0), Recommends 2 (NA/Europe west of 60 E), Recommends 3 (elsewhere)
        self.assertAlmostEqual(models.itu839.isoterm_0(45.0, 100.0).value, 5.0 - 0.075 * 22.0, places=12)
        for lat_ep in (-21.0, 0.0, 23.0):
            self.assertEqual(models.itu839.isoterm_0(lat_ep, 10.0).value, 5.0)
        self.assertAlmostEqual(models.itu839.isoterm_0(-46.0, 10.0).value, 2.5, places=12)
        self.assertEqual(models.itu839.isoterm_0(-71.0, 10.0).value, 0.0)
        self.assertEqual(models.itu839.isoterm_0(-80.0, 10.0).value, 0.0)

        # Regional h_FR override for 35 <= lat <= 70 west of 60 E
        self.assertAlmostEqual(models.itu839.rain_height(42.36, -71.05).value, 3.2 - 0.075 * (42.36 - 35.0), places=12)
        self.assertAlmostEqual(models.itu839.rain_height(51.5, -0.14).value, 3.2 - 0.075 * (51.5 - 35.0), places=12)
        self.assertAlmostEqual(models.itu839.rain_height(35.0, 10.0).value, 3.2, places=12)
        self.assertAlmostEqual(models.itu839.rain_height(70.0, 10.0).value, 3.2 - 0.075 * 35.0, places=12)
        # Prime meridian continuity and east of 60 E fallback to h0
        self.assertAlmostEqual(
            models.itu839.rain_height(45.0, -1e-6).value, models.itu839.rain_height(45.0, 1e-6).value, places=12
        )
        self.assertAlmostEqual(models.itu839.rain_height(45.0, 60.0).value, 5.0 - 0.075 * 22.0, places=12)
        self.assertAlmostEqual(models.itu839.rain_height(45.0, 100.0).value, 5.0 - 0.075 * 22.0, places=12)
        # Out-of-bounds |lat| > 90 -> NaN
        self.assertTrue(np.isnan(models.itu839.isoterm_0(95.0, 0.0).value))
        self.assertTrue(np.isnan(models.itu839.rain_height(-95.0, 0.0).value))

        # Quantity inputs (u.deg and u.rad) and scalar+array broadcasting
        hr_deg = models.itu839.rain_height(42.36 * itur.u.deg, -71.05 * itur.u.deg)
        hr_rad = models.itu839.rain_height(np.deg2rad(42.36) * itur.u.rad, np.deg2rad(-71.05) * itur.u.rad)
        self.assertEqual(hr_deg.unit, u.km)
        self.assertAlmostEqual(hr_rad.value, hr_deg.value, places=12)
        hr_mix = models.itu839.rain_height(45.0, np.array([10.0, 100.0]))
        self.assertEqual(hr_mix.shape, (2,))
        self.assertAlmostEqual(hr_mix.value[0], 3.2 - 0.075 * 10.0, places=12)
        self.assertAlmostEqual(hr_mix.value[1], 5.0 - 0.075 * 22.0, places=12)

    def test_v2_endpoints_western_hemisphere_and_quantity_broadcast(self):
        models.itu839.change_version(2)
        # Inclusive endpoints lat in {-21, 0, 23} must return 5.0 km (not 0.0 km)
        for lat_ep in (-21.0, 0.0, 23.0):
            self.assertEqual(models.itu839.isoterm_0(lat_ep, 10.0).value, 5.0)

        # Western Hemisphere (Boston, London) & lat in {35, 70} use NA/Europe formula
        self.assertAlmostEqual(models.itu839.rain_height(42.36, -71.05).value, 3.2 - 0.075 * (42.36 - 35.0), places=10)
        self.assertAlmostEqual(models.itu839.rain_height(51.5, -0.14).value, 3.2 - 0.075 * (51.5 - 35.0), places=10)
        self.assertAlmostEqual(models.itu839.rain_height(35.0, 10.0).value, 3.2, places=10)
        self.assertAlmostEqual(models.itu839.rain_height(70.0, 10.0).value, 3.2 - 0.075 * 35.0, places=10)
        # Prime meridian continuity (lon=-1e-6 vs lon=+1e-6)
        self.assertAlmostEqual(
            models.itu839.rain_height(45.0, -1e-6).value, models.itu839.rain_height(45.0, 1e-6).value, places=10
        )
        # Out-of-bounds |lat| > 90 -> NaN
        self.assertTrue(np.isnan(models.itu839.isoterm_0(95.0, 0.0).value))

        # Quantity lat/lon (u.deg and u.rad) & mixed scalar+array broadcasting (v4)
        models.itu839.change_version(4)
        h0_ref = models.itu839.isoterm_0(41.9, 12.49)
        h0_deg = models.itu839.isoterm_0(41.9 * itur.u.deg, 12.49 * itur.u.deg)
        h0_rad = models.itu839.isoterm_0(np.deg2rad(41.9) * itur.u.rad, np.deg2rad(12.49) * itur.u.rad)
        self.assertAlmostEqual(h0_deg.value, h0_ref.value, places=10)
        self.assertAlmostEqual(h0_rad.value, h0_ref.value, places=10)

        h0_mix = models.itu839.isoterm_0(41.9, np.array([12.49, 20.0]))
        hr_mix = models.itu839.rain_height(41.9, np.array([12.49, 20.0]))
        self.assertEqual(h0_mix.shape, (2,))
        self.assertEqual(hr_mix.shape, (2,))
        self.assertAlmostEqual(h0_mix.value[0], h0_ref.value, places=10)
        np.testing.assert_allclose(hr_mix.value, h0_mix.value + 0.36, rtol=1e-12)


class TestFunctionsRecommendation840(HermeticTestCase):
    MODEL_VERSIONS = {"itu840": 9}

    def setUp(self):
        super().setUp()
        self.versions = [4, 5, 6, 7, 8, 9]

    @staticmethod
    def test_all_functions_840():

        T = 15 * itur.u.deg_C
        f = 29 * itur.u.GHz
        el = 32
        p = 0.51
        lat = 51
        lon = -54

        models.itu840.specific_attenuation_coefficients(f, T)
        models.itu840.specific_attenuation_coefficients([f, f], [T, T])
        models.itu840.specific_attenuation_coefficients(f, [T, T])

        models.itu840.columnar_content_reduced_liquid(lat, lon, p)
        models.itu840.columnar_content_reduced_liquid([lat, lat], [lon, lon], p)
        models.itu840.columnar_content_reduced_liquid([lat, lat], [lon, lon], [p, p])

        models.itu840.cloud_attenuation(lat, lon, el, f, p)
        models.itu840.cloud_attenuation([lat, lat], [lon, lon], [el, el], [f, f], [p, p])
        models.itu840.cloud_attenuation([lat, lat], [lon, lon], el, [f, f], [p, p])
        models.itu840.cloud_attenuation([lat, lat], [lon, lon], el, f, [p, p])

        models.itu840.cloud_attenuation_lognormal(lat, lon, el, f, p)
        models.itu840.lognormal_approximation_coefficient(lat, lon)
        models.itu840.lognormal_approximation_coefficient([lat, lat], [lon, lon])

    def test_840(self):

        for version in self.versions:
            models.itu840.change_version(version)
            self.test_all_functions_840()
            self.assertEqual(models.itu840.get_version(), version)

    def test_scalar_and_quantity_lred(self):
        models.itu840.change_version(9)
        A_scalar = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=0.5)
        A_qty = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=0.5 * itur.u.kg / itur.u.m**2)
        self.assertEqual(A_scalar.shape, ())
        self.assertGreater(A_scalar.value, 0.0)
        self.assertAlmostEqual(A_scalar.value, A_qty.value, places=12)

        # Negative Lred clamps cleanly to 0 dB even for scalar input
        A_neg = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=-0.1)
        self.assertEqual(A_neg.value, 0.0)

    def test_lognormal_four_corner_pl_threshold_and_versions(self):
        # P.840-9 §3.3 NOTE: (-70.125, 92.875) has interpolated PL > 0.02 but
        # one of the four surrounding 0.25 deg grid corners has PL <= 0.02,
        # so Ac must be 0 dB.
        models.itu840.change_version(9)
        A_boundary = models.itu840.cloud_attenuation_lognormal(-70.125, 92.875, 30.0, 20.0, 0.01)
        self.assertEqual(A_boundary.value, 0.0)

        # Normal location returns positive attenuation on both v9 and v8
        for version in (8, 9):
            models.itu840.change_version(version)
            A_ok = models.itu840.cloud_attenuation_lognormal(40.4, -3.7, 30.0, 20.0, 1.0)
            self.assertGreater(A_ok.value, 0.0)

    def test_probability_frequency_bounds_and_quantities(self):
        import warnings

        # p > max(available_p) warns without raising IndexError (v8 and v9)
        for version, p_hi in ((8, 99.5), (9, 101.0)):
            models.itu840.change_version(version)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                val = models.itu840.columnar_content_reduced_liquid(40.4, -3.7, p_hi)
            self.assertTrue(np.isfinite(val.value))
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))

        # p <= 0 returns NaN
        models.itu840.change_version(9)
        self.assertTrue(np.isnan(models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 0.0).value))

        # Quantity p and lat/lon match plain numbers
        L_num = models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 1.0)
        L_qty = models.itu840.columnar_content_reduced_liquid(40.4 * itur.u.deg, -3.7 * itur.u.deg, 1.0 * itur.u.percent)
        self.assertAlmostEqual(L_num.value, L_qty.value, places=12)

        # f <= 0 raises ValueError; f > 200 GHz warns in P.840-9 KL(f)
        with self.assertRaises(ValueError):
            models.itu840.specific_attenuation_coefficients(0.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 0.0, 1.0)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 250.0, 1.0)
        self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))

    def test_v4_v8_arctic_nans_lognormal_bounds_and_lred_clamp(self):
        # v4-v8 North Polar cap (87.75..90 deg) must be finite (no row-1 NaN poisoning)
        for ver in (4, 5, 6, 7, 8):
            models.itu840.change_version(ver)
            for lat_test in (90.0, 88.875, 87.75):
                val = models.itu840.columnar_content_reduced_liquid(lat_test, 100.0, 1.0)
                self.assertTrue(np.isfinite(val.value))
                self.assertGreaterEqual(val.value, 0.0)

        # v8 lognormal p >= 100% must return 0.0 dB even on pclw > 100% cells
        models.itu840.change_version(8)
        self.assertEqual(models.itu840.cloud_attenuation_lognormal(-3.375, 137.25, 30.0, 30.0, 100.0).value, 0.0)

        # v9 lognormal invalid inputs -> NaN (not 20.96 dB or 0.0 dB)
        models.itu840.change_version(9)
        for bad_args in [
            (40.4, -3.7, 30.0, 20.0, 0.0),
            (40.4, -3.7, 30.0, 20.0, -1.0),
            (40.4, -3.7, 30.0, 20.0, np.nan),
            (95.0, 0.0, 30.0, 20.0, 1.0),
        ]:
            self.assertTrue(np.isnan(models.itu840.cloud_attenuation_lognormal(*bad_args).value))

        # Exact 4-corner PL <= 0.02 check even 2.5e-7 deg from valid corner
        a_near = models.itu840.cloud_attenuation_lognormal(-89.75 + 2.5e-7, 101.0 + 2.5e-7, 30.0, 20.0, 0.01)
        self.assertEqual(a_near.value, 0.0)

        # Extrapolated Lred above max(available_p) must never be negative
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            l_ext = models.itu840.columnar_content_reduced_liquid(-2.25, 280.75, 101.0)
            self.assertEqual(l_ext.value, 0.0)

        # el <= 0 returns NaN with RuntimeWarning
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            a_el0 = models.itu840.cloud_attenuation(40.4, -3.7, 0.0, 20.0, 1.0)
            a_elneg = models.itu840.cloud_attenuation_lognormal(40.4, -3.7, -10.0, 20.0, 1.0)
            self.assertTrue(np.isnan(a_el0.value))
            self.assertTrue(np.isnan(a_elneg.value))
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))

    def test_broadcasting_and_prepare_output_array(self):
        models.itu840.change_version(9)
        lons = np.array([-0.14, 12.49])
        lats = np.array([51.5, 41.9])
        # Scalar + 1D, 1D + scalar, and 2D outer-grid broadcasting across P.840
        for fn, args in (
            (models.itu840.columnar_content_reduced_liquid, (1.0,)),
            (models.itu840.cloud_attenuation, (30.0, 20.0, 1.0)),
            (models.itu840.cloud_attenuation_lognormal, (30.0, 20.0, 1.0)),
        ):
            r_s1 = fn(51.5, lons, *args)
            r_1s = fn(lats, -0.14, *args)
            r_2d = fn(lats[:, None], lons[None, :], *args)
            self.assertEqual(r_s1.shape, (2,))
            self.assertEqual(r_1s.shape, (2,))
            self.assertEqual(r_2d.shape, (2, 2))
            self.assertAlmostEqual(r_2d.value[0, 1], fn(51.5, 12.49, *args).value, places=10)
            self.assertAlmostEqual(r_2d.value[1, 0], fn(41.9, -0.14, *args).value, places=10)

        m, s, p_clw = models.itu840.lognormal_approximation_coefficient(51.5, lons)
        self.assertEqual(m.shape, (2,))
        self.assertEqual(s.shape, (2,))
        self.assertEqual(p_clw.shape, (2,))

        # atmospheric_attenuation_slant_path broadcasts mixed scalar/array coords
        self.set_model_versions({"itu530": 17, **SLANT_PATH_VERSIONS})
        a_tot = itur.atmospheric_attenuation_slant_path(51.5, lons, 20.0, 30.0, 1.0, 1.0)
        self.assertEqual(a_tot.shape, (2,))
        self.assertAlmostEqual(
            a_tot.value[0],
            itur.atmospheric_attenuation_slant_path(51.5, -0.14, 20.0, 30.0, 1.0, 1.0).value,
            places=10,
        )

        # prepare_output_array handles numpy scalars, 1-element arrays/lists,
        # and (1, N) arrays without TypeError or ValueError
        self.assertEqual(itur.utils.prepare_output_array(np.float64(3.5), np.ndarray), 3.5)
        self.assertEqual(itur.utils.prepare_output_array(np.float64(3.5), list), [3.5])
        arr_1x2 = itur.utils.prepare_output_array(np.array([[1.0, 2.0]]), float)
        self.assertEqual(arr_1x2.shape, (2,))
        # 1-element ndarray through P.530 no longer raises TypeError
        r_530 = models.itu530.rain_attenuation(np.array([51.5]), np.array([-0.14]), 5.0, 20.0, 0.0, 0.01)
        self.assertTrue(np.isfinite(r_530.value))

    def test_double_debye_epsilon0_v1_v5_vs_v6_v9(self):
        # P.840-1 through P.840-5 Eq. (6) specify eps0 = 77.6 + 103.3*(theta - 1);
        # P.840-6 through P.840-9 updated this to 77.66 + 103.3*(theta - 1).
        def kl_v1_v5_ref(f_ghz, t_c):
            theta = 300.0 / (t_c + 273.15)
            eps0 = 77.6 + 103.3 * (theta - 1.0)
            eps1, eps2 = 5.48, 3.51
            fp = 20.09 - 142.0 * (theta - 1.0) + 294.0 * (theta - 1.0) ** 2
            fs = 590.0 - 1500.0 * (theta - 1.0)
            eps_p = (eps0 - eps1) / (1.0 + (f_ghz / fp) ** 2) + (eps1 - eps2) / (1.0 + (f_ghz / fs) ** 2) + eps2
            eps_pp = f_ghz * (eps0 - eps1) / (fp * (1.0 + (f_ghz / fp) ** 2)) + f_ghz * (eps1 - eps2) / (
                fs * (1.0 + (f_ghz / fs) ** 2)
            )
            eta = (2.0 + eps_p) / eps_pp
            return (0.819 * f_ghz) / (eps_pp * (1.0 + eta**2))

        def kl_v6_ref(f_ghz, t_c):
            theta = 300.0 / (t_c + 273.15)
            eps0 = 77.66 + 103.3 * (theta - 1.0)
            eps1 = 0.0671 * eps0
            eps2 = 3.52
            fp = 20.20 - 146.0 * (theta - 1.0) + 316.0 * (theta - 1.0) ** 2
            fs = 39.8 * fp
            eps_p = (eps0 - eps1) / (1.0 + (f_ghz / fp) ** 2) + (eps1 - eps2) / (1.0 + (f_ghz / fs) ** 2) + eps2
            eps_pp = f_ghz * (eps0 - eps1) / (fp * (1.0 + (f_ghz / fp) ** 2)) + f_ghz * (eps1 - eps2) / (
                fs * (1.0 + (f_ghz / fs) ** 2)
            )
            eta = (2.0 + eps_p) / eps_pp
            return (0.819 * f_ghz) / (eps_pp * (1.0 + eta**2))

        freqs = [5.0, 10.0, 20.0, 30.0, 50.0, 100.0, 200.0]
        temps = [-8.0, 0.0, 10.0, 20.0]
        for ver in (1, 2, 3, 4, 5):
            models.itu840.change_version(ver)
            for f_ghz in freqs:
                for t_c in temps:
                    val = float(models.itu840.specific_attenuation_coefficients(f_ghz, t_c))
                    self.assertAlmostEqual(val, kl_v1_v5_ref(f_ghz, t_c), places=12)

        for ver in (6, 7, 8, 9):
            models.itu840.change_version(ver)
            for f_ghz in freqs:
                for t_c in temps:
                    val = float(models.itu840.specific_attenuation_coefficients(f_ghz, t_c))
                    self.assertAlmostEqual(val, kl_v6_ref(f_ghz, t_c), places=12)

        models.itu840.change_version(4)
        kl_4 = float(models.itu840.specific_attenuation_coefficients(20.0, 0.0))
        models.itu840.change_version(6)
        kl_6 = float(models.itu840.specific_attenuation_coefficients(20.0, 0.0))
        self.assertNotAlmostEqual(kl_4, kl_6, places=4)

    def test_version_3(self):
        import warnings

        models.itu840.change_version(3)
        self.assertEqual(models.itu840.get_version(), 3)

        # Specific attenuation coefficient matches P.840-3 Eqs. (2)-(11) (eps0 = 77.6)
        kl_20 = float(models.itu840.specific_attenuation_coefficients(20.0 * itur.u.GHz, 0.0 * itur.u.deg_C))
        self.assertAlmostEqual(kl_20, 0.3601311779092996, places=12)
        kl_arr = models.itu840.specific_attenuation_coefficients([10.0, 20.0], [0.0, 10.0])
        self.assertEqual(kl_arr.shape, (2,))
        with self.assertRaises(ValueError):
            models.itu840.specific_attenuation_coefficients(0.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu840.specific_attenuation_coefficients(1001.0, 0.0)

        # Cloud attenuation works with user-supplied Lred (scalar, Quantity, array, negative clamp)
        A_scalar = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=0.5)
        A_qty = models.itu840.cloud_attenuation(
            40.4 * itur.u.deg, -3.7 * itur.u.deg, 30.0 * itur.u.deg, 20.0 * itur.u.GHz, 1.0, Lred=0.5 * itur.u.kg / itur.u.m**2
        )
        expected = 0.5 * kl_20 / np.sin(np.deg2rad(30.0))
        self.assertAlmostEqual(A_scalar.value, expected, places=10)
        self.assertAlmostEqual(A_qty.value, expected, places=10)
        self.assertEqual(models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=-0.2).value, 0.0)

        A_vec = models.itu840.cloud_attenuation(
            [40.4, 51.5], [-3.7, -0.14], [30.0, 60.0], [20.0, 30.0], 1.0, Lred=np.array([0.5, 1.0])
        )
        self.assertEqual(A_vec.shape, (2,))
        self.assertAlmostEqual(A_vec.value[0], expected, places=10)

        # Elevation <= 0 returns NaN with RuntimeWarning; f <= 0 raises ValueError
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            A_el0 = models.itu840.cloud_attenuation(40.4, -3.7, 0.0, 20.0, 1.0, Lred=0.5)
            self.assertTrue(np.isnan(A_el0.value))
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))
        with self.assertRaises(ValueError):
            models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 0.0, 1.0, Lred=0.5)

        # Digital maps (WREDPxx.TXT) are unavailable and log-normal approximation did not exist in P.840-3
        with self.assertRaisesRegex(NotImplementedError, "P.840-3"):
            models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 1.0)
        with self.assertRaisesRegex(NotImplementedError, "P.840-3"):
            models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 0.0)
        with self.assertRaisesRegex(NotImplementedError, "P.840-3"):
            models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0)
        with self.assertRaises(NotImplementedError):
            models.itu840.lognormal_approximation_coefficient(40.4, -3.7)
        with self.assertRaises(NotImplementedError):
            models.itu840.cloud_attenuation_lognormal(40.4, -3.7, 30.0, 20.0, 1.0)

    def test_version_2(self):
        models.itu840.change_version(3)
        kl_3 = float(models.itu840.specific_attenuation_coefficients(30.0, 0.0))
        A_3 = models.itu840.cloud_attenuation(40.4, -3.7, 45.0, 30.0, 1.0, Lred=0.8)

        models.itu840.change_version(2)
        self.assertEqual(models.itu840.get_version(), 2)

        # Exact parity with P.840-3 on Kl(f, T) and cloud_attenuation with user-supplied Lred
        kl_2 = float(models.itu840.specific_attenuation_coefficients(30.0, 0.0))
        A_2 = models.itu840.cloud_attenuation(40.4, -3.7, 45.0, 30.0, 1.0, Lred=0.8)
        self.assertAlmostEqual(kl_2, kl_3, places=12)
        self.assertAlmostEqual(A_2.value, A_3.value, places=12)

        A_qty = models.itu840.cloud_attenuation(
            40.4 * itur.u.deg,
            -3.7 * itur.u.deg,
            45.0 * itur.u.deg,
            30.0 * itur.u.GHz,
            1.0,
            Lred=0.8 * itur.u.kg / itur.u.m**2,
        )
        self.assertAlmostEqual(A_qty.value, A_3.value, places=12)

        # Digital maps (WREDPxx.TXT) are unavailable and log-normal approximation did not exist in P.840-2
        with self.assertRaisesRegex(NotImplementedError, "P.840-2"):
            models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 1.0)
        with self.assertRaisesRegex(NotImplementedError, "P.840-2"):
            models.itu840.cloud_attenuation(40.4, -3.7, 45.0, 30.0, 1.0)
        with self.assertRaises(NotImplementedError):
            models.itu840.lognormal_approximation_coefficient(40.4, -3.7)
        with self.assertRaises(NotImplementedError):
            models.itu840.cloud_attenuation_lognormal(40.4, -3.7, 45.0, 30.0, 1.0)

    def test_version_1(self):
        import warnings

        models.itu840.change_version(1)
        self.assertEqual(models.itu840.get_version(), 1)

        # ITU-R PN.840-1 §3 default columnar liquid water Wt = 0.5 kg/m^2
        L_scalar = models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 1.0)
        self.assertEqual(L_scalar.shape, ())
        self.assertEqual(L_scalar.unit, itur.u.kg / itur.u.m**2)
        self.assertAlmostEqual(L_scalar.value, 0.5, places=12)

        L_qty = models.itu840.columnar_content_reduced_liquid(40.4 * itur.u.deg, -3.7 * itur.u.deg, 1.0 * itur.u.percent)
        self.assertAlmostEqual(L_qty.value, 0.5, places=12)

        # Broadcasting shapes match P.840-4..9 conventions
        lats = np.array([51.5, 41.9])
        lons = np.array([-0.14, 12.49])
        self.assertEqual(models.itu840.columnar_content_reduced_liquid(51.5, lons, 1.0).shape, (2,))
        self.assertEqual(models.itu840.columnar_content_reduced_liquid(lats, -0.14, 1.0).shape, (2,))
        self.assertEqual(models.itu840.columnar_content_reduced_liquid(lats[:, None], lons[None, :], 1.0).shape, (2, 2))
        self.assertEqual(models.itu840.columnar_content_reduced_liquid(lats, lons, [1.0, 5.0]).shape, (2, 2))
        np.testing.assert_allclose(models.itu840.columnar_content_reduced_liquid(lats, lons, [1.0, 5.0]).value, 0.5)

        # Invalid probability or coordinates return NaN
        self.assertTrue(np.isnan(models.itu840.columnar_content_reduced_liquid(40.4, -3.7, 0.0).value))
        self.assertTrue(np.isnan(models.itu840.columnar_content_reduced_liquid(40.4, -3.7, -1.0).value))
        self.assertTrue(np.isnan(models.itu840.columnar_content_reduced_liquid(40.4, -3.7, np.nan).value))
        self.assertTrue(np.isnan(models.itu840.columnar_content_reduced_liquid(95.0, -3.7, 1.0).value))

        # Cloud attenuation default Lred=None uses Wt = 0.5 kg/m^2 and matches explicit Lred=0.5
        kl_20 = float(models.itu840.specific_attenuation_coefficients(20.0, 0.0))
        expected = 0.5 * kl_20 / np.sin(np.deg2rad(30.0))
        A_default = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0)
        A_explicit = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=0.5)
        A_custom = models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=1.2 * itur.u.kg / itur.u.m**2)
        self.assertAlmostEqual(A_default.value, expected, places=12)
        self.assertAlmostEqual(A_explicit.value, expected, places=12)
        self.assertAlmostEqual(A_custom.value, 1.2 * kl_20 / np.sin(np.deg2rad(30.0)), places=12)

        # Array broadcasting for cloud_attenuation with default Wt=0.5
        A_2d = models.itu840.cloud_attenuation(lats[:, None], lons[None, :], 30.0, 20.0, 1.0)
        self.assertEqual(A_2d.shape, (2, 2))
        np.testing.assert_allclose(A_2d.value, expected, rtol=1e-12)
        A_vec_p = models.itu840.cloud_attenuation(lats, lons, [30.0, 30.0], [20.0, 20.0], [1.0, 5.0])
        self.assertEqual(A_vec_p.shape, (2, 2))
        np.testing.assert_allclose(A_vec_p.value, expected, rtol=1e-12)

        # Negative Lred clamps to 0; el <= 0 -> NaN with warning; f <= 0 -> ValueError
        self.assertEqual(models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 20.0, 1.0, Lred=-0.1).value, 0.0)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            A_el0 = models.itu840.cloud_attenuation(40.4, -3.7, 0.0, 20.0, 1.0)
            self.assertTrue(np.isnan(A_el0.value))
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))
        with self.assertRaises(ValueError):
            models.itu840.cloud_attenuation(40.4, -3.7, 30.0, 0.0, 1.0)

        # Log-normal approximation was introduced in P.840-4
        with self.assertRaises(NotImplementedError):
            models.itu840.lognormal_approximation_coefficient(40.4, -3.7)
        with self.assertRaises(NotImplementedError):
            models.itu840.cloud_attenuation_lognormal(40.4, -3.7, 30.0, 20.0, 1.0)

        # End-to-end slant path calculation works with P.840-1 active
        self.set_model_versions({**SLANT_PATH_VERSIONS, "itu840": 1})
        a_tot = itur.atmospheric_attenuation_slant_path(40.4, -3.7, 20.0, 30.0, 1.0, 1.0)
        self.assertTrue(np.isfinite(a_tot.value))
        self.assertGreater(a_tot.value, 0.0)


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


class TestFunctionsRecommendation1511(HermeticTestCase):
    MODEL_VERSIONS = {"itu1511": 3}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2, 3]

    @staticmethod
    def test_all_functions_1511():
        lat = 51
        lon = -63

        models.itu1511.topographic_altitude(lat, lon)
        models.itu1511.topographic_altitude([lat, lat], [lon, lon])
        if models.itu1511.get_version() >= 2:
            models.itu1511.wgs84_geoid_undulation(lat, lon)
            models.itu1511.wgs84_geoid_undulation([lat, lat], [lon, lon])

    def test_1511(self):

        for version in self.versions:
            models.itu1511.change_version(version)
            self.test_all_functions_1511()
            self.assertEqual(models.itu1511.get_version(), version)

    def test_below_sea_level_and_ocean_not_clamped(self):
        models.itu1511.change_version(3)
        # Dead Sea (31.5, 35.5) is ~-0.451 km (previously clamped to 1e-9 km)
        h_dead_sea = models.itu1511.topographic_altitude(31.5, 35.5)
        self.assertEqual(h_dead_sea.unit, itur.u.km)
        self.assertLess(h_dead_sea.value, -0.3)
        self.assertAlmostEqual(h_dead_sea.value, -0.451047, places=4)

        # Open ocean is exactly 0.0 km (not 1e-9 km)
        h_ocean = models.itu1511.topographic_altitude(0.0, -30.0)
        self.assertEqual(h_ocean.value, 0.0)

    def test_poles_antimeridian_quantity_and_broadcasting(self):
        models.itu1511.change_version(3)
        # Poles and antimeridian wrap cleanly
        for lat, lon in [(90.0, 0.0), (-90.0, 0.0), (0.0, 180.0), (0.0, -180.0)]:
            h = models.itu1511.topographic_altitude(lat, lon)
            g = models.itu1511.wgs84_geoid_undulation(lat, lon)
            self.assertTrue(np.isfinite(h.value))
            self.assertTrue(np.isfinite(g.value))
        self.assertAlmostEqual(
            models.itu1511.topographic_altitude(10.0, 180.0).value,
            models.itu1511.topographic_altitude(10.0, -180.0).value,
            places=10,
        )

        # Quantity angles and scalar+array broadcasting
        h_ref = models.itu1511.topographic_altitude(51.5, -0.14)
        h_q = models.itu1511.topographic_altitude(51.5 * itur.u.deg, -0.14 * itur.u.deg)
        self.assertAlmostEqual(h_q.value, h_ref.value, places=10)

        h_bcast = models.itu1511.topographic_altitude(51.5, [-0.14, 12.49])
        self.assertEqual(len(h_bcast), 2)
        self.assertAlmostEqual(h_bcast.value[0], h_ref.value, places=10)

        # Out-of-bounds latitudes (including polar padding band) & NaN/Inf return NaN
        for bad_lat, bad_lon in [
            (91.0, 0.0),
            (-91.0, 0.0),
            (-90.1, 0.0),
            (90.1, 0.0),
            (np.nan, 0.0),
            (0.0, np.nan),
            (51.5, np.inf),
        ]:
            self.assertTrue(np.isnan(models.itu1511.topographic_altitude(bad_lat, bad_lon).value))
            self.assertTrue(np.isnan(models.itu1511.wgs84_geoid_undulation(bad_lat, bad_lon).value))


class TestFunctionsRecommendation1144(HermeticTestCase):
    MODEL_VERSIONS = {"itu1144": 13, "itu1510": 1}

    def setUp(self):
        super().setUp()
        self.versions = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]

    def test_versioning_and_parity(self):
        lat_1d = np.linspace(-2.0, 5.0, 8)
        lon_1d = np.linspace(0.0, 7.0, 8)
        lons, lats = np.meshgrid(lon_1d, lat_1d)
        vals = 2.0 * lats - 3.0 * lons + 5.0
        pts = np.array([[1.25, 3.75], [0.0, 2.0], [4.5, 6.25]])

        models.itu1144.change_version(13)
        self.assertEqual(models.itu1144.get_version(), 13)
        ref_near = models.itu1144.nearest_2D_interpolator(lats, lons, vals)(pts)
        ref_lin = models.itu1144.bilinear_2D_interpolator(lats, lons, vals)(pts)
        ref_cub = models.itu1144.bicubic_2D_interpolator(lats, lons, vals)(pts)
        ref_trap = models.itu1144.bilinear_trapezoidal_interpolation(
            1.0, 2.0, 0.0, 2.0, 0.0, 4.0, 1.0, 3.0, 7.0, -1.0, 11.0, 7.0
        )
        ref_X32, ref_W32 = models.itu1144.gaussian_quadrature_nodes_weights(32)
        ref_1d = float(models.itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=32))
        ref_2d = float(models.itu1144.gaussian_quadrature_2d(lambda x, y: (x**2) * (y**3), 0.0, 1.0, 0.0, 2.0, n=32))

        for version in self.versions:
            models.itu1144.change_version(version)
            self.assertEqual(models.itu1144.get_version(), version)
            np.testing.assert_allclose(models.itu1144.nearest_2D_interpolator(lats, lons, vals)(pts), ref_near, atol=1e-14)
            np.testing.assert_allclose(models.itu1144.bilinear_2D_interpolator(lats, lons, vals)(pts), ref_lin, atol=1e-14)
            np.testing.assert_allclose(models.itu1144.bicubic_2D_interpolator(lats, lons, vals)(pts), ref_cub, atol=1e-14)

            if version >= 7:
                trap_val = models.itu1144.bilinear_trapezoidal_interpolation(
                    1.0, 2.0, 0.0, 2.0, 0.0, 4.0, 1.0, 3.0, 7.0, -1.0, 11.0, 7.0
                )
                self.assertAlmostEqual(trap_val, ref_trap, places=12)
            else:
                with self.assertRaises(NotImplementedError):
                    models.itu1144.bilinear_trapezoidal_interpolation(
                        1.0, 2.0, 0.0, 2.0, 0.0, 4.0, 1.0, 3.0, 7.0, -1.0, 11.0, 7.0
                    )

            if version >= 10:
                X32, W32 = models.itu1144.gaussian_quadrature_nodes_weights(32)
                np.testing.assert_allclose(X32, ref_X32, atol=1e-14, rtol=1e-14)
                np.testing.assert_allclose(W32, ref_W32, atol=1e-14, rtol=1e-14)
                self.assertAlmostEqual(
                    float(models.itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=32)), ref_1d, places=14
                )
                self.assertAlmostEqual(
                    float(models.itu1144.gaussian_quadrature_2d(lambda x, y: (x**2) * (y**3), 0.0, 1.0, 0.0, 2.0, n=32)),
                    ref_2d,
                    places=12,
                )
                if version >= 11:
                    X5, W5 = models.itu1144.gaussian_quadrature_nodes_weights(5)
                    self.assertEqual(len(X5), 5)
                    self.assertEqual(len(W5), 5)
                else:
                    for n_ok in (16, 32, 64, 128, 256):
                        X_ok, W_ok = models.itu1144.gaussian_quadrature_nodes_weights(n_ok)
                        self.assertEqual(len(X_ok), n_ok)
                        self.assertEqual(len(W_ok), n_ok)
                    for n_bad in (1, 4, 5, 10, 50, 512, True, 16.0):
                        with self.assertRaises(ValueError):
                            models.itu1144.gaussian_quadrature_nodes_weights(n_bad)
                        with self.assertRaises(ValueError):
                            models.itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=n_bad)
                        with self.assertRaises(ValueError):
                            models.itu1144.gaussian_quadrature_2d(lambda x, y: x + y, 0.0, 1.0, 0.0, 1.0, n=n_bad)
            else:
                with self.assertRaises(NotImplementedError):
                    models.itu1144.gaussian_quadrature_nodes_weights(32)
                with self.assertRaises(NotImplementedError):
                    models.itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=32)
                with self.assertRaises(NotImplementedError):
                    models.itu1144.gaussian_quadrature_2d(lambda x, y: x + y, 0.0, 1.0, 0.0, 1.0, n=32)

    def test_is_regular_grid_small_and_sheared(self):
        # Small 4x4 regular grid must not crash with IndexError
        lon_1d = np.linspace(0.0, 3.0, 4)
        lat_1d = np.linspace(0.0, 3.0, 4)
        lons, lats = np.meshgrid(lon_1d, lat_1d)
        self.assertTrue(models.itu1144.is_regular_grid(lats, lons))

        # Sheared (non-orthogonal) grid must return False
        lats_sheared = lats + 0.5 * lons
        self.assertFalse(models.itu1144.is_regular_grid(lats_sheared, lons))

        # Non-uniform 6x6 grid must not be misclassified as regular by [2:-2] slicing
        lo6, la6 = np.meshgrid([0, 0.3, 2, 3, 6, 12], [0, 0.4, 2, 5, 9, 18])
        self.assertFalse(models.itu1144._check_regular_grid(la6, lo6))

        # 1D arrays and mismatched shapes return False cleanly (no IndexError)
        self.assertFalse(models.itu1144._check_regular_grid(np.arange(10), np.arange(10)))
        self.assertFalse(models.itu1144.is_regular_grid(np.zeros((4, 4)), np.zeros((4, 5))))

    def test_bicubic_boundaries_and_polynomial_exactness(self):
        # 8x8 regular ascending grid representing f(lat, lon) = 2*lat - 3*lon + 5
        lat_1d = np.linspace(-2.0, 5.0, 8)
        lon_1d = np.linspace(0.0, 7.0, 8)
        lons, lats = np.meshgrid(lon_1d, lat_1d)
        vals = 2.0 * lats - 3.0 * lons + 5.0
        interp = models.itu1144.bicubic_2D_interpolator(lats, lons, vals)

        # Exact interior, lower edge (previously R=-1 wrap), and upper edge (previously IndexError)
        pts = np.array(
            [
                [1.25, 3.75],
                [-1.0, 1.0],
                [4.0, 6.0],
                [-2.0, 0.0],
                [5.0, 7.0],
            ]
        )
        expected = 2.0 * pts[:, 0] - 3.0 * pts[:, 1] + 5.0
        np.testing.assert_allclose(interp(pts), expected, atol=1e-12)

        # Descending latitude and longitude grids must match ascending grids
        interp_desc = models.itu1144.bicubic_2D_interpolator(lats[::-1, ::-1], lons[::-1, ::-1], vals[::-1, ::-1])
        np.testing.assert_allclose(interp_desc(pts), expected, atol=1e-12)

        # Constant field must preserve exact partition of unity even in outer 1-cell ring
        interp_const = models.itu1144.bicubic_2D_interpolator(lats, lons, np.full((8, 8), 7.5))
        ring_pts = np.array([[-2.0 + 1 / 3, 3.5], [-2.0 + 1 / 3, 1 / 3], [4.75, 6.75]])
        np.testing.assert_allclose(interp_const(ring_pts), 7.5, atol=1e-12)

        # Out-of-bounds, NaN, and +/-Inf points return NaN (never 0.0)
        oob = np.array([[6.0, 3.0], [1.0, 8.0], [np.nan, 3.0], [1.0, np.inf]])
        self.assertTrue(np.all(np.isnan(interp(oob))))

        # P.1510 v0 near prime meridian (London -0.14 deg) must not raise IndexError
        models.itu1510.change_version(0)
        try:
            t_london = models.itu1510.surface_mean_temperature(51.5, -0.14)
            self.assertTrue(np.isfinite(t_london.value))
            t_north = models.itu1510.surface_mean_temperature(90.0, 0.0)
            self.assertTrue(np.isfinite(t_north.value))
        finally:
            models.itu1510.change_version(1)

    def test_nearest_and_arbitrary_grid_interpolators(self):
        # 1-row or 1-column 2D grids are not regular grids for 2D interpolation
        self.assertFalse(models.itu1144.is_regular_grid(np.zeros((1, 4)), np.zeros((1, 4))))
        self.assertFalse(models.itu1144.is_regular_grid(np.zeros((4, 1)), np.zeros((4, 1))))

        # Regular descending-latitude grid for nearest_2D_interpolator
        lat_1d = np.linspace(5.0, -2.0, 8)
        lon_1d = np.linspace(0.0, 7.0, 8)
        lons, lats = np.meshgrid(lon_1d, lat_1d)
        vals = 2.0 * lats - 3.0 * lons + 5.0

        nearest_reg = models.itu1144.nearest_2D_interpolator(lats, lons, vals)
        pts = np.array([[1.1, 2.9], [4.9, 6.1]])
        expected_near = np.array(
            [
                2.0 * 1.0 - 3.0 * 3.0 + 5.0,
                2.0 * 5.0 - 3.0 * 6.0 + 5.0,
            ]
        )
        np.testing.assert_allclose(nearest_reg(pts), expected_near, atol=1e-12)

        # Arbitrary (sheared) grid exercises griddata fallback for all 3 methods
        lats_sheared = lats + 0.1 * lons
        vals_arb = 2.0 * lats_sheared - 3.0 * lons + 5.0
        pts_arb = np.array([[1.5, 2.5], [2.5, 3.5]])
        expected_arb = 2.0 * pts_arb[:, 0] - 3.0 * pts_arb[:, 1] + 5.0

        nearest_arb = models.itu1144.nearest_2D_interpolator(lats_sheared, lons, vals_arb)
        bilinear_arb = models.itu1144.bilinear_2D_interpolator(lats_sheared, lons, vals_arb)
        bicubic_arb = models.itu1144.bicubic_2D_interpolator(lats_sheared, lons, vals_arb)
        self.assertEqual(nearest_arb(pts_arb).shape, (2,))
        np.testing.assert_allclose(bilinear_arb(pts_arb), expected_arb, atol=1e-12)
        np.testing.assert_allclose(bicubic_arb(pts_arb), expected_arb, atol=1e-10)

    def test_regular_interpolators_ascending_and_descending_axes(self):
        lat_asc = np.linspace(-2.0, 5.0, 8)
        lon_asc = np.linspace(0.0, 7.0, 8)
        lons, lats = np.meshgrid(lon_asc, lat_asc)
        vals = 2.0 * lats - 3.0 * lons + 5.0
        pts = np.array([[1.25, 3.75], [0.0, 2.0], [4.5, 6.25]])
        expected = 2.0 * pts[:, 0] - 3.0 * pts[:, 1] + 5.0

        for fn in (models.itu1144.bilinear_2D_interpolator, models.itu1144.nearest_2D_interpolator):
            f_asc = fn(lats, lons, vals)
            f_desc = fn(lats[::-1, ::-1], lons[::-1, ::-1], vals[::-1, ::-1])
            np.testing.assert_allclose(f_asc(pts), f_desc(pts), atol=1e-12)
        np.testing.assert_allclose(models.itu1144.bilinear_2D_interpolator(lats, lons, vals)(pts), expected, atol=1e-12)

    def test_bilinear_trapezoidal_interpolation(self):
        # Trapezoid: bottom row lat0=0, lon in [0, 4]; top row lat1=2, lon in [1, 3]
        lat0, lat1 = 0.0, 2.0
        lon_a, lon_b = 0.0, 4.0
        lon_c, lon_d = 1.0, 3.0

        # Exact linear function f(lat, lon) = 3*lat - 2*lon + 7
        def f(la, lo):
            return 3.0 * la - 2.0 * lo + 7.0

        x_a, x_b = f(lat0, lon_a), f(lat0, lon_b)
        x_c, x_d = f(lat1, lon_c), f(lat1, lon_d)

        # Corners reproduce exact values
        self.assertAlmostEqual(
            models.itu1144.bilinear_trapezoidal_interpolation(
                lat0, lon_a, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d
            ),
            x_a,
            places=12,
        )
        self.assertAlmostEqual(
            models.itu1144.bilinear_trapezoidal_interpolation(
                lat1, lon_d, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d
            ),
            x_d,
            places=12,
        )

        # Interior points reproduce linear field exactly (scalar and array)
        lats_t = np.array([0.5, 1.0, 1.5])
        lons_t = np.array([1.5, 2.0, 2.25])
        res = models.itu1144.bilinear_trapezoidal_interpolation(
            lats_t, lons_t, lat0, lat1, lon_a, lon_b, lon_c, lon_d, x_a, x_b, x_c, x_d
        )
        np.testing.assert_allclose(res, f(lats_t, lons_t), atol=1e-12)

        # Reduces to square bilinear formula when lon_a == lon_c and lon_b == lon_d
        val_sq = models.itu1144.bilinear_trapezoidal_interpolation(
            0.25, 0.75, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 2.0, 4.0, 8.0
        )
        expected_sq = 1.0 * 0.75 * 0.25 + 2.0 * 0.75 * 0.75 + 4.0 * 0.25 * 0.25 + 8.0 * 0.25 * 0.75
        self.assertAlmostEqual(val_sq, expected_sq, places=12)

    def test_gaussian_quadrature_official_itu_tables_and_integration(self):
        # Invalid node counts raise ValueError
        for bad_n in (0, -4, 3.5, True):
            with self.assertRaises(ValueError):
                models.itu1144.gaussian_quadrature_nodes_weights(bad_n)

        # Odd and small n match numpy.polynomial.legendre.leggauss
        for n in (1, 2, 3, 5, 11):
            X, W = models.itu1144.gaussian_quadrature_nodes_weights(n)
            X_ref, W_ref = np.polynomial.legendre.leggauss(n)
            np.testing.assert_allclose(X, X_ref, atol=1e-14, rtol=1e-14)
            np.testing.assert_allclose(W, W_ref, atol=1e-14, rtol=1e-14)

        # Validate against all 5 official ITU-R P.1144-13 supplemental files
        data_dir = test_data / "1144"
        for n in (16, 32, 64, 128, 256):
            ref_path = data_dir / f"GaussQuadrature_{n}.txt"
            ref = np.loadtxt(ref_path, skiprows=1)
            X, W = models.itu1144.gaussian_quadrature_nodes_weights(n)
            np.testing.assert_allclose(X, ref[:, 1], atol=1e-14, rtol=1e-14)
            np.testing.assert_allclose(W, ref[:, 2], atol=1e-14, rtol=1e-14)

        # Single integral: exact for polynomials up to degree 2n-1, constant, and sin(x)
        self.assertAlmostEqual(float(models.itu1144.gaussian_quadrature_1d(lambda x: 5.0, 1.0, 4.0, n=4)), 15.0, places=12)
        self.assertAlmostEqual(
            float(models.itu1144.gaussian_quadrature_1d(lambda x: x**7 + 3.0 * x**2, 0.0, 2.0, n=4)),
            2.0**8 / 8.0 + 2.0**3,
            places=12,
        )
        self.assertAlmostEqual(float(models.itu1144.gaussian_quadrature_1d(np.sin, 0.0, np.pi, n=16)), 2.0, places=14)

        # Double integral: int_0^2 int_0^1 x^2 * y^3 dx dy = (1/3) * (16/4) = 4/3
        val_2d = float(models.itu1144.gaussian_quadrature_2d(lambda x, y: (x**2) * (y**3), 0.0, 1.0, 0.0, 2.0, n=4))
        self.assertAlmostEqual(val_2d, 4.0 / 3.0, places=12)
        self.assertAlmostEqual(
            float(models.itu1144.gaussian_quadrature_2d(lambda x, y: 2.5, -1.0, 1.0, 0.0, 3.0, n=2)), 15.0, places=12
        )


class TestFunctionsRecommendation1623(HermeticTestCase):
    MODEL_VERSIONS = {"itu1623": 1}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1]

    @staticmethod
    def test_all_functions_1623():
        T_tot = 0.224 * 365.25 * 24 * 3600
        D = np.array([1, 10, 30, 60, 120, 180, 300, 600, 900, 1200, 1500, 1800, 2400, 3600])

        z = np.linspace(-2, 2, 100)
        A = 10
        f_B = 0.02
        delta_t = 1
        N_target = 25
        D_target = 60
        PofA = np.array([50, 30, 20, 10, 5, 3, 2, 1, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
        A_arr = np.array(
            [0.4, 0.6, 0.8, 1.8, 2.70, 3.5, 4.20, 5.7, 7.4, 9, 10.60, 14, 18.3, 22.3, 25.8, 32.6, 40.1, 46.1, 50.8, 58.8]
        )
        el = 38.5
        f = 28

        models.itu1623.fade_duration(D, A, el, f, T_tot)
        models.itu1623.fade_slope(z, A, f_B, delta_t)
        models.itu1623.fade_depth(N_target, D_target, A_arr, PofA, el, f)

    def test_1623(self):
        for version in self.versions:
            models.itu1623.change_version(version)
            self.test_all_functions_1623()
            self.assertEqual(models.itu1623.get_version(), version)

    def test_fade_depth_array_targets(self):
        # Regression test: `fade_depth` used to hand `fsolve` a scalar initial
        # guess while the residual returned one value per element of
        # `D_target`, so any non-scalar target raised `ValueError: The array
        # returned by a function changed size between calls`. Each target pair
        # is now solved independently.
        # Attenuation CDF of the link under analysis, and the elevation and
        # frequency it was measured at (same values as the `fade_depth`
        # docstring example, whose expected answer is 21.6922280 dB)
        PofA = np.array([50, 30, 20, 10, 5, 3, 2, 1, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
        A_arr = np.array(
            [0.4, 0.6, 0.8, 1.8, 2.70, 3.5, 4.20, 5.7, 7.4, 9, 10.60, 14, 18.3, 22.3, 25.8, 32.6, 40.1, 46.1, 50.8, 58.8]
        )
        el = 38.5
        f = 28

        # The target the scalar reference answer corresponds to: 25 outage
        # events per year, each lasting 60 s
        N_ref, D_ref = 25, 60

        for version in self.versions:
            models.itu1623.change_version(version)

            # Scalar targets keep returning a plain scalar
            scalar = models.itu1623.fade_depth(N_target=N_ref, D_target=D_ref, A=A_arr, PofA=PofA, el=el, f=f)
            self.assertEqual(np.ndim(scalar), 0)
            self.assertAlmostEqual(scalar, 21.6922280, places=5)

            # Arrays are solved element-wise; the entry matching the scalar
            # target must reproduce the scalar answer exactly
            by_duration = models.itu1623.fade_depth(
                N_target=N_ref, D_target=np.array([30, D_ref, 120]), A=A_arr, PofA=PofA, el=el, f=f
            )
            self.assertEqual(by_duration.shape, (3,))
            self.assertAlmostEqual(by_duration[1], scalar, places=10)

            by_intensity = models.itu1623.fade_depth(
                N_target=np.array([10, N_ref, 50]), D_target=D_ref, A=A_arr, PofA=PofA, el=el, f=f
            )
            self.assertEqual(by_intensity.shape, (3,))
            self.assertAlmostEqual(by_intensity[1], scalar, places=10)

            # Both targets broadcast against each other: a column of
            # intensities against a row of durations gives a 2x2 grid
            grid = models.itu1623.fade_depth(
                N_target=np.array([[10], [N_ref]]), D_target=np.array([30, D_ref]), A=A_arr, PofA=PofA, el=el, f=f
            )
            self.assertEqual(grid.shape, (2, 2))
            self.assertAlmostEqual(grid[1, 1], scalar, places=10)

    def test_fade_slope_equations_and_quantities(self):
        models.itu1623.change_version(1)
        A = 10.0
        f_B = 0.02
        delta_t = 2.0
        b = 2.3
        # P.1623-1 Eq. (18) & Eq. (19)
        F_expected = np.sqrt((2 * np.pi**2) / ((1 / f_B**b) + (2 * delta_t) ** b) ** (1 / b))
        sigma_expected = 0.01 * F_expected * A

        z = np.linspace(-20 * sigma_expected, 20 * sigma_expected, 4001)
        p, _P, _P2, sigma_z = models.itu1623.fade_slope(z, A, f_B, delta_t)
        self.assertAlmostEqual(sigma_z, sigma_expected, places=12)

        # Eq. (20) PDF integrates to 1.0 over (-inf, inf)
        integral = np.trapezoid(p, z) if hasattr(np, "trapezoid") else np.trapz(p, z)
        self.assertAlmostEqual(integral, 1.0, places=3)

        # Eq. (20) PDF equals -dP/dz from Eq. (21)
        dz = 1e-6
        _p0, P_plus, _, _ = models.itu1623.fade_slope(0.05 + dz, A, f_B, delta_t)
        _, P_minus, _, _ = models.itu1623.fade_slope(0.05 - dz, A, f_B, delta_t)
        p_mid, P_mid, P2_mid, _ = models.itu1623.fade_slope(0.05, A, f_B, delta_t)
        self.assertAlmostEqual(p_mid, -(P_plus - P_minus) / (2 * dz), places=6)
        self.assertAlmostEqual(P2_mid, 2.0 * P_mid, places=12)

        # Quantity inputs for z (dB/s), A (dB), f_B (Hz), delta_t (s)
        p_q, P_q, P2_q, s_q = models.itu1623.fade_slope(
            0.05 * itur.u.dB / itur.u.s,
            10.0 * itur.u.dB,
            0.02 * itur.u.Hz,
            2.0 * itur.u.s,
        )
        self.assertAlmostEqual(p_q, p_mid, places=12)
        self.assertAlmostEqual(P_q, P_mid, places=12)
        self.assertAlmostEqual(P2_q, P2_mid, places=12)
        self.assertAlmostEqual(s_q, sigma_expected, places=12)

    def test_fade_duration_list_and_quantity_inputs(self):
        models.itu1623.change_version(1)
        D_list = [10, 60, 300]
        T_tot = 3600.0
        p1 = models.itu1623.fade_duration_probability(D_list, 10.0 * itur.u.dB, 30.0 * itur.u.deg, 20.0 * itur.u.GHz)
        f1 = models.itu1623.fade_duration_cummulative_probability(
            D_list, 10.0 * itur.u.dB, 30.0 * itur.u.deg, 20.0 * itur.u.GHz
        )
        n1 = models.itu1623.fade_duration_number_fades(
            D_list, 10.0 * itur.u.dB, 30.0 * itur.u.deg, 20.0 * itur.u.GHz, 1.0 * itur.u.hr
        )
        t1 = models.itu1623.fade_duration_total_exceedance_time(
            [10.0 * itur.u.s, 1.0 * itur.u.min, 5.0 * itur.u.min],
            10.0 * itur.u.dB,
            30.0 * itur.u.deg,
            20.0 * itur.u.GHz,
            1.0 * itur.u.hr,
        )
        t_ref = models.itu1623.fade_duration_total_exceedance_time(np.array(D_list), 10.0, 30.0, 20.0, T_tot)
        self.assertEqual(len(p1), 3)
        self.assertEqual(len(f1), 3)
        self.assertEqual(len(n1), 3)
        np.testing.assert_allclose(t1.value, t_ref.value, rtol=1e-10)
        self.assertEqual(t1.unit, itur.u.s)

    def test_short_duration_fade_depth_brentq_and_zero_attenuation_slope(self):
        models.itu1623.change_version(1)
        # D < 1 s must warn and stay continuous at D = 1 s (no 0.987 cliff)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            p, F, _N, _T = models.itu1623.fade_duration(np.array([0.999999, 1.0]), 10.0, 30.0, 20.0, 1e4)
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))
        self.assertAlmostEqual(p[0], p[1], places=5)
        self.assertAlmostEqual(F[0], F[1], places=5)

        # D <= 0 returns NaN
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            p0, F0, _N0, _T0 = models.itu1623.fade_duration(np.array([0.0, -5.0]), 10.0, 30.0, 20.0, 1e4)
        self.assertTrue(np.all(np.isnan(p0)))
        self.assertTrue(np.all(np.isnan(F0)))

        # fade_depth: Quantity D_target/A/PofA, descending A, tables starting > 1 dB,
        # roots < 1 dB, and unreachable targets
        PofA = np.array([50, 30, 20, 10, 5, 3, 2, 1, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
        A_arr = np.array(
            [0.4, 0.6, 0.8, 1.8, 2.70, 3.5, 4.20, 5.7, 7.4, 9, 10.60, 14, 18.3, 22.3, 25.8, 32.6, 40.1, 46.1, 50.8, 58.8]
        )
        ref = models.itu1623.fade_depth(25, 60, A_arr, PofA, 38.5, 28)
        self.assertAlmostEqual(ref, 21.6922280, places=5)

        # Quantity inputs
        qty = models.itu1623.fade_depth(
            25, 1.0 * itur.u.min, A_arr * itur.u.dB, PofA * itur.u.pct, 38.5 * itur.u.deg, 28.0 * itur.u.GHz
        )
        self.assertAlmostEqual(qty, ref, places=8)

        # Descending A order
        desc = models.itu1623.fade_depth(25, 60, A_arr[::-1], PofA[::-1], 38.5, 28)
        self.assertAlmostEqual(desc, ref, places=8)

        # Table starting > 1 dB
        sliced = models.itu1623.fade_depth(25, 60, A_arr[7:], PofA[7:], 38.5, 28)
        self.assertAlmostEqual(sliced, ref, places=8)

        # Root < 1 dB (previously failed silently returning 1.0)
        p_06 = 10 ** np.interp(0.6, A_arr, np.log10(PofA))
        T_06 = (p_06 / 100.0) * 365.25 * 86400.0
        _, _, N_06, _ = models.itu1623.fade_duration(60.0, 0.6, 38.5, 28, T_06)
        root_low = models.itu1623.fade_depth(float(N_06), 60.0, A_arr, PofA, 38.5, 28)
        self.assertAlmostEqual(root_low, 0.6, places=8)

        # Unreachable target returns NaN with RuntimeWarning
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            unreach = models.itu1623.fade_depth(1e9, 60.0, A_arr, PofA, 38.5, 28)
            self.assertTrue(np.isnan(unreach))
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))

        # fade_slope at A = 0.0 dB returns Dirac delta limit (no NaN)
        p_z, P_z, P2_z, s_z = models.itu1623.fade_slope(np.array([-0.1, 0.0, 0.1]), 0.0, 0.02, 2.0)
        self.assertEqual(s_z, 0.0)
        np.testing.assert_array_equal(p_z, np.array([0.0, np.inf, 0.0]))
        np.testing.assert_array_equal(P_z, np.array([1.0, 0.5, 0.0]))
        np.testing.assert_array_equal(P2_z, np.array([0.0, 1.0, 0.0]))

        # Qfunc must not underflow to 0 at z = 10
        self.assertGreater(models.itu1623.Qfunc(10.0), 0.0)

    def test_fade_duration_warnings_scalar_zero_slope_and_boundary_fade_depth(self):
        models.itu1623.change_version(1)
        # Out-of-range frequency (< 10 or > 50 GHz) and elevation (< 5 or > 60 deg)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            models.itu1623.fade_duration(10.0, 5.0, 70.0, 5.0, 1e4)
            msgs = [str(x.message) for x in w]
            self.assertTrue(any("10-50GHz" in m for m in msgs))
            self.assertTrue(any("5-60deg" in m for m in msgs))

        # Scalar z with A = 0.0 dB returns Python floats
        p_s, P_s, P2_s, s_s = models.itu1623.fade_slope(0.0, 0.0, 0.02, 2.0)
        self.assertTrue(np.isposinf(p_s))
        self.assertEqual(P_s, 0.5)
        self.assertEqual(P2_s, 1.0)
        self.assertEqual(s_s, 0.0)

        # Boundary roots at a_lo and a_hi in fade_depth
        PofA = np.array([10.0, 1.0, 0.1])
        A_arr = np.array([2.0, 10.0, 25.0])
        _, _, N_lo, _ = models.itu1623.fade_duration(60.0, 2.0, 38.5, 28.0, (10.0 / 100.0) * 365.25 * 86400.0)
        _, _, N_hi, _ = models.itu1623.fade_duration(60.0, 25.0, 38.5, 28.0, (0.1 / 100.0) * 365.25 * 86400.0)
        self.assertAlmostEqual(
            models.itu1623.fade_depth(float(N_lo), 60.0, A_arr, PofA, 38.5, 28.0),
            2.0,
            places=8,
        )
        self.assertAlmostEqual(
            models.itu1623.fade_depth(float(N_hi), 60.0, A_arr, PofA, 38.5, 28.0),
            25.0,
            places=8,
        )


class TestFunctionsRecommendation1853(HermeticTestCase):
    MODEL_VERSIONS = {"itu1853": 2, **SLANT_PATH_VERSIONS}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2]

    @staticmethod
    def test_all_functions_1853():
        lat = 51
        lon = -63
        f = 29 * itur.u.GHz
        el = 32
        p = 0.05
        D = 1 * itur.u.m
        hs = 100 * itur.u.m
        Ns = 60 * 60 * 24

        models.itu1853.set_seed(42)
        models.itu1853.scintillation_attenuation_synthesis(Ns=Ns)
        models.itu1853.rain_attenuation_synthesis(lat=lat, lon=lon, f=f, el=el, hs=hs, Ns=Ns)

        if models.itu1853.get_version() > 0:
            models.itu1853.cloud_liquid_water_synthesis(lat, lon, Ns)
            models.itu1853.integrated_water_vapour_synthesis(lat, lon, Ns)
            models.itu1853.total_attenuation_synthesis(lat, lon, f, el, p, D, Ns)
            models.itu1853.total_attenuation_synthesis(lat, lon, f, el, p, D, Ns, return_contributions=True)

        if models.itu1853.get_version() >= 2:
            models.itu1853.annual_mean_surface_pressure(lat, lon)
            models.itu1853.annual_mean_water_vapour_density(lat, lon)
            models.itu1853.oxygen_attenuation(lat, lon, f, el, hs=hs)
            models.itu1853.water_vapour_attenuation_synthesis(lat, lon, f, el, Ns=100, hs=hs)
            models.itu1853.cloud_attenuation_synthesis(lat, lon, f, el, Ns=100)
            models.itu1853.terrestrial_rain_attenuation_synthesis(lat, lon, 10 * itur.u.km, f, 0.5, Ns=100)
            models.itu1853.multi_site_correlation_matrix(np.array([[0.0, 20.0], [20.0, 0.0]]))

    def test_1853(self):

        for version in self.versions:
            models.itu1853.change_version(version)
            self.test_all_functions_1853()
            self.assertEqual(models.itu1853.get_version(), version)

    def test_sample_arguments_accept_quantities(self):
        # Regression test: `Ns` and `Ts` are used as array sizes and slice
        # steps, so they must reach numpy as integers. A float `Ts=1.0` -- and
        # therefore also the documented `Ts=1 * u.s`, since a Quantity always
        # stores its value as a float -- used to fail with `TypeError: slice
        # indices must be integers` or `UnitConversionError`.
        # Singapore: wet enough that 1000 samples are not all zeros, so the
        # comparisons below are actually discriminating
        lat = 1.4  # latitude (deg)
        lon = 103.8  # longitude (deg)
        f = 22 * itur.u.GHz  # frequency
        el = 60  # elevation angle (deg)
        p = 1.0  # exceedance probability (%)
        D = 1 * itur.u.m  # antenna diameter
        hs = 0 * itur.u.m  # height above mean sea level
        Ns = 1000  # number of samples

        def synthesize(fname, Ns, Ts, **kwargs):
            models.itu1853.set_seed(42)
            val = getattr(models.itu1853, fname)(Ns=Ns, Ts=Ts, **kwargs)
            return np.asarray(val.value, dtype=float)

        # Each synthesis function, with the extra arguments it needs beyond
        # `Ns` and `Ts`
        cases = [
            ("scintillation_attenuation_synthesis", {}),
            ("rain_attenuation_synthesis", {"lat": lat, "lon": lon, "f": f, "el": el, "hs": hs}),
            ("cloud_liquid_water_synthesis", {"lat": lat, "lon": lon}),
            ("integrated_water_vapour_synthesis", {"lat": lat, "lon": lon}),
            ("total_attenuation_synthesis", {"lat": lat, "lon": lon, "f": f, "el": el, "p": p, "D": D}),
        ]

        models.itu1853.change_version(1)
        for fname, kwargs in cases:
            expected = synthesize(fname, Ns=Ns, Ts=1, **kwargs)
            for Ts in (1.0, 1 * itur.u.s, np.int64(1)):
                np.testing.assert_array_equal(
                    synthesize(fname, Ns=Ns, Ts=Ts, **kwargs), expected, err_msg=f"{fname} disagrees for Ts={Ts!r}"
                )
            # `Ns` gets the same treatment
            np.testing.assert_array_equal(
                synthesize(fname, Ns=float(Ns), Ts=1, **kwargs), expected, err_msg=f"{fname} disagrees for a float Ns"
            )

        # A sampling interval that is not a whole number of samples is
        # rejected up front rather than deep inside numpy
        with self.assertRaises(ValueError):
            models.itu1853.scintillation_attenuation_synthesis(Ns=Ns, Ts=1.5)
        with self.assertRaises(ValueError):
            models.itu1853.scintillation_attenuation_synthesis(Ns=Ns, Ts=np.array([1, 2]))
        with self.assertRaises(ValueError):
            models.itu1853.scintillation_attenuation_synthesis(Ns=0)
        with self.assertRaises(ValueError):
            models.itu1853.scintillation_attenuation_synthesis(Ns=Ns, Ts=0)
        with self.assertRaises(ValueError):
            models.itu1853.scintillation_attenuation_synthesis(Ns=Ns, f_c=0)

    def test_scintillation_synthesis_statistics_and_spectrum(self):
        from scipy.signal import welch

        models.itu1853.change_version(1)
        models.itu1853.set_seed(42)
        sci = models.itu1853.scintillation_attenuation_synthesis(Ns=50000, f_c=0.1, Ts=1)
        self.assertEqual(sci.unit, itur.u.dimensionless_unscaled)
        self.assertEqual(len(sci), 50000)
        self.assertLess(abs(np.mean(sci.value)), 0.05)
        self.assertAlmostEqual(np.std(sci.value), 1.0, delta=0.05)

        # High-frequency PSD roll-off must match f^(-8/3) (~ -2.667)
        freqs, psd = welch(sci.value, fs=1.0, nperseg=4096)
        mask = (freqs >= 0.15) & (freqs <= 0.45)
        slope = np.polyfit(np.log10(freqs[mask]), np.log10(psd[mask]), 1)[0]
        self.assertAlmostEqual(slope, -8.0 / 3.0, delta=0.25)

        # Verify Ts > 1 scales frequency axis properly and accepts Quantity f_c
        models.itu1853.set_seed(123)
        sci_ts2 = models.itu1853.scintillation_attenuation_synthesis(Ns=50000, f_c=100 * itur.u.mHz, Ts=2)
        self.assertAlmostEqual(np.std(sci_ts2.value), 1.0, delta=0.05)
        freqs2, psd2 = welch(sci_ts2.value, fs=0.5, nperseg=4096)
        mask2 = (freqs2 >= 0.13) & (freqs2 <= 0.23)
        slope2 = np.polyfit(np.log10(freqs2[mask2]), np.log10(psd2[mask2]), 1)[0]
        self.assertAlmostEqual(slope2, -8.0 / 3.0, delta=0.3)

    def test_water_vapour_synthesis_weibull_inversion(self):
        # For G_v = 0 (n = zeros), Q(0) = 0.5, so V = lambda * (-ln(0.5))^(1/k)
        models.itu1853.change_version(1)
        lat, lon = 40.4, -3.7
        kappa, lambd = models.itu1853._ITU1853_1.integrated_water_vapour_coefficients(lat, np.mod(lon, 360))
        V = models.itu1853.integrated_water_vapour_synthesis(lat, lon, Ns=10, n=np.zeros(10))
        expected = lambd * (-np.log(0.5)) ** (1.0 / kappa)
        np.testing.assert_allclose(V.value, expected, rtol=1e-12)

    def test_total_attenuation_synthesis_physics_and_units(self):
        models.itu1853.change_version(1)
        lat, lon = 40.4, -3.7
        f = 20 * itur.u.GHz
        p = 1.0
        D = 1.0 * itur.u.m
        hs = 0.5 * itur.u.km
        Ns = 2000

        models.itu1853.set_seed(42)
        Ag_30, Ac_30, Ar_30, As_30, A_30 = models.itu1853.total_attenuation_synthesis(
            lat, lon, f, el=30, p=p, D=D, Ns=Ns, hs=hs, return_contributions=True
        )

        models.itu1853.set_seed(42)
        Ag_90, _Ac_90, _Ar_90, _As_90, _A_90 = models.itu1853.total_attenuation_synthesis(
            lat, lon, f, el=90, p=p, D=D, Ns=Ns, hs=hs, return_contributions=True
        )

        # Gaseous attenuation (Ao + Av) must scale exactly as 1 / sin(el)
        np.testing.assert_allclose(Ag_30.value / Ag_90.value, 1.0 / np.sin(np.deg2rad(30)), rtol=1e-10)
        # Total equals sum of contributions
        np.testing.assert_allclose(A_30.value, (Ag_30 + Ac_30 + Ar_30 + As_30).value, rtol=1e-12)
        # Scintillation std must be physically realistic (not ~1e-5 or 10x)
        std_as = np.std(As_30.value)
        self.assertGreater(std_as, 0.02)
        self.assertLess(std_as, 0.5)

        # Passing H explicitly uses Tm in deg C (not Kelvin ~288 C)
        models.itu1853.set_seed(42)
        _, _, _, As_H, _ = models.itu1853.total_attenuation_synthesis(
            lat, lon, f, el=30, p=p, D=D, Ns=Ns, hs=hs, H=70, return_contributions=True
        )
        self.assertLess(np.std(As_H.value), 1.0)
        self.assertGreater(np.std(As_H.value), 0.02)

    def test_av_forwarding_fc_validation_and_cloud_unit_1853(self):
        models.itu1853.change_version(1)
        lat, lon = 40.4, -3.7

        # Non-finite f_c must raise ValueError
        for bad_fc in (np.nan, np.inf, -np.inf):
            with self.assertRaises(ValueError):
                models.itu1853.scintillation_attenuation_synthesis(Ns=10, f_c=bad_fc)

        # cloud_liquid_water_synthesis returns kg/m^2 and works directly with
        # itu840.cloud_attenuation(..., Lred=L)
        models.itu1853.set_seed(42)
        L = models.itu1853.cloud_liquid_water_synthesis(lat, lon, Ns=20)
        self.assertEqual(L.unit, itur.u.kg / itur.u.m**2)
        Ac = models.itu840.cloud_attenuation(lat, lon, 30, 20, 1, Lred=L)
        self.assertEqual(Ac.unit, itur.u.dB)
        self.assertEqual(len(Ac), 20)

        # total_attenuation_synthesis must forward P=Pd, rho, Tm to Av so Ag
        # does not depend on p or emit P.836 warnings for p < 0.1%
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            models.itu1853.set_seed(42)
            Ag_low_p, _, _, _, _ = models.itu1853.total_attenuation_synthesis(
                lat, lon, 20, 30, p=0.05, D=1, Ns=200, hs=0.65, return_contributions=True
            )
            p836_warnings = [x for x in w if "P.836" in str(x.message)]
            self.assertEqual(len(p836_warnings), 0)

        models.itu1853.set_seed(42)
        Ag_mid_p, _, _, _, _ = models.itu1853.total_attenuation_synthesis(
            lat, lon, 20, 30, p=50.0, D=1, Ns=200, hs=0.65, return_contributions=True
        )
        np.testing.assert_allclose(Ag_low_p.value, Ag_mid_p.value, rtol=1e-12)

        # User-supplied rho is forwarded into Av (not ignored)
        models.itu1853.set_seed(42)
        Ag_dry, _, _, _, _ = models.itu1853.total_attenuation_synthesis(
            lat, lon, 20, 30, p=1.0, D=1, Ns=200, hs=0.65, rho=2.0, return_contributions=True
        )
        models.itu1853.set_seed(42)
        Ag_wet, _, _, _, _ = models.itu1853.total_attenuation_synthesis(
            lat, lon, 20, 30, p=1.0, D=1, Ns=200, hs=0.65, rho=20.0, return_contributions=True
        )
        self.assertGreater(np.mean(Ag_wet.value), np.mean(Ag_dry.value))

    def test_rain_wet_climate_ts_length_and_cloud_tail_1853(self):
        models.itu1853.change_version(1)
        # High-rain site (P_rain > 10%) must not trigger P.618 p > 5% warning
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            models.itu1853.set_seed(42)
            Ar = models.itu1853.rain_attenuation_synthesis(-66.0, -66.0, 20.0, 30.0, 0.1, Ns=500, Ts=10)
            p618_warns = [x for x in w if "P.618" in str(x.message)]
            self.assertEqual(len(p618_warns), 0)
        self.assertEqual(len(Ar), 500)
        self.assertTrue(np.all(np.isfinite(Ar.value)))

        # Ts > 1 produces exact requested length Ns without huge allocations
        models.itu1853.set_seed(42)
        L_ts = models.itu1853.cloud_liquid_water_synthesis(40.4, -3.7, Ns=300, Ts=60)
        V_ts = models.itu1853.integrated_water_vapour_synthesis(40.4, -3.7, Ns=300, Ts=300)
        self.assertEqual(len(L_ts), 300)
        self.assertEqual(len(V_ts), 300)
        self.assertTrue(np.all(np.isfinite(L_ts.value)))
        self.assertTrue(np.all(np.isfinite(V_ts.value)))

        # Extreme positive Gaussian tail in cloud_liquid_water_synthesis stays finite
        L_ext = models.itu1853.cloud_liquid_water_synthesis(40.4, -3.7, Ns=1, n=np.full(5, 100.0))
        self.assertTrue(np.all(np.isfinite(L_ext.value)))

    def test_zero_low_rain_cloud_edge_cases_and_v0_not_implemented(self):
        models.itu1853.change_version(1)
        # Zero rain probability (P_rain <= 0) returns zeros
        Ar_zero = models.itu1853.rain_attenuation_synthesis(-85.0, 37.2, 20.0, 30.0, 0.1, Ns=25)
        self.assertEqual(len(Ar_zero), 25)
        np.testing.assert_array_equal(Ar_zero.value, np.zeros(25))

        # Very low rain probability (0 < P_rain < 0.0002) uses p_low grid
        # and returns zeros if fewer than 2 positive attenuation points
        Ar_low = models.itu1853.rain_attenuation_synthesis(-89.0, -180.0, 4.0, 80.0, 0.1, Ns=20)
        self.assertEqual(len(Ar_low), 20)
        np.testing.assert_array_equal(Ar_low.value, np.zeros(20))

        # Cloud liquid water synthesis with NaN/zero parameters returns zeros
        L_zero = models.itu1853.cloud_liquid_water_synthesis(-89.0, -180.0, Ns=15)
        self.assertEqual(len(L_zero), 15)
        np.testing.assert_array_equal(L_zero.value, np.zeros(15))

        # Total attenuation synthesis with rainy/cloudy site exercises Ac
        # interpolation when Ar > 0 and L > 1
        models.itu1853.set_seed(7)
        A_tot = models.itu1853.total_attenuation_synthesis(-66.0, -66.0, 30.0, 30.0, p=1.0, D=1.0, Ns=5000, hs=0.1)
        self.assertEqual(len(A_tot), 5000)
        self.assertTrue(np.all(np.isfinite(A_tot.value)))

        # Version 0 raises NotImplementedError for cloud, water vapour, total
        models.itu1853.change_version(0)
        with self.assertRaises(NotImplementedError):
            models.itu1853.cloud_liquid_water_synthesis(40.4, -3.7, Ns=10)
        with self.assertRaises(NotImplementedError):
            models.itu1853.integrated_water_vapour_synthesis(40.4, -3.7, Ns=10)
        with self.assertRaises(NotImplementedError):
            models.itu1853.total_attenuation_synthesis(40.4, -3.7, 20.0, 30.0, p=1.0, D=1.0, Ns=10)

    def test_p1853_2_integral_maps_and_oxygen(self):
        models.itu1853.change_version(2)

        # Exact grid points from official ITU-R P.1853-2 P_Annual.TXT and WV_Annual.TXT
        p_00 = models.itu1853.annual_mean_surface_pressure(0.0, 0.0)
        wv_00 = models.itu1853.annual_mean_water_vapour_density(0.0, 0.0)
        p_450 = models.itu1853.annual_mean_surface_pressure(45.0, 0.0)
        wv_450 = models.itu1853.annual_mean_water_vapour_density(45.0, 0.0)

        self.assertEqual(p_00.unit, itur.u.hPa)
        self.assertEqual(wv_00.unit, itur.u.g / itur.u.m**3)
        self.assertAlmostEqual(p_00.value, 1011.964, places=3)
        self.assertAlmostEqual(wv_00.value, 19.616, places=3)
        self.assertAlmostEqual(p_450.value, 1009.17, places=2)
        self.assertAlmostEqual(wv_450.value, 9.12, places=2)

        # Negative and [0, 360) longitudes agree identically
        p_neg = models.itu1853.annual_mean_surface_pressure(40.5, -60.0)
        p_pos = models.itu1853.annual_mean_surface_pressure(40.5, 300.0)
        self.assertAlmostEqual(p_neg.value, p_pos.value, places=6)

        # Vectorized query returns matching shape
        lats = np.array([0.0, 45.0])
        lons = np.array([0.0, 0.0])
        p_vec = models.itu1853.annual_mean_surface_pressure(lats, lons)
        self.assertEqual(p_vec.shape, (2,))
        np.testing.assert_allclose(p_vec.value, [1011.964, 1009.17], atol=1e-2)

        # Oxygen attenuation scales exactly as 1 / sin(el)
        ao_30 = models.itu1853.oxygen_attenuation(40.4, -3.7, 20.0, 30.0)
        ao_90 = models.itu1853.oxygen_attenuation(40.4, -3.7, 20.0, 90.0)
        self.assertEqual(ao_30.unit, itur.u.dB)
        self.assertAlmostEqual(ao_30.value / ao_90.value, 1.0 / np.sin(np.deg2rad(30.0)), places=10)
        self.assertGreater(ao_90.value, 0.0)

    def test_p1853_2_water_vapour_and_cloud_synthesis(self):
        models.itu1853.change_version(2)
        lat, lon, f, el = 40.4, -3.7, 22.0, 35.0

        # Exact Weibull inversion at G_wv = 0 (n = zeros): Q(0) = 0.5 -> A_WV = lam * (-ln 0.5)^(1/k)
        k_wv, lam_wv = models.itu1853._ITU1853_2._water_vapour_attenuation_coefficients(lat, np.mod(lon, 360), f, el)
        a_wv = models.itu1853.water_vapour_attenuation_synthesis(lat, lon, f, el, Ns=8, n=np.zeros(8))
        expected = lam_wv * (-np.log(0.5)) ** (1.0 / k_wv)
        self.assertEqual(a_wv.unit, itur.u.dB)
        np.testing.assert_allclose(a_wv.value, expected, rtol=1e-12)

        # Cloud attenuation equals (Kl / sin(el)) * L for identical driving noise
        n_test = np.concatenate([np.full(10, -200.0), np.full(20, 400.0)])
        a_c = models.itu1853.cloud_attenuation_synthesis(lat, lon, f, el, Ns=30, n=n_test)
        l_c = models.itu1853.cloud_liquid_water_synthesis(lat, lon, Ns=30, n=n_test)
        kl = float(models.itu840.specific_attenuation_coefficients(f, 273.15))
        self.assertEqual(a_c.unit, itur.u.dB)
        np.testing.assert_allclose(a_c.value, l_c.value * (kl / np.sin(np.deg2rad(el))), rtol=1e-10)
        self.assertTrue(np.all(a_c.value[:10] == 0.0))
        self.assertTrue(np.all(a_c.value[-5:] > 0.0))

    def test_p1853_2_rain_and_terrestrial_rain_synthesis(self):
        models.itu1853.change_version(2)
        lat, lon = 40.4, -3.7
        n_high = np.full(30, 200.0)
        n_low = np.full(30, -200.0)

        # Slant-path conditioned log-normal rain
        ar_high = models.itu1853.rain_attenuation_synthesis(lat, lon, 20.0, 35.0, None, Ns=30, n=n_high)
        ar_low = models.itu1853.rain_attenuation_synthesis(lat, lon, 20.0, 35.0, None, Ns=30, n=n_low)
        self.assertEqual(ar_high.unit, itur.u.dB)
        self.assertTrue(np.all(ar_low.value == 0.0))
        self.assertTrue(np.all(ar_high.value > 0.0))

        # Annex 3 terrestrial rain synthesis
        ar_terr_short = models.itu1853.terrestrial_rain_attenuation_synthesis(
            lat, lon, 5.0 * itur.u.km, 20.0, 0.5, Ns=30, R001=35.0, n=n_high
        )
        ar_terr_long = models.itu1853.terrestrial_rain_attenuation_synthesis(
            lat, lon, 15.0 * itur.u.km, 20.0, 0.5, Ns=30, R001=35.0, n=n_high
        )
        self.assertEqual(ar_terr_short.unit, itur.u.dB)
        self.assertTrue(np.all(ar_terr_long.value > ar_terr_short.value))
        ar_terr_zero = models.itu1853.terrestrial_rain_attenuation_synthesis(-85.0, 37.2, 5.0, 20.0, 0.5, Ns=10, n=n_high[:10])
        np.testing.assert_array_equal(ar_terr_zero.value, np.zeros(10))

    def test_p1853_2_multi_site_correlation_matrix(self):
        models.itu1853.change_version(2)
        D = np.array([[0.0, 10.0, 100.0], [10.0, 0.0, 90.0], [100.0, 90.0, 0.0]])

        for comp in ("water_vapour", "cloud", "rain"):
            rn, C = models.itu1853.multi_site_correlation_matrix(D, component=comp, Ts=1)
            self.assertEqual(rn.shape, (3, 3))
            self.assertEqual(C.shape, (3, 3))
            np.testing.assert_allclose(np.diag(rn), 1.0, atol=1e-12)
            np.testing.assert_allclose(rn, rn.T, atol=1e-12)
            np.testing.assert_allclose(C @ C.T, rn, atol=1e-12)
            np.testing.assert_allclose(np.triu(C, k=1), 0.0, atol=1e-12)
            # Closer sites are more correlated than distant sites
            self.assertGreater(rn[0, 1], rn[0, 2])
            self.assertGreater(rn[0, 2], 0.0)

        # Quantity distances in meters match km
        rn_km, _ = models.itu1853.multi_site_correlation_matrix(D, component="water_vapour")
        rn_m, _ = models.itu1853.multi_site_correlation_matrix(D * 1000.0 * itur.u.m, component="water_vapour")
        np.testing.assert_allclose(rn_km, rn_m, rtol=1e-12)
        expected_wv_10 = 0.29 * np.exp(-10.0 / 38.0) + 0.71 * np.exp(-10.0 / 900.0)
        self.assertAlmostEqual(rn_km[0, 1], expected_wv_10, places=10)

        with self.assertRaises(ValueError):
            models.itu1853.multi_site_correlation_matrix(np.zeros((2, 3)))
        with self.assertRaises(ValueError):
            models.itu1853.multi_site_correlation_matrix(D, component="invalid")

    def test_p1853_2_total_attenuation_and_v1_not_implemented(self):
        models.itu1853.change_version(2)
        lat, lon, f, el = -66.0, -66.0, 20.0, 30.0
        models.itu1853.set_seed(7)
        Ag, Ac, Ar, As, A = models.itu1853.total_attenuation_synthesis(
            lat, lon, f, el, p=1.0, D=1.0, Ns=500, Ts=1, hs=0.1, return_contributions=True
        )
        self.assertEqual(len(A), 500)
        np.testing.assert_allclose(A.value, (Ag + Ac + Ar + As).value, rtol=1e-12)
        # During rain events, cloud attenuation is capped at Kl / sin(el) per Annex 2 Step SS_TOT_6
        kl_cap = float(models.itu840.specific_attenuation_coefficients(f, 273.15)) / np.sin(np.deg2rad(el))
        rainy = Ar.value > 0.0
        if np.any(rainy):
            self.assertLessEqual(float(np.max(Ac.value[rainy])), kl_cap + 1e-12)

        # Older versions raise NotImplementedError for v2-only methods
        for old_ver in (1, 0):
            models.itu1853.change_version(old_ver)
            with self.assertRaises(NotImplementedError):
                models.itu1853.annual_mean_surface_pressure(40.4, -3.7)
            with self.assertRaises(NotImplementedError):
                models.itu1853.annual_mean_water_vapour_density(40.4, -3.7)
            with self.assertRaises(NotImplementedError):
                models.itu1853.oxygen_attenuation(40.4, -3.7, 20.0, 35.0)
            with self.assertRaises(NotImplementedError):
                models.itu1853.water_vapour_attenuation_synthesis(40.4, -3.7, 20.0, 35.0, Ns=10)
            with self.assertRaises(NotImplementedError):
                models.itu1853.cloud_attenuation_synthesis(40.4, -3.7, 20.0, 35.0, Ns=10)
            with self.assertRaises(NotImplementedError):
                models.itu1853.terrestrial_rain_attenuation_synthesis(40.4, -3.7, 5.0, 20.0, 0.5, Ns=10)
            with self.assertRaises(NotImplementedError):
                models.itu1853.multi_site_correlation_matrix(np.zeros((2, 2)))

    def test_set_seed_uses_local_generator(self):
        """set_seed should be reproducible without mutating NumPy's global legacy RNG."""
        before_state = np.random.get_state()  # noqa: NPY002

        models.itu1853.set_seed(12345)
        s1 = models.itu1853.scintillation_attenuation_synthesis(Ns=200, f_c=0.1, Ts=1)

        models.itu1853.set_seed(12345)
        s2 = models.itu1853.scintillation_attenuation_synthesis(Ns=200, f_c=0.1, Ts=1)
        np.testing.assert_array_equal(s1, s2)

        models.itu1853.set_seed(np.random.default_rng(12345))
        s3 = models.itu1853.scintillation_attenuation_synthesis(Ns=200, f_c=0.1, Ts=1)
        np.testing.assert_array_equal(s1, s3)

        after_state = np.random.get_state()  # noqa: NPY002
        self.assertEqual(before_state[0], after_state[0])
        np.testing.assert_array_equal(before_state[1], after_state[1])
        self.assertEqual(before_state[2:], after_state[2:])


class TestFunctionsRecommendation2145(HermeticTestCase):
    MODEL_VERSIONS = {"itu2145": 0, "itu1511": 3}

    def setUp(self):
        super().setUp()
        self.versions = [0]

    @staticmethod
    def test_all_functions_2145():
        lat = 51.5
        lon = -0.14
        p = 0.75
        alt = 0.05

        fns = [
            models.itu2145.barometric_surface_pressure,
            models.itu2145.surface_temperature,
            models.itu2145.surface_water_vapour_density,
            models.itu2145.total_water_vapour_content,
        ]
        for fn in fns:
            fn(lat, lon)
            fn(lat, lon, "mean")
            fn(lat, lon, p)
            fn([lat, lat], [lon, lon], p)
            fn([lat, lat], [lon, lon], [p, p])
            fn(lat, lon, p, alt)
            fn([lat, lat], [lon, lon], p, [alt, alt])
            fn([lat, lat], [lon, lon], [p, p], [alt, alt])

    def test_2145(self):
        for version in self.versions:
            models.itu2145.change_version(version)
            self.test_all_functions_2145()
            self.assertEqual(models.itu2145.get_version(), version)

    def test_alt_none_uses_p1511_and_supports_2d_grids(self):
        # Per ITU-R P.2145-0 Section 2.1a / 2.2a, alt=None must use P.1511
        # topographic altitude and must work for both scalar and 2D lat/lon grids.
        for lat, lon in [(29.65, 91.1), (-0.18, -78.47)]:
            hs = models.itu1511.topographic_altitude(lat, lon)
            for fn in (
                models.itu2145.barometric_surface_pressure,
                models.itu2145.surface_temperature,
                models.itu2145.surface_water_vapour_density,
                models.itu2145.total_water_vapour_content,
            ):
                val_none = fn(lat, lon, 5.0)
                val_exp = fn(lat, lon, 5.0, alt=hs)
                self.assertAlmostEqual(val_none.value, val_exp.value, places=10)

        lat_grid, lon_grid = np.meshgrid([0.0, 45.0, 90.0], [-180.0, 0.0, 179.9])
        p_grid = models.itu2145.barometric_surface_pressure(lat_grid, lon_grid, "mean")
        t_grid = models.itu2145.surface_temperature(lat_grid, lon_grid, 5.0)
        self.assertEqual(p_grid.shape, lat_grid.shape)
        self.assertEqual(t_grid.shape, lat_grid.shape)
        self.assertTrue(np.all(np.isfinite(p_grid.value)))
        self.assertTrue(np.all(np.isfinite(t_grid.value)))

    def test_poles_antimeridian_and_out_of_bounds_lat(self):
        lats = [-90.0, 90.0, 89.9, -89.9, 0.0, 0.0]
        lons = [-180.0, 180.0, 250.0, 360.0, 179.9, -179.9]
        for fn, unit in (
            (models.itu2145.barometric_surface_pressure, u.hPa),
            (models.itu2145.surface_temperature, u.K),
            (models.itu2145.surface_water_vapour_density, u.g / u.m**3),
            (models.itu2145.total_water_vapour_content, u.kg / u.m**2),
        ):
            res = fn(lats, lons, 5.0, alt=0.0)
            self.assertEqual(res.unit, unit)
            self.assertTrue(np.all(np.isfinite(res.value)))
            self.assertTrue(np.all(res.value > 0))

        # Out-of-bounds latitudes return NaN
        oob = models.itu2145.barometric_surface_pressure([-95.0, 95.0], [0.0, 0.0], "mean", alt=0.0)
        self.assertTrue(np.all(np.isnan(oob.value)))

    def test_p_bounds_quantities_broadcasting_and_lazy_loading(self):
        # Exact upper and lower bounds p=0.01 and p=99
        p_lo = models.itu2145.barometric_surface_pressure(51.5, -0.14, 0.01)
        p_hi = models.itu2145.barometric_surface_pressure(51.5, -0.14, 99)
        self.assertTrue(np.isfinite(p_lo.value))
        self.assertTrue(np.isfinite(p_hi.value))
        self.assertGreater(p_lo.value, p_hi.value)

        # p > 99 and p < 0.01 warn and stay finite (no divide-by-zero NaN)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            p_over = models.itu2145.barometric_surface_pressure(51.5, -0.14, 99.5, alt=0.0)
            p_under = models.itu2145.barometric_surface_pressure(51.5, -0.14, 0.005, alt=0.0)
            self.assertGreaterEqual(len(w), 2)
        self.assertTrue(np.isfinite(p_over.value))
        self.assertTrue(np.isfinite(p_under.value))

        # Non-positive or NaN p returns NaN; invalid string raises ValueError
        self.assertTrue(np.isnan(models.itu2145.surface_temperature(51.5, -0.14, 0.0).value))
        self.assertTrue(np.isnan(models.itu2145.surface_temperature(51.5, -0.14, np.nan).value))
        with self.assertRaises(ValueError):
            models.itu2145.surface_temperature(51.5, -0.14, "invalid")
        with self.assertRaises(ValueError):
            models.itu2145._resolve_p_bounds("invalid")
        with self.assertRaises(TypeError):
            models.itu2145._resolve_p_bounds(object())

        # Quantity inputs (radians, meters, percent) and scalar-array broadcasting
        val_deg = models.itu2145.barometric_surface_pressure(51.5, -0.14, 5.0, alt=0.5)
        val_qty = models.itu2145.barometric_surface_pressure(
            np.deg2rad(51.5) * u.rad,
            np.deg2rad(-0.14) * u.rad,
            5.0 * u.pct,
            alt=500.0 * u.m,
        )
        self.assertAlmostEqual(val_deg.value, val_qty.value, places=10)

        # Scalar lat with array lon and scalar alt broadcasts cleanly
        val_bc = models.itu2145.surface_temperature(40.0, np.array([-3.0, 0.0, 3.0]), "mean", alt=0.5)
        self.assertEqual(val_bc.shape, (3,))
        self.assertTrue(np.all(np.isfinite(val_bc.value)))

        # Lazy per-p loading: fresh instance only loads requested probability maps
        fresh = models.itu2145._ITU2145_0()
        fresh.barometric_surface_pressure(np.array([[51.5]]), np.array([[-0.14]]), "mean", np.array([[0.0]]))
        self.assertEqual(list(fresh._P.keys()), ["mean"])


class TestFunctionsRecommendation841(HermeticTestCase):
    MODEL_VERSIONS = {"itu841": 7}

    def setUp(self):
        super().setUp()
        self.versions = list(range(8))

    @staticmethod
    def test_all_functions_841():
        Q_1, beta = models.itu841.get_parameters("global", "rain_slant")
        models.itu841.conversion_factor(0.1, Q_1=Q_1, beta=beta)
        models.itu841.annual_to_worst_month(0.1, Q_1=Q_1, beta=beta)
        models.itu841.worst_month_to_annual(0.5, Q_1=Q_1, beta=beta)

    def test_841(self):
        for version in self.versions:
            models.itu841.change_version(version)
            self.test_all_functions_841()
            self.assertEqual(models.itu841.get_version(), version)

    def test_conversion_factor_all_regimes_and_continuity(self):
        Q_1, beta = 2.85, 0.13
        p_0 = (Q_1 / 12.0) ** (1.0 / beta)
        Q_3 = Q_1 * (3.0 ** (-beta))

        # Branch 1 (p <= p_0): Q = 12
        self.assertAlmostEqual(models.itu841.conversion_factor(0.0).value, 12.0, places=12)
        self.assertAlmostEqual(models.itu841.conversion_factor(p_0).value, 12.0, places=12)
        # Branch 2 (p_0 < p <= 3): Q = Q_1 * p^(-beta)
        self.assertAlmostEqual(models.itu841.conversion_factor(1.0).value, Q_1, places=12)
        self.assertAlmostEqual(models.itu841.conversion_factor(3.0).value, Q_3, places=12)
        # Branch 3 (3 < p <= 30): Q = Q_3
        self.assertAlmostEqual(models.itu841.conversion_factor(15.0).value, Q_3, places=12)
        self.assertAlmostEqual(models.itu841.conversion_factor(30.0).value, Q_3, places=12)
        # Branch 4 (30 < p <= 100): approaches Q = 1 at p = 100%
        self.assertAlmostEqual(models.itu841.conversion_factor(100.0).value, 1.0, places=12)

        # Continuity across breakpoints
        for bp in (p_0, 3.0, 30.0):
            q_lo = models.itu841.conversion_factor(bp * (1.0 - 1e-9)).value
            q_hi = models.itu841.conversion_factor(bp * (1.0 + 1e-9)).value
            self.assertAlmostEqual(q_lo, q_hi, places=6)

    def test_eqs_7_8_9_cumulative_and_exact_roundtrip(self):
        # Verify P.841-7 Equations (7), (8), and (9)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=2.85, beta=0.13).value, 0.30, places=2)
        Q_trop, b_trop = models.itu841.get_parameters("tropical_temperate_frequent_rain", "rain_rate")
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=Q_trop, beta=b_trop).value, 0.30, places=2)
        Q_dry, b_dry = models.itu841.get_parameters("dry_temperate_polar_desert", "rain_rate")
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=Q_dry, beta=b_dry).value, 0.19, places=2)

        # Exact roundtrip across all 4 piecewise branches (exceedance and cumulative)
        p_vals = np.array([0.0, 1e-6, 1e-4, 0.01, 0.1, 1.0, 3.0, 10.0, 30.0, 50.0, 80.0, 100.0])
        pw = models.itu841.annual_to_worst_month(p_vals)
        p_back = models.itu841.worst_month_to_annual(pw)
        np.testing.assert_allclose(p_back.value, p_vals, atol=1e-11, rtol=1e-11)

        # Cumulative probability conversion (P.841-7 Eqs. 2-3)
        q_vals = 100.0 - p_vals
        qw = models.itu841.annual_to_worst_month(q_vals, cumulative=True)
        np.testing.assert_allclose(qw.value, 100.0 - pw.value, atol=1e-12)
        q_back = models.itu841.worst_month_to_annual(qw, cumulative=True)
        np.testing.assert_allclose(q_back.value, q_vals, atol=1e-11, rtol=1e-11)

        # Table 1 trans-horizon with N_s and high-Q1 region (pw_30 > 100)
        Q_th, b_th = models.itu841.get_parameters("global", "trans_horizon_land", N_s=300.0)
        self.assertAlmostEqual(Q_th, 5.8 - 0.03 * np.exp(4.0), places=12)
        self.assertEqual(b_th, 0.13)

        Q_kg, b_kg = models.itu841.get_parameters("kyrgyzstan_mountainous", "rain_rate")
        pw_kg = models.itu841.annual_to_worst_month(np.array([0.1, 5.0, 25.0]), Q_1=Q_kg, beta=b_kg)
        self.assertEqual(pw_kg[2].value, 100.0)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(pw_kg[0], Q_1=Q_kg, beta=b_kg).value, 0.1, places=10)

        # Validation errors
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("global", "trans_horizon_land")
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("atlantis", "rain_slant")
        with self.assertRaises(ValueError):
            models.itu841.annual_to_worst_month(-0.1)
        with self.assertRaises(ValueError):
            models.itu841.worst_month_to_annual(101.0)
        with self.assertRaises(ValueError):
            models.itu841.conversion_factor(1.0, Q_1=15.0)
        with self.assertRaises(ValueError):
            models.itu841.conversion_factor(1.0, beta=0.0)

    def test_table_1_russian_federation_rain_rate(self):
        # Verify Table 1 column 3 ("Rain rate") for Russian Federation regions in P.841-7
        expected = {
            "russia_north_european": (4.57, 0.10),
            "russia_central_west_european": (2.38, 0.16),
            "russia_middle_volga_south_ural": (4.27, 0.10),
            "russia_central_steppe_south_european": (2.69, 0.15),
            "russia_west_siberian": (3.72, 0.14),
            "russia_middle_siberian_jakutia": (5.04, 0.11),
            "russia_south_far_east": (3.53, 0.13),
        }
        for region, (q1_exp, beta_exp) in expected.items():
            q1, beta = models.itu841.get_parameters(region, "rain_rate")
            self.assertEqual((q1, beta), (q1_exp, beta_exp))
            with self.assertRaises(ValueError):
                models.itu841.get_parameters(region, "rain_slant")

    def test_version_6_parity_with_7(self):
        # P.841-6 (2019-08) is numerically identical to P.841-7
        p_vals = np.array([0.0, 1e-5, 0.01, 1.0, 3.0, 15.0, 30.0, 60.0, 100.0])
        models.itu841.change_version(7)
        q_v7 = models.itu841.conversion_factor(p_vals).value
        pw_v7 = models.itu841.annual_to_worst_month(p_vals).value
        qw_v7 = models.itu841.annual_to_worst_month(100.0 - p_vals, cumulative=True).value
        th_v7 = models.itu841.get_parameters("global", "trans_horizon_sea", N_s=315.0)

        models.itu841.change_version(6)
        self.assertEqual(models.itu841.get_version(), 6)
        np.testing.assert_allclose(models.itu841.conversion_factor(p_vals).value, q_v7, atol=0.0, rtol=0.0)
        np.testing.assert_allclose(models.itu841.annual_to_worst_month(p_vals).value, pw_v7, atol=0.0, rtol=0.0)
        np.testing.assert_allclose(
            models.itu841.annual_to_worst_month(100.0 - p_vals, cumulative=True).value, qw_v7, atol=0.0, rtol=0.0
        )
        self.assertEqual(models.itu841.get_parameters("global", "trans_horizon_sea", N_s=315.0), th_v7)
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("global", "trans_horizon_land")

    def test_version_5_trans_horizon_ns_and_parity(self):
        # P.841-5 (2016-09) introduces N_s-dependent global trans-horizon Q_1 and is numerically identical to P.841-6/7
        p_vals = np.array([0.0, 1e-4, 0.1, 1.0, 3.0, 10.0, 30.0, 75.0, 100.0])
        models.itu841.change_version(6)
        q_v6 = models.itu841.conversion_factor(p_vals).value
        pw_v6 = models.itu841.annual_to_worst_month(p_vals).value

        models.itu841.change_version(5)
        self.assertEqual(models.itu841.get_version(), 5)
        np.testing.assert_allclose(models.itu841.conversion_factor(p_vals).value, q_v6, atol=0.0, rtol=0.0)
        np.testing.assert_allclose(models.itu841.annual_to_worst_month(p_vals).value, pw_v6, atol=0.0, rtol=0.0)
        for eff in ("trans_horizon_land", "trans_horizon_sea"):
            q1, beta = models.itu841.get_parameters("global", eff, N_s=300.0)
            self.assertAlmostEqual(q1, 5.8 - 0.03 * np.exp(4.0), places=12)
            self.assertEqual(beta, 0.13)
            with self.assertRaises(ValueError):
                models.itu841.get_parameters("global", eff)

    def test_version_4_constant_trans_horizon_and_table_1(self):
        # P.841-4 (2005-03): constant global trans-horizon (2.85, 0.13); adds global rain-rate subregions, Kyrgyzstan, China
        models.itu841.change_version(4)
        self.assertEqual(models.itu841.get_version(), 4)
        self.assertEqual(len(models.itu841._ITU841_4._table_1), 53)

        # Global trans-horizon land/sea are constant (2.85, 0.13) without requiring N_s
        for eff in ("trans_horizon_land", "trans_horizon_sea"):
            self.assertEqual(models.itu841.get_parameters("global", eff), (2.85, 0.13))
            self.assertEqual(models.itu841.get_parameters("global", eff, N_s=300.0), (2.85, 0.13))

        # Global rain_rate was replaced by two climatic subregions in P.841-4
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("global", "rain_rate")
        self.assertEqual(models.itu841.get_parameters("tropical_temperate_frequent_rain", "rain_rate"), (2.82, 0.15))
        self.assertEqual(models.itu841.get_parameters("dry_temperate_polar_desert", "rain_rate"), (4.48, 0.11))

        # Kyrgyzstan & China entries introduced in P.841-4
        self.assertEqual(models.itu841.get_parameters("kyrgyzstan_flat", "rain_rate"), (5.95, 0.09))
        self.assertEqual(models.itu841.get_parameters("kyrgyzstan_mountainous", "rain_rate"), (6.70, 0.10))
        self.assertEqual(models.itu841.get_parameters("kyrgyzstan_ysyk_kol", "rain_rate"), (4.73, 0.14))
        self.assertEqual(models.itu841.get_parameters("china_south", "rain_rate"), (3.12, 0.15))
        self.assertEqual(models.itu841.get_parameters("china_north", "rain_rate"), (4.12, 0.13))
        self.assertEqual(models.itu841.get_parameters("china_desert", "rain_rate"), (5.40, 0.10))

        # Verify P.841-4 Equations (5), (6), (7)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=2.85, beta=0.13).value, 0.30, places=2)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=2.82, beta=0.15).value, 0.30, places=2)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=4.48, beta=0.11).value, 0.19, places=2)

    def test_version_3_table_1_russia_brazil_and_australia(self):
        # P.841-3 (2003-04): 46 entries; single global rain_rate; adds Russia (7) & Brazil (4); updates Australia (3)
        models.itu841.change_version(3)
        self.assertEqual(models.itu841.get_version(), 3)
        self.assertEqual(len(models.itu841._ITU841_3._table_1), 46)

        self.assertEqual(models.itu841.get_parameters("global", "rain_rate"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("global", "trans_horizon_land"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("russia_north_european", "rain_rate"), (4.57, 0.10))
        self.assertEqual(models.itu841.get_parameters("russia_middle_siberian_jakutia", "rain_rate"), (5.04, 0.11))
        self.assertEqual(models.itu841.get_parameters("brazil_equatorial", "rain_rate"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("brazil_tropical_maritime", "rain_rate"), (2.25, 0.21))
        self.assertEqual(models.itu841.get_parameters("brazil_tropical_inland", "rain_rate"), (3.00, 0.13))
        self.assertEqual(models.itu841.get_parameters("brazil_subtropical", "rain_rate"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("australia_temperate_coastal", "rain_rate"), (2.65, 0.17))
        self.assertEqual(models.itu841.get_parameters("australia_subtropical_coastal", "rain_rate"), (3.15, 0.15))
        self.assertEqual(models.itu841.get_parameters("australia_tropical_arid", "rain_rate"), (4.35, 0.12))

        # Entries added in P.841-4 must not exist in P.841-3
        for reg in ("tropical_temperate_frequent_rain", "dry_temperate_polar_desert", "kyrgyzstan_flat", "china_south"):
            with self.assertRaises(ValueError):
                models.itu841.get_parameters(reg, "rain_rate")

    def test_version_2_table_1_uk_korea_and_early_australia(self):
        # P.841-2 (2001-02): 35 entries; adds UK 40/50 GHz & South Korea; early Australia; no Russia/Brazil rain_rate
        models.itu841.change_version(2)
        self.assertEqual(models.itu841.get_version(), 2)
        self.assertEqual(len(models.itu841._ITU841_2._table_1), 35)

        self.assertEqual(models.itu841.get_parameters("europe_uk_40_50ghz", "rain_slant"), (2.54, 0.13))
        self.assertEqual(models.itu841.get_parameters("south_korea", "rain_rate"), (4.6, 0.12))
        self.assertEqual(models.itu841.get_parameters("australia_temperate_coastal", "rain_rate"), (2.25, 0.21))
        self.assertEqual(models.itu841.get_parameters("australia_subtropical_coastal", "rain_rate"), (3.01, 0.15))
        self.assertEqual(models.itu841.get_parameters("australia_tropical_arid", "rain_rate"), (4.35, 0.11))

        # Russia (rain_rate) and Brazil were added in P.841-3
        for reg in ("russia_north_european", "brazil_equatorial"):
            with self.assertRaises(ValueError):
                models.itu841.get_parameters(reg, "rain_rate")

    def test_version_1_table_1_split_sea_and_rain_rate(self):
        # P.841-1 (1999-10): 33 entries; introduces rain_rate column & splits NW Europe sea trans-horizon
        models.itu841.change_version(1)
        self.assertEqual(models.itu841.get_version(), 1)
        self.assertEqual(len(models.itu841._ITU841_1._table_1), 33)

        self.assertEqual(models.itu841.get_parameters("global", "rain_rate"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("europe_north_west_1.3ghz", "trans_horizon_sea"), (4.9, 0.11))
        self.assertEqual(models.itu841.get_parameters("europe_north_west_11ghz", "trans_horizon_sea"), (3.7, 0.19))
        self.assertEqual(models.itu841.get_parameters("australia_temperate_coastal", "rain_rate"), (2.25, 0.21))
        self.assertEqual(models.itu841.get_parameters("australia_subtropical_coastal", "rain_rate"), (3.01, 0.15))
        self.assertEqual(models.itu841.get_parameters("australia_tropical_arid", "rain_rate"), (4.35, 0.11))

        # Unsplit NW Europe sea entry was replaced in P.841-1; UK 40/50 GHz and South Korea were added in P.841-2
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("europe_north_west", "trans_horizon_sea")
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("europe_uk_40_50ghz", "rain_slant")
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("south_korea", "rain_rate")

    def test_version_0_table_1_and_all_versions_roundtrip(self):
        # P.841-0 (1992-03): 28 entries; no rain_rate column; unsplit NW Europe sea trans-horizon (5.0, 0.11)
        models.itu841.change_version(0)
        self.assertEqual(models.itu841.get_version(), 0)
        self.assertEqual(len(models.itu841._ITU841_0._table_1), 28)

        self.assertEqual(models.itu841.get_parameters("europe_north_west", "trans_horizon_sea"), (5.0, 0.11))
        self.assertEqual(models.itu841.get_parameters("global", "trans_horizon_land"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("global", "trans_horizon_sea"), (2.85, 0.13))

        # No rain_rate column or split NW Europe sea entries in P.841-0
        for reg, eff in (
            ("global", "rain_rate"),
            ("australia_temperate_coastal", "rain_rate"),
            ("europe_north_west_1.3ghz", "trans_horizon_sea"),
            ("europe_north_west_11ghz", "trans_horizon_sea"),
        ):
            with self.assertRaises(ValueError):
                models.itu841.get_parameters(reg, eff)

        # Verify P.841-0 continuous Eq. (2) matching Fig. 1 and Eq. (5)
        self.assertAlmostEqual(models.itu841.conversion_factor(30.0).value, 2.85 * (3.0 ** (-0.13)), places=12)
        self.assertAlmostEqual(models.itu841.conversion_factor(100.0).value, 1.0, places=12)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0).value, 0.30, places=2)

        # Verify metadata, Table 1 counts, and exact roundtrip across all 8 versions (0..7)
        expected_meta = {
            0: (1992, 3, 28),
            1: (1999, 10, 33),
            2: (2001, 2, 35),
            3: (2003, 4, 46),
            4: (2005, 3, 53),
            5: (2016, 9, 51),
            6: (2019, 8, 51),
            7: (2022, 8, 51),
        }
        p_test = np.array([1e-6, 0.01, 1.0, 3.0, 10.0])
        for version, (year, month, n_static) in expected_meta.items():
            models.itu841.change_version(version)
            inst = getattr(models.itu841, "__model").instance
            self.assertEqual((inst.__version__, inst.year, inst.month), (version, year, month))
            self.assertEqual(len(inst._table_1), n_static)
            for (reg, eff), (q1_exp, beta_exp) in inst._table_1.items():
                q1, beta = models.itu841.get_parameters(reg, eff)
                self.assertEqual((q1, beta), (q1_exp, beta_exp))
                pw = models.itu841.annual_to_worst_month(p_test, Q_1=q1, beta=beta)
                p_back = models.itu841.worst_month_to_annual(pw, Q_1=q1, beta=beta)
                # Only assert roundtrip where pw did not saturate at 100%
                unsat = pw.value < 100.0
                np.testing.assert_allclose(p_back.value[unsat], p_test[unsat], atol=1e-10, rtol=1e-10)

        # Input type preservation (scalar, list, Quantity)
        models.itu841.change_version(0)
        self.assertEqual(models.itu841.conversion_factor(1.0 * u.pct).value, 2.85)
        res_list = models.itu841.annual_to_worst_month([0.1, 1.0])
        self.assertEqual(res_list.shape, (2,))
        self.assertEqual(res_list.unit, u.pct)


class TestFunctionsRecommendation525(HermeticTestCase):
    MODEL_VERSIONS = {"itu525": 5}

    def setUp(self):
        super().setUp()
        self.versions = [5, 4, 3, 2, 1, 0]

    @staticmethod
    def test_all_functions_525():
        f = 10.0 * u.GHz
        d = 100.0 * u.km
        eirp = 100.0 * u.W
        sigma = 10.0 * u.m**2
        models.itu525.free_space_basic_transmission_loss(f, d)
        if models.itu525.get_version() >= 1:
            models.itu525.free_space_radar_loss(f, d, sigma)
        models.itu525.free_space_field_strength(eirp, d)
        models.itu525.free_space_power_flux_density(eirp, d)
        models.itu525.free_space_received_power(eirp, f, d)

    def test_525(self):
        for version in self.versions:
            models.itu525.change_version(version)
            self.test_all_functions_525()
            self.assertEqual(models.itu525.get_version(), version)

    def test_free_space_equations_units_and_identities(self):
        # Eq. (5) & Eq. (6): 1 GHz at 1 km -> 92.4478 dB (Eq. 6 practical constant: 92.4 dB)
        L_bf = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km)
        self.assertAlmostEqual(L_bf.value, 92.44778322, places=6)
        self.assertAlmostEqual(L_bf.value, 32.4 + 20.0 * np.log10(1000.0) + 20.0 * np.log10(1.0), delta=0.05)

        # Unit invariance: MHz/Hz and m/km produce identical results
        L_mhz_m = models.itu525.free_space_basic_transmission_loss(1000.0 * u.MHz, 1000.0 * u.m)
        self.assertAlmostEqual(L_bf.value, L_mhz_m.value, places=12)

        # Scaling: doubling distance or frequency adds 20*log10(2) dB
        L_2d = models.itu525.free_space_basic_transmission_loss(1.0, 2.0)
        self.assertAlmostEqual(L_2d.value - L_bf.value, 20.0 * np.log10(2.0), places=12)

        # Eq. (7): radar loss scales as 40*log10(d) and -10*log10(sigma)
        L_br = models.itu525.free_space_radar_loss(1.0 * u.GHz, 10.0 * u.km, 1.0 * u.m**2)
        eq7_approx = 103.4 + 20.0 * np.log10(1000.0) + 40.0 * np.log10(10.0) - 10.0 * np.log10(1.0)
        self.assertAlmostEqual(L_br.value, eq7_approx, delta=0.05)
        L_br_2d = models.itu525.free_space_radar_loss(1.0, 20.0, 10.0)
        self.assertAlmostEqual(L_br_2d.value - L_br.value, 40.0 * np.log10(2.0) - 10.0, places=12)

        # Eqs. (1)-(4) & (8)-(11) exact physical consistency
        eirp = 1.0 * u.kW
        d = 10.0 * u.km
        f = 12.0 * u.GHz
        e_field = models.itu525.free_space_field_strength(eirp, d)
        pfd = models.itu525.free_space_power_flux_density(eirp, d)
        p_r = models.itu525.free_space_received_power(eirp, f, d)
        L_bf_12 = models.itu525.free_space_basic_transmission_loss(f, d)

        # Eq. (2): e_mV/m = 173 * sqrt(p_kW) / d_km (~17.32 mV/m)
        self.assertAlmostEqual(e_field.to(u.mV / u.m).value, 173.20508076 * np.sqrt(1.0) / 10.0, places=6)
        # Eq. (3): s = e^2 / (120 * pi)
        self.assertAlmostEqual(pfd.to(u.W / u.m**2).value, (e_field.to(u.V / u.m).value ** 2) / (120.0 * np.pi), places=14)
        # Eq. (4)-(5): 10*log10(eirp / p_r) == L_bf
        self.assertAlmostEqual(10.0 * np.log10((eirp / p_r).to(u.dimensionless_unscaled).value), L_bf_12.value, places=11)

        # Vectorized broadcasting
        f_arr = np.array([1.0, 10.0, 30.0]) * u.GHz
        L_arr = models.itu525.free_space_basic_transmission_loss(f_arr, 35786.0 * u.km)
        self.assertEqual(L_arr.shape, (3,))

        # Domain validation errors
        with self.assertRaises(ValueError):
            models.itu525.free_space_basic_transmission_loss(0.0, 1.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_basic_transmission_loss(1.0, -5.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_radar_loss(1.0, 1.0, 0.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_field_strength(-1.0, 1.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_power_flux_density(-1.0, 1.0)
        with self.assertRaises(ValueError):
            models.itu525.free_space_received_power(-1.0, 1.0, 1.0)

    def test_historical_versions_parity_and_constants(self):
        f = np.array([0.3, 1.0, 12.0]) * u.GHz
        d = 10.0 * u.km
        eirp = 500.0 * u.W
        sigma = 5.0 * u.m**2

        models.itu525.change_version(5)
        ref_lbf = models.itu525.free_space_basic_transmission_loss(f, d).value
        ref_lbr = models.itu525.free_space_radar_loss(f, d, sigma).value
        ref_e = models.itu525.free_space_field_strength(eirp, d).value
        ref_s = models.itu525.free_space_power_flux_density(eirp, d).value
        ref_pr = models.itu525.free_space_received_power(eirp, f, d).value

        # P.525-4 (2019-08), P.525-3 (2016-11), and P.525-2 (1994-08): exact mathematical parity with P.525-5
        for ver in (4, 3, 2):
            models.itu525.change_version(ver)
            self.assertEqual(models.itu525.get_version(), ver)
            np.testing.assert_allclose(
                models.itu525.free_space_basic_transmission_loss(f, d).value, ref_lbf, rtol=0, atol=1e-14
            )
            np.testing.assert_allclose(models.itu525.free_space_radar_loss(f, d, sigma).value, ref_lbr, rtol=0, atol=1e-14)
            np.testing.assert_allclose(models.itu525.free_space_field_strength(eirp, d).value, ref_e, rtol=0, atol=1e-14)
            np.testing.assert_allclose(models.itu525.free_space_power_flux_density(eirp, d).value, ref_s, rtol=0, atol=1e-14)
            np.testing.assert_allclose(models.itu525.free_space_received_power(eirp, f, d).value, ref_pr, rtol=0, atol=1e-14)
            # Eq. (4) printed constant 32.4 and Eq. (6) constant 103.4
            lbf_1_1 = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km).value
            self.assertAlmostEqual(lbf_1_1, 32.4 + 20.0 * np.log10(1000.0), delta=0.05)
            lbr_1_10 = models.itu525.free_space_radar_loss(1.0 * u.GHz, 10.0 * u.km, 1.0 * u.m**2).value
            self.assertAlmostEqual(lbr_1_10, 103.4 + 20.0 * np.log10(1000.0) + 40.0 * np.log10(10.0), delta=0.05)

        # P.525-1 (1982-07, CCIR Rec. 525-1): introduced §3 radar loss; exact primary Eq. (3) parity
        models.itu525.change_version(1)
        self.assertEqual(models.itu525.get_version(), 1)
        np.testing.assert_allclose(models.itu525.free_space_basic_transmission_loss(f, d).value, ref_lbf, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_radar_loss(f, d, sigma).value, ref_lbr, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_field_strength(eirp, d).value, ref_e, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_power_flux_density(eirp, d).value, ref_s, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_received_power(eirp, f, d).value, ref_pr, rtol=0, atol=1e-14)
        # Eq. (4) printed constant 32.5 (within 0.06 dB of exact 32.4478) and Eq. (6) constant 103.4
        lbf_1_1 = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km).value
        self.assertAlmostEqual(lbf_1_1, 32.5 + 20.0 * np.log10(1000.0), delta=0.06)
        lbr_1_10 = models.itu525.free_space_radar_loss(1.0 * u.GHz, 10.0 * u.km, 1.0 * u.m**2).value
        self.assertAlmostEqual(lbr_1_10, 103.4 + 20.0 * np.log10(1000.0) + 40.0 * np.log10(10.0), delta=0.05)

        # P.525-0 (1978-07, CCIR Rec. 525): no §3 radar equation; exact primary Eq. (3) parity for other 4 functions
        models.itu525.change_version(0)
        self.assertEqual(models.itu525.get_version(), 0)
        np.testing.assert_allclose(models.itu525.free_space_basic_transmission_loss(f, d).value, ref_lbf, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_field_strength(eirp, d).value, ref_e, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_power_flux_density(eirp, d).value, ref_s, rtol=0, atol=1e-14)
        np.testing.assert_allclose(models.itu525.free_space_received_power(eirp, f, d).value, ref_pr, rtol=0, atol=1e-14)
        # Eq. (4) printed constant 32.45 (within 0.005 dB of exact 32.4478)
        lbf_1_1 = models.itu525.free_space_basic_transmission_loss(1.0 * u.GHz, 1.0 * u.km).value
        self.assertAlmostEqual(lbf_1_1, 32.45 + 20.0 * np.log10(1000.0), delta=0.005)
        # Radar free-space loss was not defined in P.525-0 (introduced in P.525-1)
        with self.assertRaises(NotImplementedError):
            models.itu525.free_space_radar_loss(f, d, sigma)


class TestFunctionsRecommendation2108(HermeticTestCase):
    MODEL_VERSIONS = {"itu2108": 2}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1, 2]

    @staticmethod
    def test_all_functions_2108():
        f = 10.0 * u.GHz
        d = 1.0 * u.km
        el = 20.0 * u.deg
        p = 50.0
        h = 2.0 * u.m

        models.itu2108.clutter_loss_height_gain(1.5 * u.GHz, h, "suburban")
        models.itu2108.clutter_loss_terrestrial(f, d, p)
        models.itu2108.clutter_loss_earth_space(f, el, p, h=h, h_m=15.0 * u.m)

    def test_2108(self):
        for version in self.versions:
            models.itu2108.change_version(version)
            self.test_all_functions_2108()
            self.assertEqual(models.itu2108.get_version(), version)

    def test_height_gain_units_categories_and_edge_cases(self):
        # Antenna at or above representative clutter height -> 0 dB
        self.assertEqual(models.itu2108.clutter_loss_height_gain(1.5, 10.0, "suburban").value, 0.0)
        self.assertEqual(models.itu2108.clutter_loss_height_gain(1.5, 25.0, "dense urban").value, 0.0)

        # String aliases match numeric codes and units convert cleanly (MHz vs GHz)
        v_num = models.itu2108.clutter_loss_height_gain(1.5, 2.0, 4)
        v_str = models.itu2108.clutter_loss_height_gain(1500.0 * u.MHz, 2.0 * u.m, "urban")
        self.assertAlmostEqual(v_num.value, v_str.value, places=12)

        # Invalid clutter_type raises ValueError or TypeError
        with self.assertRaises(ValueError):
            models.itu2108.clutter_loss_height_gain(1.5, 2.0, 9)
        with self.assertRaises(ValueError):
            models.itu2108.clutter_loss_height_gain(1.5, 2.0, "unknown")
        with self.assertRaises(TypeError):
            models.itu2108.clutter_loss_height_gain(1.5, 2.0, 1.5)

    def test_terrestrial_distance_cap_and_vectorization(self):
        # Losses for d >= 2 km are capped at d = 2 km
        l_2km = models.itu2108.clutter_loss_terrestrial(10.0, 2.0, 50.0).value
        l_10km = models.itu2108.clutter_loss_terrestrial(10.0, 10.0, 50.0).value
        self.assertAlmostEqual(l_2km, l_10km, places=12)

        # Array broadcasting and unit conversion (m vs km)
        f_arr = np.array([2.0, 10.0, 30.0]) * u.GHz
        l_arr = models.itu2108.clutter_loss_terrestrial(f_arr, 650.0 * u.m, 50.0)
        self.assertEqual(l_arr.shape, (3,))
        self.assertAlmostEqual(
            l_arr[1].value,
            models.itu2108.clutter_loss_terrestrial(10.0, 0.65, 50.0).value,
            places=12,
        )

    def test_v2_earth_space_scenarios_probabilities_and_k0_limit(self):
        models.itu2108.change_version(2)

        # Scenario aliases match representative median clutter heights
        for name, hm_val in (("low-rise", 5.0), ("mid-rise", 15.0), ("high-rise", 25.0)):
            val_str = models.itu2108.clutter_loss_earth_space(20.0, 30.0, 50.0, h=1.5, h_m=name)
            val_num = models.itu2108.clutter_loss_earth_space(20.0, 30.0, 50.0, h=1.5, h_m=hm_val)
            self.assertAlmostEqual(val_str.value, val_num.value, places=12)

        with self.assertRaises(ValueError):
            models.itu2108.clutter_loss_earth_space(20.0, 30.0, 50.0, h_m="skyscraper")

        # Mid-rise k == 0 limit at h = 2.6 m evaluates cleanly without NaN/warnings
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            p_los = models.itu2108.los_probability(30.0, h=2.6, h_m="mid-rise")
            p_fc = models.itu2108.fresnel_clearance_probability(10.0, 30.0, h=2.6, h_m="mid-rise")
            l_ces = models.itu2108.clutter_loss_earth_space(10.0, 30.0, 50.0, h=2.6, h_m="mid-rise")
            self.assertEqual(len(w), 0)
        self.assertTrue(0.0 <= p_fc.value <= p_los.value <= 100.0)
        self.assertTrue(np.isfinite(l_ces.value))

        # Monotonicity in p across FcLoS, FoLoS, and NLoS regimes
        p_vec = np.array([0.5, 5.0, 20.0, 50.0, 80.0, 95.0, 99.0])
        l_vec = models.itu2108.clutter_loss_earth_space(10.0, 20.0, p_vec, h=1.5, h_m=15.0)
        self.assertEqual(l_vec.shape, p_vec.shape)
        self.assertTrue(np.all(np.diff(l_vec.value) >= -1e-12))

        # Radians match degrees
        l_rad = models.itu2108.clutter_loss_earth_space(10.0, np.deg2rad(20.0) * u.rad, 50.0, h=1.5, h_m=15.0)
        self.assertAlmostEqual(l_rad.value, l_vec[3].value, places=12)

        # v1 raises NotImplementedError for v2-only LoS/Fresnel probability helpers
        models.itu2108.change_version(1)
        with self.assertRaises(NotImplementedError):
            models.itu2108.los_probability(30.0)
        with self.assertRaises(NotImplementedError):
            models.itu2108.fresnel_clearance_probability(10.0, 30.0)

    def test_v0_terrestrial_and_version_parity(self):
        from scipy.special import erfinv

        models.itu2108.change_version(0)
        self.assertEqual(models.itu2108.get_version(), 0)
        inst = getattr(models.itu2108, "__model").instance
        self.assertEqual((inst.year, inst.month), (2017, 6))
        self.assertEqual(inst.link, "https://www.itu.int/rec/R-REC-P.2108-0-201706-S/en")

        # v0 raises NotImplementedError for v2-only LoS/Fresnel probability helpers
        with self.assertRaises(NotImplementedError):
            models.itu2108.los_probability(30.0)
        with self.assertRaises(NotImplementedError):
            models.itu2108.fresnel_clearance_probability(10.0, 30.0)

        # Constant sigma = 6 dB symmetry around p = 50%
        l_5 = models.itu2108.clutter_loss_terrestrial(16.0, 1.0, 5.0).value
        l_50 = models.itu2108.clutter_loss_terrestrial(16.0, 1.0, 50.0).value
        l_95 = models.itu2108.clutter_loss_terrestrial(16.0, 1.0, 95.0).value
        expected_offset = 6.0 * np.sqrt(2.0) * erfinv(1.0 - 2.0 * 0.05)
        self.assertAlmostEqual(l_50 - l_5, expected_offset, places=12)
        self.assertAlmostEqual(l_95 - l_50, expected_offset, places=12)

        # Asymptotic limit as d -> inf at p = 50% equals L_l = 23.5 + 9.6 * log10(f)
        for f_ghz in (2.0, 10.0, 40.0, 67.0):
            l_inf = models.itu2108.clutter_loss_terrestrial(f_ghz, 1e4, 50.0).value
            self.assertAlmostEqual(l_inf, 23.5 + 9.6 * np.log10(f_ghz), places=6)

        # No 2 km distance cap in P.2108-0 (loss keeps growing slightly beyond d = 2 km)
        l_2km_v0 = models.itu2108.clutter_loss_terrestrial(67.0, 2.0, 50.0).value
        l_10km_v0 = models.itu2108.clutter_loss_terrestrial(67.0, 10.0, 50.0).value
        self.assertGreater(l_10km_v0, l_2km_v0 + 0.2)

        # Units (MHz/GHz, m/km) and array broadcasting
        f_arr = np.array([2000.0, 16000.0, 67000.0]) * u.MHz
        l_arr = models.itu2108.clutter_loss_terrestrial(f_arr, 1000.0 * u.m, 50.0)
        self.assertEqual(l_arr.shape, (3,))
        self.assertAlmostEqual(l_arr[1].value, l_50, places=12)

        # Compare against P.2108-1: §3.2 diverges, while §3.1 and §3.3 match identically
        hg_v0 = [models.itu2108.clutter_loss_height_gain(1.5, 2.0, c).value for c in range(1, 6)]
        es_v0 = models.itu2108.clutter_loss_earth_space(30.0, np.array([5.0, 30.0, 80.0]), 50.0).value
        terr_v0 = models.itu2108.clutter_loss_terrestrial(40.0, 2.0, 50.0).value

        models.itu2108.change_version(1)
        hg_v1 = [models.itu2108.clutter_loss_height_gain(1.5, 2.0, c).value for c in range(1, 6)]
        es_v1 = models.itu2108.clutter_loss_earth_space(30.0, np.array([5.0, 30.0, 80.0]), 50.0).value
        terr_v1 = models.itu2108.clutter_loss_terrestrial(40.0, 2.0, 50.0).value

        np.testing.assert_allclose(hg_v0, hg_v1, atol=1e-12, rtol=1e-12)
        np.testing.assert_allclose(es_v0, es_v1, atol=1e-12, rtol=1e-12)
        self.assertGreater(abs(terr_v0 - terr_v1), 5.0)


class TestFunctionsRecommendation2109(HermeticTestCase):
    MODEL_VERSIONS = {"itu2109": 2}

    def setUp(self):
        super().setUp()
        self.versions = [2, 1, 0]

    @staticmethod
    def test_all_functions_2109():
        models.itu2109.building_entry_loss(28.0 * u.GHz, el=0.0 * u.deg, p=50.0, building_type="traditional")
        models.itu2109.building_entry_loss(28.0 * u.GHz, el=30.0 * u.deg, p=90.0, building_type="thermally-efficient")

    def test_2109(self):
        for version in self.versions:
            models.itu2109.change_version(version)
            self.test_all_functions_2109()
            self.assertEqual(models.itu2109.get_version(), version)

    def test_building_entry_loss_properties_units_and_validation(self):
        # Thermally-efficient buildings have higher median loss than traditional
        l_trad = models.itu2109.building_entry_loss(10.0, el=0.0, p=50.0, building_type="traditional")
        l_te = models.itu2109.building_entry_loss(10.0, el=0.0, p=50.0, building_type="thermally-efficient")
        self.assertGreater(l_te.value, l_trad.value)

        # Elevation angle enters via |el| (symmetric for +/- elevation)
        l_pos = models.itu2109.building_entry_loss(28.0, el=30.0, p=50.0)
        l_neg = models.itu2109.building_entry_loss(28.0, el=-30.0, p=50.0)
        l_rad = models.itu2109.building_entry_loss(28000.0 * u.MHz, el=np.deg2rad(30.0) * u.rad, p=0.5 * u.one)
        self.assertAlmostEqual(l_pos.value, l_neg.value, places=12)
        self.assertAlmostEqual(l_pos.value, l_rad.value, places=12)
        self.assertGreater(l_pos.value, models.itu2109.building_entry_loss(28.0, el=0.0, p=50.0).value)

        # Monotonicity in probability p and vectorized broadcasting
        p_arr = np.array([1.0, 10.0, 50.0, 90.0, 99.0])
        l_arr = models.itu2109.building_entry_loss(28.0, el=15.0, p=p_arr)
        self.assertEqual(l_arr.shape, p_arr.shape)
        self.assertTrue(np.all(np.diff(l_arr.value) > 0.0))

        # Aliases and invalid inputs
        self.assertAlmostEqual(
            models.itu2109.building_entry_loss(5.0, building_type="te").value,
            models.itu2109.building_entry_loss(5.0, building_type="thermally_efficient").value,
            places=12,
        )
        with self.assertRaises(ValueError):
            models.itu2109.building_entry_loss(5.0, building_type="glass")
        with self.assertRaises(TypeError):
            models.itu2109.building_entry_loss(5.0, building_type=1)
        for bad_p in (0.0, 100.0, -5.0, 105.0):
            with self.assertRaises(ValueError):
                models.itu2109.building_entry_loss(5.0, p=bad_p)

    def test_p2109_1_metadata_analytical_and_parity(self):
        models.itu2109.change_version(1)
        self.assertEqual(models.itu2109.get_version(), 1)
        inst = getattr(models.itu2109, "__model").instance
        self.assertEqual(inst.year, 2019)
        self.assertEqual(inst.month, 8)
        self.assertEqual(inst.link, "https://www.itu.int/rec/R-REC-P.2109-1-201908-S/en")

        # Analytical closed-form checks at f=1 GHz (log10(f)=0), el=0, p=50% (F^-1=0)
        expected_trad_1ghz = 10.0 * np.log10(10.0 ** (0.1 * 12.64) + 10.0 ** (0.1 * 9.1) + 10.0 ** (0.1 * -3.0))
        expected_te_1ghz = 10.0 * np.log10(10.0 ** (0.1 * 28.19) + 10.0 ** (0.1 * 27.8) + 10.0 ** (0.1 * -3.0))
        self.assertAlmostEqual(
            models.itu2109.building_entry_loss(1.0, el=0.0, p=50.0, building_type="traditional").value,
            expected_trad_1ghz,
            places=12,
        )
        self.assertAlmostEqual(
            models.itu2109.building_entry_loss(1.0, el=0.0, p=50.0, building_type="thermally-efficient").value,
            expected_te_1ghz,
            places=12,
        )

        # Non-zero elevation (el=30 deg -> L_e = 6.36 dB) at f=10 GHz (log10(f)=1), p=50%
        expected_trad_10ghz_el30 = 10.0 * np.log10(
            10.0 ** (0.1 * (12.64 + 3.72 + 0.96 + 0.212 * 30.0)) + 10.0 ** (0.1 * (9.1 - 3.0)) + 10.0 ** (0.1 * -3.0)
        )
        self.assertAlmostEqual(
            models.itu2109.building_entry_loss(10.0, el=-30.0, p=50.0, building_type="traditional").value,
            expected_trad_10ghz_el30,
            places=12,
        )

        # Exact parity with P.2109-2 across frequencies, elevations, probabilities, and building types
        f_grid = np.array([0.1, 1.0, 10.0, 28.0, 100.0])[:, None, None]
        el_grid = np.array([0.0, 30.0, 60.0])[None, :, None]
        p_grid = np.array([1.0, 50.0, 99.0])[None, None, :]
        for btype in ("traditional", "thermally-efficient"):
            models.itu2109.change_version(1)
            v1 = models.itu2109.building_entry_loss(f_grid, el=el_grid, p=p_grid, building_type=btype).value
            models.itu2109.change_version(2)
            v2 = models.itu2109.building_entry_loss(f_grid, el=el_grid, p=p_grid, building_type=btype).value
            np.testing.assert_array_equal(v1, v2)

    def test_p2109_0_metadata_analytical_and_parity(self):
        models.itu2109.change_version(0)
        self.assertEqual(models.itu2109.get_version(), 0)
        inst = getattr(models.itu2109, "__model").instance
        self.assertEqual(inst.year, 2017)
        self.assertEqual(inst.month, 6)
        self.assertEqual(inst.link, "https://www.itu.int/rec/R-REC-P.2109-0-201706-S/en")

        # Analytical closed-form checks across Fig. 1 frequency span (0.1 GHz, 1 GHz, 100 GHz) at p=50%
        # f=0.1 GHz (log10(f)=-1), el=0, traditional: L_h = 12.64 - 3.72 + 0.96 = 9.88, mu_2 = 9.1 + 3.0 = 12.1
        expected_trad_01ghz = 10.0 * np.log10(10.0 ** (0.1 * 9.88) + 10.0 ** (0.1 * 12.1) + 10.0 ** (0.1 * -3.0))
        self.assertAlmostEqual(
            models.itu2109.building_entry_loss(0.1, el=0.0, p=50.0, building_type="traditional").value,
            expected_trad_01ghz,
            places=12,
        )
        # f=100 GHz (log10(f)=2), el=45 deg, thermally-efficient:
        # L_h = 28.19 - 6.00 + 33.92 = 56.11, L_e = 0.212 * 45 = 9.54, mu_2 = 27.8 - 5.8 = 22.0
        expected_te_100ghz_el45 = 10.0 * np.log10(10.0 ** (0.1 * (56.11 + 9.54)) + 10.0 ** (0.1 * 22.0) + 10.0 ** (0.1 * -3.0))
        self.assertAlmostEqual(
            models.itu2109.building_entry_loss(100.0, el=45.0, p=50.0, building_type="thermally-efficient").value,
            expected_te_100ghz_el45,
            places=12,
        )

        # Exact parity across P.2109-0, P.2109-1, and P.2109-2
        f_grid = np.array([0.08, 0.1, 1.0, 10.0, 28.0, 100.0])[:, None, None]
        el_grid = np.array([0.0, 30.0, 60.0])[None, :, None]
        p_grid = np.array([1.0, 50.0, 99.0])[None, None, :]
        for btype in ("traditional", "thermally-efficient"):
            models.itu2109.change_version(0)
            v0 = models.itu2109.building_entry_loss(f_grid, el=el_grid, p=p_grid, building_type=btype).value
            models.itu2109.change_version(1)
            v1 = models.itu2109.building_entry_loss(f_grid, el=el_grid, p=p_grid, building_type=btype).value
            models.itu2109.change_version(2)
            v2 = models.itu2109.building_entry_loss(f_grid, el=el_grid, p=p_grid, building_type=btype).value
            np.testing.assert_array_equal(v0, v1)
            np.testing.assert_array_equal(v0, v2)


class TestFunctionsRecommendation1815(HermeticTestCase):
    MODEL_VERSIONS = {"itu1815": 1}

    # Official SG3 ValEx P.1815-1 DIFF-ATT inputs
    _P_GRID = np.array([5.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
    _A1_GRID = np.array(
        [
            1.74713409666971,
            2.52634649999471,
            3.3442580637972,
            5.26764372987366,
            8.92924627793825,
            12.2231298071711,
            15.2263617453059,
            21.2127436404787,
            28.2951690569083,
            34.1693172781348,
            39.1655222024612,
            48.1804262969282,
            57.3882855495233,
            63.9627630222241,
            68.8619439744163,
            76.1821692561692,
        ]
    )
    _A2_GRID = np.array(
        [
            1.79314007006043,
            2.59166056276219,
            3.42944654787248,
            5.39840552587587,
            9.16098855989742,
            12.5392297577638,
            15.6145580843497,
            21.7335329208538,
            28.9575156543922,
            34.9384827185333,
            40.0185970355149,
            49.1690402173951,
            58.4929456432785,
            65.1340287875149,
            70.0717065803952,
            77.4237517111765,
        ]
    )

    def setUp(self):
        super().setUp()
        self.versions = [1]

    @classmethod
    def test_all_functions_1815(cls):
        models.itu1815.rain_correlation(30.24 * u.km)
        models.itu1815.attenuation_correlation(30.24 * u.km)
        p1 = models.itu1815.lognormal_rain_parameters(
            P_rain=3.75447856475501,
            P_dist=cls._P_GRID,
            A_dist=cls._A1_GRID,
        )
        p2 = models.itu1815.lognormal_rain_parameters(
            P_rain=4.00992699332644,
            P_dist=cls._P_GRID,
            A_dist=cls._A2_GRID,
        )
        models.itu1815.joint_rain_attenuation_probability(3.0 * u.dB, 5.0 * u.dB, d=30.24 * u.km, params1=p1, params2=p2)
        models.itu1815.differential_rain_attenuation_probability(
            3.0 * u.dB,
            7.0 * u.dB,
            d_threshold=5.0 * u.dB,
            d=30.24 * u.km,
            params1=p1,
            params2=p2,
            lat1=-22.9,
            el1=55.1341018794314,
            P_dist1=cls._P_GRID,
            A_dist1=cls._A1_GRID,
        )
        models.itu1815.differential_rain_attenuation_probability(
            3.0 * u.dB,
            7.0 * u.dB,
            c=2.0 * u.dB,
            d=30.24 * u.km,
            params1=p1,
            params2=p2,
            lat1=-22.9,
            el1=55.1341018794314,
            P_dist1=cls._P_GRID,
            A_dist1=cls._A1_GRID,
        )

    def test_1815(self):
        for version in self.versions:
            models.itu1815.change_version(version)
            self.test_all_functions_1815()
            self.assertEqual(models.itu1815.get_version(), version)

    def test_correlations_equations_units_and_vectorization(self):
        # Annex 2 Eq. (3) and Eq. (5) boundary values and unit conversions
        self.assertAlmostEqual(float(models.itu1815.rain_correlation(0.0)), 1.0, places=15)
        self.assertAlmostEqual(float(models.itu1815.attenuation_correlation(0.0)), 1.0, places=15)

        d_km = 30.24
        self.assertAlmostEqual(float(models.itu1815.rain_correlation(d_km)), 0.722317218102026, places=14)
        self.assertAlmostEqual(float(models.itu1815.attenuation_correlation(d_km)), 0.402832188745961, places=14)
        self.assertAlmostEqual(
            float(models.itu1815.rain_correlation(d_km * 1000.0 * u.m)),
            float(models.itu1815.rain_correlation(d_km * u.km)),
            places=14,
        )
        self.assertAlmostEqual(
            float(models.itu1815.attenuation_correlation(d_km * 1000.0 * u.m)),
            float(models.itu1815.attenuation_correlation(d_km * u.km)),
            places=14,
        )

        # Monotonically decreasing with distance and supports vector inputs
        d_vec = np.array([0.0, 10.0, 30.24, 100.0, 500.0]) * u.km
        rho_r = models.itu1815.rain_correlation(d_vec)
        rho_a = models.itu1815.attenuation_correlation(d_vec)
        self.assertEqual(rho_r.shape, d_vec.shape)
        self.assertEqual(rho_a.shape, d_vec.shape)
        self.assertTrue(np.all(np.diff(rho_r) < 0.0))
        self.assertTrue(np.all(np.diff(rho_a) < 0.0))

        with self.assertRaises(ValueError):
            models.itu1815.rain_correlation(-1.0)
        with self.assertRaises(ValueError):
            models.itu1815.attenuation_correlation(-0.1)

    def test_valex_official_diff_att_exact_match(self):
        # Verify all intermediate and final quantities from SG3 ValEx P.1815-1 DIFF-ATT
        p1 = models.itu1815.lognormal_rain_parameters(
            P_rain=3.75447856475501,
            P_dist=self._P_GRID,
            A_dist=self._A1_GRID,
        )
        p2 = models.itu1815.lognormal_rain_parameters(
            P_rain=4.00992699332644,
            P_dist=self._P_GRID,
            A_dist=self._A2_GRID,
        )
        self.assertAlmostEqual(p1[0], 1.3602005650247, places=12)
        self.assertAlmostEqual(p1[1], 0.87201954641988, places=12)
        self.assertAlmostEqual(p1[3], 1.77991684003023, places=12)
        self.assertAlmostEqual(p2[0], 1.29469577768887, places=12)
        self.assertAlmostEqual(p2[1], 0.903707088183494, places=12)
        self.assertAlmostEqual(p2[3], 1.74953525721857, places=12)

        pr_ad = models.itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.24, params1=p1, params2=p2)
        pr_bd = models.itu1815.joint_rain_attenuation_probability(7.0, 5.0, d=30.24, params1=p1, params2=p2)
        self.assertAlmostEqual(pr_ad.value, 0.426474160068143, places=12)
        self.assertAlmostEqual(pr_bd.value, 0.215313079999987, places=12)

        pr_diff_d = models.itu1815.differential_rain_attenuation_probability(
            a=3.0,
            b=7.0,
            d_threshold=5.0,
            d=30.24,
            params1=p1,
            params2=p2,
            lat1=-22.9,
            el1=55.1341018794314,
            P_dist1=self._P_GRID,
            A_dist1=self._A1_GRID,
        )
        pr_diff_c = models.itu1815.differential_rain_attenuation_probability(
            a=3.0,
            b=7.0,
            c=2.0,
            d=30.24,
            params1=p1,
            params2=p2,
            lat1=-22.9,
            el1=55.1341018794314,
            P_dist1=self._P_GRID,
            A_dist1=self._A1_GRID,
        )
        self.assertAlmostEqual(pr_diff_d.value, 1.42809269975779, places=7)
        self.assertAlmostEqual(pr_diff_c.value, 1.25030623726039, places=7)

    def test_automatic_p618_worst_month_and_edge_cases(self):
        # Automatic P.618 / P.837 / WGS-84 distance mode (d=None)
        pr_annual = models.itu1815.differential_rain_attenuation_probability(
            a=3.0,
            b=7.0,
            c=2.0,
            lat1=-22.9,
            lon1=-47.2,
            el1=55.13,
            hs1=0.685,
            lat2=-22.69,
            lon2=-47.01,
            el2=55.17,
            hs2=0.584,
            f=29.8,
        )
        # Annex 1 Section 3 worst-month mode via ITU-R P.841 exceeds annual probability
        pr_wm = models.itu1815.differential_rain_attenuation_probability(
            a=3.0,
            b=7.0,
            c=2.0,
            lat1=-22.9,
            lon1=-47.2,
            el1=55.13,
            hs1=0.685,
            lat2=-22.69,
            lon2=-47.01,
            el2=55.17,
            hs2=0.584,
            f=29.8,
            worst_month=True,
        )
        self.assertGreater(pr_annual.value, 0.0)
        self.assertGreater(pr_wm.value, pr_annual.value)

        # Identical sites (d=0): rho_r=1, rho_a=1 => Pr(A1>=a1, A2>=a2) == Pr(A1>=max(a1,a2))
        p1 = models.itu1815.lognormal_rain_parameters(
            P_rain=3.75447856475501,
            P_dist=self._P_GRID,
            A_dist=self._A1_GRID,
        )
        j_coloc = models.itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=0.0, params1=p1, params2=p1)
        j_same = models.itu1815.joint_rain_attenuation_probability(5.0, 5.0, d=0.0, params1=p1, params2=p1)
        self.assertAlmostEqual(j_coloc.value, j_same.value, places=12)

        # Zero-width interval a == b gives 0%
        self.assertEqual(
            models.itu1815.differential_rain_attenuation_probability(5.0, 5.0, c=2.0, d=30.0, params1=p1, params2=p1).value,
            0.0,
        )

        # Dry site (P_rain = 0%) gives 0% joint and differential probability
        p_dry = models.itu1815.lognormal_rain_parameters(P_rain=0.0)
        self.assertEqual(p_dry[2].value, 0.0)
        self.assertEqual(
            models.itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.0, params1=p_dry, params2=p1).value,
            0.0,
        )

        # c >= a (so A1 - c <= 0 for part of the interval) evaluates cleanly
        pr_large_c = models.itu1815.differential_rain_attenuation_probability(
            a=2.0, b=6.0, c=4.0, d=30.24, params1=p1, params2=p1, Pr_a=2.8, Pr_b=0.9
        )
        self.assertTrue(0.0 <= pr_large_c.value <= 2.8)

        # Validation errors
        with self.assertRaises(ValueError):
            models.itu1815.differential_rain_attenuation_probability(7.0, 3.0, c=2.0, d=30.0, params1=p1, params2=p1)
        with self.assertRaises(ValueError):
            models.itu1815.differential_rain_attenuation_probability(3.0, 7.0, d=30.0, params1=p1, params2=p1)
        with self.assertRaises(ValueError):
            models.itu1815.differential_rain_attenuation_probability(
                3.0, 7.0, c=2.0, d_threshold=5.0, d=30.0, params1=p1, params2=p1
            )
        with self.assertRaises(ValueError):
            models.itu1815.differential_rain_attenuation_probability(
                3.0, 7.0, c=2.0, d=30.0, params1=p1, params2=p1, delta=0.0
            )


if __name__ == "__main__":
    # Create the test suite and run all the tests
    suite = suite()
    print("Test versioning of the code")
    print("------------------------")
    print(f"A total of {suite.countTestCases()} test-cases are going to be tested")
    sys.stdout.flush()
    test.TextTestRunner(verbosity=2).run(suite)
