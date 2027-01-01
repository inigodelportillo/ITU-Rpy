import warnings
from pathlib import Path

import numpy as np

import itur
from itur import models

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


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
