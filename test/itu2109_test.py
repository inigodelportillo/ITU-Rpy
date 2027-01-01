import warnings

import numpy as np
import pytest
from astropy import units as u

from itur import models
from itur.models import itu2109

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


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


class TestChangeVersionValidation:
    @pytest.mark.parametrize(
        "bad_version",
        [False, True, np.bool_(False), np.bool_(True), 0.0, 1.0, 2.0, np.float64(2.0), "2", None],
    )
    def test_rejects_bool_float_and_non_int_versions(self, bad_version):
        with pytest.raises(TypeError, match="must be an integer"):
            itu2109.change_version(bad_version)

    @pytest.mark.parametrize("bad_version", [-1, 3, 99])
    def test_rejects_unsupported_int_versions(self, bad_version):
        with pytest.raises(ValueError, match="is not implemented"):
            itu2109.change_version(bad_version)

    @pytest.mark.parametrize("valid_version", [0, 1, 2, np.int64(0), np.int64(1), np.int64(2)])
    def test_accepts_int_and_numpy_integer_versions(self, valid_version):
        itu2109.change_version(valid_version)
        assert itu2109.get_version() == int(valid_version)


class TestProbabilityValidation:
    @pytest.mark.parametrize("version", [0, 1, 2])
    @pytest.mark.parametrize(
        "bad_p",
        [
            np.nan,
            [np.nan, 50.0],
            np.array([10.0, np.nan]),
            np.nan * u.pct,
            np.nan * u.one,
            np.inf,
            -np.inf,
            0.0,
            -0.0,
            100.0,
            -5.0,
            105.0,
            0.0 * u.one,
            1.0 * u.one,
            50.0 * u.one,
            [50.0, 100.0],
            [0.0, 50.0],
        ],
    )
    def test_invalid_probability_raises_value_error(self, version, bad_p):
        itu2109.change_version(version)
        with pytest.raises(ValueError, match="Probability 'p'"):
            itu2109.building_entry_loss(10.0, el=0.0, p=bad_p)


class TestNoneInputs:
    @pytest.mark.parametrize("version", [0, 1, 2])
    @pytest.mark.parametrize(
        ("f", "el", "p"),
        [
            (None, 0.0, 50.0),
            (10.0, None, 50.0),
            (10.0, 0.0, None),
        ],
    )
    def test_none_input_raises_type_error(self, version, f, el, p):
        itu2109.change_version(version)
        with pytest.raises(TypeError, match="must not be None"):
            itu2109.building_entry_loss(f, el=el, p=p)

    def test_none_inside_sequence_raises_value_error(self):
        with pytest.raises(ValueError, match="Frequency 'f'"):
            itu2109.building_entry_loss([10.0, None], el=0.0, p=50.0)
        with pytest.raises(ValueError, match="Elevation angle 'el'"):
            itu2109.building_entry_loss(10.0, el=[0.0, None], p=50.0)
        with pytest.raises(ValueError, match="Probability 'p'"):
            itu2109.building_entry_loss(10.0, el=0.0, p=[50.0, None])


class TestFrequencyValidation:
    @pytest.mark.parametrize("version", [0, 1, 2])
    @pytest.mark.parametrize(
        "bad_f",
        [
            0.0,
            -0.0,
            -1.0,
            -np.inf,
            np.inf,
            np.nan,
            [10.0, 0.0],
            [10.0, -2.0],
            [10.0, np.nan],
            [10.0, np.inf],
            0.0 * u.GHz,
            np.nan * u.MHz,
        ],
    )
    def test_non_positive_or_non_finite_frequency_raises_without_warning(self, version, bad_f):
        itu2109.change_version(version)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            with pytest.raises(ValueError, match="Frequency 'f'"):
                itu2109.building_entry_loss(bad_f, el=0.0, p=50.0)
        assert not caught


class TestElevationValidation:
    @pytest.mark.parametrize("version", [0, 1, 2])
    @pytest.mark.parametrize(
        "bad_el",
        [np.nan, np.inf, -np.inf, [0.0, np.nan], [0.0, np.inf], np.nan * u.rad],
    )
    def test_non_finite_elevation_raises_without_warning(self, version, bad_el):
        itu2109.change_version(version)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            with pytest.raises(ValueError, match="Elevation angle 'el'"):
                itu2109.building_entry_loss(10.0, el=bad_el, p=50.0)
        assert not caught


class TestExtrapolatedFrequencyWarnings:
    @pytest.mark.parametrize(
        ("f", "btype"),
        [
            (500.0, "traditional"),
            (1e-5, "traditional"),
            (1e-4, "thermally-efficient"),
            (50000.0, "thermally-efficient"),
        ],
    )
    def test_negative_sigma_frequency_warns_and_preserves_formula(self, f, btype):
        with pytest.warns(RuntimeWarning, match=r"sigma_1 or sigma_2"):
            val = itu2109.building_entry_loss(f, el=0.0, p=50.0, building_type=btype)
        assert np.isfinite(val.value)
        assert val.unit == u.dB

    @pytest.mark.parametrize("f", [0.05, 150.0])
    def test_out_of_range_positive_sigma_warns(self, f):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            val = itu2109.building_entry_loss(f, el=0.0, p=50.0, building_type="traditional")
        assert np.isfinite(val.value)
        assert len(caught) == 1
        assert issubclass(caught[0].category, RuntimeWarning)
        assert "0.08 GHz and 100 GHz" in str(caught[0].message)
        assert "sigma_1" not in str(caught[0].message)

    @pytest.mark.parametrize("f", [0.08, 1.0, 28.0, 100.0, 80.0 * u.MHz, 0.1 * u.THz])
    @pytest.mark.parametrize("btype", ["traditional", "thermally-efficient"])
    def test_in_range_frequencies_emit_no_warning_and_are_monotone_in_p(self, f, btype):
        p = np.array([0.01, 1.0, 10.0, 50.0, 90.0, 99.0, 99.99])
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = itu2109.building_entry_loss(f, el=0.0, p=p, building_type=btype)
        assert not caught
        assert np.all(np.diff(res.value) > 0.0)


class TestSpecFaithfulPropertiesPreserved:
    def test_negative_bel_at_low_probability_preserved(self):
        # P.2109 Eq. (1)-(4) intentionally allows negative BEL down to C = -3.0 dB at low p.
        val = itu2109.building_entry_loss(0.08, el=0.0, p=0.01, building_type="traditional")
        assert val.unit == u.dB
        assert -3.0 < val.value < -2.4

        floor_val = itu2109.building_entry_loss(0.08, el=0.0, p=np.nextafter(0.0, 1.0), building_type="traditional")
        assert np.isclose(floor_val.value, -3.0, atol=1e-12)

    def test_extreme_finite_elevation_and_probability_no_overflow(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            hi_el = itu2109.building_entry_loss(10.0, el=1e308, p=50.0)
            hi_p = itu2109.building_entry_loss(10.0, el=0.0, p=np.nextafter(100.0, 0.0))
        assert not caught
        assert np.isfinite(hi_el.value)
        assert np.isfinite(hi_p.value)

    def test_empty_array_returns_empty_quantity(self):
        empty = np.array([], dtype=float)
        res = itu2109.building_entry_loss(empty, el=0.0, p=50.0)
        assert res.shape == (0,)
        assert res.unit == u.dB

    def test_cross_version_parity(self):
        f = np.array([0.08, 1.0, 28.0, 100.0])[:, None, None]
        el = np.array([-30.0, 0.0, 45.0])[None, :, None]
        p = np.array([0.1, 50.0, 99.9])[None, None, :]
        results = {}
        for v in (0, 1, 2):
            itu2109.change_version(v)
            results[v] = itu2109.building_entry_loss(f, el=el, p=p, building_type="traditional").value
        np.testing.assert_array_equal(results[0], results[1])
        np.testing.assert_array_equal(results[0], results[2])
