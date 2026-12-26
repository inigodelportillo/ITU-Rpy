"""Regression tests for confirmed fuzz findings in itur.models.itu2109."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from astropy import units as u

from itur.models import itu2109


@pytest.fixture(autouse=True)
def _restore_version():
    original = itu2109.get_version()
    yield
    itu2109.change_version(original)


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
