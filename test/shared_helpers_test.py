"""Unit tests for ``itur.constants``, ``itur.utils`` helpers, and ``itur.versioning``."""

from __future__ import annotations

import math
import subprocess
import sys

import astropy.units as u
import numpy as np
import pytest

import itur
from itur import constants, models, utils
from itur.versioning import VersionContext, resolve_version_class


class _DummyVersionedModel:
    """Minimal stand-in implementing ``get_version`` / ``change_version``."""

    __name__ = "dummy_model"

    def __init__(self, initial: int, valid: tuple[int, ...] = (1, 2, 3)) -> None:
        self._version = initial
        self._valid = valid
        self.calls: list[int] = []

    def get_version(self) -> int:
        return self._version

    def change_version(self, version: int) -> None:
        self.calls.append(version)
        if version not in self._valid:
            raise ValueError(f"Unsupported version {version}")
        self._version = version


class TestConstants:
    def test_constant_values(self) -> None:
        assert constants.EARTH_RADIUS_KM == 6371.0
        assert constants.EFFECTIVE_EARTH_RADIUS_KM == 8500.0
        assert constants.WATER_VAPOUR_GAS_CONST == 216.7

    def test_water_vapour_and_dry_air_pressure_scalar(self) -> None:
        e = constants.water_vapour_pressure(7.5, 288.15)
        assert math.isclose(e, 7.5 * 288.15 / 216.7, rel_tol=0.0, abs_tol=1e-15)
        p_dry = constants.dry_air_pressure(1013.25, 7.5, 288.15)
        assert math.isclose(p_dry, 1013.25 - e, rel_tol=0.0, abs_tol=1e-15)

    def test_dry_air_pressure_does_not_clamp(self) -> None:
        # Callers that want non-negative dry pressure clamp explicitly.
        assert constants.dry_air_pressure(5.0, 20.0, 300.0) < 0.0

    def test_array_support(self) -> None:
        rho = np.array([0.0, 7.5, 15.0])
        temp = np.array([288.15, 288.15, 300.0])
        p_tot = np.array([1013.25, 1013.25, 950.0])
        expected_e = rho * temp / 216.7
        np.testing.assert_array_equal(constants.water_vapour_pressure(rho, temp), expected_e)
        np.testing.assert_array_equal(constants.dry_air_pressure(p_tot, rho, temp), p_tot - expected_e)

    def test_zero_heavy_imports(self) -> None:
        from pathlib import Path

        for mod in (constants, itur.versioning):
            src = mod.__file__
            assert src is not None
            text = Path(src).read_text(encoding="utf-8")
            assert "import numpy" not in text
            assert "import astropy" not in text
            assert "import scipy" not in text


class TestPrepareLatLon:
    def test_scalar_and_list_output_type(self) -> None:
        lat_a, lon_a, t_scalar = utils.prepare_lat_lon(40.0, -3.0)
        assert lat_a.shape == (1, 1)
        assert lon_a.item() == 357.0
        assert t_scalar is float

        lat_b, lon_b, t_list = utils.prepare_lat_lon(40.0, [-3.0, 10.0])
        assert lat_b.shape == (1, 2)
        assert lon_b.shape == (1, 2)
        np.testing.assert_allclose(lon_b, [[357.0, 10.0]])
        assert t_list is list

    def test_signed_and_quantity_conversion(self) -> None:
        lat_a, lon_a, _ = utils.prepare_lat_lon(0.0 * u.rad, 270.0 * u.deg, signed=True)
        assert lat_a.item() == 0.0
        assert lon_a.item() == -90.0

        _, lon_b, _ = utils.prepare_lat_lon(0.0, 270.0, signed=True, safe_wrap=False)
        assert lon_b.item() == -90.0

    def test_broadcast_false_preserves_shapes(self) -> None:
        lat_a, lon_a, t_out = utils.prepare_lat_lon([10.0, 20.0], 30.0, broadcast=False)
        assert lat_a.shape == (1, 2)
        assert lon_a.shape == (1, 1)
        assert t_out is list

    def test_safe_wrap_handles_non_finite_without_warning(self) -> None:
        import warnings

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            _, lon_a, _ = utils.prepare_lat_lon([0.0, 0.0], [np.nan, np.inf], safe_wrap=True)
        assert caught == []
        assert np.all(np.isnan(lon_a))


class TestLogLinearInterpP:
    def test_endpoints_and_midpoint(self) -> None:
        assert math.isclose(utils.log_linear_interp_p(10.0, 20.0, 1.0, 1.0, 10.0), 10.0)
        assert math.isclose(utils.log_linear_interp_p(10.0, 20.0, 10.0, 1.0, 10.0), 20.0)
        geo_mid = math.sqrt(1.0 * 10.0)
        assert math.isclose(utils.log_linear_interp_p(10.0, 20.0, geo_mid, 1.0, 10.0), 15.0)

    def test_array_inputs(self) -> None:
        vb = np.array([1.0, 2.0])
        va = np.array([5.0, 6.0])
        got = utils.log_linear_interp_p(vb, va, np.sqrt(10.0), 1.0, 10.0)
        np.testing.assert_allclose(got, [3.0, 4.0])


class TestVersionContext:
    def test_normal_exit_restores_version(self) -> None:
        m = _DummyVersionedModel(3)
        with VersionContext(m, 1) as ctx:
            assert m.get_version() == 1
            assert "dummy_model" in repr(ctx)
        assert m.get_version() == 3

    def test_exception_exit_restores_version(self) -> None:
        m = _DummyVersionedModel(3)
        with pytest.raises(RuntimeError, match="boom"), VersionContext(m, 2):
            assert m.get_version() == 2
            raise RuntimeError("boom")
        assert m.get_version() == 3

    def test_nested_contexts_and_instance_reuse(self) -> None:
        m = _DummyVersionedModel(3)
        ctx = VersionContext(m, 2)
        with ctx:
            assert m.get_version() == 2
            with VersionContext(m, 1):
                assert m.get_version() == 1
                with ctx:
                    assert m.get_version() == 2
                assert m.get_version() == 1
            assert m.get_version() == 2
        assert m.get_version() == 3

    def test_noop_when_already_on_target_version(self) -> None:
        m = _DummyVersionedModel(2)
        with VersionContext(m, 2):
            assert m.get_version() == 2
        assert m.calls == []

    def test_invalid_version_restores_previous(self) -> None:
        m = _DummyVersionedModel(3)
        with pytest.raises(ValueError, match="Unsupported"), VersionContext(m, 99):
            pytest.fail("Should not enter context body")
        assert m.get_version() == 3

    def test_partial_mutation_before_error_restores_previous(self) -> None:
        class _MutatingFailModel(_DummyVersionedModel):
            def change_version(self, version: int) -> None:
                if version == 99:
                    self._version = 2
                    raise RuntimeError("partial failure")
                super().change_version(version)

        m = _MutatingFailModel(3)
        with pytest.raises(RuntimeError, match="partial failure"), VersionContext(m, 99):
            pytest.fail("Should not enter context body")
        assert m.get_version() == 3

    def test_invalid_model_raises_type_error(self) -> None:
        with pytest.raises(TypeError, match="get_version"):
            VersionContext(object(), 1)  # type: ignore[arg-type]

    def test_top_level_lazy_export(self) -> None:
        assert itur.VersionContext is VersionContext
        res = subprocess.run(
            [
                sys.executable,
                "-c",
                "import sys, itur; cls = itur.VersionContext; "
                "assert not any(k.startswith('itur.models.itu') for k in sys.modules); "
                "assert 'itur.plotting' not in sys.modules; "
                "assert cls.__name__ == 'VersionContext'",
            ],
            capture_output=True,
            text=True,
            check=True,
        )
        assert res.returncode == 0

    def test_works_on_all_23_model_modules(self) -> None:
        assert len(models.__all__) == 23
        for name in models.__all__:
            mod = getattr(models, name)
            orig = mod.get_version()
            with VersionContext(mod, orig):
                assert mod.get_version() == orig
            assert mod.get_version() == orig
        # Exercise an actual switch/restore on a fast model.
        orig_618 = models.itu618.get_version()
        target_618 = 13 if orig_618 != 13 else 12
        with VersionContext(models.itu618, target_618):
            assert models.itu618.get_version() == target_618
        assert models.itu618.get_version() == orig_618


class TestResolveVersionClass:
    def test_valid_lookup(self) -> None:
        versions = {2: int, 3: float}
        assert resolve_version_class(versions, 2, "ITU-R P.678") is int
        assert resolve_version_class(versions, 3, "ITU-R P.678") is float

    @pytest.mark.parametrize("bad_version", [-1, 0, 1, 99, 2.5, "2", None, [2], {"v": 2}])
    def test_invalid_and_unhashable_raise_value_error(self, bad_version: object) -> None:
        versions = {2: int, 3: float}
        with pytest.raises(ValueError) as exc_info:
            resolve_version_class(versions, bad_version, "ITU-R P.678")
        assert str(exc_info.value) == f"Version {bad_version} is not implemented for the ITU-R P.678 model."
        assert exc_info.value.__suppress_context__ is True

    def test_bool_matches_dict_semantics(self) -> None:
        # Matches Python dict/equality dispatch used across unguarded models:
        # absent keys raise ValueError; present 0/1 keys resolve identically.
        with pytest.raises(ValueError, match=r"Version True is not implemented for the ITU-R P\.678 model\."):
            resolve_version_class({2: int, 3: float}, True, "ITU-R P.678")
        assert resolve_version_class({0: int, 1: float}, True, "ITU-R P.1623") is float
        assert resolve_version_class({0: int, 1: float}, False, "ITU-R P.1623") is int

    def test_empty_and_single_version_map(self) -> None:
        with pytest.raises(ValueError, match=r"Version 0 is not implemented for the ITU-R P\.999 model\."):
            resolve_version_class({}, 0, "ITU-R P.999")
        assert resolve_version_class({0: str}, 0, "ITU-R P.2145") is str
        with pytest.raises(ValueError, match=r"Version 1 is not implemented for the ITU-R P\.2145 model\."):
            resolve_version_class({0: str}, 1, "ITU-R P.2145")
