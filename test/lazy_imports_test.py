"""Tests for PEP 562 lazy loading in ``itur`` and ``itur.models``."""

from __future__ import annotations

import subprocess
import sys


def _run_python(code: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=True,
    )


def test_import_itur_models_does_not_load_submodules() -> None:
    res = _run_python(
        """
import sys
import itur.models

loaded = sorted(k for k in sys.modules if k.startswith("itur.models.itu"))
assert loaded == [], f"Unexpectedly loaded models: {loaded}"
assert "itur.plotting" not in sys.modules
"""
    )
    assert res.returncode == 0


def test_import_itur_does_not_load_models_or_plotting() -> None:
    res = _run_python(
        """
import sys
import itur

loaded = sorted(k for k in sys.modules if k.startswith("itur.models.itu"))
assert loaded == [], f"Unexpectedly loaded models: {loaded}"
assert "itur.plotting" not in sys.modules
assert "itur.utils" not in sys.modules
"""
    )
    assert res.returncode == 0


def test_lazy_model_attribute_and_from_import() -> None:
    res = _run_python(
        """
import sys
import types
import itur
from itur.models import itu676

mod_618 = itur.models.itu618
assert isinstance(mod_618, types.ModuleType)
assert isinstance(itu676, types.ModuleType)
assert itur.models.itu618 is sys.modules["itur.models.itu618"]
assert itu676 is sys.modules["itur.models.itu676"]

# Accessing itu618 and itu676 should not eagerly load unrelated models.
for unrelated in ("itur.models.itu525", "itur.models.itu833", "itur.models.itu1623", "itur.models.itu2109"):
    assert unrelated not in sys.modules, f"Unrelated model {unrelated} was eagerly loaded"
"""
    )
    assert res.returncode == 0


def test_dir_and_unknown_attr() -> None:
    res = _run_python(
        """
import itur
import itur.models

missing_models = set(itur.models.__all__) - set(dir(itur.models))
assert not missing_models, f"Missing from dir(itur.models): {sorted(missing_models)}"

missing_top = set(itur.__all__) - set(dir(itur))
assert not missing_top, f"Missing from dir(itur): {sorted(missing_top)}"

try:
    _ = itur.models.does_not_exist
except AttributeError:
    pass
else:
    raise AssertionError("Expected AttributeError for unknown itur.models attr")

try:
    _ = itur.does_not_exist
except AttributeError:
    pass
else:
    raise AssertionError("Expected AttributeError for unknown itur attr")
"""
    )
    assert res.returncode == 0


def test_top_level_symbol_lazy_resolution() -> None:
    res = _run_python(
        """
import sys
import itur

fn = itur.standard_pressure
assert "itur.models.itu835" in sys.modules
assert "itur.models.itu618" not in sys.modules
assert "itur.models.itu676" not in sys.modules
assert "itur.plotting" not in sys.modules

import itur.models.itu835 as itu835
assert fn is itu835.standard_pressure

# Repeated access returns the cached binding.
assert itur.standard_pressure is fn
"""
    )
    assert res.returncode == 0


def test_lazy_units_alias() -> None:
    res = _run_python(
        """
import sys
import itur

assert "u" in dir(itur)
assert "u" not in itur.__all__
u_alias = itur.u
import astropy.units as u
assert u_alias is u
assert itur.u is u
loaded = sorted(k for k in sys.modules if k.startswith("itur.models.itu"))
assert loaded == [], f"Accessing itur.u loaded models: {loaded}"
assert "itur.plotting" not in sys.modules
"""
    )
    assert res.returncode == 0


def test_cli_cache_dir_does_not_load_models() -> None:
    res = _run_python(
        """
import contextlib
import io
import sys
import itur.__main__ as cli

buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    rc = cli.main(["cache-dir"])
assert rc == 0
assert buf.getvalue().strip()

loaded = sorted(k for k in sys.modules if k.startswith("itur.models.itu"))
assert loaded == [], f"python -m itur cache-dir loaded models: {loaded}"
assert "itur.plotting" not in sys.modules
"""
    )
    assert res.returncode == 0
