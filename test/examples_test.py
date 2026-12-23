"""Tests that execute every example script in ``examples/`` end-to-end."""
import runpy
from pathlib import Path

import matplotlib
import pytest

import itur

matplotlib.use("agg")
import matplotlib.pyplot as plt  # noqa: E402

try:
    from test.hermetic import get_model_versions, restore_model_versions
except ImportError:
    from hermetic import get_model_versions, restore_model_versions

EXAMPLES_DIR = Path(__file__).resolve().parent.parent / "examples"

# Examples that request a dense global grid (e.g. 0.5-degree resolution) are
# clamped to a coarser grid during tests so CI stays fast and memory-light
# while still exercising the full script end-to-end.
COARSE_GRID_EXAMPLES = frozenset({
    "itu_837_rainfall_map.py",
    "itu_1510_mean_surface_temperature.py",
})
COARSE_GRID_MIN_RESOLUTION = 2.0


def _discover_example_scripts():
    """Return a sorted list of all runnable Python scripts in ``examples/``."""
    return sorted(
        path for path in EXAMPLES_DIR.glob("*.py")
        if path.name != "__init__.py"
    )


def _requires_cartopy(script_path):
    """Return True if the script calls ``plot_in_map`` (requires cartopy)."""
    return "plot_in_map" in script_path.read_text(encoding="utf-8")


def _make_coarse_grid_wrapper(orig_fn, min_resolution=COARSE_GRID_MIN_RESOLUTION):
    """Wrap ``regular_lat_lon_grid`` to clamp grid resolution for fast tests."""
    def _coarse_regular_lat_lon_grid(
        resolution_lat=1,
        resolution_lon=1,
        *args,
        **kwargs,
    ):
        return orig_fn(
            max(resolution_lat, min_resolution),
            max(resolution_lon, min_resolution),
            *args,
            **kwargs,
        )

    return _coarse_regular_lat_lon_grid


EXAMPLE_SCRIPTS = _discover_example_scripts()

EXAMPLE_PARAMS = [
    pytest.param(
        script_path,
        id=script_path.stem,
        marks=(
            pytest.mark.skipif(
                not itur.plotting.plotting_installed,
                reason="cartopy not installed",
            )
            if _requires_cartopy(script_path)
            else ()
        ),
    )
    for script_path in EXAMPLE_SCRIPTS
]


def test_examples_discovered():
    """Verify that example script discovery finds scripts in ``examples/``."""
    assert len(EXAMPLE_SCRIPTS) > 0


@pytest.mark.parametrize("script_path", EXAMPLE_PARAMS)
def test_example_script(script_path, monkeypatch, tmp_path):
    """Execute an example script as ``__main__`` with isolated state."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(plt, "show", lambda *args, **kwargs: None)

    if script_path.name in COARSE_GRID_EXAMPLES:
        monkeypatch.setattr(
            itur.utils,
            "regular_lat_lon_grid",
            _make_coarse_grid_wrapper(itur.utils.regular_lat_lon_grid),
        )

    saved_versions = get_model_versions()
    try:
        runpy.run_path(str(script_path), run_name="__main__")
    finally:
        plt.close("all")
        restore_model_versions(saved_versions)


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))
