"""Shared deterministic fuzzing and invariant-checking helpers for ITU-Rpy.

These helpers are intentionally dependency-light (NumPy, Astropy, pytest only)
so the fuzz suite runs directly under the repository's existing CI environment.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import astropy.units as u
import numpy as np

DEFAULT_SEED = 20261225


def make_rng(seed: int = DEFAULT_SEED) -> np.random.Generator:
    """Return a deterministic NumPy Generator for reproducible fuzz runs."""
    return np.random.default_rng(seed)


def to_float_array(value: Any) -> np.ndarray:
    """Convert an Astropy Quantity, scalar, or array-like to a float ndarray."""
    if isinstance(value, u.Quantity):
        return np.asarray(value.value, dtype=float)
    return np.asarray(value, dtype=float)


def assert_all_finite(value: Any, *, label: str = "") -> np.ndarray:
    """Assert that every element of ``value`` is finite (no NaN or Inf)."""
    arr = to_float_array(value)
    if arr.size == 0:
        return arr
    bad_mask = ~np.isfinite(arr)
    if np.any(bad_mask):
        n_bad = int(np.sum(bad_mask))
        first_idx = tuple(int(i) for i in np.argwhere(bad_mask)[0])
        ctx = f" [{label}]" if label else ""
        raise AssertionError(
            f"Non-finite values detected{ctx}: {n_bad}/{arr.size} elements; "
            f"first bad at index {first_idx} with value {arr[first_idx]!r}"
        )
    return arr


def assert_non_negative(value: Any, *, atol: float = 0.0, label: str = "") -> np.ndarray:
    """Assert that every finite element of ``value`` is >= -atol."""
    arr = to_float_array(value)
    if arr.size == 0:
        return arr
    bad_mask = arr < -atol
    if np.any(bad_mask):
        min_idx = tuple(int(i) for i in np.unravel_index(int(np.nanargmin(arr)), arr.shape))
        ctx = f" [{label}]" if label else ""
        raise AssertionError(
            f"Negative value detected{ctx}: min={arr[min_idx]!r} at index {min_idx} "
            f"({int(np.sum(bad_mask))}/{arr.size} elements < {-atol!r})"
        )
    return arr


def assert_in_range(
    value: Any,
    low: float,
    high: float,
    *,
    atol: float = 0.0,
    label: str = "",
) -> np.ndarray:
    """Assert that every element of ``value`` lies within ``[low - atol, high + atol]``."""
    arr = assert_all_finite(value, label=label)
    if arr.size == 0:
        return arr
    bad_low = arr < (low - atol)
    bad_high = arr > (high + atol)
    if np.any(bad_low) or np.any(bad_high):
        ctx = f" [{label}]" if label else ""
        raise AssertionError(
            f"Out-of-range values detected{ctx}: expected [{low}, {high}] (atol={atol}), "
            f"got min={float(np.min(arr))!r}, max={float(np.max(arr))!r}"
        )
    return arr


def assert_monotone(
    x: np.ndarray,
    y: Any,
    *,
    direction: str = "non_decreasing",
    atol: float = 1e-6,
    label: str = "",
) -> None:
    """Assert that 1D output ``y`` is monotone with respect to sorted 1D input ``x``."""
    x_arr = np.asarray(x, dtype=float).ravel()
    y_arr = assert_all_finite(y, label=label).ravel()
    if x_arr.shape != y_arr.shape:
        raise AssertionError(f"Shape mismatch [{label}]: x={x_arr.shape}, y={y_arr.shape}")
    if x_arr.size < 2:
        return
    order = np.argsort(x_arr)
    xs = x_arr[order]
    ys = y_arr[order]
    dy = np.diff(ys)
    if direction == "non_decreasing":
        bad = np.where(dy < -atol)[0]
    elif direction == "non_increasing":
        bad = np.where(dy > atol)[0]
    else:
        raise ValueError(f"Unknown direction: {direction!r}")
    if bad.size > 0:
        i = int(bad[0])
        ctx = f" [{label}]" if label else ""
        raise AssertionError(
            f"Monotonicity violation ({direction}){ctx}: "
            f"at x={xs[i]!r} -> {xs[i + 1]!r}, y={ys[i]!r} -> {ys[i + 1]!r} (dy={dy[i]!r})"
        )


def find_jumps(
    x: np.ndarray,
    y: Any,
    *,
    abs_tol: float,
    rel_tol: float = 0.0,
    neighbor_ratio: float | None = None,
    neighbor_floor: float = 1e-3,
) -> list[dict[str, float]]:
    """Detect sudden step-like jumps in a 1D curve ``(x, y)``.

    A step ``i -> i+1`` is flagged if ``|dy[i]| > max(abs_tol, rel_tol * max(|y[i]|, |y[i+1]|))``
    and, when ``neighbor_ratio`` is given, ``|dy[i]| > neighbor_ratio * max(local_step, neighbor_floor)``
    where ``local_step`` is the median absolute step among the immediate neighbor steps.
    """
    x_arr = np.asarray(x, dtype=float).ravel()
    y_arr = to_float_array(y).ravel()
    if x_arr.size < 2:
        return []
    order = np.argsort(x_arr)
    xs = x_arr[order]
    ys = y_arr[order]
    dy = np.diff(ys)
    ady = np.abs(dy)
    jumps: list[dict[str, float]] = []
    for i in range(ady.size):
        if not np.isfinite(ady[i]):
            jumps.append(
                {
                    "index": float(i),
                    "x0": float(xs[i]),
                    "x1": float(xs[i + 1]),
                    "y0": float(ys[i]),
                    "y1": float(ys[i + 1]),
                    "dy": float(dy[i]),
                }
            )
            continue
        scale = max(abs(float(ys[i])), abs(float(ys[i + 1])))
        thresh = max(abs_tol, rel_tol * scale)
        if ady[i] <= thresh:
            continue
        if neighbor_ratio is not None and ady.size >= 3:
            lo = max(0, i - 3)
            hi = min(ady.size, i + 4)
            neighbors = [float(ady[j]) for j in range(lo, hi) if j != i and np.isfinite(ady[j])]
            if neighbors:
                local_step = float(np.median(neighbors))
                if ady[i] <= neighbor_ratio * max(local_step, neighbor_floor):
                    continue
        jumps.append(
            {
                "index": float(i),
                "x0": float(xs[i]),
                "x1": float(xs[i + 1]),
                "y0": float(ys[i]),
                "y1": float(ys[i + 1]),
                "dy": float(dy[i]),
            }
        )
    return jumps


def assert_continuous(
    x: np.ndarray,
    y: Any,
    *,
    abs_tol: float,
    rel_tol: float = 0.0,
    neighbor_ratio: float | None = None,
    neighbor_floor: float = 1e-3,
    label: str = "",
) -> None:
    """Assert that a 1D curve ``(x, y)`` has no sudden jumps exceeding tolerances."""
    jumps = find_jumps(
        x,
        y,
        abs_tol=abs_tol,
        rel_tol=rel_tol,
        neighbor_ratio=neighbor_ratio,
        neighbor_floor=neighbor_floor,
    )
    if jumps:
        j = jumps[0]
        ctx = f" [{label}]" if label else ""
        raise AssertionError(
            f"Discontinuity detected{ctx}: {len(jumps)} jump(s); "
            f"first at x={j['x0']!r} -> {j['x1']!r}, y={j['y0']!r} -> {j['y1']!r}, dy={j['dy']!r}"
        )


def assert_boundary_jump_free(
    fn: Callable[[float], Any],
    boundary: float,
    *,
    eps: float = 1e-4,
    abs_tol: float = 1e-2,
    rel_tol: float = 0.02,
    label: str = "",
) -> None:
    """Check left/at/right continuity of a scalar function across a piecewise boundary."""
    vals = [float(to_float_array(fn(xv)).ravel()[0]) for xv in (boundary - eps, boundary, boundary + eps)]
    if not all(np.isfinite(vals)):
        ctx = f" [{label}]" if label else ""
        raise AssertionError(f"Non-finite value near boundary {boundary!r}{ctx}: (left, at, right) = {vals!r}")
    span = max(vals) - min(vals)
    scale = max(abs(v) for v in vals)
    thresh = max(abs_tol, rel_tol * scale)
    if span > thresh:
        ctx = f" [{label}]" if label else ""
        raise AssertionError(
            f"Boundary discontinuity at {boundary!r} (eps={eps!r}){ctx}: "
            f"(left, at, right) = {vals!r}, span={span!r} > thresh={thresh!r}"
        )


def assert_scalar_matches_array(
    scalar_val: Any,
    array_val: Any,
    *,
    index: int | tuple[int, ...] = 0,
    rtol: float = 1e-6,
    atol: float = 1e-9,
    label: str = "",
) -> None:
    """Assert that a scalar call matches the corresponding element of a vectorized call."""
    s = float(to_float_array(scalar_val).ravel()[0])
    a = float(to_float_array(array_val)[index])
    if not (np.isnan(s) and np.isnan(a)) and not np.isclose(s, a, rtol=rtol, atol=atol):
        ctx = f" [{label}]" if label else ""
        raise AssertionError(f"Scalar vs array mismatch{ctx}: scalar={s!r}, array[{index}]={a!r}")
