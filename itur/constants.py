"""Shared physical constants and moist-air pressure helpers for ITU-Rpy.

This module intentionally avoids importing heavy scientific dependencies
(such as ``numpy`` or ``astropy``) so package import time stays fast.
"""

from __future__ import annotations

from typing import Any

__all__ = [
    "EARTH_RADIUS_KM",
    "EFFECTIVE_EARTH_RADIUS_KM",
    "WATER_VAPOUR_GAS_CONST",
    "dry_air_pressure",
    "water_vapour_pressure",
]

EARTH_RADIUS_KM: float = 6371.0
"""Mean radius of the Earth (km)."""

EFFECTIVE_EARTH_RADIUS_KM: float = 8500.0
"""Effective Earth radius accounting for standard atmospheric refraction (km)."""

WATER_VAPOUR_GAS_CONST: float = 216.7
"""Conversion constant relating water vapour density, temperature, and partial pressure (g * K / (m^3 * hPa))."""


def water_vapour_pressure(rho: Any, T: Any) -> Any:
    """Compute water vapour partial pressure from density and temperature.

    Evaluates ``e = rho * T / 216.7`` (Recommendation ITU-R P.676 / P.835).
    Inputs may be scalars, NumPy arrays, or compatible units with matching
    conventions (``rho`` in g/m^3 and ``T`` in K yield ``e`` in hPa).

    Parameters
    ----------
    rho : float or array_like
        Water vapour density (g/m^3).
    T : float or array_like
        Absolute temperature (K).

    Returns
    -------
    e : float or array_like
        Water vapour partial pressure (hPa).
    """
    return rho * T / WATER_VAPOUR_GAS_CONST


def dry_air_pressure(P_total: Any, rho: Any, T: Any) -> Any:
    """Compute dry air partial pressure from total barometric pressure.

    Evaluates ``P_dry = P_total - water_vapour_pressure(rho, T)`` without
    clamping; callers that require non-negative dry pressure should clamp
    with ``np.maximum(..., 0.0)`` or ``max(..., 0.0)``.

    Parameters
    ----------
    P_total : float or array_like
        Total barometric pressure (hPa).
    rho : float or array_like
        Water vapour density (g/m^3).
    T : float or array_like
        Absolute temperature (K).

    Returns
    -------
    P_dry : float or array_like
        Dry air partial pressure (hPa).
    """
    return P_total - water_vapour_pressure(rho, T)
