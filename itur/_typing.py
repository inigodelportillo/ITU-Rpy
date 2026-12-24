"""Shared type aliases for ITU-Rpy public APIs."""

from __future__ import annotations

from collections.abc import Sequence
from os import PathLike as OsPathLike
from typing import Any, Literal, TypeAlias

import astropy.units as u
import numpy as np

# Numeric inputs accepted by ITU-Rpy functions: plain scalars, 1D/2D sequences,
# NumPy arrays, or astropy Quantity objects.
IntLike: TypeAlias = int | np.integer[Any]
RealScalar: TypeAlias = float | int | np.floating[Any] | np.integer[Any]
ScalarLike: TypeAlias = RealScalar | u.Quantity
NumberLike: TypeAlias = ScalarLike | Sequence[ScalarLike] | Sequence[Sequence[ScalarLike]] | np.ndarray[Any, Any]

# Filesystem paths accepted by data loading and cache management functions.
PathLike: TypeAlias = str | OsPathLike[str]

# String literal modes used across ITU-Rpy propagation models and utilities.
ApproximationMode: TypeAlias = Literal["approx", "exact"]
DistanceMethod: TypeAlias = Literal["WGS84", "Haversine", "wgs84", "haversine"]
HydrometeorType: TypeAlias = Literal["water", "ice"]
InterpolationMethod: TypeAlias = Literal["bilinear", "nearest"]
Season: TypeAlias = Literal["summer", "winter"]
