from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

__all__ = [
    "itu453",
    "itu525",
    "itu530",
    "itu618",
    "itu676",
    "itu678",
    "itu833",
    "itu835",
    "itu836",
    "itu837",
    "itu838",
    "itu839",
    "itu840",
    "itu841",
    "itu1144",
    "itu1510",
    "itu1511",
    "itu1623",
    "itu1815",
    "itu1853",
    "itu2108",
    "itu2109",
    "itu2145",
]

_MODEL_MODULES: frozenset[str] = frozenset(__all__)

if TYPE_CHECKING:
    from . import (
        itu453,
        itu525,
        itu530,
        itu618,
        itu676,
        itu678,
        itu833,
        itu835,
        itu836,
        itu837,
        itu838,
        itu839,
        itu840,
        itu841,
        itu1144,
        itu1510,
        itu1511,
        itu1623,
        itu1815,
        itu1853,
        itu2108,
        itu2109,
        itu2145,
    )


def __getattr__(name: str) -> Any:
    if name in _MODEL_MODULES:
        module = importlib.import_module(f".{name}", __name__)
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(globals()) | _MODEL_MODULES)
