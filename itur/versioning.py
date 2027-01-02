"""Version-scoping context manager for ITU-Rpy model modules.

This module intentionally avoids importing heavy scientific dependencies
(such as ``numpy`` or ``astropy``) so package import time stays fast.
"""

from __future__ import annotations

from collections.abc import Mapping
from types import TracebackType
from typing import Any, Protocol, TypeVar

__all__ = ["VersionContext", "resolve_version_class"]

_T = TypeVar("_T")


def resolve_version_class(
    versions: Mapping[int, type[_T]],
    version: Any,
    rec_name: str,
) -> type[_T]:
    """Look up the implementation class for ``version`` in ``versions``.

    Parameters
    ----------
    versions : Mapping[int, type]
        Mapping from recommendation version integer to implementation class.
    version : int
        Requested recommendation version number.
    rec_name : str
        Recommendation identifier used in error messages (e.g., ``"ITU-R P.618"``).

    Returns
    -------
    cls : type
        The implementation class registered for ``version``.

    Raises
    ------
    ValueError
        If ``version`` is unhashable or not present in ``versions``.
    """
    try:
        return versions[version]
    except (KeyError, TypeError):
        raise ValueError(f"Version {version} is not implemented for the {rec_name} model.") from None


class _VersionedModel(Protocol):
    def get_version(self) -> int: ...

    def change_version(self, version: int) -> None: ...


class VersionContext:
    """Temporarily switch an ITU-R model module to a specific recommendation version.

    Saves the module's active version on entry, switches to ``version``, and
    restores the previous version on exit — including when an exception is
    raised inside the ``with`` block or when ``change_version`` fails.
    Nested contexts (including reusing the same ``VersionContext`` instance)
    are supported via an internal stack of saved versions.

    Parameters
    ----------
    model : module or object
        An ITU-R model module (or compatible object) exposing callable
        ``get_version()`` and ``change_version(version)`` functions.
    version : int
        Target recommendation version to activate within the context.

    Raises
    ------
    TypeError
        If ``model`` does not expose callable ``get_version`` and
        ``change_version`` attributes.

    Examples
    --------
    >>> from itur.models import itu618
    >>> from itur.versioning import VersionContext
    >>> with VersionContext(itu618, 13):
    ...     assert itu618.get_version() == 13
    """

    def __init__(self, model: _VersionedModel, version: int) -> None:
        if not (callable(getattr(model, "get_version", None)) and callable(getattr(model, "change_version", None))):
            raise TypeError(
                f"Expected a versioned ITU-R model with callable 'get_version' and 'change_version', got {model!r}."
            )
        self._model: _VersionedModel = model
        self._version: int = version
        self._previous_versions: list[int] = []

    def __enter__(self) -> VersionContext:
        prev = self._model.get_version()
        self._previous_versions.append(prev)
        try:
            if prev != self._version:
                self._model.change_version(self._version)
        except BaseException:
            self._previous_versions.pop()
            if self._model.get_version() != prev:
                self._model.change_version(prev)
            raise
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_val: BaseException | None,
        exc_tb: TracebackType | None,
    ) -> None:
        if self._previous_versions:
            prev = self._previous_versions.pop()
            if self._model.get_version() != prev:
                self._model.change_version(prev)

    def __repr__(self) -> str:
        name: Any = getattr(self._model, "__name__", self._model)
        return f"VersionContext({name!r}, {self._version!r})"
