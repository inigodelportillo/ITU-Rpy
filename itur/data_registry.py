"""Registry of external ITU-Rpy dataset archives hosted on GitHub Releases.

Small datasets (530, 676, 678, 839, 1853) remain bundled inside the installed
package. Larger digital map datasets listed in :data:`DATA_REGISTRY` are
downloaded on first use via ``pooch`` and cached locally by
:mod:`itur.data_manager`.
"""

from typing import TypedDict


class _DatasetEntryRequired(TypedDict):
    filename: str
    hash: str
    size_mb: float


class DatasetEntry(_DatasetEntryRequired, total=False):
    """Metadata describing an external ITU-Rpy dataset archive.

    Attributes
    ----------
    filename : str
        Archive filename (e.g. ``'itur-data-840.tar.gz'``).
    hash : str
        Expected archive digest in ``pooch`` format (``'sha256:<hex>'``).
    size_mb : float
        Approximate compressed archive size in megabytes.
    url : str, optional
        Explicit download URL overriding ``DATA_BASE_URL + '/' + filename``.
        Used when a dataset is published under a newer data release tag.
    """

    url: str


#: Default GitHub Releases tag hosting the external dataset archives.
DATA_RELEASE_TAG: str = "data-v1"

#: Base download URL for archives published under :data:`DATA_RELEASE_TAG`.
DATA_BASE_URL: str = f"https://github.com/inigodelportillo/ITU-Rpy/releases/download/{DATA_RELEASE_TAG}"

#: Mapping from dataset identifier (top-level subdirectory under ``itur/data/``)
#: to its :class:`DatasetEntry` archive metadata.
#:
#: Currently registered external datasets: ``'453'``, ``'836'``, ``'837'``,
#: ``'840'``, ``'1510'``, ``'1511'``, and ``'2145'``. An optional per-entry
#: ``"url"`` key overrides ``DATA_BASE_URL`` + ``filename`` so new datasets
#: (e.g. ITU-R P.2145-0 in ``data-v2``) can be added without modifying earlier
#: release assets.
DATA_REGISTRY: dict[str, DatasetEntry] = {
    "453": {
        "filename": "itur-data-453.tar.gz",
        "hash": "sha256:903cf91b375b701cf749d8c43b918971d4a7699503ff865c6e8fff6a28c9c6f6",
        "size_mb": 22.22,
    },
    "836": {
        "filename": "itur-data-836.tar.gz",
        "hash": "sha256:b4358a5d7ee63db905679de744231d9131888e34547791405a985900043291e2",
        "size_mb": 47.92,
    },
    "837": {
        "filename": "itur-data-837.tar.gz",
        "hash": "sha256:1081baf676d95b321ec074158837697946e4ae3118e71f5575804396fb5f33b3",
        "size_mb": 44.62,
    },
    "840": {
        "filename": "itur-data-840.tar.gz",
        "hash": "sha256:55c00902efa9fc506a0e36724434df1637357f13ec158543e374e1b79706b677",
        "size_mb": 38.06,
    },
    "1510": {
        "filename": "itur-data-1510.tar.gz",
        "hash": "sha256:160c20e4bf9ed6af8774cad9f99b578317fe5fb5216ab7d7312ad8b2dc1f4fef",
        "size_mb": 3.92,
    },
    "1511": {
        "filename": "itur-data-1511.tar.gz",
        "hash": "sha256:8dd5410230a0cbbd7edc12064fecd0919eb944582d1c73b030c65d4f39d854d6",
        "size_mb": 16.42,
    },
    "2145": {
        "filename": "itur-data-2145.tar.gz",
        "hash": "sha256:bae878c2a1f3899e29f4faef07ce1f67ac1159c9782e157a6ed92fb395b5bbc0",
        "size_mb": 230.15,
        "url": ("https://github.com/inigodelportillo/ITU-Rpy/releases/download/data-v2/itur-data-2145.tar.gz"),
    },
}
