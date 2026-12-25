"""On-demand dataset downloader and local cache manager backed by ``pooch``."""

from __future__ import annotations

import logging
import os
import shutil
import uuid
from collections.abc import Iterable
from pathlib import Path

import pooch

from itur._typing import PathLike
from itur.data_registry import DATA_BASE_URL, DATA_REGISTRY

logger = logging.getLogger(__name__)

_PACKAGE_DATA_DIR: Path = Path(__file__).resolve().parent / "data"
_MARKER_FILENAME: str = ".sha256"
_VERIFIED_DATASETS: set[tuple[str, str, str]] = set()


class DataUnavailableError(RuntimeError):
    """Raised when a required ITU-R dataset cannot be located or downloaded."""


def get_data_dir() -> Path:
    """Return the local cache directory used for downloaded ITU-R datasets.

    Precedence:

    1. ``ITUR_DATA_DIR`` environment variable (if set).
    2. OS-standard user cache directory via ``pooch.os_cache("itur")``.

    Returns
    -------
    path : pathlib.Path
        Directory where external ITU-R datasets are cached.
    """
    env_dir = os.environ.get("ITUR_DATA_DIR")
    if env_dir:
        return Path(env_dir).expanduser().resolve()
    return Path(pooch.os_cache("itur"))


def _is_offline() -> bool:
    """Return whether network dataset downloads are disabled via ``ITUR_OFFLINE``.

    Returns
    -------
    offline : bool
        ``True`` if ``ITUR_OFFLINE`` is set to ``'1'``, ``'true'``, or
        ``'yes'`` (case-insensitive); ``False`` otherwise.
    """
    return os.environ.get("ITUR_OFFLINE", "").strip().lower() in ("1", "true", "yes")


def _dataset_url(name: str) -> str:
    """Resolve the download URL for a registered dataset archive.

    Precedence:

    1. ``ITUR_DATA_BASE_URL`` environment variable + archive filename.
    2. Per-entry ``"url"`` override in ``DATA_REGISTRY[name]``.
    3. ``DATA_BASE_URL`` + archive filename.

    Parameters
    ----------
    name : str
        Dataset identifier present in ``DATA_REGISTRY``.

    Returns
    -------
    url : str
        Full download URL for the dataset ``.tar.gz`` archive.
    """
    entry = DATA_REGISTRY[name]
    base_override = os.environ.get("ITUR_DATA_BASE_URL")
    if base_override:
        return f"{base_override.rstrip('/')}/{entry['filename']}"
    if "url" in entry:
        return entry["url"]
    return f"{DATA_BASE_URL.rstrip('/')}/{entry['filename']}"


def _normalize_rel_path(path: PathLike) -> Path:
    """Normalize a relative or ``dataset_dir``-prefixed path into a relative Path.

    Handles forward/back slashes, duplicate separators (such as ``676//...``),
    and absolute paths located under the package's ``itur/data/`` directory.
    Absolute paths outside ``itur/data/`` are returned unchanged.

    Parameters
    ----------
    path : str or pathlib.Path
        Input file path passed to ``load_data`` or ``resolve_data_path``.

    Returns
    -------
    normalized : pathlib.Path
        Relative path under ``itur/data/`` (e.g. ``Path('840/v9_lat.npz')``),
        or the original absolute ``Path`` if outside ``itur/data/``.
    """
    raw = str(path).replace("\\", "/")
    p = Path(raw)
    if p.is_absolute():
        try:
            return p.resolve().relative_to(_PACKAGE_DATA_DIR)
        except ValueError:
            return p
    return Path(os.path.normpath(raw))


def _marker_matches(dataset_dir: Path, expected_hash: str) -> bool:
    """Check whether ``dataset_dir`` contains a matching SHA-256 marker file.

    Parameters
    ----------
    dataset_dir : pathlib.Path
        Directory of a cached dataset (e.g. ``<cache>/840``).
    expected_hash : str
        Expected hash string from ``DATA_REGISTRY`` (``'sha256:<hex>'``).

    Returns
    -------
    matches : bool
        ``True`` if ``dataset_dir / '.sha256'`` exists and equals
        ``expected_hash``; ``False`` otherwise.
    """
    marker = dataset_dir / _MARKER_FILENAME
    if not marker.is_file():
        return False
    return marker.read_text(encoding="utf-8").strip() == expected_hash


def _install_extracted_dataset(tmp_extract_dir: Path, name: str, expected_hash: str, dataset_dir: Path, force: bool) -> None:
    """Move an extracted dataset atomically into ``dataset_dir`` with its hash marker.

    Parameters
    ----------
    tmp_extract_dir : pathlib.Path
        Temporary extraction directory containing ``<name>/``.
    name : str
        Dataset identifier matching the top-level directory inside the archive.
    expected_hash : str
        Verified archive digest (``'sha256:<hex>'``) written to ``.sha256``.
    dataset_dir : pathlib.Path
        Final destination directory inside the local cache.
    force : bool
        If ``True``, replace any existing directory at ``dataset_dir``.

    Raises
    ------
    DataUnavailableError
        If the extracted archive does not contain the expected ``<name>/``
        subdirectory.
    OSError
        If the atomic replace fails and no valid dataset is present at
        ``dataset_dir``.
    """
    extracted_dir = tmp_extract_dir / name
    if not extracted_dir.is_dir():
        raise DataUnavailableError(f"Archive for '{name}' did not contain expected directory '{name}/'.")

    (extracted_dir / _MARKER_FILENAME).write_text(expected_hash + "\n", encoding="utf-8")

    if dataset_dir.exists() and (force or not _marker_matches(dataset_dir, expected_hash)):
        shutil.rmtree(dataset_dir, ignore_errors=True)

    try:
        extracted_dir.replace(dataset_dir)
    except OSError:
        # Another concurrent process may have finished populating dataset_dir.
        if not _marker_matches(dataset_dir, expected_hash):
            raise


def download_dataset(name: str | int, force: bool = False, progressbar: bool = False) -> Path:
    """Ensure external dataset ``name`` (e.g. ``'840'``) is downloaded and cached.

    Downloads the corresponding ``.tar.gz`` archive via ``pooch``, verifies
    its pinned SHA-256 digest, atomically extracts it into ``get_data_dir()``,
    and removes the compressed archive afterward to avoid duplicate disk usage.

    Parameters
    ----------
    name : str or int
        Dataset identifier in ``DATA_REGISTRY`` (e.g. ``'453'``, ``'836'``,
        ``'837'``, ``'840'``, ``'1510'``, ``'1511'``, ``'2145'``).
    force : bool, optional
        If ``True``, re-download and overwrite any existing cached copy.
    progressbar : bool, optional
        If ``True``, display a download progress bar (requires ``tqdm``).

    Returns
    -------
    dataset_path : pathlib.Path
        Path to the extracted dataset directory in the local cache.

    Raises
    ------
    ValueError
        If ``name`` is not present in ``DATA_REGISTRY``.
    DataUnavailableError
        If ``ITUR_OFFLINE`` is enabled and the dataset is not cached, if the
        download fails, or if the SHA-256 checksum does not match.
    """
    name = str(name)
    if name not in DATA_REGISTRY:
        valid = ", ".join(sorted(DATA_REGISTRY))
        raise ValueError(f"Unknown ITU-R dataset '{name}'. Valid datasets: {valid}")

    entry = DATA_REGISTRY[name]
    filename = entry["filename"]
    expected_hash = entry["hash"]
    cache_root = get_data_dir()
    dataset_dir = cache_root / name
    cache_key = (str(cache_root), name, expected_hash)

    if not force and _marker_matches(dataset_dir, expected_hash):
        _VERIFIED_DATASETS.add(cache_key)
        return dataset_dir

    url = _dataset_url(name)
    if _is_offline():
        raise DataUnavailableError(
            f"ITU-R dataset '{name}' is not cached in {dataset_dir} and "
            f"ITUR_OFFLINE is enabled.\n"
            f"Download {url} manually and extract it into {cache_root}."
        )

    cache_root.mkdir(parents=True, exist_ok=True)
    archive_path = cache_root / filename
    if force and archive_path.exists():
        archive_path.unlink()

    tmp_rel = f".tmp_{name}_{os.getpid()}_{uuid.uuid4().hex[:8]}"
    tmp_extract_dir = cache_root / tmp_rel

    size_mb = entry.get("size_mb")
    size_hint = f" (~{size_mb:.1f} MB)" if size_mb else ""
    logger.info("Downloading ITU-R P.%s dataset%s from %s ...", name, size_hint, url)

    retriever = pooch.create(
        path=cache_root,
        base_url=url.rsplit("/", 1)[0] + "/",
        registry={filename: expected_hash},
        urls={filename: url},
        retry_if_failed=3,
    )

    try:
        retriever.fetch(
            filename,
            processor=pooch.Untar(extract_dir=tmp_rel),
            progressbar=progressbar,
        )
        _install_extracted_dataset(tmp_extract_dir, name, expected_hash, dataset_dir, force)
    except DataUnavailableError:
        raise
    except Exception as exc:
        raise DataUnavailableError(f"Failed to download ITU-R dataset '{name}' from {url}: {exc}") from exc
    finally:
        shutil.rmtree(tmp_extract_dir, ignore_errors=True)
        # Remove the compressed archive once extracted to avoid storing 2x data.
        archive_path.unlink(missing_ok=True)

    _VERIFIED_DATASETS.add(cache_key)
    return dataset_dir


def download_data(datasets: str | Iterable[str | int] = "all", force: bool = False, progressbar: bool = False) -> None:
    """Pre-download one, several, or all registered ITU-R datasets.

    Parameters
    ----------
    datasets : str or iterable of str, optional
        ``'all'`` (default) to download every registered dataset, a single
        dataset name (e.g. ``'840'``), or a sequence of dataset names.
    force : bool, optional
        If ``True``, re-download datasets even if already cached.
    progressbar : bool, optional
        If ``True``, display download progress bars (requires ``tqdm``).

    Raises
    ------
    ValueError
        If any requested dataset name is not in ``DATA_REGISTRY``.
    DataUnavailableError
        If a dataset cannot be downloaded or fails integrity verification.
    """
    names: list[str | int]
    if datasets == "all":
        names = sorted(DATA_REGISTRY.keys())
    elif isinstance(datasets, str):
        names = [datasets]
    else:
        names = list(datasets)

    for name in names:
        download_dataset(name, force=force, progressbar=progressbar)


def clear_data_cache(datasets: str | Iterable[str | int] = "all") -> None:
    """Remove cached ITU-R datasets from the local cache directory.

    Parameters
    ----------
    datasets : str or iterable of str, optional
        ``'all'`` (default) to remove the entire cache directory, or specific
        dataset name(s) (e.g. ``'840'``).
    """
    _VERIFIED_DATASETS.clear()
    cache_root = get_data_dir()
    if not cache_root.exists():
        return
    if datasets == "all":
        shutil.rmtree(cache_root)
        return
    names: list[str | int] = [datasets] if isinstance(datasets, str) else list(datasets)
    for name in names:
        shutil.rmtree(cache_root / str(name), ignore_errors=True)


def _resolve_cached_file(cache_root: Path, cached: Path, dataset_name: str) -> str | None:
    """Validate a cached file and refresh stale datasets when online.

    Manually staged directories without a ``.sha256`` marker are accepted as
    valid to support offline/air-gapped installations.

    Parameters
    ----------
    cache_root : pathlib.Path
        Root cache directory returned by ``get_data_dir()``.
    cached : pathlib.Path
        Full candidate path to the requested file inside ``cache_root``.
    dataset_name : str
        Top-level dataset directory name (e.g. ``'840'``).

    Returns
    -------
    resolved : str or None
        Absolute path string if ``cached`` is valid (or was refreshed), or
        ``None`` if the file is absent or stale while offline.
    """
    if not cached.is_file():
        return None
    if dataset_name not in DATA_REGISTRY:
        return str(cached)

    expected_hash = DATA_REGISTRY[dataset_name]["hash"]
    cache_key = (str(cache_root), dataset_name, expected_hash)
    if cache_key in _VERIFIED_DATASETS:
        return str(cached)

    marker = cache_root / dataset_name / _MARKER_FILENAME
    if not marker.is_file() or marker.read_text(encoding="utf-8").strip() == expected_hash:
        _VERIFIED_DATASETS.add(cache_key)
        return str(cached)

    # Stale cached dataset from an older data release tag -> refresh when online
    if not _is_offline():
        download_dataset(dataset_name, force=True)
        if cached.is_file():
            return str(cached)
    return None


def resolve_data_path(path: PathLike) -> str:
    """Resolve an ITU-R data file path, downloading its dataset on demand.

    Resolution order:

    1. Bundled package data under ``itur/data/`` (always used for bundled
       datasets and developer checkouts with local data).
    2. Local cache directory (``ITUR_DATA_DIR`` or OS cache).
    3. On-demand download from GitHub Releases if the dataset is registered
       in ``DATA_REGISTRY``.

    Parameters
    ----------
    path : str or pathlib.Path
        Relative path inside ``itur/data/`` (e.g. ``'840/v9_lat.npz'``) or an
        absolute path.

    Returns
    -------
    resolved : str
        Absolute filesystem path to the requested data file.

    Raises
    ------
    DataUnavailableError
        If the file cannot be found locally and its dataset is unregistered or
        cannot be downloaded.
    """
    rel = _normalize_rel_path(path)

    # Arbitrary caller-supplied path outside itur/data/
    if rel.is_absolute():
        return str(rel)

    # 1. Bundled data in package directory
    bundled = _PACKAGE_DATA_DIR / rel
    if bundled.is_file():
        return str(bundled)

    # 2. Cached data directory
    cache_root = get_data_dir()
    cached = cache_root / rel
    dataset_name = rel.parts[0] if rel.parts else ""
    resolved_cached = _resolve_cached_file(cache_root, cached, dataset_name)
    if resolved_cached is not None:
        return resolved_cached

    # 3. On-demand download
    if dataset_name in DATA_REGISTRY:
        download_dataset(dataset_name)
        if cached.is_file():
            return str(cached)

    raise DataUnavailableError(f"ITU-R data file '{rel}' not found in {bundled} or {cached}.")
