# -*- coding: utf-8 -*-
"""On-demand dataset downloader and local cache manager backed by ``pooch``."""

import logging
import os
import shutil
import uuid
from pathlib import Path

import pooch

from itur.data_registry import DATA_BASE_URL, DATA_REGISTRY

logger = logging.getLogger(__name__)

_PACKAGE_DATA_DIR = Path(__file__).resolve().parent / "data"
_MARKER_FILENAME = ".sha256"
_VERIFIED_DATASETS = set()


class DataUnavailableError(RuntimeError):
    """Raised when a required ITU-R dataset cannot be located or downloaded."""


def get_data_dir():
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


def _is_offline():
    return os.environ.get("ITUR_OFFLINE", "").strip().lower() in (
        "1", "true", "yes"
    )


def _dataset_url(name):
    entry = DATA_REGISTRY[name]
    base_override = os.environ.get("ITUR_DATA_BASE_URL")
    if base_override:
        return f"{base_override.rstrip('/')}/{entry['filename']}"
    if "url" in entry:
        return entry["url"]
    return f"{DATA_BASE_URL.rstrip('/')}/{entry['filename']}"


def _normalize_rel_path(path):
    """Normalize a relative or ``dataset_dir``-prefixed path into a relative Path."""
    raw = str(path).replace("\\", "/")
    p = Path(raw)
    if p.is_absolute():
        try:
            return p.resolve().relative_to(_PACKAGE_DATA_DIR)
        except ValueError:
            return p
    return Path(os.path.normpath(raw))


def _marker_matches(dataset_dir, expected_hash):
    marker = dataset_dir / _MARKER_FILENAME
    if not marker.is_file():
        return False
    return marker.read_text(encoding="utf-8").strip() == expected_hash


def _install_extracted_dataset(tmp_extract_dir, name, expected_hash, dataset_dir, force):
    """Move an extracted dataset atomically into ``dataset_dir`` with its hash marker."""
    extracted_dir = tmp_extract_dir / name
    if not extracted_dir.is_dir():
        raise DataUnavailableError(
            f"Archive for '{name}' did not contain expected directory '{name}/'."
        )

    (extracted_dir / _MARKER_FILENAME).write_text(
        expected_hash + "\n", encoding="utf-8"
    )

    if dataset_dir.exists() and (force or not _marker_matches(dataset_dir, expected_hash)):
        shutil.rmtree(dataset_dir, ignore_errors=True)

    try:
        os.replace(extracted_dir, dataset_dir)
    except OSError:
        # Another concurrent process may have finished populating dataset_dir.
        if not _marker_matches(dataset_dir, expected_hash):
            raise


def download_dataset(name, force=False, progressbar=False):
    """Ensure external dataset ``name`` (e.g. ``'840'``) is downloaded and cached.

    Parameters
    ----------
    name : str
        Dataset identifier in ``DATA_REGISTRY`` (e.g. ``'453'``, ``'836'``,
        ``'837'``, ``'840'``, ``'1510'``, ``'1511'``).
    force : bool, optional
        If ``True``, re-download and overwrite any existing cached copy.
    progressbar : bool, optional
        If ``True``, display a download progress bar (requires ``tqdm``).

    Returns
    -------
    dataset_path : pathlib.Path
        Path to the extracted dataset directory in the local cache.
    """
    name = str(name)
    if name not in DATA_REGISTRY:
        valid = ", ".join(sorted(DATA_REGISTRY))
        raise ValueError(
            f"Unknown ITU-R dataset '{name}'. Valid datasets: {valid}"
        )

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
    logger.info(
        "Downloading ITU-R P.%s dataset%s from %s ...", name, size_hint, url
    )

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
        _install_extracted_dataset(
            tmp_extract_dir, name, expected_hash, dataset_dir, force
        )
    except DataUnavailableError:
        raise
    except Exception as exc:
        raise DataUnavailableError(
            f"Failed to download ITU-R dataset '{name}' from {url}: {exc}"
        ) from exc
    finally:
        shutil.rmtree(tmp_extract_dir, ignore_errors=True)
        # Remove the compressed archive once extracted to avoid storing 2x data.
        archive_path.unlink(missing_ok=True)

    _VERIFIED_DATASETS.add(cache_key)
    return dataset_dir


def download_data(datasets="all", force=False, progressbar=False):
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
    """
    if datasets == "all":
        names = sorted(DATA_REGISTRY.keys())
    elif isinstance(datasets, str):
        names = [datasets]
    else:
        names = list(datasets)

    for name in names:
        download_dataset(name, force=force, progressbar=progressbar)


def clear_data_cache(datasets="all"):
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
    names = [datasets] if isinstance(datasets, str) else list(datasets)
    for name in names:
        shutil.rmtree(cache_root / str(name), ignore_errors=True)


def _resolve_cached_file(cache_root, cached, dataset_name):
    """Return ``str(cached)`` if valid in cache, refreshing stale markers when online."""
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


def resolve_data_path(path):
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

    raise DataUnavailableError(
        f"ITU-R data file '{rel}' not found in {bundled} or {cached}."
    )
