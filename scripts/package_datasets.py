#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Package externalized ITU-Rpy datasets into deterministic ``.tar.gz`` archives.

Usage
-----
    python scripts/package_datasets.py                      # package default external datasets
    python scripts/package_datasets.py 840 2145             # package specific datasets
    python scripts/package_datasets.py --out-dir dist_data  # custom output directory

Each archive ``itur-data-<name>.tar.gz`` contains ``<name>/<file>`` entries with
normalized tar metadata and zeroed gzip mtime so repeated runs produce identical
SHA-256 digests.
"""

import argparse
import gzip
import hashlib
import tarfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DATA_DIR = REPO_ROOT / "itur" / "data"
DEFAULT_OUT_DIR = REPO_ROOT / "dist_data"

# Datasets kept bundled in the PyPI wheel (< 1.2 MB total).
BUNDLED_DATASETS = frozenset({"530", "676", "678", "839"})

# Unused legacy files omitted from packaged archives.
EXCLUDED_FILES = frozenset({
    "1511/v2_lat.npz",
    "1511/v2_lon.npz",
})


def _reset_tarinfo(tarinfo):
    """Normalize tar member metadata for reproducible builds.

    Parameters
    ----------
    tarinfo : tarfile.TarInfo
        Tar archive member whose ownership and timestamp fields will be zeroed.

    Returns
    -------
    tarinfo : tarfile.TarInfo
        Normalized tar archive member.
    """
    tarinfo.uid = 0
    tarinfo.gid = 0
    tarinfo.uname = ""
    tarinfo.gname = ""
    tarinfo.mtime = 0
    return tarinfo


def _sha256_file(path):
    """Compute the hexadecimal SHA-256 digest of a file on disk.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to the file to hash.

    Returns
    -------
    digest : str
        Lowercase 64-character SHA-256 hex digest.
    """
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def package_dataset(name, data_dir=DEFAULT_DATA_DIR, out_dir=DEFAULT_OUT_DIR):
    """Build ``itur-data-<name>.tar.gz`` deterministically for a dataset directory.

    Parameters
    ----------
    name : str
        Dataset subdirectory name under ``data_dir`` (e.g. ``'840'``).
    data_dir : str or pathlib.Path, optional
        Root directory containing dataset subdirectories.
    out_dir : str or pathlib.Path, optional
        Destination directory for the generated ``.tar.gz`` archive.

    Returns
    -------
    archive_path : pathlib.Path
        Path to the written ``.tar.gz`` archive.
    sha256 : str
        Hexadecimal SHA-256 digest of the archive.
    size_mb : float
        Archive size in mebibytes (MiB).

    Raises
    ------
    FileNotFoundError
        If ``data_dir / name`` does not exist.
    """
    src_dir = Path(data_dir) / name
    if not src_dir.is_dir():
        raise FileNotFoundError(f"Dataset directory not found: {src_dir}")

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    archive_path = out_dir / f"itur-data-{name}.tar.gz"

    files = sorted(p for p in src_dir.rglob("*") if p.is_file())
    with open(archive_path, "wb") as raw_fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, mtime=0) as gz_fh:
            with tarfile.open(fileobj=gz_fh, mode="w") as tf:
                for file_path in files:
                    rel = file_path.relative_to(data_dir).as_posix()
                    if rel in EXCLUDED_FILES:
                        continue
                    tf.add(file_path, arcname=rel, filter=_reset_tarinfo)

    sha256 = _sha256_file(archive_path)
    size_mb = archive_path.stat().st_size / (1024 * 1024)
    return archive_path, sha256, size_mb


def main():
    """Parse CLI arguments, package datasets, and write ``SHA256SUMS.txt``."""
    parser = argparse.ArgumentParser(
        description="Package ITU-Rpy datasets for GitHub Release assets."
    )
    parser.add_argument(
        "datasets",
        nargs="*",
        help="Dataset directory names to package (defaults to all non-bundled dirs).",
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=DEFAULT_DATA_DIR,
        help="Root directory containing dataset subdirectories.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=DEFAULT_OUT_DIR,
        help="Output directory for generated archives and SHA256SUMS.txt.",
    )
    args = parser.parse_args()

    if args.datasets:
        names = args.datasets
    else:
        names = sorted(
            p.name
            for p in args.data_dir.iterdir()
            if p.is_dir() and p.name not in BUNDLED_DATASETS
        )

    checksum_lines = []
    registry_lines = []
    for name in names:
        archive_path, sha256, size_mb = package_dataset(
            name, data_dir=args.data_dir, out_dir=args.out_dir
        )
        checksum_lines.append(f"{sha256}  {archive_path.name}")
        registry_lines.append(
            f'    "{name}": {{\n'
            f'        "filename": "{archive_path.name}",\n'
            f'        "hash": "sha256:{sha256}",\n'
            f'        "size_mb": {size_mb:.2f},\n'
            f"    }},"
        )

    sums_path = args.out_dir / "SHA256SUMS.txt"
    sums_path.write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")

    print("Generated archives in", args.out_dir)
    print("\nDATA_REGISTRY entries:")
    print("\n".join(registry_lines))


if __name__ == "__main__":
    main()
