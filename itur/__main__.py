# -*- coding: utf-8 -*-
"""Command-line interface for managing ITU-Rpy external datasets.

Examples
--------
.. code-block:: bash

    python -m itur download all
    python -m itur download 840 836
    python -m itur cache-dir
    python -m itur clear-cache
"""

import argparse
import sys

from itur.data_manager import clear_data_cache, download_data, get_data_dir
from itur.data_registry import DATA_REGISTRY


def main(argv=None):
    """Parse CLI arguments and run the requested dataset management command.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments to parse. Defaults to ``sys.argv[1:]``.

    Returns
    -------
    exit_code : int
        Process exit status code (``0`` on success).
    """
    parser = argparse.ArgumentParser(
        prog="python -m itur",
        description="Manage cached ITU-Rpy digital map datasets.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    dl = subparsers.add_parser(
        "download",
        help="Download one, several, or all external ITU-R datasets.",
    )
    dl.add_argument(
        "datasets",
        nargs="*",
        default=["all"],
        help=(
            "Datasets to download ('all' or any of: "
            + ", ".join(sorted(DATA_REGISTRY))
            + ")."
        ),
    )
    dl.add_argument(
        "--force",
        action="store_true",
        help="Re-download datasets even if already cached.",
    )
    dl.add_argument(
        "--progressbar",
        action="store_true",
        help="Show download progress bars (requires tqdm).",
    )

    subparsers.add_parser(
        "cache-dir",
        help="Print the local ITU-Rpy dataset cache directory.",
    )

    clr = subparsers.add_parser(
        "clear-cache",
        help="Delete cached ITU-Rpy datasets.",
    )
    clr.add_argument(
        "datasets",
        nargs="*",
        default=["all"],
        help="Datasets to remove ('all' or specific dataset names).",
    )

    args = parser.parse_args(argv)

    if args.command == "download":
        targets = "all" if "all" in args.datasets else args.datasets
        download_data(targets, force=args.force, progressbar=args.progressbar)
    elif args.command == "cache-dir":
        print(get_data_dir())
    elif args.command == "clear-cache":
        targets = "all" if "all" in args.datasets else args.datasets
        clear_data_cache(targets)
    return 0


if __name__ == "__main__":
    sys.exit(main())
