"""Unit tests for the pooch-backed ITU-Rpy data manager and CLI."""

import functools
import gzip
import hashlib
import http.server
import io
import os
import tarfile
import tempfile
import threading
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest import mock

import numpy as np

import itur
import itur.data_manager as dm
from itur.__main__ import main as cli_main

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


def _make_dataset_archive(dest_dir, dataset_name, files):
    """Create a deterministic ``itur-data-<name>.tar.gz`` and return ``(path, sha256)``."""
    archive_path = Path(dest_dir) / f"itur-data-{dataset_name}.tar.gz"
    with (
        open(archive_path, "wb") as raw_fh,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, mtime=0) as gz_fh,
        tarfile.open(fileobj=gz_fh, mode="w") as tf,
    ):
        for rel_name, content in sorted(files.items()):
            info = tarfile.TarInfo(name=f"{dataset_name}/{rel_name}")
            info.size = len(content)
            info.mtime = 0
            tf.addfile(info, io.BytesIO(content))

    digest = hashlib.sha256(archive_path.read_bytes()).hexdigest()
    return archive_path, f"sha256:{digest}"


class _QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, format, *args):
        pass


class _LocalArchiveServer:
    """Serve a local directory over HTTP on an ephemeral localhost port."""

    def __init__(self, directory):
        self.directory = str(directory)
        self.request_count = 0
        self._server = None
        self._thread = None

    def __enter__(self):
        parent = self

        class CountingHandler(_QuietHandler):
            def do_GET(self):
                parent.request_count += 1
                super().do_GET()

        handler = functools.partial(CountingHandler, directory=self.directory)
        self._server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
        self._thread = threading.Thread(target=self._server.serve_forever, daemon=True)
        self._thread.start()
        host, port = self._server.server_address
        self.base_url = f"http://{host}:{port}"
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self._server.shutdown()
        self._server.server_close()
        self._thread.join(timeout=5)


class TestDataManager(HermeticTestCase):
    MODEL_VERSIONS = {}

    def setUp(self):
        super().setUp()
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp_path = Path(self._tmp.name)
        self.cache_dir = self.tmp_path / "cache"
        self.pkg_data_dir = self.tmp_path / "pkg_data"
        self.pkg_data_dir.mkdir()
        self.server_dir = self.tmp_path / "server"
        self.server_dir.mkdir()

        # Build a tiny valid .npz payload for a synthetic dataset "999"
        buf = io.BytesIO()
        np.savez_compressed(buf, np.array([[1.0, 2.0], [3.0, 4.0]]))
        self.sample_npz = buf.getvalue()

        self.archive_path, self.archive_hash = _make_dataset_archive(
            self.server_dir,
            "999",
            {"sample.npz": self.sample_npz},
        )
        self.fake_registry = {
            "999": {
                "filename": self.archive_path.name,
                "hash": self.archive_hash,
                "size_mb": 0.01,
            }
        }
        dm._VERIFIED_DATASETS.clear()

    def tearDown(self):
        dm._VERIFIED_DATASETS.clear()
        super().tearDown()

    def test_top_level_exports(self):
        self.assertIs(itur.download_data, dm.download_data)
        self.assertIs(itur.get_data_dir, dm.get_data_dir)
        self.assertIs(itur.clear_data_cache, dm.clear_data_cache)
        self.assertIs(itur.DataUnavailableError, dm.DataUnavailableError)

    def test_get_data_dir_env_override_and_default(self):
        with mock.patch.dict(os.environ, {"ITUR_DATA_DIR": str(self.cache_dir)}):
            self.assertEqual(dm.get_data_dir(), self.cache_dir.resolve())

        env = {k: v for k, v in os.environ.items() if k != "ITUR_DATA_DIR"}
        with mock.patch.dict(os.environ, env, clear=True):
            default_dir = dm.get_data_dir()
            self.assertIsInstance(default_dir, Path)
            self.assertIn("itur", str(default_dir).lower())

    def test_resolve_bundled_and_external_paths(self):
        bundled_dir = self.pkg_data_dir / "676"
        bundled_dir.mkdir()
        bundled_file = bundled_dir / "v13_lines_oxygen.txt"
        bundled_file.write_text("1,2,3\n", encoding="utf-8")

        external_file = self.tmp_path / "custom.txt"
        external_file.write_text("4,5,6\n", encoding="utf-8")

        with (
            mock.patch.object(dm, "_PACKAGE_DATA_DIR", self.pkg_data_dir),
            mock.patch.dict(os.environ, {"ITUR_DATA_DIR": str(self.cache_dir)}),
        ):
            # Relative path
            self.assertEqual(
                dm.resolve_data_path("676/v13_lines_oxygen.txt"),
                str(bundled_file),
            )
            # Double-slash legacy path
            self.assertEqual(
                dm.resolve_data_path("676//v13_lines_oxygen.txt"),
                str(bundled_file),
            )
            # dataset_dir-prefixed absolute path
            self.assertEqual(
                dm.resolve_data_path(os.path.join(str(self.pkg_data_dir), "676/v13_lines_oxygen.txt")),
                str(bundled_file),
            )
            # Arbitrary absolute path outside itur/data
            self.assertEqual(
                dm.resolve_data_path(str(external_file)),
                str(external_file),
            )

    def test_download_on_demand_and_cache_reuse(self):
        with _LocalArchiveServer(self.server_dir) as srv:
            env = {
                "ITUR_DATA_DIR": str(self.cache_dir),
                "ITUR_DATA_BASE_URL": srv.base_url,
                "ITUR_OFFLINE": "",
            }
            with (
                mock.patch.dict(os.environ, env),
                mock.patch.object(dm, "_PACKAGE_DATA_DIR", self.pkg_data_dir),
                mock.patch.object(dm, "DATA_REGISTRY", self.fake_registry),
            ):
                resolved = dm.resolve_data_path("999/sample.npz")
                self.assertEqual(srv.request_count, 1)
                self.assertTrue(Path(resolved).is_file())
                # Archive should be cleaned up after extraction to avoid 2x disk usage
                self.assertFalse((self.cache_dir / self.archive_path.name).exists())
                # Verify loaded numpy data matches original
                arr = np.load(resolved)["arr_0"]
                np.testing.assert_array_equal(arr, np.array([[1.0, 2.0], [3.0, 4.0]]))

                # Second resolution should hit cache with no network traffic
                resolved_again = dm.resolve_data_path("999/sample.npz")
                self.assertEqual(resolved_again, resolved)
                self.assertEqual(srv.request_count, 1)

                # Explicit download_dataset without force should also be a no-op
                dm.download_dataset("999", force=False)
                self.assertEqual(srv.request_count, 1)

                # force=True re-downloads
                dm.download_dataset("999", force=True)
                self.assertEqual(srv.request_count, 2)

    def test_offline_mode_raises_when_missing_and_allows_staged_cache(self):
        with (
            mock.patch.dict(
                os.environ,
                {"ITUR_DATA_DIR": str(self.cache_dir), "ITUR_OFFLINE": "1"},
            ),
            mock.patch.object(dm, "_PACKAGE_DATA_DIR", self.pkg_data_dir),
            mock.patch.object(dm, "DATA_REGISTRY", self.fake_registry),
        ):
            with self.assertRaises(dm.DataUnavailableError) as ctx:
                dm.resolve_data_path("999/sample.npz")
            self.assertIn("ITUR_OFFLINE", str(ctx.exception))
            self.assertIn("itur-data-999.tar.gz", str(ctx.exception))

            # Manually staged directory without .sha256 marker should work offline
            manual_dir = self.cache_dir / "999"
            manual_dir.mkdir(parents=True)
            manual_file = manual_dir / "sample.npz"
            manual_file.write_bytes(self.sample_npz)

            self.assertEqual(dm.resolve_data_path("999/sample.npz"), str(manual_file))

    def test_sha256_mismatch_rejected(self):
        bad_registry = {
            "999": {
                "filename": self.archive_path.name,
                "hash": "sha256:" + "0" * 64,
                "size_mb": 0.01,
            }
        }
        with _LocalArchiveServer(self.server_dir) as srv:
            env = {
                "ITUR_DATA_DIR": str(self.cache_dir),
                "ITUR_DATA_BASE_URL": srv.base_url,
                "ITUR_OFFLINE": "",
            }
            with (
                mock.patch.dict(os.environ, env),
                mock.patch.object(dm, "_PACKAGE_DATA_DIR", self.pkg_data_dir),
                mock.patch.object(dm, "DATA_REGISTRY", bad_registry),
            ):
                with self.assertRaises(dm.DataUnavailableError):
                    dm.download_dataset("999")
                self.assertFalse((self.cache_dir / "999").exists())

    def test_stale_cache_marker_refreshes_automatically(self):
        stale_dir = self.cache_dir / "999"
        stale_dir.mkdir(parents=True)
        (stale_dir / "sample.npz").write_bytes(b"old")
        (stale_dir / dm._MARKER_FILENAME).write_text("sha256:" + "f" * 64, encoding="utf-8")

        with _LocalArchiveServer(self.server_dir) as srv:
            env = {
                "ITUR_DATA_DIR": str(self.cache_dir),
                "ITUR_DATA_BASE_URL": srv.base_url,
                "ITUR_OFFLINE": "",
            }
            with (
                mock.patch.dict(os.environ, env),
                mock.patch.object(dm, "_PACKAGE_DATA_DIR", self.pkg_data_dir),
                mock.patch.object(dm, "DATA_REGISTRY", self.fake_registry),
            ):
                resolved = dm.resolve_data_path("999/sample.npz")
                self.assertEqual(srv.request_count, 1)
                arr = np.load(resolved)["arr_0"]
                np.testing.assert_array_equal(arr, np.array([[1.0, 2.0], [3.0, 4.0]]))

    def test_unknown_dataset_and_missing_file_errors(self):
        with (
            mock.patch.dict(os.environ, {"ITUR_DATA_DIR": str(self.cache_dir)}),
            mock.patch.object(dm, "_PACKAGE_DATA_DIR", self.pkg_data_dir),
            mock.patch.object(dm, "DATA_REGISTRY", self.fake_registry),
        ):
            with self.assertRaises(ValueError):
                dm.download_dataset("does_not_exist")
            with self.assertRaises(dm.DataUnavailableError):
                dm.resolve_data_path("unregistered/file.npz")

    def test_download_data_clear_cache_and_cli(self):
        with _LocalArchiveServer(self.server_dir) as srv:
            env = {
                "ITUR_DATA_DIR": str(self.cache_dir),
                "ITUR_DATA_BASE_URL": srv.base_url,
                "ITUR_OFFLINE": "",
            }
            with (
                mock.patch.dict(os.environ, env),
                mock.patch.object(dm, "_PACKAGE_DATA_DIR", self.pkg_data_dir),
                mock.patch.object(dm, "DATA_REGISTRY", self.fake_registry),
                mock.patch.object(
                    __import__("itur.__main__", fromlist=["DATA_REGISTRY"]),
                    "DATA_REGISTRY",
                    self.fake_registry,
                ),
            ):
                # CLI cache-dir
                buf = io.StringIO()
                with redirect_stdout(buf):
                    rc = cli_main(["cache-dir"])
                self.assertEqual(rc, 0)
                self.assertEqual(buf.getvalue().strip(), str(self.cache_dir.resolve()))

                # CLI download all
                self.assertEqual(cli_main(["download", "all"]), 0)
                self.assertTrue((self.cache_dir / "999" / "sample.npz").is_file())

                # CLI clear-cache specific dataset
                self.assertEqual(cli_main(["clear-cache", "999"]), 0)
                self.assertFalse((self.cache_dir / "999").exists())

                # Python API download_data + clear_data_cache("all")
                dm.download_data("999")
                self.assertTrue((self.cache_dir / "999" / "sample.npz").is_file())
                dm.clear_data_cache("all")
                self.assertFalse(self.cache_dir.exists())

    def test_load_data_integration_fetches_on_demand(self):
        with _LocalArchiveServer(self.server_dir) as srv:
            env = {
                "ITUR_DATA_DIR": str(self.cache_dir),
                "ITUR_DATA_BASE_URL": srv.base_url,
                "ITUR_OFFLINE": "",
            }
            with (
                mock.patch.dict(os.environ, env),
                mock.patch.object(dm, "_PACKAGE_DATA_DIR", self.pkg_data_dir),
                mock.patch.object(dm, "DATA_REGISTRY", self.fake_registry),
            ):
                arr = itur.utils.load_data(os.path.join(str(self.pkg_data_dir), "999/sample.npz"))
                self.assertEqual(srv.request_count, 1)
                np.testing.assert_array_equal(arr, np.array([[1.0, 2.0], [3.0, 4.0]]))


if __name__ == "__main__":
    unittest.main()
