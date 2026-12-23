# -*- coding: utf-8 -*-
"""Helpers for hermetic ITU-Rpy tests with explicit model version pinning."""
import unittest

import itur.models as models


def _discover_versioned_models():
    """Return a dict mapping module name -> module for all versioned models."""
    versioned = {}
    for name in models.__all__:
        mod = getattr(models, name)
        if hasattr(mod, "get_version") and hasattr(mod, "change_version"):
            versioned[name] = mod
    return versioned


VERSIONED_MODELS = _discover_versioned_models()

# Latest/default versions for all models involved in Earth-space slant-path
# atmospheric attenuation calculations (itur.atmospheric_attenuation_slant_path).
SLANT_PATH_VERSIONS = {
    "itu453": 13,
    "itu618": 14,
    "itu676": 13,
    "itu835": 6,
    "itu836": 6,
    "itu837": 7,
    "itu838": 3,
    "itu839": 4,
    "itu840": 9,
    "itu1510": 1,
    "itu1511": 3,
    "itu2145": 0,
}


def get_model_versions():
    """Snapshot the active version of every versioned ITU-R model."""
    return {name: mod.get_version() for name, mod in VERSIONED_MODELS.items()}


def set_model_versions(versions):
    """Explicitly set the versions for the given mapping of model -> version."""
    for name, version in versions.items():
        if name not in VERSIONED_MODELS:
            raise KeyError(f"Unknown versioned ITU-R model: {name!r}")
        mod = VERSIONED_MODELS[name]
        if mod.get_version() != version:
            mod.change_version(version)


def restore_model_versions(saved):
    """Restore any versioned ITU-R model whose active version differs."""
    for name, version in saved.items():
        mod = VERSIONED_MODELS[name]
        if mod.get_version() != version:
            mod.change_version(version)


class HermeticTestCase(unittest.TestCase):
    """TestCase base class that enforces model-version hermeticity.

    Subclasses should declare ``MODEL_VERSIONS`` with the explicit version
    of every ITU-R model involved (directly or transitively). ``setUp``
    snapshots all global model versions, registers an automatic cleanup to
    restore them after each test, and applies ``MODEL_VERSIONS``.
    """

    MODEL_VERSIONS = {}

    def setUp(self):
        super().setUp()
        saved = get_model_versions()
        self.addCleanup(restore_model_versions, saved)
        if self.MODEL_VERSIONS:
            set_model_versions(self.MODEL_VERSIONS)

    def set_model_versions(self, versions):
        """Set explicit model versions for the current test (auto-restored)."""
        set_model_versions(versions)
