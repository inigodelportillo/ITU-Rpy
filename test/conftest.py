# -*- coding: utf-8 -*-
"""Pytest configuration ensuring model versions never leak between tests."""
import pytest

try:
    from test.hermetic import get_model_versions, restore_model_versions
except ImportError:
    from hermetic import get_model_versions, restore_model_versions


@pytest.fixture(autouse=True)
def _restore_itur_model_versions():
    """Save and restore all ITU-R model versions around every pytest test."""
    saved = get_model_versions()
    try:
        yield
    finally:
        restore_model_versions(saved)
