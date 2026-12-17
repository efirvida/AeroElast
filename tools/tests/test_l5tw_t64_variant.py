"""L5 T64: the variant arithmetic of ``tools/l5tw_t64_variant.py`` (the four integration rules from three arrays)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
pytest.importorskip("aeroelast")
import l5tw_t64_variant as K  # noqa: E402


def test_variant_rules():
    old, new, radial = np.array([2.0, 2.0, 2.0]), np.array([1.1, 2.1, 1.05]), np.array([1.0, 2.0, 1.0])
    assert np.array_equal(K.variant_lengths(old, new, radial, "new"), new)
    assert np.array_equal(K.variant_lengths(old, new, radial, "old"), old)
    assert np.array_equal(K.variant_lengths(old, new, radial, "end_only"), radial)
    np.testing.assert_allclose(K.variant_lengths(old, new, radial, "length_only"), [2.2, 2.1, 2.1])  # old end cells, the path factor of each station
    with pytest.raises(ValueError, match="T64_VARIANT"):
        K.variant_lengths(old, new, radial, "nope")


def _projector():
    from aeroelast.solvers.bem import force_projection as fpm

    return fpm.ForceProjector


@pytest.fixture
def pristine(monkeypatch):
    """Whatever a test does to the class is undone: the class attribute is put back by monkeypatch."""
    cls = _projector()
    monkeypatch.setattr(cls, "integration_lengths", cls.integration_lengths)
    return cls


def test_import_and_reload_do_not_patch_the_projector(pristine):
    import importlib

    original = pristine.integration_lengths
    importlib.reload(K)
    importlib.reload(K)
    assert pristine.integration_lengths is original


def test_plugin_hooks_patch_idempotently_and_undo(pristine, monkeypatch):
    calls = []

    def original(self, bem_result, strip_lengths=None):
        calls.append((bem_result, strip_lengths))
        return "orig"

    monkeypatch.setattr(pristine, "integration_lengths", original)
    monkeypatch.setenv("T64_VARIANT", "new")
    K.pytest_configure(None)
    patched = pristine.integration_lengths
    assert patched is not original
    K.pytest_configure(None)  # a second configure (or a reload in between) must not wrap the wrapper
    assert pristine.integration_lengths is patched
    assert patched(None, "bem", "len") == "orig" and calls == [("bem", "len")]  # one call through to the original: single wrap
    K.pytest_unconfigure(None)
    assert pristine.integration_lengths is original
    K.pytest_unconfigure(None)  # unconfigure without a patch in place is a no-op
    assert pristine.integration_lengths is original


def test_plugin_reads_the_variant_at_configure_time(pristine, monkeypatch):
    monkeypatch.setenv("T64_VARIANT", "old")
    K.pytest_configure(None)
    try:
        assert K.VARIANT == "old"
    finally:
        K.pytest_unconfigure(None)
