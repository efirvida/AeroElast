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
