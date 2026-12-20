"""L5 T84 step 2: the SONATA driver's pure part (tools/l5tw_t84_sonata.py).  The SONATA calls themselves are exercised by the control run of the unit (gate G-E2), not here."""

from __future__ import annotations

import ast
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t84_sonata as S  # noqa: E402

REPO = Path(__file__).resolve().parents[2]


def l7n_flags() -> dict:
    """The flag dict of tools/l7n_sonata.py as written there (parsed from its source, not copied)."""
    tree = ast.parse((REPO / "tools/l7n_sonata.py").read_text())
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "flags" for t in node.targets) and isinstance(node.value, ast.Dict):
            return {ast.literal_eval(k): ast.literal_eval(v) if not isinstance(v, ast.Name) else v.id for k, v in zip(node.value.keys, node.value.values, strict=True)}
    raise AssertionError("flags dict not found in l7n_sonata.py")


def test_blade_kwargs_carry_the_cutoff_style_as_an_int():
    kw = S.blade_kwargs("w.yaml", 0.5, 0, 400)
    assert kw["cutoff_style"] == 0 and isinstance(kw["cutoff_style"], int)
    assert kw["stations"] == [0.5] and kw["filename"] == "w.yaml"


def test_blade_flags_are_those_of_the_stored_pipeline_except_nothing():
    """Only the cutoff style may differ from the T71 driver: every flag value of l7n_sonata.py is reproduced."""
    mine, theirs = S.blade_flags(400), l7n_flags()
    theirs["mesh_resolution"] = 400  # the l7n script reads it from argv (variable `res`)
    for k, v in theirs.items():
        assert mine[k] == v, k


def test_cutoff_style_outside_the_four_styles_of_cutoff_py_is_refused():
    with pytest.raises(ValueError):
        S.blade_kwargs("w.yaml", 0.5, 4, 400)
    with pytest.raises(ValueError):
        S.blade_kwargs("w.yaml", 0.5, -1, 400)
