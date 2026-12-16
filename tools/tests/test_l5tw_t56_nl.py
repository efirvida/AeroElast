"""Tests of the Newton selector of ``tools/l5tw_t56_nl.py`` (L5 T56 Part B): both variants solve a small nonlinear system and the line-search one survives a step the full Newton overshoots."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
nl = pytest.importorskip("l5tw_t56_nl")


def toy(kind, x0):
    """R(x) = arctan(x) (root 0; full Newton diverges from |x0| > 1.39): scalar, one free DOF."""
    newton = nl.make_newton(kind)
    res = lambda u: np.arctan(u)  # noqa: E731
    solve = lambda u, rhs, free: rhs / (1.0 / (1.0 + u**2))  # noqa: E731
    return newton(np.array([x0]), res, solve, np.array([0]), ref_norm=1.0, rtol=1e-10, etol=1e-14, max_it=40)


@pytest.mark.parametrize("kind", ["full", "ls"])
def test_both_newton_variants_converge_from_a_good_start(kind):
    out = toy(kind, 0.5)
    assert out["converged"] and out["u"][0] == pytest.approx(0.0, abs=1e-8)


def test_full_newton_diverges_where_the_line_search_converges():
    full, ls = toy("full", 3.0), toy("ls", 3.0)
    assert not full["converged"]
    assert ls["converged"] and ls["u"][0] == pytest.approx(0.0, abs=1e-8)


def test_ls_result_has_the_fields_the_march_uses():
    out = toy("ls", 0.5)
    for k in ("u", "converged", "iterations", "residual", "history"):
        assert k in out
