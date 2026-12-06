"""Pure helpers of tools/l5tw_t12_core.py (closed forms)."""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t12_core as C  # noqa: E402


def test_rel_change_closed_form_and_nan():
    assert C.rel_change(1.1, 1.0) == pytest.approx(0.1)
    assert C.rel_change(0.5, 1.0) == pytest.approx(-0.5)
    assert math.isnan(C.rel_change(1.0, 0.0))
    assert math.isnan(C.rel_change(float("nan"), 1.0))
    assert math.isnan(C.rel_change(None, 1.0))


def test_modes_slice_is_one_based_inclusive_and_tolerates_short_lists():
    v = [1, 2, 3, 4, 5, 6, 7, 8, 9]
    assert C.modes_slice(v) == [5.0, 6.0, 7.0, 8.0]
    assert C.modes_slice(v, 1, 2) == [1.0, 2.0]
    assert C.modes_slice(v[:6]) == [5.0, 6.0]
    with pytest.raises(ValueError):
        C.modes_slice(v, 0, 3)
    with pytest.raises(ValueError):
        C.modes_slice(v, 4, 3)


def test_rotation_core_extent_and_threshold():
    z = np.arange(10.0)
    rot = np.array([0.0, 0.1, 0.2, 0.9, 1.0, 0.6, 0.5, 0.49, 0.1, 0.0])
    r = C.rotation_core(rot, z)
    assert r["max_rot"] == 1.0 and r["z_at_max"] == 4.0 and r["node"] == 4
    assert r["core_threshold"] == 0.5
    assert (r["core_n"], r["core_z_min"], r["core_z_max"]) == (4, 3.0, 6.0)  # 0.9, 1.0, 0.6, 0.5 (>= threshold, 0.49 out)
    assert C.rotation_core(rot, z, frac=1.0)["core_n"] == 1


def test_rotation_core_rejects_bad_input():
    with pytest.raises(ValueError):
        C.rotation_core([1.0, 2.0], [1.0])
    with pytest.raises(ValueError):
        C.rotation_core([], [])
    with pytest.raises(ValueError):
        C.rotation_core([1.0], [1.0], frac=0.0)


def test_barrier_summary_bracket():
    att = [{"lam": 0.02, "converged": True}, {"lam": 0.04, "converged": True}, {"lam": 0.05, "converged": False}, {"lam": 0.04875, "converged": True},
           {"lam": 0.05, "converged": False}]
    b = C.barrier_summary(att)
    assert b["last_converged"] == 0.04875 and b["first_failed_above"] == 0.05
    assert (b["n_attempts"], b["n_failed"], b["n_budget_exhausted"]) == (5, 2, 0)


def test_barrier_summary_no_failure_and_no_success():
    assert C.barrier_summary([{"lam": 0.1, "converged": True}])["first_failed_above"] is None
    b = C.barrier_summary([{"lam": 0.1, "converged": False}])
    assert b["last_converged"] is None and b["first_failed_above"] == 0.1


def test_md_table_shape_and_row_check():
    t = C.md_table(["a", "b"], [[1, 2], [3, 4]])
    assert t.splitlines() == ["| a | b |", "|---|---|", "| 1 | 2 |", "| 3 | 4 |"]
    with pytest.raises(ValueError):
        C.md_table(["a", "b"], [[1]])


def test_map_dof_field_permutation_and_extra_nodes():
    X_src = np.array([[0.0, 0, 0], [1.0, 0, 0], [2.0, 0, 0]])
    f = np.zeros((3, 6))
    f[0, :3] = [1, 2, 3]
    f[2, 3:] = [4, 5, 6]  # node 1 unloaded: it need not exist in the destination
    X_dst = np.array([[2.0, 0, 0], [5.0, 5, 5], [0.0, 0, 1e-9]])
    out = C.map_dof_field(X_src, f.ravel(), X_dst).reshape(3, 6)
    assert out[2].tolist() == [1, 2, 3, 0, 0, 0] and out[0].tolist() == [0, 0, 0, 4, 5, 6] and not out[1].any()
    assert np.linalg.norm(out) == pytest.approx(np.linalg.norm(f))


def test_map_dof_field_rejects_missing_or_doubled_node():
    X_src = np.array([[0.0, 0, 0], [1.0, 0, 0]])
    f = np.ones((2, 6)).ravel()
    with pytest.raises(ValueError):
        C.map_dof_field(X_src, f, np.array([[0.0, 0, 0], [1.5, 0, 0]]))  # node 1 has nothing within 1e-6
    with pytest.raises(ValueError):
        C.map_dof_field(np.array([[0.0, 0, 0], [1e-4, 0, 0]]), f, np.array([[0.0, 0, 0], [9.0, 9, 9]]), tol=1e-3)  # both land on the same node
    with pytest.raises(ValueError):
        C.map_dof_field(X_src, f[:-1], X_src)


def test_barrier_summary_ignores_budget_exhausted_attempts():
    att = [{"lam": 0.045, "converged": True}, {"lam": 0.0475, "converged": False}, {"lam": 0.0472, "converged": False, "budget_exhausted": True},
           {"lam": 0.04719, "converged": False, "budget_exhausted": True}]
    b = C.barrier_summary(att)
    assert b["last_converged"] == 0.045 and b["first_failed_above"] == 0.0475
    assert (b["n_attempts"], b["n_failed"], b["n_budget_exhausted"]) == (2, 1, 2)
