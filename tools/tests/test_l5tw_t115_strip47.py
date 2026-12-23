"""L5 two-way T115 addendum 1 (``logs/l5_twoway/t115/README_addendum1.md``): the box read at strip 47 on the stored N20 / N30 / N30s / N40s fields.

Pure rules on synthetic data (the borrowed window, the verdict of addendum section 3, the large-rotation locator) and the control C1 on the stored products: the re-implemented production box_skin read reproduces the
stored ``box_strip_deg`` / ``ring_strip_deg`` and the fallback strips of every field (skipped when the untracked ``fields/`` are absent).
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t115_strip47 as S  # noqa: E402

T115 = REPO / "logs/l5_twoway/t115"
DECK = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"


# ---------------------------------------------------------------------------------------------------------------- the borrowed window
def test_a_ring_without_a_window_borrows_the_nearest_donor_within_one_metre_and_otherwise_has_none():
    donors = [(10.0, (0.2, 0.7)), (12.0, (0.25, 0.75)), (13.4, (0.3, 0.8))]
    assert S.borrow_window((0.1, 0.6), 11.0, donors) == ((0.1, 0.6), "own", None)  # a window of its own is kept
    assert S.borrow_window(None, 10.4, donors) == ((0.2, 0.7), "borrowed", pytest.approx(10.0))
    assert S.borrow_window(None, 11.9, donors)[0] == (0.25, 0.75)
    assert S.borrow_window(None, 12.5, donors)[2] == pytest.approx(12.0)  # nearest, not first
    assert S.borrow_window(None, 14.41, donors) == (None, "none", None)  # 1.01 m from the nearest donor
    assert S.borrow_window(None, 14.4, donors)[1] == "borrowed"  # inclusive at 1.0 m
    assert S.borrow_window(None, 5.0, []) == (None, "none", None)


# ---------------------------------------------------------------------------------------------------------------- the verdict rule of the addendum
def verdict(d_own=-0.184, d_w30=-0.18, d_w40=-0.19, differ=True, c1=True):
    return S.verdict(d_own, d_w30, d_w40, windows_differ=differ, c1_ok=c1)


def test_verdict_i_read_artefact_needs_a_different_window_or_fallback_and_the_difference_gone_under_a_common_window():
    assert verdict(d_w30=0.03, d_w40=-0.05, differ=True)[0] == "i"  # both common-window differences <= 0.05 deg: inclusive
    assert verdict(d_w30=0.03, d_w40=-0.0501, differ=True)[0] != "i"
    assert verdict(d_w30=0.01, d_w40=0.02, differ=False)[0] == "iii"  # the windows are the same: the difference cannot be a window artefact


def test_verdict_ii_real_difference_needs_it_to_persist_under_both_common_windows_at_0p10_deg():
    assert verdict(d_w30=-0.10, d_w40=-0.15, differ=True)[0] == "ii"  # inclusive at 0.10
    assert verdict(d_w30=-0.0999, d_w40=-0.15, differ=True)[0] == "iii"
    assert verdict(d_w30=0.12, d_w40=-0.12, differ=False)[0] == "ii"  # the rule does not need a window difference for (ii)


def test_verdict_iii_when_the_control_fails_or_the_evidence_is_mixed():
    assert verdict(d_w30=-0.01, d_w40=-0.15, differ=True)[0] == "iii"  # one common window removes it, the other keeps it
    assert verdict(d_w30=0.0, d_w40=0.0, differ=True, c1=False)[0] == "iii"
    assert verdict(d_w30=-0.2, d_w40=-0.2, differ=True, c1=False)[0] == "iii"
    assert "C1" in verdict(c1=False)[1]


def test_windows_differ_by_fractions_by_fallback_or_by_the_box_share_of_the_ring():
    a = {"window": (0.20, 0.70), "fallback": False, "box_share": 0.50}
    assert not S.windows_differ(a, {**a, "window": (0.205, 0.695)})  # <= 0.01 on both bounds
    assert S.windows_differ(a, {**a, "window": (0.20, 0.7101)})
    assert S.windows_differ(a, {**a, "fallback": True})
    assert S.windows_differ(a, {**a, "box_share": 0.5501}) and not S.windows_differ(a, {**a, "box_share": 0.55})


# ---------------------------------------------------------------------------------------------------------------- locating the large rotations
def test_large_rotations_report_node_component_normal_part_and_count():
    u = np.zeros((4, 6))
    u[1, 3:] = [0.0, 0.0, 0.8]  # a drilling-like rotation about z of node 1
    u[2, 3:] = [0.6, 0.0, 0.0]
    u[3, 3:] = [0.1, 0.1, 0.1]
    normals = np.array([[0.0, 0.0, 1.0]] * 4)
    out = S.large_rotations(u, normals, threshold=0.5)
    assert out["n_dofs_above"] == 2 and out["nodes"] == [1, 2] and out["n_nodes"] == 2
    assert out["max_abs"] == pytest.approx(0.8) and out["max_node"] == 1 and out["max_component"] == "z"
    assert out["normal_part"][1] == pytest.approx(0.8) and out["normal_part"][2] == pytest.approx(0.0)  # node 2 rotates about an in-surface axis


def test_a_plane_fit_normal_of_a_tilted_patch_is_its_normal():
    rng = np.random.default_rng(0)
    pts = np.column_stack([rng.uniform(-1, 1, 30), rng.uniform(-1, 1, 30), np.zeros(30)])
    n_true = np.array([0.0, -np.sin(0.3), np.cos(0.3)])
    rot = np.array([[1, 0, 0], [0, np.cos(0.3), -np.sin(0.3)], [0, np.sin(0.3), np.cos(0.3)]])
    n = S.plane_normal(pts @ rot.T)
    assert abs(float(n @ n_true)) == pytest.approx(1.0, abs=1e-12)


# ---------------------------------------------------------------------------------------------------------------- C1 on the stored fields
FIELDS = [T115 / "fields" / f"{n}_K.npz" for n in ("N20_t14", "N30_t14", "N30s", "N40s")]
needs = pytest.mark.skipif(not all(p.exists() for p in FIELDS) or not DECK.exists(), reason="stored T115 fields (untracked) or the deck are not present")


@needs
@pytest.mark.parametrize("name", ["N20_t14", "N30_t14", "N30s", "N40s"])
def test_control_c1_the_reimplemented_box_skin_read_reproduces_the_stored_strips_and_fallbacks(name):
    os.environ.setdefault("IEA15_DECK_DIR", str(DECK))
    fld = S.load_field(name)
    reads = S.strip_reads(fld)
    js = json.loads((T115 / f"shell_{name}_K.json").read_text())
    new_box, old_box = np.array(reads["box_strip_deg"], float), np.array(js["box_strip_deg"], float)
    new_ring, old_ring = np.array(reads["ring_strip_deg"], float), np.array(js["ring_strip_deg"], float)
    assert np.array_equal(np.isnan(new_box), np.isnan(old_box)) and np.array_equal(np.isnan(new_ring), np.isnan(old_ring))
    assert np.nanmax(np.abs(new_box - old_box)) <= 1e-9 and np.nanmax(np.abs(new_ring - old_ring)) <= 1e-9
    assert reads["fallback_strips"] == js["config"]["box_fallback_strips"]


def test_locate_rotations_finds_a_drilling_rotation_at_a_skin_node_of_a_flat_patch():
    """A flat patch in the x-y plane (shell normal z, span along x), one skin node with a 0.9 rad rotation about z (the drilling dof), one web node with 0.7 rad about x: the locator reports node, part, the normal part,
    the chord fraction on its section layer and the position along the span."""
    rng = np.random.default_rng(1)
    xy = rng.uniform(0.0, 1.0, size=(80, 2))
    X = np.column_stack([xy[:, 0] * 10.0, xy[:, 1], np.zeros(80)])
    sup = np.ones(80, bool)
    sup[7] = False  # a node that is not a coupling node: web / cap
    u6 = np.zeros((80, 6))
    u6[3, 5] = 0.9
    u6[7, 3] = 0.7
    out = S.locate_rotations(X, sup, u6, span=np.array([1.0, 0.0, 0.0]), threshold=0.5, k=8)
    assert out["n_dofs_above"] == 2 and [r["node"] for r in out["rows"]] == [3, 7]
    r3, r7 = out["rows"]
    assert r3["part"] == "skin" and r3["component"] == "z" and r3["value"] == pytest.approx(0.9) and abs(r3["normal_part"]) == pytest.approx(0.9, abs=1e-9) and r3["tangential_norm"] == pytest.approx(0.0, abs=1e-9)
    assert r7["part"] == "non-coupling" and abs(r7["normal_part"]) < 1e-9 and r7["tangential_norm"] == pytest.approx(0.7, abs=1e-9)
    assert r3["span_m"] == pytest.approx(X[3, 0])
    assert 0.0 <= r3["chord_fraction"] <= 1.0
