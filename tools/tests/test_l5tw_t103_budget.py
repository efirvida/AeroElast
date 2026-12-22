"""L5 T103 (README logs/l5_twoway/t103/README.md, addendum 1 section 7): the budget helpers of ``tools/l5tw_t103_budget.py``: the C-family cells of ours, the exact telescoping of a list of cells into terms, the gates."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t103_budget as B  # noqa: E402


def strips(n=11, flap=0.0):
    r = np.linspace(4.0, 120.0, n)
    return {"r": r, "np": np.full(n, 50.0), "tp": np.full(n, 5.0), "mp": np.full(n, -2.0), "w": np.full(n, 11.6),
            "pos": B.positions_handed(r, flap * (r - 4.0) ** 2 / 116.0**2, np.zeros(n), 3.97, -4.0)}


def test_handed_positions_put_the_span_on_the_coned_axis_and_the_flap_on_x():
    pos = B.positions_handed(np.array([3.97, 53.97]), np.array([0.0, 2.0]), np.array([0.0, -1.0]), 3.97, -4.0)
    b = np.radians(-4.0)
    assert pos[0, 2] == pytest.approx(3.97 * np.cos(b)) and pos[0, 1] == 0.0  # root at the hub radius along the coned axis
    assert pos[1, 1] == pytest.approx(-1.0)  # presweep is y
    assert pos[1, 0] == pytest.approx(2.0 * np.cos(b) + 53.97 * np.sin(b))  # x = crv cos(b) + zb sin(b)
    assert pos[1, 2] == pytest.approx(-2.0 * np.sin(b) + 53.97 * np.cos(b))


def test_cell_follower_minus_dead_is_positive_for_a_downwind_deflection_with_edge_offset():
    s = strips(flap=14.0)
    s["pos"][:, 1] = -1.4 * (s["r"] - 4.0) ** 2 / 116.0**2  # edge deflection toward -y grows to the tip
    a_ref = np.radians(np.linspace(0.0, -5.7, len(s["r"])))
    a_def = np.radians(np.linspace(0.0, 12.4, len(s["r"])))
    dead = B.cell(s, np.radians(-4.0) + a_ref, np.radians(-4.0))
    foll = B.cell(s, np.radians(-4.0) + a_def, np.radians(-4.0))
    assert foll["torque_full"] > dead["torque_full"]  # the radial component turns inward: y F_z with y < 0 and F_z < 0 adds torque
    assert foll["thrust"] > dead["thrust"]  # cos(theta) of the normal load: the deformed axis is closer to the rotor plane than the upwind-coned reference (T58: +0.54 %)


def test_telescope_is_exact_and_ordered():
    cells = [("N0", -4.3), ("C0", -4.7), ("C1", -2.9), ("C2", -3.4)]
    t = B.telescope(cells)
    assert [x[0] for x in t["terms"]] == ["N0 -> C0", "C0 -> C1", "C1 -> C2"]
    assert sum(x[1] for x in t["terms"]) == pytest.approx(-3.4 - -4.3)
    assert t["start"] == -4.3 and t["end"] == -3.4 and t["identity_error"] == pytest.approx(0.0, abs=1e-15)


def test_cancelling_pairs_are_those_of_opposite_sign_each_above_the_resolution_with_a_small_sum():
    pairs = B.cancelling_pairs([("a", 1.9), ("b", -0.55), ("c", 0.4), ("d", -1.8), ("e", 0.05)], resolution=0.2, sum_limit=0.2)
    assert ("a", "d") in [(p[0], p[1]) for p in pairs]  # 1.9 - 1.8 = 0.1 < 0.2
    assert all("e" not in p[:2] for p in pairs)  # below the resolution: never a member


def test_gate_relative_and_absolute():
    assert B.gate(1.0005, 1.0, 1e-3, "rel")["pass"] and not B.gate(1.01, 1.0, 1e-3, "rel")["pass"]
    assert B.gate(0.04, 0.0, 0.05, "abs")["pass"] and not B.gate(0.06, 0.0, 0.05, "abs")["pass"]
