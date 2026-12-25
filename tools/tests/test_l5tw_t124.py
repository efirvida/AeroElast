"""Pure functions of tools/l5tw_t124.py."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t124 as T

ISO = {"E": 3.44e9, "nu": 0.3, "G": None, "rho": 1235.0}
ORT = {"E": [40e9, 10e9, 10e9], "nu": [0.25, 0.3, 0.3], "G": [4e9, 4e9, 4e9], "rho": 1900.0}
MAT = {"Gelcoat": ISO, "glass_uni": ORT, "glass_triax": ORT}


def raw(layups, ids):
    n = len(ids)
    el = np.array([[i, i + 1, i + 2 + n, i + 1 + n] for i in range(n)])
    par = np.zeros((n, 4, 2))
    par[:, :, 0], par[:, :, 1] = 0.8, 0.995
    return {"nodes": np.zeros((2 * n + 2, 3)), "elements": el, "surfaces": np.array(["skin"] * n), "params": par, "layup_id": np.array(ids), "areas": np.full(n, 2.0), "tables_json": np.frombuffer(json.dumps({"layups": layups, "materials": MAT}).encode(), np.uint8)}


def test_bending_of_an_isotropic_plate_is_eh3_over_12():
    d11, d22 = T.bending([["Gelcoat", 1e-3, 0.0]], MAT)
    assert d11 == d22 == pytest.approx(3.44e9 * 1e-9 / (12 * 0.91), rel=1e-12)


def test_bending_swaps_with_the_fibre_angle_and_does_not_see_a_split_ply():
    a, b = T.bending([["glass_uni", 2e-3, 0.0]], MAT), T.bending([["glass_uni", 2e-3, 90.0]], MAT)
    assert a == pytest.approx(b[::-1], rel=1e-9) and a[0] == pytest.approx(4 * a[1], rel=1e-12)
    assert T.bending([["glass_uni", 1e-3, 0.0], ["glass_uni", 1e-3, 0.0]], MAT) == pytest.approx(a, rel=1e-12)


def test_changed_elements_counts_laminates_and_mass_not_table_order():
    a = raw([[["Gelcoat", 1e-3, 0.0]], [["Gelcoat", 1e-3, 0.0], ["glass_uni", 2e-3, 0.0]]], [0, 1, 1])
    b = raw([[["Gelcoat", 1e-3, 0.0], ["glass_uni", 2e-3, 0.0]]], [0, 0, 0])
    r = T.changed_elements(a, b)
    assert r["n_changed"] == 1 and r["ids"] == [0] and r["h_before_mm"] == [1.0, 1.0] and r["h_after_mm"] == [3.0, 3.0]
    assert r["mass_after_kg"] - r["mass_before_kg"] == pytest.approx(2.0 * 1900.0 * 2e-3)
    b["nodes"] = b["nodes"] + 1.0
    with pytest.raises(RuntimeError):
        T.changed_elements(a, b)


def test_candidate_rules_at_the_ends_of_the_taper():
    nbr = [["glass_uni", 1e-3, 0.0], ["glass_triax", 2e-3, 0.0], ["Gelcoat", 1e-3, 0.0]]
    h = lambda t, rule: sum(p[1] for p in T.ruled({"own": [["glass_uni", t, 0.0], ["Gelcoat", 1e-3, 0.0]], "nbr": nbr}, rule))  # noqa: E731
    assert [h(t, "topup") for t in (4e-3, 2e-3, 1e-3, 1e-9)] == pytest.approx([5e-3, 3e-3, 3e-3, 3e-3])
    assert [h(t, "extend") for t in (4e-3, 1e-3)] == pytest.approx([7e-3, 4e-3])
    assert h(1.001e-3, "threshold") == pytest.approx(2.001e-3) and h(0.999e-3, "threshold") == pytest.approx(3.999e-3)
