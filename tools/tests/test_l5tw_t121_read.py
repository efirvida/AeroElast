"""L5 two-way T121 read stage: gates that only withhold, the extended spanwise rows with their stamps, the locality check and the summary per radius (``tools/l5tw_t121_read.py``) on synthetic products."""

from __future__ import annotations

import copy
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(REPO))
import l5tw_t121 as M  # noqa: E402
import l5tw_t121_read as R  # noqa: E402

N = 53
R_STRIP = np.linspace(3.97, 120.0, N)


def product(mesh, op="K", shift=0.0):
    deg = -4.0 * (R_STRIP / 120.0) ** 2 + shift * (R_STRIP > 60.0)
    flags = ["CLEAR"] * N
    if mesh in M.OUT_OF_GATE:
        flags[3] = "DIRECT"
    ar = M.EXPECTED_AR.get(mesh, 0)
    return {"stamp": M.stamp_of(mesh) if mesh in M.EXPECTED_AR else "", "gate_report": {"violations": {"ar_above_limit": ar, "non_positive_jacobian": 0}, "offending": [{}] * ar},
            "config": {"mesh": mesh, "op": op, "variant": "base", "smoke": False, "backward_error": {"eta": 1e-17}, "strips_equal_t119": True, "participant_subset": True},
            "ref_r": R_STRIP.tolist(), "ring_z_blade_m": (R_STRIP - 3.97).tolist(), "strip_flags": flags, "ring_strip_deg": deg.tolist(), "box_strip_deg": deg.tolist(),
            "summary": M.D.twist_summary(R_STRIP, deg, deg), "load": {"conserve": {"pass": True, "force_rel": 0.0, "moment_rel": 0.0}}, "ring_without_offending": {"3": {"n_ring": 60, "n_removed": 2, "ring_deg": 0.1, "ring_without_deg": 0.105}} if ar else {},
            "tip_flap_m": 10.0, "tip_edge_m": 1.0}


def runs(shift=0.0):
    t119 = {(m, op): product(m, op) for m in ("N20_S15", "N20_S20", "N20_S25", "N20_S30", "N30_S30") for op in M.OPS}
    t121 = {(m, op): product(m, op, shift if m in M.OUT_OF_GATE else 0.0) for m in (*M.OUT_OF_GATE, M.CONTROL_MESH) for op in M.OPS}
    return t119, t121


def test_every_gate_passes_on_clean_products_and_the_control_equals_t119():
    a, b = runs()
    g = R.gates(a, b)
    assert g["control"]["pass"] and not g["withheld"]


def test_a_failed_control_withholds_every_mesh_and_a_failed_solve_only_its_own():
    a, b = runs()
    b[("N20_S30", "K")]["ring_strip_deg"][10] += 1e-6
    assert set(R.gates(a, b)["withheld"]) == set(M.OUT_OF_GATE)
    a, b = runs()
    b[("N30_S40", "Keff")]["config"]["backward_error"]["eta"] = 1e-9
    assert R.gates(a, b)["withheld"] == {"N30_S40": ["G-store-BE (Keff)"]}
    a, b = runs()
    b[("N20_S35", "K")]["gate_report"]["violations"]["ar_above_limit"] = 40
    assert "N20_S35" in R.gates(a, b)["withheld"]
    a, b = runs()
    del b[("N20_S35", "K")]
    assert R.gates(a, b)["withheld"]["N20_S35"] == ["no run (K)"]


def test_the_rows_hold_the_extended_sequence_and_the_summary_needs_all_four_cells():
    a, b = runs()
    rows = R.outcome_rows(a, b, {})
    r = next(x for x in rows if (x["n"], x["op"], x["tag"], x["radius"]) == (20, "K", "ring", "0.8"))
    assert list(r["values"]) == ["N20_S15", "N20_S20", "N20_S25", "N20_S30", "N20_S35", "N20_S40"] and r["outcome"]["label"] == M.WITHIN
    assert R.radius_summary(rows)["ring"]["0.8"]["all_within"]
    b[("N30_S40", "Keff")] = product("N30_S40", "Keff", 0.3)
    s = R.radius_summary(R.outcome_rows(a, b, {}))["ring"]["0.8"]
    assert not s["all_within"] and s["outside"] == ["N30 Keff"]


def test_a_withheld_mesh_gives_a_withheld_row_and_never_a_within():
    a, b = runs()
    rows = R.outcome_rows(a, b, {"N20_S40": ["x"]})
    assert {r["outcome"]["label"] for r in rows if r["n"] == 20} == {"WITHHELD"}
    assert not R.radius_summary(rows)["ring"]["0.6"]["all_within"]


def test_the_locality_check_reports_the_flagged_strips_and_the_left_out_read():
    a, b = runs()
    loc = R.locality(a, b)["N20_S35|K"]
    assert loc["flagged_strips"] == {"3": "DIRECT"} and loc["left_out"]["3"]["moves_deg"] == np.float64(0.105) - 0.1 and not loc["left_out"]["3"]["affected"]
    c = copy.deepcopy(b)
    c[("N20_S35", "K")]["ring_without_offending"]["3"]["ring_without_deg"] = 0.2
    assert R.locality(a, c)["N20_S35|K"]["left_out"]["3"]["affected"]


def test_every_out_of_gate_number_of_the_tables_is_stamped():
    a, b = runs()
    text = R.render(R.build(a, b))
    for line in text.splitlines():
        if any(m in line for m in M.OUT_OF_GATE) and line.startswith("|"):
            assert "OUT-OF-GATE" in line, line
