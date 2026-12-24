"""L5 two-way T119: the read stage (``tools/l5tw_t119_read.py``) on synthetic products: the level arrays of a family, the per-strip and per-radius verdicts, the combined verdict of the chordwise and spanwise families, the gates of a
run, the control quantities in percent, the web floor against its baseline."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(REPO))
import l5tw_t119 as D  # noqa: E402
import l5tw_t119_read as R  # noqa: E402

NS = 6  # strips of a synthetic run


def _doc(mesh, variant, op, ring, box, *, be=1e-17, rot=None, flap=14.0, edge=0.5, z=None):
    ring, box = np.asarray(ring, float), np.asarray(box, float)
    at = {"0.6": float(ring[2]), "0.8": float(ring[3]), "0.95": float(ring[4])}
    return {"config": {"mesh": mesh, "variant": variant, "op": op, "backward_error": {"eta": be, "k_norm": 6e10, "u_norm": 14.0, "f_norm": 17.0, "resid_norm": 1e-5}, "strips_equal_t115": True, "nodes_equal_unfloored": True, "smoke": False,
                       "fields_sha256": "x", "node_count": 10, "n_dof": 60},
            "ref_r": np.linspace(4.0, 121.0, NS).tolist(), "ring_z_blade_m": (np.linspace(4.0, 121.0, NS) - 3.97).tolist(),
            "summary": {"ring_increment_strip_deg": ring.tolist(), "box_increment_strip_deg": box.tolist(), "ring_increment_at": at, "box_increment_at": {"0.6": float(box[2]), "0.8": float(box[3]), "0.95": float(box[4])},
                        "ring_at": at, "box_at": at, "ring_at_eta025": 0.0, "box_at_eta025": 0.0},
            "tip_flap_m": flap, "tip_edge_m": edge, "rotations": rot or {"max_rot_rad": 0.1, "n_dofs_above": 0, "web_end": {"n_nodes_above": 0, "max_rot_rad": 0.0}}, "work_J": 1.0}


def _runs(profiles: dict, op="K"):
    """``profiles``: mesh -> ring increments (NS,)"""
    return {(m, "base", op): _doc(m, "base", op, p, p + 0.2) for m, p in profiles.items()}


def test_levels_array_follows_the_family_order_and_a_missing_mesh_is_a_nan_row():
    profiles = {m: np.full(NS, float(i)) for i, m in enumerate(D.CHORD_FAMILY)}
    runs = _runs(profiles)
    lev = R.levels_array(runs, D.CHORD_FAMILY, "K", "ring")
    assert lev.shape == (4, NS) and lev[:, 0].tolist() == [0.0, 1.0, 2.0, 3.0]
    del runs[("N30_S30", "base", "K")]
    lev = R.levels_array(runs, D.CHORD_FAMILY, "K", "ring")
    assert np.isnan(lev[2]).all() and not np.isnan(lev[[0, 1, 3]]).any()
    box = R.levels_array(_runs(profiles), D.CHORD_FAMILY, "K", "box")
    assert box[:, 0].tolist() == pytest.approx([0.2, 1.2, 2.2, 3.2])


def test_family_verdicts_apply_the_verdict_per_strip_and_per_radius_with_the_family_parameter():
    FAM3 = D.SPAN_FAMILIES[20][1:]  # three levels: S20, S25, S30
    h = D.family_h(FAM3, "span")
    base = np.array([-0.5, -1.0, -2.0, -3.0, -4.0, -4.1])
    profiles = {"N20_S20": base + 0.30, "N20_S25": base + 0.05, "N20_S30": base}  # the last difference is 0.05 deg everywhere
    fam = R.family_verdicts(_runs(profiles), FAM3, "span", "K", "ring")
    assert fam["h"] == pytest.approx(h) and len(fam["strip"]) == NS
    # strip 0: finest -0.5, band 0.01 (floor), |d| 0.05 -> NOT CONVERGED; strip 5: finest -4.1, band 0.041, |d| 0.05 -> NOT CONVERGED
    assert fam["strip"][0]["label"] == "NOT CONVERGED" and fam["strip"][5]["label"] == "NOT CONVERGED"
    assert set(fam["at"]) == {"0.6", "0.8", "0.95"} and fam["at"]["0.95"]["label"] == "NOT CONVERGED"
    # differences of 0.2 and 0.02 (ratio 10: an order of about 6 and a negligible remaining error): within the band of the large twists, outside the band of the small ones
    profiles = {"N20_S20": base + 0.22, "N20_S25": base + 0.02, "N20_S30": base}
    fam = R.family_verdicts(_runs(profiles), FAM3, "span", "K", "ring")
    assert fam["strip"][0]["label"] == "NOT CONVERGED" and fam["strip"][5]["label"] == "CONVERGED" and fam["strip"][5]["order"] > 3.0
    assert fam["n_strips_not_converged"] == int(sum(v["label"] != "CONVERGED" for v in fam["strip"]))
    assert fam["max_last_diff_deg"] == pytest.approx(0.02)


def test_combined_label_is_the_worst_of_the_families_and_converged_only_if_all_are():
    assert R.combined_label(["CONVERGED", "CONVERGED"]) == "CONVERGED"
    assert R.combined_label(["CONVERGED", "WITHIN BAND, NON-MONOTONE"]) == "WITHIN BAND, NON-MONOTONE"
    assert R.combined_label(["WITHIN BAND, NON-MONOTONE", "NOT CONVERGED", "CONVERGED"]) == "NOT CONVERGED"
    assert R.combined_label(["CONVERGED", "NOT EVALUABLE"]) == "NOT EVALUABLE"
    assert R.combined_label(["TWO LEVELS: NO ORDER", "CONVERGED"]) == "TWO LEVELS: NO ORDER"
    assert R.combined_label([]) == "NOT EVALUABLE"
    assert R.is_converged("CONVERGED") and not R.is_converged("WITHIN BAND, NON-MONOTONE")


def test_control_quantities_are_judged_in_percent_of_the_finest_value():
    h = D.family_h(D.CHORD_FAMILY[1:], "chord")
    # tip flap in metres: 14.00, 14.10, 14.12: the last difference is 0.14 % of the finest value: inside the 1 % band although 0.02 m is > 0.01
    v = R.verdict_pct([14.00, 14.10, 14.12], h)
    assert v["label"] != "NOT CONVERGED" and v["last_diff_pct_of_finest"] == pytest.approx(100 * 0.02 / 14.12)
    v = R.verdict_pct([14.0, 14.5, 15.0], h)
    assert v["label"] == "NOT CONVERGED"
    v = R.verdict_pct([14.0, 14.0, 14.0], h)  # no change
    assert v["label"] == "CONVERGED"


def test_a_run_passes_the_store_gate_iff_its_backward_error_is_within_1e_minus_12_inclusive():
    ok = _doc("N20_S20", "base", "K", np.zeros(NS), np.zeros(NS), be=1e-12)
    assert R.store_gate(ok)["pass"]
    bad = _doc("N20_S20", "base", "K", np.zeros(NS), np.zeros(NS), be=1.1e-12)
    assert not R.store_gate(bad)["pass"]
    none = _doc("N20_S20", "base", "K", np.zeros(NS), np.zeros(NS))
    none["config"]["backward_error"] = None  # a smoke run has none: it cannot pass
    assert not R.store_gate(none)["pass"]


def test_the_t115_control_compares_the_strip_reads_of_n30_s30_base_with_t115s_n30s_within_1e_minus_9_deg():
    ring = np.array([np.nan, -1.0, -2.0, -3.0, -4.0, -4.1])
    box = np.array([np.nan, -0.9, -1.9, -2.9, -3.9, -4.1])
    mine = _doc("N30_S30", "base", "K", ring, box)
    mine["ring_strip_deg"], mine["box_strip_deg"] = ring.tolist(), box.tolist()
    t115 = {"ring_strip_deg": ring.tolist(), "box_strip_deg": box.tolist(), "ref_r": mine["ref_r"]}
    assert R.control_t115(mine, t115)["pass"]
    t115["box_strip_deg"][3] += 2e-9
    c = R.control_t115(mine, t115)
    assert not c["pass"] and c["max_abs_deg"] == pytest.approx(2e-9, rel=1e-3)
    t115["box_strip_deg"][3] = np.nan  # a different NaN pattern fails
    assert not R.control_t115(mine, t115)["pass"]


def test_floor_report_compares_rotations_and_the_inboard_twist_with_the_base():
    base_ring = np.array([-1, -2, -3, -4, -4.1, -4.2])
    base = _doc("N20_S20", "base", "K", base_ring, base_ring + 0.2, rot={"max_rot_rad": 2.5, "n_dofs_above": 100, "web_end": {"n_nodes": 8, "n_nodes_above": 4, "max_rot_rad": 2.5}})
    fl_ring = np.array([-1, -2, -3, -4, -4.1, -4.0])  # only the last strip (z = 117 m, above the web end) moves
    fl = _doc("N20_S20", "F5", "K", fl_ring, fl_ring + 0.2, rot={"max_rot_rad": 1.2, "n_dofs_above": 96, "web_end": {"n_nodes": 8, "n_nodes_above": 0, "max_rot_rad": 0.3}})
    rep = R.floor_report(base, fl)
    assert rep["neutral"]["ring"]["pass"] and rep["neutral"]["box"]["pass"]
    assert rep["rotations"]["web_end_removed"] is True and rep["rotations"]["n_dofs_above"] == {"base": 100, "floor": 96, "change": -4}
    assert rep["rotations"]["max_rot_rad"] == {"base": 2.5, "floor": 1.2}
    assert rep["delta_strip_deg"]["ring"][5] == pytest.approx(0.2) and rep["delta_strip_deg"]["ring"][4] == pytest.approx(0.0)
    fl["rotations"]["web_end"]["n_nodes_above"] = 2
    assert R.floor_report(base, fl)["rotations"]["web_end_removed"] is False
    moved = np.array([-1, -2.1, -3, -4, -4.1, -4.0])  # an inboard strip moves by 0.1 deg
    fl2 = _doc("N20_S20", "F5", "K", moved, moved + 0.2)
    assert not R.floor_report(base, fl2)["neutral"]["ring"]["pass"]


def test_a_family_is_withheld_when_a_member_has_no_run_or_fails_a_gate_on_its_path():
    fam = D.SPAN_FAMILIES[20]
    runs = _runs({m: np.zeros(NS) for m in fam})
    for d in runs.values():
        d["load"] = {"conserve": {"pass": True}}
    meshes = {m: {"build_ok": True, "quality_gate_final": {"passed": True}, "participant": {"subset": True}} for m in fam}
    assert R.family_gate(runs, meshes, fam, "K") == {"pass": True, "failed": {}}
    runs[("N20_S25", "base", "K")]["config"]["backward_error"]["eta"] = 2e-12
    runs[("N20_S30", "base", "K")]["load"]["conserve"]["pass"] = False
    meshes["N20_S15"]["participant"]["subset"] = False
    del runs[("N20_S20", "base", "K")]
    g = R.family_gate(runs, meshes, fam, "K")
    assert g["pass"] is False
    assert g["failed"] == {"N20_S15": ["G-mesh-build"], "N20_S20": ["no run"], "N20_S25": ["G-store-BE"], "N20_S30": ["G-conserve"]}
    # the other operator has no run at all: every member is named
    assert set(R.family_gate(runs, meshes, fam, "Keff")["failed"]) == set(fam)


def test_the_production_meshes_are_placed_against_the_finest_chordwise_level_with_the_span_and_chord_steps_of_n20():
    at = lambda v: np.array([0.0, 0.0, v, 2 * v, 3 * v, 0.0])  # noqa: E731  (strips 2, 3, 4 are 0.6 / 0.8 / 0.95 R in the synthetic doc)
    runs = _runs({"N20_S20": at(-1.00), "N20_S30": at(-1.04), "N30_S30": at(-1.09), "N40_S30": at(-1.10)})
    p = R.production_distance(runs, "K", "ring")
    assert p["finest"] == "N40_S30" and set(p["at"]) == {"0.6", "0.8", "0.95"}
    r = p["at"]["0.6"]
    assert r["finest_deg"] == pytest.approx(-1.10)
    assert r["N20_S20"]["value_deg"] == pytest.approx(-1.00) and r["N20_S20"]["minus_finest_deg"] == pytest.approx(0.10)
    assert r["N20_S20"]["span_step_deg"] == pytest.approx(-0.04) and r["N20_S20"]["chord_step_deg"] == pytest.approx(-0.06)  # S20 -> S30 at N20, then N20 -> N40 at S30: they add to finest - value
    assert r["N30_S30"]["minus_finest_deg"] == pytest.approx(0.01) and "span_step_deg" not in r["N30_S30"]
    assert p["at"]["0.95"]["N20_S20"]["minus_finest_deg"] == pytest.approx(0.30)
    del runs[("N40_S30", "base", "K")]
    assert np.isnan(R.production_distance(runs, "K", "ring")["at"]["0.6"]["N20_S20"]["minus_finest_deg"])


def test_the_global_gate_needs_both_operators_of_the_t115_control():
    ok = {"ctl_t115": {"K": {"pass": True}, "Keff": {"pass": True}}, "loads": {"N30_S30": {"load_ctl_pass": True}}}
    assert R.global_gates(ok) == {"pass": True, "failed": []}
    assert R.global_gates({**ok, "ctl_t115": {"K": {"pass": True}}})["failed"] == ["G-ctl-T115"]  # an operator without its control run
    assert R.global_gates({**ok, "ctl_t115": {"K": {"pass": True}, "Keff": {"pass": False}}})["failed"] == ["G-ctl-T115"]
    assert R.global_gates({**ok, "loads": {"N30_S30": {"load_ctl_pass": False}}})["pass"]  # addendum 2: the node-by-node comparison with T35's field is information
    assert R.global_gates({"ctl_t115": {}, "loads": {}})["failed"] == ["G-ctl-T115"]


def test_conserve_of_addendum_2_is_judged_against_this_units_own_n30_s30_field(tmp_path):
    X = np.array([[0.0, 0.0, 10.0], [1.0, 0.0, 60.0], [0.0, 1.0, 110.0]])
    F = np.array([[1.0, 50.0, 2.0], [3.0, 80.0, 1.0], [2.0, 90.0, 4.0]])
    assert R.conserve_vs_own_reference(tmp_path) == {}  # no reference field: nothing can pass
    np.savez(tmp_path / "load_N30_S30.npz", X=X, F=F)
    np.savez(tmp_path / "load_N20_S20.npz", X=X[::-1], F=F[::-1])  # the same load on other nodes' order
    np.savez(tmp_path / "load_N15_S30.npz", X=X, F=F * (1.0 + 1e-6))  # a force resultant 1e-6 off
    c = R.conserve_vs_own_reference(tmp_path)
    assert set(c) == {"N30_S30", "N20_S20", "N15_S30"}
    assert c["N30_S30"]["pass"] and c["N20_S20"]["pass"] and not c["N15_S30"]["pass"]
    assert c["N15_S30"]["force_rel"] == pytest.approx(1e-6, rel=1e-3)
