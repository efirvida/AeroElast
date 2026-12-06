"""Pure builders of tools/l5tw_t12_report.py on synthetic documents."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t12_report as R  # noqa: E402


def doc(flap, w2=None, last=None, fail=None):
    d = {"lin": {"summ": {"tip_flap_y_m": flap, "tip_edge_x_m": 1.0, "twist_deg": {"0.6": 0.1, "0.8": -0.2, "0.95": -2.0}}, "W_half_fu_J": 3.0,
                 "rotation": {"max_rot": 1.8, "z_at_max": 100.0, "core_n": 150, "core_z_min": 96.0, "core_z_max": 117.0}, "analysis": {"core_bending_share_of_theta2": 0.97}}}
    if w2:
        d["eig"] = {"lam0": {"generalized_w2": {"eigenvalues": w2}, "scaled": {"eigenvalues": [5e-8]},
                             "modes_5_8": {"G_phi": [{"z_min": 90.0, "z_max": 117.0, "n_support_nodes": 500, "bending_share": 0.8}] * 4}}}
    if last:
        d["march"] = {"attempts": [{"lam": last, "converged": True}] + ([{"lam": fail, "converged": False}, {"lam": last + 1e-5, "converged": False, "budget_exhausted": True}] if fail else []),
                      "reached_all_targets": fail is None}
    return d


def test_row_change_and_missing_values():
    assert R.row("x", 1.0, 2.0, 2.2) == ["x", "1", "2", "2.2", "+10.000 %"]
    assert R.row("x", None, 2.0, None)[4] == "-" and R.row("x", None, 2.0, None)[3] == "-"
    assert R.row("z", 1.0, 100.0, 200.0, change=False)[4] == "-"


def test_dig_walks_dicts_and_lists_and_defaults():
    d = {"a": {"b": [10, 20]}}
    assert R.dig(d, "a", "b", 1) == 20 and R.dig(d, "a", "c") is None and R.dig(d, "a", "b", 5, default=7) == 7


def test_linear_rows_reads_both_variants_and_reference():
    ref = {"item1": {"response_K": {"tip_flap_y_m": 18.66, "tip_edge_x_m": 1.72, "twist_deg": {"0.6": 0.4, "0.8": -0.6, "0.95": -2.9}}, "W_half_fu_J": {"K": 3.1}}}
    rows = R.linear_rows(doc(18.0), doc(18.9), ref, {"fields": {"lin_per_unit": {"max_rot_rad": 1.84, "max_rot_node_xyz": [0, 0, 114.8], "core": {"n_nodes": 155}}}})
    flap = rows[0]
    assert flap[:4] == ["tip flap [m]", "18.66", "18", "18.9"] and flap[4] == "+5.000 %"
    assert next(r for r in rows if r[0].startswith("z at theta_max"))[1] == "114.8"


def test_eig_and_march_rows_and_full_build():
    w2 = [10.5, 18.5, 86.0, 170.0, 321.0, 596.0, 676.0, 801.0]
    f0, f1 = doc(18.0, w2, 0.04875, 0.05), doc(18.0, [w * 1.001 for w in w2], 0.0525, 0.055)
    ref_eig = {"eig": {"lam0": {"generalized_w2": {"eigenvalues": w2}, "scaled": {"eigenvalues": [5.3e-8]}}}}
    rows = R.eig_rows(f0, f1, ref_eig, "lam0")
    assert len(rows) == 9 and rows[7][4] == "+0.100 %"
    ref4 = {"item4": {"attempts": [{"tag": "small_step", "lam": 0.04875, "converged": True}, {"tag": "small_step", "lam": 0.05, "converged": False}]}}
    mr = R.march_rows(f0, f1, ref4)
    assert mr[0][1] == "0.04875" and mr[0][3] == "0.0525" and mr[1][1] == "0.05" and mr[1][3] == "0.055"
    text = R.build(f0, f1, {}, {}, ref_eig, ref4)
    assert text.count("## ") == 4 and "mode 8 support (lam0)" in text
