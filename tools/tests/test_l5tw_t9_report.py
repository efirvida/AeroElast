"""L5 two-way T9: the table builder of ``tools/l5tw_t9_report.py`` on a synthetic run document (no ``aeroelast`` import).

The reference row has zero differences, a second row shows the hand-computed flap ratio and twist offset, item 3 lists a non-converged load as
such, and the item 4 table prints the free-DOF peak columns."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t9_report as R  # noqa: E402


def resp(flap, tw):
    return {"tip_flap_y_m": flap, "tip_edge_x_m": 1.0, "twist_deg": {"0.6": tw, "0.8": tw, "0.95": tw}}


def test_resp_table_reference_row_is_zero_and_other_row_is_the_difference():
    lines = R.resp_table({"ref": resp(10.0, -2.0), "other": resp(10.1, -1.5)}, "ref")
    ref_cells = lines[2].split("|")
    other_cells = lines[3].split("|")
    assert float(ref_cells[7]) == 0.0 and float(ref_cells[8]) == 0.0
    assert float(other_cells[7]) == pytest.approx(0.01, abs=1e-12)
    assert float(other_cells[8]) == pytest.approx(0.5, abs=1e-12)


def test_build_prints_items_and_flags_non_converged_loads():
    d = {"frob": 1e-2, "inf": 2e-2, "max_entry": 3e-2, "nnz_diff": 7}
    doc = {"mesh": "N8", "item1": {"diff_free": d, "elements": {"n_nodes_per_element": {"4": 5}}, "diff_energy_share": {"trans_trans": 1.0},
                                   "response_K": resp(10.0, -2.0), "response_KT0": resp(10.0, -2.0)},
           "item3": {"parked": {"lin_prod": resp(10.0, -2.0), "lin_tangent_at_ref_state": resp(10.0, -2.0),
                                "nl": [{"lam": 0.01, "tol": "tight", "converged": True, "iterations": 3, "rel_residual": 1e-11, "per_unit": resp(10.0, -2.1)},
                                       {"lam": 0.02, "tol": "tight", "converged": False, "iterations": 25}]}},
           "item4": {"placement": {"n_root_nodes": 27}, "plain_0.05": {"peaks": [{"it": 0, "rel": 0.2, "node": 5, "node_z": 1.5, "node_in_root": False, "node_is_loaded": True,
                                                                                    "dof_in_node": 2, "max_rot_rad": 0.01, "all_dofs_node_in_root": True}]}}}
    doc["item3"]["parked"]["nl"].insert(0, {"lam": 0.005, "tol": "tight", "converged": True, "iterations": 3, "rel_residual": 1e-11, "per_unit": resp(10.0, -2.05)})
    text = R.build([doc])
    assert "tw 0.95: y0 -2.0000 (" in text and "), s -10.00" in text  # y = -2 - 10 lam through (0.005, -2.05) and (0.01, -2.1)
    assert "K_T(0) - K, free DOFs" in text and "1.000e-02" in text
    assert "lam 0.02 tight | 25 | NOT CONVERGED" in text
    assert "| 0 | 2.00e-01 | 5 | 1.50 | False | True | 2 | 1.000e-02 | True |" in text
