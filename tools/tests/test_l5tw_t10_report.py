"""L5 two-way T10: the tables of ``tools/l5tw_t10_report.py`` on a synthetic run document (closed forms)."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t10_report as R  # noqa: E402


def rd(flap, edge, tw):
    return {"tip_flap": flap, "tip_edge": edge, "twist": {"0.6": tw[0], "0.8": tw[1], "0.95": tw[2]}}


def doc():
    return {
        "N": 8, "mesh": "m", "ccx_bin": "ccx", "jobid": "1", "lams": [1.0],
        "cases": {
            "s8r_ps_parked_lin_a": {"variant": "s8r_ps", "state": "parked", "kind": "lin", "channel": "a", "labels": [1.0]},
            "s8r_ps_rot_lin_a": {"variant": "s8r_ps", "state": "rot", "kind": "lin", "channel": "a", "labels": [0.0, 1.0]},
            "s8r_ps_parked_nl_a": {"variant": "s8r_ps", "state": "parked", "kind": "nl", "channel": "a", "labels": [0.01, 1.0], "rc": -9, "wall_s": 600.0,
                                   "sta": {"last": [1, 7, 1, 3], "total_iterations": 30},
                                   "newton": [{"max_correction": 11.6, "node": 59928, "dof": 2, "verdict": "no convergence"},
                                              {"max_correction": 148.0, "node": 59928, "dof": 2, "verdict": "divergence"}]},
            "uni_parked_lin_a": {"variant": "uni", "state": "parked", "kind": "lin", "channel": "a", "labels": [1.0]},
            "uni_parked_nl_a": {"variant": "uni", "state": "parked", "kind": "nl", "channel": "a", "labels": [1.0]},
        },
        "shell_lin": {"parked": {"a": rd(10.0, 1.0, (0.1, -0.5, -2.0))}, "rot": {"a": rd(9.0, 0.9, (0.3, -0.1, -1.0))}, "rot_noksp": {"a": rd(9.0, 0.95, (0.3, -0.1, -1.0))}},
        "bd": {"parked": {"a": {"0.01": rd(11.0, 1.1, (0.0, -1.0, -2.0)), "1": rd(10.0, 1.1, (-0.4, -1.7, -3.0))}}},
        "ccx": {"s8r_ps_parked_lin_a": {"1": rd(10.1, 1.01, (0.1, -0.4, -2.3))}, "s8r_ps_rot_lin_a": {"1": rd(9.09, 0.855, (0.3, -0.2, -1.5))},
                "uni_parked_lin_a": {"1": rd(10.0, 1.0, (0.0, -1.0, -2.0))}, "uni_parked_nl_a": {"1": rd(9.5, 1.0, (-0.2, -1.4, -2.8))}},
        "proxy": {"thickness_m": 0.05, "E_Pa": 6e10, "E0_Pa": 3e10, "tip_flap_E0": 37.5, "tip_flap_target": 18.7},
    }


def test_linear_gaps_use_both_rotating_references():
    g = R.linear_gaps(doc())
    assert list(g) == ["s8r_ps_parked_lin_a", "s8r_ps_rot_lin_a"]
    assert g["s8r_ps_parked_lin_a"]["parked"]["tip_flap_rel"] == pytest.approx(0.01)
    assert g["s8r_ps_parked_lin_a"]["parked"]["twist"][0.95] == pytest.approx(-0.3)
    rot = g["s8r_ps_rot_lin_a"]
    assert set(rot) == {"rot", "rot_noksp"}
    assert rot["rot"]["tip_edge_rel"] == pytest.approx(-0.05) and rot["rot_noksp"]["tip_edge_rel"] == pytest.approx(-0.1)


def test_nl_attempt_status_flags_non_convergence_and_divergence():
    a = R.nl_attempts(doc())
    assert list(a) == ["s8r_ps_parked_nl_a"]
    s = a["s8r_ps_parked_nl_a"]
    assert s["converged"] is False and s["first_correction_m"] == 11.6 and s["first_node"] == 59928 and s["diverged_events"] == 1


def test_bd_effect_and_proxy_ratio():
    d = doc()
    e = R.bd_effect(d, "parked", "a")
    assert e["tip_flap"] == pytest.approx(-1.0) and e["twist"][0.95] == pytest.approx(-1.0)
    assert R.bd_effect(d, "rot", "a") is None
    p = R.proxy_effect(d, "a", 1.0)
    assert p["ccx_nl_minus_lin"]["tip_flap"] == pytest.approx(-0.5)
    assert p["ratio_ccx_over_bd"]["tip_flap"] == pytest.approx(0.5)
    assert p["ratio_ccx_over_bd"]["twist"][0.95] == pytest.approx(-0.8 / -1.0)
    assert R.proxy_effect(d, "full", 1.0) is None


def test_tables_render_every_section():
    txt = R.tables(doc(), {"base": {"rc": -9, "binary": "/x/ccx_i8", "history": [{"max_correction": 11.6, "node": 59928, "dof": 2, "verdict": "divergence"}]}})
    for head in ("## 1.", "## 2.", "## 3.", "## 4.", "## 5.", "## 6.", "### probes"):
        assert head in txt
    assert "| ccx - shell[rot_noksp] |" in txt and "base | ccx_i8 | 1.160e+01 | 59928" in txt
