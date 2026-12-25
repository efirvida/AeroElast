"""Tests of tools/l5tw_t126_read.py on synthetic gate / post files (no coupled run of T126 exists): scripts/aeroenv.sh python -m pytest logs/l5_twoway/t126/test_read_tool.py -q -p no:cacheprovider"""
import copy
import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
import l5tw_t126_read as R

CLOSING = json.loads(R.CLOSING.read_text())
RADII = json.loads(R.RIGID[20].read_text())["r_m"]


def gates(case, w1, w2, w3=-4.0, failed=(), blocked=()):
    return {"case": case, "run": f"/x/{case}-1", "failed": list(failed), "blocked_rows": list(blocked), "fallback_strips": [0] if case.startswith("cut") else [], "twist": {"W1": w1, "W2": w2, "W3": w3}}


def four():
    return {"ring_n20": gates("ring_n20", -0.395, -2.18), "ring_n30": gates("ring_n30", -0.396, -2.06), "cut_n20": gates("cut_n20", -0.394, -2.12), "cut_n30": gates("cut_n30", -0.395, -2.10)}


def posts():
    p = {"pass": True, "gates": {}, "ring": {"W1": -0.395, "W2": -2.181, "W3": -4.0}, "flat_cut": {"W1": -0.394, "W2": -2.13, "W3": -4.1}}
    return {"ring_n20": p | {"run": "/x/ring_n20-1"}, "ring_n30": copy.deepcopy(p) | {"run": "/x/ring_n30-1"}}


def test_mesh_rule_labels_and_statements():
    d = R.judge(four(), posts(), CLOSING)["rows"]
    assert d["ring/W2"]["label"] == R.NOT_SUPPORTED and "statements" not in d["ring/W2"]
    assert d["flat_cut/W2"]["label"] == R.SUPPORTED and d["flat_cut/W2"]["d_mesh_deg"] == pytest.approx(0.02)
    s = d["flat_cut/W2"]["statements"]
    assert len(s) == 4 and not any(x["baseline_mesh_supported"] for x in s)  # neither the closing-table W2 nor the ring W2 is mesh-supported
    assert {x["mesh"]: x["word"] for x in s if x["baseline"].startswith("ring")} == {"N20": "farther", "N30": "nearer"}


def test_band_is_inclusive_and_finding_is_strict_and_independent():
    r = R.mesh_rule("flat_cut", "W1", 0.0, 0.05)
    assert r["supported"] and r["finding"]  # 0.05 > 2 x 0.02
    assert not R.mesh_rule("flat_cut", "W1", 0.0, 0.0500001)["supported"]
    assert not R.mesh_rule("ring", "W2", 0.0, 0.26)["finding"] and R.mesh_rule("ring", "W2", 0.0, 0.2601)["finding"]


@pytest.mark.parametrize("case", list(R.CASES.CASES))
def test_a_run_with_a_failed_gate_is_never_judged(case):
    g = four()
    g[case]["failed"] = ["health"]
    d = R.judge(g, posts(), CLOSING)
    est = R.CASES.CASES[case][1]
    for w in R.JUDGED:
        e = d["rows"][f"{est}/{w}"]
        assert e["label"] == "NOT READ" and e["values_deg"][case] is None and "d_mesh_deg" not in e and "statements" not in e
    if est == "ring":
        assert not d["separation"][f"N{case[-2:]}"]["read"]
        assert not any(s["baseline"].startswith("ring") for s in d["rows"]["flat_cut/W2"]["statements"])
    else:
        assert d["separation"][f"N{case[-2:]}"]["rows"]["W2"]["change_of_load"] is None
    R.render(d, "t")


def test_missing_run_and_w3():
    g = four()
    g["cut_n30"] = None
    d = R.judge(g, {}, CLOSING)
    assert d["rows"]["flat_cut/W1"]["label"] == "NOT READ"
    assert all(d["rows"][f"{e}/W3"]["label"].startswith("NOT REPORTABLE") and "d_mesh_deg" not in d["rows"][f"{e}/W3"] for e in R.RUNS)


def test_separation_adds_up():
    s = R.judge(four(), posts(), CLOSING)["separation"]["N20"]["rows"]["W2"]
    assert s["change_of_read"] == pytest.approx(-2.13 + 2.181) and s["change_of_load"] == pytest.approx(-2.12 + 2.13)
    assert s["change_of_read"] + s["change_of_load"] == pytest.approx(-2.12 + 2.18 + s["sampling_offset"])


def test_post_with_failed_gate_or_of_another_run():
    p = posts()
    p["ring_n20"] |= {"pass": False, "gates": {"G-B0a": {"pass": False}}}
    d = R.judge(four(), p, CLOSING)
    assert not d["separation"]["N20"]["read"] and d["rows"]["ring/W1"]["label"] == R.SUPPORTED
    p["ring_n30"]["run"] = "/x/other"
    with pytest.raises(ValueError):
        R.judge(four(), p, CLOSING)


def test_same_run_twice_is_refused():
    g = four()
    g["cut_n20"]["run"] = g["ring_n20"]["run"]
    with pytest.raises(ValueError):
        R.judge(g, {}, CLOSING)


LINE = "INFO BEM twist estimator flat_cut: {} of 53 strips read the flat cut at their centre\n"
WARN = "WARNING BEM twist estimator flat_cut: no skin element is cut at the centre of strips {}; they read the ring (production) estimator\n"


def test_estimator_gate():
    ok = R.estimator_gate(LINE.format(52) + WARN.format([0]), "flat_cut", RADII)
    assert ok["pass"] and ok["fallback_strips"] == [0] and not ok["blocked_rows"]
    k = R.bracket(RADII, 0.8)[1]
    assert R.estimator_gate(LINE.format(52) + WARN.format([k]), "flat_cut", RADII)["blocked_rows"] == ["W2"]
    assert not R.estimator_gate(LINE.format(52), "flat_cut", RADII)["pass"]  # a strip missing from the warning
    assert not R.estimator_gate("", "flat_cut", RADII)["pass"]
    assert R.estimator_gate("", "ring", RADII)["pass"] and not R.estimator_gate(LINE.format(53), "ring", RADII)["pass"]


def test_blocked_row_is_not_read():
    g = four()
    g["cut_n20"]["blocked_rows"] = ["W2"]
    d = R.judge(g, posts(), CLOSING)["rows"]
    assert d["flat_cut/W2"]["label"] == "NOT READ" and d["flat_cut/W1"]["label"] == R.SUPPORTED


def test_preset_hash_uses_the_rev1_line(tmp_path):
    (tmp_path / "README.md").write_text("b")
    h = {k: hashlib.sha256(k.encode()).hexdigest() for k in "ab"}
    (tmp_path / "preset_sha256.txt").write_text(f"{h['a']}  README.md  rev0\n{h['b']}  README.md  rev1\n")
    assert R.preset_ok(tmp_path)
    (tmp_path / "README.md").write_text("a")
    assert not R.preset_ok(tmp_path)
