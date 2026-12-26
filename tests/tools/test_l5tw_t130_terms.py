"""L5 T130: the logic of ``tools/l5tw_t130_terms.py`` that is not a call into an existing tool (the sibling l5tw tool tests live in ``tools/tests/``; this file sits on T130's allowed surface).

What is proved here: the rule file is the hashed pre-set; the ``classify`` T130 imports returns, for every row T93 stored, the class T93 stored; the decompositions sum to the gap exactly; the resolution formula
reproduces T93's stored values; the T128 row selector takes the nodal row and never the CCBlade diagnostic.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))

import l5tw_t130_terms as T  # noqa: E402

SW = pytest.importorskip("l5tw_t93_swap")
NUMBERS = json.loads((REPO / "logs/l5_twoway/t93/terms_numbers.json").read_text())


def _terms(rows):
    return [SW.Term(t["name"], t["kind"], t["tier"], t["value"]) for t in rows]


def test_rule_is_the_hashed_preset(tmp_path):
    assert T.require_rule() == (REPO / "logs/l5_twoway/t93/rule.sha256").read_text().split()[0]
    changed = tmp_path / "RULE.md"
    changed.write_bytes(T.RULE.read_bytes() + b" ")
    with pytest.raises(SystemExit):
        T.require_rule(changed)


@pytest.mark.parametrize("w", ["W1", "W2", "W3"])
@pytest.mark.parametrize("key", ["A-box", "A-slab", "B-box", "B-slab"])
def test_imported_classify_reproduces_every_stored_w_class_of_t93(w, key):
    rec = NUMBERS["W"][w][key]
    cls, det = SW.classify(rec["g"], rec["eps"], _terms(rec["terms"]), all_pieces_M_split=True, f_candidates=[])
    assert cls == rec["cls"]
    assert det.get("c_same", 0.0) == pytest.approx(rec["det"].get("c_same", 0.0), abs=1e-12)


@pytest.mark.parametrize("key", sorted(NUMBERS["D"]))
def test_imported_classify_reproduces_every_stored_d_class_of_t93(key):
    rec = NUMBERS["D"][key]
    cls, _ = SW.classify(rec["g"], NUMBERS["eps_D"], _terms(rec["terms"]), all_pieces_M_split=False, f_candidates=["x"])
    assert cls == rec["cls"]


@pytest.mark.parametrize("w", ["W1", "W2", "W3"])
def test_eps_formula_reproduces_t93(w):
    e = NUMBERS["eps"][w]
    assert T.eps_w(e["f"], e["s"], e["u"]) == pytest.approx(e["eps"], rel=1e-14)


def test_w_values_reproduce_t93_terms_and_sum_to_the_gap():
    rec = NUMBERS["W"]["W1"]["A-box"]
    v = {t["name"].split(":")[0]: t["value"] for t in rec["terms"]}
    # rebuild the four inputs from T93's stored terms with an arbitrary q0, then decompose again
    q0 = -0.971
    bdnl = q0 + v["U-clo"]
    bdlin = bdnl + v["F-nl"]
    box = bdlin + v["U-lin"]
    prod = box + v["I-read"]
    out = T.w_values(prod, box, bdlin, bdnl, q0)
    assert [k for _, k, _ in out] == ["I", "U", "F", "U"]
    assert [x for _, _, x in out] == pytest.approx([v["I-read"], v["U-lin"], v["F-nl"], v["U-clo"]], abs=1e-12)
    assert sum(x for _, _, x in out) == pytest.approx(prod - q0, abs=1e-12)


@pytest.mark.parametrize("rid,lever,kinds", [("D1", 0.4, ["I", "I", "F", "U", "U"]), ("D2", None, ["I", "I", "U", "U"]), ("D3", None, ["I", "I", "F", "U"])])
def test_d_values_sum_to_the_gap(rid, lever, kinds):
    g, dead, follow, ad, q0 = -0.3, -4.2, -2.4, -3.5, -3.84
    out = T.d_values(rid, g, dead, follow, ad, q0, lever)
    assert [k for _, k, _ in out] == kinds
    assert sum(x for _, _, x in out) == pytest.approx(g, abs=1e-12)
    by = {n.split(":")[0]: x for n, _, x in out}
    assert by["I-dir"] == pytest.approx(dead - follow)
    assert by["U-def"] == pytest.approx(ad - q0)
    assert by["I-hand"] == pytest.approx(g - (dead - q0))


def test_d_values_reproduce_t93_d1():
    rec = NUMBERS["D"]["D1-A"]
    v = {t["name"].split(":")[0]: t["value"] for t in rec["terms"]}
    q0 = -3.84206
    ad = q0 + v["U-def"]
    follow = ad + v["F-ax"] + v["U"]
    dead = follow + v["I-dir"]
    out = {n.split(":")[0]: x for n, _, x in T.d_values("D1", rec["g"], dead, follow, ad, q0, v["F-ax"])}
    assert out == pytest.approx(v, abs=1e-12)


def test_classify_both_readings_and_pairs():
    terms = T.as_terms(SW, [("I-read: a", "I", -1.9), ("F-nl: b", "F", 1.85), ("U-rest: c", "U", 2.0), ("F-aero: d", "F", -0.06)])
    out = T.classify_both(SW, 1.6, 0.2, terms, split=False, f_candidates=())
    assert out["D"]["class"] == "PARTLY"  # the F share is counted by the driver as written
    assert out["S"]["class"] == "NOT DECIDABLE FROM STORED DATA"  # every term above eps is a member of a cancelling pair
    assert ["I-read", "F-nl"] in out["cancelling_pairs"] and ["I-read", "U-rest"] in out["cancelling_pairs"]


def test_station_read():
    assert T.station_read([10.0, 20.0, 30.0], [1.0, 2.0, 4.0], 0.25, R=100.0) == pytest.approx(3.0)
    with pytest.raises(ValueError):
        T.station_read([10.0, 20.0], [1.0, 2.0], 0.5, R=100.0)
    with pytest.raises(ValueError):
        T.station_read([20.0, 10.0], [1.0, 2.0], 0.15, R=100.0)


def test_t128_row_takes_the_nodal_row_never_the_diagnostic():
    rows = [{"id": "D1", "diagnostic": True, "definition": "CCBlade integral", "values": {"cut_n20": 9.0, "cut_n30": 9.0}, "q0_0R": 1.0, "q0_uncertainty": 0.0, "class": {"cut_n20": "x", "cut_n30": "x"}},
            {"id": "D1", "diagnostic": False, "definition": "nodal at X+U", "values": {"cut_n20": -4.0, "cut_n30": -4.1}, "q0_0R": -3.8, "q0_uncertainty": 0.001, "class": {"cut_n20": "resolved-", "cut_n30": "resolved-"}}]
    r = T.t128_row(rows, "D1", "n30")
    assert r["ours"] == -4.1 and r["other_mesh"] == -4.0 and r["g"] == pytest.approx(-0.3)
    with pytest.raises(KeyError):
        T.t128_row(rows[:1], "D1", "n20")


def test_t128_result_on_disk_has_the_rows_t130_reads():
    rows = json.loads(T.T128_RESULT.read_text())["rows"]
    for rid in ("D1", "D2", "D3", "W1", "W2", "W3"):
        for tag in T.TAGS:
            r = T.t128_row(rows, rid, tag)
            assert r["g"] == pytest.approx(r["ours"] - r["q0"])
