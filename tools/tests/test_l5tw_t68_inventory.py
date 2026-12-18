"""L5 T68 (odd/tasks/l5-two-way.md S5 S11): the inventory of the S5 rows on run 11790528 (step 1), assembled from the stored tables only.

Pure helpers of ``tools/l5tw_t68_inventory.py``: D1-D3 are taken in the NODAL definition (user decision L169 b) with CCBlade's integral kept as a diagnostic row, every other row from the
re-based table of the run, the verdict of each row recomputed with the S5 band of ``l5tw_t5_core`` and required to equal the stored one, the red rows listed per reference set."""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_inventory as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
REBASE = REPO / "logs/l5_twoway/t64/long/rebase/table.json"
NODAL = REPO / "logs/l5_twoway/t65/table.json"


def _row(rid, ours, stored, q0, loose=None, delta=False):
    loose = q0 if loose is None else loose
    d = {"id": rid, "name": rid, "unit": "u", "delta": delta, "ours": ours, "stored": stored, "q0": q0, "loose": loose}
    for k, ref in (("stored", stored), ("q0", q0), ("loose", loose)):
        rel = C5.pct(ours, ref)
        d[f"rel_{k}"], d[f"verdict_{k}"], d[f"gap_{k}"] = rel, C5.verdict(rel), ours - ref
    return d


def _nodal(ours, stored, q0, loose):
    r = _row("X", ours, stored, q0, loose)
    return {k: r[k] for k in ("ours", "stored", "q0", "loose", "rel_stored", "verdict_stored", "gap_stored", "rel_q0", "verdict_q0", "gap_q0", "rel_loose", "verdict_loose", "gap_loose")}


def test_nodal_d_rows_replace_the_ccblade_ones_and_ccblade_is_kept_as_a_diagnostic():
    rebase = [_row("P1", 100.0, 100.0, 100.0), _row("D1", -3.0, -2.0, -4.0, delta=True)]
    t65 = {"rows": {"nodal": {"D1": _nodal(-4.4, -2.0, -4.0, -4.0)}, "ccb": {"D1": _nodal(-3.0, -2.0, -4.0, -4.0)}}}
    rows = K.build(rebase, t65)
    ids = [(r["id"], r["definition"]) for r in rows]
    assert ids == [("P1", "T64 table definition"), ("D1", "nodal at X+U (reported)"), ("D1", "CCBlade integral (diagnostic)")]
    d = {r["definition"]: r for r in rows if r["id"] == "D1"}
    assert d["nodal at X+U (reported)"]["ours"] == -4.4 and d["CCBlade integral (diagnostic)"]["ours"] == -3.0


def test_verdict_is_recomputed_with_the_s5_band_and_must_equal_the_stored_one():
    good = _row("P1", 104.99, 100.0, 100.0)
    assert good["verdict_q0"] == "PASS"
    K.build([good], {"rows": {"nodal": {}, "ccb": {}}})
    bad = dict(good, verdict_q0="RED")
    with pytest.raises(ValueError, match="verdict"):
        K.build([bad], {"rows": {"nodal": {}, "ccb": {}}})


def test_band_edge_is_five_percent_and_red_rows_are_listed_per_set():
    rows = K.build([_row("P1", 105.01, 100.0, 100.0), _row("P2", 104.0, 100.0, 90.0)], {"rows": {"nodal": {}, "ccb": {}}})
    red = K.red_ids(rows)
    assert red["stored"] == ["P1"] and red["q0"] == ["P1", "P2"] and red["loose"] == ["P1", "P2"]


def test_the_stored_run_tables_reproduce_the_documented_red_rows():
    """T64 / T65 read (L175, L176): the nodal D1-D3 are RED in both sets; F1, E1, W1-W3 RED; P1-P3 and R1-R3 PASS; the CCBlade diagnostic D1 / D2 is PASS against q0 only."""
    rows = K.build(json.load(open(REBASE))["rows"], json.load(open(NODAL)))
    red = K.red_ids(rows)
    reported = [r for r in rows if r["definition"] != "CCBlade integral (diagnostic)"]
    red_rep = K.red_ids(reported)
    assert red_rep["q0"] == ["D1", "D2", "D3", "F1", "E1", "W1", "W2", "W3"]
    assert red_rep["stored"] == ["D1", "D2", "D3", "F1", "E1", "W1", "W2", "W3"]
    assert red_rep["loose"] == red_rep["q0"]
    diag = {r["id"]: r for r in rows if r["definition"] == "CCBlade integral (diagnostic)"}
    assert diag["D1"]["verdict_q0"] == "PASS" and diag["D1"]["verdict_stored"] == "RED"
    assert red["q0"] == red_rep["q0"]  # the diagnostic rows are PASS / RED as listed: D3 is RED in both definitions
