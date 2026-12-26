"""L5 T129 reading tool (pre-set logs/l5_twoway/t129/README.md): the logic ``tools/l5tw_t129_read.py`` adds on top of T128's.

Pinned on synthetic inputs, none of them a run of the task: follower minus dead, the class-change flag (W3 keeps T128's "not classed" wording), HIT / MISS of the pre-set's
predicted shift at the 0.2 pp resolution (edge included, nodal D rows only), the gates read from the job's log, the fallback-strip gate against the partner run, and the three
refusals (a pre-set whose hash moved, a failed health gate, a failed nodal gate), each of which must leave no table behind.  The row definitions, bands and classes are T128's
and are imported, not restated: the classes below come from ``l5tw_t92_pred.row_class`` through ``l5tw_t107_read.reread``.
"""

import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t92_pred as P92  # noqa: E402
import l5tw_t107_read as T107  # noqa: E402
import l5tw_t129_read as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CLOSING = json.loads((REPO / "logs/l5_twoway/t92/closing_table.json").read_text())
LIMIT = P92.D_RESOLUTION_PP


def dead_row(rid, v20, v30, q0, cls=None, diagnostic=False, definition="x"):
    """A row shaped as T128's result.json, classed by the imported rule."""
    vals = {"cut_n20": v20, "cut_n30": v30}
    c = cls or {
        k: P92.row_class(rid, diagnostic, 100 * (v / q0 - 1), v - q0) for k, v in vals.items()
    }
    return {
        "id": rid,
        "definition": definition,
        "diagnostic": diagnostic,
        "unit": "pp" if rid.startswith("D") else "u",
        "q0_0R": q0,
        "values": vals,
        "rel_pct": {k: 100 * (v / q0 - 1) for k, v in vals.items()},
        "gap": {k: v - q0 for k, v in vals.items()},
        "class": c,
        "mesh": {"cut": K.mesh_statement(rid, v20, v30, q0)},
    }


def fol_cell(rid, v, q0, diagnostic=False):
    """A row shaped as ``l5tw_t107_read.reread`` gives it."""
    rel, gap = 100 * (v / q0 - 1), v - q0
    return {
        "ours": v,
        "reads": {
            "style0R": {"rel": rel, "gap": gap, "class": P92.row_class(rid, diagnostic, rel, gap)}
        },
    }


def table(spec):
    """``spec``: ``[(id, q0, dead20, dead30, fol20, fol30, dead class or None)]``."""
    dead = [dead_row(i, d20, d30, q0, c) for i, q0, d20, d30, _f20, _f30, c in spec]
    fol = {
        "fol_n20": {(i, False): fol_cell(i, f20, q0) for i, q0, _a, _b, f20, _f30, _c in spec},
        "fol_n30": {(i, False): fol_cell(i, f30, q0) for i, q0, _a, _b, _f20, f30, _c in spec},
    }
    return K.build_table(fol, dead, LIMIT)


# ------------------------------------------------------------------------------- arithmetic
def test_follower_minus_dead_and_partner_pairing():
    (r,) = table([("P1", 15.0, 15.2, 15.3, 15.25, 15.31, None)])
    assert (
        r["N20"]["dead"]["value"] == 15.2 and r["N30"]["dead"]["value"] == 15.3
    )  # fol_n20 <-> cut_n20, fol_n30 <-> cut_n30
    assert r["N20"]["follower_minus_dead"] == pytest.approx(0.05, abs=1e-12)
    assert r["N30"]["follower_minus_dead"] == pytest.approx(0.01, abs=1e-12)
    assert r["N20"]["follower"]["gap"] == pytest.approx(0.25) and r["N20"]["prediction"] is None
    assert not r["N20"]["class_changed"] and not r["N30"]["class_changed"]


def test_identical_follower_gives_zero_and_no_change():
    spec = [
        ("D1", -3.84, -4.14, -4.12, -4.14, -4.12, None),
        ("F1", 13.6, 14.2, 14.19, 14.2, 14.19, None),
    ]
    rows = table(spec)
    assert all(
        r[n]["follower_minus_dead"] == 0.0 and not r[n]["class_changed"]
        for r in rows
        for n in ("N20", "N30")
    )
    assert all(r["mesh"]["follower"] == r["mesh"]["dead"] for r in rows)
    assert K.summary(rows)["class_changes"] == []


def test_class_change_flag_d_row_sign_flip_and_band_row():
    rows = table(
        [("D1", -3.84, -4.14, -4.12, -2.51, -4.12, None), ("P3", 2.0, 2.05, 2.05, 2.2, 2.05, None)]
    )
    d1, p3 = rows
    assert (d1["N20"]["dead"]["class"], d1["N20"]["follower"]["class"]) == (
        "resolved-",
        "resolved+",
    )
    assert d1["N20"]["class_changed"] and not d1["N30"]["class_changed"]
    assert (p3["N20"]["dead"]["class"], p3["N20"]["follower"]["class"]) == ("PASS", "RED+") and p3[
        "N20"
    ]["class_changed"]
    s = K.summary(rows)
    assert s["class_changes"] == ["D1 N20: resolved- -> resolved+", "P3 N20: PASS -> RED+"]
    assert s["class_changes_outside_D_rows"] == ["P3 N20: PASS -> RED+"]


def test_w3_keeps_the_not_classed_wording_of_t128():
    nc = {"cut_n20": "NOT CLASSED (L274)", "cut_n30": "NOT CLASSED (L274)"}
    (r,) = table(
        [("W3", -3.85, -4.2, -4.2, -9.0, -4.2, nc)]
    )  # far outside 5 %: still not classed, so no change
    assert r["N20"]["follower"]["class"] == "NOT CLASSED (L274)" and not r["N20"]["class_changed"]


# ------------------------------------------------------------------------------- HIT / MISS
@pytest.mark.parametrize(
    ("rid", "shift", "verdict"),
    [("D1", 1.63, "HIT"), ("D1", 1.82, "HIT"), ("D1", 1.44, "HIT"), ("D1", 1.84, "MISS"), ("D1", 1.42, "MISS"), ("D1", -1.63, "MISS"),
     ("D2", 1.6295, "HIT"), ("D3", 0.886, "HIT"), ("D3", 1.10, "MISS"), ("D3", 0.0, "MISS")],
)  # fmt: skip
def test_hit_within_the_resolution(rid, shift, verdict):
    p = K.hit(rid, False, shift, LIMIT)
    assert p["verdict"] == verdict and p["limit_pp"] == 0.2
    assert p["measured_minus_predicted_pp"] == pytest.approx(shift - K.PREDICTED_SHIFT_PP[rid])


def test_hit_edge_and_only_nodal_d_rows_are_predicted():
    """``abs(measured - predicted) <= 0.2`` on the unrounded numbers; nothing is added to the limit."""
    assert K.hit("D3", False, 0.89 + 0.1999, 0.2)["verdict"] == "HIT"
    assert K.hit("D3", False, 0.89 + 0.2001, 0.2)["verdict"] == "MISS"
    assert K.hit("D3", False, 0.89 - 0.1999, 0.2)["verdict"] == "HIT"
    assert K.hit("D3", False, 0.89 - 0.2001, 0.2)["verdict"] == "MISS"
    assert K.hit("D1", True, 1.63, 0.2) is None  # CCBlade diagnostic: no prediction
    assert all(K.hit(i, False, 0.0, 0.2) is None for i in ("P1", "R2", "F1", "E1", "W1", "W3"))
    assert K.PREDICTED_SHIFT_PP == {"D1": 1.63, "D2": 1.63, "D3": 0.89}  # README section 4


def test_summary_lists_every_predicted_cell():
    rows = table(
        [
            ("D1", -3.84, -4.14, -4.12, -4.14 + 1.63, -4.12 + 1.0, None),
            ("D3", -12.4, -10.8, -10.75, -10.8 + 0.89, -10.75 + 0.9, None),
        ]
    )
    s = K.summary(rows)
    assert {k: v["verdict"] for k, v in s["prediction"].items()} == {
        "D1 nodal N20": "HIT",
        "D1 nodal N30": "MISS",
        "D3 nodal N20": "HIT",
        "D3 nodal N30": "HIT",
    }
    assert not s["all_hit"]


def test_classes_are_the_imported_rule_on_the_stored_closing_table():
    """``column`` on a ``reread`` of the stored table's own N20 values returns the stored classes (no class is defined in the tool)."""
    stored = [
        {"id": r["id"], "definition": r["definition"], "ours": r["ours_n20"]}
        for r in CLOSING["rows"]
    ]
    for got, ref in zip(T107.reread(stored, CLOSING), CLOSING["rows"], strict=True):
        assert K.column(got, "x")["class"] == ref["reads"]["style0R"]["n20"]["class"]


# ------------------------------------------------------------------------------- stand-in identity
def test_stand_in_identity_catches_a_shifted_cell_and_a_changed_twin():
    twin = {
        "difference": {
            "r_m_max_abs": 0.0,
            "twist_ref_deg_max_abs": 0.0,
            "ccblade_rel": {"a": 0.0},
            "nodal_rel": {"a": 1e-16},
        },
        "bem_cfg_keys_that_differ": {},
    }
    same = table([("D1", -3.84, -4.14, -4.12, -4.14, -4.12, None)])
    assert K.stand_in_identity(same, {"N20": twin}, 1e-9)["broken"] == []
    moved = table([("D1", -3.84, -4.14, -4.12, -4.14 + 1e-6, -4.12, None)])
    assert K.stand_in_identity(moved, {"N20": twin}, 1e-9)["broken"]
    keyed = twin | {"bem_cfg_keys_that_differ": {"deformed_load_direction": [True, None]}}
    assert K.stand_in_identity(same, {"N20": keyed}, 1e-9)["broken"] == [
        "twin N20: differs from T128's"
    ]


# ------------------------------------------------------------------------------- gates
GOOD_LOG = "case differs from the production case by exactly the lines of expected_case_diff_fol_n20.txt: True\nfluid exit 0, solid exit 0, end 2026\nT129 fol_n20 COMPLETE\n"


def passes(slurm=GOOD_LOG, proof="x\nT129 PROOF OK\n", same=True, name="fol_n20", task="T129"):
    return [g["pass"] for g in K.log_gates(slurm, proof, same, name, task)]


def test_log_gates():
    assert passes() == [True, True, True]
    assert passes(slurm=GOOD_LOG.replace("fluid exit 0", "fluid exit 1")) == [False, True, True]
    assert passes(slurm=GOOD_LOG.replace("T129 fol_n20 COMPLETE", "")) == [False, True, True]
    assert passes(name="fol_n30") == [False, True, True]  # the other case's log
    assert passes(task="T126") == [False, False, True]  # another task's names
    assert passes(proof="T129 PROOF FAILED []") == [True, False, True]
    assert passes(slurm=GOOD_LOG.replace(": True", ": False")) == [True, True, False]
    assert passes(same=False) == [True, True, False]  # the job's line alone is not enough
    assert passes(slurm="") == [False, True, False]  # a run in flight has no such log


def test_fallback_gate_needs_the_partner_list():
    g = {"pass": True, "fallback_strips": [0], "blocked_rows": [], "line": "x"}
    assert K.fallback_gate(g, {"fallback_strips": [0]})["pass"]
    assert not K.fallback_gate(g, {"fallback_strips": []})["pass"]
    assert not K.fallback_gate(g | {"blocked_rows": ["W1"]}, {"fallback_strips": [0]})["pass"]
    assert not K.fallback_gate(g | {"pass": False}, {"fallback_strips": [0]})["pass"]


# ------------------------------------------------------------------------------- refusals
@pytest.fixture
def task(tmp_path, monkeypatch):
    """A synthetic task folder with a hashed pre-set and two passing health reads of the two real run paths (nothing of them is opened)."""
    base = tmp_path / "t129"
    base.mkdir()
    (base / "README.md").write_text("pre-set\n")
    digest = hashlib.sha256(b"pre-set\n").hexdigest()
    (base / "preset_sha256.txt").write_text(f"{digest}  README.md  rev1\n")
    monkeypatch.setattr(K, "BASE", base)
    for c in K.CASES:
        g = {"case": c, "stand_in": False, "run": str(K.RUNS[c].resolve()), "opened": True, "failed": [], "preset_rev1_sha256": digest,
             "partner_run": "p", "fallback_strips": [0], "partner_fallback_strips": [0], "root_failures": "recorded, none"}  # fmt: skip
        K.write(base / c / "gates.json", g)
    return base


def no_table(base):
    return not (base / "result.json").exists() and not (base / "table.md").exists()


def boom(*_a, **_k):
    raise AssertionError("a run's products were opened after a refusal")


def test_refuses_a_moved_preset(task, monkeypatch):
    monkeypatch.setattr(K, "load_follower", boom)
    (task / "README.md").write_text("pre-set, edited\n")
    assert K.main(["table"]) == K.EXIT_PRESET == 3
    assert K.main(["ready"]) == 3 and K.main(["health", "--case", "fol_n20"]) == 3
    assert no_table(task)


def test_refuses_a_failed_health_gate(task, monkeypatch):
    monkeypatch.setattr(K, "load_follower", boom)
    g = json.loads((task / "fol_n30/gates.json").read_text())
    K.write(task / "fol_n30/gates.json", g | {"failed": ["health (T61 verdict and drift)"]})
    assert K.main(["table"]) == K.EXIT_REFUSED == 6
    assert (
        K.main(["ready", "--case", "fol_n30"]) == 6 and K.main(["ready", "--case", "fol_n20"]) == 0
    )
    assert no_table(task)
    assert (
        "fol_n30: health gate failed: health (T61 verdict and drift)"
        in json.loads((task / "refused.json").read_text())["refused"]
    )


@pytest.mark.parametrize(
    "change",
    [
        {"opened": False},
        {"stand_in": True},
        {"run": "/elsewhere/cut_n20-1"},
        {"preset_rev1_sha256": "0"},
        None,
    ],
)
def test_refuses_a_health_read_that_is_not_this_runs(task, monkeypatch, change):
    monkeypatch.setattr(K, "load_follower", boom)
    path = task / "fol_n20/gates.json"
    if change is None:
        path.unlink()
    else:
        K.write(path, json.loads(path.read_text()) | change)
    assert K.main(["table"]) == 6 and K.main(["ready"]) == 6 and no_table(task)


def test_refuses_a_failed_nodal_gate_and_writes_no_number(task, monkeypatch):
    rows = [
        {"id": r["id"], "definition": r["definition"], "ours": r["ours_n20"]}
        for r in CLOSING["rows"]
    ]
    twin = json.loads((K.T128 / "rigid_n20.json").read_text())

    def loader(case, gates, mode):
        return rows, {"nodal gates": case != "fol_n30", "long read is of the run": True}, twin

    monkeypatch.setattr(K, "load_follower", loader)
    assert K.main(["table"]) == 6 and no_table(task)
    assert json.loads((task / "refused.json").read_text())["refused"] == [
        "fol_n30: check failed: nodal gates"
    ]


def test_table_is_written_when_nothing_refuses(task, monkeypatch, capsys):
    """Synthetic follower = the stored L216 values: the table is written, with T128's rows in T128's order and the arithmetic of the columns."""
    rows = {
        c: [
            {"id": r["id"], "definition": r["definition"], "ours": r[f"ours_n{c[-2:]}"]}
            for r in CLOSING["rows"]
        ]
        for c in K.CASES
    }
    twin = json.loads((K.T128 / "rigid_n20.json").read_text())
    monkeypatch.setattr(
        K, "load_follower", lambda case, gates, mode: (rows[case], {"nodal gates": True}, twin)
    )
    assert K.main(["table"]) == 0
    doc = json.loads((task / "result.json").read_text())
    dead = json.loads((K.T128 / "result.json").read_text())["rows"]
    assert [(r["id"], r["diagnostic"]) for r in doc["rows"]] == [
        (r["id"], r["diagnostic"]) for r in dead
    ]
    for r, d in zip(doc["rows"], dead, strict=True):
        for n in ("N20", "N30"):
            c = r[n]
            assert (
                c["dead"]["value"] == d["values"][f"cut_n{n[1:]}"]
                and c["dead"]["class"] == d["class"][f"cut_n{n[1:]}"]
            )
            assert c["follower_minus_dead"] == c["follower"]["value"] - c["dead"]["value"]
            assert c["class_changed"] == (c["follower"]["class"] != c["dead"]["class"])
    assert (
        not doc["stand_in"]
        and doc["stand_in_identity"] is None
        and "DRY VALIDATION" not in (task / "table.md").read_text()
    )
    assert set(doc["summary"]["prediction"]) == {
        f"D{i} nodal N{n}" for i in (1, 2, 3) for n in (20, 30)
    }
    capsys.readouterr()
