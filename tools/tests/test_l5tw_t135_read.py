"""L5 T135 reading tool (pre-set logs/l5_twoway/t135/README.md): the logic ``tools/l5tw_t135_read.py`` adds on top of T129's and T128's.

Pinned on synthetic inputs, none of them a run of the task: the ``box_skin`` health gate on ``fluid.log`` (no flat_cut line, the participant's line with the box / fallback
counts, the W stations a fallback strip brackets), the pre-set's section 3 as HIT / MISS (D3 point at 0.2 pp per mesh, D1 / D2 interval, W values at 0.05 deg, F1 / P3 listed
without a verdict), box minus cut and the class-change flag, the table with ONE mesh finished, the flat-cut re-read listed beside the W rows (never as the row), the stand-in
identity, and the refusals (pre-set hash moved, failed health gate, failed nodal gate), each of which must leave ``refused.json`` and nothing else.  Row definitions, bands and
classes are imported (``l5tw_t92_pred.row_class`` through ``l5tw_t107_read.reread``), not restated.
"""

import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t92_pred as P92  # noqa: E402
import l5tw_t129_read as R129  # noqa: E402
import l5tw_t135_read as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CLOSING = json.loads((REPO / "logs/l5_twoway/t92/closing_table.json").read_text())
BOTH = ("box_n20", "box_n30")


def dead_row(rid, v20, v30, q0, cls=None, diagnostic=False):
    """A row shaped as T128's result.json, classed by the imported rule."""
    vals = {"cut_n20": v20, "cut_n30": v30}
    c = cls or {
        k: P92.row_class(rid, diagnostic, 100 * (v / q0 - 1), v - q0) for k, v in vals.items()
    }
    return {
        "id": rid,
        "definition": "x",
        "diagnostic": diagnostic,
        "unit": "pp" if rid.startswith("D") else "u",
        "q0_0R": q0,
        "values": vals,
        "rel_pct": {k: 100 * (v / q0 - 1) for k, v in vals.items()},
        "gap": {k: v - q0 for k, v in vals.items()},
        "class": c,
        "mesh": {"cut": R129.mesh_statement(rid, v20, v30, q0)},
    }


def box_cell(rid, v, q0, diagnostic=False):
    """A row shaped as ``l5tw_t107_read.reread`` gives it."""
    rel, gap = 100 * (v / q0 - 1), v - q0
    return {
        "ours": v,
        "reads": {
            "style0R": {"rel": rel, "gap": gap, "class": P92.row_class(rid, diagnostic, rel, gap)}
        },
    }


def table(spec, cases=BOTH, rereads=None):
    """``spec``: ``[(id, q0, cut20, cut30, box20, box30, cut class or None)]``; only the meshes of ``cases`` have a box run."""
    dead = [dead_row(i, c20, c30, q0, c) for i, q0, c20, c30, _b20, _b30, c in spec]
    vals = {"box_n20": 4, "box_n30": 5}
    box = {c: {(s[0], False): box_cell(s[0], s[vals[c]], s[1]) for s in spec} for c in cases}
    return K.build_table(box, dead, rereads or {})


# ------------------------------------------------------------------------------- box gate
BOX_LINE = "23:00:41 [INFO] BEM twist estimator box_skin: 50 of 53 strips read the box\n"
BOX_WARN = "23:00:41 [WARNING] BEM twist estimator box_skin: strips [0, 1, 2] have no junction window within 1.0 m (or fewer than three box nodes) and read the ring (production) estimator\n"
CUT_LINE = "10:32:19 [INFO] BEM twist estimator flat_cut: 52 of 53 strips read the flat cut at their centre\n"
R53 = [3.97 + (117.0 - 3.97) * (k + 0.5) / 53 for k in range(53)]


def test_box_gate_counts_and_lists():
    g = K.box_gate("x\n" + BOX_LINE + BOX_WARN, R53)
    assert g["pass"] and g["box_strips"] == 50 and g["n_strips"] == 53
    assert g["fallback_strips"] == [0, 1, 2] and g["flat_cut_line"] is None
    assert g["lines"] == [BOX_LINE.split("] ")[1].strip()]
    # 0.6 / 0.8 / 0.95 R lie between strips (31, 32), (43, 44), (51, 52) of this abscissa (R = 120.97 m)
    assert g["rows_bracketed_by_fallback"] == []


def test_box_gate_lists_the_stations_a_fallback_strip_brackets_without_failing():
    warn = BOX_WARN.replace("[0, 1, 2]", "[0, 1, 52]")
    g = K.box_gate(BOX_LINE + warn, R53)
    assert g["pass"] and g["rows_bracketed_by_fallback"] == ["W3"]


def test_box_gate_no_fallback_needs_no_warning():
    g = K.box_gate(BOX_LINE.replace("50 of 53", "53 of 53"), R53)
    assert g["pass"] and g["fallback_strips"] == [] and g["box_strips"] == 53


@pytest.mark.parametrize(
    "log",
    [
        "",  # no estimator line at all: a ring run
        CUT_LINE,  # the partner's estimator
        BOX_LINE + BOX_WARN + CUT_LINE,  # any flat_cut line fails it
        BOX_LINE,  # 50 of 53 without the warning that names the other three
        BOX_LINE + BOX_WARN.replace("[0, 1, 2]", "[0, 1]"),  # counts disagree
        BOX_LINE.replace("of 53", "of 52") + BOX_WARN,  # not the twin's strip count
        BOX_LINE + BOX_WARN + BOX_LINE.replace("50 of", "49 of"),  # two different lines
    ],
)
def test_box_gate_fails(log):
    assert not K.box_gate(log, R53)["pass"]


def test_box_gate_takes_a_repeated_identical_line():
    g = K.box_gate(BOX_LINE + BOX_WARN + BOX_LINE + BOX_WARN, R53)
    assert g["pass"] and len(g["lines"]) == 2


# ------------------------------------------------------------------------------- prediction
def test_prediction_d3_is_a_point_per_mesh_at_the_resolution():
    lim = P92.D_RESOLUTION_PP
    assert K.PREDICTED_D3_SHIFT_PP == {"box_n20": 1.9, "box_n30": 1.6}
    p = K.predict("D3", False, "box_n20", -8.9, 1.9 + 0.5 * lim, False)
    assert p["verdict"] == "HIT" and p["kind"] == "shift" and p["limit"] == lim
    p = K.predict("D3", False, "box_n20", -8.9, 1.9 - 1.5 * lim, False)
    assert p["verdict"] == "MISS" and p["miss_size"] == pytest.approx(0.5 * lim)
    # the N30 point is its own: +1.9 pp is a MISS there (0.3 pp from +1.6)
    assert K.predict("D3", False, "box_n30", -9.2, 1.9, False)["verdict"] == "MISS"
    assert K.predict("D3", False, "box_n30", -9.2, 1.6, False)["verdict"] == "HIT"
    assert K.predict("D3", True, "box_n20", -8.9, 1.9, False) is None  # nodal rows only


def test_prediction_d1_d2_is_an_interval_edges_included():
    for rid in ("D1", "D2"):
        for shift, verdict, size in (
            (0.3, "HIT", 0.0),
            (1.5, "HIT", 0.0),
            (0.9, "HIT", 0.0),
            (0.25, "MISS", 0.05),
            (1.75, "MISS", 0.25),
            (-0.4, "MISS", 0.7),
        ):
            p = K.predict(rid, False, "box_n30", -3.0, shift, False)
            assert p["kind"] == "interval" and p["interval"] == [0.3, 1.5]
            assert p["verdict"] == verdict and p["miss_size"] == pytest.approx(size)
        assert K.predict(rid, True, "box_n20", -3.0, 0.9, False) is None


def test_prediction_w_rows_are_values_at_0p05_deg():
    assert K.PREDICTED_W_DEG == {"W1": -0.48, "W2": -1.85, "W3": -3.25}
    assert K.W_LIMIT_DEG == 0.05
    p = K.predict("W2", False, "box_n20", -1.85 - 0.04, 0.07, False)
    assert p["kind"] == "value" and p["verdict"] == "HIT" and p["predicted"] == -1.85
    p = K.predict("W3", False, "box_n30", -3.25 + 0.30, 0.9, False)
    assert p["verdict"] == "MISS" and p["miss_size"] == pytest.approx(0.25)
    assert p["measured_minus_predicted"] == pytest.approx(0.30)


def test_prediction_f1_and_p3_are_listed_without_a_verdict():
    f = K.predict("F1", False, "box_n20", 14.3, 0.10, True)
    assert f["kind"] == "statement" and "verdict" not in f
    assert f["inside_stated_range"] and f["stated_range"] == [0.05, 0.15] and f["class_changed"]
    assert not K.predict("F1", False, "box_n20", 14.2, 0.02, False)["inside_stated_range"]
    p = K.predict("P3", False, "box_n30", 2.25, 0.017, False)
    assert p["kind"] == "statement" and "verdict" not in p and p["stated_about"] == 0.02
    assert K.predict("P1", False, "box_n20", 15.3, 0.0, False) is None
    assert K.predict("E1", False, "box_n20", -1.4, 0.0, False) is None


# ------------------------------------------------------------------------------- table
SPEC = [
    ("P1", 15.0, 15.2, 15.3, 15.25, 15.31, None),
    ("D3", -12.43, -10.79, -10.76, -8.90, -9.50, None),
    ("W3", -3.85, -4.23, -4.21, -3.26, -3.10, {"cut_n20": "NOT CLASSED (L274)", "cut_n30": "NOT CLASSED (L274)"}),
]  # fmt: skip


def test_box_minus_cut_pairs_each_mesh_with_its_partner():
    p1, d3, w3 = table(SPEC)
    assert p1["N20"]["box_minus_cut"] == 15.25 - 15.2 and p1["N30"]["box_minus_cut"] == 15.31 - 15.3
    assert p1["N20"]["cut"]["value"] == 15.2 and p1["N30"]["box"]["value"] == 15.31
    assert d3["N20"]["prediction"]["verdict"] == "HIT"  # +1.89 against +1.9
    assert d3["N30"]["prediction"]["verdict"] == "MISS"  # +1.26 against +1.6
    assert (
        w3["N20"]["prediction"]["verdict"] == "HIT" and w3["N30"]["prediction"]["verdict"] == "MISS"
    )
    assert w3["N20"]["box"]["class"] == "NOT CLASSED (L274)" and not w3["N20"]["class_changed"]
    assert p1["mesh"]["box"]["d_mesh"] == pytest.approx(0.06) and p1["mesh"]["cut"] is not None


def test_class_change_flag():
    (r,) = table([("F1", 13.6, 14.2, 14.2, 14.2, 14.4, None)])
    assert r["N20"]["box"]["class"] == "PASS" and not r["N20"]["class_changed"]
    assert r["N30"]["box"]["class"] == "RED+" and r["N30"]["class_changed"]
    s = K.summary([r])
    assert s["class_changes"] == ["F1 N30: PASS -> RED+"]
    assert s["statements"]["F1 N30"]["class_changed"]


def test_one_mesh_finished_other_column_says_so():
    rows = table(SPEC, cases=("box_n20",))
    for r in rows:
        assert r["N30"]["box"] is None and r["N30"]["not_finished"]
        assert r["N30"]["cut"]["value"] == SPEC[rows.index(r)][3]  # the partner is still listed
        assert r["N30"]["box_minus_cut"] is None and r["N30"]["prediction"] is None
        assert r["N20"]["box"] is not None and not r["N20"]["not_finished"]
        assert r["mesh"]["box"] is None  # a mesh statement needs both meshes
    s = K.summary(rows)
    assert set(s["prediction"]) == {"D3 nodal N20", "W3 N20"} and s["meshes_read"] == ["N20"]
    text = K.render(doc_of(rows, ("box_n20",)))
    assert "run not finished" in text and "## N30" in text
    assert "not a convergence proof" in text


def doc_of(rows, cases, stand_in=False, twins=None, health=None):
    h = {
        c: {"run": f"/r/{c}", "partner_run": "/p", "failed": [], "box_gate": None,
            "partner_fallback_strips": [0], "root_failures": "recorded, none"}
        for c in cases
    }  # fmt: skip
    return {
        "title": "t",
        "stand_in": stand_in,
        "cases": list(cases),
        "health": health or h,
        "rows": rows,
        "summary": K.summary(rows),
        "twins": twins or {},
        "rereads": {},
    }


def test_reread_is_listed_beside_the_w_row_never_as_the_row():
    rr = {"box_n20": {"pass": True, "flat_cut": {"W1": -0.39, "W2": -1.96, "W3": -4.2}}}
    rows = table(SPEC, rereads=rr)
    w3 = rows[2]
    assert w3["N20"]["box"]["value"] == -3.26  # the row is the fed read
    assert w3["N20"]["flat_cut_reread"] == {"value": -4.2, "status": "re-read"}
    assert w3["N30"]["flat_cut_reread"] == {"value": None, "status": "no re-read product"}
    assert "flat_cut_reread" not in rows[0]["N20"]  # W rows only
    assert w3["N20"]["box_minus_cut"] == pytest.approx(-3.26 + 4.23)  # never the re-read
    text = K.render(doc_of(rows, BOTH))
    assert "re-read" in text and "-4.2" in text


def test_reread_whose_gates_failed_gives_no_value():
    rr = {"box_n20": {"pass": False, "flat_cut": {"W1": -0.39, "W2": -1.96, "W3": -4.2}}}
    w3 = table(SPEC, rereads=rr)[2]
    assert w3["N20"]["flat_cut_reread"] == {"value": None, "status": "re-read gates failed"}


def test_reread_gates_close_the_fed_read():
    r = [10.0 * k for k in range(1, 12)]
    fed = [-0.1 * k for k in range(1, 12)]
    at = {"W1": -0.6, "W2": -0.8, "W3": -0.95}
    ok = K.reread_gates(1e-7, 1e-5, 0.0, r, fed, list(fed), at, dict(at), True)
    assert ok["pass"] and all(g["pass"] for g in ok["gates"].values())
    far = [v + (0.03 if x >= 60.0 else 0.0) for v, x in zip(fed, r, strict=True)]
    assert not K.reread_gates(1e-7, 1e-5, 0.0, r, fed, far, at, dict(at), True)["pass"]
    assert not K.reread_gates(1e-3, 1e-5, 0.0, r, fed, list(fed), at, dict(at), True)["pass"]
    assert not K.reread_gates(1e-7, 1e-5, 1e-3, r, fed, list(fed), at, dict(at), True)["pass"]
    assert not K.reread_gates(1e-7, 1e-5, 0.0, r, fed, list(fed), at, dict(at), False)["pass"]
    moved = at | {"W2": -0.81}
    assert not K.reread_gates(1e-7, 1e-5, 0.0, r, fed, list(fed), at, moved, True)["pass"]


# ------------------------------------------------------------------------------- stand-in identity
ZERO_TWIN = {
    "difference": {
        "r_m_max_abs": 0.0,
        "twist_ref_deg_max_abs": 0.0,
        "ccblade_rel": {"thrust_N": 0.0},
        "nodal_rel": {"thrust": 0.0},
    },
    "bem_cfg_keys_that_differ": {},
}
SAME = [("D1", -3.84, -4.14, -4.12, -4.14, -4.12, None)]


def test_stand_in_identity_zero_and_broken():
    assert K.stand_in_identity(table(SAME), {"N20": ZERO_TWIN}, 1e-9)["broken"] == []
    moved = table([("D1", -3.84, -4.14, -4.12, -4.14 + 1e-6, -4.12, None)])
    assert K.stand_in_identity(moved, {"N20": ZERO_TWIN}, 1e-9)["broken"]
    keyed = ZERO_TWIN | {"bem_cfg_keys_that_differ": {"twist_estimator": ["box_skin", "flat_cut"]}}
    assert K.stand_in_identity(table(SAME), {"N20": keyed}, 1e-9)["broken"] == [
        "twin N20: differs from T128's"
    ]


def test_stand_in_identity_with_one_mesh():
    one = table(SAME, cases=("box_n20",))
    assert K.stand_in_identity(one, {"N20": ZERO_TWIN}, 1e-9)["broken"] == []
    bad = table([("D1", -3.84, -4.14, -4.12, -4.0, -4.12, None)], cases=("box_n20",))
    assert K.stand_in_identity(bad, {"N20": ZERO_TWIN}, 1e-9)["broken"]


def test_twin_estimator_check():
    twin = {"bem_cfg": {"twist_estimator": "box_skin", "deformed_twist": True}}
    assert K.twin_keys_ok(twin, stand_in=False) and not K.twin_keys_ok(twin, stand_in=True)
    cut = {"bem_cfg": {"twist_estimator": "flat_cut"}}
    assert K.twin_keys_ok(cut, stand_in=True) and not K.twin_keys_ok(cut, stand_in=False)
    fol = {"bem_cfg": {"twist_estimator": "box_skin", "deformed_load_direction": True}}
    assert not K.twin_keys_ok(fol, stand_in=False)  # these runs are dead-load runs


# ------------------------------------------------------------------------------- names
def test_t129_reader_is_given_this_tasks_names_and_gets_its_own_back():
    before = (R129.BASE, R129.CASES, R129.PARTNER, R129.RUNS)
    with K.t129_names():
        assert R129.BASE == K.BASE and R129.CASES == K.CASES == BOTH
        assert R129.PARTNER == {"box_n20": "cut_n20", "box_n30": "cut_n30"} and R129.RUNS == K.RUNS
    assert (R129.BASE, R129.CASES, R129.PARTNER, R129.RUNS) == before
    assert (
        K.RUNS["box_n20"].name == "box_n20-11801338"
        and K.RUNS["box_n30"].name == "box_n30-11801339"
    )
    m = K.Mode(False)
    assert m.task == "T135" and m.base == K.BASE and m.name("box_n20") == "box_n20"
    s = K.Mode(True)
    assert (
        s.task == "T126"
        and s.base == K.BASE / "read_chain_check"
        and s.name("box_n30") == "cut_n30"
    )
    assert s.run("box_n20").name == "cut_n20-11800099" and s.logs == K.T126


# ------------------------------------------------------------------------------- refusals
@pytest.fixture
def task(tmp_path, monkeypatch):
    """A synthetic task folder with a hashed pre-set and two passing health reads of the two real run paths (nothing of them is opened)."""
    base = tmp_path / "t135"
    base.mkdir()
    (base / "README.md").write_text("pre-set\n")
    digest = hashlib.sha256(b"pre-set\n").hexdigest()
    (base / "preset_sha256.txt").write_text(f"{digest}  README.md  rev1\n")
    monkeypatch.setattr(K, "BASE", base)
    for c in K.CASES:
        g = {"case": c, "stand_in": False, "run": str(K.RUNS[c].resolve()), "opened": True, "failed": [], "preset_rev1_sha256": digest,
             "partner_run": "p", "box_gate": {"box_strips": 52, "n_strips": 53, "fallback_strips": [0], "rows_bracketed_by_fallback": []},
             "partner_fallback_strips": [0], "root_failures": "recorded, none"}  # fmt: skip
        K.write(base / c / "gates.json", g)
    return base


def only_refusal(base):
    """Nothing but the health reads, the pre-set and ``refused.json``."""
    names = {p.relative_to(base).as_posix() for p in base.rglob("*") if p.is_file()}
    return names == {"README.md", "preset_sha256.txt", "refused.json"} | {
        f"{c}/gates.json" for c in K.CASES
    }


def boom(*_a, **_k):
    raise AssertionError("a run's products were opened after a refusal")


def test_refuses_a_moved_preset(task, monkeypatch):
    monkeypatch.setattr(K, "load_box", boom)
    (task / "README.md").write_text("pre-set, edited\n")
    assert K.main(["table"]) == K.EXIT_PRESET == 3
    assert only_refusal(task)
    assert "pre-set hash moved" in json.loads((task / "refused.json").read_text())["refused"][0]
    assert K.main(["ready"]) == 3 and K.main(["health", "--case", "box_n20"]) == 3
    assert only_refusal(task)


def test_refuses_a_failed_health_gate(task, monkeypatch):
    monkeypatch.setattr(K, "load_box", boom)
    g = json.loads((task / "box_n30/gates.json").read_text())
    K.write(
        task / "box_n30/gates.json", g | {"failed": ["estimator lines of fluid.log (box_skin)"]}
    )
    assert K.main(["table"]) == K.EXIT_REFUSED == 6 and only_refusal(task)
    assert (
        K.main(["ready", "--case", "box_n30"]) == 6 and K.main(["ready", "--case", "box_n20"]) == 0
    )
    assert (
        "box_n30: health gate failed: estimator lines of fluid.log (box_skin)"
        in json.loads((task / "refused.json").read_text())["refused"]
    )


@pytest.mark.parametrize(
    "change",
    [{"opened": False}, {"stand_in": True}, {"run": "/elsewhere/x-1"}, {"preset_rev1_sha256": "0"}, None],
)  # fmt: skip
def test_refuses_a_health_read_that_is_not_this_runs(task, monkeypatch, change):
    monkeypatch.setattr(K, "load_box", boom)
    path = task / "box_n20/gates.json"
    if change is None:
        path.unlink()
    else:
        K.write(path, json.loads(path.read_text()) | change)
    assert K.main(["table"]) == 6 and K.main(["ready"]) == 6
    assert K.main(["table", "--case", "box_n20"]) == 6
    assert not list(task.glob("result*.json")) and not list(task.glob("table*.md"))
    assert (task / "refused.json").exists()


def closing_rows(case):
    return [
        {"id": r["id"], "definition": r["definition"], "ours": r[f"ours_n{case[-2:]}"]}
        for r in CLOSING["rows"]
    ]


def twin_of(n=20, estimator="box_skin"):
    twin = json.loads((K.T128 / f"rigid_n{n}.json").read_text())
    twin["bem_cfg"] = twin["bem_cfg"] | {"twist_estimator": estimator}
    return twin


def test_refuses_a_failed_nodal_gate_and_writes_no_number(task, monkeypatch):
    def loader(case, gates, mode):
        checks = {"nodal gates": case != "box_n30", "long read is of the run": True}
        return closing_rows(case), checks, twin_of(int(case[-2:]))

    monkeypatch.setattr(K, "load_box", loader)
    assert K.main(["table"]) == 6 and only_refusal(task)
    assert json.loads((task / "refused.json").read_text())["refused"] == [
        "box_n30: check failed: nodal gates"
    ]
    assert K.main(["table", "--case", "box_n20"]) == 0  # the other mesh alone is readable
    assert not (task / "refused.json").exists() and (task / "table_box_n20.md").exists()


def test_refusal_removes_a_stale_table_of_the_same_scope(task, monkeypatch):
    monkeypatch.setattr(
        K,
        "load_box",
        lambda c, g, m: (closing_rows(c), {"nodal gates": True}, twin_of(int(c[-2:]))),
    )
    assert K.main(["table"]) == 0 and (task / "table.md").exists()
    monkeypatch.setattr(
        K,
        "load_box",
        lambda c, g, m: (closing_rows(c), {"nodal gates": False}, twin_of(int(c[-2:]))),
    )
    assert K.main(["table"]) == 6
    assert not (task / "table.md").exists() and not (task / "result.json").exists()


def test_missing_products_refuse_instead_of_raising(task):
    """No long read, no nodal table, no twin under the synthetic folder: the real loader must refuse, and leave nothing of its own."""
    assert K.main(["table", "--case", "box_n20"]) == 6 and only_refusal(task)
    assert "products" in json.loads((task / "refused.json").read_text())["refused"][0]


# ------------------------------------------------------------------------------- the written table
@pytest.fixture
def synthetic_runs(task, monkeypatch):
    """Synthetic box rows = the stored L216 values (pre-fix mesher): different from the partners', so every column carries a number."""
    monkeypatch.setattr(
        K,
        "load_box",
        lambda c, g, m: (closing_rows(c), {"nodal gates": True}, twin_of(int(c[-2:]))),
    )
    return task


def test_table_with_both_meshes(synthetic_runs, capsys):
    task = synthetic_runs
    assert K.main(["table"]) == 0
    doc = json.loads((task / "result.json").read_text())
    dead = json.loads((K.T128 / "result.json").read_text())["rows"]
    assert [(r["id"], r["diagnostic"]) for r in doc["rows"]] == [
        (r["id"], r["diagnostic"]) for r in dead
    ]
    for r, d in zip(doc["rows"], dead, strict=True):
        for n in ("N20", "N30"):
            c = r[n]
            assert c["cut"]["value"] == d["values"][f"cut_n{n[1:]}"]
            assert c["cut"]["class"] == d["class"][f"cut_n{n[1:]}"]
            assert c["box_minus_cut"] == c["box"]["value"] - c["cut"]["value"]
            assert c["class_changed"] == (c["box"]["class"] != c["cut"]["class"])
    assert not doc["stand_in"] and doc["stand_in_identity"] is None
    assert doc["cases"] == list(BOTH) and doc["preset_rev1_sha256"]
    want = {f"D{i} nodal N{n}" for i in (1, 2, 3) for n in (20, 30)}
    want |= {f"W{i} N{n}" for i in (1, 2, 3) for n in (20, 30)}
    assert set(doc["summary"]["prediction"]) == want
    assert set(doc["summary"]["statements"]) == {
        f"{x} N{n}" for x in ("F1", "P3") for n in (20, 30)
    }
    for n in (
        "N20",
        "N30",
    ):  # the twin differs from T128's by the estimator key alone, and is reported
        assert doc["twins"][n]["bem_cfg_keys_that_differ"] == {
            "twist_estimator": ["box_skin", "flat_cut"]
        }
    text = (task / "table.md").read_text()
    assert "DRY VALIDATION" not in text and "run not finished" not in text
    assert "section 3" in text and "box_skin" in text
    capsys.readouterr()


def test_table_with_one_mesh_keeps_its_own_files(synthetic_runs, capsys):
    task = synthetic_runs
    (task / "box_n30/gates.json").unlink()  # N30 has no health read: it is not finished
    assert K.main(["table", "--case", "box_n20"]) == 0
    assert not (task / "result.json").exists() and not (task / "table.md").exists()
    doc = json.loads((task / "result_box_n20.json").read_text())
    assert doc["cases"] == ["box_n20"] and set(doc["twins"]) == {"N20"}
    assert all(r["N30"]["not_finished"] and r["N30"]["box"] is None for r in doc["rows"])
    assert all(r["N20"]["box"] is not None for r in doc["rows"])
    assert set(doc["summary"]["prediction"]) == {f"D{i} nodal N20" for i in (1, 2, 3)} | {
        f"W{i} N20" for i in (1, 2, 3)
    }
    assert "run not finished" in (task / "table_box_n20.md").read_text()
    assert K.main(["table"]) == 6  # both meshes asked: N30 has no health read
    assert (task / "result_box_n20.json").exists()  # the other scope's table is not touched
    capsys.readouterr()


def test_table_lists_the_reread_product_when_it_is_of_the_run(synthetic_runs, capsys):
    task = synthetic_runs
    rr = {"case": "box_n20", "run": str(K.RUNS["box_n20"].resolve()), "pass": True, "stand_in": False,
          "flat_cut": {"W1": -0.4, "W2": -1.9, "W3": -4.1}, "own": {"W1": -0.5, "W2": -1.8, "W3": -3.2},
          "own_estimator": "box_skin", "gates": {}}  # fmt: skip
    K.write(task / "box_n20/reread.json", rr)
    K.write(task / "box_n30/reread.json", rr | {"case": "box_n30"})  # of another run: not listed
    assert K.main(["table"]) == 0
    doc = json.loads((task / "result.json").read_text())
    w = {r["id"]: r for r in doc["rows"] if r["id"].startswith("W")}
    assert w["W2"]["N20"]["flat_cut_reread"] == {"value": -1.9, "status": "re-read"}
    assert w["W2"]["N30"]["flat_cut_reread"]["value"] is None
    assert "another run" in w["W2"]["N30"]["flat_cut_reread"]["status"]
    capsys.readouterr()


# ------------------------------------------------------------------------------- the diagnostic read of box_n30 (user decision 2026-12-27; outside the pre-set)
WAIVER_LINE = (
    "    WAIVER case=box_n30 run=box_n30-11801339 failed_gate=health failed_check=converged_ok "
    "converged=5998 converged_minimum=5999 windows=6000 non_converged_windows=43,45\n"
)
RECORDED = {"case": "box_n30", "run": "box_n30-11801339", "failed_gate": "health", "failed_check": "converged_ok",
            "converged": 5998, "converged_minimum": 5999, "windows": 6000, "non_converged_windows": [43, 45]}  # fmt: skip


def failed_health(converged=5998, windows=(43, 45), **over):
    """``(gates.json, health_t61.json)`` of a completed run whose only failed check is ``converged_ok`` (the shape ``cmd_health`` writes)."""
    v = {"healthy": False, "reached_span": True, "converged_ok": False, "converged": converged, "converged_minimum": 5999,
         "ratio": 0.988, "ratio_limit": 1.5, "non_finite": 0, "growth_new": 1.00006, "growth_limit": 1.001, "growth_ok": True,
         "root_search_read_window": 0, "root_search_ok": True}  # fmt: skip
    v |= {k: x for k, x in over.items() if k in v}
    health = {"name": K.HEALTH_GATE, "pass": False, "healthy": False, "t61_verdict": v, "drift_ok": over.get("drift_ok", True),
              "root_failures_unknown": False}  # fmt: skip
    gates = [
        {"name": "G-S job COMPLETED 0:0", "pass": True},
        health,
        {"name": "estimator lines of fluid.log (box_skin)", "pass": True},
    ]
    g = {"case": "box_n30", "stand_in": False, "run": str(K.RUNS["box_n30"].resolve()), "opened": True, "failed": [K.HEALTH_GATE],
         "gates": gates, "partner_run": "p", "partner_fallback_strips": [0], "root_failures": "recorded, none",
         "box_gate": {"box_strips": 44, "n_strips": 53, "fallback_strips": [0, 1, 2, 3, 48, 49, 50, 51, 52], "rows_bracketed_by_fallback": []}}  # fmt: skip
    its = {"windows": 6000, "converged": converged, "non_converged_windows": list(windows)}
    h61 = {"new": {"run": g["run"], "its": its, "t_end": over.get("t_end", 60.0)}, "verdict": v}
    return g, h61


def test_waiver_line_is_parsed_and_must_be_unique():
    assert K.parse_waiver("text\n" + WAIVER_LINE + "more\n") == RECORDED
    for bad in ("no line\n", WAIVER_LINE * 2, WAIVER_LINE.replace("converged=5998 ", "")):
        with pytest.raises(ValueError):
            K.parse_waiver(bad)


def test_waiver_accepts_exactly_the_recorded_failure():
    g, h61 = failed_health()
    assert K.waiver_reasons("box_n30", g, h61, RECORDED) == []
    assert "5998 of 5999 converged windows" in K.diag_label(RECORDED)
    assert K.diag_label(RECORDED) == "DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows)"  # fmt: skip


@pytest.mark.parametrize(
    "kw",
    [{"converged": 5997}, {"windows": (43, 46)}, {"windows": (43,)}, {"growth_ok": False}, {"non_finite": 1}, {"ratio": 1.6},
     {"reached_span": False}, {"root_search_ok": False}, {"drift_ok": False}, {"t_end": 59.0}, {"converged_minimum": 5998}],
)  # fmt: skip
def test_waiver_refuses_any_other_failure_or_count(kw):
    g, h61 = failed_health(**kw)
    assert K.waiver_reasons("box_n30", g, h61, RECORDED)


def test_waiver_refuses_another_failed_gate_another_case_another_run_or_a_passing_run():
    g, h61 = failed_health()
    more = g | {"failed": [K.HEALTH_GATE, "estimator lines of fluid.log (box_skin)"]}
    assert K.waiver_reasons("box_n30", more, h61, RECORDED)
    hidden = json.loads(json.dumps(g))
    hidden["gates"][2]["pass"] = False  # a failed gate the list does not name
    assert K.waiver_reasons("box_n30", hidden, h61, RECORDED)
    assert K.waiver_reasons("box_n20", g, h61, RECORDED)
    assert K.waiver_reasons("box_n30", g | {"run": "/elsewhere/box_n30-1"}, h61, RECORDED)
    assert K.waiver_reasons("box_n30", g | {"failed": []}, h61, RECORDED)  # nothing to waive
    assert K.waiver_reasons("box_n30", g, h61 | {"new": h61["new"] | {"run": "/x/other-2"}}, RECORDED)  # fmt: skip


def test_mode_diagnostic_is_off_by_default_and_has_its_own_folder():
    assert not K.Mode(False).diagnostic and K.Mode(False).base == K.BASE
    d = K.Mode(False, True)
    assert d.base == K.BASE / "diagnostic_n30" and d.run("box_n30") == K.RUNS["box_n30"]
    assert d.task == "T135" and d.logs == K.BASE


def test_the_real_box_n30_health_read_is_refused_by_the_pre_set_and_taken_by_the_diagnostic():
    """The recorded products of the real run (read-only): the normal mode refuses it exactly as before; the diagnostic mode accepts it."""
    if not (K.BASE / "box_n30/gates.json").exists():
        pytest.skip("no health read of box_n30 in this tree")
    g, why = K.health_of("box_n30", K.Mode(False))
    assert why == ["box_n30: health gate failed: health (T61 verdict and drift)"] and g["failed"]
    assert K.main(["ready", "--case", "box_n30"]) == K.EXIT_REFUSED
    g, why = K.health_of("box_n30", K.Mode(False, True))
    assert why == [] and g["failed"] == [] and g["failed_under_preset"] == [K.HEALTH_GATE]
    assert g["diagnostic_waiver"]["converged"] == 5998
    assert K.health_of("box_n20", K.Mode(False, True))[1]  # the diagnostic is of box_n30 alone


@pytest.fixture
def diag(task, monkeypatch):
    """The synthetic task with a box_n30 whose health read failed on ``converged_ok`` alone, and a hashed diagnostic README carrying the waiver line."""
    g, h61 = failed_health()
    digest = json.loads((task / "box_n30/gates.json").read_text())["preset_rev1_sha256"]
    K.write(
        task / "box_n30/gates.json", g | {"preset_rev1_sha256": digest, "coupling_mesh": [1, 2]}
    )
    K.write(task / "box_n30/health_t61.json", h61)
    d = task / "diagnostic_n30"
    d.mkdir()
    (d / "README.md").write_text("diagnostic\n" + WAIVER_LINE)
    sha = hashlib.sha256((d / "README.md").read_bytes()).hexdigest()
    (d / "preset_sha256.txt").write_text(f"{sha}  README.md  rev1\n")
    monkeypatch.setattr(
        K,
        "load_box",
        lambda c, g, m: (closing_rows(c), {"nodal gates": True}, twin_of(int(c[-2:]))),
    )
    return task


def snapshot(base, skip="diagnostic_n30"):
    """Every file outside the diagnostic folder, with its bytes."""
    files = [p for p in base.rglob("*") if p.is_file() and skip not in p.relative_to(base).parts]
    return {p.relative_to(base).as_posix(): p.read_bytes() for p in files}


def test_normal_mode_still_refuses_box_n30_and_writes_nothing_of_it(diag, capsys):
    assert K.main(["ready", "--case", "box_n30"]) == 6 and K.main(["table"]) == 6
    assert K.main(["table", "--case", "box_n30"]) == 6
    assert (
        f"box_n30: health gate failed: {K.HEALTH_GATE}"
        in json.loads((diag / "refused.json").read_text())["refused"]
    )
    assert not list(diag.glob("result*.json")) and not list(diag.glob("table*.md"))
    assert not [p for p in (diag / "diagnostic_n30").iterdir() if p.name not in ("README.md", "preset_sha256.txt")]  # fmt: skip
    capsys.readouterr()


def test_diagnostic_ready_and_health_accept_only_box_n30(diag, capsys):
    before = snapshot(diag)
    assert K.main(["ready", "--diagnostic", "--case", "box_n30"]) == 0
    assert K.main(["health", "--diagnostic", "--case", "box_n30"]) == 0
    w = json.loads((diag / "diagnostic_n30/box_n30/waiver.json").read_text())
    assert w["accepted"] and w["waiver"]["non_converged_windows"] == [43, 45]
    assert K.main(["ready", "--diagnostic", "--case", "box_n20"]) == 6
    assert K.main(["ready", "--diagnostic"]) == 6  # both cases: box_n20 is not a diagnostic case
    assert snapshot(diag) == before
    capsys.readouterr()


@pytest.mark.parametrize("what", ["count", "gate", "readme", "no_readme"])
def test_diagnostic_refuses_anything_but_the_recorded_failure(diag, monkeypatch, capsys, what):
    monkeypatch.setattr(K, "load_box", boom)
    if what == "count":
        g, h61 = failed_health(converged=5997, windows=(43, 45, 47))
        K.write(diag / "box_n30/health_t61.json", h61)
        old = json.loads((diag / "box_n30/gates.json").read_text())
        K.write(diag / "box_n30/gates.json", old | {"gates": g["gates"]})
    elif what == "gate":
        old = json.loads((diag / "box_n30/gates.json").read_text())
        K.write(diag / "box_n30/gates.json", old | {"failed": [*old["failed"], "in-job proof"]})
    elif what == "readme":
        (diag / "diagnostic_n30/README.md").write_text("edited\n" + WAIVER_LINE)
    else:
        (diag / "diagnostic_n30/README.md").unlink()
    want = 3 if what in ("readme", "no_readme") else 6
    assert K.main(["ready", "--diagnostic", "--case", "box_n30"]) == want
    assert K.main(["table", "--diagnostic", "--case", "box_n30"]) == want
    assert not list((diag / "diagnostic_n30").glob("result*")) and not list((diag / "diagnostic_n30").glob("table*.md"))  # fmt: skip
    capsys.readouterr()


def test_diagnostic_table_stays_in_its_folder_is_labelled_and_issues_no_verdict(diag, capsys):
    rr = {"case": "box_n30", "run": str(K.RUNS["box_n30"].resolve()), "pass": True, "stand_in": False, "gates": {},
          "flat_cut": {"W1": -0.4, "W2": -1.9, "W3": -4.1}, "own": {"W1": -0.5, "W2": -1.8, "W3": -3.2}, "own_estimator": "box_skin",
          "strip_r_m": [100.0, 105.0, 110.0, 115.0, 119.0], "strip_fed_deg": [-2.0, -2.5, -2.9, -3.4, -3.1],
          "strip_flat_cut_deg": [-2.5, -3.0, -3.5, -4.0, -4.2], "strip_ring_deg": [-2.4, -2.9, -3.3, -3.4, -3.1]}  # fmt: skip
    K.write(diag / "diagnostic_n30/box_n30/reread.json", rr)
    n20 = {"rows": [{"id": r["id"], "diagnostic": bool(r["diagnostic"]), "N20": {"box": {"value": r["ours_n20"]}}} for r in CLOSING["rows"]]}  # fmt: skip
    K.write(diag / "result_box_n20.json", n20)
    before = snapshot(diag)
    assert K.main(["table", "--diagnostic", "--case", "box_n30"]) == 0
    assert (
        snapshot(diag) == before
    )  # nothing outside diagnostic_n30/ is written, removed or changed
    d = diag / "diagnostic_n30"
    doc = json.loads((d / "result_diagnostic_box_n30.json").read_text())
    text = (d / "table_diagnostic_box_n30.md").read_text()
    label = "DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows)"
    heads = [ln for ln in text.splitlines() if ln.startswith("#")]
    assert len(heads) >= 6 and all(label in ln for ln in heads) and doc["title"].startswith(label)
    assert "HIT" not in text and "MISS" not in text and "verdict" not in json.dumps(doc["rows"])
    assert all(r["N30"]["prediction"] is None for r in doc["rows"])
    dead = {(r["id"], r["diagnostic"]): r for r in json.loads((K.T128 / "result.json").read_text())["rows"]}  # fmt: skip
    for r in doc["rows"]:
        c, x = r["N30"], dead[(r["id"], r["diagnostic"])]
        assert c["cut"]["value"] == x["values"]["cut_n30"]
        assert c["box_minus_cut"] == c["box"]["value"] - c["cut"]["value"]
        m = r["n30_minus_n20"]
        assert m["difference"] == c["box"]["value"] - m["n20"]
        assert m["label"] == "diagnostic, not a mesh statement of the pre-set"
    assert "diagnostic, not a mesh statement of the pre-set" in text
    w = {r["id"]: r for r in doc["rows"] if r["id"].startswith("W")}
    assert w["W3"]["N30"]["flat_cut_reread"] == {"value": -4.1, "status": "re-read"}
    tip = doc["fed_twist_tip"]
    assert [s["strip"] for s in tip["strips"]] == [2, 3, 4]  # r/R >= 0.9 of the synthetic radii
    assert [s["reads"] for s in tip["strips"]] == [
        "ring (fallback)",
        "ring (fallback)",
        "box",
    ]  # fallback strips 2 and 3 of the synthetic gate
    assert (
        tip["strips"][2]["step_from_previous_deg"] == pytest.approx(0.3)
        and tip["sign_changes_of_the_step"] == 1
    )
    assert doc["failed_under_preset"] == [K.HEALTH_GATE] and doc["waiver"] == RECORDED
    capsys.readouterr()


def test_diagnostic_and_stand_in_do_not_combine(diag):
    with pytest.raises(SystemExit):
        K.main(["ready", "--diagnostic", "--stand-in", "--case", "box_n30"])
