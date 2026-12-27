"""L5 T131 reading tool (pre-set logs/l5_twoway/t131/README.md): the logic ``tools/l5tw_t131_read.py`` adds on top of T71's script and the T126 / T129 gates.

Pinned on synthetic inputs, none of them a run of the task: the Z-id map against T71's stored rows, the class taken from T71's script, N30 minus N20 with the S6 statement at
its edges, HIT / MISS of the pre-set's prediction, the Z9a label (flat cut, fallback strip, ring), the column states (one mesh finished, the other in flight) and the refusals
(a pre-set whose hash moved, a failed health gate, a failed product check, no readable column), each of which must leave no table behind.  Row definitions, references, bands
and classes are T71's: the synthetic rows are T71's stored rows with a value moved and the class recomputed by ``l5tw_t5_core.verdict``.
"""

import copy
import hashlib
import json
import sys
from argparse import Namespace
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t131_read as K  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
STORED = json.loads((REPO / "logs/l5_twoway/t71/zhou.json").read_text())


def moved(shift: dict[str, float]) -> dict:
    """T71's stored Zhou read with ``ours`` of some Z rows shifted; rel, pp and verdict recomputed the way T71's script does."""
    doc = copy.deepcopy(STORED)
    by = K.rows_by_id(doc)
    for zid, d in shift.items():
        r = by[zid]
        r["ours"] += d
        r["rel_pct"] = 100.0 * (r["ours"] - r["zhou"]) / abs(r["zhou"])
        if zid in K.DELTA_ROWS:
            r["pp"] = r["ours"] - r["zhou"]
            r["verdict"] = (
                "resolved gap (> 0.2 pp), to explain"
                if abs(r["pp"]) > 0.2
                else "not resolved (<= 0.2 pp)"
            )
        else:
            r["verdict"] = C5.verdict(r["rel_pct"])
    return doc


def test_row_map_covers_t71_rows_once_and_preset_classes_are_t71s():
    by = K.rows_by_id(STORED)
    assert len(by) == len(STORED["rows"]) == 13
    assert {z: by[z]["verdict"] for z in K.PREDICTED_CLASS} == K.PREDICTED_CLASS
    # README 3 of the pre-set: the gaps known from T71 (+1.501 / +1.533 pp) plus the carried shifts (+0.4 thrust, +0.2 power)
    assert by["Z5"]["pp"] + 0.4 == pytest.approx(K.PREDICTED_GAP_PP["Z5"], abs=0.005)
    assert by["Z6"]["pp"] + 0.2 == pytest.approx(K.PREDICTED_GAP_PP["Z6"], abs=0.04)
    assert K.row_class(by["Z8"]) == "RED; outside the reference's own spread"
    assert K.row_class(by["Z5"]) == "resolved gap (> 0.2 pp), to explain"


def test_row_map_refuses_a_missing_or_duplicated_label():
    doc = copy.deepcopy(STORED)
    doc["rows"][0]["q"] = "something else"
    with pytest.raises(ValueError, match="Z1: 0 rows"):
        K.rows_by_id(doc)
    doc = copy.deepcopy(STORED)
    doc["rows"].append(doc["rows"][3])
    with pytest.raises(ValueError, match="Z4: 2 rows"):
        K.rows_by_id(doc)


def test_mesh_statement_bands_and_edges():
    m = K.mesh_statement("Z3", 2.20, 2.222)  # 100 (2.20 / 2.222 - 1) = -0.990 %
    assert m["s6_unit"] == "%" and m["s6_inside"] and m["n30_minus_n20"] == pytest.approx(0.022)
    assert not K.mesh_statement("Z3", 2.20, 2.2225)["s6_inside"]  # -1.012 %
    d = K.mesh_statement("Z5", -11.5, -11.3)
    assert d["s6_unit"] == "pp" and d["s6"] == pytest.approx(0.2) and d["s6_limit"] == 0.2
    assert K.mesh_statement("Z6", -6.8, -6.65)["s6_inside"]
    assert not K.mesh_statement("Z6", -6.8, -6.55)["s6_inside"]
    assert K.mesh_statement("Z8", -1.39, -1.40)["s6"] == pytest.approx(
        100 * 0.01 / 1.40
    )  # % of |N30|, sign-safe


def test_prediction_hit_and_miss_with_size():
    by = K.rows_by_id(STORED)
    hit = K.rows_by_id(moved({"Z5": 1.9 - by["Z5"]["pp"], "Z6": 1.7 - by["Z6"]["pp"] + 0.19}))
    p = K.prediction(hit)
    assert p["word"] == "HIT" and not p["misses"]
    miss = K.rows_by_id(moved({"Z5": 1.9 - by["Z5"]["pp"], "Z6": 1.7 - by["Z6"]["pp"] + 0.21}))
    p = K.prediction(miss)
    assert p["word"] == "MISS" and p["misses"] == ["Z6"]
    assert next(i for i in p["items"] if i["row"] == "Z6")["miss_pp"] == pytest.approx(0.21)
    # T71's own values are a MISS of the carried prediction on Z5 (gap +1.501 against +1.9), not a hit by default
    assert K.prediction(by)["misses"] == ["Z5"]
    # a class change is a MISS: Z8 moved inside 5 %, Z4 moved out
    p = K.prediction(K.rows_by_id(moved({"Z8": 0.15, "Z4": 0.5, "Z5": 0.4, "Z6": 0.2})))
    assert p["misses"] == ["Z4", "Z8"]


def test_log_gates_of_the_stand_in_and_health_against_both_references():
    log = "x\nT71 PROOF OK\ncase diff OK: 9 production-case line(s) differ\nfluid exit 0, solid exit 0, end 2026\n"
    assert all(g["pass"] for g in K.t71_log_gates(log, True))
    assert [g["pass"] for g in K.t71_log_gates(log, False)] == [True, True, False]
    assert [g["pass"] for g in K.t71_log_gates(log.replace("PROOF OK", "PROOF FAILED"), True)] == [
        True,
        False,
        True,
    ]
    assert not K.t71_log_gates(log.replace("exit 0, solid", "exit 1, solid"), True)[0]["pass"]
    v = {"a": {"pass": True}, "b": {"pass": True}}
    assert K.health_both(v, {"a": 60.0, "b": 60.0})["pass"]
    assert not K.health_both(v, {"a": 60.0, "b": 59.99})["pass"]
    assert K.health_both(v | {"b": {"pass": False}}, {"a": 60.0, "b": 60.0})["per_reference"] == {
        "a": True,
        "b": False,
    }
    assert not K.health_both({}, {})["pass"]


def test_estimator_listing_says_what_fed_the_tip_strip():
    gate = {
        "pass": True,
        "line": "BEM twist estimator flat_cut: 52 of 53 strips",
        "fallback_strips": [0],
        "blocked_rows": [],
    }
    e = K.estimator_listing(gate, 53, "flat_cut")
    assert (
        e["pass"]
        and e["tip_strip"] == 52
        and e["tip_strip_fed_by"] == "flat_cut"
        and e["fallback_strips"] == [0]
    )
    assert (
        K.estimator_listing(gate | {"fallback_strips": [0, 52]}, 53, "flat_cut")["tip_strip_fed_by"]
        == "ring (fallback strip)"
    )
    assert (
        K.estimator_listing(gate | {"fallback_strips": [], "line": None}, 53, "ring")[
            "tip_strip_fed_by"
        ]
        == "ring"
    )
    assert not K.estimator_listing(gate | {"pass": False}, 53, "flat_cut")[
        "pass"
    ]  # the gate of T126 is carried, not overruled
    z = K.z9a_beside(e, {"pass": True, "tip_ring_deg": -3.9, "tip_flat_cut_deg": -3.7}, -3.71)
    assert z["fed_by"] == "flat_cut" and z["ring_read_deg"] == -3.9
    assert z["ring_minus_flat_cut_deg"] == pytest.approx(-0.2) and z[
        "csv_minus_reread_of_the_feeding_estimator_deg"
    ] == pytest.approx(-0.01)
    z = K.z9a_beside(
        e | {"tip_strip_fed_by": "ring (fallback strip)"},
        {"pass": True, "tip_ring_deg": -3.9, "tip_flat_cut_deg": -3.7},
        -3.91,
    )
    assert z["csv_minus_reread_of_the_feeding_estimator_deg"] == pytest.approx(-0.01)
    assert K.z9a_beside(e, None, -3.7)["ring_read_deg"] is None
    assert (
        "nodes"
        in K.z9a_beside(
            e, {"pass": False, "why": "the field's nodes are not the participant's"}, -3.7
        )["ring_read"]
    )


class FakeParticipant:
    """Two strips of two nodes; the 'ring' read is the mean of U_x over the strip's nodes, the 'cut' read twice that (None on a fallback strip)."""

    def __init__(self):
        self._ref_coords = np.array([[0.0, 0, 0], [1.0, 0, 0], [2.0, 0, 0], [3.0, 0, 0]])
        self._ref_r = [10.0, 20.0]
        self._strip_ring_indices = [[0, 1], [2, 3]]
        self.flat_cut_fallback_strips = (0,)

    def _section_kinematics_table(self, U):
        return U[:, 0]

    def _section_rotation(self, U, idx, table):
        return float(table[idx].mean())

    def _strip_rotation(self, U, k, table):
        return (
            None
            if k == 0
            else 2.0 * self._section_rotation(U, np.asarray(self._strip_ring_indices[k]), table)
        )


def test_ring_beside_maps_the_field_to_the_participant_nodes_or_refuses():
    X = np.array(
        [[3.0, 0, 0], [9.0, 9, 9], [0.0, 0, 0], [2.0, 0, 0], [1.0, 0, 0]]
    )  # shuffled, one extra node (a web node)
    U = np.radians(np.array([[4.0, 0, 0], [99.0, 0, 0], [1.0, 0, 0], [3.0, 0, 0], [2.0, 0, 0]]))
    r = K.ring_beside(FakeParticipant(), X, U)
    assert (
        r["pass"]
        and r["strip_ring_deg"] == pytest.approx([1.5, 3.5])
        and r["strip_flat_cut_deg"][0] is None
    )
    assert (
        r["tip_ring_deg"] == pytest.approx(3.5)
        and r["tip_flat_cut_deg"] == pytest.approx(7.0)
        and r["flat_cut_fallback_strips"] == [0]
    )
    bad = K.ring_beside(FakeParticipant(), X + 1e-3, U)
    assert (
        not bad["pass"]
        and "strip_ring_deg" not in bad
        and bad["nodes"]["max_distance_m"] > K.NODE_TOL_M
    )


def test_column_state():
    done, flying = (
        {"pass": True, "job": "1", "state": "COMPLETED|0:0"},
        {"pass": False, "job": "2", "state": "RUNNING|0:0"},
    )
    assert K.column_state(True, {"failed": []}, [], done) == ("read", [])
    s, why = K.column_state(True, None, ["no health read"], flying)
    assert s.startswith(K.NOT_FINISHED) and "RUNNING" in s and not why
    # an early health read of a run in flight left a failed gates.json behind: still "not finished", never a refusal
    s, why = K.column_state(True, {"failed": ["G-S"]}, ["health gate failed: G-S"], flying)
    assert s.startswith(K.NOT_FINISHED) and not why
    assert K.column_state(True, None, ["x"], done)[1] == [
        "job 1 is COMPLETED 0:0 but has no health read"
    ]
    assert K.column_state(True, {"failed": ["h"]}, ["z: health gate failed: h"], done)[1] == [
        "z: health gate failed: h"
    ]
    assert K.column_state(False, {"failed": ["h"]}, ["z"], done) == (
        "health gate failed: none of its rows is read",
        [],
    )
    assert K.column_state(False, {"failed": []}, [], done) == ("not requested", [])


def test_build_rows_one_mesh_then_two_and_identity():
    by = K.rows_by_id(STORED)
    one = K.build_rows({"zhou_n20": by}, by)
    assert all("mesh" not in e and list(e["columns"]) == ["zhou_n20"] for e in one)
    ident = K.identity(one, "zhou_n20")
    assert ident["pass"] and ident["largest_relative_difference"] == 0.0
    n30 = K.rows_by_id(moved({"Z3": 0.05, "Z8": 0.15, "Z5": 0.1}))
    two = {e["id"]: e for e in K.build_rows({"zhou_n20": by, "zhou_n30": n30}, by)}
    assert (
        two["Z3"]["mesh"]["n30_minus_n20"] == pytest.approx(0.05)
        and not two["Z3"]["mesh"]["s6_inside"]
    )
    assert two["Z5"]["mesh"]["s6_inside"] and two["Z5"]["mesh"]["s6_unit"] == "pp"
    assert (
        two["Z8"]["mesh"]["class_differs_between_meshes"]
        and two["Z8"]["columns"]["zhou_n30"]["class_differs_from_t71"]
    )
    assert (
        two["Z1"]["mesh"]["n30_minus_n20"] == 0.0
        and not two["Z1"]["columns"]["zhou_n30"]["class_differs_from_t71"]
    )
    assert not K.identity(list(two.values()), "zhou_n30")["pass"]
    ref_moved = copy.deepcopy(n30)
    ref_moved["Z2"]["zhou"] += 0.01
    with pytest.raises(ValueError, match="Z2: the reference moved"):
        K.build_rows({"zhou_n20": ref_moved}, by)


def test_zhou_configuration_and_mesher_checks():
    fluid = {"bem": {"tilt": 0.0, "precone": 0.0, "twist_estimator": "flat_cut"}}
    solid = {"solver": {"rotor": {"gravity": [0, 0, -9.81]}}}
    assert K.zhou_config_problems(fluid, solid) == []
    coned = {
        "bem": {
            "tilt": -6.0,
            "precone": -4.0,
            "cone_structure": True,
            "deformed_load_direction": True,
        }
    }
    assert len(K.zhou_config_problems(coned, {"solver": {"rotor": {}}})) == 5
    rec = {
        "imports": {"a": "/snap/src/aeroelast/__init__.py"},
        "gmsh_skin_sha256": "x",
        "nodes": 5,
        "elements": 6,
    }
    assert all(
        K.mesher_checks(
            rec, {"gmsh_skin_sha256": "x", "nodes": 5, "elements": 6}, Path("/snap/src")
        ).values()
    )
    bad = K.mesher_checks(
        rec, {"gmsh_skin_sha256": "pre-fix", "nodes": 5, "elements": 7}, Path("/other/src")
    )
    assert not any(bad.values())


# ------------------------------------------------------------------------------------------ the table and its refusals, on a synthetic folder
@pytest.fixture
def world(tmp_path, monkeypatch):
    """A synthetic task folder: the hashed pre-set, and for each case a run directory name, gates and the products of the steps."""
    base = tmp_path / "t131"
    base.mkdir()
    (base / "README.md").write_text("pre-set\n")
    (base / "preset_sha256.txt").write_text(
        hashlib.sha256(b"pre-set\n").hexdigest() + "  README.md  rev1\n"
    )
    runs = {c: tmp_path / f"runs/{c}-{i}" for i, c in enumerate(K.CASES, 1)}
    monkeypatch.setattr(K, "BASE", base)
    monkeypatch.setattr(K, "RUNS", runs)

    def put(case: str, shift=None, failed=(), fallback=(0,), z_last=None):
        n, d, run = K.CASES[case], base / case, runs[case]
        d.mkdir(exist_ok=True)
        rigid = {
            "yaml": str(run / "case/fluid.yaml"),
            "nodes": 7,
            "elements": 8,
            "thrust_N": 1.0,
            "torque_Nm": 2.0,
            "power_W": 3.0,
            "r_m": [0.0] * 53,
            "chord_divisions": [n, n],
            "failed_checks": [],
        }
        K.write(base / f"rigid_n{n}.json", rigid)
        zhou = moved(shift or {}) | {
            "rigid_t71": {
                k: rigid[k] for k in ("nodes", "elements", "thrust_N", "torque_Nm", "power_W")
            }
        }
        if z_last is not None:
            zhou["main_reads"] = zhou["main_reads"] | {"z_last": z_last}
        K.write(d / "zhou.json", zhou)
        K.write(d / "report.json", {"base": {"runs": {"n20": {"run_dir": str(run)}}}})
        (d / "means.npz").write_bytes(b"field")
        K.write(
            d / "read.json",
            {
                "run": str(run),
                "sha256": {k: K.sha(d / k) for k in ("means.npz", "report.json", "zhou.json")},
            },
        )
        K.write(
            d / "ring.json",
            {
                "pass": True,
                "means_sha256": K.sha(d / "means.npz"),
                "tip_ring_deg": -3.9,
                "tip_flat_cut_deg": -3.7,
            },
        )
        K.write(
            d / "gates.json",
            {
                "case": case,
                "stand_in": False,
                "run": str(run.resolve()),
                "opened": True,
                "failed": list(failed),
                "preset_rev1_sha256": K.sha(base / "README.md"),
                "refs": {"a": "A", "b": "B"},
                "coupling_mesh": [7, 8],
                "root_failures": "recorded, none",
                "estimator_line": "BEM twist estimator flat_cut: 52 of 53 strips",
                "fallback_strips": list(fallback),
                "tip_strip_fed_by": "flat_cut",
            },
        )

    return Namespace(base=base, runs=runs, put=put)


def jobs(done):
    return lambda run: {
        "pass": Path(run).name.rsplit("-", 1)[0] in done,
        "job": Path(run).name,
        "state": "COMPLETED|0:0" if Path(run).name.rsplit("-", 1)[0] in done else "RUNNING|0:0",
    }


def table(case=None, done=("zhou_n20", "zhou_n30")) -> int:
    return K.cmd_table(Namespace(case=case, stand_in=False), job_state=jobs(done))


def test_table_for_one_mesh_while_the_other_run_is_in_flight(world, capsys):
    world.put("zhou_n20")
    assert table(done=("zhou_n20",)) == 0
    doc = K.load(world.base / "result.json")
    assert doc["columns"]["zhou_n20"]["state"] == "read" and doc["columns"]["zhou_n30"][
        "state"
    ].startswith("run not finished")
    assert all(list(e["columns"]) == ["zhou_n20"] and "mesh" not in e for e in doc["rows"])
    md = (world.base / "table.md").read_text()
    assert (
        "run not finished" in md
        and "needs both meshes" in md
        and "fed by **flat_cut**" in md
        and "zhou_n20: **MISS**" in md
    )
    assert not (world.base / "refused.json").exists()


def test_table_for_both_meshes(world, capsys):
    world.put("zhou_n20", {"Z5": 0.4, "Z6": 0.2})
    world.put("zhou_n30", {"Z5": 0.45, "Z6": 0.2, "Z3": 0.03})
    assert table() == 0
    doc = K.load(world.base / "result.json")
    rows = {e["id"]: e for e in doc["rows"]}
    assert (
        rows["Z5"]["mesh"]["n30_minus_n20"] == pytest.approx(0.05)
        and rows["Z5"]["mesh"]["s6_inside"]
    )
    assert rows["Z3"]["mesh"]["s6"] > 1.0 and not rows["Z3"]["mesh"]["s6_inside"]
    assert (
        doc["prediction"]["zhou_n20"]["word"] == "HIT"
        and doc["z9a"]["zhou_n30"]["ring_read_deg"] == -3.9
    )
    assert "OUTSIDE" in (world.base / "table.md").read_text()


@pytest.mark.parametrize(
    "how",
    ["preset", "health", "product", "stale read", "finished without health", "nothing readable"],
)
def test_refusals_leave_no_table_behind(world, capsys, how):
    world.put("zhou_n20")
    world.put("zhou_n30")
    assert table() == 0 and (world.base / "result.json").exists()
    done = ("zhou_n20", "zhou_n30")
    want = K.EXIT_REFUSED
    if how == "preset":
        (world.base / "README.md").write_text("pre-set, edited\n")
        want = K.EXIT_PRESET
    elif how == "health":
        world.put("zhou_n30", failed=["health (T61 verdict and drift)"])
    elif how == "product":
        g = K.load(world.base / "zhou_n20/gates.json")
        K.write(world.base / "zhou_n20/gates.json", g | {"coupling_mesh": [7, 9]})
    elif how == "stale read":
        (world.base / "zhou_n20/means.npz").write_bytes(b"another field")
    elif how == "finished without health":
        (world.base / "zhou_n30/gates.json").unlink()
    else:
        done = ()
    assert table(done=done) == want
    assert not (world.base / "result.json").exists() and not (world.base / "table.md").exists()
    assert K.load(world.base / "refused.json")["why"]


def test_a_failed_run_is_not_read_but_the_other_is_when_asked_alone(world, capsys):
    world.put("zhou_n20")
    world.put("zhou_n30", failed=["G-S job COMPLETED 0:0"])
    assert table(case=["zhou_n20"]) == 0
    doc = K.load(world.base / "result.json")
    assert doc["columns"]["zhou_n30"]["state"] == "health gate failed: none of its rows is read"
    assert all("zhou_n30" not in e["columns"] for e in doc["rows"])


def test_ring_product_of_another_field_is_not_shown(world, capsys):
    world.put("zhou_n20")
    K.write(
        world.base / "zhou_n20/ring.json",
        {"pass": True, "means_sha256": "other", "tip_ring_deg": -9.0, "tip_flat_cut_deg": -9.0},
    )
    assert table(done=("zhou_n20",)) == 0
    z = K.load(world.base / "result.json")["z9a"]["zhou_n20"]
    assert z["ring_read_deg"] is None and "another field" in z["ring_read"]


def test_ready_and_health_refuse_before_opening_anything_when_the_preset_moved(world, capsys):
    world.put("zhou_n20")
    assert K.ready(["zhou_n20"], K.Mode(False)) == (0, [])
    assert K.ready(["zhou_n20", "zhou_n30"], K.Mode(False))[0] == K.EXIT_REFUSED
    (world.base / "README.md").write_text("moved\n")
    assert K.ready(["zhou_n20"], K.Mode(False))[0] == K.EXIT_PRESET
    assert K.cmd_health(Namespace(case="zhou_n20", stand_in=False)) == K.EXIT_PRESET


# ------------------------------------------------------------------ T142: sign rule, header, Z9b / Z9c stations
def reader_pct(x: float, ref: float) -> float:
    """The ``pct`` of T71's reader (``l5tw_t5d_core.pct``): wrong sign for a negative reference."""
    return 100.0 * (x / ref - 1.0)


def test_relative_difference_follows_t71s_stated_rule_with_the_readers_magnitude():
    by = K.rows_by_id(STORED)
    for zid, r in by.items():
        rel = K.rule_rel_pct(r)
        assert abs(rel) == abs(r["rel_pct"]), zid  # the magnitude is the reader's, bit for bit
        assert rel == pytest.approx(100.0 * (r["ours"] - r["zhou"]) / abs(r["zhou"]), rel=1e-12)
    # the stored reader products carry the opposite sign exactly where the reference is negative
    flipped = sorted(z for z, r in by.items() if K.rule_rel_pct(r) != r["rel_pct"])
    assert flipped == sorted(z for z, r in by.items() if r["zhou"] < 0)
    assert {"Z8", "Z8d", "Z9a", "Z9b", "Z9c"} <= set(flipped)
    assert K.rule_rel_pct(by["Z8"]) < 0 < by["Z8"]["rel_pct"]  # our tip edge is larger in magnitude
    assert K.rule_rel_pct(by["Z9b"]) > 0 > by["Z9b"]["rel_pct"]
    # a row already written with the rule (or by any other convention) is not flipped twice
    r = dict(by["Z8"], rel_pct=-by["Z8"]["rel_pct"])
    assert K.rule_rel_pct(r) == K.rule_rel_pct(by["Z8"])
    assert reader_pct(by["Z8"]["ours"], by["Z8"]["zhou"]) == pytest.approx(by["Z8"]["rel_pct"])


def test_rows_and_prediction_carry_the_rule_sign_and_keep_the_readers_value():
    by = K.rows_by_id(STORED)
    rows = {e["id"]: e for e in K.build_rows({"zhou_n20": by}, by)}
    for zid, e in rows.items():
        x = e["columns"]["zhou_n20"]
        assert x["rel_pct"] == e["t71"]["rel_pct"] == K.rule_rel_pct(by[zid])
        assert x["rel_pct_t71_reader"] == e["t71"]["rel_pct_t71_reader"] == by[zid]["rel_pct"]
        assert x["class"] == K.row_class(by[zid])  # no class moves with the sign
    p = {i["row"]: i for i in K.prediction(by)["items"]}
    assert p["Z8"]["rel_pct"] == K.rule_rel_pct(by["Z8"]) < 0 and p["Z8"]["measured"] == "RED"
    assert p["Z1"]["rel_pct"] == by["Z1"]["rel_pct"]


def test_table_heads_the_reference_as_the_papers_present_method(world, capsys):
    world.put("zhou_n20")
    assert table(done=("zhou_n20",)) == 0
    md = (world.base / "table.md").read_text()
    head = next(ln for ln in md.splitlines() if ln.startswith("| row |"))
    assert "| Zhou Present (ALM-GEBT in brackets) |" in head and "| Zhou (ALM-GEBT) |" not in md
    assert "(ours - Zhou) / |Zhou|" in md and "historical sign" in md
    by = K.rows_by_id(STORED)
    z8 = next(ln for ln in md.splitlines() if ln.startswith("| Z8 "))
    assert (
        f"| {K.rule_rel_pct(by['Z8']):+.2f} |" in z8 and f"| {by['Z8']['rel_pct']:+.2f} |" not in z8
    )
    doc = K.load(world.base / "result.json")
    assert doc["relative_difference_rule"].startswith("(ours - Zhou) / |Zhou|")


def test_z9_slab_rows_read_at_different_stations_get_no_s6_statement():
    by = K.rows_by_id(STORED)
    n30 = K.rows_by_id(moved({"Z9b": -0.34, "Z9c": -0.36, "Z7": 0.01}))
    cols = {"zhou_n20": by, "zhou_n30": n30}
    apart = {"zhou_n20": 116.792, "zhou_n30": 117.003}
    two = {e["id"]: e for e in K.build_rows(cols, by, stations=apart)}
    for zid in K.STATION_ROWS:
        m = two[zid]["mesh"]
        assert m["different_stations"] and m["s6"] is None and m["s6_inside"] is None
        assert m["stations_z_m"] == [116.792, 117.003]
        # the number the old table printed as S6 is kept, named for what it is
        old = K.mesh_statement(zid, by[zid]["ours"], n30[zid]["ours"])
        assert (
            m["difference_of_the_two_reads"] == old["s6"]
            and m["n30_minus_n20"] == old["n30_minus_n20"]
        )
        assert two[zid]["columns"]["zhou_n30"]["station_z_m"] == 117.003
    # every other row keeps its S6 statement, also the axis reads that use the same slabs
    assert two["Z7"]["mesh"]["s6_inside"] is True and "different_stations" not in two["Z7"]["mesh"]
    assert "station_z_m" not in two["Z7"]["columns"]["zhou_n30"]
    # the same slab on both meshes (centres 1 mm apart) is one station: the S6 statement stands
    same = {"zhou_n20": 116.7925, "zhou_n30": 116.7915}
    one = {e["id"]: e for e in K.build_rows(cols, by, stations=same)}
    assert (
        one["Z9b"]["mesh"]["s6"]
        == K.mesh_statement("Z9b", by["Z9b"]["ours"], n30["Z9b"]["ours"])["s6"]
    )
    assert not one["Z9b"]["mesh"].get("different_stations")
    # no station known (a product without it): nothing is claimed, the statement is the old one
    none = {e["id"]: e for e in K.build_rows(cols, by)}
    assert none["Z9c"]["mesh"]["s6"] is not None


def test_table_prints_the_station_of_each_z9_slab_read(world, capsys):
    world.put("zhou_n20", {"Z5": 0.4, "Z6": 0.2}, z_last=116.79248)
    world.put("zhou_n30", {"Z5": 0.4, "Z6": 0.2, "Z9b": -0.34, "Z9c": -0.36}, z_last=117.00319)
    assert table() == 0
    md = (world.base / "table.md").read_text()
    for zid in ("Z9b", "Z9c"):
        ln = next(x for x in md.splitlines() if x.startswith(f"| {zid} "))
        assert "(last slab z 116.792)" in ln and "(last slab z 117.003)" in ln
        assert "DIFFERENT STATIONS" in ln and "no S6 statement" in ln
        assert "OUTSIDE" not in ln and "inside" not in ln.split("|")[-2]
        assert "CLASS DIFFERS between meshes" in ln  # a fact of the two reads, kept
    z7 = next(x for x in md.splitlines() if x.startswith("| Z7 "))
    assert "last slab" not in z7 and "(limit 1): inside" in z7
    assert "0.75 m inboard" not in md
    rows = {e["id"]: e for e in K.load(world.base / "result.json")["rows"]}
    assert rows["Z9b"]["mesh"]["stations_z_m"] == [116.79248, 117.00319]
