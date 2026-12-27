"""L5 T135 reading (odd/tasks/l5-two-way.md T135, L310, L311): the pre-set ``logs/l5_twoway/t135/README.md`` as code, written before any number of the ``box_skin`` runs exists.

    B=logs/l5_twoway/t135                                    (order; the compute steps are scripts/slurm/l5_t135_read.sbatch, one mesh at a time or both)
    scripts/aeroenv.sh python tools/l5tw_t135_read.py health --case box_n20      # login: the gates of README 4 -> B/box_n20/gates.json (exit 6 = not readable)
    #   STEP=rigid, STEP=read, STEP=nodal, STEP=reread of the sbatch with CASES=box_n20 (each refuses a case that ``ready`` refuses)
    scripts/aeroenv.sh python tools/l5tw_t135_read.py table --case box_n20       # login: B/result_box_n20.json, B/table_box_n20.md (the N30 column: "run not finished")
    scripts/aeroenv.sh python tools/l5tw_t135_read.py table                      # login, both meshes read: B/result.json, B/table.md

No row definition, reference, band or class is defined here.  The reader is T129's (``tools/l5tw_t129_read.py``, itself on top of ``l5tw_t128_read.load_case``,
``l5tw_t107_read.reread`` and ``l5tw_t69_mesh.s6``), imported and given this task's names through its module globals (``t129_names``, restored on exit), as it does with T128's.
The partner column is T128's own ``result.json`` (``cut_n20`` / ``cut_n30``), never recomputed.  The only numbers of this file are the pre-set's section 3.

WHAT DIFFERS FROM T129, and why T129's functions are not called for it:
(a) the estimator is ``box_skin``: the health gate on ``fluid.log`` is ``box_gate`` (no ``flat_cut`` line; the participant's ``box_skin: <n> of <m> strips read the box`` line(s),
    all equal, ``m`` = the partner's strip count, and its WARNING naming exactly the ``m - n`` fallback strips).  README 4 asks for the counts to be LISTED: a fallback strip that
    brackets 0.6 / 0.8 / 0.95 R does not fail the gate, the W rows it touches are named in the table (that strip read the ring).  ``l5tw_t129_read.cmd_health`` is not called
    (it imports the T129 case tool and asks for the flat_cut line); ``health`` here calls the same functions it calls.
(b) the W rows of these runs are box reads (what fed the BEM).  ``reread`` (compute node, one participant build) reads the flat cut of the SAME mean field with the
    participant of the run's own case re-initialised with ``flat_cut`` (the functions of ``l5tw_t126_read.cmd_post``), after proving that the participant's own estimator
    on that field reproduces the fed csv (G-B0a of ``l5tw_t68_profiles``).  It is listed beside the W rows as a re-read; it is never the row and takes no part in box minus cut.
    ``l5tw_t126_read.cmd_post`` itself is not called: it is hard-wired to the ring runs, the committed cut case and the pre-fix twin.
(c) the prediction block is README 3: D3 nodal a point per mesh (0.2 pp), D1 / D2 nodal an interval, W1 - W3 a value (0.05 deg), F1 and P3 a statement with no HIT rule.
(d) the table is written with one mesh read (``table --case box_n20``): the other mesh shows its partner and "run not finished", the mesh statement is "needs both meshes".
    ``l5tw_t129_read.build_table`` / ``cmd_table`` need both meshes and carry T129's prediction, so the assembly is repeated here with ``l5tw_t129_read.column`` /
    ``mesh_statement`` / ``twin_beside`` and proved equal to T128's by ``--stand-in``.
The twin check ``twin carries the load keys of the run`` of T129 is replaced by ``twin carries the estimator of the run`` (``twin_keys_ok``).

REFUSAL (``table``): a pre-set whose hash moved (exit 3), a failed or missing health read, a failed nodal gate or product check, missing products (exit 6).  Then
``refused.json`` is the only file written: the ``table_inputs`` this call wrote and a table of the same scope left by an earlier call are removed.

``--stand-in`` (DRY VALIDATION ONLY, products under ``B/read_chain_check/``): the finished ``flat_cut`` partner runs of T126 stand in for the box runs, with T126's names and
the flat_cut gate of T129 (``box_gate`` is NOT exercised by it).  Box minus cut must then be zero (1e-9 relative, ``l5tw_t107_read.IDENTITY_RTOL``), with no class change and a
zero twin difference; anything else exits 7.

Exit codes: 0; 3 a pre-set hash moved; 5 aeroelast not imported from --src-root (``reread``); 6 refused; 7 stand-in identity broken.
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import os
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t129_read as R129  # noqa: E402

SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
BASE = REPO / "logs/l5_twoway/t135"
T126 = REPO / "logs/l5_twoway/t126"
T128 = REPO / "logs/l5_twoway/t128"
CLOSING = REPO / "logs/l5_twoway/t92/closing_table.json"
CASES = ("box_n20", "box_n30")
PARTNER = {"box_n20": "cut_n20", "box_n30": "cut_n30"}
RUNS = {
    "box_n20": SCRATCH / "l5_twoway/t135/box_n20-11801338",
    "box_n30": SCRATCH / "l5_twoway/t135/box_n30-11801339",
}
WINDOWS = 6000
LOAD_KEYS = ("deformed_load_direction", "deformed_moment_axis")
#: README 3, "Prediction (box minus cut, coupled)": D3 nodal, pp, per mesh; HIT within the 0.2 pp resolution (``l5tw_t92_pred.D_RESOLUTION_PP``)
PREDICTED_D3_SHIFT_PP = {"box_n20": 1.9, "box_n30": 1.6}
#: README 3: D1 = D2 nodal, box minus cut, pp: "positive, between +0.3 and +1.5 pp" (no point value); HIT inside, edges included
PREDICTED_D12_INTERVAL_PP = (0.3, 1.5)
#: README 3: the fed read of the box runs, deg ("W1 about -0.48, W2 about -1.85, W3 about -3.25"), one value for both meshes; HIT within ``W_LIMIT_DEG``
PREDICTED_W_DEG = {"W1": -0.48, "W2": -1.85, "W3": -3.25}
W_LIMIT_DEG = 0.05
#: README 3, stated without a HIT rule: "P3 up by about +0.02 MN, F1 up by 0.05 - 0.15 m: F1 may leave the 5 % band"
STATED_F1_RANGE_M = (0.05, 0.15)
STATED_P3_ABOUT_MN = 0.02
EXIT_PRESET, EXIT_SRC, EXIT_REFUSED, EXIT_STAND_IN = 3, 5, 6, 7
_BOX_LINE = re.compile(r"BEM twist estimator box_skin: (\d+) of (\d+) strips read the box")
_BOX_WARN = re.compile(r"BEM twist estimator box_skin: strips \[([0-9, ]*)\] have no junction")
NOT_FINISHED = "run not finished"
#: ``--diagnostic`` (user decision 2026-12-27, ``logs/l5_twoway/t135/diagnostic_n30/README.md``): the one case read OUTSIDE the pre-set, and its folder
DIAG_DIR, DIAG_CASE = "diagnostic_n30", "box_n30"
HEALTH_GATE = "health (T61 verdict and drift)"
NOT_A_MESH_STATEMENT = "diagnostic, not a mesh statement of the pre-set"
_WAIVER = re.compile(r"^\s*WAIVER\s+(\S.*)$", re.M)
_WAIVER_KEYS = ("case", "run", "failed_gate", "failed_check", "converged", "converged_minimum", "windows", "non_converged_windows")  # fmt: skip

load, write, sha = R129.load, R129.write, R129.sha


@dataclass(frozen=True)
class Mode(R129.Mode):
    """Where a reading looks: the task itself, or the dry validation on the ``flat_cut`` partners (this task's names for T129's ``Mode``).
    ``diagnostic``: the read of ``DIAG_CASE`` outside the pre-set; the run is the task's, every product goes to ``BASE / DIAG_DIR``."""

    diagnostic: bool = False

    @property
    def base(self) -> Path:
        if self.diagnostic:
            return BASE / DIAG_DIR
        return BASE / "read_chain_check" if self.stand_in else BASE

    @property
    def task(self) -> str:
        return "T126" if self.stand_in else "T135"

    @property
    def logs(self) -> Path:
        return T126 if self.stand_in else BASE

    def name(self, case: str) -> str:
        return PARTNER[case] if self.stand_in else case

    def run(self, case: str) -> Path:
        if not self.stand_in:
            return RUNS[case]
        return Path(load(T128 / "result.json")["runs"][PARTNER[case]])


@contextlib.contextmanager
def t129_names():
    """``l5tw_t129_read`` reading this task's folders, cases, partners and runs (its four module globals, restored on exit)."""
    keys = ("BASE", "CASES", "PARTNER", "RUNS")
    old = {k: getattr(R129, k) for k in keys}
    R129.BASE, R129.CASES, R129.PARTNER, R129.RUNS = BASE, CASES, PARTNER, RUNS
    try:
        yield R129
    finally:
        for k, v in old.items():
            setattr(R129, k, v)


# ---------------------------------------------------------------------------------------- pure
def parse_waiver(text: str) -> dict:
    """The one ``WAIVER key=value ...`` line of the diagnostic README: the failure the diagnostic read accepts, and nothing else."""
    found = _WAIVER.findall(text)
    if len(found) != 1:
        raise ValueError(f"{len(found)} WAIVER lines in the diagnostic README (one expected)")
    kv = dict(tok.split("=", 1) for tok in found[0].split())
    if set(kv) != set(_WAIVER_KEYS):
        raise ValueError(f"WAIVER line keys {sorted(kv)} are not {sorted(_WAIVER_KEYS)}")
    out = {k: kv[k] for k in _WAIVER_KEYS[:4]}
    out |= {k: int(kv[k]) for k in _WAIVER_KEYS[4:7]}
    return out | {"non_converged_windows": [int(x) for x in kv["non_converged_windows"].split(",")]}


def diag_label(w: dict) -> str:
    """The title every diagnostic table carries."""
    return f"DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: {w['converged']} of {w['converged_minimum']} converged windows)"


def failed_health_checks(health: dict, h61: dict) -> list[str]:
    """The checks of the health gate that do not hold (those of ``l5tw_t61_health`` verdict, the drift and the 60 s end of ``cmd_health``)."""
    v = health["t61_verdict"]
    ok = {
        "reached_span": v["reached_span"] is True,
        "converged_ok": v["converged_ok"] is True,
        "ratio": v["ratio"] <= v["ratio_limit"],
        "non_finite": v["non_finite"] == 0,
        "growth_ok": v["growth_ok"] is True,
        "root_search_ok": v["root_search_ok"] is not False,
        "drift_ok": health["drift_ok"] is True,
        "t_end": abs(h61["new"]["t_end"] - 60.0) < 1e-6,
    }
    return [k for k, good in ok.items() if not good]


def waiver_reasons(case: str, gates: dict, h61: dict, w: dict) -> list[str]:
    """Why a failed health read is NOT the failure recorded in the diagnostic README (``w``, ``parse_waiver``); empty = it is exactly that one."""
    run = Path(gates["run"]).name
    if case != w["case"] or case != DIAG_CASE:
        return [f"{case}: the diagnostic read is of {w['case']} alone"]
    if run != w["run"] or Path(h61["new"]["run"]).name != w["run"]:
        return [f"{case}: the health read is of {run}, the diagnostic README records {w['run']}"]
    not_passed = [g["name"] for g in gates["gates"] if not g["pass"]]
    if gates["failed"] != [HEALTH_GATE] or not_passed != [HEALTH_GATE] or w["failed_gate"] != "health":  # fmt: skip
        return [f"{case}: failed gates {sorted(set(gates['failed']) | set(not_passed))}: the diagnostic read accepts '{HEALTH_GATE}' alone"]  # fmt: skip
    health = next(g for g in gates["gates"] if g["name"] == HEALTH_GATE)
    checks = failed_health_checks(health, h61)
    if checks != [w["failed_check"]]:
        return [f"{case}: failed health checks {checks}: the diagnostic read accepts ['{w['failed_check']}'] alone"]  # fmt: skip
    v, its = health["t61_verdict"], h61["new"]["its"]
    seen = {
        "converged": v["converged"],
        "converged_minimum": v["converged_minimum"],
        "windows": its["windows"],
        "non_converged_windows": list(its["non_converged_windows"]),
    }
    if its["converged"] != v["converged"]:
        return [f"{case}: the health verdict and its iteration record disagree on the converged count"]  # fmt: skip
    return [
        f"{case}: {k} is {x}, the diagnostic README records {w[k]}" for k, x in seen.items() if x != w[k]
    ]  # fmt: skip


def box_gate(log: str, r) -> dict:
    """README 4: no ``flat_cut`` line in ``fluid.log``; the participant's ``box_skin`` line(s) with the box and fallback strips, listed (``r``: the strip radii, m)."""
    import l5tw_t126_read as R126

    found = list(_BOX_LINE.finditer(log))
    counts = {(int(m.group(1)), int(m.group(2))) for m in found}
    warns = {
        tuple(int(x) for x in m.group(1).split(",") if x.strip()) for m in _BOX_WARN.finditer(log)
    }
    cut = R126._CUT_LINE.search(log) or R126._CUT_WARN.search(log)
    out = {
        "name": "estimator lines of fluid.log (box_skin)",
        "lines": [m.group(0) for m in found],
        "flat_cut_line": cut.group(0) if cut else None,
        "box_strips": None,
        "n_strips": None,
        "fallback_strips": [],
        "rows_bracketed_by_fallback": [],
    }
    if len(counts) != 1 or len(warns) > 1:
        return out | {"pass": False}
    (box, total) = next(iter(counts))
    fallback = sorted(next(iter(warns))) if warns else []
    ok = cut is None and total == len(r) and total - box == len(fallback)
    bracketed = [w for w, x in R126.ROWS.items() if set(R126.bracket(r, float(x))) & set(fallback)]
    return out | {
        "pass": bool(ok),
        "box_strips": box,
        "n_strips": total,
        "fallback_strips": fallback,
        "rows_bracketed_by_fallback": bracketed if total == len(r) else [],
    }


def _verdict(dev: float, limit: float) -> dict:
    return {
        "measured_minus_predicted": dev,
        "limit": limit,
        "verdict": "HIT" if abs(dev) <= limit else "MISS",
        "miss_size": max(0.0, abs(dev) - limit),
    }


def predict(
    row_id: str, diagnostic: bool, case: str, value: float, shift: float, class_changed: bool
) -> dict | None:
    """README 3 on one cell.  ``value``: the box run's row; ``shift``: box minus cut.  Nodal D rows and W rows carry a verdict; F1 and P3 are listed (the pre-set gives them no HIT rule)."""
    import l5tw_t92_pred as P92

    if diagnostic:
        return None
    if row_id == "D3":
        pred = PREDICTED_D3_SHIFT_PP[case]
        return {"kind": "shift", "predicted": pred, "measured": shift, "unit": "pp"} | _verdict(
            shift - pred, P92.D_RESOLUTION_PP
        )
    if row_id in ("D1", "D2"):
        lo, hi = PREDICTED_D12_INTERVAL_PP
        out = max(lo - shift, shift - hi, 0.0)
        return {
            "kind": "interval",
            "interval": [lo, hi],
            "measured": shift,
            "unit": "pp",
            "verdict": "HIT" if lo <= shift <= hi else "MISS",
            "miss_size": out,
        }
    if row_id in PREDICTED_W_DEG:
        pred = PREDICTED_W_DEG[row_id]
        return {"kind": "value", "predicted": pred, "measured": value, "unit": "deg"} | _verdict(
            value - pred, W_LIMIT_DEG
        )
    if row_id == "F1":
        lo, hi = STATED_F1_RANGE_M
        return {
            "kind": "statement",
            "stated_range": [lo, hi],
            "box_minus_cut": shift,
            "inside_stated_range": bool(lo <= shift <= hi),
            "class_changed": bool(class_changed),
        }
    if row_id == "P3":
        return {"kind": "statement", "stated_about": STATED_P3_ABOUT_MN, "box_minus_cut": shift}
    return None


def reread_cell(rr: dict | None, row_id: str) -> dict:
    """The ``flat_cut`` re-read of the box run's mean field at one W station, or why there is none."""
    if rr is None:
        return {"value": None, "status": "no re-read product"}
    if "status" in rr:
        return {"value": None, "status": rr["status"]}
    if not rr["pass"]:
        return {"value": None, "status": "re-read gates failed"}
    return {"value": rr["flat_cut"][row_id], "status": "re-read"}


def build_table(box: dict, dead_rows: list[dict], rereads: dict) -> list[dict]:
    """The table of README 2.  ``box``: ``{case: {(id, diagnostic): reread row}}`` of the cases READ (one or both); ``dead_rows``: the rows of T128's ``result.json``."""
    out = []
    for d in dead_rows:
        key = (d["id"], bool(d["diagnostic"]))
        e = {k: d[k] for k in ("id", "definition", "diagnostic", "unit", "q0_0R")}
        for case in CASES:
            p = PARTNER[case]
            cut = {
                "value": d["values"][p],
                "rel_pct": d["rel_pct"][p],
                "gap": d["gap"][p],
                "class": d["class"][p],
            }
            cell = {
                "box": None,
                "cut": cut,
                "box_minus_cut": None,
                "class_changed": False,
                "not_finished": True,
                "prediction": None,
            }
            if case in box:
                col = R129.column(box[case][key], cut["class"])
                shift, changed = col["value"] - cut["value"], col["class"] != cut["class"]
                cell |= {
                    "box": col,
                    "box_minus_cut": shift,
                    "class_changed": changed,
                    "not_finished": False,
                    "prediction": predict(d["id"], key[1], case, col["value"], shift, changed),
                }
            if d["id"].startswith("W"):
                cell["flat_cut_reread"] = reread_cell(rereads.get(case), d["id"])
            e["N" + case[-2:]] = cell
        both = all(e[n]["box"] is not None for n in ("N20", "N30"))
        v20, v30 = (e[n]["box"]["value"] if both else None for n in ("N20", "N30"))
        e["mesh"] = {
            "box": R129.mesh_statement(d["id"], v20, v30, d["q0_0R"]) if both else None,
            "cut": d["mesh"]["cut"],
        }
        out.append(e)
    return out


def _tag(r: dict) -> str:
    return f"{r['id']}{' diag' if r['diagnostic'] else ''}"


def summary(rows: list[dict]) -> dict:
    """What README 3 asks to be said: HIT / MISS of every predicted cell read, the listed statements (F1, P3) and the rows whose class changed."""
    cells = [
        (r, n, r[n]["prediction"])
        for r in rows
        for n in ("N20", "N30")
        if r[n]["prediction"] is not None
    ]
    name = lambda r, n: f"{r['id']}{' nodal' if r['id'].startswith('D') else ''} {n}"  # noqa: E731
    pred = {name(r, n): p for r, n, p in cells if p["kind"] != "statement"}
    changed = [
        f"{_tag(r)} {n}: {r[n]['cut']['class']} -> {r[n]['box']['class']}"
        for r in rows
        for n in ("N20", "N30")
        if r[n]["class_changed"]
    ]
    return {
        "meshes_read": [n for n in ("N20", "N30") if any(r[n]["box"] is not None for r in rows)],
        "prediction": pred,
        "all_hit": bool(pred) and all(p["verdict"] == "HIT" for p in pred.values()),
        "statements": {name(r, n): p for r, n, p in cells if p["kind"] == "statement"},
        "class_changes": changed,
    }


def twin_keys_ok(twin: dict, stand_in: bool) -> bool:
    """The rigid twin was built with the estimator of the run (``flat_cut`` for a stand-in partner) and with the dead load."""
    cfg = twin["bem_cfg"]
    want = "flat_cut" if stand_in else "box_skin"
    return cfg.get("twist_estimator") == want and not any(bool(cfg.get(k)) for k in LOAD_KEYS)


def stand_in_identity(rows: list[dict], twins: dict, rtol: float) -> dict:
    """Dry validation: with the ``flat_cut`` partners standing in, every mesh read must equal T128's own table (``rtol`` relative, classes and S6 exactly)."""
    bad, worst = [], 0.0

    def far(x: float, y: float) -> bool:
        nonlocal worst
        d = abs(x - y) / max(abs(y), 1e-300) if x != y else 0.0
        worst = max(worst, d)
        return d > rtol

    for r in rows:
        for n in ("N20", "N30"):
            f, x = r[n]["box"], r[n]["cut"]
            if f is None:
                continue
            if any(far(f[k], x[k]) for k in ("value", "rel_pct", "gap")):
                bad.append(f"{_tag(r)} {n}: box column differs from T128's")
            if f["class"] != x["class"] or r[n]["class_changed"]:
                bad.append(f"{_tag(r)} {n}: class differs from T128's")
        mf, md = r["mesh"]["box"], r["mesh"]["cut"]
        if mf is None:
            continue
        scale = max(abs(r[n]["cut"]["value"]) for n in ("N20", "N30"))
        if set(mf) != set(md) or any(mf[k] != md[k] for k in ("s6_inside", "s6_unit")):
            bad.append(f"{_tag(r)}: mesh statement differs from T128's")
        elif abs(mf["d_mesh"] - md["d_mesh"]) > rtol * scale:
            bad.append(f"{_tag(r)}: d_mesh differs from T128's")
    for n, t in twins.items():
        d = t["difference"]
        rel = [abs(v) for k in ("ccblade_rel", "nodal_rel") for v in d[k].values()]
        worst = max([worst, *rel])
        zero = d["r_m_max_abs"] <= rtol and d["twist_ref_deg_max_abs"] <= rtol and max(rel) <= rtol
        if not zero or t["bem_cfg_keys_that_differ"]:
            bad.append(f"twin {n}: differs from T128's")
    return {"broken": bad, "max_relative_difference": worst, "rtol": rtol}


def reread_gates(
    node_dist: float,
    tol: float,
    twin_ref_diff: float,
    r,
    fed_strips,
    own_strips,
    fed_at: dict,
    own_at: dict,
    scale_equal: bool,
    unique: bool = True,
) -> dict:
    """Gates of the re-read: the field's nodes are the participant's, the participant's abscissa and twist datum are the twin's, and its OWN estimator on the mean
    field reproduces the fed csv (G-B0a of ``l5tw_t68_profiles``: 0.005 deg at the stations, 0.02 deg over the strips r/R >= 0.5)."""
    import l5tw_t5_core as C5
    import l5tw_t68_profiles as P68

    outer = [abs(a - b) for x, a, b in zip(r, own_strips, fed_strips, strict=True) if x >= 0.5 * C5.R_ROTOR]  # fmt: skip
    closure = {
        "reread_minus_csv_station": max(abs(own_at[w] - fed_at[w]) for w in fed_at),
        "max_abs_reread_minus_csv_strips_ge_0.5R": max(outer),
    }
    gates = {
        "nodes": {
            "pass": bool(node_dist <= tol and unique),
            "max_distance_m": node_dist,
            "tolerance_m": tol,
            "one_to_one": bool(unique),
        },
        "rigid twin": {
            "pass": bool(twin_ref_diff <= 1e-9 and scale_equal),
            "max_difference": twin_ref_diff,
        },
        "G-B0a (own estimator on the mean field = fed csv)": P68.gate_b0a(closure),
    }
    return {"gates": gates, "pass": all(g["pass"] for g in gates.values())}


def _g(x: float | None, spec: str = "+.5g") -> str:
    return "-" if x is None else format(x, spec)


def _health_lines(doc: dict) -> list[str]:
    L = [
        "## Runs and health gates (checked before any row)",
        "",
        "| case | run | flat_cut partner | failed gates | strips reading the box | fallback strips (read the ring) | W stations a fallback strip brackets | root-search failures |",
        "|" + "---|" * 8,
    ]
    for c in CASES:
        h = doc["health"].get(c)
        if c not in doc["cases"] or h is None:
            L.append(f"| {c} | {NOT_FINISHED} | {PARTNER[c]} | | | | | |")
            continue
        b = h.get("box_gate")
        box = (
            ["flat_cut run (stand-in)", str(h["partner_fallback_strips"]), "not applicable"]
            if b is None
            else [
                f"{b['box_strips']} of {b['n_strips']}",
                str(b["fallback_strips"]),
                ", ".join(b["rows_bracketed_by_fallback"]) or "none",
            ]
        )
        L.append(
            f"| {c} | {h['run']} | {h['partner_run']} | {'; '.join(h['failed']) or 'none'} | "
            + " | ".join(box)
            + f" | {h['root_failures']} |"
        )
    return L


def _row_lines(doc: dict, n: str) -> list[str]:
    L = [
        "",
        f"## {n}",
        "",
        "| row (unit) | 0R | box | gap | class | cut (T128) | gap | class | box - cut | class changed |",
        "|" + "---|" * 10,
    ]
    for r in doc["rows"]:
        c, d = r[n], r["id"].startswith("D")
        tag = " diag, CCBlade" if r["diagnostic"] else " nodal" if d else ""
        f, x = c["box"], c["cut"]
        mine = (
            [NOT_FINISHED, "", ""]
            if f is None
            else [_g(f["value"]), _g(f["gap"], "+.4g"), f["class"]]
        )
        end = ["", ""] if f is None else [_g(c["box_minus_cut"], "+.4g"), "YES" if c["class_changed"] else "no"]  # fmt: skip
        cells = [f"{r['id']}{tag} ({r['unit']})", _g(r["q0_0R"]), *mine]
        cells += [_g(x["value"]), _g(x["gap"], "+.4g"), x["class"], *end]
        L.append("| " + " | ".join(cells) + " |")
    return L


def _w_lines(doc: dict) -> list[str]:
    L = [
        "",
        "## W rows: the fed read (the row) beside the `flat_cut` RE-READ of the same mean field (a re-read, not a row)",
        "",
        "| row, mesh | fed read of the box run (row) | flat_cut re-read of the box run's mean field | status of the re-read | fed read of the flat_cut partner (T128) |",
        "|---|---|---|---|---|",
    ]
    for r in doc["rows"]:
        for n in ("N20", "N30"):
            c = r[n]
            if "flat_cut_reread" not in c:
                continue
            rr = c["flat_cut_reread"]
            fed = NOT_FINISHED if c["box"] is None else _g(c["box"]["value"])
            L.append(
                f"| {r['id']} {n} | {fed} | {_g(rr['value'])} | {rr['status']} | {_g(c['cut']['value'])} |"
            )
    return L


def _mesh_lines(doc: dict) -> list[str]:
    L = [
        "",
        "## Mesh statement (as T128: d_mesh = abs(N30 - N20); S6 = 1 % on values, 0.2 pp on deltas)",
        "",
    ]
    if any(r["mesh"]["box"] is None for r in doc["rows"]):
        return L + [
            f"Needs both meshes: one {NOT_FINISHED}. Nothing is said of the mesh dependence of the box column."
        ]
    L += ["| row | box d_mesh (share) | S6 | cut d_mesh (share) | S6 |", "|---|---|---|---|---|"]
    for r in doc["rows"]:
        cells = []
        for m in (r["mesh"]["box"], r["mesh"]["cut"]):
            share = (
                f"{m['fraction_of_0p2pp']:.2f} of 0.2 pp"
                if "fraction_of_0p2pp" in m
                else f"{100 * m['fraction_of_5pct_band']:.2g} % of band"
            )
            cells += [f"{m['d_mesh']:.2g} ({share})", "inside" if m["s6_inside"] else "OUTSIDE"]
        L.append(f"| {_tag(r)} | " + " | ".join(cells) + " |")
    return L


def _prediction_lines(doc: dict) -> list[str]:
    s = doc["summary"]
    L = [
        "",
        "## Prediction of the pre-set (section 3), written before the runs",
        "",
        (
            "D3 nodal: box minus cut against the point +1.9 / +1.6 pp (N20 / N30), HIT within 0.2 pp. D1, D2 nodal: box minus cut inside +0.3 to +1.5 pp. "
            "W1 - W3: the fed read against -0.48 / -1.85 / -3.25 deg, HIT within 0.05 deg."
        ),
        "",
        "| cell | predicted | measured | measured - predicted | beyond the HIT limit by | verdict |",
        "|---|---|---|---|---|---|",
    ]
    for k, p in s["prediction"].items():
        pred = (
            f"{p['interval'][0]:+.2f} to {p['interval'][1]:+.2f} {p['unit']} (shift)"
            if p["kind"] == "interval"
            else f"{p['predicted']:+.2f} {p['unit']} ({p['kind']})"
        )
        dev = p.get("measured_minus_predicted")
        cells = [k, pred, f"{p['measured']:+.4f}", "interval" if dev is None else f"{dev:+.4f}"]
        L.append("| " + " | ".join([*cells, f"{p['miss_size']:.4f}", p["verdict"]]) + " |")
    if not s["prediction"]:
        L.append(f"| none: {NOT_FINISHED} | | | | | |")
    L += ["", "Stated in the pre-set without a HIT rule (listed, no verdict):", ""]
    for k, p in s["statements"].items():
        if "stated_range" in p:
            lo, hi = p["stated_range"]
            L.append(
                f'- {k}: stated up by {lo} - {hi} m and "may leave the 5 % band"; measured box - cut {p["box_minus_cut"]:+.4f} m '
                f"({'inside' if p['inside_stated_range'] else 'outside'} the stated range); class changed: {'YES' if p['class_changed'] else 'no'}."
            )
        else:
            L.append(
                f"- {k}: stated up by about {p['stated_about']:+.2f} MN; measured box - cut {p['box_minus_cut']:+.4f} MN."
            )
    L += [
        "",
        "Class changes against the flat_cut partner on the same mesh: "
        + ("; ".join(s["class_changes"]) or "none")
        + ". A MISS is reported with its size; its cause is NOT SHOWN unless a measurement shows it.",
    ]
    return L


def render(doc: dict) -> str:
    L = [f"# {doc['title']}", ""]
    if doc["stand_in"]:
        L += [
            "**DRY VALIDATION: the flat_cut partner runs of T126 stand in for the box runs. No number here is a T135 result.**",
            "",
        ]
    L += [
        (
            "Rows, references (OpenFAST BeamDyn style 0R), bands and classes: T128's, unchanged. Box column: the coupled runs whose BEM is fed by `twist_estimator: box_skin` "
            "over the whole span; their W rows are the read that fed the BEM (a box read; a fallback strip reads the ring). Cut column: `logs/l5_twoway/t128/result.json`, the "
            "`flat_cut` partner that differs by the one estimator line. Two meshes are a difference, not a convergence proof; a row nearer to OpenFAST is not thereby more correct."
        ),
        "",
    ]
    L += _health_lines(doc)
    for n in ("N20", "N30"):
        L += _row_lines(doc, n)
    L += _w_lines(doc) + _mesh_lines(doc) + _prediction_lines(doc)
    L += [
        "",
        "## Rigid twins: this task's (the run's own `case/fluid.yaml`) beside T128's (expected equal: the estimator does not act on a rigid blade)",
        "",
        "| mesh | quantity | this task | T128 | relative difference |",
        "|---|---|---|---|---|",
    ]
    for n in ("N20", "N30"):
        t = doc["twins"].get(n)
        if t is None:
            L.append(f"| {n} | {NOT_FINISHED} | | | |")
            continue
        for k, (a, b, rel) in t["values"].items():
            L.append(f"| {n} | {k} | {a:.9g} | {b:.9g} | {rel:+.3e} |")
        d = t["difference"]
        L.append(
            f"| {n} | bem keys that differ | {t['bem_cfg_keys_that_differ'] or 'none'} | | r max abs {d['r_m_max_abs']:.3g} m, reference twist max abs {d['twist_ref_deg_max_abs']:.3g} deg |"
        )
    return "\n".join(L) + "\n"


# --------------------------------------------------------------------------------------- steps
def presets_moved(diagnostic: bool = False) -> list[str]:
    """The pre-sets whose hash moved (this task's rev1 line; T128's, whose table is the cut column; with ``diagnostic`` the diagnostic README too)."""
    import l5tw_t126_read as R126
    import l5tw_t128_read as R128

    bad = [] if R126.preset_ok(BASE) else ["logs/l5_twoway/t135/README.md (rev1)"]
    bad += [] if R128.preset_ok() else ["logs/l5_twoway/t128/README.md"]
    if diagnostic:
        try:
            same = R126.preset_ok(BASE / DIAG_DIR)
        except OSError:
            same = False
        bad += [] if same else [f"logs/l5_twoway/t135/{DIAG_DIR}/README.md (rev1, or absent)"]
    return bad


def diagnostic_health_of(case: str) -> tuple[dict | None, list[str]]:
    """The health read made UNDER THE PRE-SET (``BASE/<case>/gates.json``, read, never rewritten), accepted only when its failure is exactly the one of the
    diagnostic README.  Accepted: a copy with ``failed`` emptied (the loaders refuse a non-empty one), the pre-set's list kept as ``failed_under_preset``."""
    path = BASE / case / "gates.json"
    if case != DIAG_CASE:
        return None, [f"{case}: the diagnostic read is of {DIAG_CASE} alone"]
    if not path.exists():
        return None, [f"{case}: no health read ({path})"]
    g = load(path)
    why = []
    if g.get("stand_in") or Path(g["run"]) != RUNS[case].resolve():
        why.append(f"{case}: the health read is of {g['run']} (stand-in {g.get('stand_in')})")
    if not g.get("opened"):
        why.append(f"{case}: the run was not opened by the health read")
    if g.get("preset_rev1_sha256") != sha(BASE / "README.md"):
        why.append(f"{case}: the health read was made under another pre-set")
    try:
        w = parse_waiver((BASE / DIAG_DIR / "README.md").read_text())
        why += waiver_reasons(case, g, load(BASE / case / "health_t61.json"), w)
    except (OSError, ValueError, KeyError, StopIteration) as exc:
        return g, [*why, f"{case}: the diagnostic waiver cannot be checked: {exc!r}"]
    if why:
        return g, why
    waived = {"failed": [], "failed_under_preset": g["failed"], "diagnostic_waiver": w}
    return g | waived | {"diagnostic_label": diag_label(w)}, []


def health_of(case: str, mode: Mode) -> tuple[dict | None, list[str]]:
    """``l5tw_t129_read.health_of`` with this task's names: ``(gates.json, reasons it may not be read)``; the only door to a run's products."""
    if mode.diagnostic:
        return diagnostic_health_of(case)
    with t129_names() as r129:
        return r129.health_of(case, mode)


def mode_of(a) -> Mode:
    return Mode(a.stand_in, bool(getattr(a, "diagnostic", False)))


def cmd_diag_health(a) -> int:
    """``health --diagnostic``: no health read is made or changed; the pre-set's one is checked against the diagnostic README and the answer recorded."""
    moved = presets_moved(True)
    if moved:
        print("\n".join(f"pre-set hash moved: {p}" for p in moved))
        return EXIT_PRESET
    g, why = diagnostic_health_of(a.case)
    if a.case == DIAG_CASE:
        rec = {
            "case": a.case,
            "accepted": not why,
            "refused": why,
            "waiver": (g or {}).get("diagnostic_waiver"),
            "failed_under_preset": (g or {}).get("failed_under_preset"),
            "health_read": str(BASE / a.case / "gates.json"),
            "health_read_sha256": sha(BASE / a.case / "gates.json") if g else None,
            "diagnostic_readme_sha256": sha(BASE / DIAG_DIR / "README.md"),
        }
        write(BASE / DIAG_DIR / a.case / "waiver.json", rec)
    if why:
        print("NOT READ, not even as a diagnostic:\n" + "\n".join(why))
        return EXIT_REFUSED
    print(f"{a.case}: {g['diagnostic_label']}: accepted for a diagnostic read; under the pre-set it stays NOT READABLE {g['failed_under_preset']}")  # fmt: skip
    return 0


def refuse(base: Path, why: list[str], checks: dict | None = None, stale: tuple = ()) -> int:
    """Write ``refused.json`` and nothing else: the tables of the same scope left by an earlier call are removed."""
    for p in stale:
        Path(p).unlink(missing_ok=True)
    write(base / "refused.json", {"refused": why, "checks": checks or {}})
    print("NOT READ, no table is written:\n" + "\n".join(why))
    return EXIT_PRESET if why[0].startswith("pre-set hash moved") else EXIT_REFUSED


def cmd_health(a) -> int:
    import l5tw_t5f_core as F5
    import l5tw_t61_health as H61
    import l5tw_t107_read as T107
    import l5tw_t126_cases as C126
    import l5tw_t126_read as R126
    import l5tw_t135_cases as C135

    if getattr(a, "diagnostic", False):
        return cmd_diag_health(a)
    mode = Mode(a.stand_in)
    moved = presets_moved()
    if moved:
        return refuse(mode.base, [f"pre-set hash moved: {p}" for p in moved])
    cases_mod = C126 if mode.stand_in else C135
    run, out, name = mode.run(a.case).resolve(), mode.base / a.case, mode.name(a.case)
    partner = load(T126 / PARTNER[a.case] / "gates.json")
    text = lambda p: p.read_text(errors="replace") if p.exists() else ""  # noqa: E731
    logs = sorted(mode.logs.glob(f"run-*-{run.name.rsplit('-', 1)[-1]}.out"))
    expected = mode.logs / f"expected_case_diff_{name}.txt"
    try:
        same_case = cases_mod.check(cases_mod.REF_CASE, run / "case", expected.read_text())
    except OSError:
        same_case = False
    slurm = text(logs[0]) if len(logs) == 1 else ""
    gates = [T107.job_state(run)]
    gates += R129.log_gates(slurm, text(run / "proof.out"), same_case, name, mode.task)
    doc = {
        "case": a.case,
        "stand_in": mode.stand_in,
        "task": mode.task,
        "estimator": "flat_cut" if mode.stand_in else "box_skin",
        "run": str(run),
        "partner": PARTNER[a.case],
        "partner_run": partner["run"],
        "ref": str(R126.REF_RUN),
        "log": [str(p) for p in logs],
        "preset_rev1_sha256": sha(BASE / "README.md"),
    }
    opened = all(g["pass"] for g in gates)
    if opened:  # nothing of a run in flight, or of one that did not complete, is opened
        out.mkdir(parents=True, exist_ok=True)
        with contextlib.redirect_stdout(io.StringIO()):
            H61.main(
                ["--run", str(run), "--ref", str(R126.REF_RUN), "--windows", str(WINDOWS)]
                + ["--out", str(out / "health_t61.json")]
            )
        cmd = [sys.executable, "-I", str(REPO / "logs/l5_twoway/t22/health.py")]
        cmd += [f"ref={R126.REF_RUN}", f"head={run}", "--json", str(out / "health_t22.json")]
        subprocess.run(cmd, capture_output=True, text=True, check=True)
        h61, h22 = load(out / "health_t61.json"), load(out / "health_t22.json")["head"]
        root = T107.root_failure_status(run)
        health = T107.health_verdict(h61, h22, root)
        health["name"] = "health (T61 verdict and drift)"
        health["pass"] = bool(health["pass"] and abs(h61["new"]["t_end"] - 60.0) < 1e-6)
        fluid = text(run / "fluid.log")
        r = partner["strip_r_m"]
        est = (
            R129.fallback_gate(R126.estimator_gate(fluid, "flat_cut", r), partner)
            if mode.stand_in
            else box_gate(fluid, r)
        )
        gates += [
            health,
            {
                "name": "root-search failures recorded and observable",
                "pass": not root["unknown"],
                "status": root["status"],
            },
            est,
        ]
        try:
            mesh = list(F5.coupling_mesh(fluid))
        except ValueError:
            mesh = None
        doc |= {
            "coupling_mesh": mesh,
            "box_gate": None if mode.stand_in else est,
            "fallback_strips": est["fallback_strips"],
            "partner_fallback_strips": partner["fallback_strips"],
            "root_failures": root["status"],
        }
    failed = [g["name"] for g in gates if not g["pass"]]
    write(out / "gates.json", doc | {"opened": opened, "gates": gates, "failed": failed})
    for g in gates:
        state = f" [{g['state']}]" if "state" in g else ""
        print(("PASS " if g["pass"] else "FAIL ") + g["name"] + state)
    if opened and not mode.stand_in:
        print(
            f"box_skin: {est['box_strips']} of {est['n_strips']} strips read the box; fallback strips {est['fallback_strips']} read the ring; "
            f"W stations bracketed by a fallback strip: {est['rows_bracketed_by_fallback'] or 'none'}"
        )
    if not opened:
        print(f"{a.case}: the run was NOT opened (job, log, proof or case gate failed)")
    verdict = "READABLE" if not failed else "NOT READABLE, none of its rows is read"
    print(f"{a.case} ({mode.task} names): {verdict}")
    return EXIT_REFUSED if failed else 0


def cmd_ready(a) -> int:
    mode = mode_of(a)
    why = [f"pre-set hash moved: {p}" for p in presets_moved(mode.diagnostic)]
    for c in a.case:
        why += health_of(c, mode)[1]
    print("\n".join(why) if why else f"READY ({mode.task} names): " + " ".join(a.case))
    return (EXIT_PRESET if why[0].startswith("pre-set") else EXIT_REFUSED) if why else 0


def load_box(case: str, gates: dict, mode: Mode) -> tuple[list[dict], dict, dict]:
    """``(rows, checks, twin)`` of one box run through T129's loader (T128's ``load_case`` behind it), with the twin check of this task."""
    with t129_names() as r129:
        rows, checks, twin = r129.load_follower(case, gates, mode)
    checks.pop("twin carries the load keys of the run", None)
    checks["twin carries the estimator of the run"] = twin_keys_ok(twin, mode.stand_in)
    return rows, checks, twin


def cmd_reread(a) -> int:
    """Compute node: the ``flat_cut`` read of the run's mean field (README 2), after closing the participant's own estimator on that field against the fed csv."""
    import copy

    import aeroelast
    import numpy as np
    from scipy.spatial import cKDTree

    from aeroelast.solvers.bem import fsi_participant as fp
    from aeroelast.solvers.bem import section_contour as sc

    files = [aeroelast.__file__, fp.__file__, sc.__file__]
    print("IMPORT PROOF", *files, flush=True)
    if not all(Path(f).resolve().is_relative_to(a.src_root.resolve()) for f in files):
        return EXIT_SRC
    import l5tw_t5_core as C5
    import l5tw_t5_report as R5
    import l5tw_t5f_core as F5
    import l5tw_t118_read as T118
    import l5tw_t126_read as R126

    mode = mode_of(a)
    gates, why = health_of(a.case, mode)
    why = [f"pre-set hash moved: {p}" for p in presets_moved(mode.diagnostic)] + why
    if why:
        print("NOT READ:\n" + "\n".join(why))
        return EXIT_REFUSED
    run = Path(gates["run"])
    twin = load(mode.base / f"rigid_n{a.case[-2:]}.json")
    fed = R5.run_means(run, twin)["twist"]
    times = F5.snapshot_times(60.0, 2.0)
    field = F5.snapshot_mean_fields(run, times)
    part, _cfg, _mesh = T118.build_participant(run / "case/fluid.yaml")
    own_estimator = fp.twist_estimator_mode(part._bem_cfg)
    dist, j = cKDTree(field["X"]).query(part._ref_coords)
    U = field["U"][j]
    table = part._section_kinematics_table(U)
    deg = lambda v: float("nan") if v is None else float(np.degrees(v))  # noqa: E731
    ks = range(len(part._ref_r))
    part.last_box_skin_runtime_fallbacks = 0
    own = np.array([deg(part._strip_rotation(U, k, table)) for k in ks])
    runtime_fallbacks = int(part.last_box_skin_runtime_fallbacks)
    rings = [np.asarray(part._strip_ring_indices[k]) for k in ks]
    ring = np.array([deg(part._section_rotation(U, idx, table)) for idx in rings])
    # the same participant (mesh, strips, reference frame) reading the flat cut: its estimator state rebuilt by its own initialiser
    cutter = copy.copy(part)
    cutter._bem_cfg = dict(part._bem_cfg, twist_estimator=fp.TWIST_ESTIMATOR_FLAT_CUT)
    cutter._init_twist_estimator()
    cut = np.array([deg(cutter._strip_rotation(U, k, table)) for k in ks])
    r = np.asarray(twin["r_m"], float)
    at = lambda prof: {w: C5.at_rR(r, prof, float(x)) for w, x in R126.ROWS.items()}  # noqa: E731
    fed_at = {w: fed["at_rR"][x] for w, x in R126.ROWS.items()}
    ref_diff = max(
        float(np.abs(np.asarray(part._ref_r) - r).max()),
        float(np.abs(np.degrees(part._ref_twist) - np.asarray(twin["twist_ref_deg"])).max()),
    )
    scale_equal = float(twin["twist_mesh_to_bem"]) == float(part._twist_mesh_to_bem)
    verdict = reread_gates(
        float(dist.max()), a.tol, ref_diff, r, fed["elastic_deg"], own, fed_at, at(own),
        scale_equal, unique=len(np.unique(j)) == len(j),
    )  # fmt: skip
    if (
        own_estimator == fp.TWIST_ESTIMATOR_FLAT_CUT
    ):  # stand-in: the rebuilt flat cut must be the constructed one
        d = float(np.nanmax(np.abs(cut - own)))
        g = {"pass": bool(d <= 1e-12 and not np.isnan(cut).any()), "max_abs_deg": d}
        verdict["gates"]["re-initialised flat_cut = the constructed one"] = g
        verdict["pass"] = bool(verdict["pass"] and g["pass"])
    doc = {
        "case": a.case,
        "stand_in": mode.stand_in,
        "run": str(run),
        "times": times,
        "imports": files,
        "participant": str(run / "case/fluid.yaml"),
        "own_estimator": own_estimator,
        "flat_cut_is": "a RE-READ of the mean field by a participant re-initialised with flat_cut; not what fed the BEM unless own_estimator is flat_cut",
        **verdict,
        "fed": fed_at,
        "own": at(own),
        "flat_cut": at(cut),
        "ring": at(ring),
        "own_fallback_strips": list(part.box_skin_fallback_strips or part.flat_cut_fallback_strips),
        "own_runtime_fallbacks": runtime_fallbacks,
        "flat_cut_fallback_strips": list(cutter.flat_cut_fallback_strips),
        "strip_r_m": r.tolist(),
        "strip_fed_deg": [float(x) for x in fed["elastic_deg"]],
        "strip_own_deg": own.tolist(),
        "strip_flat_cut_deg": cut.tolist(),
        "strip_ring_deg": ring.tolist(),
    }
    if mode.diagnostic:
        doc["diagnostic"] = gates["diagnostic_label"]
    write(mode.base / a.case / "reread.json", doc)
    keys = ("own_estimator", "gates", "pass", "fed", "own", "flat_cut", "ring")
    print(json.dumps({k: doc[k] for k in keys}, indent=1, default=float))
    return 0 if doc["pass"] else EXIT_REFUSED


def load_reread(base: Path, case: str, gates: dict, mode: Mode) -> dict | None:
    """The product of ``reread`` of one case, or a status saying why it is not listed."""
    path = base / case / "reread.json"
    if not path.exists():
        return None
    rr = load(path)
    of_run = Path(rr["run"]) == Path(gates["run"]) and rr.get("case") == case
    if not of_run or bool(rr.get("stand_in")) != mode.stand_in:
        return {"status": "the re-read product is of another run: not listed"}
    return rr


def cmd_table(a) -> int:
    import l5tw_t107_read as T107

    if getattr(a, "diagnostic", False):
        return cmd_diag_table(a)
    mode = Mode(a.stand_in)
    base = mode.base
    cases = tuple(c for c in CASES if c in a.case)
    scope = "" if cases == CASES else "_" + "_".join(cases)
    products = (base / f"result{scope}.json", base / f"table{scope}.md")
    moved = presets_moved()
    if moved:
        return refuse(base, [f"pre-set hash moved: {p}" for p in moved], stale=products)
    health, why = {}, []
    for c in cases:
        health[c], w = health_of(c, mode)
        why += w
    dead_doc = load(T128 / "result.json")
    if dead_doc["failed_checks"] or dead_doc["preset_sha256"] != sha(T128 / "README.md"):
        why.append("T128's result.json carries failed checks or another pre-set")
    if any(
        Path(dead_doc["runs"][PARTNER[c]]).name
        != Path(load(T126 / PARTNER[c] / "gates.json")["run"]).name
        for c in cases
    ):
        why.append("T128's result.json is not of the partner runs")
    box, checks, twins, rereads = {}, {}, {}, {}
    if not why:
        closing = load(CLOSING)
        for c in cases:
            try:
                rows, checks[c], twin = load_box(c, health[c], mode)
            except OSError as exc:
                why.append(f"{c}: products of the reading steps not found: {exc}")
                continue
            box[c] = {(r["id"], r["diagnostic"]): r for r in T107.reread(rows, closing)}
            twins["N" + c[-2:]] = R129.twin_beside(twin, load(T128 / f"rigid_n{c[-2:]}.json"))
            rereads[c] = load_reread(base, c, health[c], mode)
        why += [
            f"{c}: check failed: {k}" for c, d in checks.items() for k, ok in d.items() if not ok
        ]
    if why:
        for c in cases:  # what this call wrote for T128's loader
            d = base / "table_inputs" / c
            (d / "gates.json").unlink(missing_ok=True)
            for folder in (d, d.parent):
                with contextlib.suppress(OSError):
                    folder.rmdir()
        return refuse(base, why, checks, stale=products)
    (base / "refused.json").unlink(missing_ok=True)
    rows = build_table(box, dead_doc["rows"], {c: r for c, r in rereads.items() if r})
    title = "L5 T135: BEM fed by the box_skin read beside the accepted flat_cut table (T128)"
    title += ", N20 and N30" if cases == CASES else f", {' '.join(cases)} only (the other {NOT_FINISHED})"  # fmt: skip
    keep = ("run", "partner_run", "failed", "box_gate", "partner_fallback_strips", "root_failures")
    doc = {
        "title": ("DRY VALIDATION, NOT T135 RESULTS. " if mode.stand_in else "") + title,
        "stand_in": mode.stand_in,
        "cases": list(cases),
        "preset_rev1_sha256": sha(BASE / "README.md"),
        "cut_table": {
            "file": "logs/l5_twoway/t128/result.json",
            "sha256": sha(T128 / "result.json"),
        },  # fmt: skip
        "runs": {c: health[c]["run"] for c in cases},
        "partners": {c: dead_doc["runs"][PARTNER[c]] for c in cases},
        "health": {c: {k: h.get(k) for k in keep} for c, h in health.items()},
        "checks": checks,
        "rows": rows,
        "summary": summary(rows),
        "twins": twins,
        "twins_equal_to_T128": {
            n: all(abs(rel) <= T107.IDENTITY_RTOL for _a, _b, rel in t["values"].values())
            for n, t in twins.items()
        },
        "rereads": {
            c: None
            if r is None
            else {
                k: r.get(k)
                for k in (
                    "status",
                    "pass",
                    "gates",
                    "own_estimator",
                    "fed",
                    "own",
                    "flat_cut",
                    "ring",
                    "own_fallback_strips",
                    "own_runtime_fallbacks",
                    "flat_cut_fallback_strips",
                )
            }
            for c, r in rereads.items()
        },  # fmt: skip
    }
    ident = stand_in_identity(rows, twins, T107.IDENTITY_RTOL) if mode.stand_in else None
    doc["stand_in_identity"] = ident
    write(products[0], doc)
    text = render(doc)
    products[1].write_text(text)
    print(text)
    for n, same in doc["twins_equal_to_T128"].items():
        print(f"rigid twin {n} equal to T128's (1e-9 relative): {same}")
    if ident:
        print(
            f"stand-in identity: max relative difference from T128's table {ident['max_relative_difference']:.3g} (limit {ident['rtol']:g})"
        )
        if ident["broken"]:
            print("STAND-IN IDENTITY BROKEN:\n" + "\n".join(ident["broken"]))
            return EXIT_STAND_IN
    return 0


# --------------------------------------------------------------------------------------- the diagnostic table (outside the pre-set)
_VERDICT_KEYS = ("verdict", "miss_size", "limit", "inside_stated_range", "class_changed")


def fed_twist_tip(rr: dict | None, fallback: list[int], from_rR: float = 0.9) -> dict:
    """The fed elastic twist per strip from ``from_rR`` to the tip (the csv the BEM read, mean of the last revolution), which estimator each strip read, and
    the ``flat_cut`` / ring reads of the same mean field beside it (from the re-read product; without it: a status)."""
    import l5tw_t5_core as C5

    if rr is None or "status" in rr or "strip_fed_deg" not in rr:
        return {"status": (rr or {}).get("status", "no re-read product"), "strips": []}
    out, prev = [], None
    for k, (r, fed) in enumerate(zip(rr["strip_r_m"], rr["strip_fed_deg"], strict=True)):
        if r >= from_rR * C5.R_ROTOR:
            out.append(
                {
                    "strip": k,
                    "r_m": r,
                    "r_R": r / C5.R_ROTOR,
                    "reads": "ring (fallback)" if k in fallback else "box",
                    "fed_deg": fed,
                    "step_from_previous_deg": None if prev is None else fed - prev,
                    "flat_cut_reread_deg": rr["strip_flat_cut_deg"][k],
                    "ring_read_deg": rr["strip_ring_deg"][k],
                }
            )
            prev = fed
    steps = [s["step_from_previous_deg"] for s in out[1:]]
    flips = sum(1 for a, b in zip(steps, steps[1:], strict=False) if a * b < 0)
    return {"status": "re-read gates passed" if rr["pass"] else "re-read gates FAILED", "strips": out,
            "sign_changes_of_the_step": flips, "from_rR": from_rR}  # fmt: skip


def diag_rows(rows: list[dict], n20_doc: dict | None) -> list[dict]:
    """The rows of ``build_table`` for the diagnostic: the pre-set's verdicts removed (its figures kept beside the measurement), N30 minus N20 as information."""
    n20 = {}
    if n20_doc is not None and not n20_doc.get("stand_in"):
        n20 = {(r["id"], bool(r["diagnostic"])): r["N20"]["box"] for r in n20_doc["rows"]}
    for r in rows:
        c = r["N30"]
        p, c["prediction"] = c["prediction"], None
        c["preset_figure"] = None if p is None else {k: v for k, v in p.items() if k not in _VERDICT_KEYS}  # fmt: skip
        b20 = n20.get((r["id"], bool(r["diagnostic"])))
        r["mesh"]["box"] = None
        if b20 is None:
            r["n30_minus_n20"] = {"label": NOT_A_MESH_STATEMENT, "n20": None, "difference": None}
            continue
        v20, v30 = b20["value"], c["box"]["value"]
        r["n30_minus_n20"] = {"label": NOT_A_MESH_STATEMENT, "n20": v20, "difference": v30 - v20}
        r["n30_minus_n20"] |= R129.mesh_statement(r["id"], v20, v30, r["q0_0R"])
    return rows


def _diag_row_lines(doc: dict) -> list[str]:
    L = [
        "## box_n30 beside its `flat_cut` partner cut_n30-11800097 (classes as information)",
        "",
        "| row (unit) | 0R | box | gap | class (information) | cut (T128) | gap | class | box - cut | class differs |",
        "|" + "---|" * 10,
    ]
    for r in doc["rows"]:
        c, f, x = r["N30"], r["N30"]["box"], r["N30"]["cut"]
        tag = " diag, CCBlade" if r["diagnostic"] else " nodal" if r["id"].startswith("D") else ""
        cells = [f"{r['id']}{tag} ({r['unit']})", _g(r["q0_0R"]), _g(f["value"]), _g(f["gap"], "+.4g")]  # fmt: skip
        cells += [f["class"], _g(x["value"]), _g(x["gap"], "+.4g"), x["class"]]
        cells += [_g(c["box_minus_cut"], "+.4g"), "YES" if c["class_changed"] else "no"]
        L.append("| " + " | ".join(cells) + " |")
    L += [
        "",
        "## W rows: the fed read beside the `flat_cut` RE-READ of the same mean field (a re-read, not a row)",
        "",
        "| row | fed read of box_n30 | flat_cut re-read of its mean field | status of the re-read | fed read of the flat_cut partner (T128) |",
        "|---|---|---|---|---|",
    ]
    for r in doc["rows"]:
        c = r["N30"]
        if "flat_cut_reread" in c:
            rr = c["flat_cut_reread"]
            L.append(f"| {r['id']} | {_g(c['box']['value'])} | {_g(rr['value'])} | {rr['status']} | {_g(c['cut']['value'])} |")  # fmt: skip
    return L


def _diag_tip_lines(doc: dict) -> list[str]:
    t = doc["fed_twist_tip"]
    L = [
        "",
        "## Fed elastic twist per strip from 0.9 R to the tip (deg, mesh sense; mean of the last revolution of the csv the BEM read)",
        "",
        f"Status: {t['status']}. Fallback strips of the run (read the ring): {doc['fallback_strips']}.",
    ]
    if not t["strips"]:
        return L
    L += [
        f"Sign changes of the strip-to-strip step: {t['sign_changes_of_the_step']} (a monotonic profile has none).",
        "",
        "| strip | r (m) | r/R | reads | fed twist | step from the previous strip | flat_cut re-read | ring read |",
        "|" + "---|" * 8,
    ]
    for s in t["strips"]:
        cells = [str(s["strip"]), f"{s['r_m']:.3f}", f"{s['r_R']:.4f}", s["reads"], f"{s['fed_deg']:+.4f}"]  # fmt: skip
        cells += [_g(s["step_from_previous_deg"], "+.4f"), f"{s['flat_cut_reread_deg']:+.4f}", f"{s['ring_read_deg']:+.4f}"]  # fmt: skip
        L.append("| " + " | ".join(cells) + " |")
    return L


def _diag_mesh_lines(doc: dict) -> list[str]:
    L = [
        "",
        f"## N30 minus N20 of the box column ({NOT_A_MESH_STATEMENT})",
        "",
        (
            "N20: `result_box_n20.json` (read under the pre-set). N30: this diagnostic read. The S6 arithmetic (1 % on values, 0.2 pp on deltas) is shown as "
            f"information: {NOT_A_MESH_STATEMENT}. Two meshes are a difference, not a convergence proof."
        ),
        "",
        "| row | box N20 | box N30 (diagnostic) | N30 - N20 | share | S6 arithmetic | cut d_mesh (T128) | cut S6 |",
        "|" + "---|" * 8,
    ]
    for r in doc["rows"]:
        m, x = r["n30_minus_n20"], r["mesh"]["cut"]
        if m["n20"] is None:
            L.append(f"| {_tag(r)} | no N20 product | {_g(r['N30']['box']['value'])} | | | | | |")
            continue
        share = f"{m['fraction_of_0p2pp']:.2f} of 0.2 pp" if "fraction_of_0p2pp" in m else f"{100 * m['fraction_of_5pct_band']:.2g} % of band"  # fmt: skip
        cells = [_tag(r), _g(m["n20"]), _g(r["N30"]["box"]["value"]), _g(m["difference"], "+.4g"), share]  # fmt: skip
        cells += ["inside" if m["s6_inside"] else "OUTSIDE", f"{x['d_mesh']:.2g}", "inside" if x["s6_inside"] else "OUTSIDE"]  # fmt: skip
        L.append("| " + " | ".join(cells) + " |")
    return L


def render_diag(doc: dict) -> str:
    w, label = doc["waiver"], doc["label"]
    L = [
        f"# {doc['title']}",
        "",
        (
            f"**This is not a row of the T135 table and no verdict of the pre-set is issued for it.** The run failed one health gate of the pre-set "
            f"(`{w['failed_check']}`: {w['converged']} converged windows of {w['windows']} against the minimum {w['converged_minimum']}; windows "
            f"{w['non_converged_windows']} at the iteration cap), so under the pre-set none of its rows is read. It is read here by the user's decision of "
            f"2026-12-27, recorded with its ground and limits in `logs/l5_twoway/t135/{DIAG_DIR}/README.md` (sha256 {doc['diagnostic_readme_sha256'][:12]}...). "
            "Rows, references (OpenFAST BeamDyn style 0R), bands and classes are T128's, unchanged; classes are listed as information. T135 stays a one-mesh "
            "result under the pre-set (N20). A row nearer to OpenFAST is not thereby more correct."
        ),
        "",
        "## Run and health read",
        "",
        "| case | run | flat_cut partner | failed under the pre-set | strips reading the box | fallback strips (read the ring) | W stations a fallback strip brackets | root-search failures |",
        "|" + "---|" * 8,
    ]
    h, b = doc["health"], doc["health"]["box_gate"]
    L.append(
        f"| {DIAG_CASE} | {h['run']} | {h['partner_run']} | {'; '.join(doc['failed_under_preset'])} ({w['failed_check']} alone) | "
        f"{b['box_strips']} of {b['n_strips']} | {b['fallback_strips']} | {', '.join(b['rows_bracketed_by_fallback']) or 'none'} | {h['root_failures']} |"
    )
    L += [""] + _diag_row_lines(doc) + _diag_tip_lines(doc) + _diag_mesh_lines(doc)
    L += [
        "",
        "## Figures of the pre-set (section 3) beside the measurement: listed, no verdict of the pre-set is issued",
        "",
        "| cell | figure written before the runs | measured | measured - figure |",
        "|---|---|---|---|",
    ]
    for r in doc["rows"]:
        p = r["N30"]["preset_figure"]
        if p is None:
            continue
        if p["kind"] == "interval":
            fig, meas, dev = f"{p['interval'][0]:+.2f} to {p['interval'][1]:+.2f} {p['unit']} (box - cut)", p["measured"], None  # fmt: skip
        elif p["kind"] == "statement":
            rng = p.get("stated_range")
            fig = f"up by {rng[0]} - {rng[1]} (box - cut)" if rng else f"up by about {p['stated_about']:+.2f} (box - cut)"  # fmt: skip
            meas, dev = p["box_minus_cut"], None
        else:
            what = "box - cut" if p["kind"] == "shift" else "fed read"
            fig, meas, dev = f"{p['predicted']:+.2f} {p['unit']} ({what})", p["measured"], p["measured_minus_predicted"]  # fmt: skip
        L.append(f"| {r['id']} N30 | {fig} | {meas:+.4f} | {_g(dev, '+.4f')} |")
    L += [
        "",
        "## Rigid twin: this read's (the run's own `case/fluid.yaml`) beside T128's (expected equal: the estimator does not act on a rigid blade)",
        "",
        "| mesh | quantity | this read | T128 | relative difference |",
        "|---|---|---|---|---|",
    ]
    t = doc["twins"]["N30"]
    L += [f"| N30 | {k} | {a:.9g} | {b_:.9g} | {rel:+.3e} |" for k, (a, b_, rel) in t["values"].items()]  # fmt: skip
    L.append(f"| N30 | bem keys that differ | {t['bem_cfg_keys_that_differ'] or 'none'} | | |")
    text = "\n".join(L) + "\n"
    return re.sub(r"^## ", f"## {label}: ", text, flags=re.M)


def cmd_diag_table(a) -> int:
    """``table --diagnostic``: ``DIAG_CASE`` beside its partner, written under ``BASE / DIAG_DIR`` only; no table or result of T135 is written, removed or changed."""
    import l5tw_t107_read as T107

    mode = Mode(False, True)
    base = mode.base
    products = (base / f"result_diagnostic_{DIAG_CASE}.json", base / f"table_diagnostic_{DIAG_CASE}.md")  # fmt: skip
    moved = presets_moved(True)
    if moved:
        return refuse(base, [f"pre-set hash moved: {p}" for p in moved], stale=products)
    if list(a.case) != [DIAG_CASE]:
        return refuse(
            base, [f"the diagnostic table is of --case {DIAG_CASE} alone"], stale=products
        )
    gates, why = health_of(DIAG_CASE, mode)
    dead_doc = load(T128 / "result.json")
    if dead_doc["failed_checks"] or dead_doc["preset_sha256"] != sha(T128 / "README.md"):
        why.append("T128's result.json carries failed checks or another pre-set")
    partner = Path(load(T126 / PARTNER[DIAG_CASE] / "gates.json")["run"]).name
    if Path(dead_doc["runs"][PARTNER[DIAG_CASE]]).name != partner:
        why.append("T128's result.json is not of the partner run")
    checks = {}
    if not why:
        try:
            rows, checks, twin = load_box(DIAG_CASE, gates, mode)
        except OSError as exc:
            why.append(f"{DIAG_CASE}: products of the reading steps not found: {exc}")
        why += [f"{DIAG_CASE}: check failed: {k}" for k, ok in checks.items() if not ok]
    if why:
        return refuse(base, why, {DIAG_CASE: checks}, stale=products)
    (base / "refused.json").unlink(missing_ok=True)
    box = {DIAG_CASE: {(r["id"], r["diagnostic"]): r for r in T107.reread(rows, load(CLOSING))}}
    rr = load_reread(base, DIAG_CASE, gates, mode)
    n20_path = BASE / "result_box_n20.json"
    n20_doc = load(n20_path) if n20_path.exists() else None
    table = diag_rows(build_table(box, dead_doc["rows"], {DIAG_CASE: rr} if rr else {}), n20_doc)
    twins = {"N30": R129.twin_beside(twin, load(T128 / "rigid_n30.json"))}
    label = gates["diagnostic_label"]
    keep = ("run", "partner_run", "box_gate", "partner_fallback_strips", "root_failures")
    doc = {
        "title": f"{label}: L5 T135 {DIAG_CASE} (BEM fed by box_skin) beside its flat_cut partner of the accepted table (T128)",
        "label": label,
        "diagnostic": True,
        "not": "not a row of the T135 table; T135 is not a two-mesh result under the pre-set; no verdict of the pre-set is issued",
        "stand_in": False,
        "cases": [DIAG_CASE],
        "waiver": gates["diagnostic_waiver"],
        "failed_under_preset": gates["failed_under_preset"],
        "diagnostic_readme_sha256": sha(base / "README.md"),
        "preset_rev1_sha256": sha(BASE / "README.md"),
        "cut_table": {
            "file": "logs/l5_twoway/t128/result.json",
            "sha256": sha(T128 / "result.json"),
        },  # fmt: skip
        "n20_table": {"file": str(n20_path), "sha256": sha(n20_path) if n20_doc else None},
        "runs": {DIAG_CASE: gates["run"]},
        "partners": {DIAG_CASE: dead_doc["runs"][PARTNER[DIAG_CASE]]},
        "health": {k: gates.get(k) for k in keep},
        "fallback_strips": gates["box_gate"]["fallback_strips"],
        "checks": {DIAG_CASE: checks},
        "rows": table,
        "class_differs_from_partner": [
            f"{_tag(r)}: {r['N30']['cut']['class']} -> {r['N30']['box']['class']}"
            for r in table
            if r["N30"]["class_changed"]
        ],  # fmt: skip
        "fed_twist_tip": fed_twist_tip(rr, gates["box_gate"]["fallback_strips"]),
        "twins": twins,
        "twin_equal_to_T128": all(
            abs(rel) <= T107.IDENTITY_RTOL for _a, _b, rel in twins["N30"]["values"].values()
        ),  # fmt: skip
        "reread": None
        if rr is None
        else {
            k: rr.get(k)
            for k in (
                "status",
                "pass",
                "gates",
                "own_estimator",
                "fed",
                "own",
                "flat_cut",
                "ring",
                "own_runtime_fallbacks",
            )
        },  # fmt: skip
    }
    write(products[0], doc)
    text = render_diag(doc)
    products[1].write_text(text)
    print(text)
    print(f"rigid twin N30 equal to T128's (1e-9 relative): {doc['twin_equal_to_T128']}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    steps = (("health", cmd_health), ("ready", cmd_ready), ("reread", cmd_reread), ("table", cmd_table))  # fmt: skip
    for name, fn in steps:
        p = sub.add_parser(name)
        p.set_defaults(fn=fn)
        p.add_argument(
            "--stand-in",
            action="store_true",
            help="dry validation on the flat_cut partner runs; products under read_chain_check/",
        )
        if name in ("health", "reread"):
            p.add_argument("--case", choices=CASES, required=True)
        else:
            p.add_argument("--case", choices=CASES, nargs="+", default=list(CASES))
        if name == "reread":
            p.add_argument("--src-root", type=Path, required=True)
            p.add_argument("--tol", type=float, default=1e-5, help="m; the solid's vtu points minus U against the participant's nodes")  # fmt: skip
        p.add_argument(
            "--diagnostic",
            action="store_true",
            help=f"read {DIAG_CASE} OUTSIDE the pre-set (its one failed health check, as recorded in {DIAG_DIR}/README.md); products under {DIAG_DIR}/",
        )
    a = ap.parse_args(argv)
    if a.diagnostic and a.stand_in:
        ap.error("--diagnostic and --stand-in do not combine")
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
