"""L5 T107 (odd/tasks/l5-two-way.md T103 -> T107; S5 S6): the reading of the coupled N20 run with the completed follower options, written BEFORE the run finished.

Procedure, gates and the two arithmetic notes on the frozen pre-set: ``logs/l5_twoway/t107/README_addendum1.md`` (the pre-set ``README.md`` is never edited).  This tool orchestrates the existing
tools by import (``l5tw_t61_health``, ``l5tw_t65_nodal``, ``l5tw_t68_inventory``, ``l5tw_t92_pred.row_class``, ``l5tw_t107_replay``, ``l5tw_t103_replay`` / ``_table``, ``l5tw_t53_reads`` /
``l5tw_t68_profiles``) and evaluates the gates and the per-row predicted-against-measured table with the classes of the pre-set.  It changes no tool, default, band or reference.

    scripts/aeroenv.sh python -I tools/l5tw_t107_read.py gates --run RUN --ref REF --out DIR           # login node, no participant: G-S, G-P1..G-P4, health (T61 verdict + T51 drift + root-failure rule)
    PYTHONPATH=$SNAP/src scripts/aeroenv.sh python -u tools/l5tw_t107_read.py replay  --run RUN --means M --src-root $SNAP/src --out F    # compute node: the replay of the run's own mean field, 4 option states
    PYTHONPATH=$SNAP/src scripts/aeroenv.sh python -u tools/l5tw_t107_read.py defc    --run RUN --means M --src-root $SNAP/src --out DIR  # compute node: definition C on that field (axis option off)
    PYTHONPATH=$SNAP/src scripts/aeroenv.sh python -u tools/l5tw_t107_read.py boxskin --means M --src-root $SNAP/src --out F              # box_skin and ring twist reads of that field
    scripts/aeroenv.sh python tools/l5tw_t107_read.py read --run RUN --long DIR --nodal DIR --replay F --defc DIR --boxskin F --gates F --out DIR  # login node: the table

Exit codes: 0; 6 a gate failed (the products are written, the numbers a failed gate guards are not read as results); 5 the aeroelast import proof of a participant step; 2 argparse.
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))

EXIT_GATE_FAILED = 6
PRESET_SHA256 = "49795e00d785b6054bb0630ef300c20fe8ae55c0713752aa91eeb6ce26d267f7"  # logs/l5_twoway/t107/README.md (preset_sha256.txt)

# ---- the numbers of the frozen pre-set, section 5 (printed there; never moved after a number exists)
N2_D1, N2_D3 = -3.0299, -10.6714  # replay of run 11790528's field with both options, nodal at X + U (README section 3)
HIT_D, CONTRA_D = 0.06, 0.12  # D1 / D3 nodal: HIT |D - N2| <= 0.06, CONTRADICTED > 0.12
D1_DIRECTION_ONLY, N1_D1 = -2.40345, -2.4626  # coupled run 11791380 (direction key alone) and the replay of 11790528's field in the same state
D3_DIRECTION_ONLY, N1_D3 = -10.70303, -10.6714
HANDOFF_D1_DIRECTION_ONLY = D1_DIRECTION_ONLY - N1_D1  # +0.0592: the "+0.059" of the pre-set
HANDOFF_D3_DIRECTION_ONLY = D3_DIRECTION_ONLY - N1_D3  # -0.0316: the "-0.032" of the pre-set
D1_POINT = N2_D1 + HANDOFF_D1_DIRECTION_ONLY  # -2.9707: the pre-set prints -2.97
D3_POINT_PRESET_PRINTED = -10.69  # does NOT follow from N2_D3 and the stated hand-off (addendum note B)
D3_POINT = N2_D3 + HANDOFF_D3_DIRECTION_ONLY  # -10.7030
Q0_D1_0R, Q0_D3_0R = -3.84206, -12.4287  # style-0R q0 of D1 / D3 as the pre-set prints them
D1_C_CENTRE, GC_CENTRE, GC_HALF = -3.4379, 0.43, 0.12
T92_FLAGS = ("q0 style 0R carries the T92 flags (L212, CLOSING_TABLE): (1) the OpenFAST-level control CO was NOT met as pre-set (window diagnostics; the nine row-value reads reproduce within 2.9e-6), so the "
             "style-0R-against-style-0 comparison is void as written; (2) K was symmetrised at eta 0.50 (the station whose SONATA mesh is not converged); (3) OpenFAST q0 is the Richardson value of four DT, "
             "first order, not asymptotic for the twist rows; one SONATA build per station. Style 0 and style 2 are beside as history. Nothing is mesh-converged.")
SETS = ("style0R", "style0", "style2")
SET_LABEL = {"style0R": "q0 style 0R (judges; T92 flags)", "style0": "q0 style 0 (beside)", "style2": "q0 style 2 (stored, history)"}
DRIFT_LIMIT = 1e-4  # T51 criterion (iv), last revolution against the previous one
IDENTITY_RTOL = 1e-9  # G-R2 and the R rows
BOX_STATIONS = (0.6, 0.8, 0.95)
CONE_DEPARTURE_DEG = 5.0  # G-P3: the applied angle at the last strips leaves the reference slope by more than this (14 m of flap)
KEY_LINES = ("deformed_load_direction", "deformed_moment_axis")
STORED_REPLAY = REPO / "logs/l5_twoway/t107/replay_n20.json"  # the replay of run 11790528's field the pre-set cites (README section 3): its rigid cells are G-R2's reference
MODES = {"dead": (False, False), "follow": (True, False), "axis": (False, True), "full": (True, True)}  # = tools/l5tw_t107_replay.MODES


# ------------------------------------------------------------------------------------------------------------
# the classes of the pre-set
# ------------------------------------------------------------------------------------------------------------
def classify(measured: float, centre: float, hit: float, contra: float | None) -> dict:
    """HIT iff ``|measured - centre| <= hit`` on the unrounded value; CONTRADICTED iff ``> contra`` (``None``: there is no middle class, outside ``hit`` is CONTRADICTED); else INSIDE-NEITHER.
    ``edge``: a HIT within a tenth of the band of its end (information, never a class)."""
    d = float(measured) - float(centre)
    if abs(d) <= hit:
        cls = "HIT"
    elif contra is None or abs(d) > contra:
        cls = "CONTRADICTED"
    else:
        cls = "INSIDE-NEITHER"
    return {"class": cls, "difference": d, "centre": centre, "hit": hit, "contra": contra, "edge": bool(cls == "HIT" and hit - abs(d) < 0.1 * hit)}


def mode_of(keys: dict) -> str:
    """The option state of a case's ``bem`` keys, by the names of ``tools/l5tw_t107_replay.MODES``."""
    state = (bool(keys.get("deformed_load_direction", False)), bool(keys.get("deformed_moment_axis", False)))
    return next(m for m, s in MODES.items() if s == state)


def hand_offs(coupled: dict, replay_own: dict, n2: dict) -> dict:
    """``own``: coupled minus the replay of the run's OWN mean field in the run's state (the hand-off of T93 / T103); ``against_n2``: coupled minus the replay of run 11790528's field (the ``h`` of the pre-set)."""
    return {"own": {k: coupled[k] - replay_own[k] for k in ("D1", "D3")}, "against_n2": {k: coupled[k] - n2[k] for k in ("D1", "D3")}}


# ------------------------------------------------------------------------------------------------------------
# provenance gates G-P1 .. G-P4 (README section 6.2) and the job state
# ------------------------------------------------------------------------------------------------------------
_HUNK = re.compile(r"^\d+(,\d+)?[acd]\d+(,\d+)?$")
_KEY_TRUE = {k: re.compile(rf"^> +{k}: true(\s+#.*)?$") for k in KEY_LINES}


def check_case_diff(text: str) -> dict:
    """G-P1 (second half): the ``diff -r`` of the run's ``case`` against run 11790528's shows ONLY the two key lines added (each once, ``true``); anything else, or a missing key, fails.
    The same rule as the EXTRA count of ``scripts/slurm/l5_t107_n20.sbatch``."""
    extra, added = [], dict.fromkeys(KEY_LINES, 0)
    for ln in text.splitlines():
        if not ln.strip() or ln.startswith("diff -r ") or ln == "---" or _HUNK.match(ln):
            continue
        key = next((k for k, rx in _KEY_TRUE.items() if rx.match(ln)), None)
        if key:
            added[key] += 1
        else:
            extra.append(ln)
    ok = not extra and all(v == 1 for v in added.values())
    return {"name": "G-P1 case diff: only the two key lines", "pass": bool(ok), "added": added, "extra_lines": extra}


def check_proof(text: str) -> dict:
    """G-P1 (first half): the in-job proof of the run's own snapshot printed ``T107 PROOF OK`` and no ``T107 PROOF FAILED``."""
    lines = [ln.strip() for ln in text.splitlines()]
    ok = "T107 PROOF OK" in lines and not any(ln.startswith("T107 PROOF FAILED") for ln in lines)
    return {"name": "G-P1 proof.out: T107 PROOF OK", "pass": bool(ok)}


def check_fluid_log(text: str) -> dict:
    """G-P2: ``fluid.log`` carries the construction line of ``bem.deformed_moment_axis``."""
    n = sum(1 for ln in text.splitlines() if "bem.deformed_moment_axis on" in ln)
    return {"name": "G-P2 fluid.log construction line of bem.deformed_moment_axis", "pass": n >= 1, "lines": n}


def check_case_equal(run_fluid: Path, committed: bytes) -> dict:
    """G-P4: the run's ``case/fluid.yaml`` equals the committed ``t107_n20/fluid.yaml`` byte for byte."""
    got = Path(run_fluid).read_bytes()
    return {"name": "G-P4 case/fluid.yaml equals the committed one", "pass": got == committed, "bytes_run": len(got), "bytes_committed": len(committed)}


def check_csv_provenance(run: Path, a_ref_deg, t_end: float, t_rev: float) -> dict:
    """G-P3 over every ``bem_sectional.csv`` of the last revolution (``l5tw_t5_core.rev_mask``): the file ends with ``load_cone[deg]``, ``moment_axis_cone[deg]``, the two columns are equal (one angle for
    both), the strip count is the reference's, and at the last three strips the applied angle leaves the reference slope ``a_ref_deg`` by more than 5 deg (the option acted: 14 m of flap)."""
    import l5tw_t5_core as C5

    a_ref = np.asarray(a_ref_deg, float)
    base = Path(run) / "bem_fsi_results"
    dirs = sorted((p for p in base.iterdir() if p.is_dir() and _is_float(p.name)), key=lambda p: float(p.name)) if base.is_dir() else []
    times = np.array([float(p.name) for p in dirs])
    keep = [p for p, m in zip(dirs, C5.rev_mask(times, t_end, t_rev), strict=True) if m] if len(dirs) else []
    bad, depart = [], []
    for p in keep:
        try:
            with open(p / "bem_sectional.csv") as fh:
                head = fh.readline().strip().split(",")
            data = np.loadtxt(p / "bem_sectional.csv", delimiter=",", skiprows=1, ndmin=2)
            if head[-2:] != ["load_cone[deg]", "moment_axis_cone[deg]"] or data.shape[1] != len(head):
                bad.append((p.name, "columns"))
            elif not np.array_equal(data[:, -2], data[:, -1]):
                bad.append((p.name, "the two columns differ"))
            elif len(data) != len(a_ref):
                bad.append((p.name, "strip count"))
            else:
                depart.append(float(np.abs(data[-3:, -2] - a_ref[-3:]).min()))
        except (OSError, ValueError) as e:
            bad.append((p.name, f"unreadable: {e}"))
    dmin = min(depart) if depart else None
    ok = bool(keep) and not bad and dmin is not None and dmin > CONE_DEPARTURE_DEG
    return {"name": "G-P3 bem_sectional.csv provenance columns, last revolution", "pass": bool(ok), "windows_read": len(keep), "bad": bad[:5], "bad_count": len(bad), "min_tip_departure_deg": dmin,
            "limit_deg": CONE_DEPARTURE_DEG}


def _is_float(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def job_state(run: Path) -> dict:
    """G-S: ``sacct`` of the run's job (the id is the suffix of the run directory) prints ``COMPLETED|0:0``."""
    jid = Path(run).name.rsplit("-", 1)[-1]
    try:
        out = subprocess.run(["sacct", "-j", jid, "-X", "-n", "-P", "-o", "State,ExitCode"], capture_output=True, text=True, timeout=60, check=False).stdout.strip().splitlines()
    except (OSError, subprocess.TimeoutExpired) as e:
        return {"name": "G-S job COMPLETED 0:0", "pass": False, "job": jid, "state": f"sacct unavailable: {e}"}
    return {"name": "G-S job COMPLETED 0:0", "pass": bool(out) and out[0] == "COMPLETED|0:0", "job": jid, "state": out[0] if out else "no sacct record"}


# ------------------------------------------------------------------------------------------------------------
# health: T61 verdict + T51 drift + the CCBlade root-failure file rule
# ------------------------------------------------------------------------------------------------------------
def root_failure_status(run: Path) -> dict:
    """AGENTS rule on ``bem_fsi_results/bem_root_failures.csv``: header only = recorded, none; absent (or ``not observable`` rows in the read window) = UNKNOWN, never zero; a converged failure in the read window fails."""
    import l5tw_t61_health as H61

    r = H61.root_failure_check(Path(run))
    n = r["read_window_converged"]
    if not r["recorded"]:
        status, unknown = "unknown (no file)", True
    elif n is None:
        status, unknown = "unknown (not observable)", True
    elif n > 0:
        status, unknown = "recorded, failures", False
    else:
        status, unknown = "recorded, none", False
    return {"status": status, "unknown": unknown, "read_window_converged": n, "rows": r["rows"], "windows_with_failure": r["windows_with_failure"], "fluid_log_nan_lines": r["fluid_log_nan_lines"]}


def health_verdict(h61: dict, drift: dict, root: dict) -> dict:
    """HEALTHY iff the T61 verdict holds (span reached, converged >= reference - 1, mean iterations <= 1.5 x reference, no non-finite value, growth <= 1.001, no converged root failure in the read window)
    AND the T51 drift of power, thrust and torque (last revolution against the previous one) is <= 1e-4.  Unknown root failures do not fail it and are carried."""
    v = h61["verdict"]
    drifts = {k: float(drift[f"{k}_drift_last_vs_prev_rev"]) for k in ("power", "thrust", "torque")}
    drift_ok = all(abs(x) <= DRIFT_LIMIT for x in drifts.values())
    return {"name": "G-H health", "healthy": bool(v["healthy"] and drift_ok), "pass": bool(v["healthy"] and drift_ok), "t61_verdict": v, "drift": drifts, "drift_limit": DRIFT_LIMIT, "drift_ok": bool(drift_ok),
            "root_failures": root, "root_failures_unknown": bool(root.get("unknown", False))}


# ------------------------------------------------------------------------------------------------------------
# the rigid twin with the run's own keys (G-R2) and the rows against the three q0 columns
# ------------------------------------------------------------------------------------------------------------
def check_rigid_twin(measure: dict, replay: dict, mode: str, run: str) -> dict:
    """G-R2: the rigid twin ``l5tw_t65_nodal measure`` built from the run's own ``case/fluid.yaml`` (both keys on) equals the replay's ``rigid/<mode>`` cell to 1e-9 relative (torque and thrust per blade); the measure
    is the run's own and records no failed gate (T65's R, N)."""
    cell = replay["cells"]["rigid"][mode]
    nb = measure["rigid"]["nodal_mean_single_blade"]
    dq, dt = nb["Q"] / cell["torque"] - 1.0, nb["T"] / cell["thrust"] - 1.0
    own = measure.get("config", {}).get("run") == run
    failed = measure.get("failed_gates")
    ok = own and (failed is None or not failed) and max(abs(dq), abs(dt)) <= IDENTITY_RTOL
    return {"name": "G-R2 rigid twin of the run's keys = replay rigid cell", "pass": bool(ok), "mode": mode, "torque_rel": dq, "thrust_rel": dt, "limit": IDENTITY_RTOL, "measure_is_the_runs": bool(own),
            "measure_failed_gates": failed if failed is not None else "not recorded (older tool)"}


def reread(rows: list[dict], closing: dict) -> list[dict]:
    """Every row against the three q0 columns of ``logs/l5_twoway/t92/closing_table.json`` by the SAME function that built it (``l5tw_t92_pred.row_class``); rows without a reference raise ``KeyError``."""
    import l5tw_t92_pred as P92

    idx = {(r["id"], bool(r["diagnostic"])): r for r in closing["rows"]}
    out = []
    for r in rows:
        diag = "diagnostic" in r["definition"]
        ref = idx[(r["id"], diag)]
        reads = {}
        for s in SETS:
            q0 = ref["q0"][s]
            rel, gap = 100.0 * (r["ours"] / q0 - 1.0), r["ours"] - q0
            reads[s] = {"q0": q0, "rel": rel, "gap": gap, "class": P92.row_class(r["id"], diag, rel, gap)}
        out.append({"id": r["id"], "definition": r["definition"], "diagnostic": diag, "ours": r["ours"], "reads": reads, "colour_t65_q0_style2": r.get("verdict_q0")})
    return out


# ------------------------------------------------------------------------------------------------------------
# predicted against measured (README section 5), classes of the pre-set
# ------------------------------------------------------------------------------------------------------------
#: key, label, unit, centre, hit, contra (float | None = no middle class | "extra" = only the extra rules contradict), predicted verdict (verbatim), contradicted-if (verbatim)
PREDICTIONS = [
    ("D1", "D1 = D2 nodal at X+U (reported)", "pp", N2_D1, HIT_D, CONTRA_D, "RED (-22.7 %) at the point -2.97; gap to q0 0R +0.87 (+0.81 at the replay value)", "|D1 - N2| > 0.12, or |D1 - D2| > 0.02"),
    ("D1_C", "D1 = D2 in AeroDyn's definition C (replay of the run's field + own hand-off)", "pp", D1_C_CENTRE, HIT_D, "extra", "g_C = D1_C - q0 0R about +0.43, > 0.2: stays 'not explained'", "g_C outside +0.43 +- 0.12"),
    ("D3", "D3 nodal at X+U", "pp", N2_D3, HIT_D, CONTRA_D, "RED (-14.0 %) at the printed -10.69 (-13.9 % at -10.703), gap +1.74 (+1.73)", "|D3 - N2| > 0.12, or |D3 - D3(direction-only run -10.703)| > 0.12"),
    ("D3_C_gap", "D3 in definition C, gap to q0 0R", "pp", 1.75, 0.12, None, "RED, gap +1.75", "gap outside +1.75 +- 0.12"),
    ("D1_diag", "D1 / D2 CCBlade integral (diagnostic)", "pp", -3.669, 0.06, CONTRA_D, "PASS (-4.5 %), not a verdict row", "outside +- 0.12"),
    ("P1", "P1 power flexible", "MW", 15.2499, "rel0.003", "extra", "PASS (-0.16 %)", "verdict not PASS"),
    ("P2", "P2 torque flexible", "MN m", 19.2627, "rel0.003", "extra", "PASS (-0.16 %)", "verdict not PASS"),
    ("P3", "P3 thrust flexible", "MN", 2.2226, "rel0.003", "extra", "PASS (+2.19 %)", "verdict not PASS"),
    ("R1", "R1 power rigid", "MW", None, "rel1e-9", None, "PASS", "any difference"),
    ("R2", "R2 torque rigid", "MN m", None, "rel1e-9", None, "PASS", "any difference"),
    ("R3", "R3 thrust rigid", "MN", None, "rel1e-9", None, "PASS", "any difference"),
    ("F1", "F1 tip flap", "m", 13.826, 0.10, 0.2, "PASS (+1.60 %)", "RED, or outside +- 0.2 m"),
    ("E1", "E1 tip edge", "m", -1.4363, 0.02, "extra", "PASS (+0.14 %)", "RED"),
    ("W1", "W1 twist 0.6 R, production ring read", "deg", -0.4097, 0.03, "extra", "RED (-57.8 %)", "any row PASS"),
    ("W2", "W2 twist 0.8 R, production ring read", "deg", -2.2104, 0.05, "extra", "RED (-13.4 %)", "any row PASS"),
    ("W3", "W3 twist 0.95 R, production ring read", "deg", -4.3327, 0.05, "extra", "RED (+12.5 %)", "any row PASS"),
    ("W1_box", "W1 box_skin read of the same field (beside)", "deg", -0.504, 0.10, 0.2, "no verdict row", "outside +- 0.2 deg"),
    ("W2_box", "W2 box_skin read of the same field (beside)", "deg", -1.911, 0.10, 0.2, "no verdict row", "outside +- 0.2 deg"),
    ("W3_box", "W3 box_skin read of the same field (beside)", "deg", -3.339, 0.10, 0.2, "no verdict row", "outside +- 0.2 deg"),
]


def evaluate(measured: dict, ctx: dict) -> list[dict]:
    """Class of every pre-set prediction whose measured value exists.  ``ctx``: ``D2`` (the torque delta of the run), ``classes_0R`` (class of P1-P3, F1, E1, W1-W3 against q0 0R), ``r_production`` /
    ``r_measured`` (R1-R3 of run 11790528 and of this run).  ``contradicted_by`` lists the rules of the pre-set's last column that fired."""
    out = []
    for key, label, unit, centre, hit, contra, predicted, contradicted_if in PREDICTIONS:
        value = ctx["r_measured"].get(key) if key in ("R1", "R2", "R3") else measured.get(key)
        if value is None:
            continue
        if key in ("R1", "R2", "R3"):
            centre = ctx["r_production"][key]
        if isinstance(hit, str):
            hit = float(hit[3:]) * abs(centre)
        by = []
        cls = classify(value, centre, hit, float("inf") if contra == "extra" else contra)
        if key == "D1" and abs(value - ctx["D2"]) > 0.02:
            by.append(f"|D1 - D2| = {abs(value - ctx['D2']):.4f} > 0.02")
        if key == "D3" and abs(value - D3_POINT) > CONTRA_D:
            by.append(f"|D3 - D3(direction-only run {D3_POINT:.3f})| = {abs(value - D3_POINT):.4f} > 0.12")
        if key == "D1_C" and abs((value - Q0_D1_0R) - GC_CENTRE) > GC_HALF:
            by.append(f"g_C = {value - Q0_D1_0R:+.4f} outside +0.43 +- 0.12")
        if key in ("P1", "P2", "P3", "F1", "E1") and ctx["classes_0R"].get(key, "PASS") != "PASS":
            by.append(f"class against q0 0R is {ctx['classes_0R'][key]}")
        if key in ("W1", "W2", "W3") and "PASS" in ctx["classes_0R"].get(key, ""):
            by.append(f"class against q0 0R is {ctx['classes_0R'][key]}")
        if by:
            cls["class"] = "CONTRADICTED"
        out.append({"key": key, "label": label, "unit": unit, "measured": float(value), "predicted_verdict": predicted, "contradicted_if": contradicted_if, "contradicted_by": by, **cls})
    return out


# ------------------------------------------------------------------------------------------------------------
# rendering
# ------------------------------------------------------------------------------------------------------------
def render_md(doc: dict) -> str:
    L = [f"# {doc['title']}", ""]
    if doc["failed_gates"]:
        L += [f"**GATE FAILED: {', '.join(doc['failed_gates'])}.** The products are written; the numbers a failed gate guards are NOT read as results.", ""]
    if doc["gates"]:
        L += ["## Gates", "", "| gate | pass | detail |", "|---|---|---|"]
        L += [f"| {g['name']} | {'PASS' if g['pass'] else ('FAIL' if g['pass'] is False else 'not evaluated')} | {g.get('detail', '')} |" for g in doc["gates"]]
        L.append("")
    if doc["rows"]:
        L += ["## Rows against the three q0 columns (N20, ONE mesh; no S6 band: one run)", "", "| id | definition | ours | " + " | ".join(SET_LABEL[s] for s in SETS) + " | T65 5 % colour (q0 style 2) |", "|---|---|---|---|---|---|---|"]
        for r in doc["rows"]:
            cells = [f"{r['reads'][s]['q0']:+.5g}: rel {r['reads'][s]['rel']:+.2f} % gap {r['reads'][s]['gap']:+.4f} **{r['reads'][s]['class']}**" for s in SETS]
            L.append(f"| {r['id']} | {r['definition']} | {r['ours']:+.6g} | " + " | ".join(cells) + f" | {r['colour_t65_q0_style2']} |")
        L.append("")
    if doc["predictions"]:
        L += ["## Predicted against measured (README section 5; classes of the pre-set)", "", "| key | quantity | centre and bands | measured | measured - centre | class | contradicted by | pre-set verdict |", "|---|---|---|---|---|---|---|---|"]
        for p in doc["predictions"]:
            edge = " (edge)" if p["edge"] else ""
            contra = "contradicted only by the rules of the last column" if p["contra"] == float("inf") else ("outside = contradicted" if p["contra"] is None else f"contradicted > {p['contra']:.4g}")
            L.append(f"| {p['key']} | {p['label']} [{p['unit']}] | {p['centre']:+.5g}, HIT +- {p['hit']:.4g}, {contra} | {p['measured']:+.6g} | {p['difference']:+.4f} | **{p['class']}**{edge} | "
                     f"{'; '.join(p['contradicted_by']) or '-'} | {p['predicted_verdict']} |")
        L.append("")
    for n in doc["notes"]:
        L += [n, ""]
    return "\n".join(L) + "\n"


# ------------------------------------------------------------------------------------------------------------
# subcommands
# ------------------------------------------------------------------------------------------------------------
def _stamper():
    t0 = time.time()

    def stamp(msg: str) -> None:
        print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)

    return stamp


def _git_show(rev: str, path: str) -> bytes:
    return subprocess.run(["git", "-C", str(REPO), "show", f"{rev}:{path}"], capture_output=True, check=True).stdout


def _write(path: Path, doc) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=1, default=float) + "\n")


def cmd_gates(a) -> int:
    import l5tw_t5f_core as F5
    import l5tw_t61_health as H61

    run, out = Path(a.run), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    gates = [job_state(run)]
    read = lambda name: (run / name).read_text(errors="replace") if (run / name).exists() else ""  # noqa: E731
    gates += [check_proof(read("proof.out")), check_case_diff(read("case_diff_vs_t64.txt")), check_fluid_log(read("fluid.log"))]
    try:
        gates.append(check_case_equal(run / "case" / "fluid.yaml", _git_show(a.case_rev, a.committed_case)))
    except (subprocess.CalledProcessError, OSError) as e:
        gates.append({"name": "G-P4 case/fluid.yaml equals the committed one", "pass": False, "detail": f"{type(e).__name__}: {e}"})
    a_ref_deg = np.degrees(np.asarray(json.loads(Path(a.a_ref).read_text())["reference"]["a_ref"], float))
    gates.append(check_csv_provenance(run, a_ref_deg, t_end=60.0, t_rev=F5.T_REV))
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        H61.main(["--run", str(run), "--ref", str(a.ref), "--windows", str(a.windows), "--out", str(out / "health_t61.json")])
    (out / "health_t61.out").write_text(buf.getvalue())
    d_json = out / "health_t22.json"
    subprocess.run([sys.executable, "-I", str(REPO / "logs/l5_twoway/t22/health.py"), f"ref={a.ref}", f"head={run}", "--json", str(d_json)], capture_output=True, text=True, check=True)
    h = health_verdict(json.loads((out / "health_t61.json").read_text()), json.loads(d_json.read_text())["head"], root_failure_status(run))
    gates.append(h)
    failed = [g["name"] for g in gates if not g["pass"]]
    _write(out / "gates.json", {"preset_sha256": PRESET_SHA256, "run": str(run), "ref": str(a.ref), "gates": gates, "failed": failed})
    for g in gates:
        print(("PASS " if g["pass"] else "FAIL ") + g["name"])
    print(f"root failures: {h['root_failures']['status']}; health: {'HEALTHY' if h['healthy'] else 'NOT HEALTHY'}")
    return EXIT_GATE_FAILED if failed else 0


def cmd_replay(a) -> int:
    import l5tw_t107_replay as R107

    ns = argparse.Namespace(run=Path(a.run), means=Path(a.means), src_root=a.src_root, modes=list(R107.MODES), ref=None, out=Path(a.out))
    doc = R107.run_replay(ns, _stamper())
    doc["gates"].pop("G-off-T103", None)  # compares the dead / follow cells with T103's stored replay of ANOTHER field: not a gate here
    doc["gates_info_only"] = {"note": "T103's bands (G-dir, G-dir-D3, G-axis, G-thrust, G-rigid-moment) are those of run 11790528's field; on this field they are information", "gates": doc.pop("gates")}
    _write(Path(a.out), doc)
    print(f"wrote {a.out}")
    return 0


def cmd_defc(a) -> int:
    """T103's replay on the run's mean field with ``deformed_moment_axis`` switched off in the participant (the C cells are strip formulas of Np, Tp, Mp; the nodal dead / follow cells are gates), then T103's table."""
    import l5tw_t68_span as SP

    SP.import_proof("aeroelast", a.src_root)
    import l5tw_t58_axial as T58
    import l5tw_t103_replay as T103R
    import l5tw_t103_table as T103T

    build = T58.build_participant

    def build_axis_off(run):
        part, cfg = build(run)
        part._bem_cfg["deformed_moment_axis"] = False
        return part, cfg

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    T58.build_participant = build_axis_off
    try:
        doc = T103R.run_replay(argparse.Namespace(run=Path(a.run), means=Path(a.means), snap_src=a.src_root), _stamper())
    finally:
        T58.build_participant = build
    _write(out / "replay_defc.json", doc)
    rc = T103T.main(["--replay", str(out / "replay_defc.json"), "--out", str(out / "table_defc.json")])
    return rc


def cmd_boxskin(a) -> int:
    """The ring (production) and ``box_skin`` twist reads of the run's mean field at r/R 0.6 / 0.8 / 0.95 (``l5tw_t53_reads.build`` + ``l5tw_t68_profiles.station_values``), with T68's gate G-B0a."""
    import l5tw_t68_span as SP

    SP.import_proof("aeroelast", a.src_root)
    import l5tw_t33_twist_diag as T33
    import l5tw_t53_reads as C53
    import l5tw_t68_profiles as PROF

    T33.FIELDS["t107"] = ("n20", Path(a.means))
    C53.FIELD_TAGS["t107"] = "t107"
    reads = C53.build("t107")
    ref_r = np.asarray(reads["ref_r"], float)
    at = {k: PROF.station_values(ref_r, reads["strips"][k], BOX_STATIONS, PROF.R_ROTOR).tolist() for k in ("skin_arc", "skin_between_arc")}
    g = PROF.gate_b0a(reads["closure"])
    doc = {"means": str(a.means), "stations": list(BOX_STATIONS), "ring": at["skin_arc"], "box_skin": at["skin_between_arc"], "ring_minus_box": [x - y for x, y in zip(at["skin_arc"], at["skin_between_arc"], strict=True)],
           "gate_B0a": g, "closure": reads["closure"]}
    _write(Path(a.out), doc)
    print(json.dumps({k: doc[k] for k in ("stations", "ring", "box_skin", "ring_minus_box", "gate_B0a")}, indent=1))
    return 0


def _detail(g: dict) -> str:
    """One line of the numbers behind a gate of ``gates.json`` (what the reader needs to see without opening the json)."""
    if g["name"] == "G-H health":
        v, r = g["t61_verdict"], g["root_failures"]
        return (f"converged {v['converged']} (min {v['converged_minimum']}), iterations ratio {v['ratio']:.3f}, non-finite {v['non_finite']}, growth {v['growth_new']}, drift "
                f"{', '.join(f'{k} {x:+.1e}' for k, x in g['drift'].items())} (limit {g['drift_limit']:.0e}); CCBlade root failures: {r['status']}")
    text = ", ".join(f"{k} {json.dumps(v) if isinstance(v, (dict, list)) else v}" for k, v in g.items() if k not in ("name", "pass"))
    return text.replace("|", "/")[:240]


def _gate_list_of(doc: dict, prefix: str) -> list[dict]:
    """Every ``{... 'pass': bool}`` entry of a (nested) gate dict, named with its path."""
    found = []

    def walk(x, path):
        if isinstance(x, dict):
            if isinstance(x.get("pass"), bool):
                found.append({"name": f"{prefix} {path}".strip(), "pass": x["pass"]})
            else:
                for k, v in x.items():
                    walk(v, f"{path}/{k}" if path else str(k))

    walk(doc, "")
    return found


def cmd_read(a) -> int:
    import l5tw_t68_inventory as INV

    run = Path(a.run)
    keys = yaml.safe_load((run / "case" / "fluid.yaml").read_text())["bem"]
    mode = mode_of(keys)
    rows = INV.build(json.loads((Path(a.long) / "rebase" / "table.json").read_text())["rows"], json.loads((Path(a.nodal) / "table.json").read_text()))
    closing = json.loads(Path(a.closing).read_text())
    reads = reread(rows, closing)
    gates: list[dict] = []
    if a.gates and Path(a.gates).exists():
        gates += [{"name": g["name"], "pass": g["pass"], "detail": _detail(g)} for g in json.loads(Path(a.gates).read_text())["gates"]]
    else:
        gates.append({"name": "gates.json (provenance, health)", "pass": False, "detail": "absent: run `gates` first"})
    notes = [f"Run {run} read in option state `{mode}` (case keys {{{', '.join(f'{k}: {keys.get(k)}' for k in KEY_LINES)}}}). Pre-set sha256 {PRESET_SHA256}. A number is a T107 result only if every gate of the table above passed.",
             T92_FLAGS,
             "D1 / D3 judged by the resolution rule of L185 (1) (gap in pp of rigid, <= 0.2 pp not resolved); the 5 % colour of the T65 tool is the last column, a diagnostic. Everything is N20, one mesh (AGENTS 9)."]
    measured: dict = {}
    nodal_meas, nodal_flex = Path(a.nodal) / "measure.json", Path(a.nodal) / "flex.json"
    replay = json.loads(Path(a.replay).read_text()) if a.replay and Path(a.replay).exists() else None
    if replay and nodal_meas.exists():
        measure = json.loads(nodal_meas.read_text())
        stored = json.loads(STORED_REPLAY.read_text())
        gates.append(check_rigid_twin(measure, stored, mode, str(run)) | {"name": "G-R2 rigid twin of the run's keys = the pre-set's replay rigid cell (replay_n20.json)", "detail": ""})
        gates.append(check_rigid_twin(measure, replay, mode, str(run)) | {"name": "G-R2b rigid twin = the rigid cell of this run's own replay", "detail": ""})
    for f in (nodal_meas, nodal_flex, Path(a.nodal) / "table.json"):
        if f.exists():
            fg = json.loads(f.read_text()).get("failed_gates")
            gates.append({"name": f"G-T65 {f.name} failed_gates", "pass": (fg is not None and not fg) if fg is not None else None, "detail": "not recorded (older tool)" if fg is None else ", ".join(fg)})
    by = {(r["id"], r["diagnostic"]): r for r in reads}
    for k in ("P1", "P2", "P3", "R1", "R2", "R3", "F1", "E1", "W1", "W2", "W3"):
        measured[k] = by[(k, False)]["ours"]
    measured |= {"D1": by[("D1", False)]["ours"], "D3": by[("D3", False)]["ours"], "D1_diag": by[("D1", True)]["ours"]}
    ctx = {"D2": by[("D2", False)]["ours"], "classes_0R": {k: by[(k, False)]["reads"]["style0R"]["class"] for k in ("P1", "P2", "P3", "F1", "E1", "W1", "W2", "W3")},
           "r_production": {r["id"]: r["ours"] for r in json.loads((REPO / "logs/l5_twoway/t64/long/rebase/table.json").read_text())["rows"] if r["id"] in ("R1", "R2", "R3")},
           "r_measured": {k: measured[k] for k in ("R1", "R2", "R3")}}
    if replay:
        own = replay["D"][mode]
        h = hand_offs({"D1": measured["D1"], "D3": measured["D3"]}, own, {"D1": N2_D1, "D3": N2_D3})
        notes.append(f"Hand-off (coupled nodal minus the replay of this run's own field, state `{mode}`): D1 {h['own']['D1']:+.4f}, D3 {h['own']['D3']:+.4f} pp. Against N2 (replay of run 11790528's field, the pre-set's `h`): "
                     f"D1 {h['against_n2']['D1']:+.4f}, D3 {h['against_n2']['D3']:+.4f} pp. Replay steps on this field (information): {json.dumps(replay.get('steps', {}))}")
        dfc = Path(a.defc) / "table_defc.json" if a.defc else None
        if dfc and dfc.exists():
            t = json.loads(dfc.read_text())
            gates += [g | {"detail": "T103 table gate"} for g in _gate_list_of(t.get("gates", {}), "G-C")]
            c2 = t["cells"]["C2"]
            q0_d3 = next(r for r in closing["rows"] if r["id"] == "D3" and not r["diagnostic"])["q0"]["style0R"]
            measured["D1_C"] = c2["D"] + h["own"]["D1"]
            measured["D3_C_gap"] = c2["D3"] + h["own"]["D3"] - q0_d3
            notes.append(f"Definition C on this field (own radial grid; T103 convention: C2 cell + own hand-off): D1_C = {c2['D']:+.4f} {h['own']['D1']:+.4f} = {measured['D1_C']:+.4f} (g_C = {measured['D1_C'] - Q0_D1_0R:+.4f} pp to q0 0R); "
                         f"D3_C = {c2['D3'] + h['own']['D3']:+.4f}, gap {measured['D3_C_gap']:+.4f}. Telescope on this field: {json.dumps(t.get('budget', {}).get('telescope_own_grid', {}), default=float)}")
    box = Path(a.boxskin) if a.boxskin else None
    if box and box.exists():
        b = json.loads(box.read_text())
        gates.append({"name": "G-B0a re-read of the ring twist vs the run's csv", "pass": b["gate_B0a"]["pass"], "detail": f"station {b['gate_B0a']['station_deg']:.4f} deg, strips {b['gate_B0a']['strips_deg']:.4f} deg"})
        measured |= {f"W{i + 1}_box": v for i, v in enumerate(b["box_skin"])}
        notes.append(f"Twist reads of this field at r/R {b['stations']}: ring {np.round(b['ring'], 4).tolist()}, box_skin {np.round(b['box_skin'], 4).tolist()}, ring - box {np.round(b['ring_minus_box'], 4).tolist()} deg (pre-set transplanted offsets +0.0939 / -0.2990 / -0.9942).")
    preds = evaluate(measured, ctx)
    missing = [p[0] for p in PREDICTIONS if p[0] not in {x["key"] for x in preds}]
    if missing:
        notes.append(f"NOT EVALUATED (input absent): {', '.join(missing)}.")
    failed = [g["name"] for g in gates if g["pass"] is False]
    doc = {"title": a.title, "run": str(run), "mode": mode, "preset_sha256": PRESET_SHA256, "gates": gates, "failed_gates": failed, "rows": reads, "predictions": preds, "measured": measured, "notes": notes}
    out = Path(a.out)
    _write(out / "read.json", doc)
    (out / "read.md").write_text(render_md(doc))
    print(render_md(doc))
    return EXIT_GATE_FAILED if failed else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("gates", help="G-S, G-P1..G-P4, health")
    g.add_argument("--run", type=Path, required=True)
    g.add_argument("--ref", type=Path, required=True, help="reference run of the health verdict (run 11790528)")
    g.add_argument("--windows", type=int, default=6000)
    g.add_argument("--out", type=Path, required=True)
    g.add_argument("--committed-case", default="cases/l5_twoway_rated/t107_n20/fluid.yaml")
    g.add_argument("--case-rev", default="HEAD", help="git revision whose committed case file G-P4 compares with")
    g.add_argument("--a-ref", type=Path, default=REPO / "logs/l5_twoway/t103/replay_n20.json", help="stored replay holding the reference strip slopes (same mesh)")
    for name in ("replay", "defc", "boxskin"):
        p = sub.add_parser(name)
        if name != "boxskin":
            p.add_argument("--run", type=Path, required=True)
        p.add_argument("--means", type=Path, required=True)
        p.add_argument("--src-root", required=True)
        p.add_argument("--out", type=Path, required=True)
    r = sub.add_parser("read", help="the table: rows, gates, predicted against measured")
    r.add_argument("--run", type=Path, required=True)
    r.add_argument("--long", type=Path, required=True, help="dir of the T61 long read (rebase/table.json)")
    r.add_argument("--nodal", type=Path, required=True, help="dir of l5tw_t65_nodal measure / flex / table products")
    r.add_argument("--replay", type=Path, default=None)
    r.add_argument("--defc", type=Path, default=None)
    r.add_argument("--boxskin", type=Path, default=None)
    r.add_argument("--gates", type=Path, default=None)
    r.add_argument("--closing", type=Path, default=REPO / "logs/l5_twoway/t92/closing_table.json")
    r.add_argument("--title", default="L5 T107 reading")
    r.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return {"gates": cmd_gates, "replay": cmd_replay, "defc": cmd_defc, "boxskin": cmd_boxskin, "read": cmd_read}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
