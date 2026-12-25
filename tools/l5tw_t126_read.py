"""L5 T126 reading (odd/tasks/l5-two-way.md L275): the pre-set ``logs/l5_twoway/t126/README.md`` as code.  Written before any coupled run of the task.  Nothing under ``src/`` changes and no rule, row, band or prediction is defined here
that the README does not state.

    B=logs/l5_twoway/t126
    scripts/aeroenv.sh python tools/l5tw_t126_read.py gates --case C --run RUN                  # login node: health gates (README 4) and the fed W rows (README 1) -> B/C/gates.json
    # compute node, the two ring runs only (it builds the participant of the cut case of the same mesh: about 5 min at N20, 9 min at N30):
    PYTHONPATH=$SNAP/src scripts/aeroenv.sh python -u tools/l5tw_t126_read.py post --case ring_nN --run RUN --src-root $SNAP/src   # -> B/ring_nN/post.json
    #   as a job: sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:20:00 --wrap="<that command>", TMPDIR=$SCRATCH/tmp/l5_t126/job-<id> (rehearsed: 5:04 at N20, 8:37 at N30)
    scripts/aeroenv.sh python tools/l5tw_t126_read.py table                                     # B/RESULT.md, B/result.json from the files above

Row values: ``l5tw_t5_report.run_means`` (the function behind the closing table's W rows: last whole revolution, every fourth window, sectional csv minus the rigid twin's reference twist, linear between strip radii).  Health:
``l5tw_t61_health``, ``logs/l5_twoway/t22/health.py`` and ``l5tw_t107_read.health_verdict``.  Mean nodal field: ``l5tw_t5f_core.snapshot_mean_fields``.  Flat cut: the participant's own operators
(``section_contour.flat_cut_rotation_operator`` at its strip centres).  Classes: ``l5tw_t107_read.reread`` (``l5tw_t92_pred.row_class``).

REFUSAL: a run whose gates fail has no value in any table and no label is given to a row that needs it; there is no option to override this.  Two readings of README 4 made here: an absent ``bem_root_failures.csv`` fails
(gate 4), and ``not observable`` rows inside 54 - 60 s fail too (gate 2 asks for no converged failure there, which such a record cannot show).  W3 is listed, never labelled.

Exit codes: 0; 3 the pre-set hash (rev1 line) does not match; 5 aeroelast not imported from --src-root; 6 gates failed (``gates``) or at least one run not readable (``table``); the products are written in both cases.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t126_cases as CASES  # noqa: E402

BASE = REPO / "logs/l5_twoway/t126"
REF_RUN = CASES.REF_CASE.parent
CLOSING = REPO / "logs/l5_twoway/t92/closing_table.json"
RIGID = {20: REPO / "logs/l5_twoway/t23/rigid_cone_N20_t23.json", 30: REPO / "logs/l5_twoway/t69/rigid_cone_N30_t69.json"}
WINDOWS = 6000
ROWS = {"W1": "0.6", "W2": "0.8", "W3": "0.95"}
JUDGED = ("W1", "W2")
MESH_BAND_DEG = 0.05  # README 3 (T123 / T125 engineering band)
STATIC_UPPER = {("ring", "W1"): 0.02, ("ring", "W2"): 0.13, ("flat_cut", "W1"): 0.02, ("flat_cut", "W2"): 0.04}  # README 3, upper end of the predicted range
PREDICTED_SUPPORTED = {("ring", "W1"): True, ("ring", "W2"): False, ("flat_cut", "W1"): True, ("flat_cut", "W2"): True}
SUPPORTED, NOT_SUPPORTED = "mesh-supported at two meshes", "NOT mesh-supported, no statement"
RUNS = {"ring": ("ring_n20", "ring_n30"), "flat_cut": ("cut_n20", "cut_n30")}
_CUT_LINE = re.compile(r"BEM twist estimator flat_cut: (\d+) of (\d+) strips")
_CUT_WARN = re.compile(r"BEM twist estimator flat_cut: no skin element is cut at the centre of strips \[([0-9, ]*)\]")


# ---------------------------------------------------------------------------------------------------------------- pure
def bracket(r, x: float) -> tuple[int, int]:
    """The two strips the station ``x R`` is interpolated between."""
    import l5tw_t5_core as C5

    hi = int(np.clip(np.searchsorted(np.asarray(r, float), x * C5.R_ROTOR, side="left"), 1, len(r) - 1))
    return hi - 1, hi


def estimator_gate(log: str, estimator: str, r) -> dict:
    """README 4 (5): the construction line of ``fluid.log`` and the fallback strips, none of which may bracket 0.6 R or 0.8 R."""
    line, warn = _CUT_LINE.search(log), _CUT_WARN.search(log)
    fallback = [int(x) for x in warn.group(1).split(",") if x.strip()] if warn else []
    out = {"name": f"estimator line of fluid.log ({estimator})", "line": line.group(0) if line else None, "fallback_strips": fallback, "blocked_rows": []}
    if estimator == "ring":
        return out | {"pass": line is None}
    consistent = line is not None and int(line.group(2)) == len(r) and int(line.group(2)) - int(line.group(1)) == len(fallback)
    return out | {"pass": bool(consistent), "blocked_rows": [w for w in JUDGED if set(bracket(r, float(ROWS[w]))) & set(fallback)]}


def value(gates: dict | None, row: str) -> tuple[float | None, str | None]:
    """``(value, None)`` or ``(None, reason)``: the only access to a run's row, so that a failed gate cannot be read past."""
    if gates is None:
        return None, "no run read"
    if gates["failed"]:
        return None, "health gates failed: " + "; ".join(gates["failed"])
    if row in gates["blocked_rows"]:
        return None, "a fallback strip brackets this station"
    v = gates["twist"][row]
    return (float(v), None) if math.isfinite(v) else (None, "no value")


def mesh_rule(estimator: str, row: str, v20: float, v30: float) -> dict:
    """README 3 on one row, unrounded."""
    d = abs(v30 - v20)
    ok = d <= MESH_BAND_DEG
    limit = 2.0 * STATIC_UPPER[estimator, row]
    return {"d_mesh_deg": d, "band_deg": MESH_BAND_DEG, "supported": ok, "label": SUPPORTED if ok else NOT_SUPPORTED, "predicted_supported": PREDICTED_SUPPORTED[estimator, row], "prediction_hit": ok == PREDICTED_SUPPORTED[estimator, row],
            "finding_limit_deg": limit, "finding": d > limit}


def compare(v: float, base: float, q0: float) -> dict:
    """Nearer to or farther from the reference than ``base``: the change of ``abs(value - q0)``."""
    c = abs(v - q0) - abs(base - q0)
    return {"baseline_deg": base, "change_of_abs_gap_deg": c, "word": "nearer" if c < 0 else "farther" if c > 0 else "equal"}


def judge(gates: dict, posts: dict, closing: dict) -> dict:
    """The table of README 3 and the separation of README 2 over ``{case: gates.json}`` and ``{ring case: post.json}``."""
    ref = {r["id"]: r for r in closing["rows"] if r["id"] in ROWS}
    q0 = {w: ref[w]["q0"]["style0R"] for w in ROWS}
    old = {w: {20: ref[w]["ours_n20"], 30: ref[w]["ours_n30"]} for w in ROWS}
    runs = [g["run"] for g in gates.values() if g is not None]
    if len(set(runs)) != len(runs):
        raise ValueError("the same run directory is given for two cases")
    doc: dict = {"q0_style0R": q0, "runs": {}, "rows": {}, "separation": {}}
    for case in CASES.CASES:
        g = gates.get(case)
        if g is not None and g["case"] != case:
            raise ValueError(f"{case}: gates.json is of case {g['case']}")
        doc["runs"][case] = {"run": g and g["run"], "readable": bool(g is not None and not g["failed"]), "failed": g["failed"] if g else ["no run read"], "fallback_strips": g and g["fallback_strips"]}
    support: dict = {}
    for est, cases in RUNS.items():
        for w in ROWS:
            vals = {c: value(gates.get(c), w) for c in cases}
            e: dict = {"values_deg": {c: v[0] for c, v in vals.items()}, "not_read": {c: v[1] for c, v in vals.items() if v[1]}, "gap_deg": {c: None if v[0] is None else v[0] - q0[w] for c, v in vals.items()}}
            if w not in JUDGED:
                e["label"] = "NOT REPORTABLE (L274): listed, not judged"
            elif e["not_read"]:
                e["label"] = "NOT READ"
            else:
                e |= mesh_rule(est, w, vals[cases[0]][0], vals[cases[1]][0])
                support[est, w] = e["supported"]
            doc["rows"][f"{est}/{w}"] = e
    for (est, w), ok in support.items():
        if not ok:
            continue
        e = doc["rows"][f"{est}/{w}"]
        e["statements"] = []
        for case in RUNS[est]:
            n = CASES.CASES[case][0]
            v = e["values_deg"][case]
            bases = [("closing table (pre-fix mesher, ring)", old[w][n], abs(old[w][30] - old[w][20]) <= MESH_BAND_DEG)]
            if est == "flat_cut" and ("ring", w) in support:
                bases.append(("ring run, same mesh", doc["rows"][f"ring/{w}"]["values_deg"][f"ring_n{n}"], support["ring", w]))
            e["statements"] += [{"mesh": f"N{n}", "baseline": name, "baseline_mesh_supported": bool(s)} | compare(v, b, q0[w]) for name, b, s in bases]
    for n in (20, 30):
        ring, cut, p = gates.get(f"ring_n{n}"), gates.get(f"cut_n{n}"), posts.get(f"ring_n{n}")
        if ring is None or ring["failed"] or p is None:
            doc["separation"][f"N{n}"] = {"read": False, "reason": "ring run not readable" if ring is None or ring["failed"] else "no post-process read"}
            continue
        if p["run"] != ring["run"]:
            raise ValueError(f"ring_n{n}: post.json is of {p['run']}, gates.json of {ring['run']}")
        if not p["pass"]:
            doc["separation"][f"N{n}"] = {"read": False, "reason": "gate failed: " + ", ".join(k for k, g in p["gates"].items() if not g["pass"])}
            continue
        s: dict = {"read": True, "rows": {}}
        for w in ROWS:
            fed_cut = value(cut, w)[0]
            fc, rg = p["flat_cut"][w], p["ring"][w]
            s["rows"][w] = {"ring_fed": ring["twist"][w], "ring_of_F": rg, "flat_cut_of_F": fc, "change_of_read": fc - rg, "change_of_load": None if fed_cut is None else fed_cut - fc, "sampling_offset": ring["twist"][w] - rg}
        doc["separation"][f"N{n}"] = s
    if all(doc["separation"][k]["read"] for k in ("N20", "N30")):
        doc["post_process_d_mesh_deg"] = {w: abs(posts["ring_n30"]["flat_cut"][w] - posts["ring_n20"]["flat_cut"][w]) for w in JUDGED}
    return doc


def _f(x, spec="+.4f") -> str:
    return "-" if x is None else format(x, spec)


def render(doc: dict, title: str) -> str:
    L = [f"# {title}", "", "Rule: `README.md` (pre-set, rev 1). Two meshes are not a convergence proof. No class, band, default or estimator changes; nothing is said about 0.95 R; T116 is open.", "", "## Runs", "", "| case | run | readable | failed gates | fallback strips |", "|---|---|---|---|---|"]
    L += [f"| {c} | {r['run'] or '-'} | {'yes' if r['readable'] else 'NO'} | {'; '.join(r['failed']) or 'none'} | {r['fallback_strips'] if r['fallback_strips'] is not None else '-'} |" for c, r in doc["runs"].items()]
    L += ["", "## Mesh rule, fed read (deg)", "", "| estimator / row | N20 | N30 | gap to 0R N20 | N30 | d_mesh | label | predicted label | above twice the static figure |", "|---|---|---|---|---|---|---|---|---|"]
    for k, e in doc["rows"].items():
        a, b = (e["values_deg"][c] for c in RUNS[k.split("/")[0]])
        ga, gb = (e["gap_deg"][c] for c in RUNS[k.split("/")[0]])
        tail = f"{e['d_mesh_deg']:.4f} | {e['label']} | {'hit' if e['prediction_hit'] else 'MISS'} | {'FINDING' if e['finding'] else 'no'} (limit {e['finding_limit_deg']:.2f})" if "d_mesh_deg" in e else f"- | {e['label']} | - | -"
        L.append(f"| {k} | {_f(a)} | {_f(b)} | {_f(ga)} | {_f(gb)} | {tail} |")
    L += ["", "## Nearer or farther (mesh-supported rows only)", ""]
    st = [(k, s) for k, e in doc["rows"].items() for s in e.get("statements", [])]
    L += [f"- {k}, {s['mesh']}: {s['word']} {'to' if s['word'] == 'equal' else 'than'} the {s['baseline']} (absolute gap {s['change_of_abs_gap_deg']:+.4f} deg)" + ("" if s["baseline_mesh_supported"] else "; that baseline is itself NOT mesh-supported") for k, s in st] or ["None."]
    L += ["", "## Change of the read and of the load (F = mean field of the ring run, deg)", "", "| mesh / row | ring fed | ring(F) | flat cut(F) | read: flat cut(F) - ring(F) | load: cut run fed - flat cut(F) | sampling offset |", "|---|---|---|---|---|---|---|"]
    for n, s in doc["separation"].items():
        if not s["read"]:
            L.append(f"| {n} | not read: {s['reason']} | | | | | |")
            continue
        L += [f"| {n} {w}{' (not reportable)' if w not in JUDGED else ''} | " + " | ".join(_f(r[k]) for k in ("ring_fed", "ring_of_F", "flat_cut_of_F", "change_of_read", "change_of_load", "sampling_offset")) + " |" for w, r in s["rows"].items()]
    if "post_process_d_mesh_deg" in doc:
        L += ["", "Post-process flat cut, abs(N30 - N20), information, no label: " + ", ".join(f"{w} {v:.4f}" for w, v in doc["post_process_d_mesh_deg"].items())]
    L += ["", "## Other rows against 0R, information only, not judged again", ""]
    info = doc.get("information", {})
    L += ["| case | row | definition | ours | 0R | gap | T92 class |", "|---|---|---|---|---|---|---|"] + [f"| {c} | {r['id']} | {r['definition']} | {r['ours']:.6g} | {r['reads']['style0R']['q0']:.6g} | {r['reads']['style0R']['gap']:+.4g} | {r['reads']['style0R']['class']} |" for c, rows in info.items() for r in rows] if info else ["No long read found."]
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------------------------------------------- steps
def preset_ok(base: Path = BASE) -> bool:
    want = [ln.split()[0] for ln in (base / "preset_sha256.txt").read_text().splitlines() if ln.split()[1:] == ["README.md", "rev1"]]
    return want == [hashlib.sha256((base / "README.md").read_bytes()).hexdigest()]


def write(path: Path, doc) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=1, default=float) + "\n")


def cmd_gates(a) -> int:
    import l5tw_t5_report as R5
    import l5tw_t5f_core as F5
    import l5tw_t61_health as H61
    import l5tw_t107_read as T107

    run, out = a.run.resolve(), a.base / a.case
    out.mkdir(parents=True, exist_ok=True)
    n, est = CASES.CASES[a.case]
    text = lambda p: p.read_text(errors="replace") if p.exists() else ""  # noqa: E731
    jid = run.name.rsplit("-", 1)[-1]
    logs = sorted(BASE.glob(f"run-*-{jid}.out"))
    slurm, proof = text(logs[0]) if len(logs) == 1 else "", text(run / "proof.out").splitlines()
    expected = (BASE / f"expected_case_diff_{a.case}.txt").read_text()
    try:
        same_case = CASES.check(CASES.REF_CASE, run / "case", expected)
    except OSError:
        same_case = False
    gates = [T107.job_state(run),
             {"name": "SLURM log: both participants exit 0, COMPLETE", "pass": "fluid exit 0, solid exit 0" in slurm and f"T126 {a.case} COMPLETE" in slurm.splitlines(), "log": [str(p) for p in logs]},
             {"name": "in-job proof T126 PROOF OK", "pass": "T126 PROOF OK" in proof},
             {"name": "case = production case + exactly the recorded lines", "pass": bool(same_case)}]
    with contextlib.redirect_stdout(io.StringIO()):
        H61.main(["--run", str(run), "--ref", str(a.ref), "--windows", str(WINDOWS), "--out", str(out / "health_t61.json")])
    subprocess.run([sys.executable, "-I", str(REPO / "logs/l5_twoway/t22/health.py"), f"ref={a.ref}", f"head={run}", "--json", str(out / "health_t22.json")], capture_output=True, text=True, check=True)
    h61, h22 = json.loads((out / "health_t61.json").read_text()), json.loads((out / "health_t22.json").read_text())["head"]
    root = T107.root_failure_status(run)
    health = T107.health_verdict(h61, h22, root)
    health["name"] = "health (T61 verdict and drift)"
    health["pass"] = bool(health["pass"] and abs(h61["new"]["t_end"] - 60.0) < 1e-6)
    gates += [health, {"name": "root-search failures recorded and observable", "pass": not root["unknown"], "status": root["status"]}]
    rigid = json.loads(RIGID[n].read_text())
    fluid = text(run / "fluid.log")
    gates.append(estimator_gate(fluid, est, rigid["r_m"]))
    means = R5.run_means(run, rigid)
    tw = means["twist"]
    failed = [g["name"] for g in gates if not g["pass"]]
    try:
        mesh = F5.coupling_mesh(fluid)
    except ValueError:
        mesh = None
    write(out / "gates.json", {"case": a.case, "estimator": est, "n": n, "run": str(run), "ref": str(a.ref), "gates": gates, "failed": failed, "fallback_strips": gates[-1]["fallback_strips"], "blocked_rows": gates[-1]["blocked_rows"],
                               "coupling_mesh": mesh, "rigid": str(RIGID[n]), "twist": {w: tw["at_rR"][x] for w, x in ROWS.items()}, "twist_windows": tw["n_windows"], "strip_r_m": tw["r_ref_m"], "strip_twist_deg": tw["elastic_deg"]})
    for g in gates:
        print(("PASS " if g["pass"] else "FAIL ") + g["name"])
    print(f"{a.case}: " + ("READABLE" if not failed else "NOT READABLE, its rows are not judged") + f"; root-search failures: {root['status']}; fallback strips {gates[-1]['fallback_strips']}")
    return 6 if failed else 0


def cmd_post(a) -> int:
    import aeroelast
    import yaml
    from scipy.spatial import cKDTree

    from aeroelast.cli.run_bem_fsi import _build_mesh
    from aeroelast.solvers.bem import fsi_participant as fp
    from aeroelast.solvers.bem import section_contour as sc

    files = [aeroelast.__file__, fp.__file__, sc.__file__]
    print("IMPORT PROOF", *files, flush=True)
    if not all(Path(f).resolve().is_relative_to(a.src_root.resolve()) for f in files):
        return 5
    import l5tw_t5_core as C5
    import l5tw_t5_report as R5
    import l5tw_t5f_core as F5
    import l5tw_t68_profiles as P68

    n, est = CASES.CASES[a.case]
    if est != "ring":
        raise SystemExit("the post-process read is of the ring runs (README 2)")
    run = a.run.resolve()
    times = F5.snapshot_times(60.0, 2.0)
    field = F5.snapshot_mean_fields(run, times)
    path = REPO / f"cases/l5_twoway_rated/t126_cut_n{n}/fluid.yaml"
    cfg = yaml.safe_load(path.read_text())
    cmesh, viz, _ep = _build_mesh(cfg, path)
    p = fp.build_from_config(cmesh, cfg, viz_mesh=viz, element_properties=None)
    dist, j = cKDTree(field["X"]).query(p._ref_coords)
    U = field["U"][j]
    rigid = json.loads(RIGID[n].read_text())
    fed = R5.run_means(run, rigid)["twist"]
    table = p._section_kinematics_table(U)
    deg = lambda v: float("nan") if v is None else float(np.degrees(v))  # noqa: E731
    k_all = range(len(p._ref_r))
    ring = np.array([deg(p._section_rotation(U, np.asarray(p._strip_ring_indices[k]), table)) for k in k_all])
    cut = np.array([deg(p._strip_rotation(U, k, table)) for k in k_all])
    r = np.asarray(rigid["r_m"], float)
    at = lambda prof: {w: C5.at_rR(r, prof, float(x)) for w, x in ROWS.items()}  # noqa: E731
    ring_at, fed_at, d = at(ring), {w: fed["at_rR"][x] for w, x in ROWS.items()}, ring - np.asarray(fed["elastic_deg"], float)
    out_half = r >= 0.5 * C5.R_ROTOR
    b0a = P68.gate_b0a({"reread_minus_csv_station": max(abs(ring_at[w] - fed_at[w]) for w in ROWS), "max_abs_reread_minus_csv_strips_ge_0.5R": float(np.abs(d[out_half]).max())})
    same_ref = max(float(np.abs(np.asarray(p._ref_r) - r).max()), float(np.abs(np.degrees(p._ref_twist) - np.asarray(rigid["twist_ref_deg"])).max()))
    gates = {"nodes": {"pass": bool(dist.max() <= a.tol and len(np.unique(j)) == len(j)), "max_distance_m": float(dist.max()), "tolerance_m": a.tol, "n": len(j)},
             "rigid twin": {"pass": bool(same_ref <= 1e-9 and float(rigid["twist_mesh_to_bem"]) == float(p._twist_mesh_to_bem)), "max_difference": same_ref}, "G-B0a": b0a}
    doc = {"case": a.case, "run": str(run), "times": times, "imports": files, "section_contour_sha256": hashlib.sha256(Path(sc.__file__).read_bytes()).hexdigest(), "participant": str(path), "gates": gates, "pass": all(g["pass"] for g in gates.values()),
           "flat_cut_fallback_strips": list(p.flat_cut_fallback_strips), "ring": ring_at, "flat_cut": at(cut), "strip_r_m": r.tolist(), "strip_centres_m": np.asarray(p._strip_centres).tolist(), "strip_ring_deg": ring.tolist(), "strip_flat_cut_deg": cut.tolist()}
    write(a.base / a.case / "post.json", doc)
    print(json.dumps({k: doc[k] for k in ("gates", "pass", "flat_cut_fallback_strips", "ring", "flat_cut")}, indent=1))
    return 0


def information(base: Path, gates: dict, closing: dict) -> dict:
    """P / R / F / E rows (and the nodal D rows when their table exists) of the readable runs, from the existing tools' products."""
    import l5tw_t68_inventory as INV
    import l5tw_t107_read as T107

    out = {}
    for case, g in gates.items():
        reb, nod = base / case / "long/rebase/table.json", base / case / "nodal/table.json"
        if g is None or g["failed"] or not reb.exists():
            continue
        report = json.loads((base / case / "long/report.json").read_text())
        source = (report.get("base", report)["runs"]["n20"])["run_dir"]
        if Path(source).resolve() != Path(g["run"]):
            raise ValueError(f"{case}: the long read is of {source}")
        rows = [r for r in json.loads(reb.read_text())["rows"] if r["id"] not in ROWS]
        if nod.exists():
            table = json.loads(nod.read_text())
            if Path(table["run"]).resolve() != Path(g["run"]):
                raise ValueError(f"{case}: the nodal table is of {table['run']}")
            rows = INV.build(rows, table)
        else:  # without the nodal table the D rows are only the diagnostic integral: left out rather than shown under the wrong definition
            rows = [r | {"definition": INV.DEF_CCB} for r in rows if not r["id"].startswith("D")]
        out[case] = T107.reread(rows, closing)
    return out


def cmd_table(a) -> int:
    load = lambda p: json.loads(p.read_text()) if p.exists() else None  # noqa: E731
    gates = {c: load(a.base / c / "gates.json") for c in CASES.CASES}
    posts = {c: load(a.base / c / "post.json") for c in RUNS["ring"]}
    closing = json.loads(CLOSING.read_text())
    doc = judge(gates, posts, closing)
    doc["information"] = information(a.base, gates, closing)
    doc["preset_rev1_sha256"] = hashlib.sha256((BASE / "README.md").read_bytes()).hexdigest()
    write(a.base / "result.json", doc)
    text = render(doc, a.title)
    (a.base / "RESULT.md").write_text(text)
    print(text)
    return 0 if all(r["readable"] for r in doc["runs"].values()) else 6


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("gates", cmd_gates), ("post", cmd_post), ("table", cmd_table)):
        p = sub.add_parser(name)
        p.set_defaults(fn=fn)
        p.add_argument("--base", type=Path, default=BASE, help="folder of the products (another one for a rehearsal)")
        if name == "table":
            p.add_argument("--title", default="L5 T126 RESULT: ring and flat cut, N20 and N30")
            continue
        p.add_argument("--case", choices=tuple(CASES.CASES), required=True)
        p.add_argument("--run", type=Path, required=True)
        if name == "gates":
            p.add_argument("--ref", type=Path, default=REF_RUN)
        else:
            p.add_argument("--src-root", type=Path, required=True)
            p.add_argument("--tol", type=float, default=1e-5, help="m; the solid's vtu points minus U against the participant's nodes")
    a = ap.parse_args(argv)
    if not preset_ok():
        print("the pre-set README.md does not match its rev1 hash: not reading")
        return 3
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
