"""L5 T81 (odd/tasks/l5-two-way.md T78 / L193 (2); odd/tasks/l5-causal-study.md H.2 test 3; README logs/l5_twoway/t81/README.md sections 3-5): is the W2 (0.8 R twist) mesh dependence a property of the
RING READ or of the structure?  Stored fields and per-ring reads only: no solve, no coupled run, no production change, no band.

The definitions, the gates and the reading rule are the PRE-SET of the README (written before any number); this tool implements them and nothing else::

    # 1. N15 ring structure (SLURM, sequana_cpu_dev, --ntasks=8 only; T33 ``build_structure`` on the run's own case, no solve):  scripts/slurm/l5_t81_build_n15.sbatch
    # 2. login node, one process per mesh (the production ring read of the stored mean field of the T64 / T69 / T70 runs on every physical ring):
    for t in n20 n30 n15; do scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t69/snap/src:$PWD python -u tools/l5tw_t81_ring_sampling.py reads --tag $t; done
    # 3. gates G1-G5 (stored files only), then the ONE comparison (refused with exit 4 when a gate failed or no gate record exists; nothing is written then):
    scripts/aeroenv.sh python -u tools/l5tw_t81_ring_sampling.py gates
    scripts/aeroenv.sh python -u tools/l5tw_t81_ring_sampling.py result

``window_mask`` / ``ring_average``: the "+-1 chord average" (README 3.2-3.3): every physical ring with ``|z - z_c| <= c`` (boundary included), equal weight per ring (the primary read) and, as a reported sensitivity, the
z-tributary weights.  ``classify``: the pre-set reading rule (README 5).  ``row_value``: the interpolation of the W2 row at r/R 0.8 with the strips 38 / 39 replaced (README 3.5).  ``ring_map``: README 3.6.
Exit codes: 0 read; 4 a gate failed / no gate record / a stored input missing."""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402

LOGS = REPO / "logs/l5_twoway"
OUT = LOGS / "t81"
SCRATCH = Path(os.environ.get("SCRATCH", ""))
DEFAULT_SNAP = SCRATCH / "tmp/l5_t69/snap"  # the snapshot of the N30 and N15 runs (README 1)

STRIP, STRIP_PRE = 39, 38  # production strips: 39 carries 0.948 of the W2 row at r/R 0.8 (README 3.1)
ONSET = (93.0, 95.5)  # trailing-edge-panel onset zone [m] (T33 / T35)
R_BAND = (90.0, 95.0)  # the ring-irregularity band of T33 (closed here)
P_AVG, P_AVG_BIG, P_BOX = 0.05, 0.1, 0.01  # README 5, the pre-set of H.2 test 3 [deg]
TOL = {"g1_stated": 5e-5, "g1_recomputed": 1e-3, "g1_rigid": 1e-12, "g2": 2e-3, "g3": 1e-9, "g4": 1e-9, "g5": 1e-12}
N15_COUNTS = {"shell_nodes": 23070, "coupling_nodes": 19803}
STATED_W2 = {"n20": -2.1863, "n30": -2.0692}  # README 4 G1 (i), 4 decimals as given
MESHES = ("n20", "n30", "n15")
MEANS = {"n20": LOGS / "t64/long/means.npz", "n30": LOGS / "t69/long/means.npz", "n15": LOGS / "t70/long/means.npz"}
TABLE = {"n20": LOGS / "t64/long/rebase/table.json", "n30": LOGS / "t69/long/rebase/table.json", "n15": LOGS / "t70/long/rebase/table.json"}
RIGID = {"n20": LOGS / "t5f/rigid_cone_N20.json", "n30": LOGS / "t69/rigid_cone_N30_t69.json", "n15": LOGS / "t70/rigid_cone_N15_t70.json"}
RUN_DIR = {"n15": SCRATCH / "l5_twoway/t70/n15_sv_tight60_t70_kgu_false-11792236"}
RUN_ID = {"n20": "11790528", "n30": "11791945", "n15": "11792236"}
T33_MEANS = {"n20": LOGS / "t24/tight60_false_means.npz", "n30": LOGS / "t28/means.npz"}  # the meshes' T33 fields (G3)
T33_PROFILES = LOGS / "t33/profiles.json"
READ = "production skin_arc ring read (T33 Readers, skin wall-length weights, mesh sense, deg)"


# ---------------------------------------------------------------------------------------------------------------- pure arithmetic
def within(value: float, tol: float) -> bool:
    """``|value| <= tol`` (boundary included); a NaN is never within."""
    return bool(np.isfinite(value) and abs(value) <= tol)


def window_mask(z, zc: float, c: float) -> np.ndarray:
    """The rings of the "+-1 chord" window: ``|z - zc| <= c``, boundary included (README 3.2)."""
    return np.abs(np.asarray(z, float) - zc) <= c


def tributary_lengths(z, zc: float, c: float) -> np.ndarray:
    """z-tributary length of every ring of ``z`` inside the window: half the distance to each neighbouring ring, the outer halves cut at ``zc -+ c`` (README 3.3); rings outside the window get 0."""
    z = np.asarray(z, float)
    lo = np.concatenate([[z[0]], 0.5 * (z[1:] + z[:-1])])
    hi = np.concatenate([0.5 * (z[1:] + z[:-1]), [z[-1]]])
    w = np.clip(np.minimum(hi, zc + c) - np.maximum(lo, zc - c), 0.0, None)
    return np.where(window_mask(z, zc, c), w, 0.0)


def ring_average(z, v, zc: float, c: float) -> dict:
    """The ring-averaged read of ``v`` over the window ``|z - zc| <= c`` (README 3.2-3.3): ``mean`` = equal weight per ring (the primary read), ``mean_z`` = z-tributary weights (sensitivity);
    NaN reads are dropped from both and counted.  ``z`` must ascend; an empty window is an error."""
    z, v = np.asarray(z, float), np.asarray(v, float)
    if z.shape != v.shape or np.any(np.diff(z) < 0):
        raise ValueError("ring heights must ascend and match the reads")
    win = window_mask(z, zc, c)
    if not win.any():
        raise ValueError(f"no ring in the window {zc - c:.3f} .. {zc + c:.3f} m")
    ok = win & np.isfinite(v)
    wz = tributary_lengths(z, zc, c)
    out = {"n_window": int(win.sum()), "n_nan": int((win & ~np.isfinite(v)).sum()), "n_used": int(ok.sum()), "z_from": float(z[win][0]), "z_to": float(z[win][-1]), "weights_z": wz[ok].tolist()}
    out["mean"] = float(v[ok].mean()) if ok.any() else math.nan
    out["mean_z"] = float((wz[ok] * v[ok]).sum() / wz[ok].sum()) if ok.any() and wz[ok].sum() > 0 else math.nan
    return out


def classify(d_avg: float, d_box: float) -> dict:
    """The pre-set reading of H.2 test 3 (README 5), each prediction judged on its own and then the reading; boundaries included (``<= 0.05``, ``<= 0.01``, ``>= 0.1``)."""
    if not (np.isfinite(d_avg) and np.isfinite(d_box)):
        raise ValueError("the differences must be finite to be classified")
    a, b = abs(d_avg), abs(d_box)
    p_avg, p_box = ("HELD" if a <= P_AVG else "REFUTED"), ("HELD" if b <= P_BOX else "REFUTED")
    if a >= P_AVG_BIG:
        reading, text = "R-b", "the TE-mode amplitude itself depends on N (pre-written for |N20 - N30| >= 0.1 deg of the averaged read)"
    elif a <= P_AVG and b <= P_BOX:
        reading, text = "R-a", "predictions HELD: the single-ring N20 - N30 difference at the strip is a property of the ring sampling (H-C); the averaged read does not depend on N beyond 0.05 deg"
    elif a <= P_AVG:
        reading, text = "R-d", "the box prediction is REFUTED (|N20 - N30| of the box read > 0.01 deg); the pre-set assigns no further reading"
    else:
        reading, text = "R-c", "between the two pre-written outcomes (0.05 < |N20 - N30| < 0.1 deg): not decided by the pre-set"
    return {"d_avg": d_avg, "d_box": d_box, "p_avg": p_avg, "p_box": p_box, "reading": reading, "text": text}


def row_value(r, prof, rR: float, repl: dict, R: float = C5.R_ROTOR) -> float:
    """The row read at r/R ``rR`` (``C5.at_rR``, linear on the rigid twin's ``r``) of the strip profile ``prof`` with the strips of ``repl`` ({index: value}) replaced; ``prof`` is not modified."""
    v = np.array(prof, float)
    for i, x in repl.items():
        v[i] = x
    return C5.at_rR(r, v, rR, R)


def ring_map(z, n_skin, n_junctions, zc: float, c: float, z_strip38: float, z_point: float) -> dict:
    """Where the rings fall (README 3.6): window count and spacing, rings of the window inside the onset zone, the z 90-95 m irregularity counts (T33 definitions) and the three rings nearest to ``zc``."""
    z, ns, nj = np.asarray(z, float), np.asarray(n_skin, int), np.asarray(n_junctions, int)
    win = window_mask(z, zc, c)
    dz = np.diff(z[win])
    change = np.concatenate([[False], np.diff(ns) != 0])
    band = (z >= R_BAND[0]) & (z <= R_BAND[1])
    near = np.argsort(np.abs(z - zc), kind="stable")[:3]
    return {"n_rings": int(len(z)), "zc": zc, "c": c, "z_strip38": z_strip38, "z_point_0.8R": z_point, "n_window": int(win.sum()),
            "window_spacing": {"min": float(dz.min()), "median": float(np.median(dz)), "max": float(dz.max())} if len(dz) else None,
            "n_window_in_onset": int((win & (z >= ONSET[0]) & (z <= ONSET[1])).sum()), "zc_minus_onset_start": zc - ONSET[0],
            "z90_95": {"n_rings": int(band.sum()), "n_skin_changes": int((change & band).sum()), "n_not_4_junctions": int(((nj != 4) & band).sum())},
            "nearest3": [{"z": float(z[i]), "offset": float(z[i] - zc), "n_skin": int(ns[i]), "n_junctions": int(nj[i])} for i in near]}


def mesh_numbers(d: dict, r_m) -> dict:
    """Everything of README 3.2-3.6 for one mesh from its per-ring reads ``d`` (keys as ``reads`` writes them)."""
    z = np.array(d["z"], float)
    sz = np.array(d["strip_z"], float)
    zc, c = float(sz[STRIP]), float(d["chord39"])
    avg = ring_average(z, d["skin_arc"], zc, c)
    pre = ring_average(z, d["skin_arc"], float(sz[STRIP_PRE]), float(d["chord38"]))
    prof = np.array(d["strip_skin_arc"], float)
    return {"zc": zc, "c": c, "n_window": avg["n_window"], "n_nan": avg["n_nan"], "n_used": avg["n_used"], "A": avg["mean"], "A_z": avg["mean_z"], "A38": pre["mean"], "A38_z": pre["mean_z"],
            "s": float(prof[STRIP]), "b": float(d["strip_box"][STRIP]), "w2_avg": row_value(r_m, prof, 0.8, {STRIP_PRE: pre["mean"], STRIP: avg["mean"]}),
            "w2_avg_z": row_value(r_m, prof, 0.8, {STRIP_PRE: pre["mean_z"], STRIP: avg["mean_z"]}), "w2_single": row_value(r_m, prof, 0.8, {}),
            "ring_map": ring_map(z, d["n_skin"], d["n_junctions"], zc, c, float(sz[STRIP_PRE]), 0.8 * C5.R_ROTOR - C5.R_HUB)}


def evaluate(data: dict, r_m) -> dict:
    """The ONE comparison (README 5) from the per-ring reads of ``n20`` and ``n30`` (``n15`` optional, reported only): ``d_avg``, ``d_box``, the single-ring difference, the row mapping and the classification."""
    pm = {k: mesh_numbers(data[k], r_m) for k in data}
    a, b = pm["n20"], pm["n30"]
    out = {"per_mesh": pm, "d_avg": a["A"] - b["A"], "d_avg_z": a["A_z"] - b["A_z"], "d_box": a["b"] - b["b"], "d_single": a["s"] - b["s"], "d_w2_avg": a["w2_avg"] - b["w2_avg"],
           "d_w2_avg_z": a["w2_avg_z"] - b["w2_avg_z"], "d_w2_single": a["w2_single"] - b["w2_single"]}
    out["classification"] = classify(out["d_avg"], out["d_box"])
    if "n15" in pm:
        c = pm["n15"]
        out["n15"] = {"A": c["A"], "b": c["b"], "s": c["s"], "w2_avg": c["w2_avg"], "n15_minus_n20": c["A"] - a["A"], "n30_minus_n15": b["A"] - c["A"], "box_n15_minus_n20": c["b"] - a["b"],
                      "box_n30_minus_n15": b["b"] - c["b"], "single_n15_minus_n20": c["s"] - a["s"], "single_n30_minus_n15": b["s"] - c["s"], "w2_avg_n15_minus_n20": c["w2_avg"] - a["w2_avg"],
                      "w2_avg_n30_minus_n15": b["w2_avg"] - c["w2_avg"]}
    return out


# ---------------------------------------------------------------------------------------------------------------- stages that read stored files
def _t33(tag: str | None, snap: Path):
    """The T33 tool with the snapshot first on the path and, for ``tag``, a field ``<tag>r`` = the mesh's ring structure with the stored mean field of the T64 / T69 / T70 run."""
    import l5tw_t33_twist_diag as T33

    T33.use_snapshot(snap)
    if tag is not None:
        T33.FIELDS[tag + "r"] = (tag, MEANS[tag])
        orig = T33.structure_path
        T33.structure_path = lambda mesh: OUT / "structure_n15.npz" if mesh == "n15" else orig(mesh)
    return T33


def cmd_build_n15(a) -> int:
    """The production participant of the N15 run's own case -> ring / edge structure (T33 ``build_structure``; no solve)."""
    T33 = _t33(None, a.snap)
    import l5tw_t30_delta_split as T30

    return T33.build_structure(T30.Setup(a.run, a.snap), MEANS["n15"], OUT / "structure_n15.npz")


def cmd_reads(a) -> int:
    """The production ``skin_arc`` and the ``box`` reads on every physical ring and on the 53 strip centre rings of the stored mean field of one mesh."""
    T33 = _t33(a.tag, a.snap)
    m = T33.Mesh(a.tag + "r")
    rd = T33.Readers(m)
    cols = list(m.strip_cols)
    strips = {"z": [], "skin_arc": [], "box": []}
    for ring in m.strip_rings:
        z = float(m.Xb[ring, 2].mean())
        r = T33.ring_reads(rd, ring, m.full_ring(ring), z)
        strips["z"].append(z), strips["skin_arc"].append(r["skin_arc"]), strips["box"].append(r["box"])
    rings = {"z": [], "n_skin": [], "n_junctions": [], "skin_arc": [], "box": []}
    for z, skin in m.groups:
        full = m.full_ring(skin)
        r = T33.ring_reads(rd, skin, full, z)
        rings["z"].append(z), rings["n_skin"].append(len(skin)), rings["n_junctions"].append(int((T33.ring_geometry(m, full)["deg"] >= 3).sum()))
        rings["skin_arc"].append(r["skin_arc"]), rings["box"].append(r["box"])
    csv = m.csv_twist_deg()
    ch = m.strips[:, cols.index("chord[m]")]
    doc = {"tag": a.tag, "run": RUN_ID[a.tag], "means": str(MEANS[a.tag].relative_to(REPO)), "read": READ, "aeroelast": sys.modules["aeroelast"].__file__, "shell_nodes": int(len(m.X)),
           "coupling_nodes": int(m.coupling.sum()), "n_physical_rings": len(rings["z"]), "z": rings["z"], "n_skin": rings["n_skin"], "n_junctions": rings["n_junctions"], "skin_arc": rings["skin_arc"],
           "box": rings["box"], "strip_z": strips["z"], "strip_skin_arc": strips["skin_arc"], "strip_box": strips["box"], "strip_csv_deg": csv.tolist(), "chord38": float(ch[STRIP_PRE]),
           "chord39": float(ch[STRIP]), "closure_reread_vs_csv_deg": float(np.nanmax(np.abs(np.array(strips["skin_arc"]) - csv)))}
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / f"rings_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(a.tag, "rings", doc["n_physical_rings"], "closure re-read vs csv [deg]", doc["closure_reread_vs_csv_deg"], "chord39", doc["chord39"])
    return 0


def _j(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def gate_record(name: str, value: float, tol: float) -> dict:
    return {"gate": name, "value": value, "tol": tol, "pass": within(value, tol)}


def cmd_gates(a) -> int:
    """G1-G5 of the README (stored files only); writes ``gates.json`` (``all_pass``, ``failed``)."""
    g: list[dict] = []
    rig = {k: _j(RIGID[k]) for k in MESHES}
    for k in ("n30", "n15"):
        for key in ("r_m", "twist_ref_deg"):
            g.append(gate_record(f"G1 rigid twin {key} {k} vs n20", float(np.max(np.abs(np.array(rig[k][key]) - np.array(rig["n20"][key])))), TOL["g1_rigid"]))
    w2 = {}
    for k in MESHES:
        row = next(r for r in _j(TABLE[k])["rows"] if r["id"] == "W2")
        mz = np.load(MEANS[k])
        s = mz["strips"]
        el = C5.elastic_twist_mesh_deg(s[:, list(mz["strip_cols"]).index("twist[deg]")], np.array(rig[k]["twist_ref_deg"]), float(rig[k]["twist_mesh_to_bem"]))
        rec = C5.at_rR(np.array(rig[k]["r_m"]), el, 0.8)
        w2[k] = {"stored_table_W2": row["ours"], "recomputed_from_means_strips": rec}
        if k in STATED_W2:
            g.append(gate_record(f"G1(i) stored table W2 {k} vs stated {STATED_W2[k]}", row["ours"] - STATED_W2[k], TOL["g1_stated"]))
        g.append(gate_record(f"G1(ii) W2 recomputed from means strips {k} vs stored table", rec - row["ours"], TOL["g1_recomputed"]))
    chords = [float(np.load(MEANS[k])["strips"][STRIP, list(np.load(MEANS[k])["strip_cols"]).index("chord[m]")]) for k in MESHES]
    g.append(gate_record("G4 chord of strip 39 across the three means", max(chords) - min(chords), TOL["g4"]))
    for k in ("n20", "n30"):
        xa, xb = np.load(MEANS[k])["X"], np.load(T33_MEANS[k])["X"]
        g.append(gate_record(f"G3 X of the T64/T69 means vs the T33 means {k} (shape {xa.shape} / {xb.shape})", float(np.max(np.abs(xa - xb))) if xa.shape == xb.shape else math.inf, TOL["g3"]))
    p = _j(T33_PROFILES)
    diff = p["meshes"]["n20"]["strips"]["deg"]["skin_arc"][STRIP] - p["meshes"]["n30"]["strips"]["deg"]["skin_arc"][STRIP]
    g.append(gate_record("G5 own-ring strip-39 difference vs compare.skin_arc.own_ring.diff_deg[39]", diff - p["compare"]["skin_arc"]["own_ring"]["diff_deg"][STRIP], TOL["g5"]))
    g.append(gate_record("G5 rounds to -0.136", round(diff, 3) + 0.136, 1e-12))
    missing = []
    for k in MESHES:
        f = a.dir / f"rings_{k}.json"
        if not f.exists():
            missing.append(str(f))
            continue
        d = _j(f)
        g.append(gate_record(f"G2 re-read vs csv twist, 53 strips, max {k}", d["closure_reread_vs_csv_deg"], TOL["g2"]))
        if k == "n15":
            for key, want in N15_COUNTS.items():
                g.append(gate_record(f"G3 N15 {key} ({d[key]} vs {want})", float(d[key] - want), 0.0))
    failed = [x["gate"] for x in g if not x["pass"]]
    doc = {"all_pass": not failed and not missing, "failed": failed, "missing_inputs": missing, "gates": g, "w2": w2}
    a.dir.mkdir(parents=True, exist_ok=True)
    (a.dir / "gates.json").write_text(json.dumps(doc, indent=1) + "\n")
    for x in g:
        print(("PASS " if x["pass"] else "FAIL ") + f"{x['gate']}: {x['value']:+.3e} (tol {x['tol']:.0e})")
    print("w2", json.dumps(w2))
    print("ALL PASS" if doc["all_pass"] else f"NOT ALL PASS: failed {failed}, missing {missing}")
    return 0 if doc["all_pass"] else 4


def _fmt(x, nd=4):
    return "n/a" if x is None else f"{x:+.{nd}f}"


def render(res: dict, cross: dict | None) -> str:
    pm = res["per_mesh"]
    names = [k for k in MESHES if k in pm]
    L = ["# L5 T81 RESULT tables (generated by tools/l5tw_t81_ring_sampling.py; definitions: README 3, reading rule: README 5)\n"]
    L += ["## Per mesh (PRIMARY data set: production skin_arc read of the stored mean field; mesh sense, deg)\n",
          "| quantity | " + " | ".join(f"{k.upper()} (run {RUN_ID[k]})" for k in names) + " |", "|---|" + "---|" * len(names)]
    for key, lab in (("zc", "z_c strip 39 [m]"), ("c", "chord c [m]"), ("n_window", "rings in the window |W|"), ("n_nan", "NaN rings dropped"), ("A", "A: +-1 chord average (equal weights)"),
                     ("A_z", "A_z: same, z-tributary weights (sensitivity)"), ("s", "s: single-ring strip-39 read"), ("b", "b: box read of the strip-39 ring"), ("A38", "A38 (strip 38 window)"),
                     ("w2_single", "W2 row from the re-read strip profile (own rings)"), ("w2_avg", "W2_avg row with strips 38 / 39 replaced by A38 / A"), ("w2_avg_z", "W2_avg with the z-weighted averages")):
        L.append(f"| {lab} | " + " | ".join((str(pm[k][key]) if key in ("n_window", "n_nan") else _fmt(pm[k][key], 4)) for k in names) + " |")
    c = res["classification"]
    L += ["\n## The ONE comparison (README 5; N20 - N30, first minus second, |.| compared)\n", "| quantity | N20 - N30 [deg] | pre-set | status |", "|---|---|---|---|",
          f"| D_avg: +-1 chord average of skin_arc | {_fmt(res['d_avg'])} | <= 0.05 | {c['p_avg']} |", f"| D_box: box read at the strip | {_fmt(res['d_box'])} | <= 0.01 | {c['p_box']} |",
          f"\nREADING ({c['reading']}): {c['text']}\n", "## Reported, not compared\n", "| quantity | N20 - N30 [deg] |", "|---|---|",
          f"| D_single: single-ring skin_arc at strip 39 (the \"from 0.136\") | {_fmt(res['d_single'])} |", f"| D_avg_z: z-tributary weights | {_fmt(res['d_avg_z'])} |",
          f"| W2 row, re-read strip profile (own rings) | {_fmt(res['d_w2_single'])} |", f"| W2 row with strips 38 / 39 averaged (A38, A) | {_fmt(res['d_w2_avg'])} |",
          f"| W2 row with the z-weighted averages | {_fmt(res['d_w2_avg_z'])} |", "| stored W2 difference of the table (-2.1863 - (-2.0692)) | -0.1171 |"]
    if "n15" in res:
        n = res["n15"]
        L += ["\n## N15 (run 11792236; a convergence point only, no criterion; differences first minus second)\n", "| quantity | N15 - N20 | N30 - N15 |", "|---|---|---|",
              f"| A | {_fmt(n['n15_minus_n20'])} | {_fmt(n['n30_minus_n15'])} |", f"| b (box at strip 39) | {_fmt(n['box_n15_minus_n20'])} | {_fmt(n['box_n30_minus_n15'])} |",
              f"| s (single ring) | {_fmt(n['single_n15_minus_n20'])} | {_fmt(n['single_n30_minus_n15'])} |", f"| W2_avg row | {_fmt(n['w2_avg_n15_minus_n20'])} | {_fmt(n['w2_avg_n30_minus_n15'])} |"]
    L += ["\n## Ring map (README 3.6; no criterion)\n", "| quantity | " + " | ".join(k.upper() for k in names) + " |", "|---|" + "---|" * len(names)]
    rm = {k: pm[k]["ring_map"] for k in names}
    sp = lambda k, s: _fmt(rm[k]["window_spacing"][s], 3) if rm[k]["window_spacing"] else "n/a"  # noqa: E731
    rows = [("physical rings", lambda k: str(rm[k]["n_rings"])), ("z of strip 38 [m]", lambda k: _fmt(rm[k]["z_strip38"], 3)), ("z_c strip 39 [m]", lambda k: _fmt(rm[k]["zc"], 3)),
            ("z of the r/R 0.8 point [m]", lambda k: _fmt(rm[k]["z_point_0.8R"], 3)), ("rings in the window", lambda k: str(rm[k]["n_window"])),
            ("window spacing min / median / max [m]", lambda k: f"{sp(k, 'min')} / {sp(k, 'median')} / {sp(k, 'max')}"),
            ("window rings inside the onset zone 93.0-95.5 m", lambda k: str(rm[k]["n_window_in_onset"])), ("z_c - 93.0 [m]", lambda k: _fmt(rm[k]["zc_minus_onset_start"], 3)),
            ("z 90-95 m: rings", lambda k: str(rm[k]["z90_95"]["n_rings"])), ("z 90-95 m: skin-node-count changes", lambda k: str(rm[k]["z90_95"]["n_skin_changes"])),
            ("z 90-95 m: rings without exactly 4 junctions", lambda k: str(rm[k]["z90_95"]["n_not_4_junctions"])),
            ("3 rings nearest z_c: offset [m] (skin nodes / junctions)", lambda k: "; ".join(f"{x['offset']:+.3f} ({x['n_skin']}/{x['n_junctions']})" for x in rm[k]["nearest3"]))]
    L += [f"| {lab} | " + " | ".join(f(k) for k in names) + " |" for lab, f in rows]
    if cross:
        cc = cross["classification"]
        L += ["\n## Cross-check data set: the same arithmetic on the stored `t33/profiles.json` (OLD runs 11780239 N20 / 11781412 N30; not a second reading)\n", "| quantity | N20 - N30 [deg] | status |", "|---|---|---|",
              f"| D_avg | {_fmt(cross['d_avg'])} | {cc['p_avg']} |", f"| D_box | {_fmt(cross['d_box'])} | {cc['p_box']} |", f"| D_single | {_fmt(cross['d_single'])} | - |",
              f"| D_avg_z | {_fmt(cross['d_avg_z'])} | - |", f"\nReading the same rule would give: ({cc['reading']}) {cc['text']}\n"]
        same = cc["reading"] == c["reading"]
        L.append("Both data sets give the same reading." if same else "THE TWO DATA SETS DISAGREE on the reading (reported; the reading stays the primary one, README 1).")
    return "\n".join(L) + "\n"


def cmd_result(a) -> int:
    """Refuses (exit 4, nothing written) when ``gates.json`` is missing or records a failed gate; otherwise the ONE comparison, ``result.json`` and ``result.md``."""
    gf = a.dir / "gates.json"
    if not gf.exists():
        print(f"REFUSED: no gate record {gf}; run the `gates` stage first", file=sys.stderr)
        return 4
    gates = _j(gf)
    if not gates.get("all_pass"):
        print(f"REFUSED: gates failed {gates.get('failed')} / missing inputs {gates.get('missing_inputs')}; the numbers they guard are not read", file=sys.stderr)
        return 4
    r_m = np.array(_j(RIGID["n20"])["r_m"])
    data = {k: _j(a.dir / f"rings_{k}.json") for k in MESHES if (a.dir / f"rings_{k}.json").exists()}
    res = evaluate(data, r_m)
    p = _j(T33_PROFILES)
    chord = {"chord38": data["n20"]["chord38"], "chord39": data["n20"]["chord39"]}  # G4: identical in the three means files
    old = {k: {"z": p["meshes"][k]["rings"]["z"], "skin_arc": p["meshes"][k]["rings"]["deg"]["skin_arc"], "box": p["meshes"][k]["rings"]["deg"]["box"], "n_skin": p["meshes"][k]["rings"]["n_skin"],
               "n_junctions": p["meshes"][k]["rings"]["n_junctions"], "strip_z": p["meshes"][k]["strips"]["z"], "strip_skin_arc": p["meshes"][k]["strips"]["deg"]["skin_arc"],
               "strip_box": p["meshes"][k]["strips"]["deg"]["box"], **chord} for k in ("n20", "n30")}
    cross = evaluate(old, r_m)
    doc = {"primary": res, "cross_check_t33_profiles": cross, "gates": str(gf.relative_to(REPO)), "definitions": "README 3", "reading_rule": "README 5"}
    (a.dir / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    text = render(res, cross)
    (a.dir / "result.md").write_text(text)
    print(text)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build-n15")
    b.add_argument("--run", type=Path, default=RUN_DIR["n15"])
    b.add_argument("--snap", type=Path, default=DEFAULT_SNAP)
    r = sub.add_parser("reads")
    r.add_argument("--tag", choices=MESHES, required=True)
    r.add_argument("--snap", type=Path, default=DEFAULT_SNAP)
    r.add_argument("--out", type=Path, default=OUT)
    for name in ("gates", "result"):
        s = sub.add_parser(name)
        s.add_argument("--dir", type=Path, default=OUT)
    a = ap.parse_args(argv)
    return {"build-n15": cmd_build_n15, "reads": cmd_reads, "gates": cmd_gates, "result": cmd_result}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
