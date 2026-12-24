"""L5 two-way T121 (odd/tasks/l5-two-way.md T121, user decision L256; pre-set ``logs/l5_twoway/t121/README.md``): the four meshes the shell builder BUILDS but the final quality gate REJECTS (N20_S35, N20_S40,
N30_S35, N30_S40), solved as LABELLED OUT-OF-GATE points under T119's common load.  INFORMATION ONLY: never a verdict of record, never a production mesh.

The chain is T119's, imported (``build_context``, ``common_load``, ``_solve_one``, ``twist_summary``, ``rotation_stats``, ``conserve_gate``, ``verdict``); T119's files, the quality gate, the mesher and everything under ``src/``
are not changed.  The gate is bypassed in THIS process only (:func:`gate_bypassed`), only for the aspect-ratio count T119's scan recorded for that mesh, and the full gate report goes into every product.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l5tw_t121.py locate --out logs/l5_twoway/t121/locate.json                        # step 1: mesh only, from the cached raw arrays, no load, no solve
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t121.py shell --mesh N20_S35 --ops K,Keff --out-dir <dir> [--smoke]
    scripts/aeroenv.sh python tools/l5tw_t121.py snapshot --dir <dir> [--extra <file> ...]
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO))
import l5tw_t119 as D  # noqa: E402

T112, B = D.T112, D.B
T121 = REPO / "logs/l5_twoway/t121"
T119 = REPO / "logs/l5_twoway/t119"
OUT_OF_GATE = ("N20_S35", "N20_S40", "N30_S35", "N30_S40")
CONTROL_MESH = "N20_S30"  # a gate-passing T119 mesh through THIS driver, bypass active: must reproduce T119's stored reads
EXPECTED_AR = {"N20_S35": 41, "N20_S40": 41, "N30_S35": 5, "N30_S40": 5, CONTROL_MESH: 0}  # elements above the gate's aspect limit, T119's scan (logs/l5_twoway/t119/mesh/<mesh>.json)
OPS = ("K", "Keff")
FRACS = ("0.6", "0.8", "0.95")
REFINED_RATIO = 0.95  # a mesh refines a segment iff its mean row spacing there is <= this fraction of S30's
RANK_FLAG = ("CLEAR", "NEAR", "DIRECT")
WITHIN = "WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL"
OUTSIDE = "OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED"
FLAGGED = "NOT ATTRIBUTABLE: READ NEAR AN OFFENDING ELEMENT"


def stamp_of(mesh: str) -> str:
    if mesh == CONTROL_MESH:
        return "CONTROL (gate-passing mesh of T119 through the T121 driver)"
    if mesh not in OUT_OF_GATE:
        raise KeyError(mesh)
    return "OUT-OF-GATE: rejected by the final quality gate (aspect ratio above 10); information only, never a verdict of record, never a production mesh"


def product_name(mesh: str, op: str) -> str:
    return f"shell_{mesh}_{stamp_of(mesh).split(':')[0].split(' ')[0]}_{op}.json"


def check_preset() -> str:
    """README.md and every ``README_addendum*.md`` of T121 must match their recorded hashes (exit 3 otherwise); returns the README's hash."""
    pairs = [(T121 / "README.md", T121 / "preset_sha256.txt")]
    pairs += [(p, T121 / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(T121.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if not doc.exists() or not h.exists() or hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T121 is missing or does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(pairs[0][0].read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------------------------- the offending elements and the bypass
def offending_elements(arrays: dict, x: np.ndarray, limit: float = 10.0) -> list[dict]:
    """Every element whose aspect ratio at the coordinates ``x`` exceeds ``limit`` (the gate's own metric, ``element_metrics``): where it is and its shortest / longest edge."""
    from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import element_metrics

    x, el = np.asarray(x, float), np.asarray(arrays["elements"])
    ar = element_metrics(x, el, np.asarray(arrays["normals"], float))["aspect"]
    out = []
    for k in np.flatnonzero(ar > limit):
        ids = el[k][el[k] >= 0]
        p = x[ids]
        edges = np.linalg.norm(np.roll(p, -1, axis=0) - p, axis=1)
        q = np.asarray(arrays["params"][k], float)[: len(ids), 1]
        out.append({"element": int(k), "surface": str(arrays["surfaces"][k]), "aspect": float(ar[k]), "z_min_m": float(p[:, 2].min()), "z_max_m": float(p[:, 2].max()), "x_m": float(p[:, 0].mean()), "y_m": float(p[:, 1].mean()),
                    "chart_q": [float(q.min()), float(q.max())], "shortest_edge_m": float(edges.min()), "longest_edge_m": float(edges.max())})
    return out


@contextlib.contextmanager
def gate_bypassed(expected_ar: int):
    """In this process only, and only inside the context: ``gmsh_blade.final_quality_gate`` is called with ``raise_on_fail=False`` and its report (the gate's own limits, plus the offending elements) is appended to the yielded
    list.  Narrow: a report whose violations are not exactly ``expected_ar`` elements above the aspect limit and nothing else is REJECTED as the gate does.  The mesher's earlier gate is not touched."""
    import aeroelast.core.mesh.gmsh_blade as GB

    original = GB.final_quality_gate
    reports: list[dict] = []

    def reported(arrays, x, limits=None, raise_on_fail=True):
        report = original(arrays, x, limits, raise_on_fail=False)
        report["offending"] = offending_elements(arrays, x, report["limits"]["max_ar"])
        reports.append(report)
        v = dict(report["violations"])
        if v.pop("ar_above_limit") != expected_ar or any(v.values()):
            return original(arrays, x, limits, raise_on_fail=raise_on_fail)
        return report

    GB.final_quality_gate = reported
    try:
        yield reports
    finally:
        GB.final_quality_gate = original


# ---------------------------------------------------------------------------------------------------------------- locality and actual refinement
def strip_flags(z_strip, z_range, chord: float) -> list[str]:
    """Per strip: DIRECT when its read ring lies inside the height range of the offending elements, NEAR within one local chord of it, else CLEAR."""
    out = []
    for z in np.asarray(z_strip, float):
        if z_range is None:
            out.append("CLEAR")
            continue
        d = max(z_range[0] - z, z - z_range[1], 0.0)
        out.append("DIRECT" if d == 0.0 else "NEAR" if d <= chord else "CLEAR")
    return out


def radius_flag(ref_r, flags, r_read: float, r_ref: float) -> str:
    """The worst flag of the strips an increment at ``r_read`` from ``r_ref`` is made of (two bracketing strips each, T53's ``station_value``)."""
    from l5tw_t53_core import station_value

    used = []
    for r in (r_read, r_ref):
        _v, lo, hi = station_value(ref_r, np.zeros(len(ref_r)), r)
        used += [flags[lo], flags[hi]]
    return max(used, key=RANK_FLAG.index)


def mean_spacing(rows, z0: float, z1: float) -> float:
    """Mean node-row spacing over ``[z0, z1]``: the length over the (fractional) number of row intervals in it."""
    rows = np.asarray(rows, float)
    count = np.interp([z0, z1], rows, np.arange(len(rows), dtype=float))
    return float((z1 - z0) / (count[1] - count[0]))


# ---------------------------------------------------------------------------------------------------------------- the outcome (pre-set section 5)
def outcome(q30: float, q35: float, q40: float, flag: str) -> dict:
    """S35 and S40 against T119's band around the stored S30 value (``D.band(q30)``, fixed before the data)."""
    d35, d40, bnd = q35 - q30, q40 - q30, D.band(q30)
    out = {"band_deg": bnd, "d35_deg": d35, "d40_deg": d40, "d35_40_deg": q40 - q35, "flag": flag, "pattern": None}
    if not np.all(np.isfinite([q30, q35, q40])):
        out["label"] = "NOT EVALUABLE"
        return out
    out["pattern"] = "ONE-SIGNED" if d35 * (q40 - q35) >= 0.0 else "ALTERNATING"
    if flag != "CLEAR":
        out["label"] = FLAGGED
    else:
        out["label"] = WITHIN if abs(d35) <= bnd and abs(d40) <= bnd else OUTSIDE
    return out


# ---------------------------------------------------------------------------------------------------------------- step 1: mesh only
def _raw(mesh: str):
    import tests.support.v2_blade as V

    s = D.mesh_spec(mesh)
    raw = V.load_raw(0.25, None, (0.0, 1.0), mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=float(s["n"]), span_aspect=s["aspect"], generate=False)
    return raw, V._inset(raw)


def skin_rows_z(raw: dict) -> np.ndarray:
    """Heights [m] of the skin's node rows, counted on the trailing-edge line (chart q = 0; the nodes of one row are not at one eta, so the distinct eta of all nodes are not rows): eta times the blade length."""
    sel = np.asarray(raw["surfaces"]).astype(str) == "skin"
    par = np.asarray(raw["params"], float)[sel].reshape(-1, 2)
    eta = par[np.isfinite(par[:, 0]) & (np.abs(par[:, 1]) < 1e-12), 0]
    return np.unique(np.round(eta, 9)) * T112.L_BLADE


def spacing_table(rows) -> dict:
    out = {}
    for f in (0.6, 0.8, 0.95):
        z = T112.z_of_frac(f)
        c = D._chord_at_z(z)
        z_ref = T112.z_of_eta(D.ETA_REF)
        out[str(f)] = {"z_m": z, "chord_m": c, "local_spacing_m": mean_spacing(rows, z - c, z + c), "segment_spacing_m": mean_spacing(rows, z_ref, z), "chord_over_local_spacing": c / mean_spacing(rows, z - c, z + c)}
    return out


def cmd_locate(a) -> int:
    from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import element_metrics

    os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
    ref = json.loads((T119 / "shell_N20_S30_base_K.json").read_text())
    z_strip, ref_r = np.asarray(ref["ring_z_blade_m"], float), np.asarray(ref["ref_r"], float)
    doc: dict = {"note": "mesh only: no load, no solve; coordinates of the mid-surface mesh before the cone", "strip_z_from": "shell_N20_S30_base_K.json (T119)", "meshes": {}}
    for m in ("N20_S30", "N20_S35", "N20_S40", "N30_S30", "N30_S35", "N30_S40"):
        raw, x = _raw(m)
        off = offending_elements(raw, x)
        rows = skin_rows_z(raw)
        d: dict = {"n_offending": len(off), "n_skin_rows": int(len(rows)), "offending": off, "spacing": spacing_table(rows)}
        # the trailing-edge cells (chart q touching 0 or 1) over the root window, on every mesh: how wide they are and what aspect they have
        el, surf, par = np.asarray(raw["elements"]), np.asarray(raw["surfaces"]).astype(str), np.asarray(raw["params"], float)
        ar = element_metrics(x, el, np.asarray(raw["normals"], float))["aspect"]
        qmin, qmax, zc = np.nanmin(par[:, :, 1], axis=1), np.nanmax(par[:, :, 1], axis=1), np.nanmean(par[:, :, 0], axis=1) * T112.L_BLADE
        te = (surf == "skin") & (zc > 7.1) & (zc < 9.65)
        d["te_cells_z_7.1_9.65"] = {side: {"n": int(s.sum()), "aspect_max": float(ar[s].max()), "chart_width_median": float(np.median((qmax - qmin)[s])), "row_spacing_m": mean_spacing(rows, 7.2, 9.5)}
                                    for side, s in (("q=1", te & (qmax > 1 - 1e-9)), ("q=0", te & (qmin < 1e-9)))}
        if off:
            zr = (min(e["z_min_m"] for e in off), max(e["z_max_m"] for e in off))
            chord = D._chord_at_z(0.5 * sum(zr))
            flags = strip_flags(z_strip, zr, chord)
            d.update({"z_range_m": list(zr), "chord_there_m": chord, "surfaces": sorted({e["surface"] for e in off}), "aspect_range": [min(e["aspect"] for e in off), max(e["aspect"] for e in off)],
                      "n_side_q1": sum(e["chart_q"][1] > 1 - 1e-9 for e in off), "n_side_q0": sum(e["chart_q"][0] < 1e-9 for e in off),
                      "strips": {fl: [k for k, f in enumerate(flags) if f == fl] for fl in RANK_FLAG},
                      "radius_flag": {f: radius_flag(ref_r, flags, float(f) * T112.R_ROTOR, T112.z_of_eta(D.ETA_REF) + D.HUB) for f in FRACS},
                      "distance_m": {**{f"{f} R": T112.z_of_frac(float(f)) - zr[1] for f in FRACS}, "eta 0.25": T112.z_of_eta(D.ETA_REF) - zr[1]}})
        doc["meshes"][m] = d
        print(m, {k: v for k, v in d.items() if k != "offending"}, flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    return 0


# ---------------------------------------------------------------------------------------------------------------- the solves
def _ring_without(cx, Uc: np.ndarray, bad_nodes: np.ndarray) -> dict:
    """Information: the ring read of every strip whose ring contains nodes of offending elements, with those nodes left out of the fit (production estimator, same bending table; the wall lengths are of the opened contour)."""
    prod, out = cx.prod, {}
    table = prod._section_kinematics_table(Uc)
    for k, ring in enumerate(prod._strip_ring_indices):
        ring = np.asarray(ring)
        keep = ~np.isin(ring, bad_nodes)
        if keep.all():
            continue
        full, cut = prod._section_rotation(Uc, ring, table), prod._section_rotation(Uc, ring[keep], table)
        out[str(k)] = {"n_ring": int(len(ring)), "n_removed": int((~keep).sum()), "ring_deg": None if full is None else float(np.degrees(full)), "ring_without_deg": None if cut is None else float(np.degrees(cut))}
    return out


def cmd_shell(a) -> int:
    preset = check_preset()
    D.check_preset()
    if a.mesh not in (*OUT_OF_GATE, CONTROL_MESH):
        raise SystemExit(f"{a.mesh} is not a mesh of T121")
    stamp, spec = stamp_of(a.mesh), D.mesh_spec(a.mesh)
    os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
    os.environ["V2_BLADE_CHORD_DIVISIONS"] = str(spec["n"])
    t0 = time.time()
    say = lambda m: print(f"[{time.time() - t0:6.0f}s] {stamp.split(':')[0]} {a.mesh}: {m}", flush=True)  # noqa: E731
    with gate_bypassed(EXPECTED_AR[a.mesh]) as reports:
        cx = D.build_context(spec)  # l7a_common.coupling_index raises unless the participant mesh is a vertex subset of the shell mesh
    if len(reports) != 1:
        raise RuntimeError(f"the final gate was expected once (the participant's mesh), it ran {len(reports)} times")
    gate = {k: reports[0][k] for k in ("passed", "violations", "limits", "per_surface", "offending")}
    off = gate["offending"]
    z_range = (min(e["z_min_m"] for e in off), max(e["z_max_m"] for e in off)) if off else None
    ref = json.loads((T119 / "shell_N20_S30_base_K.json").read_text())
    strips_ok = bool(len(cx.ref_r) == len(ref["ref_r"]) and np.allclose(cx.ref_r, ref["ref_r"], atol=1e-9))
    z_strip = [float(cx.Xb[cx.idx[np.asarray(r)], 2].mean()) for r in cx.prod._strip_ring_indices]
    flags = strip_flags(z_strip, z_range, D._chord_at_z(0.5 * sum(z_range)) if z_range else 0.0)
    # coupling nodes of the offending elements, by position: skin nodes in the elements' height range at the element corners
    raw, x = _raw(a.mesh)
    el = np.asarray(raw["elements"])
    corners = np.unique([i for e in offending_elements(raw, x) for i in el[e["element"]] if i >= 0]).astype(int)
    from scipy.spatial import cKDTree

    if len(corners):
        dist, bad_nodes = cKDTree(cx.Xb[cx.idx]).query(x[corners])
        if dist.max() > 1e-6:
            raise RuntimeError(f"offending corners not found among the coupling nodes: {dist.max():.2e} m")
    else:
        bad_nodes = np.array([], int)
    say(f"{len(cx.Xc)} nodes, {cx.n_dof} dofs; strips equal T119's {strips_ok}; gate passed={gate['passed']} {gate['violations']}; offending z {z_range}; flags {[(k, f) for k, f in enumerate(flags) if f != 'CLEAR']}; box fallback {list(cx.box_fallback)}")
    f3 = D.common_load(cx)
    sel = np.linalg.norm(f3, axis=1) > 0.0
    rl = np.load(T119 / f"load_{D.CTL_MESH}.npz")
    load = {"mesh": a.mesh, "stamp": stamp, "reference": f"T119 load_{D.CTL_MESH}.npz", "reference_sha256": B.sha256_of(T119 / f"load_{D.CTL_MESH}.npz"), "n_loaded_nodes": int(sel.sum()),
            "conserve": D.conserve_gate(np.asarray(rl["X"], float), np.asarray(rl["F"], float), cx.Xc[sel], f3[sel]), "resultant_force_N": f3.sum(axis=0).tolist(), "strip_r_max_abs_diff_vs_source_m": cx.strip_r_max_abs_diff_m}
    say(f"common load vs T119 N30_S30: force {load['conserve']['force_rel']:.2e} moment {load['conserve']['moment_rel']:.2e} pass {load['conserve']['pass']}")
    a.out_dir.mkdir(parents=True, exist_ok=True)
    (a.out_dir / "fields").mkdir(exist_ok=True)
    kind = stamp.split(":")[0].split(" ")[0]
    np.savez_compressed(a.out_dir / f"load_{a.mesh}_{kind}.npz", X=cx.Xc[sel], F=f3[sel], stamp=np.array(stamp))
    (a.out_dir / f"load_{a.mesh}_{kind}.json").write_text(json.dumps(load, indent=1) + "\n")
    rows = skin_rows_z(raw)
    for op in a.ops.split(","):
        t1 = time.time()
        u, f, free, bwd = D._solve_one(cx, op, f3, a.smoke)
        u6 = np.asarray(u, float).reshape(-1, cx.dpn)
        Ur = np.column_stack([u[d :: cx.dpn] for d in range(3)])
        rec = cx.read(Ur, f, u, profile=False)
        fields = a.out_dir / "fields" / f"{a.mesh}_{kind}_{op}.npz"
        np.savez_compressed(fields, X=cx.Xc[cx.sup], U=Ur[cx.sup], idx=cx.idx, stamp=np.array(stamp))
        doc = {"stamp": stamp, "gate_report": gate, "gate_bypass": "process-local, tools/l5tw_t121.py gate_bypassed; nothing under src/ changed",
               "config": {"mesh": a.mesh, "variant": "base", "op": op, **{k: spec[k] for k in ("n", "s", "aspect")}, "preset_sha256": preset, "node_count": int(len(cx.Xc)), "n_dof": int(cx.n_dof), "n_free": int(len(free)),
                          "n_coupling_nodes": int(cx.sup.sum()), "participant_subset": True, "strips_equal_t119": strips_ok, "box_fallback_strips": list(cx.box_fallback), "smoke": bool(a.smoke), "backward_error": bwd,
                          "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "OMP_", "SLURM_JOB_ID"))}, "aeroelast": sys.modules["aeroelast"].__file__,
                          "T121_tool_sha256": B.sha256_of(Path(__file__)), "T119_tool_sha256": B.sha256_of(Path(D.__file__)), "fields_file": str(fields), "fields_sha256": B.sha256_of(fields)},
               "ref_r": cx.ref_r.tolist(), "ring_z_blade_m": z_strip, "strip_flags": flags, "spacing": spacing_table(rows), "ring_strip_deg": rec["ring_strip_deg"], "box_strip_deg": rec["box_strip_deg"],
               "ring_without_offending": _ring_without(cx, Ur[cx.idx], bad_nodes), "summary": D.twist_summary(cx.ref_r, rec["ring_strip_deg"], rec["box_strip_deg"]), "tip_flap_m": rec["tip_flap"], "tip_edge_m": rec["tip_edge"],
               "rotations": D.rotation_stats(u6, cx.Xb[:, 2], cx.sup), "work_J": rec["work_J"], "load": load, "timing": {"solve_read_s": time.time() - t1, "elapsed_s": time.time() - t0}}
        (a.out_dir / product_name(a.mesh, op)).write_text(json.dumps(doc) + "\n")
        say(f"saved {op}: ring increments {[round(v, 4) for v in doc['summary']['ring_increment_at'].values()]}, box {[round(v, 4) for v in doc['summary']['box_increment_at'].values()]}, backward error {None if bwd is None else format(bwd['eta'], '.1e')}")
    return 0


def cmd_snapshot(a) -> int:
    """As T119's: manifest, ``tools_sha256.txt`` (checked by the job) and byte copies of every uncommitted tool file and of ``--extra`` (which also enter the checked list)."""
    for mod in ("l5tw_t112", "l5tw_t115_read", "l5tw_t98_run", "l5tw_t98_core", "l5tw_t33_twist_diag", "l5tw_t36_te_mode", "production_rings", "l5_oneway_bd_parity", "l5tw_t14_core", "l5tw_t14_run", "l5tw_t53_core", "l5tw_t5d_core",
                "l5tw_t5d_cross", "l5tw_t5d_defs", "l7a_common", "twist_p1", "tests.support.v2_blade"):
        __import__(mod)
    doc = B.provenance()
    rows = {r["file"]: r["sha256"] for r in doc["files"]}
    me = str(Path(__file__).resolve().relative_to(REPO))
    for rel in [me, *(a.extra or [])]:
        rows[rel] = B.sha256_of(REPO / rel)
    a.dir.mkdir(parents=True, exist_ok=True)
    (a.dir / "manifest.json").write_text(json.dumps(doc, indent=1) + "\n")
    (a.dir / "tools_sha256.txt").write_text("".join(f"{h}  {f}\n" for f, h in sorted(rows.items())))
    copied = sorted({r["file"] for r in doc["files"] if r["dirty"]} | {me, *(a.extra or [])})
    for rel in copied:
        dst = a.dir / "files" / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO / rel, dst)
    print(json.dumps({"git_head": doc["git_head_short"], "n_files": len(rows), "copied": copied}))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("locate")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_locate)
    s = sub.add_parser("shell")
    s.add_argument("--mesh", choices=(*OUT_OF_GATE, CONTROL_MESH), required=True)
    s.add_argument("--ops", default="K,Keff")
    s.add_argument("--out-dir", type=Path, required=True)
    s.add_argument("--smoke", action="store_true")
    s.set_defaults(fn=cmd_shell)
    s = sub.add_parser("snapshot")
    s.add_argument("--dir", type=Path, required=True)
    s.add_argument("--extra", nargs="*")
    s.set_defaults(fn=cmd_snapshot)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
