"""L5 two-way T124 (odd/tasks/l5-two-way.md L270; ``logs/l5_twoway/t124/DESIGN.md``): the trailing-edge fill rule of ``gmsh_skin.fill_te_coating_cells``, static, before against after, on N20_S20 and N30_S30.

T119's builder and common load, T122's operators and T123's flat cut are imported, never edited.  Loads: L0 = T119's common load through the mesh's production projector, L1 = the same strips per unit area (T123).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t124.py solve --mesh N20_S20 --state before|after      # refuses when the mesher's bytes do not belong to the state
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t124.py strip --raw <raw npz> [--rules]                # thickness / D11 / D22 of the trailing-edge strip along eta (no solve)
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t124.py read                                          # gates, changed elements, before / after tables
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO))

OUT = REPO / "logs/l5_twoway/t124"
MESHES, STATES, OPS, LOADS = ("N20_S20", "N30_S30"), ("before", "after"), ("K", "Keff"), ("L0", "L1")
MESHER = REPO / "src/aeroelast/models/blade/numad/mesh_gen/gmsh_skin.py"
SHA_BEFORE = "ee3b527a34a8cd8a33ec30535b13e7faf467905da5061ad756b733e92fce7633"  # gmsh_skin.py at 2280cdc9
TOOL_FILES = ("tools/l5tw_t124.py", "tools/l5tw_t119.py", "tools/l5tw_t120.py", "tools/l5tw_t122.py", "tools/l5tw_t123.py", "tools/l5tw_t123_read.py", "tools/l5tw_t98_run.py", "tools/l5tw_t98_core.py", "tests/support/v2_blade.py")
HEIGHTS = ("0.6 R", "0.8 R", "0.95 R", "94.0", "95.0", "95.5", "96.0", "97.0")
GATE_DEG, GATE_TIP_M = 1e-6, 1e-8  # "before" against the stored numbers of T119 / T123
ANG = 1e-9


def sha(p) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------------------------- pure: laminates
def _q(m: dict, deg: float) -> np.ndarray:
    """Plane-stress stiffness [Pa] of one ply, 1 = span when ``deg`` = 0."""
    e = np.atleast_1d(np.asarray(m["E"], float))
    nu = np.atleast_1d(np.asarray(m["nu"], float))
    e1, e2, n12 = e[0], e[min(1, len(e) - 1)], nu[0]
    g = e1 / (2.0 * (1.0 + n12)) if m.get("G") is None else float(np.atleast_1d(np.asarray(m["G"], float))[0])
    d = 1.0 - n12 * n12 * e2 / e1
    q = np.array([[e1 / d, n12 * e2 / d, 0.0], [n12 * e2 / d, e2 / d, 0.0], [0.0, 0.0, g]])
    c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
    t = np.array([[c * c, s * s, 2 * c * s], [s * s, c * c, -2 * c * s], [-c * s, c * s, c * c - s * s]])
    r = np.diag([1.0, 1.0, 2.0])
    ti = np.linalg.inv(t)
    return ti @ q @ r @ t @ np.linalg.inv(r)


def bending(layup, materials: dict) -> tuple[float, float]:
    """``(D11, D22)`` [N m] about the laminate's mid-thickness (span, chordwise)."""
    h = sum(t for _, t, _ in layup)
    z, d = -0.5 * h, np.zeros((3, 3))
    for m, t, a in layup:
        d += _q(materials[m], a) * ((z + t) ** 3 - z**3) / 3.0
        z += t
    return float(d[0, 0]), float(d[1, 1])


def raw_tables(raw) -> tuple[list, dict]:
    t = json.loads(bytes(raw["tables_json"]).decode())
    return t["layups"], t["materials"]


def element_layups(raw) -> list:
    lay, _ = raw_tables(raw)
    return [lay[i] for i in raw["layup_id"]]


def blade_mass(raw) -> float:
    lay, mat = raw_tables(raw)
    m = np.array([sum(mat[n]["rho"] * t for n, t, _ in x) for x in lay])
    return float((np.asarray(raw["areas"]) * m[raw["layup_id"]]).sum())


def changed_elements(a, b) -> dict:
    """Elements whose laminate differs (same nodes and connectivity required), with span, arc and thickness ranges."""
    if not (np.array_equal(a["elements"], b["elements"]) and np.array_equal(a["nodes"], b["nodes"])):
        raise RuntimeError("the two raw meshes do not share nodes and connectivity")
    la, lb = element_layups(a), element_layups(b)
    i = np.array([k for k in range(len(la)) if la[k] != lb[k]], dtype=int)
    out = {"n_changed": int(len(i)), "n_elements": len(la), "mass_before_kg": blade_mass(a), "mass_after_kg": blade_mass(b)}
    if len(i):
        ha, hb = (np.array([sum(p[1] for p in x[k]) for k in i]) * 1e3 for x in (la, lb))
        eta, nd = np.nanmean(a["params"][i, :, 0], 1), a["params"][i, :, 1]
        dist = np.nanmax(np.minimum(nd, 1.0 - nd), 1)
        out |= {"surfaces": sorted({str(a["surfaces"][k]) for k in i}), "eta": [float(eta.min()), float(eta.max())], "max_arc_from_te": float(dist.max()), "h_before_mm": [float(ha.min()), float(ha.max())], "h_after_mm": [float(hb.min()), float(hb.max())],
                "dh_mm": [float((hb - ha).min()), float((hb - ha).max())], "area_m2": float(np.asarray(a["areas"])[i].sum()), "ids": i.tolist()}
    return out


# ---------------------------------------------------------------------------------------------------------------- the strip along the span
def strip_rows(raw) -> list[dict]:
    """The seam elements (a corner at arc 0 or 1) outboard of eta 0.28 with the laminate of their chordwise neighbour, sorted by side and span."""
    el, par, lay = raw["elements"], raw["params"], element_layups(raw)
    _, mat = raw_tables(raw)
    skin = np.flatnonzero(raw["surfaces"] == "skin")
    by: dict = {}
    for i in skin:
        v = [int(x) for x in el[i] if x >= 0]
        for p, q in zip(v, v[1:] + v[:1], strict=True):
            by.setdefault((min(p, q), max(p, q)), []).append(int(i))
    eta = np.nanmean(par[:, :, 0], 1)
    dte = np.minimum(par[:, :, 1], 1.0 - par[:, :, 1])
    seam = np.nanmin(np.where(np.isnan(dte), 9.0, dte), 1) <= ANG
    rows = []
    for i in skin:
        if not seam[i] or eta[i] < 0.28:
            continue
        v = [int(x) for x in el[i] if x >= 0]
        nb = [j for p, q in zip(v, v[1:] + v[:1], strict=True) for j in by[(min(p, q), max(p, q))] if j != i and not seam[j] and abs(eta[j] - eta[i]) < 2e-3]
        d = {"eta": float(eta[i]), "side": "nd1" if np.nanmean(par[i, :, 1]) > 0.5 else "nd0", "el": int(i), "own": lay[i], "nbr": lay[nb[0]] if nb else None}
        for t in ("own", "nbr"):
            if d[t] is not None:
                d[f"h_{t}"], (d[f"D11_{t}"], d[f"D22_{t}"]) = 1e3 * sum(p[1] for p in d[t]), bending(d[t], mat)
        rows.append(d)
    return sorted(rows, key=lambda r: (r["side"], r["eta"]))


def ruled(row: dict, rule: str, skin: str = "glass_triax", core: str = "medium_density_foam") -> list:
    """What each candidate rule of DESIGN.md makes of the literal strip laminate (design study on the IEA-15 raw layups only; production knows no material names)."""
    own, nbr = row["own"], row["nbr"]
    if nbr is None or any(p[0] == skin for p in own):
        return own
    t_own = sum(p[1] for p in own if p[0] not in ("Gelcoat", core))
    t_skin = sum(p[1] for p in nbr if p[0] == skin)
    s = {"topup": max(0.0, 1.0 - t_own / t_skin), "extend": 1.0, "threshold": 1.0 if t_own < 1e-3 else 0.0}[rule]
    return own if s == 0.0 else [*[p for p in own if p[0] != "Gelcoat"], *[[p[0], s * p[1], p[2]] for p in nbr if p[0] == skin], *[p for p in own if p[0] == "Gelcoat"]]


def cmd_strip(a) -> int:
    raw = dict(np.load(a.raw))
    _, mat = raw_tables(raw)
    rows = [r for r in strip_rows(raw) if r["side"] == a.side]
    rules = ("topup", "extend", "threshold") if a.rules else ()
    L = ["| eta | strip h [mm] | D11 / D22 [N m] | neighbour h | D11 / D22 |" + "".join(f" {r}: h; D11 / D22 |" for r in rules), "|" + "---|" * (5 + len(rules))]
    cols: dict = {r: [] for r in rules} | {"own": []}
    f = lambda h, d: f"{h:.2f}; {d[0]:.3g} / {d[1]:.3g}"  # noqa: E731
    last, eta = -1.0, []
    for r in rows:
        v = {}
        for k in rules:
            x = ruled(r, k)
            v[k] = (1e3 * sum(p[1] for p in x), bending(x, mat))
            cols[k].append((v[k][0], *v[k][1]))
        cols["own"].append((r["h_own"], r["D11_own"], r["D22_own"]))
        eta.append(r["eta"])
        if r["eta"] - last >= (0.004 if 0.74 < r["eta"] < 0.825 else 0.04):
            last = r["eta"]
            nb = f"{r['h_nbr']:.2f} | {r['D11_nbr']:.3g} / {r['D22_nbr']:.3g}" if r["nbr"] else "- | -"
            L.append(f"| {r['eta']:.4f} | {r['h_own']:.3f} | {r['D11_own']:.3g} / {r['D22_own']:.3g} | {nb} |" + "".join(f" {f(*v[k])} |" for k in rules))
    e = np.array(eta)
    L += ["", "Largest change between spanwise-adjacent strip elements (eta > 0.31): thickness, and D22 ratio (larger over smaller)", ""]
    for k, c in cols.items():
        c, m = np.array(c), e[1:] > 0.31
        dh, rt = np.abs(np.diff(c[:, 0]))[m], np.exp(np.abs(np.diff(np.log(c[:, 2]))))[m]
        i, j = int(np.argmax(np.where(e[1:][m] > 0.70, dh, 0))), int(np.argmax(np.where(e[1:][m] > 0.70, rt, 0)))
        L.append(f"- {k}: outboard of eta 0.70: {dh[i]:.3f} mm at eta {e[1:][m][i]:.4f}; D22 x{rt[j]:.2f} at eta {e[1:][m][j]:.4f}; minimum thickness {c[:, 0].min():.3f} mm at eta {e[int(np.argmin(c[:, 0]))]:.4f}; thinnest over eta 0.70 - 0.8163 {c[(e > .7) & (e < .8163), 0].min():.3f} mm")
    print("\n".join(L))
    return 0


# ---------------------------------------------------------------------------------------------------------------- solve
def cmd_solve(a) -> int:
    import l5tw_t98_core as C98
    import l5tw_t112 as T112
    import l5tw_t122 as T122
    import l5tw_t123 as T
    import tests.support.v2_blade as V

    got = sha(MESHER)
    if (got == SHA_BEFORE) != (a.state == "before"):
        raise SystemExit(f"the mesher's bytes ({got[:12]}) do not belong to the state {a.state!r}")
    t0 = time.time()
    say = T.say_from(t0)
    (OUT / "fields").mkdir(parents=True, exist_ok=True)
    D, _spec, cx = T122.context(a.mesh, 2)
    raws = [r for r in V._MEMO.values() if len(r["nodes"]) == len(cx.Xc)]
    if len(raws) != 1:
        raise RuntimeError(f"{len(raws)} raw meshes of this node count in memory")
    raw = raws[0]
    tag = f"{a.mesh}_{a.state}"
    np.savez_compressed(OUT / "fields" / f"raw_{tag}.npz", **{k: v for k, v in raw.items() if isinstance(v, np.ndarray)})
    f3 = D.common_load(cx)
    ref = np.load(REPO / f"logs/l5_twoway/t119/load_{a.mesh}.npz")
    F, M = ref["F"].sum(0), np.cross(ref["X"], ref["F"]).sum(0)
    gate = {"force_rel": float(np.linalg.norm(f3.sum(0) - F) / np.linalg.norm(F)), "moment_rel": float(np.linalg.norm(np.cross(cx.Xc, f3).sum(0) - M) / np.linalg.norm(M))}
    if a.state == "before":
        gate = T.load_gate(cx, f3, a.mesh)
        if not gate["pass"]:
            raise SystemExit(f"the load is not T119's: {gate}")
    say(f"{tag}: {len(cx.Xc)} nodes, key {raw['key'][:24]}; load against T119's {gate}")
    geo = T122.geometry(cx)
    loads, info = T.make_loads(cx, geo, f3, list(LOADS))
    K, Ke, free, f_cf = T122.operators(cx)
    reads, arr = {}, {}
    for op, A in (("K", K), ("Keff", Ke)):
        s = C98.FactoredSolver(cx.asm, A, free)
        for ld, fl in loads.items():
            f = cx.dof(fl) + (f_cf if op == "Keff" else 0.0)
            u = s.solve(f)
            u6 = u.reshape(-1, cx.dpn)
            rec = cx.read(u6[:, :3], f, u)
            arr[f"u6_{ld}_{op}"] = u6
            reads[f"{ld}_{op}"] = {"ring_strip_deg": rec["ring_strip_deg"], "tip_flap_m": rec["tip_flap"], "tip_edge_m": rec["tip_edge"], "work_J": rec["work_J"], "backward_error": T112.backward_error(A, free, u, f)}
            say(f"{tag} {ld} {op}: tip flap {rec['tip_flap']:.5f} edge {rec['tip_edge']:.5f}")
        del s
    np.savez_compressed(OUT / "fields" / f"case_{tag}.npz", X=cx.Xc, idx=cx.idx, span=cx.span, ref_r=cx.ref_r, z=geo["z"], conn=geo["conn"], is_web=geo["is_web"], **arr)
    doc = {"mesh": a.mesh, "state": a.state, "mesher_sha256": got, "cache_key": raw["key"], "tool_sha256": {f: sha(REPO / f) for f in TOOL_FILES}, "job": os.environ.get("SLURM_JOB_ID"), "load_gate": gate, "load_info": info, "v2_info": dict(cx.mesh.v2_info), "reads": reads, "elapsed_s": time.time() - t0}
    (OUT / f"solve_{tag}.json").write_text(json.dumps(doc, default=str) + "\n")
    say("saved")
    return 0


# ---------------------------------------------------------------------------------------------------------------- read
def twist_values(mesh: str, state: str) -> tuple[list, dict, dict]:
    """Twist increments from eta 0.25 at T123's height set, ``R0`` (production ring) and ``R1`` (flat cut), for every load and operator."""
    import l5tw_t120 as T120
    import l5tw_t123 as T
    import l5tw_t123_read as R

    c = dict(np.load(OUT / f"fields/case_{mesh}_{state}.npz"))
    b = c if state == "before" else dict(np.load(OUT / f"fields/case_{mesh}_before.npz"))
    if not (np.array_equal(b["conn"], c["conn"]) and np.array_equal(np.sort(b["idx"]), np.sort(c["idx"]))):  # the order of the coupling nodes is not used here
        raise RuntimeError("before and after do not share connectivity and coupling nodes")
    m = R.Mesh.__new__(R.Mesh)
    m.X, m.span, m.ref_r, m.g = c["X"], c["span"], c["ref_r"], c
    m.skin = c["conn"][~c["is_web"]]
    m.rg = T120.Rings(REPO / f"logs/l5_twoway/t120/rings/rings_{mesh}.npz")
    m.j = T.match(b["X"], m.rg.X)  # by the unchanged nodes; the refilled strip moves its mid-surface nodes by about a millimetre
    m.H = R.heights(m.ref_r)
    m.off = float((m.X @ m.span - c["z"]).mean())
    label = np.full(len(m.rg.X), -1)
    for i, r in enumerate(m.rg.rings):
        label[r] = i
    m.grid_rings = [m.rg.rings[label[int(np.argmin(np.where(label >= 0, np.abs(m.rg.s - z), np.inf)))]] for z in m.H["grid"]]
    m.rg.X = m.X[m.j]
    zs = m.ref_r - R.T112.HUB
    m.cut_strip = {int(k): T.cut_operator(m.X, m.skin, m.span, zs[k] + m.off) for k in np.flatnonzero((zs > 20.0) & (zs < 114.0))}
    m.cut_grid = [T.cut_operator(m.X, m.skin, m.span, z + m.off) for z in m.H["grid"]]
    w = m.rg.S.ring_tributary_lengths
    m.w0 = ([w(r, m.rg.edges, m.rg.X) for r in m.rg.strip], [w(r, m.rg.edges, m.rg.X) for r in m.grid_rings])
    out, chk = {}, {}
    rec = json.loads((OUT / f"solve_{mesh}_{state}.json").read_text())["reads"]
    for ld in LOADS:
        for op in OPS:
            U = c[f"u6_{ld}_{op}"][:, :3]
            for r in ("R0", "R1"):
                p = m.profile(U, r)
                out[f"{r}_{ld}_{op}"] = p["values"]
            chk[f"{ld}_{op}"] = float(np.nanmax(np.abs(m.strip_read(U, "R0") - np.asarray(rec[f"{ld}_{op}"]["ring_strip_deg"], float))))
    return p["names"], out, {"ring_read_vs_production_deg": chk, "node_move_max_mm": float(1e3 * np.linalg.norm(c["X"] - b["X"], axis=1).max())}


def cmd_read(_a) -> int:
    stored = np.load(REPO / "logs/l5_twoway/t123/profiles.npz")
    res: dict = {"gates": {}, "elements": {}, "twist": {}, "tips": {}}
    L = ["# L5 T124 tables (static; `tools/l5tw_t124.py read`)", "", "R0 production ring read, R1 flat cut; L0 common load (T119, production projector), L1 same strips per unit area; twist = increment from eta 0.25 [deg].", ""]
    V = {}
    states = {m: [s for s in STATES if (OUT / f"solve_{m}_{s}.json").exists()] for m in MESHES}
    for m in MESHES:
        for s in states[m]:
            names, V[m, s], g = twist_values(m, s)
            res["gates"][f"{m}_{s}"] = g
        if "before" in states[m]:
            d = json.loads((OUT / f"solve_{m}_before.json").read_text())["reads"]
            g = res["gates"][f"{m}_before"]
            g["max_vs_t123_deg"] = max(float(np.nanmax(np.abs(v - stored[f"{k}_{m}"]))) for k, v in V[m, "before"].items())
            t = {op: json.loads((REPO / f"logs/l5_twoway/t119/shell_{m}_base_{op}.json").read_text()) for op in OPS}
            g["tip_vs_t119_m"] = max(abs(d[f"L0_{op}"][k] - t[op][k]) for op in OPS for k in ("tip_flap_m", "tip_edge_m"))
            g["pass"] = bool(g["max_vs_t123_deg"] <= GATE_DEG and g["tip_vs_t119_m"] <= GATE_TIP_M)
        if len(states[m]) == 2:
            a, b = (dict(np.load(OUT / f"fields/raw_{m}_{s}.npz")) for s in STATES)
            res["elements"][m] = changed_elements(a, b)
    L += ["## Gates", "", "```", json.dumps(res["gates"], indent=1), "```", "", "## Elements", "", "```", json.dumps({m: {k: v for k, v in e.items() if k != "ids"} for m, e in res["elements"].items()}, indent=1), "```", ""]
    L += ["## Tips", "", "| mesh | load | operator | flap before | after | change % | edge before | after | change % | work change % |", "|" + "---|" * 10]
    L2 = ["", "## Twist", "", "| mesh | read | load | operator | " + " | ".join(HEIGHTS) + " |", "|" + "---|" * (4 + len(HEIGHTS))]
    for m in MESHES:
        if len(states[m]) < 2:
            continue
        b, a = (json.loads((OUT / f"solve_{m}_{s}.json").read_text())["reads"] for s in STATES)
        for k in b:
            r = {q: (b[k][q], a[k][q], 100.0 * (a[k][q] / b[k][q] - 1.0)) for q in ("tip_flap_m", "tip_edge_m", "work_J")}
            res["tips"][f"{m}_{k}"] = r
            ld, op = k.split("_")
            L.append(f"| {m} | {ld} | {op} | " + " | ".join(f"{r[q][0]:.4f} | {r[q][1]:.4f} | {r[q][2]:+.3f}" for q in ("tip_flap_m", "tip_edge_m")) + f" | {r['work_J'][2]:+.3f} |")
        for k in V[m, "before"]:
            x, y = V[m, "before"][k], V[m, "after"][k]
            v = {h: (float(x[names.index(h)]), float(y[names.index(h)])) for h in HEIGHTS}
            res["twist"][f"{m}_{k}"] = v
            L2.append(f"| {m} | " + " | ".join(k.split("_")) + " | " + " | ".join(f"{p:+.3f} -> {q:+.3f} ({q - p:+.3f})" for p, q in v.values()) + " |")
    if all(len(states[m]) == 2 for m in MESHES):
        L2 += ["", "## N30_S30 minus N20_S20 (a two-mesh difference, not a convergence proof)", "", "| read | load | operator | " + " | ".join(HEIGHTS) + " |", "|" + "---|" * (3 + len(HEIGHTS))]
        for k in V[MESHES[0], "before"]:
            d = {s: V["N30_S30", s][k] - V["N20_S20", s][k] for s in STATES}
            L2.append("| " + " | ".join(k.split("_")) + " | " + " | ".join(f"{d['before'][names.index(h)]:+.3f} -> {d['after'][names.index(h)]:+.3f}" for h in HEIGHTS) + " |")
    (OUT / "tables.md").write_text("\n".join(L + L2) + "\n")
    (OUT / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    print("\n".join(L + L2))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("solve")
    s.add_argument("--mesh", choices=MESHES, required=True)
    s.add_argument("--state", choices=STATES, required=True)
    s.set_defaults(fn=cmd_solve)
    s = sub.add_parser("strip")
    s.add_argument("--raw", type=Path, required=True)
    s.add_argument("--side", choices=("nd0", "nd1"), default="nd1")
    s.add_argument("--rules", action="store_true")
    s.set_defaults(fn=cmd_strip)
    s = sub.add_parser("read")
    s.set_defaults(fn=cmd_read)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
