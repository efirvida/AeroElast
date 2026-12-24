"""T122 read stage (login node, no solve): the stored fields and eigenpairs of ``tools/l5tw_t122.py`` into ``tables.md`` and ``result.json`` with the words of the pre-set."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t119 as D
import l5tw_t122 as T

OUT = T.OUT
MESHES, OPS, FR = ("N20_S20", "N30_S30"), ("K", "Keff"), ("0.6", "0.8", "0.95")
BINS = ((0, 60), (60, 80), (80, 88), (88, 92), (92, 96), (96, 104), (104, 111), (111, 113), (113, 118))


def element_shape(X, conn) -> tuple[np.ndarray, np.ndarray]:
    """Mean edge length and aspect ratio (quads: ratio of the mean opposite-edge pairs; triangles: longest over shortest edge)."""
    tri = conn[:, 3] < 0
    p = X[np.where(conn < 0, conn[:, :1], conn)]
    e = np.linalg.norm(np.roll(p, -1, axis=1) - p, axis=2)
    a, b = 0.5 * (e[:, 0] + e[:, 2]), 0.5 * (e[:, 1] + e[:, 3])
    ar, size = np.maximum(a, b) / np.maximum(np.minimum(a, b), 1e-12), 0.5 * (a + b)
    t = e[tri][:, [0, 1, 2]] if tri.any() else np.empty((0, 3))
    if len(t):
        ar[tri], size[tri] = t.max(1) / t.min(1), t.mean(1)
    return size, ar


def node_reduce(conn, val, n, op, init) -> np.ndarray:
    out = np.full(n, init, float)
    e, k = np.nonzero(conn >= 0)
    op.at(out, conn[e, k], np.asarray(val, float)[e])
    return out


def cut_twist(X, U, conn, span, heights) -> dict:
    """Addendum 2: section rotation [deg] on flat cuts ``X . span = z`` of the skin elements ``conn``: displacement interpolated along the cut edges, affine fit with the cut's wall length as weight (two half-length end points per segment), antisymmetric part."""
    import l5tw_t98_core as C98

    e1, e2, n = C98.section_basis(span)
    zn = X @ n
    zmin, zmax = np.where(conn < 0, np.inf, zn[conn]).min(1), np.where(conn < 0, -np.inf, zn[conn]).max(1)
    deg, per = [], []
    for z in heights:
        P, D_, W = [], [], []
        for c in conn[(zmin < z) & (zmax > z)]:
            c = c[c >= 0]
            hit = []
            for a, b in zip(c, np.roll(c, -1), strict=True):
                da, db = zn[a] - z, zn[b] - z
                if (da < 0) != (db < 0):
                    t = da / (da - db)
                    hit.append((X[a] + t * (X[b] - X[a]), U[a] + t * (U[b] - U[a])))
            if len(hit) == 2:
                w = 0.5 * np.linalg.norm(hit[1][0] - hit[0][0])
                for x, u in hit:
                    P.append(x)
                    D_.append(u)
                    W.append(w)
        P, D_, W = np.array(P), np.array(D_), np.sqrt(W)
        c0 = P.mean(0)
        A = np.column_stack([(P - c0) @ e1, (P - c0) @ e2, np.ones(len(P))]) * W[:, None]
        a12 = np.linalg.lstsq(A, (D_ @ e1) * W, rcond=None)[0][1]
        a21 = np.linalg.lstsq(A, (D_ @ e2) * W, rcond=None)[0][0]
        deg.append(np.degrees(0.5 * (a21 - a12)))
        per.append((W**2).sum())
    return {"deg": np.array(deg), "perimeter": np.array(per)}


def cut_reads(fields: dict, heights: np.ndarray, ref_r) -> dict:
    """``cut-point`` and ``cut-strip`` increments at 0.6 / 0.8 / 0.95 R of one mesh: ``fields`` = X, U, conn (skin), span; ``heights`` = common strip heights."""
    mid = 0.5 * (heights[1:] + heights[:-1])
    lo, hi = np.r_[heights[0], mid], np.r_[mid, heights[-1]]
    use = (heights > 20) & (heights < 113.5)
    pt, st = np.full(len(heights), np.nan), np.full(len(heights), np.nan)
    for k in np.flatnonzero(use):
        g = np.arange(lo[k] + 0.05, min(hi[k], 113.9), 0.1)
        v = cut_twist(fields["X"], fields["U"], fields["conn"], fields["span"], np.r_[heights[k], g])["deg"]
        pt[k], st[k] = v[0], v[1:].mean()
    out = {}
    for tag, v in (("cut-point", pt), ("cut-strip", st)):
        s = D.twist_summary(ref_r, v, v)
        out[tag] = {"increment": s["ring_increment_at"], "strip_deg": v.tolist()}
    return out


def split_difference(a: dict, b: dict) -> dict:
    """``b - a`` of the ring read as box + (ring - box)."""
    ring, box = b["ring"] - a["ring"], b["box"] - a["box"]
    return {"ring": ring, "box": box, "panel": ring - box, "panel_share": (ring - box) / ring if ring else float("nan")}


def same_reads(a, b, tol) -> dict:
    a, b = np.asarray(a, float), np.asarray(b, float)
    pat = bool(np.array_equal(np.isnan(a), np.isnan(b)))
    d = float(np.nanmax(np.abs(a - b)))
    return {"max_abs_deg": d, "same_nan": pat, "pass": bool(pat and d <= tol)}


def bin_counts(z, bins) -> dict:
    return {f"{lo:g}-{hi:g}": int(((z >= lo) & (z < hi)).sum()) for lo, hi in bins}


def q(x, ps=(50,)):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return [round(float(v), 4) for v in np.percentile(x, ps)] if len(x) else None


def rotations(mesh, mb, case, op, g, cache) -> dict:
    """Check (1) for one stored field."""
    u6 = np.load(OUT / f"fields/u6_{mesh}_mb{mb}_{case}_{op}.npz")["u6"]
    X, conn, z, region = g["X"], g["conn"], g["z"], g["region"]
    skin = conn[~g["is_web"]]
    if not cache:
        cache["n"], cache["spread"] = T.node_normals(X, conn)
        size, ar = element_shape(X, conn)
        cache["size"], cache["ar"] = node_reduce(conn, size, len(X), np.maximum, -np.inf), node_reduce(conn, ar, len(X), np.maximum, -np.inf)
        cache["hmin"] = node_reduce(conn, g["h"], len(X), np.minimum, np.inf)
        cache["ns"], _ = T.node_normals(X, skin)
    n, spread = cache["n"], cache["spread"]
    big = np.flatnonzero(np.abs(u6[:, 3:]).max(1) > T.ROT)
    d, b = T.split_rotation(u6[big, 3:], n[big])
    edge = spread[big] > T.EDGE_DEG
    slope = T.slope_rotation(X, u6[:, :3], conn, n, big)
    out = {"n_big": int(len(big)), "share_of_nodes": len(big) / len(X), "split": T.drilling_word(d, b, edge), "match_bending": T.match_stats(b[~edge], slope[~edge]), "max_rad": float(np.abs(u6[:, 3:]).max()),
           "max_drill_non_edge_rad": float(np.abs(d[~edge]).max()), "max_bend_non_edge_rad": float(np.linalg.norm(b[~edge], axis=1).max()), "by_region": {r: int((region[big] == r).sum()) for r in sorted(set(region[big]))}, "by_z": bin_counts(z[big], BINS),
           "te_position_p10_50_90": q(g["pte"][big][region[big] == "te"], (10, 50, 90)), "h_min_mm_p10_50_90": [1e3 * v for v in q(cache["hmin"][big], (10, 50, 90))], "h_min_mm_all_skin_same_z_p50": 1e3 * q(cache["hmin"][(z > 88) & (region == "te")])[0],
           "size_m_p50": q(cache["size"][big])[0], "aspect_p50_95": q(cache["ar"][big], (50, 95)), "aspect_all_nodes_p50_95": q(cache["ar"], (50, 95))}
    for r in ("te", "cap", "le", "noweb", "web"):
        m = (region[big] == r) & ~edge
        if m.sum() > 5:
            out[f"match_{r}"] = T.match_stats(b[m], slope[m]) | {"drill_share_p50": q(d[m] ** 2 / (d[m] ** 2 + (b[m] ** 2).sum(1)))[0]}
    web_end = (z >= 112.0) & (z <= 112.35) & (region == "web")
    top = np.argsort(-np.abs(u6[:, 3:]).max(1))[:5]
    dt, bt = T.split_rotation(u6[top, 3:], n[top])
    st = T.slope_rotation(X, u6[:, :3], conn, n, top)
    out["five_largest"] = [{"z": float(z[i]), "region": str(region[i]), "max_rad": float(np.abs(u6[i, 3:]).max()), "drill": float(dt[k]), "bend": float(np.linalg.norm(bt[k])), "bend_from_translations": float(np.linalg.norm(st[k])), "edge_spread_deg": float(spread[i]), "h_mm": float(1e3 * cache["hmin"][i])} for k, i in enumerate(top)]
    out["n_web_end_big"] = int((np.abs(u6[web_end, 3:]).max(1) > T.ROT).sum()) if web_end.any() else 0
    return out


def panels(mesh, mb, case, op, g, cache) -> list[dict]:
    """Panel deflection relative to the box on the production strip rings of z 80 - 113 m."""
    u6 = np.load(OUT / f"fields/u6_{mesh}_mb{mb}_{case}_{op}.npz")["u6"]
    off = np.r_[0, np.cumsum(g["ring_len"])]
    rows = []
    for k in range(len(g["ring_len"])):
        nd = g["ring_flat"][off[k]:off[k + 1]]
        zc = float(g["z"][nd].mean())
        cap = g["region"][nd] == "cap"
        if not 80 <= zc <= 113 or cap.sum() < 6:
            continue
        r = T.panel_deflection(g["X"][nd], u6[nd, :3], cap, g["span"])
        w = np.linalg.norm(r["residual"], axis=1)
        te = g["region"][nd] == "te"
        i = int(np.argmax(np.where(te, w, -1)))
        rows.append({"strip": k, "z": zc, "r": float(g["ref_r"][k]), "te_rms_mm": float(1e3 * np.sqrt((w[te] ** 2).mean())), "te_max_mm": float(1e3 * w[i]), "h_at_max_mm": float(1e3 * cache["hmin"][nd[i]]), "w_over_h": float(w[i] / cache["hmin"][nd[i]]), "te_position_of_max": float(g["pte"][nd[i]]),
                     "le_max_mm": float(1e3 * w[g["region"][nd] == "le"].max()) if (g["region"][nd] == "le").any() else None, "n_te_nodes": int(te.sum())})
    return rows


def te_resolution(g) -> dict:
    """Realised elements across ONE side of the TE panel, z 92 - 96 m, and the element sizes."""
    zc = np.array([g["z"][c[c >= 0]].mean() for c in g["conn"]])
    te = np.array([np.isin(g["region"][c[c >= 0]], ("te", "cap")).all() and (g["region"][c[c >= 0]] == "te").any() for c in g["conn"]])
    m = (zc >= 92) & (zc < 96) & te & ~g["is_web"]
    p = g["X"][np.where(g["conn"][m] < 0, g["conn"][m][:, :1], g["conn"][m])]
    e = np.roll(p, -1, axis=1) - p
    dz = np.abs(e @ g["span"]).max(1)
    return {"n_elements": int(m.sum()), "elements_across_one_side": float(dz.sum() / 4.0 / 2.0), "row_height_m": float(np.median(dz))}


def family(meshes=tuple(D.MESHES)) -> int:
    """Addendum 3: flat-cut reads of T119's stored fields on every mesh, with T119's verdicts."""
    import copy

    import tests.support.v2_blade as V
    from aeroelast.core.mesh.cone import cone_directions, cone_mesh
    from scipy.spatial import cKDTree

    T.check_preset()
    heights = np.array(json.loads((OUT / "result.json").read_text())["cut"]["heights"])
    span = np.asarray(cone_directions(-4.0, (0.0, 0.0, 1.0))[0], float)
    path = OUT / "family.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    for name in meshes:
        spec = D.mesh_spec(name)
        mesh, _ = V.build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=float(spec["n"]), span_aspect=spec["aspect"])
        mesh = copy.deepcopy(mesh)
        cone_mesh(mesh, -4.0, (0.0, 0.0, -D.HUB))
        X = np.asarray(mesh.coords_array, float)
        conn = np.array([[mesh.node_id_to_index[i] for i in e.node_ids] + [-1] * (4 - len(e.node_ids)) for e in mesh.element_sets["allOuterShellEls"].elements])
        for op in OPS:
            f = np.load(OUT.parent / f"t119/fields/{name}_base_{op}.npz")
            dist, j = cKDTree(X).query(f["X"])
            if dist.max() > 1e-6 or len(np.unique(j)) != len(j) or not np.isin(conn[conn >= 0], j).all():
                raise RuntimeError(f"{name}: the stored field does not cover the skin of the rebuilt mesh (max distance {dist.max():.2e} m)")
            U = np.full_like(X, np.nan)
            U[j] = f["U"]
            ref = json.loads((OUT.parent / f"t119/shell_{name}_base_{op}.json").read_text())
            c = cut_reads({"X": X, "U": U, "conn": conn, "span": span}, heights, np.array(ref["ref_r"]))
            res[f"{name}_{op}"] = {"ring": ref["summary"]["ring_increment_at"], "box": ref["summary"]["box_increment_at"], **{t: c[t]["increment"] for t in c}}
            path.write_text(json.dumps(res, indent=1) + "\n")
            print(name, op, {k: {r: round(x, 4) for r, x in v.items()} for k, v in res[f"{name}_{op}"].items()}, flush=True)
    return 0


def bands() -> int:
    """INFORMATION (no criterion fixed beforehand): the 2 / 3 / 4 elements-per-band meshes read with the ring and with flat cuts, base and area-weighted load."""
    heights = np.array(json.loads((OUT / "result.json").read_text())["cut"]["heights"])
    L = ["# T122 information: twist increment for 2 / 3 / 4 elements per band, ring against flat cut at a point [deg]", "", "| mesh | load | op | radius | ring | range | cut-point | range |", "|---|---|---|---|---|---|---|---|"]
    res = {}
    for m in MESHES:
        for case in ("base", "area"):
            for op in OPS:
                v = []
                for mb in (2, 3, 4):
                    g = np.load(OUT / f"fields/geo_{m}_mb{mb}.npz")
                    u = np.load(OUT / f"fields/u6_{m}_mb{mb}_{case}_{op}.npz")["u6"][:, :3]
                    c = cut_reads({"X": g["X"], "U": u, "conn": g["conn"][~g["is_web"]], "span": g["span"]}, heights, g["ref_r"])
                    v.append((json.loads((OUT / f"solve_{m}_mb{mb}_{case}_{op}.json").read_text())["summary"]["ring_increment_at"], c["cut-point"]["increment"]))
                res[f"{m}_{case}_{op}"] = v
                for r in FR:
                    a, b = [x[0][r] for x in v], [x[1][r] for x in v]
                    L.append(f"| {m} | {case} | {op} | {r} R | " + " / ".join(f"{x:+.4f}" for x in a) + f" | {np.ptp(a):.4f} | " + " / ".join(f"{x:+.4f}" for x in b) + f" | {np.ptp(b):.4f} |")
    (OUT / "bands.md").write_text("\n".join(L) + "\n")
    (OUT / "bands.json").write_text(json.dumps(res, indent=1) + "\n")
    return 0


def family_table(res: dict) -> list[str]:
    L = ["# T122 addendum 3: twist increment on T119's seven meshes, production ring against flat cuts (static, T119's common load) [deg]", ""]
    fam = {"chordwise N15 / N20 / N30 / N40 at S30": (D.CHORD_FAMILY, "chord"), "spanwise S15 / S20 / S25 / S30 at N20": (D.SPAN_FAMILIES[20], "span")}
    for op in OPS:
        for r in FR:
            L += [f"## {op}, {r} R", "", "| read | family | values | last-three spread | T119 label |", "|---|---|---|---|---|"]
            allsp = []
            for read in ("ring", "box", "cut-point", "cut-strip"):
                for lab, (ms, kind) in fam.items():
                    v = [res[f"{m}_{op}"][read][r] for m in ms]
                    L.append(f"| {read} | {lab} | " + " / ".join(f"{x:+.4f}" for x in v) + f" | {np.ptp(v[-3:]):.4f} | {D.verdict(v, D.family_h(ms, kind))['label']} |")
                allsp.append(np.ptp([res[f"{m}_{op}"][read][r] for m in D.MESHES]))
            L += ["", "Spread over the seven meshes: " + ", ".join(f"{n} {x:.4f}" for n, x in zip(("ring", "box", "cut-point", "cut-strip"), allsp, strict=True)), ""]
    return L


def main() -> int:  # noqa: PLR0915
    T.check_preset()
    res: dict = {"solves": {}, "rotations": {}, "panels": {}, "resolution": {}, "gates": {}, "eig": {}, "missing": [], "mesh": {}}
    L = ["# L5 T122 tables (static, T119's common load; `tools/l5tw_t122_read.py`)", ""]
    S = {}
    for mesh in MESHES:
        for mb in (2, 3, 4):
            p = OUT / f"mesh_{mesh}_mb{mb}.json"
            if p.exists():
                res["mesh"][f"{mesh}_mb{mb}"] = json.loads(p.read_text())
            for case in ("base", "cap", "area"):
                for op in OPS:
                    f = OUT / f"solve_{mesh}_mb{mb}_{case}_{op}.json"
                    if f.exists():
                        S[mesh, mb, case, op] = json.loads(f.read_text())
                    elif case != "cap" or mb == 2:
                        res["missing"].append(f.name)
    for (mesh, mb, case, op), d in S.items():
        key = f"{mesh}_mb{mb}_{case}_{op}"
        inc = {r: {k: d["summary"][f"{k}_increment_at"][r] for k in ("ring", "box")} for r in FR}
        res["solves"][key] = {"increment": inc, "tip_flap_m": d["tip_flap_m"], "tip_edge_m": d["tip_edge_m"], "negative_pivots": d["negative_pivots"], "backward_error": d["backward_error"]["eta"], "conserve": d["load"]["conserve"]["force_rel"], "n_nodes": d["n_nodes"]}
        if mb == 2 and case == "base":
            ref = json.loads((OUT.parent / f"t119/shell_{mesh}_base_{op}.json").read_text())
            res["gates"][key] = {k: same_reads(ref[k], d[k], 1e-6) for k in ("ring_strip_deg", "box_strip_deg")}
    L += ["## Twist increments from eta 0.25, ring / box [deg]", "", "| mesh | mb | load | op | 0.6 R | 0.8 R | 0.95 R | tip flap [m] | neg. pivots | backward error |", "|---|---|---|---|---|---|---|---|---|---|"]
    for (mesh, mb, case, op), _d in S.items():
        s = res["solves"][f"{mesh}_mb{mb}_{case}_{op}"]
        L.append(f"| {mesh} | {mb} | {case} | {op} | " + " | ".join(f"{s['increment'][r]['ring']:+.4f} / {s['increment'][r]['box']:+.4f}" for r in FR) + f" | {s['tip_flap_m']:.4f} | {s['negative_pivots']} | {s['backward_error']:.1e} |")
    L += ["", "## N30_S30 minus N20_S20: ring = box + panel part [deg]; word against the mb 2 base difference (checks 3 and 5)", "", "| mb | load | op | radius | ring | box | panel part | word |", "|---|---|---|---|---|---|---|---|"]
    res["difference"] = {}
    for mb, case in ((2, "base"), (3, "base"), (4, "base"), (2, "cap"), (2, "area"), (3, "area"), (4, "area")):
        for op in OPS:
            if (MESHES[0], mb, case, op) not in S or (MESHES[1], mb, case, op) not in S:
                continue
            for r in FR:
                x = [res["solves"][f"{m}_mb{mb}_{case}_{op}"]["increment"][r] for m in MESHES]
                dd = split_difference(*x)
                base = res["difference"].get(f"mb2_base_{op}_{r}")
                dd["word"] = "-" if base is None else T.shrink_word(base["ring"], dd["ring"])
                res["difference"][f"mb{mb}_{case}_{op}_{r}"] = dd
                L.append(f"| {mb} | {case} | {op} | {r} R | {dd['ring']:+.4f} | {dd['box']:+.4f} | {dd['panel']:+.4f} | {dd['word']} |")
    L += ["", "## Change of the ring twist from 2 to 4 elements per band at fixed sizing (check 3, addendum 1) [deg]", "", "| mesh | op | radius | base 2 -> 3 | base 2 -> 4 | area 2 -> 3 | area 2 -> 4 | word, area against base (2 -> 4) |", "|---|---|---|---|---|---|---|---|"]
    res["band_effect"] = {}
    for mesh in MESHES:
        for op in OPS:
            for r in FR:
                v = {(c, mb): res["solves"].get(f"{mesh}_mb{mb}_{c}_{op}", {}).get("increment", {}).get(r, {}).get("ring", float("nan")) for c in ("base", "area") for mb in (2, 3, 4)}
                b3, b4, a3, a4 = v["base", 3] - v["base", 2], v["base", 4] - v["base", 2], v["area", 3] - v["area", 2], v["area", 4] - v["area", 2]
                w = T.shrink_word(b4, a4) if np.isfinite(a4) else "-"
                res["band_effect"][f"{mesh}_{op}_{r}"] = {"base_2_3": b3, "base_2_4": b4, "area_2_3": a3, "area_2_4": a4, "word": w}
                L.append(f"| {mesh} | {op} | {r} R | {b3:+.4f} | {b4:+.4f} | {a3:+.4f} | {a4:+.4f} | {w} |")
    for mesh in MESHES:
        for mb in (2, 3, 4):
            gp = OUT / f"fields/geo_{mesh}_mb{mb}.npz"
            if not gp.exists():
                continue
            g = dict(np.load(gp))
            res["resolution"][f"{mesh}_mb{mb}"] = te_resolution(g)
            cache: dict = {}
            ref = np.load(OUT.parent / "t119/load_N30_S30.npz")
            on = np.linalg.norm(g["f3"], axis=1) > 0
            c = D.conserve_gate(ref["X"], ref["F"], g["X"][on], g["f3"][on])
            res["gates"][f"load {mesh}_mb{mb}"] = {k: c[k] for k in ("force_rel", "moment_rel", "pass")}
            for op in OPS:
                for case in ("base", "cap", "area"):
                    if (mesh, mb, case, op) in S:
                        k = f"{mesh}_mb{mb}_{case}_{op}"
                        res["rotations"][k] = rotations(mesh, mb, case, op, g, cache)
                        res["panels"][k] = panels(mesh, mb, case, op, g, cache)
    L += ["", "## TE panel resolution, z 92 - 96 m", "", "| mesh | elements | across one side | row height [m] |", "|---|---|---|---|"]
    L += [f"| {k} | {v['n_elements']} | {v['elements_across_one_side']:.1f} | {v['row_height_m']:.3f} |" for k, v in res["resolution"].items()]
    L += ["", "## Rotation dofs above 0.5 rad (check 1)", "", "| field | nodes | edge | drilling / bending (non-edge) | slope, mismatch against the translations | word | max [rad] | regions | z bins |", "|---|---|---|---|---|---|---|---|---|"]
    for k, r in res["rotations"].items():
        m = r["match_bending"]
        L.append(f"| {k} | {r['n_big']} ({100 * r['share_of_nodes']:.1f} %) | {r['split']['n_edge']} | {r['split']['n_drilling']} / {r['split']['n_bending']} {r['split']['word']} | {m.get('slope', float('nan')):.3f}, {m.get('median_rel_mismatch', float('nan')):.3f} | {m['word']} | {r['max_rad']:.2f} | {r['by_region']} | { {a: b for a, b in r['by_z'].items() if b} } |")
    L += ["", "## TE panel deflection relative to the box on the strip rings", "", "| field | z [m] | TE rms [mm] | TE max [mm] | h there [mm] | max / h | position (0 edge, 1 web) |", "|---|---|---|---|---|---|---|"]
    for k, rows in res["panels"].items():
        L += [f"| {k} | {r['z']:.2f} | {r['te_rms_mm']:.1f} | {r['te_max_mm']:.1f} | {r['h_at_max_mm']:.2f} | {r['w_over_h']:.0f} | {r['te_position_of_max']:.2f} |" for r in rows]
    L += ["", "## Flat section cuts at the same heights (addendum 2, post hoc), N30_S30 minus N20_S20 [deg]", "", "| load | op | radius | ring (production) N20, N30, diff | cut-point N20, N30, diff | word | cut-strip N20, N30, diff | word |", "|---|---|---|---|---|---|---|---|"]
    res["cut"] = {}
    geo = {m: dict(np.load(OUT / f"fields/geo_{m}_mb2.npz")) for m in MESHES}
    zs = {}
    for m, g in geo.items():
        off = np.r_[0, np.cumsum(g["ring_len"])]
        zs[m] = np.array([(g["X"][g["ring_flat"][off[k]:off[k + 1]]] @ g["span"]).mean() for k in range(len(g["ring_len"]))])
    heights = 0.5 * (zs[MESHES[0]] + zs[MESHES[1]])
    res["cut"]["ring_height_difference_max_m"] = float(np.abs(zs[MESHES[0]] - zs[MESHES[1]]).max())
    res["cut"]["heights"] = heights.tolist()
    for case in ("base", "cap", "area"):
        for op in OPS:
            if any((m, 2, case, op) not in S for m in MESHES):
                continue
            c = {}
            for m, g in geo.items():
                u = np.load(OUT / f"fields/u6_{m}_mb2_{case}_{op}.npz")["u6"][:, :3]
                c[m] = cut_reads({"X": g["X"], "U": u, "conn": g["conn"][~g["is_web"]], "span": g["span"]}, heights, g["ref_r"])
            res["cut"][f"{case}_{op}"] = c
            for r in FR:
                ring = [res["solves"][f"{m}_mb2_{case}_{op}"]["increment"][r]["ring"] for m in MESHES]
                cells = [f"{ring[0]:+.4f}, {ring[1]:+.4f}, {ring[1] - ring[0]:+.4f}"]
                for tag in ("cut-point", "cut-strip"):
                    v = [c[m][tag]["increment"][r] for m in MESHES]
                    cells += [f"{v[0]:+.4f}, {v[1]:+.4f}, {v[1] - v[0]:+.4f}", T.shrink_word(ring[1] - ring[0], v[1] - v[0])]
                L.append(f"| {case} | {op} | {r} R | " + " | ".join(cells) + " |")
    for mesh in MESHES:
        p = OUT / f"eig_{mesh}_mb2.json"
        if not p.exists():
            res["missing"].append(p.name)
            continue
        e = json.loads(p.read_text())
        res["eig"][mesh] = e
        L += ["", f"## Lowest pairs of K_eff x = mu K x, {mesh} (check 2): negative pivots {e['negative_pivots']}, counts below {e['n_modes_below']}, gates {e['gates']}", "", "| mu | word | 1/mu | lambda | z peak | region (share) | mean h [mm] | prestress min / max [MPa] | in the response: max u [m], max rot [rad] | share of ring twist 0.8 / 0.95 R [deg] | box |", "|---|---|---|---|---|---|---|---|---|---|---|"]
        for m in e["modes"]:
            s = m["twist_share_deg"]
            L.append(f"| {m['mu']:.4f} | {m['word']} | {1 / m['mu']:.2f} | {m['lambda_cr'] or float('nan'):.3f} | {m['z_peak_m']:.2f} | {m['region']} ({m['region_share'][m['region']]:.2f}) | {m['mean_thickness_mm']:.2f} | {m['prestress_principal_min_max_MPa'][0]:+.2f} / {m['prestress_principal_min_max_MPa'][1]:+.2f} | "
                     f"{m['max_translation_in_response_m']:.3f}, {m['max_rotation_in_response_rad']:.2f} | {s['ring']['0.8']:+.4f} / {s['ring']['0.95']:+.4f} | {s['box']['0.8']:+.4f} / {s['box']['0.95']:+.4f} |")
        L += ["", "| prestress z | region | h median [mm] | principal min p5 / p50 [MPa] | principal max p50 / p95 [MPa] |", "|---|---|---|---|---|"]
        L += [f"| {r['z']} | {r['region']} | {r['h_median_mm']:.1f} | {r['principal_min_MPa'][0]:+.2f} / {r['principal_min_MPa'][1]:+.2f} | {r['principal_max_MPa'][0]:+.2f} / {r['principal_max_MPa'][1]:+.2f} |" for r in e["prestress"]]
    if len(res["eig"]) == 2:
        L += ["", "## Twist with the amplified modes removed, N30_S30 minus N20_S20 [deg]", "", "| field | radius | ring N20 | ring N30 | difference | word |", "|---|---|---|---|---|---|"]
        res["modal"] = {}
        for k in ("K", "K_eff", "K_eff without modes mu < 0.2", "K_eff without modes mu < 0.35", "K_eff without modes mu < 0.5", "K_eff without all computed modes"):
            for r in FR:
                a, b = (res["eig"][m]["twist"][k]["ring"][r] for m in MESHES)
                b0 = np.subtract(*(res["eig"][m]["twist"]["K_eff"]["ring"][r] for m in MESHES[::-1]))
                w = T.shrink_word(b0, b - a) if "without" in k else "-"
                res["modal"][f"{k}|{r}"] = {"N20": a, "N30": b, "diff": b - a, "word": w}
                L.append(f"| {k} | {r} R | {a:+.4f} | {b:+.4f} | {b - a:+.4f} | {w} |")
    L += ["", f"Gates (T119's strip reads reproduced to 1e-6 deg; load resultants against T119's N30_S30 field, 1e-9 force / 1e-3 moment): {json.dumps(res['gates'])}", "", f"Missing: {res['missing']}"]
    (OUT / "tables.md").write_text("\n".join(L) + "\n")
    (OUT / "result.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    print(f"written tables.md ({len(L)} lines); missing {res['missing']}")
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "bands":
        sys.exit(bands())
    if len(sys.argv) > 1 and sys.argv[1] == "family":
        code = family(tuple(sys.argv[2:]) or tuple(D.MESHES))
        done = json.loads((OUT / "family.json").read_text())
        if len(done) == 2 * len(D.MESHES):
            (OUT / "family.md").write_text("\n".join(family_table(done)) + "\n")
        sys.exit(code)
    sys.exit(main())
