"""L5 two-way T37 (S5 S6 S10 S15): the strip loads introduced as a chordwise pressure-difference law, in the static proxy of T35 / T36 (N20, N30, N40).

T36 showed that the production projection (minimum-norm, ``force_projection.py`` ``ForceProjector._distribute``, one equal weight per node) puts 0.33-0.38 of each strip's force behind the trailing web
where a flat-plate loading puts about 0.22, that this loads the TE panel directly and produces the mode, and that moving the load to the caps is only a bound.  Every variant here keeps the strip force AND the
strip moment about the strip centroid of the production field (read back from it: ``F = sum f``, ``M = sum d x f``) and changes only how they are spread over the nodes of the strip.  The 9 tip strips (no two
webs) keep the production loads in every variant.

``p``  thin-airfoil flat plate: ``dCp(x) ~ sqrt((1 - x) / x)``, ``x`` from the leading edge along the section chord (principal axis of the strip nodes, extent LE to TE).
``q``  the same plus the camber term ``dCp_1 ~ sqrt(x (1 - x))`` whose weight is fixed by the strip's polar ``cl`` and ``cm`` (``A1 = -4 cm / pi`` about c/4, ``cl = 2 pi A0 + pi A1``): ``dCp = 2 (cl + 4 cm) / pi *
   sqrt((1 - x) / x) - 32 cm / pi * sqrt(x (1 - x))`` (integral over the chord = ``cl``).
   Each skin element carries ``dCp_avg / 2`` (equal split between the pressure and the suction skin) over its projected area on the plane normal to the strip's resultant ``F_hat``: ``f_e = dCp_avg / 2 *
   |A_e . F_hat| F_hat``, a quarter (triangle: a third) to each corner.  ``dCp_avg`` is the exact mean of the law over the element's chordwise extent (analytic antiderivative, so the leading-edge
   singularity is integrated, not sampled).  The tangential share (``Tp``) rides the same law because ``F_hat`` is the resultant of the strip (``F_n n + F_t t``).  The law is scaled so the strip force along
   ``F_hat`` is the production one; the remaining 5 components (and the leakage of boundary elements into the neighbour strip) are restored by a minimum-norm correction weighted by the node tributary area; its
   size, before the correction, is reported (``correction``).
``u``  production loads with the spanwise load linearly interpolated between the strip centres: the node force of strip k is scaled by ``L(z_j) / L_k``, ``L`` = the piecewise-linear interpolant of the line loads
   ``L_k = F_k . F_hat_k / dr_k``; the strip resultants are restored by the same correction.  ``v`` = the ``q`` field interpolated the same way.  They test whether the steps of the piecewise-constant strip loads
   drive the panel response.
``w``  T36 ``d`` (area-weighted minimum-norm) on every mesh (N40 was not run in T36; on N20 / N30 it is the control: it must equal ``var_<mesh>d`` of T36).

For each variant the job solves K_eff (K + K_G + K_SP) under the load plus the centrifugal load (tag ``<mesh><v>``), K_eff under the aero load alone (``a``, = total - centrifugal) and K only under the aero load
alone (``k``); the ratio of the trailing-edge residual of ``a`` to ``k`` is the K_G + K_SP amplification of T36.

    variants --run <run dir with case/> --tag <n20|n30|n40> --strips-from logs/l5_twoway/t28/means.npz [--like <means.npz>]
    table --out logs/l5_twoway/t37/table.md          (login node)
"""

from __future__ import annotations

import argparse
import copy
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402
import l5tw_t35_static_proxy as T35P  # noqa: E402
import l5tw_t36_te_mode as T36M  # noqa: E402

T37 = T33.T37
VARIANTS = ("p", "q", "u", "v", "w")


def phi(x: np.ndarray) -> np.ndarray:
    return np.arcsin(np.sqrt(np.clip(x, 0.0, 1.0)))


def g_flat(x: np.ndarray) -> np.ndarray:
    """Antiderivative of ``sqrt((1 - x) / x)`` (0 at the leading edge, ``pi / 2`` at the trailing edge)."""
    f = phi(x)
    return f + np.sin(f) * np.cos(f)


def g_camber(x: np.ndarray) -> np.ndarray:
    """Antiderivative of ``sqrt(x (1 - x))`` (0 at the leading edge, ``pi / 8`` at the trailing edge)."""
    f = phi(x)
    return f / 4.0 - np.sin(4.0 * f) / 16.0


def law_mean(x1: np.ndarray, x2: np.ndarray, k0: float, k1: float) -> np.ndarray:
    """Mean over ``[x1, x2]`` of ``k0 sqrt((1 - x) / x) + k1 sqrt(x (1 - x))`` (the integral is analytic; an element of zero chordwise extent takes the value at its position)."""
    dx = x2 - x1
    xm = np.clip(0.5 * (x1 + x2), 1e-6, 1.0 - 1e-6)
    point = k0 * np.sqrt((1.0 - xm) / xm) + k1 * np.sqrt(xm * (1.0 - xm))
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = (k0 * (g_flat(x2) - g_flat(x1)) + k1 * (g_camber(x2) - g_camber(x1))) / dx
    return np.where(dx > 1e-9, mean, point)


def element_arrays(case) -> dict:
    """Outer-shell elements: corner indices (quads and triangles apart), area vectors (half the cross product of the diagonals, of two edges for a triangle), corner coordinates."""
    mesh = case.mesh
    quads, tris = [], []
    for e in mesh.element_sets["allOuterShellEls"].elements:
        (quads if len(e.node_ids) == 4 else tris).append([mesh.node_id_to_index[n] for n in e.node_ids])
    out = {}
    for name, rows, share in (("quad", quads, 0.25), ("tri", tris, 1.0 / 3.0)):
        ids = np.array(rows, dtype=np.intp).reshape(len(rows), 4 if name == "quad" else 3)
        P = case.Xc[ids]
        area = 0.5 * (np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1]) if name == "quad" else np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]))
        out[name] = {"ids": ids, "P": P, "area_vec": area, "share": share}
    return out


def strip_targets(case, regs) -> list[dict | None]:
    """Per classified strip: the production strip force and moment about the strip centroid (read back from ``f_common``), the resultant direction, the line load and the polar ``cl`` / ``cm``."""
    out: list[dict | None] = []
    cl, cm = case.sc["cl"], case.sc["cm"]
    span = np.asarray(case.prod._span_dir)
    for k, (strip, reg) in enumerate(zip(case.prod._projector._strips, regs, strict=True)):
        if reg is None:
            out.append(None)
            continue
        f = case.f_common[reg["nodes"]]
        F, M = f.sum(axis=0), np.cross(strip.offsets, f).sum(axis=0)
        out.append({"F": F, "M": M, "Fhat": F / np.linalg.norm(F), "line_load": float(np.linalg.norm(F) / strip.dr), "dr": strip.dr, "cl": float(cl[k]), "cm": float(cm[k]), "z": float(strip.centroid @ span)})
    return out


def restore(case, regs, tgt, f_in: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, dict]:
    """Exact strip force and moment: the minimum-norm correction (weights = ``weights``, node tributary area) of what ``f_in`` lacks, per classified strip.  Returns the field and the size of the correction
    before it was applied (relative to the strip force and moment: median and maximum over the strips) and the deviation left (round-off)."""
    f_out = f_in.copy()
    dF, dM, left = [], [], 0.0
    for strip, reg, t in zip(case.prod._projector._strips, regs, tgt, strict=True):
        if reg is None:
            continue
        nodes = reg["nodes"]
        f = f_in[nodes]
        rF, rM = t["F"] - f.sum(axis=0), t["M"] - np.cross(strip.offsets, f).sum(axis=0)
        g = f + T36M.weighted_min_norm(strip.offsets, weights[nodes], rF, rM)
        f_out[nodes] = g
        dF.append(np.linalg.norm(rF) / np.linalg.norm(t["F"]))
        dM.append(np.linalg.norm(rM) / np.linalg.norm(t["M"]))
        left = max(left, float(np.linalg.norm(g.sum(axis=0) - t["F"]) / np.linalg.norm(t["F"])), float(np.linalg.norm(np.cross(strip.offsets, g).sum(axis=0) - t["M"]) / np.linalg.norm(t["M"])))
    return f_out, {"force_correction_median_max": [float(np.median(dF)), float(np.max(dF))], "moment_correction_median_max": [float(np.median(dM)), float(np.max(dM))], "left_after_correction": left}


def law_field(case, regs, tgt, elems: dict, camber: bool) -> np.ndarray:
    """Nodal forces of the chordwise law before the correction: every outer-shell element is given to the strip of its nodes (the larger strip index on a boundary), its force
    ``dCp_avg / 2 |A . F_hat| F_hat`` is split over its corners, and the elements of one strip are scaled together so that their force along ``F_hat`` is the production strip force."""
    span = np.asarray(case.prod._span_dir)
    node_strip = np.full(case.mesh.node_count, -1, dtype=np.intp)
    for k, strip in enumerate(case.prod._projector._strips):
        node_strip[case.idx[strip.node_indices]] = k
    f = np.zeros_like(case.f_common)
    for k, (reg, t) in enumerate(zip(regs, tgt, strict=True)):
        if reg is None:
            continue
        fr = reg["frame"]
        k0, k1 = (2.0 * (t["cl"] + 4.0 * t["cm"]) / np.pi, -32.0 * t["cm"] / np.pi) if camber else (1.0, 0.0)
        parts = []
        for el in elems.values():
            sel = np.flatnonzero(node_strip[el["ids"]].max(axis=1) == k)
            if len(sel) == 0:
                continue
            P = el["P"][sel]
            c = (P - np.einsum("eij,j->ei", P, span)[..., None] * span) @ fr["e1"]
            x = np.clip((fr["cmax"] - c) / (fr["cmax"] - fr["cmin"]), 0.0, 1.0)
            parts.append((el, sel, 0.5 * law_mean(x.min(axis=1), x.max(axis=1), k0, k1) * np.abs(el["area_vec"][sel] @ t["Fhat"])))
        scale = (t["F"] @ t["Fhat"]) / sum(float((el["share"] * len(el["ids"][sel][0]) * mag).sum()) for el, sel, mag in parts)
        for el, sel, mag in parts:
            np.add.at(f, el["ids"][sel], (el["share"] * scale * mag)[:, None, None] * t["Fhat"][None, None, :])
    return f


def interpolate(case, regs, tgt, f_base: np.ndarray) -> np.ndarray:
    """Spanwise linear interpolation of the strip line loads: the node force of strip k is scaled by ``L(z_j) / L_k`` (``L`` = piecewise-linear interpolant of ``L_k`` over the centres of the classified strips)."""
    ks = [k for k, t in enumerate(tgt) if t is not None]
    zc, lk = np.array([tgt[k]["z"] for k in ks]), np.array([tgt[k]["line_load"] for k in ks])
    span = np.asarray(case.prod._span_dir)
    f = f_base.copy()
    for k in ks:
        nodes = regs[k]["nodes"]
        f[nodes] = f_base[nodes] * (np.interp(case.Xc[nodes] @ span, zc, lk) / tgt[k]["line_load"])[:, None]
    return f


def build_variants(case, regs, tgt) -> tuple[dict, dict]:
    """The five load fields (shell indexing) and the size of the correction of each."""
    area = T36M.node_areas(case)
    elems = element_arrays(case)
    fields, info = {}, {}
    fields["p"], info["p"] = restore(case, regs, tgt, law_field(case, regs, tgt, elems, False), area)
    fields["q"], info["q"] = restore(case, regs, tgt, law_field(case, regs, tgt, elems, True), area)
    fields["u"], info["u"] = restore(case, regs, tgt, interpolate(case, regs, tgt, case.f_common), area)
    fields["v"], info["v"] = restore(case, regs, tgt, interpolate(case, regs, tgt, fields["q"]), area)
    fields["w"], info["w"] = T36M.area_loads(case, area)
    for v in ("p", "q", "u", "v"):
        for strip, reg in zip(case.prod._projector._strips, regs, strict=True):
            if reg is None:
                nodes = case.idx[strip.node_indices]
                fields[v][nodes] = case.f_common[nodes]
    return fields, info


def cmd_variants(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    case = T35P.build_case(a, stamp)
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges

    mesh, asm = case.mesh, case.asm
    web_elements = [e for name, m in mesh.element_sets.items() if name.endswith("_SW") or name == "allWebEls" for e in m.elements]
    case.web_nodes = np.unique(mesh_corner_edges(mesh, web_elements))
    regs = T36M.strip_regions(case)
    tgt = strip_targets(case, regs)
    fields, info = build_variants(case, regs, tgt)
    stamp(f"strips with two webs: {sum(r is not None for r in regs)} of {len(regs)}; load fields built")
    doc = {"tag": a.tag, "run": str(a.run), "mesh": case.info, "correction": info, "te_shares": {}}
    for v, f3 in {"s": case.f_common, **fields}.items():
        view = copy.copy(case)
        view.f_common = f3
        doc["te_shares"][v] = [None if s is None else {"r_over_R": s["r_over_R"], "te_force_share": s["te"]["force_share"], "te_moment_share": s["te"]["moment_share"], "te_node_share": s["te"]["node_share"]} for s in T36M.shares(view, regs)]
    K_eff, free, f_cf = X5.rotating_system(asm, mesh, bp)
    stamp(f"K_eff assembled: {asm.dofs_count} dofs")
    dof = {v: T36M.dof_vector(asm, f3) for v, f3 in fields.items()}
    sol = T36M.Solver(asm, K_eff, free)
    doc["negative_pivots_K_eff"] = sol.negative_pivots
    u_f = sol.solve(f_cf)
    total = {v: sol.solve(d + f_cf) for v, d in dof.items()}
    stamp(f"K_eff solves done, negative pivots {sol.negative_pivots}")
    del sol
    sol = T36M.Solver(asm, T36M.stiffness_only(asm), free)
    only_k = {v: sol.solve(d) for v, d in dof.items()}
    stamp(f"K solves done, negative pivots {sol.negative_pivots}")
    del sol
    ref = T33.T36 / f"var_{a.tag}d.npz"
    if ref.exists():
        doc["control_w_vs_t36_d"] = {"max_abs_dU_m": float(np.abs(T36M.node_field(asm, total["w"])[case.order] - np.load(ref)["U"]).max())}
    T37.mkdir(parents=True, exist_ok=True)
    for v, f3 in fields.items():
        for suffix, u in (("", total[v]), ("a", total[v] - u_f), ("k", only_k[v])):
            T36M.save_field(case, a, T37 / f"var_{a.tag}{v}{suffix}.npz", T36M.node_field(asm, u), f3, stamp)
    doc["elapsed_s"] = time.time() - t0
    (T37 / f"var_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


TIP_RR = (0.98, 0.985, 0.99, 0.995)
ORDER = ("s", "p", "q", "u", "v", "w", "c")
WHAT = {"s": "production (min-norm per node)", "p": "flat-plate dCp", "q": "dCp + camber (polar cl, cm)", "u": "production, spanwise linear", "v": "dCp + camber, spanwise linear", "w": "area-weighted (T36 d)",
        "c": "cap-only (T36 bound)"}
REFERENCES = {"OpenFAST + SONATA (L65 / L96 T23 table)": (-0.909, -2.409, -3.672), "coupled N20 11780239, production read (L65)": (-0.387, -2.182, -4.312), "coupled N20, own ring (T33 / T35 read)": (-0.3791, -2.1451, -4.2712),
              "coupled N30 11781412, own ring (T33 / T35 read)": (-0.3808, -2.0290, -4.2599)}


def pair_dirs() -> list[Path]:
    """Every pair read that can hold a field of this table (T35, T36, T37)."""
    return [d for root in (T33.T35, T33.T36, T37) for d in sorted(root.glob("pair_*")) if (d / "bem.json").exists()]


def read_all(tag: str) -> dict:
    """The quantities of one field: T36 ``pair_data`` plus the seam flap, the tip strips and (when an ``amp_*`` read holds the field) the TE residual under K_eff / K alone."""
    dirs = pair_dirs()
    d = T36M.pair_data(dirs, tag)
    rr = d["ref_r"] / T33.R_ROTOR
    z08 = 0.8 * T33.R_ROTOR - T33.R_HUB
    flap = next(json.loads((x / "field.json").read_text())["material_points"] for x in dirs if tag in json.loads((x / "field.json").read_text())["material_points"]["U_bd_m"])
    d["flap_te_08"] = T36M.at(np.array(flap["z"]), np.array(flap["U_bd_m"][tag]["te"][0]), z08)
    d["tip"] = [T36M.at(rr, d["skin_arc"], x) for x in TIP_RR]
    d["rr"] = rr
    return d


def amp_data(tag: str) -> dict | None:
    """TE residual at r/R 0.822 and production twist (0.8 R, 0.95 R, tip 0.98 R) of the K_eff and K-only aero responses of field ``tag`` (``amp_*`` reads: profiles and decomp), or ``None``."""
    dirs = [d for d in sorted(T37.glob("amp_*")) if (d / "decomp.json").exists() and (d / "profiles.json").exists()]
    try:
        dec = {x: T33.merged(dirs, "decomp", "meshes")[tag + x] for x in "ak"}
        prof = {x: T33.merged(dirs, "profiles", "meshes")[tag + x] for x in "ak"}
    except KeyError:
        return None
    rr = np.array(dec["a"]["ref_r"]) / T33.R_ROTOR
    te = {x: float(dec[x]["strips"][int(np.argmin(abs(rr - 0.822)))]["regions"].get("te", {"rms_mm": np.nan})["rms_mm"]) for x in "ak"}
    tw = {x: [T36M.at(rr, np.array(prof[x]["strips"]["deg"]["skin_arc"]), q) for q in (0.8, 0.95, 0.98)] for x in "ak"}
    return {"te": te, "factor_te": te["a"] / te["k"], "twist_a": tw["a"], "twist_k": tw["k"], "factor_twist": [a / k for a, k in zip(tw["a"], tw["k"], strict=True)]}


def cmd_table(a) -> int:
    meshes = [m for m in ("n20", "n30", "n40") if (T37 / f"var_{m}.json").exists()]
    docs = {m: json.loads((T37 / f"var_{m}.json").read_text()) for m in meshes}
    out = ["# L5 T37: load introduction as a chordwise pressure-difference law (tools/l5tw_t37_load_intro.py table; S5 S6 S10 S15)", ""]
    out += ["## Variants and how far each is from conservative before its correction", "",
            ("`correction` = size of the minimum-norm correction (weights = node tributary area) that restores the production strip force and moment, relative to them; median / maximum over the 44 strips with two webs. "
             "A law that already carries the strip moment needs little."), ""]
    rows = [[m.upper(), v, WHAT[v], " / ".join(f"{x:.3f}" for x in d["correction"][v]["force_correction_median_max"]), " / ".join(f"{x:.3f}" for x in d["correction"][v]["moment_correction_median_max"]),
             f"{d['correction'][v]['left_after_correction']:.1e}"] for m, d in docs.items() for v in ("p", "q", "u", "v")]
    out += T33.md(rows, ["mesh", "variant", "law", "force correction median / max", "moment correction median / max", "deviation left after it"])
    out += ["## TE share of the strip force (behind the trailing web) at r/R 0.783 / 0.803 / 0.822 / 0.842 and of the strip moment about its centroid", ""]
    rows = []
    for m, d in docs.items():
        for v in ("s", *VARIANTS):
            sh = [min((q for q in d["te_shares"][v] if q), key=lambda q: abs(q["r_over_R"] - x)) for x in (0.783, 0.803, 0.822, 0.842)]
            rows.append([m.upper(), v, " / ".join(f"{q['te_force_share']:.3f}" for q in sh), " / ".join(f"{q['te_moment_share']:+.3f}" for q in sh)])
    out += T33.md(rows, ["mesh", "variant", "TE force share", "TE moment share"])
    out += [("Share of the strip force behind the trailing web that the LAW ALONE puts there (analytic, before the correction; `f` = chord fraction behind the web from the T36 shares, strip `cl`, `cm` of the N30 run): "
             "flat plate `p` and cambered `q` at r/R 0.783 / 0.803 / 0.822 / 0.842."), ""]
    strips = np.load(T33.FIELDS["n30"][1])
    cols = list(strips["strip_cols"])
    cl, cm = strips["strips"][:, cols.index("cl")], strips["strips"][:, cols.index("cm")]
    rows = []
    for m in meshes:
        sh36 = json.loads((T33.T36 / f"var_{m}.json").read_text())["shares"]
        idx = [min((k for k, q in enumerate(sh36) if q), key=lambda k: abs(sh36[k]["r_over_R"] - x)) for x in (0.783, 0.803, 0.822, 0.842)]
        xw = [1.0 - sh36[k]["f_te_chord_fraction"] for k in idx]  # web position from the leading edge
        flat = [float(1.0 - g_flat(np.array(x)) / (np.pi / 2.0)) for x in xw]
        camb = [float((2.0 * (cl[k] + 4.0 * cm[k]) / np.pi * (np.pi / 2.0 - g_flat(np.array(x))) - 32.0 * cm[k] / np.pi * (np.pi / 8.0 - g_camber(np.array(x)))) / cl[k]) for k, x in zip(idx, xw, strict=True)]
        rows.append([m.upper(), " / ".join(f"{x:.3f}" for x in xw), " / ".join(f"{cl[k]:.2f} / {cm[k]:+.3f}" for k in idx), " / ".join(f"{x:.3f}" for x in flat), " / ".join(f"{x:.3f}" for x in camb)])
    out += T33.md(rows, ["mesh", "trailing web from the LE (x/c)", "cl / cm of the strips", "flat plate (p) TE share", "cambered (q) TE share"])
    if all("control_w_vs_t36_d" in d for d in docs.values() if d["tag"] != "n40"):
        out += ["Control: `w` against T36 `d` (max abs dU, m): " + "; ".join(f"{m.upper()} {d['control_w_vs_t36_d']['max_abs_dU_m']:.1e}" for m, d in docs.items() if "control_w_vs_t36_d" in d) + ".", ""]
    out += ["Negative pivots of K_eff in these solves: " + "; ".join(f"{m.upper()} {d['negative_pivots_K_eff']}" for m, d in docs.items()) + " (T36: N40 has one, at the web end z 112.01-112.47 m).", ""]
    tags = {(m, v): m + v for m in meshes for v in ORDER}
    data = {}
    for key, tag in tags.items():
        try:
            data[key] = read_all(tag)
        except (KeyError, StopIteration, TypeError, FileNotFoundError):
            continue
    quantities = {"TE residual r/R 0.822 [mm]": lambda d: float(d["te_mm"][int(np.argmin(abs(d["rr"] - 0.822)))]), "chord line z 93 m [deg]": lambda d: T36M.at(d["chord_z"], d["chord_deg"], 93.0),
                  "chord line z 94 m [deg]": lambda d: T36M.at(d["chord_z"], d["chord_deg"], 94.0), "chord line z 95 m [deg]": lambda d: T36M.at(d["chord_z"], d["chord_deg"], 95.0),
                  "chord line z 96 m [deg]": lambda d: T36M.at(d["chord_z"], d["chord_deg"], 96.0), "production twist 0.6 R [deg]": lambda d: T36M.at(d["rr"], d["skin_arc"], 0.6),
                  "production twist 0.8 R [deg]": lambda d: T36M.at(d["rr"], d["skin_arc"], 0.8), "production twist 0.95 R [deg]": lambda d: T36M.at(d["rr"], d["skin_arc"], 0.95),
                  **{f"production twist tip strip {x} R [deg]": (lambda d, i=i: d["tip"][i]) for i, x in enumerate(TIP_RR)}, "box twist 0.8 R [deg]": lambda d: T36M.at(d["rr"], d["box"], 0.8),
                  "box twist 0.95 R [deg]": lambda d: T36M.at(d["rr"], d["box"], 0.95), "trailing-edge seam flap 0.8 R [m]": lambda d: d["flap_te_08"],
                  "BEM flexible-minus-rigid thrust [% of rigid]": lambda d: d["bem"]["thrust"], "BEM flexible-minus-rigid power [% of rigid]": lambda d: d["bem"]["power"]}
    out += ["## Quantities per variant and mesh; steps against the S6 band (1 %; BEM deltas 0.2 pp) and whether they contract", "",
            "Step = finer - coarser; `%` = step as % of the finer value (T33 convention); `band` inside / OUT at 1 % (0.2 pp for the BEM rows; applied mechanically to the diagnostic rows too); `contracts` = the second step is smaller than the first.", ""]
    for name, q in quantities.items():
        rows = []
        for v in ORDER:
            vals = [q(data[(m, v)]) if (m, v) in data else float("nan") for m in ("n20", "n30", "n40")]
            if not np.isfinite(vals).any():
                continue
            st = [vals[1] - vals[0], vals[2] - vals[1]]
            pct = [100.0 * st[0] / abs(vals[1]) if vals[1] else float("nan"), 100.0 * st[1] / abs(vals[2]) if vals[2] else float("nan")]
            bem = name.startswith("BEM")
            band = ["-" if not np.isfinite(x) else ("inside" if abs(s_) <= 0.2 else "OUT") if bem else ("inside" if abs(x) <= 1.0 else "OUT") for x, s_ in zip(pct, st, strict=True)]
            rows.append([v, WHAT[v], *[f"{x:+.4f}" for x in vals], f"{st[0]:+.4f} ({pct[0]:+.2f} %) {band[0]}", f"{st[1]:+.4f} ({pct[1]:+.2f} %) {band[1]}",
                         "-" if not np.isfinite(st).all() else "yes" if abs(st[1]) < abs(st[0]) else "NO"])
        out += [f"### {name}", "", *T33.md(rows, ["variant", "load introduction", "N20", "N30", "N40", "N20 -> N30", "N30 -> N40", "contracts"])]
    rows = []
    for m in meshes:
        for v in ("s", *VARIANTS):
            am = amp_data(m + v)
            if am:
                rows.append([m.upper(), v, f"{am['te']['k']:.1f}", f"{am['te']['a']:.1f}", f"{am['factor_te']:.2f}", " / ".join(f"{x:.3f}" for x in am["factor_twist"])])
    if rows:
        out += ["## K_G + K_SP amplification (aero load alone): TE residual at r/R 0.822 under K only and under K_eff, their ratio, and the ratio of the production twist at 0.8 / 0.95 / 0.98 R", "",
                *T33.md(rows, ["mesh", "variant", "K only [mm]", "K_eff [mm]", "factor", "twist K_eff / K only 0.8 / 0.95 / 0.98 R"])]
    out += ["## References already in the Log for the production twist (mesh sense, deg) at r/R 0.6 / 0.8 / 0.95: no verdict", "", *T33.md([[k, *[f"{x:+.4f}" for x in v]] for k, v in REFERENCES.items()], ["reference", "0.6 R", "0.8 R", "0.95 R"])]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\n".join(out) + "\n")
    print(f"written {a.out} ({len(out)} lines)")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("variants", help="SLURM stage: the load-introduction variants of one mesh")
    v.add_argument("--run", type=Path, required=True)
    v.add_argument("--tag", choices=("n20", "n30", "n40"), required=True)
    v.add_argument("--strips-from", type=Path, required=True)
    v.add_argument("--like", type=Path, default=None)
    v.add_argument("--snap", type=Path, default=T33.DEFAULT_SNAP)
    v.set_defaults(fn=cmd_variants)
    t = sub.add_parser("table", help="table.md of the variants (login node)")
    t.add_argument("--out", type=Path, required=True)
    t.set_defaults(fn=cmd_table)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
