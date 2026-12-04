#!/usr/bin/env python
"""Section-level sensitivity of the trailing-edge (TE) modelling choices of the windIO v2 blade (no mesh, seconds).

The shell mesh departs from the yaml at the TE in three ways (review 2026-12-04):

* A  the open (flat-back) TE of every master aerofoil is collapsed to its midpoint before the loft
     (``geometry._build_windio2_surface``, S20), so the flat-back face does not exist;
* B  hence ``nd_arc`` is normalised on the closed perimeter, not on the windIO one (TE midpoint -> suction -> LE ->
     pressure -> TE midpoint, the two face legs included): every layer boundary moves by ~g (nd - 1/2);
* C  ``gmsh_skin.fill_te_coating_cells`` gives the gelcoat-only TE band the laminate of its neighbour.

This tool builds the thin-wall section from the yaml alone in both geometries and with both laminates, and compares
EA, principal EI (flap, edge), the multi-cell Bredt GJ and the mass per length:

  spec    open aerofoil + flat-back face, windIO nd_arc, laminate as written      (the yaml to the letter)
  spec+C  the same with the coating-only TE band filled from its neighbour
  mesh    TE collapsed, nd_arc on the closed perimeter, laminate as written        (A + B)
  mesh+C  the same with the fill                                                   (A + B + C: the production mesh)

Conventions (the mesher's, so that only A, B, C differ): masters blended in relative thickness (PCHIP in arc fraction,
then PCHIP in rthick), chord and rthick PCHIP in eta, anchors and layer thickness linear in eta, wall on the outer
mould line (no mid-surface inset: absolute values run high, the ratios between variants are the result), membrane
stiffness sum(Qbar11 t), wall shear stiffness sum(G12 t), webs straight between their anchors.

Limits: thin wall, no warping restraint, no solid TE.  The numbers are differences between modelling choices of the
same section, not a comparison with the deck (for the deck's TE wedge see odd/tasks/l3-outboard-section-stiffness.md
L23, L29).

  python tools/l3_te_closure_sensitivity.py [--yaml FILE] [--stations 0.3 0.5 ...] [--out FILE.json]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

sys.path.insert(0, str(Path(__file__).resolve().parent))
import yaml_layup_independent as ev  # noqa: E402
from bredt_deck import multicell_bredt  # noqa: E402

STATIONS = (0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95)
VARIANTS = (("spec", False, False), ("spec+C", False, True), ("mesh", True, False), ("mesh+C", True, True))
N_ARC = 2001
N_WEB = 40


def masters(data, collapse_te: bool):
    """Master curves s -> (x, y)/chord, s the normalised arc of the (optionally TE-collapsed) open profile, by rthick."""
    out = {}
    for a in data["airfoils"]:
        xy = np.column_stack([a["coordinates"]["x"], a["coordinates"]["y"]]).astype(float)
        if np.mean(xy[1 : np.argmin(xy[:, 0]), 1]) < 0:  # windIO order: TE -> suction -> LE -> pressure -> TE
            xy = xy[::-1]
        if collapse_te:
            xy[0] = xy[-1] = (xy[0] + xy[-1]) / 2  # geometry._build_windio2_surface (S20)
        arc = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
        keep = np.r_[True, np.diff(arc) > 0]
        out[float(a["rthick"])] = PchipInterpolator(arc[keep] / arc[-1], xy[keep])
    return dict(sorted(out.items()))


def contour(data, eta: float, collapse_te: bool):
    """(nd, xy [m]) of the closed section loop, nd the arc fraction from the TE midpoint; nd[-1] = 1 repeats nd[0]."""
    outer = data["components"]["blade"]["outer_shape"]
    curves = masters(data, collapse_te)
    rthick = float(PchipInterpolator(outer["rthick"]["grid"], outer["rthick"]["values"])(eta))
    chord = float(PchipInterpolator(outer["chord"]["grid"], outer["chord"]["values"])(eta))
    s = np.linspace(0.0, 1.0, N_ARC)
    stack = np.array([c(s) for c in curves.values()])
    xy = PchipInterpolator(np.array(list(curves)), stack, axis=0)(rthick) * chord
    mid = (xy[0] + xy[-1]) / 2
    loop = np.vstack([mid, xy, mid])  # the two face legs (zero length when the TE is collapsed)
    arc = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(loop, axis=0), axis=1))]
    keep = np.r_[True, np.diff(arc) > 0]
    return arc[keep] / arc[-1], loop[keep], chord, float(np.linalg.norm(xy[0] - xy[-1]))


def section(data, eta: float, collapse_te: bool, fill: bool) -> dict:
    structure = data["components"]["blade"]["structure"]
    table = ev.anchor_table(structure)
    mats = {m["name"]: m for m in data["materials"]}
    nd0, xy0, chord, gap = contour(data, eta, collapse_te)
    at = lambda q: np.column_stack([np.interp(q, nd0, xy0[:, k]) for k in (0, 1)])  # noqa: E731

    skin, web_layers = [], {}
    for layer in structure["layers"]:
        t = ev.interp(layer["thickness"], eta, linear=True)
        if t <= 0:
            continue
        a, b = (ev.arc(table, layer[k], eta, linear=True) for k in ("start_nd_arc", "end_nd_arc"))
        mat = mats[layer["material"]]
        q11 = float(ev.moduli(mat, np.radians(ev.interp(layer["fiber_orientation"], eta, linear=True)))[0])
        g12 = float(mat["G"][0]) if mat["orth"] else float(mat["E"]) / (2 * (1 + float(mat["nu"])))
        rec = (a, b, t, q11, g12, float(mat["rho"]), bool(mat["orth"]))
        (web_layers.setdefault(layer["web"], []) if "web" in layer else skin).append(rec)
    webs = []  # TE -> LE
    for web in structure["webs"]:
        if web["name"] in web_layers:
            ends = [ev.arc(table, web[k], eta, linear=True) for k in ("start_nd_arc", "end_nd_arc")]
            webs.append((ends[0], ends[1], web_layers[web["name"]]))
    webs.sort(key=lambda w: w[0])

    breaks = {0.0, 1.0, *nd0.tolist()} | {x for rec in skin for x in rec[:2]} | {x for w in webs for x in w[:2]}
    nd = np.array(sorted(x for x in breaks if 0.0 <= x <= 1.0))
    pts = at(nd)[:-1]  # nd = 1 is the first vertex again
    mid_nd = 0.5 * (nd[:-1] + nd[1:])
    length = np.linalg.norm(np.diff(at(nd), axis=0), axis=1)
    stacks = [[rec for rec in skin if rec[0] <= m <= rec[1]] for m in mid_nd]
    n_filled = 0
    if fill:  # gmsh_skin.fill_te_coating_cells: a coating-only band touching the seam takes its neighbour's laminate
        for order in (range(len(stacks)), range(len(stacks) - 1, -1, -1)):
            band = []
            for i in order:
                if any(rec[6] for rec in stacks[i]):
                    for j in band:
                        stacks[j] = stacks[i]
                    n_filled += len(band)
                    break
                band.append(i)
    q_t = np.array([sum(r[2] * r[3] for r in st) for st in stacks])
    g_t = np.array([sum(r[2] * r[4] for r in st) for st in stacks])
    m_t = np.array([sum(r[2] * r[5] for r in st) for st in stacks])
    keep = length > 0
    cell = np.zeros(len(mid_nd), int)
    for k, (a, b, _) in enumerate(webs):
        cell[(mid_nd > a) & (mid_nd < b)] = k + 1
    bredt_webs, w_xy, w_len, w_q, w_m = [], [], [], [], []
    for a, b, recs in webs:
        i_s, i_p = int(np.argmin(np.abs(nd[:-1] - a))), int(np.argmin(np.abs(nd[:-1] - b)))
        bredt_webs.append({"i_s": i_s, "i_p": i_p, "gt": sum(r[2] * r[4] for r in recs)})
        q = (np.arange(N_WEB) + 0.5) / N_WEB
        w_xy.append(pts[i_s] + q[:, None] * (pts[i_p] - pts[i_s]))
        w_len.append(np.full(N_WEB, np.linalg.norm(pts[i_p] - pts[i_s]) / N_WEB))
        w_q.append(np.full(N_WEB, sum(r[2] * r[3] for r in recs)))
        w_m.append(np.full(N_WEB, sum(r[2] * r[5] for r in recs)))
    # a zero-length segment (collapsed face) carries nothing; Bredt needs positive shear stiffness on the others
    gj = multicell_bredt(pts[np.r_[keep]], g_t[keep], cell[keep], _reindex(bredt_webs, keep))["gj"]

    mid_xy = 0.5 * (at(nd)[:-1] + at(nd)[1:])
    xy_all = np.vstack([mid_xy, *w_xy]) if w_xy else mid_xy
    ea_all = np.r_[q_t * length, *[q * ln for q, ln in zip(w_q, w_len, strict=True)]]
    ea = float(ea_all.sum())
    d = xy_all - (ea_all[:, None] * xy_all).sum(axis=0) / ea
    inertia = np.array([[np.sum(ea_all * d[:, 1] ** 2), -np.sum(ea_all * d[:, 0] * d[:, 1])],
                        [-np.sum(ea_all * d[:, 0] * d[:, 1]), np.sum(ea_all * d[:, 0] ** 2)]])
    ei = np.linalg.eigvalsh(inertia)
    mass = float((m_t * length).sum() + sum((m * ln).sum() for m, ln in zip(w_m, w_len, strict=True)))
    return {"eta": eta, "chord": chord, "te_gap_m": gap, "EA": ea, "EI_flap": float(ei[0]), "EI_edge": float(ei[1]),
            "GJ": float(gj), "mass": mass, "n_webs": len(webs), "segments_filled": n_filled,
            "te_band_gt_min": float(g_t[keep].min())}


def _reindex(webs, keep):
    new = np.cumsum(keep) - 1
    return [{**w, "i_s": int(new[w["i_s"]]), "i_p": int(new[w["i_p"]])} for w in webs]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--yaml", type=Path, default=ev.DEFAULT_YAML)
    ap.add_argument("--stations", type=float, nargs="+", default=list(STATIONS))
    ap.add_argument("--out", type=Path)
    args = ap.parse_args(argv)
    data = ev.load(args.yaml)
    keys = ("EA", "EI_flap", "EI_edge", "GJ", "mass")
    rows = []
    print("percent change with respect to 'spec' (the yaml to the letter)")
    print(f"{'eta':>5} {'gap mm':>7} {'variant':>7} " + " ".join(f"{k:>8}" for k in keys))
    for eta in args.stations:
        res = {name: section(data, eta, collapse, fill) for name, collapse, fill in VARIANTS}
        base = res["spec"]
        rows.append({"eta": eta, **res})
        for name, r in res.items():
            if name == "spec":
                print(f"{eta:5.2f} {base['te_gap_m'] * 1e3:7.1f} {name:>7} " + " ".join(f"{base[k]:8.3e}" for k in keys))
            else:
                print(f"{'':5} {'':7} {name:>7} " + " ".join(f"{100 * (r[k] / base[k] - 1):+8.2f}" for k in keys))
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps({"yaml": str(args.yaml), "variants": [v[0] for v in VARIANTS], "rows": rows}, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
