"""L3 v2 closure T48b (odd/tasks/l3-v2-closure.md S29): no-FE layup evidence for the S-1 residuals.  Read-only, nothing asserted.

Per eta 0.20, 0.25 ... 0.95 from the windIO v2 topology the mesher uses (``Blade.read_yaml(...).windio2_topology``):

(a) metre width (polyline along our loft surface, between the two nd_arc boundaries of the layer) of the spar caps, the LE
    reinforcement and the TE reinforcements vs the yaml ``width:`` values (T45-1);
(b) thin-wall section integrals from the topology cells (skin and webs): mass/length sum rho t ds, EA = sum E1 t ds, the
    E1-centroid and the principal EI_flap (smaller) / EI_edge (larger) = principal values of sum E1 t (y y^T) ds about that
    centroid, with and without the gelcoat layer, vs deck M11 / K33 / elastic-centre principal EI, vs ElastoDyn
    mass / FlpStff / EdgStff and vs the shell S-1 values (``logs/l3v2/sections/shell_s1_raw.json``, N=20, see SHELL_S1);
(c) the web-cap overlap mass: web height beyond the cap inner face, per eta (T45-4);
(d) the Steiner term sum A_k e_k^2 lost at thickness steps, from the cached N20 mesh arrays (never rebuilt), as a fraction of
    the section EI (T45-3 / T46-1).

Integration rules (what the numbers mean)
* Every layer is a thin strip at its TRUE place: layer k of a skin cell sits at depth sum_{j<k} t_j + t_k/2 inward of the
  OML along the contour normal (source order OML -> inward, as ``map_stack``), its length is the length of that offset
  curve, and its weights are rho t and E1 t (E1 = E[0] of the material; every windIO v2 layer of the official blade has
  fibre angle 0, the tool records the largest |angle| it meets).  Web layers: core on the chart line, LE skin at +n_LE,
  TE skin at -n_LE (``map_stack``).  Each own-thickness term t^3/12 is neglected (thin wall).
* ``trimmed``: webs end at the cap inner face (skin thickness / |cos| of the web-normal angle), the material that exists.
  ``topology``: webs run OML point to OML point as the topology (and the mesher before the inset) has them, so the web
  overlaps the skin; the difference is (c).
* The section is cut by the plane z = const; the prebend/sweep slope of the axis (< 0.3 % in area) is not corrected.
* ``gel``: all layers; ``nogel``: the Gelcoat layers (UV_protection) removed from mass and stiffness, the other layers
  keep their positions.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l3v2_t48b_layup.py [--out logs/l3v2/t48b_layup.json] [--d-stations N]
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
YAML = ROOT / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
DECK = ROOT / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
ELASTODYN = ROOT / "tests/IEA15MW/reference/IEA-15-240-RWT_ElastoDyn_blade.dat"
#: N=20 S-1 channels of the corrected extraction (job 11758420, mesh line in logs/l3v2/bd_variants/shell_fixed.out:9);
#: ``shell_s1_raw_armbug.json`` beside it is the pre-fix output and is not used.
SHELL_S1 = ROOT / "logs/l3v2/sections/shell_s1_raw.json"
BLADE_LENGTH = 117.0
ETAS = tuple(round(0.20 + 0.05 * i, 2) for i in range(16))
BAND = (0.2, 0.85)
STEP = 0.02  # contour sub-step [m]
D_WINDOW = 0.0025  # (d): half width in eta of the window the cached elements are averaged over (~0.3 m, 2-3 bays)

LAYER_NAMES = {  # key -> (yaml layer name, which side of the arc interval the width is measured on)
    "cap_ss": "Spar_Cap_SS", "cap_ps": "Spar_Cap_PS", "le": "LE_reinforcement",
    "te_ss": "TE_reinforcement_SS", "te_ps": "TE_reinforcement_PS",
}


# ------------------------------------------------------------------------------------------------ pure integrals
def layer_segments(p0, p1, layers, normal0=None, normal1=None, tags=None) -> dict:
    """Weighted line segments of one wall piece: one row per (segment, layer).

    ``p0``/``p1``: (2,) or (n, 2) segment ends of the chart line; ``layers``: (rho, E1, t, z) with z the signed offset of
    the layer from the chart line along the unit normals ``normal0``/``normal1`` at the two ends (default: the left
    normal of p0 -> p1).  Each layer is the chart segment moved by z * normal at each end (so a curved contour keeps its
    offset-curve length).  Weights per unit length: ``mw = rho t``, ``ew = E1 t``.  ``tags``: one bool per layer.
    """
    p0 = np.atleast_2d(np.asarray(p0, float))
    p1 = np.atleast_2d(np.asarray(p1, float))
    if normal0 is None or normal1 is None:
        tan = p1 - p0
        tan = tan / np.linalg.norm(tan, axis=1, keepdims=True)
        left = np.stack([-tan[:, 1], tan[:, 0]], axis=1)
        normal0 = left if normal0 is None else normal0
        normal1 = left if normal1 is None else normal1
    n0 = np.broadcast_to(np.atleast_2d(np.asarray(normal0, float)), p0.shape)
    n1 = np.broadcast_to(np.atleast_2d(np.asarray(normal1, float)), p1.shape)
    tags = [False] * len(layers) if tags is None else list(tags)
    out = {k: [] for k in ("x0", "y0", "x1", "y1", "mw", "ew", "tag")}
    for (rho, e1, t, z), tag in zip(layers, tags, strict=True):
        a, b = p0 + z * n0, p1 + z * n1
        n = len(a)
        for key, col in (("x0", a[:, 0]), ("y0", a[:, 1]), ("x1", b[:, 0]), ("y1", b[:, 1]), ("mw", np.full(n, rho * t)),
                         ("ew", np.full(n, e1 * t)), ("tag", np.full(n, tag))):
            out[key].append(col)
    return {k: (np.concatenate(v) if v else np.zeros(0, bool if k == "tag" else float)) for k, v in out.items()}


def concat_segments(parts) -> dict:
    parts = [p for p in parts if len(p["mw"])]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def section_integrals(segs: dict, drop=None) -> dict:
    """Mass, EA, E1-centroid and the principal EI about it of weighted straight segments (exact for polylines).

    Segment of length L, midpoint c, unit tangent tau, weights mw, ew: mass += mw L, EA += ew L, first moment ew L c,
    second moment about the origin ew L (c c^T + L^2/12 tau tau^T).  ``drop``: bool per row, rows removed.
    Returns mass [kg/m], ea [N], xc, yc [m], ei_lo/ei_hi [N m^2] (principal values; lo = flap, hi = edge), theta_deg (angle
    of the lo axis from x), ixx (sum y^2), iyy (sum x^2), ixy about the centroid.
    """
    keep = np.ones(len(segs["mw"]), bool) if drop is None else ~np.asarray(drop, bool)
    x0, y0, x1, y1 = (segs[k][keep] for k in ("x0", "y0", "x1", "y1"))
    mw, ew = segs["mw"][keep], segs["ew"][keep]
    dx, dy = x1 - x0, y1 - y0
    length = np.hypot(dx, dy)
    ok = length > 0
    tx, ty = np.divide(dx, length, out=np.zeros_like(dx), where=ok), np.divide(dy, length, out=np.zeros_like(dy), where=ok)
    cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
    w = ew * length
    ea = float(w.sum())
    xc, yc = float((w * cx).sum() / ea), float((w * cy).sum() / ea)
    ux, uy = cx - xc, cy - yc
    sxx = float((w * (uy**2 + length**2 / 12 * ty**2)).sum())  # sum E1 t y^2 ds: bending about x (flap-like)
    syy = float((w * (ux**2 + length**2 / 12 * tx**2)).sum())
    sxy = float((w * (ux * uy + length**2 / 12 * tx * ty)).sum())
    lam, vec = np.linalg.eigh(np.array([[sxx, sxy], [sxy, syy]]))
    return {"mass": float((mw * length).sum()), "ea": ea, "xc": xc, "yc": yc, "ei_lo": float(lam[0]), "ei_hi": float(lam[1]),
            "theta_deg": float(np.degrees(np.arctan2(vec[1, 0], vec[0, 0]))), "ixx": sxx, "iyy": syy, "ixy": sxy}


# ------------------------------------------------------------------------------------------------ yaml / topology helpers
def material_e1_rho(material) -> tuple[float, float]:
    e = np.atleast_1d(np.asarray(material["E"], float))
    return float(e[0]), float(np.mean(np.asarray(material["rho"], float)))


def sample_layers(cell, z_of, gel_name="Gelcoat"):
    """(rho, E1, t, z) per layer of a topology cell, z from ``z_of(k, thickness list)``; tags = gelcoat layers."""
    ts = [float(l.thickness_m) for l in cell.layers]
    layers, tags, angle = [], [], 0.0
    for k, l in enumerate(cell.layers):
        e1, rho = material_e1_rho(l.material)
        layers.append((rho, e1, ts[k], z_of(k, ts)))
        tags.append(l.material_name == gel_name)
        angle = max(angle, abs(float(l.fiber_angle_deg)))
    return layers, tags, angle


def skin_depth(k, ts):
    """Depth (inward of the OML) of the middle of layer k: layers listed OML -> inward."""
    return sum(ts[:k]) + ts[k] / 2


def web_offset(k, ts):
    """Signed offset along n_LE of web layer k: [LE skin, core, TE skin] with the core on the chart line (map_stack)."""
    if len(ts) != 3:  # not the supported triple: centre the whole stack on the chart line
        return sum(ts[:k]) + ts[k] / 2 - sum(ts) / 2
    return (ts[0] / 2 + ts[1] / 2, 0.0, -(ts[1] / 2 + ts[2] / 2))[k]


def yaml_width(structure, name, eta) -> float:
    for anchor in structure["anchors"]:  # the yaml keeps ``width:`` on the anchor of the same name as the layer
        if anchor["name"] == name and "width" in anchor:
            return float(np.interp(eta, anchor["width"]["grid"], anchor["width"]["values"]))
    return float("nan")


def load_topology():
    from aeroelast.models.blade.numad.objects.blade import Blade

    blade = Blade()
    blade.read_yaml(str(YAML))
    return blade.windio2_topology


class Contour:
    """The OML polyline of one section with the cells' vertex ranges, vertex normals and orientation."""

    def __init__(self, topo, eta, sec, step=STEP):
        self.arc, self.pos = topo._skin_interpolator(eta)
        a0, a1 = self.arc[0], self.arc[-1]
        self.dist = lambda nd: a0 + (1.0 - nd) * (a1 - a0)
        verts, self.cell_range, self.vertex_of = [], [], {}
        for i, cell in enumerate(sec.skin_cells):
            lo, hi = cell.nd_bounds
            da, db = self.dist(lo), self.dist(hi)
            m = max(2, int(math.ceil(abs(db - da) / step)))
            pts = np.asarray(self.pos(np.linspace(da, db, m + 1)), float)[:, :2]
            start = len(verts) - (1 if i else 0)
            verts.extend(pts[1:] if i else pts)
            self.cell_range.append((start, len(verts) - 1))
            self.vertex_of[lo], self.vertex_of[hi] = start, len(verts) - 1
        v = np.asarray(verts)
        closed = np.linalg.norm(v[-1] - v[0]) < 1e-6
        u = v[:-1] if closed else v  # unique vertices of the closed curve
        n = len(u)
        tan = np.roll(u, -1, axis=0) - np.roll(u, 1, axis=0) if closed else np.gradient(u, axis=0)
        tan /= np.linalg.norm(tan, axis=1, keepdims=True)
        area = 0.5 * float(np.sum(u[:, 0] * np.roll(u[:, 1], -1) - np.roll(u[:, 0], -1) * u[:, 1]))
        left = np.stack([-tan[:, 1], tan[:, 0]], axis=1)
        inward = left if area > 0 else -left  # counter-clockwise contour: the left normal points inside
        self.verts = v
        self.inward = np.vstack([inward, inward[:1]]) if closed else inward
        self.n_unique = n

    def cell_vertices(self, i):
        s, e = self.cell_range[i]
        return self.verts[s:e + 1], self.inward[s:e + 1]


def surface_length(contour: Contour, nd_a, nd_b, n=400):
    """(polyline length along the loft surface [m], dimensional arc difference [m], straight chord [m]) between two nd_arc."""
    da, db = contour.dist(nd_a), contour.dist(nd_b)
    pts = np.asarray(contour.pos(np.linspace(da, db, n + 1)), float)
    return float(np.linalg.norm(np.diff(pts, axis=0), axis=1).sum()), float(abs(db - da)), float(np.linalg.norm(pts[-1] - pts[0]))


def widths(topo, contour: Contour, eta, structure) -> dict:
    """(a): our metre width of each reinforcement vs the yaml width at eta."""
    pos = topo._positions(eta, "skin")
    out = {}
    for key, name in LAYER_NAMES.items():
        a, b = pos.get(("layer", name, "start_nd_arc")), pos.get(("layer", name, "end_nd_arc"))
        want = yaml_width(structure, name, eta)
        if a is None or b is None or a == b:
            out[key] = {"ours_m": 0.0 if a is not None else float("nan"), "yaml_m": want, "arc_m": float("nan"),
                        "chord_m": float("nan"), "ratio": float("nan"), "nd": [a, b]}
            continue
        poly, darc, chord = surface_length(contour, a, b)
        out[key] = {"ours_m": poly, "arc_m": darc, "chord_m": chord, "yaml_m": want,
                    "ratio": poly / want if want > 0 else float("nan"), "nd": [a, b]}
    return out


# ------------------------------------------------------------------------------------------------ section build
def build_section(topo, eta, step=STEP) -> dict:
    """Segment tables for the skin and the webs of one section, plus the web-cap overlap data."""
    sec = topo.section(eta)
    contour = Contour(topo, eta, sec, step)
    max_angle = 0.0
    skin_parts = []
    for i, cell in enumerate(sec.skin_cells):
        layers, tags, ang = sample_layers(cell, skin_depth)
        max_angle = max(max_angle, ang)
        P, N = contour.cell_vertices(i)
        skin_parts.append(layer_segments(P[:-1], P[1:], layers, N[:-1], N[1:], tags))
    point_by_id = {ident: p for p in sec.points for ident in p.identities}
    def anchor_xy(name):
        hits = [p for ident, p in point_by_id.items() if ident[1] == name and ident[2] == "start_nd_arc"]
        return np.asarray(hits[0].xyz)[:2] if hits else None

    le, te = anchor_xy("LE"), anchor_xy("TE")
    if le is None or te is None:
        raise RuntimeError(f"eta {eta}: no LE/TE anchor in the section points")
    to_le = le - te

    def skin_thickness_at(nd):
        ts = [c.thickness_m for c in sec.skin_cells if c.nd_bounds[0] == nd or c.nd_bounds[1] == nd]
        return float(np.mean(ts)) if ts else float("nan")

    webs = []
    for name, (ps, pe) in sec.webs:
        A, Bp = np.asarray(ps.xyz)[:2], np.asarray(pe.xyz)[:2]
        length = float(np.linalg.norm(Bp - A))
        w = (Bp - A) / length
        n_le = np.array([-w[1], w[0]])
        n_le = n_le if n_le @ to_le > 0 else -n_le
        cells = [c for c in sec.web_cells if c.surface == name]
        ends = []
        for p, direction in ((ps, w), (pe, -w)):  # direction: into the section from this end
            v = contour.vertex_of.get(p.nd_arc)
            n_in = contour.inward[v] if v is not None else None
            cos = abs(float(direction @ n_in)) if n_in is not None else float("nan")
            ends.append({"t": skin_thickness_at(p.nd_arc), "cos": max(cos, 0.2)})
        first, last = cells[0], cells[-1]
        mw_end = []
        for c in (first, last):
            lay, _, _ = sample_layers(c, lambda k, ts: 0.0)
            mw_end.append(sum(r * t for r, _, t, _ in lay))
        webs.append({"name": name, "A": A, "B": Bp, "L": length, "n_le": n_le, "cells": cells, "ends": ends, "mw_end": mw_end})
        for c in cells:
            max_angle = max(max_angle, sample_layers(c, web_offset)[2])
    return {"eta": eta, "sec": sec, "contour": contour, "skin": concat_segments(skin_parts), "webs": webs,
            "max_angle": max_angle}


def web_segments(web, trim: str) -> dict:
    """Weighted segments of one web.  trim: 'topology' (OML to OML), 'inner' (to the cap inner faces) or 'mid' (to the mid surface)."""
    L = web["L"]
    if trim == "topology":
        s0, s1 = 0.0, 1.0
    else:
        k = 1.0 if trim == "inner" else 0.5
        s0 = k * web["ends"][0]["t"] / web["ends"][0]["cos"] / L
        s1 = 1.0 - k * web["ends"][1]["t"] / web["ends"][1]["cos"] / L
    parts = []
    for c in web["cells"]:
        lo, hi = max(c.nd_bounds[0], s0), min(c.nd_bounds[1], s1)
        if hi <= lo:
            continue
        a, b = web["A"] + lo * (web["B"] - web["A"]), web["A"] + hi * (web["B"] - web["A"])
        layers, tags, _ = sample_layers(c, web_offset)
        parts.append(layer_segments(a, b, layers, web["n_le"], web["n_le"], tags))
    return concat_segments(parts) if parts else {k: np.zeros(0) for k in ("x0", "y0", "x1", "y1", "mw", "ew", "tag")}


def overlap_mass(data) -> dict:
    """(c): mass per unit span [kg/m] of web material beyond the cap inner face, mesh (mid-surface ended) and OML ended webs."""
    out = {"mid": 0.0, "oml": 0.0}
    for web in data["webs"]:
        for end, mw in zip(web["ends"], web["mw_end"], strict=True):
            out["oml"] += end["t"] / end["cos"] * mw
            out["mid"] += 0.5 * end["t"] / end["cos"] * mw
    return out


def station_integrals(data) -> dict:
    out = {}
    for trim, label in (("inner", "trimmed"), ("topology", "topology")):
        segs = concat_segments([data["skin"], *(web_segments(w, trim) for w in data["webs"])])
        out[label] = {"gel": section_integrals(segs), "nogel": section_integrals(segs, drop=segs["tag"])}
    return out


# ------------------------------------------------------------------------------------------------ references
def references(etas):
    sys.path.insert(0, str(ROOT / "tools"))
    from beam_reference import load_beamdyn_blade, load_elastodyn_blade

    bd = load_beamdyn_blade(DECK, BLADE_LENGTH)
    ed = load_elastodyn_blade(ELASTODYN, BLADE_LENGTH)
    z = np.asarray(etas) * BLADE_LENGTH
    ref = {
        "deck": {"mass": np.interp(z, bd.z, bd.mass_dens), "ea": np.interp(z, bd.z, bd.ea),
                 "ei_flap": np.interp(z, bd.z, bd.ei_flap_ec), "ei_edge": np.interp(z, bd.z, bd.ei_edge_ec)},
        "ed": {"mass": np.interp(etas, ed.bl_fract, ed.mass_dens), "ea": np.full(len(etas), np.nan),
               "ei_flap": np.interp(etas, ed.bl_fract, ed.ei_flap), "ei_edge": np.interp(etas, ed.bl_fract, ed.ei_edge)},
        "shell": None,
    }
    if SHELL_S1.exists():
        s = json.loads(SHELL_S1.read_text())
        zz, zm = np.asarray(s["z"], float), np.asarray(s["z_mass"], float)
        ref["shell"] = {
            "mass": np.interp(z, zm, s["mass"]), "ea": np.interp(z, zz, s["ea"]),
            "ei_flap": np.interp(z, zz, s["ei_flap"]), "ei_edge": np.interp(z, zz, s["ei_edge"]),
            "res_mass": np.interp(z, zm, np.asarray(s["mass"]) / np.asarray(s["mass_bd"])) - 1,
            "res_ea": np.interp(z, zz, np.asarray(s["ea"]) / np.asarray(s["ea_bd"])) - 1,
            "res_ei_flap": np.interp(z, zz, np.asarray(s["ei_flap"]) / np.asarray(s["ei_flap_bd"])) - 1,
            "res_ei_edge": np.interp(z, zz, np.asarray(s["ei_edge"]) / np.asarray(s["ei_edge_bd"])) - 1,
        }
    return ref


# ------------------------------------------------------------------------------------------------ (d) cached mesh
def load_n20_cache():
    """The cached N=20 raw arrays through the helpers of the v2 tests; None when the cache is cold (the mesh is never built)."""
    sys.path.insert(0, str(ROOT))
    from tests.support import v2_blade

    try:
        return v2_blade, v2_blade.load_raw(0.25, chord_divisions=20, generate=False)
    except FileNotFoundError as exc:
        print(f"(d) skipped: {exc}", file=sys.stderr)
        return v2_blade, None


def steiner_from_cache(v2_blade, raw, etas) -> list[dict]:
    """(d) per eta: sum A_k E1t_k (e_k . u)^2 about each principal axis u over the elements the plane eta cuts, per unit span.

    ``e_k``: the offset of element k's laminate plane in the mesh (centroid of the inset nodes, ``_inset``) from its true
    plane (OML centroid + ``offsets[k]`` along ``normals[k]``), along the element normal; zero on uniform thickness, so
    the sum lives at thickness steps.  Weight per element: area / span extent of the element (its width per unit span).
    """
    tables = json.loads(bytes(raw["tables_json"]).decode())
    mats = tables["materials"]
    e1t_l, rhot_l = [], []
    for layers in tables["layups"]:
        e1t = rhot = 0.0
        for name, t, _ang in layers:
            m = mats[name]
            e = np.atleast_1d(np.asarray(m["E"], float))
            e1t += float(e[0]) * t
            rhot += float(m["rho"]) * t
        e1t_l.append(e1t)
        rhot_l.append(rhot)
    e1t = np.asarray(e1t_l)[raw["layup_id"]]
    rhot = np.asarray(rhot_l)[raw["layup_id"]]
    el = np.asarray(raw["elements"])
    valid = el >= 0
    safe = np.where(valid, el, 0)
    cnt = valid.sum(1)[:, None]
    nodes_oml, nodes_mid = np.asarray(raw["nodes"], float), v2_blade._inset(raw)
    c_oml = (nodes_oml[safe] * valid[..., None]).sum(1) / cnt
    c_mid = (nodes_mid[safe] * valid[..., None]).sum(1) / cnt
    normals, off = np.asarray(raw["normals"], float), np.asarray(raw["offsets"], float)
    c_true = c_oml + off[:, None] * normals
    e_n = ((c_mid - c_true) * normals).sum(1)  # signed offset of the mesh plane from the true plane
    eta_e = np.where(valid, np.asarray(raw["params"])[:, :, 0], np.nan)
    lo, hi = np.nanmin(eta_e, axis=1), np.nanmax(eta_e, axis=1)
    dz = (hi - lo) * BLADE_LENGTH
    out = []
    for eta in etas:
        ov = np.clip(np.minimum(hi, eta + D_WINDOW) - np.maximum(lo, eta - D_WINDOW), 0.0, None)
        sel = (ov > 0) & (dz > 0)
        wa = np.asarray(raw["areas"])[sel] / dz[sel] * ov[sel] / (2 * D_WINDOW)  # width per unit span, window averaged
        wgt = wa * e1t[sel]  # E1 t * width per unit span
        if not sel.any() or wgt.sum() <= 0:
            out.append({"eta": eta, "n_elements": 0})
            continue
        ct, cm = c_true[sel, :2], c_mid[sel, :2]
        cbar_t, cbar_m = (wgt[:, None] * ct).sum(0) / wgt.sum(), (wgt[:, None] * cm).sum(0) / wgt.sum()
        i_true = (wgt[:, None, None] * ((ct - cbar_t)[:, :, None] * (ct - cbar_t)[:, None, :])).sum(0)
        i_mesh = (wgt[:, None, None] * ((cm - cbar_m)[:, :, None] * (cm - cbar_m)[:, None, :])).sum(0)
        lam, vec = np.linalg.eigh(i_true)  # lo = flap, hi = edge
        n2 = normals[sel, :2]
        rec = {"eta": eta, "n_elements": int(sel.sum()), "ei_true_lo": float(lam[0]), "ei_true_hi": float(lam[1]),
               "mass_oml_area": float((wa * rhot[sel]).sum()),
               "n_step_elements": int((np.abs(e_n[sel]) > 1e-4).sum()), "rms_e_n_m": float(np.sqrt(np.mean(e_n[sel] ** 2)))}
        for j, name in enumerate(("flap", "edge")):
            u = vec[:, j]
            steiner = float((wgt * (e_n[sel] * (n2 @ u)) ** 2).sum())
            rec[f"steiner_{name}"] = steiner
            rec[f"steiner_frac_{name}"] = steiner / lam[j]
            rec[f"net_frac_{name}"] = float(u @ (i_mesh - i_true) @ u) / lam[j]
        out.append(rec)
    return out


# ------------------------------------------------------------------------------------------------ report
def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    return o


def band_mask(etas):
    e = np.asarray(etas)
    return (e >= BAND[0] - 1e-9) & (e <= BAND[1] + 1e-9)


def band_mean(values, etas):
    v = np.asarray(values, float)
    m = band_mask(etas) & np.isfinite(v)
    return float(np.mean(v[m])) if m.any() else float("nan")


def print_table(title, header, columns, etas, fmt, mean_cols=()):
    """One row per eta; ``columns[j]`` is formatted by ``fmt[j]``; the last row is the band mean of the ``mean_cols``."""
    print(f"\n{title}")
    print("  " + " ".join(f"{h:>11s}" for h in ["eta"] + list(header)))
    for i, eta in enumerate(etas):
        print("  " + " ".join([f"{eta:11.2f}"] + [f"{fmt[j](col[i]):>11s}" for j, col in enumerate(columns)]))
    cells = [f"{fmt[j](band_mean(col, etas)):>11s}" if j in mean_cols else f"{'-':>11s}" for j, col in enumerate(columns)]
    print("  " + " ".join([f"{'band':>11s}"] + cells))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=str(ROOT / "logs/l3v2/t48b_layup.json"))
    ap.add_argument("--d-stations", type=int, default=0, help="limit (d) to this many stations (0 = all)")
    args = ap.parse_args(argv)
    etas = list(ETAS)
    t0 = time.time()
    topo = load_topology()
    print(f"topology loaded {time.time() - t0:.0f} s", file=sys.stderr, flush=True)
    import yaml  # the topology's own source copy has the widths already folded into start/end_nd_arc; read the yaml itself

    structure = yaml.safe_load(YAML.read_text())["components"]["blade"]["structure"]
    per = []
    for eta in etas:
        data = build_section(topo, eta)
        per.append({"eta": eta, "width": widths(topo, data["contour"], eta, structure), "int": station_integrals(data),
                    "overlap": overlap_mass(data), "max_fibre_angle_deg": data["max_angle"]})
        print(f"eta {eta:.2f} done {time.time() - t0:.0f} s", file=sys.stderr, flush=True)
    ref = references(etas)

    # ---- (a)
    print("\n=== (a) metre width on our loft [m] vs yaml width: ours / yaml (ratio) ===")
    keys = list(LAYER_NAMES)
    print("  " + " ".join(f"{h:>20s}" for h in ["eta"] + keys))
    for r in per:
        cells = [f"{r['width'][k]['ours_m']:.3f}/{r['width'][k]['yaml_m']:.2f} ({r['width'][k]['ratio']:.3f})" for k in keys]
        print("  " + " ".join(f"{c:>20s}" for c in [f"{r['eta']:.2f}"] + cells))
    print("  band mean ratio: " + " ".join(f"{k}={band_mean([r['width'][k]['ratio'] for r in per], etas):.4f}" for k in keys))

    # ---- (b)
    arr = lambda variant, gel, q: np.array([r["int"][variant][gel][q] for r in per])  # noqa: E731
    qmap = {"mass": "mass", "ea": "ea", "ei_flap": "ei_lo", "ei_edge": "ei_hi"}
    pct = lambda v: f"{100 * v:+.2f}%" if np.isfinite(v) else "-"  # noqa: E731
    sci = lambda v: f"{v:.4e}" if np.isfinite(v) else "-"  # noqa: E731
    summary = {}
    for q, key in qmap.items():
        g, ng, gt = arr("trimmed", "gel", key), arr("trimmed", "nogel", key), arr("topology", "gel", key)
        deck, ed = ref["deck"][q], ref["ed"][q]
        sh = ref["shell"][q] if ref["shell"] else np.full(len(etas), np.nan)
        rows = [g, ng, gt, deck, ed, sh, g / deck - 1, ng / deck - 1, gt / deck - 1, ed / deck - 1, sh / deck - 1, sh / g - 1]
        header = ["layup gel", "layup nogel", "webs OML", "deck", "ElastoDyn", "shell N20", "gel/deck", "nogel/deck",
                  "webOML/dk", "ED/deck", "shell/deck", "shell/gel"]
        fmt = [sci] * 6 + [pct] * 6
        print_table(f"=== (b) {q}  (trimmed webs unless 'webs OML'; mean of signed relative differences over eta "
                    f"{BAND[0]}-{BAND[1]}) ===", header, rows, etas, fmt, mean_cols=set(range(6, 12)))
        summary[q] = {"layup_gel_vs_deck": band_mean(g / deck - 1, etas), "layup_nogel_vs_deck": band_mean(ng / deck - 1, etas),
                      "layup_webOML_vs_deck": band_mean(gt / deck - 1, etas), "ed_vs_deck": band_mean(ed / deck - 1, etas),
                      "shell_vs_deck_ratio_of_means": band_mean(sh / deck - 1, etas),
                      "shell_vs_deck_s1_residual": band_mean(ref["shell"][f"res_{q}"], etas) if ref["shell"] else float("nan"),
                      "shell_vs_layup_gel": band_mean(sh / g - 1, etas)}
    cx = arr("trimmed", "gel", "xc"), arr("trimmed", "gel", "yc")

    # ---- (c)
    ov_mid = np.array([r["overlap"]["mid"] for r in per])
    ov_oml = np.array([r["overlap"]["oml"] for r in per])
    mass_gel = arr("topology", "gel", "mass")
    print_table("=== (c) web-cap overlap mass per unit span [kg/m]: web beyond the cap inner face ===",
                ["mesh (mid)", "OML-ended", "mid/layup", "mid/deck M11", "OML/deck"],
                [ov_mid, ov_oml, ov_mid / mass_gel, ov_mid / ref["deck"]["mass"], ov_oml / ref["deck"]["mass"]], etas,
                [lambda v: f"{v:.3f}", lambda v: f"{v:.3f}", pct, pct, pct], mean_cols={0, 1, 2, 3, 4})

    # ---- (d)
    d_rows = None
    v2b, raw = load_n20_cache()
    d_note = "N20 cache cold: part (d) skipped"
    if raw is not None:
        d_etas = etas if not args.d_stations else [etas[i] for i in np.linspace(0, len(etas) - 1, args.d_stations).astype(int)]
        t1 = time.time()
        d_rows = steiner_from_cache(v2b, raw, d_etas)
        d_note = f"N20 cache {str(raw['key'])[:16]}, {len(d_etas)} stations, {time.time() - t1:.0f} s"
        print(f"\n=== (d) Steiner term sum A_k E1t_k (e_k.u)^2 lost at thickness steps, fraction of section EI  [{d_note}] ===")
        print("  eta   elements  step-els  rms e_n[mm]   steiner/EI_flap  steiner/EI_edge  net(mesh-true)/EI flap   edge")
        for r in d_rows:
            if r["n_elements"]:
                print(f"  {r['eta']:.2f} {r['n_elements']:9d} {r['n_step_elements']:9d} {1e3 * r['rms_e_n_m']:11.3f} "
                      f"{100 * r['steiner_frac_flap']:15.4f}% {100 * r['steiner_frac_edge']:15.4f}% "
                      f"{100 * r['net_frac_flap']:14.4f}% {100 * r['net_frac_edge']:8.4f}%")
        sel = [r for r in d_rows if r["n_elements"] and BAND[0] - 1e-9 <= r["eta"] <= BAND[1] + 1e-9]
        if sel:
            print("  band mean: steiner/EI flap {:.4f}% edge {:.4f}%  net flap {:.4f}% edge {:.4f}%".format(
                *(100 * np.mean([r[k] for r in sel]) for k in ("steiner_frac_flap", "steiner_frac_edge", "net_frac_flap",
                                                                "net_frac_edge"))))
    else:
        print("\n=== (d) SKIPPED: the cached N=20 mesh is missing (this tool never builds a mesh) ===")

    print("\n=== band-mean signed residuals over eta {}-{} (layup = trimmed webs, with gelcoat) ===".format(*BAND))
    print(f"  {'':8s} {'layup/deck':>11s} {'nogel/deck':>11s} {'webOML/dk':>11s} {'ED/deck':>9s} {'shell/deck':>11s} {'S-1 res':>9s} {'shell/layup':>12s}")
    for q, s in summary.items():
        print(f"  {q:8s} {pct(s['layup_gel_vs_deck']):>11s} {pct(s['layup_nogel_vs_deck']):>11s} {pct(s['layup_webOML_vs_deck']):>11s} "
              f"{pct(s['ed_vs_deck']):>9s} {pct(s['shell_vs_deck_ratio_of_means']):>11s} {pct(s['shell_vs_deck_s1_residual']):>9s} "
              f"{pct(s['shell_vs_layup_gel']):>12s}")
    print(f"  max |fibre angle| met in the layers: {max(r['max_fibre_angle_deg'] for r in per):.3g} deg "
          f"(E1 is the axial modulus only where this is 0)")
    print(f"  shell source: {SHELL_S1.relative_to(ROOT) if ref['shell'] else 'NOT FOUND (columns empty)'}; (d): {d_note}")

    payload = {"tool": "tools/l3v2_t48b_layup.py", "spec": "odd/tasks/l3-v2-closure.md S29 / T48b", "etas": etas, "band": BAND,
               "step_m": STEP, "yaml": str(YAML.relative_to(ROOT)), "deck": str(DECK.relative_to(ROOT)),
               "elastodyn": str(ELASTODYN.relative_to(ROOT)), "shell_source": str(SHELL_S1.relative_to(ROOT)) if ref["shell"] else None,
               "d_note": d_note, "stations": per, "references": {k: v for k, v in ref.items() if v is not None},
               "e1_centroid_trimmed_gel": {"x": cx[0], "y": cx[1]}, "band_summary": summary, "d": d_rows}
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(_clean(payload), indent=1))
    print(f"\nwrote {out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
