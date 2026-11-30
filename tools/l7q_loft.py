"""T73 / S49: CalculiX C3D20R solid on the TRUE yaml loft (the same windIO v2 geometry the shell mesher is built from), z range of constant layer topology (62-90: z < 62 is a flat-back TE, z < 52 a layer event).

The solid is a structured extrusion of ONE 2D template (topology fixed at the reference section) whose node positions are re-evaluated at EVERY z level from the yaml (``l7q_geom``: OML = the
``skin_points`` curve, the planar tilted section plane z = a + c y, raw skin cells with their per-ply thickness laws, web ends and web layers, the TE band) instead of an affine map of one
section.  The plies are laid INWARD from the OML along the in-plane normal; every ply interface of every cell is moved to the cumulative thickness of THAT cell at the level (piecewise linear map
of the reference ply depths), the cell boundaries, web footprints (bonded on the inner skin) and the TE band follow the yaml at the level, so the solid has the yaml's chord / thickness / camber /
ply-thickness / web-position / prebend-tilt laws, not an approximation.  Ply axes: 1 = the loft generator direction of the element (span along the surface), 2 = wall tangent, 3 = normal.

TE closure (L118: adhesive-closed physical blade): a TE band of stations (SS point + its normal-ray partner on the PS) from where the wedge thickness fits the two stacks plus a film
(room rule, f >= 0.25 as in T9d ``tip_setup``) to the arc A_b where the stacks fit with room; stacks of the cell next to the band on each side; the gap between the two stack surfaces is filled
with the yaml adhesive (film >= 0.5 mm).  Variants for the cause test: ``--oml affine`` (OML and plies of the reference section scaled affinely about the centroid with the yaml chord / height
taper rates: the T72 loft, here with the TE band), ``--ply frozen`` (true OML, ply depths of the reference section).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7q_loft.py build --z0 52 --z1 90 --out DIR [--hchord 0.036 --tmax 0.03 --planes 64,70,76]
    ... run DIR      (CCX_BIN=ccx_i8_pardiso OMP_NUM_THREADS=n)       ... analyze DIR [--json out.json]
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l3_solid_section_ccx as L3  # noqa: E402  (read-only: level refinement, material cards, .dat parser)
import l7q_geom as G  # noqa: E402

GMIN = 5e-4  # adhesive film in the TE band (m)
FMIN = 0.25  # least wedge fraction (T9d tip_setup f_min)
AB_MIN = 0.12  # least arc length (m) of the TE band
CASES = ("FX", "FY", "FZ", "MX", "MY", "MZ")


# ------------------------------------------------------------------------------------------------ per-level geometry derived from a Lev
def band_limits(lev, DS, DP):
    """(a_end, A_b): SS arc (m from the TE) where the wedge first holds the two stacks scaled to f >= FMIN plus the film, and the arc where the stacks fit with room beyond the last 'no room'
    arc (+ 3 cm margin, at least AB_MIN).  Both linearly interpolated on a 1 mm grid of the normal-ray thickness tt(arc)."""
    arcs = np.arange(0.001, 0.50, 0.001)
    r = lev.ray_partner(lev.s_at_arc(arcs))
    tt = np.array([x[1] for x in r])
    D = DS + DP
    f = (tt - GMIN) / D
    ok = np.where(f >= FMIN)[0]
    assert len(ok), "wedge never reaches f_min"
    i = ok[0]
    a_end = float(arcs[i]) if i == 0 else float(np.interp(FMIN, [f[i - 1], f[i]], [arcs[i - 1], arcs[i]]))
    short = np.where(tt < D + GMIN)[0]
    s_c = 0.0
    if len(short):
        j = short.max()
        s_c = float(np.interp(D + GMIN, [tt[j], tt[j + 1]], [arcs[j], arcs[j + 1]]))
    A_b = max(AB_MIN, s_c + 0.03)
    assert A_b < 0.45
    return a_end, A_b


def band_stations(lev, nb, a_end, A_b, DS, DP):
    """Stations j = 0 (outer, arc A_b) .. nb (tip, arc a_end): SS point P, inward normal u, partner hit Q, partner s, thickness tt, scale f."""
    arcs = A_b - (A_b - a_end) * np.arange(nb + 1) / nb
    s = lev.s_at_arc(arcs)
    r = lev.ray_partner(s)
    Q = np.array([x[0] for x in r])
    tt = np.array([x[1] for x in r])
    sp = np.array([x[2] for x in r])
    P = lev.P(s)
    u = lev.normal_in(s)
    f = np.minimum(1.0, (tt - GMIN) / (DS + DP))
    assert abs(f[0] - 1.0) < 1e-12, f"TE band outer station has no room (f={f[0]})"
    assert (f > 0).all()
    return {"s": s, "P": P, "u": u, "Q": Q, "tt": tt, "sp": sp, "f": f, "arc": arcs}


def web_axes(w):
    u = w["B"] - w["A"]
    ln = float(np.linalg.norm(u))
    u = u / ln
    wd = np.array([-u[1], u[0]])
    if wd @ w["le_dir"] < 0:
        wd = -wd
    return u, wd, ln


def foot_root(lev, w, wd, lam, s0, through=False):
    """Footprint s of the web lam line (offset ``lam`` from the web chart line) on the inner skin surface (bonded web) or on the OML (through): root of g(s) = (inner(s, D(s)) - A) . wd - lam nearest s0 (T9d)."""
    win = np.linspace(max(0.0, s0 - 0.04), min(1.0, s0 + 0.04), 801)
    ci = np.searchsorted(lev.bounds, win, side="right") - 1
    ci = np.clip(ci, 0, len(lev.bounds) - 2)
    Dtot = np.array([0.0 if through else lev.cell_cum[i][-1] for i in ci])
    inner = lev.P(win) + Dtot[:, None] * lev.normal_in(win)
    gv = (inner - w["A"]) @ wd - lam
    sc = np.where(np.sign(gv[:-1]) * np.sign(gv[1:]) <= 0)[0]
    assert len(sc), f"web {w['name']} footprint not found at lam {lam}"
    j = sc[np.argmin(np.abs(win[sc] - s0))]

    def g(s):
        D = 0.0 if through else lev.depth_total(s)
        return float((lev.P(s) + D * lev.normal_in(s) - w["A"]) @ wd) - lam

    return float(brentq(g, win[j], win[j + 1], xtol=1e-14))


# ------------------------------------------------------------------------------------------------ template
class Tmpl:
    pass


def build_template(R, hs, tmax, web_mode="bonded"):
    """2D topology from the reference level ``R``: nodes (as descriptors), quads (nodes, material, tangent pair, tag), column / anchor structure."""
    T = Tmpl()
    C = len(R.cell_mats)
    T.C, T.hs, T.tmax = C, hs, tmax
    T.web_mode = web_mode
    T.iS, T.iP = 1, C - 2
    lv = {0.0}
    for cum in R.cell_cum:
        lv.update(cum.tolist())
    T.Dn = np.array(L3.refine_levels(L3.unify(list(lv)), tmax))
    Dn = T.Dn
    T.kmax = lambda D: int(np.argmin(np.abs(Dn - D)))  # noqa: E731
    T.cum_ref = [c.copy() for c in R.cell_cum]
    DS, DP = R.cell_cum[T.iS][-1], R.cell_cum[T.iP][-1]
    a_end, A_b = band_limits(R, DS, DP)
    T.nb = max(2, math.ceil((A_b - a_end) / min(hs, 0.01) - 1e-9))
    bs = band_stations(R, T.nb, a_end, A_b, DS, DP)
    assert R.cell_index(bs["s"][0]) == T.iS and R.cell_index(bs["sp"][0]) == T.iP, "band outer station not in the TE stack cells"
    T.ktS, T.ktP = T.kmax(DS), T.kmax(DP)
    # ---- anchors of the regular skin columns: s_b, cell boundaries b_2 .. b_{C-2}, web footprints, sp_b
    anchors = []  # (kind, a, b, c)
    anchors.append(("sb",))
    for j in range(2, C - 1):
        anchors.append(("bnd", j))
    T.webs = []
    for wi, w in enumerate(R.webs):
        u, wd, ln = web_axes(w)
        tl = [t for _, t in w["layers"]]  # (LE skin, core, TE skin)
        order = [2, 1, 0]
        bounds = [-(tl[1] / 2 + tl[2]), -tl[1] / 2, tl[1] / 2, tl[1] / 2 + tl[0]]
        nsub = [max(1, math.ceil((bounds[q + 1] - bounds[q]) / tmax - 1e-9)) for q in range(3)]
        lam_frac = []
        lay_of = []
        for q in range(3):
            for i in range(1, nsub[q] + 1):
                lam_frac.append((q, i / nsub[q]))
                lay_of.append(order[q])
        Q = len(lam_frac) + 1
        T.webs.append({"wi": wi, "nsub": nsub, "lay_of": lay_of, "Q": Q, "order": order, "name": w["name"]})
        for end in ("A", "B"):
            for q in range(Q):
                anchors.append(("foot", wi, end, q))
    anchors.append(("spb",))
    T.anchors = anchors
    T.band_ref = bs
    # reference anchor positions -> order and columns
    s_anch = np.array([anchor_s(R, a, T, bs) for a in anchors])
    order = np.argsort(s_anch, kind="stable")
    T.anchor_order = [int(i) for i in order]
    sa = s_anch[order]
    # merge anchors at the same s (tolerance 1e-10) into one column; remember the groups
    groups = [[order[0]]]
    for i in range(1, len(order)):
        if sa[i] - s_anch[groups[-1][0]] < 1e-10:
            groups[-1].append(order[i])
        else:
            groups.append([order[i]])
    T.groups = [[int(i) for i in g] for g in groups]
    assert T.anchors[T.groups[0][0]][0] == "sb" or "sb" in [anchors[i][0] for i in groups[0]], "first anchor is not s_b"
    assert "spb" in [anchors[i][0] for i in groups[-1]], "last anchor is not sp_b"
    gs = np.array([s_anch[g[0]] for g in groups])
    T.ngrp = len(groups)
    T.n_int = []
    for a, b in zip(gs[:-1], gs[1:], strict=False):
        Larc = float(R.arc_at(b) - R.arc_at(a))
        T.n_int.append(max(1, math.ceil(Larc / hs - 1e-9)))
    cols_s = [gs[0]]
    col_group = [0]  # column -> group index (or -1 for interior)
    for gi, n in enumerate(T.n_int):
        aa, bb = float(R.arc_at(gs[gi])), float(R.arc_at(gs[gi + 1]))
        for i in range(1, n + 1):
            col_group.append(gi + 1 if i == n else -1)
            cols_s.append(float(R.s_at_arc(aa + (bb - aa) * i / n)) if i < n else gs[gi + 1])
    T.col_group = col_group
    T.nc = len(cols_s)
    cols_s = np.array(cols_s)
    T.cols_s_ref = cols_s
    # ---- intervals -> cell; depth levels per column
    T.icell = [R.cell_index(0.5 * (cols_s[i] + cols_s[i + 1])) for i in range(T.nc - 1)]
    T.ktot_col = {}
    for i, ce in enumerate(T.icell):
        kt = T.kmax(T.cum_ref[ce][-1])
        for c in (i, i + 1):
            T.ktot_col[c] = max(T.ktot_col.get(c, 0), kt)
    # last column (sp_b) is the PS end of the band: it carries the P stack of the band (levels up to ktP) only
    T.ktot_col[T.nc - 1] = T.ktP
    T.ktot_col[0] = T.ktS
    # cell used by the depth map of node (c, k) and the conflicts (shared nodes whose two cells disagree)
    T.node_cell, T.conflicts = {}, []
    for c in range(T.nc):
        cells = []
        if c > 0:
            cells.append(T.icell[c - 1])
        if c < T.nc - 1:
            cells.append(T.icell[c])
        if c == 0:
            cells = [T.iS]
        if c == T.nc - 1:
            cells = [T.iP]
        for k in range(T.ktot_col[c] + 1):
            cand = [x for x in dict.fromkeys(cells) if Dn[k] <= T.cum_ref[x][-1] + 1e-9]
            pref = [x for x in cand if np.min(np.abs(T.cum_ref[x] - Dn[k])) < 1e-9]
            use = pref if pref else cand
            assert use, f"no cell for column {c} level {k}"
            T.node_cell[(c, k)] = use[0]
            if len(pref) > 1:
                T.conflicts.append((c, k, pref[0], pref[1]))
    # ---- node table
    nodes = []  # descriptors
    nid = {}

    def node(key, desc):
        if key not in nid:
            nid[key] = len(nodes)
            nodes.append(desc)
        return nid[key]

    def col_node(c, k):
        return node(("col", c, k), ("col", c, k))

    quads = []  # (ids, mat, tp (pair of node ids for the wall tangent), tag)
    foot_col = {}
    for gi, g in enumerate(T.groups):
        col = [c for c in range(T.nc) if T.col_group[c] == gi][0]
        for a in g:
            foot_col[T.anchors[a]] = col
    T.foot_col = foot_col
    web_ivl = {}  # through-web: the skin intervals under the web footprint take the web layer (web has priority over the skin)
    if web_mode == "through":
        for wd_ in T.webs:
            wi, Q = wd_["wi"], wd_["Q"]
            for end in ("A", "B"):
                fc = [foot_col[("foot", wi, end, q)] for q in range(Q)]
                fo = [foot_col[("foot", wi, "B" if end == "A" else "A", q)] for q in range(Q)]
                for q in range(Q - 1):
                    for i in range(fc[q], fc[q + 1]):
                        web_ivl[i] = (R.webs[wi]["layers"][wd_["lay_of"][q]][0], (("col", fc[q], T.ktot_col[fc[q]]), ("col", fo[q], T.ktot_col[fo[q]])), "skin_" + wd_["name"])
    # regular skin intervals
    for i in range(T.nc - 1):
        ce = T.icell[i]
        kt = T.kmax(T.cum_ref[ce][-1])
        cum = np.cumsum(R.cell_t[ce])
        for k in range(kt):
            dmid = 0.5 * (Dn[k] + Dn[k + 1])
            li = int(np.searchsorted(cum, dmid))
            ids = [col_node(i, k), col_node(i + 1, k), col_node(i + 1, k + 1), col_node(i, k + 1)]
            if i in web_ivl:
                wm, wp, wt = web_ivl[i]
                quads.append((ids, wm, (col_node(*wp[0][1:]), col_node(*wp[1][1:])), wt))
            else:
                quads.append((ids, R.cell_mats[ce][li], (ids[0], ids[1]), "skin"))
    # TE band
    def bnode(side, j, k):
        if j == 0:
            return col_node(0, k) if side == "S" else col_node(T.nc - 1, k)
        return node((side, j, k), (side, j, k))

    cumS, cumP = np.cumsum(R.cell_t[T.iS]), np.cumsum(R.cell_t[T.iP])
    for j in range(T.nb):
        for side, kt, cum, ce in (("S", T.ktS, cumS, T.iS), ("P", T.ktP, cumP, T.iP)):
            for k in range(kt):
                li = int(np.searchsorted(cum, 0.5 * (Dn[k] + Dn[k + 1])))
                ids = [bnode(side, j, k), bnode(side, j + 1, k), bnode(side, j + 1, k + 1), bnode(side, j, k + 1)]
                quads.append((ids, R.cell_mats[ce][li], (ids[0], ids[1]), "band"))
        ids = [bnode("S", j, T.ktS), bnode("S", j + 1, T.ktS), bnode("P", j + 1, T.ktP), bnode("P", j, T.ktP)]
        quads.append((ids, "adhesive", (ids[0], ids[1]), "filler"))
    # webs: foot nodes are the skin-column nodes at the inner level of the foot column
    T.web_J = []
    for wd_ in T.webs:
        wi, Q = wd_["wi"], wd_["Q"]
        cA = [foot_col[("foot", wi, "A", q)] for q in range(Q)]
        cB = [foot_col[("foot", wi, "B", q)] for q in range(Q)]
        endA = [col_node(c, T.ktot_col[c]) for c in cA]
        endB = [col_node(c, T.ktot_col[c]) for c in cB]
        # J from the reference foot spacing
        XA = [R_foot_xy(R, T, c) for c in (cA[0],)]
        XB = [R_foot_xy(R, T, c) for c in (cB[0],)]
        J = max(1, math.ceil(float(np.linalg.norm(XB[0] - XA[0])) / hs))
        wd_["J"] = J
        grid = {}
        for q in range(Q):
            for j in range(J + 1):
                if j == 0:
                    grid[(j, q)] = endA[q]
                elif j == J:
                    grid[(j, q)] = endB[q]
                else:
                    grid[(j, q)] = node(("web", wi, j, q), ("lin", endA[q], endB[q], j / J))
        for q in range(Q - 1):
            mat = R.webs[wi]["layers"][wd_["lay_of"][q]][0]
            for j in range(J):
                quads.append(([grid[(j, q)], grid[(j + 1, q)], grid[(j + 1, q + 1)], grid[(j, q + 1)]], mat, (grid[(j, q)], grid[(j + 1, q)]), wd_["name"]))
    T.nodes, T.nid, T.quads = nodes, nid, quads
    T.N2, T.NQ = len(nodes), len(quads)
    return T


def web_lams(lev, wdict, w=None):
    """Offsets (m) of the lam lines of the web laminate from the web chart line at the level: TE skin, core, LE skin, each split like the template (``nsub``)."""
    w = w or lev.webs[wdict["wi"]]
    tl = [t for _, t in w["layers"]]
    bounds = [-(tl[1] / 2 + tl[2]), -tl[1] / 2, tl[1] / 2, tl[1] / 2 + tl[0]]
    lam = [bounds[0]]
    for qq in range(3):
        for i in range(1, wdict["nsub"][qq] + 1):
            lam.append(bounds[qq] + (bounds[qq + 1] - bounds[qq]) * i / wdict["nsub"][qq])
    return lam


def anchor_s(lev, a, T, bs):
    k = a[0]
    if k == "sb":
        return float(bs["s"][0])
    if k == "spb":
        return float(bs["sp"][0])
    if k == "bnd":
        return float(lev.bounds[a[1]])
    if k == "foot":
        _, wi, end, q = a
        w = lev.webs[wi]
        u, wd, ln = web_axes(w)
        lam = web_lams(lev, T.webs[wi], w)
        return foot_root(lev, w, wd, lam[q], w["sA"] if end == "A" else w["sB"], through=getattr(T, "web_mode", "bonded") == "through")
    raise ValueError(a)


FOOT_DMIN = 5e-4  # m of OML arc: least spacing between a web footprint column and its neighbour column


def group_s(T, s_anch, per):
    """Representative s of every anchor group at a level.  Pins (s_b, cell boundaries, s_pb) keep their yaml position; footprints that the yaml puts a few mm on the other side of a cell boundary than at
    the reference section (the web skin lam lines of 1 mm thickness hit the inner skin within 5 mm of the cap edge) are pushed back to the reference side, keeping FOOT_DMIN of arc between columns.
    Returns (gs, max shift (m) applied to a footprint)."""
    pin = [any(T.anchors[a][0] != "foot" for a in g) for g in T.groups]
    gs = np.array([(s_anch[[a for a in g if T.anchors[a][0] != "foot"][0]] if pin[i] else s_anch[g[0]]) for i, g in enumerate(T.groups)])
    gs0 = gs.copy()
    d = FOOT_DMIN / per
    n = len(gs)
    i = 0
    while i < n:
        if pin[i]:
            i += 1
            continue
        j = i
        while j < n and not pin[j]:
            j += 1
        for m in range(i, j):  # forward from the pin on the left
            gs[m] = max(gs[m], gs[m - 1] + d)
        for m in range(j - 1, i - 1, -1):  # backward from the pin on the right
            gs[m] = min(gs[m], gs[m + 1] - d)
        i = j
    return gs, float(np.abs(gs - gs0).max() * per)


def R_foot_xy(R, T, c):
    s = T.cols_s_ref[c]
    return R.P(s) + R.depth_total(s) * R.normal_in(s)


# ------------------------------------------------------------------------------------------------ placement at a level
def isotonic(y, w):
    """Weighted least-squares non-decreasing fit (pool adjacent violators)."""
    blocks = []  # [value, weight, count]
    for yi, wi in zip(y, w, strict=False):
        blocks.append([float(yi), float(wi), 1])
        while len(blocks) > 1 and blocks[-2][0] >= blocks[-1][0]:
            v2, w2, n2 = blocks.pop()
            v1, w1, n1 = blocks.pop()
            blocks.append([(v1 * w1 + v2 * w2) / (w1 + w2), w1 + w2, n1 + n2])
    out = []
    for v, _w, n in blocks:
        out.extend([v] * n)
    return np.array(out)


MONO_GAP = 1e-4  # least spacing (m) between two consecutive depth levels of a column


def column_depths(T, cum_z, c):
    """Depth (m) of the nodes (c, 0..kt) at a level: each node on the piecewise-linear ply-depth map of its reference cell.  A column shared by two cells whose ply-boundary levels interleave at the
    reference can have them in the other order at another z; the depths are then the weighted isotonic (monotone) fit with spacing MONO_GAP.  Returns (depths, max misplacement of a node (m))."""
    kt = T.ktot_col[c]
    D = np.array([np.interp(T.Dn[k], T.cum_ref[T.node_cell[(c, k)]], cum_z[T.node_cell[(c, k)]]) for k in range(kt + 1)])
    bad = np.where(np.diff(D) < MONO_GAP)[0]
    if len(bad) == 0:
        return D, 0.0
    ramp = MONO_GAP * np.arange(kt + 1)
    w = np.ones(kt + 1)
    w[0] = 1e9
    Df = isotonic(D - ramp, w) + ramp
    return Df, float(np.abs(Df - D).max())


def place(T, lev, R, mode="true", ply="true", aff=None):
    """(xy (N2, 2), sd, lev) of every template node at ``lev``.  mode 'true': the yaml at the level; mode 'affine': the reference positions scaled about ``aff['c']`` by (1 + ax dz, 1 + ay dz)."""
    if mode == "affine":
        return place_affine(T, lev, R, aff), None, lev
    cum_z = [c if ply == "true" else R.cell_cum[i] for i, c in enumerate(lev.cell_cum)]
    DS, DP = cum_z[T.iS][-1], cum_z[T.iP][-1]
    a_end, A_b = band_limits(lev, DS, DP)
    bs = band_stations(lev, T.nb, a_end, A_b, DS, DP)
    # anchors -> s at the level, must keep the reference order
    s_anch = np.array([anchor_s(lev, a, T, bs) for a in T.anchors])
    gs, shift = group_s(T, s_anch, lev.per)
    assert (np.diff(gs) > 1e-9).all(), f"anchor groups not increasing at z {lev.z_nom}"
    assert shift < 0.02, f"footprint shift {shift} m at z {lev.z_nom}"
    lev.foot_shift = shift
    cols_s = [gs[0]]
    for gi, n in enumerate(T.n_int):
        aa, bb = float(lev.arc_at(gs[gi])), float(lev.arc_at(gs[gi + 1]))
        for i in range(1, n + 1):
            cols_s.append(float(lev.s_at_arc(aa + (bb - aa) * i / n)) if i < n else gs[gi + 1])
    cols_s = np.array(cols_s)
    for i, ce in enumerate(T.icell):
        assert lev.cell_index(0.5 * (cols_s[i] + cols_s[i + 1])) == ce, f"interval {i} changed cell at z {lev.z_nom}"
    Dn = T.Dn
    xy = np.zeros((T.N2, 2))
    u0, Q0 = bs["u"][0], bs["Q"][0]
    cache = {}

    def depth(ce, D):
        return float(np.interp(D, T.cum_ref[ce], cum_z[ce]))

    sd = np.full((T.N2, 2), np.nan)  # (s, depth) of the regular column nodes (for the curved in-plane edge mids)
    cdep = {}
    lev.mono_shift = 0.0
    for c in range(T.nc):
        cdep[c], mis = column_depths(T, cum_z, c)
        lev.mono_shift = max(lev.mono_shift, mis)
    for desc_key, i in T.nid.items():
        d = T.nodes[i]
        if d[0] == "col":
            _, c, k = d
            Dk = float(cdep[c][k])
            if c == T.nc - 1:
                xy[i] = Q0 - Dk * u0
            else:
                s = cols_s[c]
                xy[i] = lev.P(s) + Dk * lev.normal_in(s)
                sd[i] = (s, Dk)
        elif d[0] in ("S", "P"):
            side, j, k = d
            f = bs["f"][j]
            if side == "S":
                Dk = depth(T.iS, Dn[k])
                xy[i] = bs["P"][j] + f * Dk * bs["u"][j]
            else:
                Dk = depth(T.iP, Dn[k])
                xy[i] = bs["Q"][j] - f * Dk * bs["u"][j]
    for desc_key, i in T.nid.items():
        d = T.nodes[i]
        if d[0] == "lin":
            _, a, b, fr = d
            xy[i] = xy[a] + (xy[b] - xy[a]) * fr
    return xy, sd, lev


def place_affine(T, lev, R, aff):
    """T72-like loft: positions of the reference level scaled about the reference centroid by (1 + ax (z - zc), 1 + ay (z - zc)); the TE band is NOT re-evaluated (it moves with the scaling)."""
    xy0 = aff["xy0"]
    c = aff["c"]
    dz = lev.z_nom - aff["zc"]
    S = np.array([1.0 + aff["ax"] * dz, 1.0 + aff["ay"] * dz])
    return c + S * (xy0 - c)


# ------------------------------------------------------------------------------------------------ levels / mesh writing
def z_lattice(spec):
    """spec 'z0:z1:n,z1:z2:n,...' -> z levels (no duplicates)."""
    zs = []
    for part in spec.split(","):
        a, b, n = part.split(":")
        a, b, n = float(a), float(b), int(n)
        zz = np.linspace(a, b, n + 1)
        zs.extend(zz if not zs else zz[1:])
    return np.array(zs)


_G = {}


def edge_mids(T, ekeys, xy, sd, lev, mode, aff):
    """In-plane edge mid nodes (N edges, 2): along-wall edges between two consecutive regular-column nodes of the same level index follow the OML-offset curve (T9d ``edge_mid``), others straight;
    affine mode: the affine image of the reference mids."""
    if mode == "affine":
        dz = lev.z_nom - aff["zc"]
        S = np.array([1.0 + aff["ax"] * dz, 1.0 + aff["ay"] * dz])
        return aff["c"] + S * (aff["em0"] - aff["c"])
    out = 0.5 * (xy[[a for a, b in ekeys]] + xy[[b for a, b in ekeys]])
    for e, (a, b) in enumerate(ekeys):
        sa, sb = sd[a], sd[b]
        if np.isnan(sa[0]) or np.isnan(sb[0]) or abs(sa[0] - sb[0]) > 0.2:
            continue
        ka, kb = T.nodes[a][2], T.nodes[b][2]
        if ka != kb or abs(T.nodes[a][1] - T.nodes[b][1]) != 1:
            continue
        sm = 0.5 * (sa[0] + sb[0])
        out[e] = lev.P(sm) + 0.5 * (sa[1] + sb[1]) * lev.normal_in(sm)
    return out


def _work2(z):
    T, R, pv, mode, ply, aff, ekeys = _G["T"], _G["R"], _G["pv"], _G["mode"], _G["ply"], _G["aff"], _G["ekeys"]
    lev = pv.lev(float(z))
    xy, sd, _ = place(T, lev, R, mode, ply, aff)
    em = edge_mids(T, ekeys, xy, sd, lev, mode, aff)
    return float(z), xy, lev.za, lev.zc, em


def levels_xy(T, R, pv, zs, mode, ply, aff, nproc, ekeys):
    _G.update(T=T, R=R, pv=pv, mode=mode, ply=ply, aff=aff, ekeys=ekeys)
    if nproc > 1:
        with mp.get_context("fork").Pool(nproc) as pool:
            res = pool.map(_work2, list(zs), chunksize=1)
    else:
        res = [_work2(z) for z in zs]
    return res


def template_edges(T):
    """Undirected in-plane edges of the template quads, in first-occurrence order (the order of the edge-mid nodes of the mesh)."""
    ek = {}
    for ids, *_ in T.quads:
        for a, b in zip(ids, ids[1:] + ids[:1], strict=False):
            key = (min(a, b), max(a, b))
            if key not in ek:
                ek[key] = len(ek)
    return sorted(ek, key=ek.get)


def quad_areas(xy, T):
    out = np.zeros(T.NQ)
    for q, (ids, *_r) in enumerate(T.quads):
        p = xy[ids]
        out[q] = 0.5 * abs(np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]))
    return out


def write_model(T, R, pv, zs, lv, out, planes, hz_info, args):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    nz = len(zs) - 1
    N2, NQ = T.N2, T.NQ
    XY = np.array([r[1] for r in lv])  # (nz+1, N2, 2)
    ZA = np.array([r[2] for r in lv])
    ZC = np.array([r[3] for r in lv])
    if args.tilt == "none":  # planar z = const sections (T72)
        ZA, ZC = np.array(zs, float), np.zeros(len(zs))
    X3 = np.zeros((nz + 1, N2, 3))
    X3[:, :, :2] = XY
    X3[:, :, 2] = ZA[:, None] + ZC[:, None] * XY[:, :, 1]
    # CCW enforcement per quad on the reference level, and in-plane edges
    zmid = len(zs) // 2
    quads = []
    for q, (ids, mat, tp, tag) in enumerate(T.quads):
        p = XY[zmid][ids]
        a = 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])
        if a < 0:
            ids = ids[::-1]
        quads.append((ids, mat, tp, tag))
    # positive area at every level
    for k in range(nz + 1):
        for ids, _m, _t, tag in quads:
            p = XY[k][ids]
            a = 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])
            assert a > 1e-14, f"degenerate / inverted quad (area {a}) at level {k} z {zs[k]} tag {tag}"
    ekeys = template_edges(T)
    edge_id = {k: i for i, k in enumerate(ekeys)}
    qedges = []
    for ids, *_ in quads:
        qedges.append([edge_id[(min(a, b), max(a, b))] for a, b in zip(ids, ids[1:] + ids[:1], strict=False)])
    NE = len(edge_id)
    base_e = N2 * (nz + 1)
    base_v = base_e + NE * (nz + 1)
    nnode = base_v + N2 * nz
    ref_id, rot_id = nnode + 1, nnode + 2
    corner = lambda i, k: 1 + k * N2 + i  # noqa: E731
    emid = lambda e, k: 1 + base_e + k * NE + e  # noqa: E731
    vmid = lambda i, k: 1 + base_v + k * N2 + i  # noqa: E731

    EM = np.zeros((nz + 1, NE, 3))  # edge mids: x, y from the level (curved along the wall, ``edge_mids``), z from the section plane
    for k in range(nz + 1):
        EM[k, :, :2] = lv[k][4]
        EM[k, :, 2] = ZA[k] + ZC[k] * EM[k, :, 1]
    # centroid of the end B section (area-weighted node areas), reference / rotation nodes
    areaB = quad_areas(XY[-1], T)
    wB = np.zeros(N2)
    for q, (ids, *_r) in enumerate(quads):
        for i in ids:
            wB[i] += areaB[q] / 4
    cB = (wB[:, None] * X3[-1]).sum(0) / wB.sum()
    f = open(out / "mesh.inp", "w")
    f.write(f"** l7q_loft NQ={NQ} N2={N2} nz={nz} z {zs[0]:.3f}..{zs[-1]:.3f}\n*NODE\n")
    for k in range(nz + 1):
        for i in range(N2):
            f.write(f"{corner(i, k)},{X3[k, i, 0]:.10g},{X3[k, i, 1]:.10g},{X3[k, i, 2]:.10g}\n")
    for k in range(nz + 1):
        for e in range(NE):
            f.write(f"{emid(e, k)},{EM[k, e, 0]:.10g},{EM[k, e, 1]:.10g},{EM[k, e, 2]:.10g}\n")
    for k in range(nz):
        for i in range(N2):
            m = 0.5 * (X3[k, i] + X3[k + 1, i])
            f.write(f"{vmid(i, k)},{m[0]:.10g},{m[1]:.10g},{m[2]:.10g}\n")
    f.write(f"{ref_id},{cB[0]:.10g},{cB[1]:.10g},{cB[2]:.10g}\n{rot_id},{cB[0]:.10g},{cB[1]:.10g},{cB[2]:.10g}\n")
    f.write("*ELEMENT, TYPE=C3D20R\n")
    # per-element ply orientation (generator direction g, wall tangent t), quantised
    ori_key, ori_list, sets = {}, [], {}
    qa, qt = args.qg, args.qt
    for k in range(nz):
        for q, (ids, mat, tp, _tag) in enumerate(quads):
            eid = 1 + k * NQ + q
            e = qedges[q]
            n = ([corner(i, k) for i in ids] + [corner(i, k + 1) for i in ids]
                 + [emid(e[j], k) for j in range(4)] + [emid(e[j], k + 1) for j in range(4)]
                 + [vmid(i, k) for i in ids])
            f.write(f"{eid}, " + ", ".join(map(str, n[:15])) + ",\n" + ", ".join(map(str, n[15:])) + "\n")
            g = 0.25 * sum(X3[k + 1, i] - X3[k, i] for i in ids)
            g = g / np.linalg.norm(g)
            t3 = 0.5 * ((X3[k, tp[1]] - X3[k, tp[0]]) + (X3[k + 1, tp[1]] - X3[k + 1, tp[0]]))
            t3 = t3 - (t3 @ g) * g
            t3 = t3 / np.linalg.norm(t3)
            if t3[0] < -1e-9 or (abs(t3[0]) <= 1e-9 and t3[1] < 0):  # sign-free axis: fix the sign for the key
                t3 = -t3
            key = (round(float(g[0]) / qa) , round(float(g[1]) / qa), round(float(t3[0]) / qt), round(float(t3[1]) / qt), round(float(t3[2]) / qt))
            if key not in ori_key:
                ori_key[key] = len(ori_list)
                ori_list.append(key)
            sets.setdefault((mat, ori_key[key]), []).append(eid)
    for (mat, oi), ids in sorted(sets.items()):
        f.write(f"*ELSET, ELSET=S_{mat}_{oi}\n")
        for j in range(0, len(ids), 16):
            f.write(", ".join(map(str, ids[j:j + 16])) + ",\n")
    for mat, p in R.mats.items():
        f.write(f"*MATERIAL, NAME={mat}\n")
        if np.ndim(p["E"]) == 0:
            f.write(f"*ELASTIC\n{p['E']:.8g}, {p['nu']:.8g}\n")
        else:
            f.write("*ELASTIC, TYPE=ENGINEERING CONSTANTS\n" + L3.eng_const_line(p))
    for oi, key in enumerate(ori_list):
        g = np.array([key[0] * qa, key[1] * qa, 1.0])
        g = g / np.linalg.norm(g)
        t = np.array([key[2] * qt, key[3] * qt, key[4] * qt])
        f.write(f"*ORIENTATION, NAME=O{oi}, SYSTEM=RECTANGULAR\n{g[0]:.8f}, {g[1]:.8f}, {g[2]:.8f}, {t[0]:.8f}, {t[1]:.8f}, {t[2]:.8f}\n")
    for (mat, oi) in sorted(sets):
        f.write(f"*SOLID SECTION, ELSET=S_{mat}_{oi}, MATERIAL={mat}, ORIENTATION=O{oi}\n")

    def nset(name, ids):
        f.write(f"*NSET, NSET={name}\n")
        ids = list(ids)
        for j in range(0, len(ids), 16):
            f.write(", ".join(map(str, ids[j:j + 16])) + ",\n")

    plane_nodes = lambda k: [corner(i, k) for i in range(N2)] + [emid(e, k) for e in range(NE)]  # noqa: E731
    nset("ENDA", plane_nodes(0))
    nset("ENDB", plane_nodes(nz))
    pk = []
    for zp in planes:
        pk.append(int(np.argmin(np.abs(zs - zp))))
    pk = sorted(set(pk))
    nset("PLANES", [corner(i, k) for k in pk for i in range(N2)])
    f.write(f"*RIGID BODY, NSET=ENDB, REF NODE={ref_id}, ROT NODE={rot_id}\n")
    f.close()
    loads = {"FX": [(ref_id, 1)], "FY": [(ref_id, 2)], "FZ": [(ref_id, 3)], "MX": [(rot_id, 1)], "MY": [(rot_id, 2)], "MZ": [(rot_id, 3)]}
    with open(out / "all.inp", "w") as g:
        g.write("*INCLUDE, INPUT=mesh.inp\n")
        for kk, c in enumerate(CASES):
            g.write("*STEP\n*STATIC\n")
            if kk == 0:
                g.write("*BOUNDARY\nENDA, 1, 3, 0.\n")
            g.write(f"*CLOAD{'' if kk == 0 else ', OP=NEW'}\n" + "".join(f"{nd}, {dof}, 1.0e6\n" for nd, dof in loads[c]) + "*NODE PRINT, NSET=PLANES\nU\n*END STEP\n")
    # plane data for the analysis: coordinates, area weights, OML arc weights of every printed plane level
    pl = {}
    for k in pk:
        ar = quad_areas(XY[k], T)
        wa = np.zeros(N2)
        for q, (ids, *_r) in enumerate(quads):
            for i in ids:
                wa[i] += ar[q] / 4
        pl[str(k)] = {"z_nom": float(zs[k]), "xy": XY[k].tolist(), "wa": wa.tolist(), "zmean": float(X3[k, :, 2].mean())}
    # OML nodes in order along s: S band stations (tip .. j = 1), the regular columns 0 .. nc-1 (column 0 = S station 0, last column = P station 0), P band stations 1 .. nb
    oml = [(0.0, T.nid[("S", j, 0)]) for j in range(T.nb, 0, -1)] + [(0.0, T.nid[("col", c, 0)]) for c in range(T.nc)] + [(0.0, T.nid[("P", j, 0)]) for j in range(1, T.nb + 1)]
    meta = {"N2": N2, "NQ": NQ, "NE": NE, "nz": nz, "zs": zs.tolist(), "plane_levels": pk, "ref_id": ref_id, "rot_id": rot_id, "cB": cB.tolist(), "n_sets": len(sets), "n_orient": len(ori_list),
            "nelem": NQ * nz, "nnode": nnode + 2, "planes": pl, "conflicts": len(T.conflicts), "nc": T.nc, "nb": T.nb, "ktS": T.ktS, "ktP": T.ktP, "n_levels_depth": len(T.Dn),
            "args": {k: (v if not isinstance(v, Path) else str(v)) for k, v in vars(args).items() if k != "fn"}, "oml_ids": [int(i) for _, i in oml],
            "oml_s": [float(s) for s, _ in oml]}
    json.dump(meta, open(out / "meta.json", "w"))
    np.savez_compressed(out / "geom.npz", XY=XY, X3=X3, zs=zs, ZA=ZA, ZC=ZC)
    return meta, XY, X3


def build(a):
    global AB_MIN, GMIN
    AB_MIN, GMIN = a.abmin, a.gmin
    t0 = time.time()
    pv = G.Prov()
    zs = z_lattice(a.lattice)
    zref = a.zref
    R = pv.lev(zref)
    hs = a.hchord * R.chord
    T = build_template(R, hs, a.tmax, a.web_mode)
    print(f"template at z {zref}: N2={T.N2} NQ={T.NQ} cols={T.nc} band stations={T.nb} (ktS {T.ktS} ktP {T.ktP}) depth levels={len(T.Dn)} hs={hs:.4f} conflicts={len(T.conflicts)} [{time.time() - t0:.0f}s]", flush=True)
    for c in T.conflicts[:12]:
        print("   depth-map conflict (column, level, cellL, cellR):", c)
    aff = None
    mode = a.oml
    ekeys = template_edges(T)
    if mode == "affine":
        xy_ref, sd_ref, _ = place(T, R, R)
        ar = quad_areas(xy_ref, T)
        wn = np.zeros(T.N2)
        for q, (ids, *_r) in enumerate(T.quads):
            for i in ids:
                wn[i] += ar[q] / 4
        cen = (wn[:, None] * xy_ref).sum(0) / wn.sum()
        axy = affine_rates(pv, zref)
        em0 = edge_mids(T, ekeys, xy_ref, sd_ref, R, "true", None)
        if a.aff_cx is not None:  # scaling centre in x (the pitch axis x = 0 of the yaml reference axis) instead of the section centroid
            cen = np.array([a.aff_cx, cen[1]])
        aff = {"xy0": xy_ref, "em0": em0, "c": cen, "zc": zref, "ax": axy[0] * a.aff_x, "ay": axy[1] * a.aff_y}
        print(f"affine loft: d ln chord/dz {axy[0]:+.5f}, d ln H/dz {axy[1]:+.5f}, centre {aff['c']}", flush=True)
    lv = levels_xy(T, R, pv, zs, mode, a.ply, aff, a.nproc, ekeys)
    print(f"placed {len(zs)} levels [{time.time() - t0:.0f}s]", flush=True)
    planes = [float(x) for x in a.planes.split(",")]
    meta, XY, X3 = write_model(T, R, pv, zs, lv, a.out, planes, None, a)
    # monotone depth check along columns (positions) at every level
    print(f"built: elements={meta['nelem']} nodes={meta['nnode']} orientation sets={meta['n_sets']} orientations={meta['n_orient']} nz={meta['nz']} z {zs[0]:.2f}..{zs[-1]:.2f} [{time.time() - t0:.0f}s]", flush=True)


def affine_rates(pv, z, dz=3.0):
    """(d ln chord / dz, d ln H / dz) of the yaml at z: the T72 ``taper_rate`` (H = extent of the OML normal to the chord line)."""
    def geo(zz):
        lv = pv.lev(zz)
        xy = lv.P(np.linspace(0, 1, 4001))
        u = lv.le - lv.te
        c = float(np.linalg.norm(u))
        v = np.array([-u[1], u[0]]) / c
        t = (xy - lv.te) @ v
        return c, float(t.max() - t.min())

    a, b, d = geo(z - dz), geo(z), geo(z + dz)
    return (d[0] - a[0]) / (2 * dz * b[0]), (d[1] - a[1]) / (2 * dz * b[1])


# ------------------------------------------------------------------------------------------------ run / analyze
def run(a):
    out = Path(a.dir)
    env = dict(os.environ)
    ccx = env.get("CCX_BIN", "/scratch/leahk/eduardo.donestevez/venv/bin/ccx_i8_pardiso")
    t0 = time.time()
    with open(out / "ccx_all.log", "w") as lg:
        rc = subprocess.call([ccx, "all"], cwd=out, stdout=lg, stderr=subprocess.STDOUT, env=env)
    print(f"ccx {ccx} rc={rc} [{time.time() - t0:.0f}s] threads OMP={env.get('OMP_NUM_THREADS')}", flush=True)
    if rc != 0:
        raise SystemExit(f"ccx failed, see {out}/ccx_all.log")


def fit_rot(xy, w, U):
    cx = float((w * xy[:, 0]).sum() / w.sum())
    cy = float((w * xy[:, 1]).sum() / w.sum())
    X = np.column_stack([np.ones(len(xy)), xy[:, 0] - cx, xy[:, 1] - cy])
    A = X.T @ (w[:, None] * X)
    cu = np.linalg.solve(A, X.T @ (w * U[:, 0]))
    cv = np.linalg.solve(A, X.T @ (w * U[:, 1]))
    return 0.5 * (cv[1] - cu[2])


def analyze(a):
    out = Path(a.dir)
    meta = json.load(open(out / "meta.json"))
    N2 = meta["N2"]
    blocks = dict(zip(CASES, L3.parse_dat(out / "all.dat", len(CASES)), strict=False))
    oml = np.array(meta["oml_ids"])
    zs = np.array(meta["zs"])
    res = {"meta": {k: v for k, v in meta.items() if k not in ("planes", "oml_ids", "oml_s")}, "planes": {}}
    for ks, pl in meta["planes"].items():
        k = int(ks)
        xy = np.array(pl["xy"])
        wa = np.array(pl["wa"])
        ids = np.array([1 + k * N2 + i for i in range(N2)])
        # OML arc weights from the plane geometry (open section: end nodes get half an interval)
        o = oml[np.argsort(np.array(meta["oml_s"]))] if False else oml
        pts = xy[o]
        seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        wo = np.zeros(len(o))
        wo[1:-1] = 0.5 * (seg[1:] + seg[:-1])
        wo[0], wo[-1] = 0.5 * seg[0], 0.5 * seg[-1]
        th = {"area": {}, "oml": {}}
        for c in CASES:
            U = np.array([blocks[c][i] for i in ids])
            th["area"][c] = fit_rot(xy, wa, U) / 1.0e6
            th["oml"][c] = fit_rot(pts, wo, U[o]) / 1.0e6
        res["planes"][ks] = {"z_nom": pl["z_nom"], "zmean": pl["zmean"], "theta": th}
    json.dump(res, open(a.json or out / "result.json", "w"), indent=1)
    zk = sorted(res["planes"], key=lambda s: res["planes"][s]["z_nom"])
    for rd in ("area", "oml"):
        print(rd, " ".join(f"z{res['planes'][k]['z_nom']:.1f}:MZ {res['planes'][k]['theta'][rd]['MZ']:+.4e}" for k in zk))
    return res


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build")
    b.add_argument("--zref", type=float, default=76.0)
    b.add_argument("--lattice", default="62:71:22,71:81:20,81:90:22", help="z levels: 'z0:z1:nel,...'")
    b.add_argument("--hchord", type=float, default=0.036, help="in-plane element size / chord at the reference section")
    b.add_argument("--tmax", type=float, default=0.03)
    b.add_argument("--planes", default="71,76,81")
    b.add_argument("--oml", default="true", choices=["true", "affine"])
    b.add_argument("--ply", default="true", choices=["true", "frozen"])
    b.add_argument("--web-mode", dest="web_mode", default="bonded", choices=["bonded", "through"], help="web footprint on the inner skin surface (bonded) or on the OML with the skin under it taking the web layers (through)")
    b.add_argument("--tilt", default="true", choices=["true", "none"], help="true: sections in the planes z = a + c y of the yaml (prebend tilt); none: z = const (T72)")
    b.add_argument("--abmin", type=float, default=AB_MIN, help="least arc (m) of the TE band")
    b.add_argument("--gmin", type=float, default=GMIN, help="adhesive film (m) between the TE stacks")
    b.add_argument("--aff-x", dest="aff_x", type=float, default=1.0, help="affine mode: factor on the chord-taper rate (0 = no chord taper)")
    b.add_argument("--aff-cx", dest="aff_cx", type=float, default=None, help="affine mode: x of the scaling centre (default: section centroid; 0 = the pitch axis)")
    b.add_argument("--aff-y", dest="aff_y", type=float, default=1.0, help="affine mode: factor on the height-taper rate (0 = no height taper)")
    b.add_argument("--qg", type=float, default=0.004)
    b.add_argument("--qt", type=float, default=0.02)
    b.add_argument("--nproc", type=int, default=1)
    b.add_argument("--out", required=True)
    r = sp.add_parser("run")
    r.add_argument("dir")
    n = sp.add_parser("analyze")
    n.add_argument("dir")
    n.add_argument("--json", default=None)
    a = ap.parse_args()
    {"build": build, "run": run, "analyze": analyze}[a.cmd](a)


if __name__ == "__main__":
    main()
