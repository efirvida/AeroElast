"""T22 (odd/tasks/l3-cross-model-multiblade.md, S18): which feature of the real IEA-3.4 root makes the shell FE flap EI 0.48-0.66 of its own plane-cut CLT at z 2.7-7.1 m?

    scripts/aeroenv.sh python tools/l3xm_t22_root.py --models ctl c1_layup ... [--f 1.0] [--zmax 17] [--dry] --out-dir logs/l3xm/t22/<name>

Diagnostic models only (no production code, mesher, solver or band is touched).  Every model is a structured quad loft hand-built from the cached raw arrays of the real mesh
(gmsh chord-scaled N20, AR 1, skin mid, the ``width_m`` yaml, cache 065dda06aad3fc05; mid-surface coordinates, ``skin=oml`` pre-applied as in T20), clamped at z = 0 (all 6 DOF of
the root ring) and loaded at z = zmax by the T19 / T20 pure tip couple (uniform M, no shear).  Each candidate switches ONE feature of the real root on over a prismatic control:

* ``shape``   ``const@zr``: the mid-surface contour of the real ring nearest z = zr, repeated (prismatic); ``loft``: the real contour at every z (circle -> airfoil, with the real twist and
  centre line); ``loft_clean``: the real contour at every z with the yaml twist removed (rotation about the centroid) and the centre line fixed (pure shape change).
* ``twist``   the yaml pre-twist ``s (tw(z) - tw(zr))`` applied about the centroid of a constant section (``s`` = the sign that makes the real ring's principal angle follow the yaml twist).
* ``centre``  the real centroid path ``c(z) - c(zr)`` added to a constant or clean section (sweep / pitch-axis / prebend of the real root).
* ``layup``   ``const@zr``: the laminates of the real skin elements at z = zr (by arc); ``real``: the laminate of the nearest real skin element in (z, arc) at every z (wall-thickness and layup taper).
* ``web``     none, or both shear webs from z = z0 (6.3 m in the real blade): web nodes interpolate linearly between the two skin attach nodes of each web, attach arcs and the number of
  web elements across from the real mesh; the laminate is the one of the nearest real web element in z.

The circumferential grid (``nc`` nodes, uniform in the windIO arc between the four web attach arcs) is the same with and without webs.  Mesh matched to the real N20 blade in the root region:
nc = 62 x f nodes per ring (real root ring 62 nodes, edge 0.128 m), row height dz = 6.3 / (48 f) m (0.131 m, aspect ~1; the web starts on a row boundary).  ``--f`` 1.5 / 2 are the refinements.
Output: per station (the 49 yaml bay centres z <= 13 m of the real blade, same quadratic window as the real blade's 49 stations) the pure-moment FE EI against the plane-cut CLT of the same
hand-built mesh, the rigid-fit section rotation (for the integrated-rotation check) and the T19 ``section_distortion`` pair.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import numpy as np

T0 = time.time()
Z_WEB0 = 6.3
def model_spec(**kw):
    return kw


MODELS = {
    # name: (shape, ref z, twist, centre, layup, web start)
    "ctl": model_spec(shape="const", zr=4.7, twist=False, centre=False, layup="const", web=None),
    "c1_layup": model_spec(shape="const", zr=4.7, twist=False, centre=False, layup="real", web=None),
    "c2_shape": model_spec(shape="clean", zr=4.7, twist=False, centre=False, layup="const", web=None),
    "c3_twist": model_spec(shape="const", zr=4.7, twist=True, centre=False, layup="const", web=None),
    "c3b_centre": model_spec(shape="const", zr=4.7, twist=False, centre=True, layup="const", web=None),
    "c4_web": model_spec(shape="const", zr=4.7, twist=False, centre=False, layup="const", web=Z_WEB0),
    "ctl74": model_spec(shape="const", zr=7.4, twist=False, centre=False, layup="const", web=None),
    "c4b_web": model_spec(shape="const", zr=7.4, twist=False, centre=False, layup="const", web=Z_WEB0),
    "c4b_web0": model_spec(shape="const", zr=7.4, twist=False, centre=False, layup="const", web=0.0),
    "c2c_shape_centre": model_spec(shape="clean", zr=4.7, twist=False, centre=True, layup="const", web=None),
    "c3c_lin": model_spec(shape="const", zr=4.7, twist=False, centre="lin", layup="const", web=None),
    "c3d_quad": model_spec(shape="const", zr=4.7, twist=False, centre="quad", layup="const", web=None),
    "l_x05": model_spec(shape="const", zr=4.7, twist=False, centre=(0.05, 0.0), layup="const", web=None),
    "l_x10": model_spec(shape="const", zr=4.7, twist=False, centre=(0.10, 0.0), layup="const", web=None),
    "l_x20": model_spec(shape="const", zr=4.7, twist=False, centre=(0.20, 0.0), layup="const", web=None),
    "l_y10": model_spec(shape="const", zr=4.7, twist=False, centre=(0.0, 0.10), layup="const", web=None),
    "x2_t4": model_spec(shape="loft", zr=4.7, twist=True, centre=True, layup="const", web=None, tk=4.0),
    "x2_h": model_spec(shape="loft", zr=4.7, twist=True, centre=True, layup="const", web=None, amp=0.5),
    "x1_shape_layup": model_spec(shape="clean", zr=4.7, twist=False, centre=False, layup="real", web=None),
    "x2_loft": model_spec(shape="loft", zr=4.7, twist=True, centre=True, layup="const", web=None),
    "x3_loft_layup": model_spec(shape="loft", zr=4.7, twist=True, centre=True, layup="real", web=None),
    "x4_all": model_spec(shape="loft", zr=4.7, twist=True, centre=True, layup="real", web=Z_WEB0),
    "x5_shape_layup_web": model_spec(shape="clean", zr=4.7, twist=False, centre=False, layup="real", web=Z_WEB0),
}


def stamp(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)


# ------------------------------------------------------------------------------------------------------------------------------ the real mesh, as functions of z and arc
class Real:
    """Contours (mid-surface, skin nodes of each row, by windIO arc), web attach arcs, laminates and the yaml twist of the real mesh."""

    def __init__(self, raw, blade_length, yaml_file):
        from l3xm_t19_sections import yaml_axes
        from scipy.spatial import cKDTree
        from tests.support import v2_blade as vb
        from tests.support.v2_sectional import _rows_from_quads

        self.raw, self.L = raw, float(blade_length)
        x = vb._inset(raw)
        self.x = x
        el, par = np.asarray(raw["elements"]), np.asarray(raw["params"])
        surf = np.asarray(raw["surfaces"]).astype(str)
        self.el, self.surf, self.lay = el, surf, np.asarray(raw["layup_id"])
        eta = np.full(len(x), np.nan)
        for k, e in enumerate(el):
            for j, i in enumerate(e[e >= 0]):
                eta[i] = par[k, j, 0]
        rows = _rows_from_quads(el, eta)
        self.rows = rows
        arcs_of = {}
        for k in np.nonzero(surf == "skin")[0]:
            for j, i in enumerate(el[k][el[k] >= 0]):
                arcs_of.setdefault(int(i), set()).add(round(float(par[k, j, 1]), 9))
        self.arcs_of = arcs_of
        self.cz, self.ca, self.cxy = [], [], []
        for r in range(rows.max() + 1):
            pa = sorted((a, int(n)) for n in np.nonzero(rows == r)[0] for a in arcs_of.get(int(n), ()))
            if len(pa) < 8:
                continue
            a = np.array([p[0] for p in pa])
            nd = [p[1] for p in pa]
            assert abs(a[0]) < 1e-9 and abs(a[-1] - 1.0) < 1e-9, f"row {r}: arcs {a[0]}..{a[-1]}"
            self.cz.append(float(x[sorted(set(nd)), 2].mean()))
            self.ca.append(a)
            self.cxy.append(x[nd, :2])
        order = np.argsort(self.cz)
        self.cz = np.array(self.cz)[order]
        self.ca = [self.ca[i] for i in order]
        self.cxy = [self.cxy[i] for i in order]
        # web attach arcs per row (rows whose web bands touch the skin ring at exactly two nodes per web)
        elrow = np.array([rows[e[e >= 0]].min() for e in el])
        az, aa = [], []
        for r in range(rows.max() + 1):
            res = []
            for s in ("rear_web", "fore_web"):
                ks = np.nonzero((elrow == r) & (surf == s))[0]
                nd = {int(i) for k in ks for i in el[k][el[k] >= 0] if rows[i] == r and int(i) in arcs_of}
                res.append(sorted(min(arcs_of[n]) for n in nd))
            if len(res[0]) == 2 and len(res[1]) == 2:
                az.append(float(x[rows == r, 2].mean()))
                aa.append(sorted(res[0] + res[1]))
        self.att_z, self.att_a = np.array(az), np.array(aa)
        # laminate lookup trees (z, arc * P) of the real skin elements; periodic copies in arc
        self.perim = 8.5
        zc, ac, lid = [], [], []
        for k in np.nonzero(surf == "skin")[0]:
            ids = el[k][el[k] >= 0]
            zc.append(float(x[ids, 2].mean()))
            aa_ = [min(arcs_of[int(i)]) if len(arcs_of[int(i)]) == 1 else None for i in ids]
            aa_ = [a_ for a_ in aa_ if a_ is not None]
            if not aa_:
                continue
            ac.append(float(np.mean(aa_)))
            lid.append(int(self.lay[k]))
        zc, ac, lid = np.array(zc), np.array(ac), np.array(lid)
        pts = np.vstack([np.column_stack([zc, (ac + s) * self.perim]) for s in (-1.0, 0.0, 1.0)])
        self.skin_tree, self.skin_lid = cKDTree(pts), np.tile(lid, 3)
        self.web = {}
        for s in ("rear_web", "fore_web"):
            ks = np.nonzero(surf == s)[0]
            self.web[s] = (np.array([float(x[el[k][el[k] >= 0], 2].mean()) for k in ks]), self.lay[ks])
        self.tw = yaml_axes(yaml_file)[0]
        self.sign = self._twist_sign()

    def attach(self, z):
        return np.array([np.interp(z, self.att_z, self.att_a[:, j]) for j in range(4)])

    def profile(self, z, g):
        """(len(g), 2) mid-surface contour at height ``z`` sampled at arcs ``g`` (linear between the two real rows around z)."""
        zc = np.clip(z, self.cz[0], self.cz[-1])
        i = int(np.clip(np.searchsorted(self.cz, zc) - 1, 0, len(self.cz) - 2))
        w = (zc - self.cz[i]) / (self.cz[i + 1] - self.cz[i])
        out = 0.0
        for j, wt in ((i, 1 - w), (i + 1, w)):
            out = out + wt * np.column_stack([np.interp(g, self.ca[j], self.cxy[j][:, 0]), np.interp(g, self.ca[j], self.cxy[j][:, 1])])
        return out

    GF = np.linspace(0.0, 1.0, 481)[:-1]

    def centroid(self, z):
        return self.profile(z, self.GF).mean(axis=0)

    def centre_offset(self, z, kind, zr):
        """Offset of the section centroid at ``z``: ``real`` = c(z) - c(zr); ``lin`` = the straight line through c(zr) with the real mean slope over z 2.5-7 m; ``quad`` = the quadratic fit of the real
        centroid path over z 0-10 m (linear continuation with the end slope beyond 10 m), minus its value at zr."""
        if kind is True or kind == "real":
            return self.centroid(z) - self.centroid(zr)
        if isinstance(kind, tuple):  # (sx, sy): a straight centre line with the given slopes dx/dz, dy/dz through c(zr)
            return np.array(kind, float) * (z - zr)
        if kind == "lin":
            return (self.centroid(7.0) - self.centroid(2.5)) / 4.5 * (z - zr)
        zz = np.linspace(0.0, 10.0, 41)
        cc = np.array([self.centroid(v) for v in zz])
        co = [np.polyfit(zz, cc[:, d], 2) for d in (0, 1)]

        def q(v):
            vc = min(v, 10.0)
            return np.array([np.polyval(c, vc) + (np.polyval(np.polyder(c), 10.0) * (v - 10.0) if v > 10.0 else 0.0) for c in co])

        return q(z) - q(zr)

    def angle(self, z):
        """Principal angle (deg, mod 180) of the major axis of the contour points at ``z``."""
        p = self.profile(z, self.GF)
        w, v = np.linalg.eigh(np.cov((p - p.mean(axis=0)).T))
        return float(np.degrees(np.arctan2(v[1, 1], v[0, 1])) % 180.0)

    def _twist_sign(self):
        zs = np.linspace(7.0, 14.0, 15)
        phi = np.unwrap(np.radians([self.angle(z) for z in zs]), period=np.pi)
        tw = np.radians([float(self.tw(z / self.L)) for z in zs])
        slope = np.polyfit(tw, phi, 1)[0]
        self.twist_fit = {"slope_principal_angle_vs_yaml_twist_z7_14": float(slope)}
        return 1.0 if slope >= 0 else -1.0

    def skin_layup(self, z, arc):
        _d, j = self.skin_tree.query(np.column_stack([np.atleast_1d(z), np.atleast_1d(arc) * self.perim]))
        return self.skin_lid[j]

    def web_layup(self, name, z):
        zc, lid = self.web[name]
        return int(lid[np.argmin(np.abs(zc - z))])


def rot2(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s], [s, c]])


# ------------------------------------------------------------------------------------------------------------------------------ the hand-built loft
def seg_counts(att, nc):
    """Number of grid intervals in the five arc segments cut by the four attach arcs (>= 2 each), summing to ``nc``."""
    kn = np.concatenate([[0.0], att, [1.0]])
    lens = np.diff(kn)
    raw = lens / lens.sum() * nc
    c = np.maximum(2, np.floor(raw).astype(int))
    while c.sum() < nc:
        c[np.argmax(raw - c)] += 1
    while c.sum() > nc:
        c[np.argmax(c - raw)] -= 1
    return c


def build_raw(real, spec, f, zmax, key, sizing):
    from tests.support import v2_blade as vb

    nc = int(round(62 * f))
    dz = Z_WEB0 / (48.0 * f)
    nk = int(round(zmax / dz))
    zk = dz * np.arange(nk + 1)
    att_frozen = real.attach(7.37)
    counts = seg_counts(att_frozen, nc)
    kn_idx = np.cumsum(counts)[:-1]  # node index of the four attach arcs

    def grid(att):
        kn = np.concatenate([[0.0], att, [1.0]])
        return np.concatenate([np.linspace(kn[j], kn[j + 1], counts[j] + 1)[:-1] for j in range(5)])

    zr, s_tw = spec["zr"], real.sign
    tw = lambda z: np.radians(float(real.tw(z / real.L)))  # noqa: E731
    c_ref = real.centroid(zr)
    g0 = grid(att_frozen)
    p_ref = real.profile(zr, g0)
    X = np.zeros((nk + 1, nc, 3))
    grids = []
    for k, z in enumerate(zk):
        if spec["shape"] == "const":
            g = g0
            p = p_ref - c_ref
            if spec["twist"]:
                p = p @ rot2(s_tw * (tw(z) - tw(zr))).T
            p = p + c_ref + (real.centre_offset(z, spec["centre"], zr) if spec["centre"] else 0.0)
        else:
            g = grid(real.attach(z))
            p = real.profile(z, g)
            amp = spec.get("amp", 1.0)  # blend between the constant section (amp 0) and the real contour at this z (amp 1)
            if amp != 1.0:
                p = real.profile(zr, g) + amp * (p - real.profile(zr, g))
            if spec["shape"] == "clean":
                p = (p - real.centroid(z)) @ rot2(-s_tw * (tw(z) - tw(zr))).T + c_ref
                if spec["centre"]:
                    p = p + (real.centroid(z) - c_ref)
        X[k, :, :2], X[k, :, 2] = p, z
        grids.append(g)
    nodes = [X.reshape(-1, 3)]
    eta_n = [np.repeat(zk / real.L, nc)]
    n_skin = (nk + 1) * nc
    skin_id = lambda i, k: k * nc + (i % nc)  # noqa: E731
    # orientation: match the sign of (p1 - p0) x (p3 - p0) . outward of the real skin elements
    ks = np.nonzero((real.surf == "skin") & (np.array([real.x[e[e >= 0], 2].mean() for e in real.el]) > 3.0) & (np.array([real.x[e[e >= 0], 2].mean() for e in real.el]) < 6.0))[0][:400]
    sg = []
    for k in ks:
        e = real.el[k]
        if (e < 0).any():
            continue
        p = real.x[e]
        n = np.cross(p[1] - p[0], p[3] - p[0])
        sg.append(np.sign(n[:2] @ (p[:, :2].mean(axis=0) - real.x[(real.rows == real.rows[e[0]]), :2].mean(axis=0))))
    flip_ref = float(np.sign(np.median(sg)))
    p0, p1, p3 = X[10, 0], X[10, 1], X[11, 0]
    mine = np.sign(np.cross(p1 - p0, p3 - p0)[:2] @ (p0[:2] - X[10, :, :2].mean(axis=0)))
    flip = mine != flip_ref
    elems, surfaces, par, lay = [], [], [], []
    zr_l = spec["zr"]
    for k in range(nk):
        g = grids[k]
        gc = 0.5 * (np.append(g, 1.0)[:-1] + np.append(g, 1.0)[1:])
        zc = 0.5 * (zk[k] + zk[k + 1])
        lids = real.skin_layup(np.full(nc, zc if spec["layup"] == "real" else zr_l), gc)
        for i in range(nc):
            q = [skin_id(i, k), skin_id(i + 1, k), skin_id(i + 1, k + 1), skin_id(i, k + 1)]
            if flip:
                q = [q[0], q[3], q[2], q[1]]
            elems.append(q)
            surfaces.append("skin")
            par.append([[zk[k] / real.L, gc[i]]] * 2 + [[zk[k + 1] / real.L, gc[i]]] * 2 if not flip else [[zk[k] / real.L, gc[i]], [zk[k + 1] / real.L, gc[i]], [zk[k + 1] / real.L, gc[i]], [zk[k] / real.L, gc[i]]])
            lay.append(int(lids[i]))
    info = {"nc": nc, "dz_m": dz, "rows": nk, "zmax_m": float(zk[-1]), "attach_node_index": kn_idx.tolist(), "attach_arcs_frozen": att_frozen.tolist(), "orientation_flipped": bool(flip)}
    if spec["web"] is not None:
        k0 = int(round(spec["web"] / dz))
        webs = {"rear_web": (kn_idx[0], kn_idx[3]), "fore_web": (kn_idx[1], kn_idx[2])}
        nxt = n_skin
        info["web_start_row"], info["web_start_z_m"], info["web_elements_across"] = k0, float(zk[k0]), {}
        for name, (ia, ib) in webs.items():
            ref_len = float(np.linalg.norm(X[int(round(7.37 / dz)), ia, :2] - X[int(round(7.37 / dz)), ib, :2]))
            nw = max(2, int(round(ref_len / dz)))
            info["web_elements_across"][name] = nw
            chain = {}
            for k in range(k0, nk + 1):
                ids = [skin_id(ia, k)]
                for j in range(1, nw):
                    t = j / nw
                    nodes.append((1 - t) * X[k, ia][None, :] + t * X[k, ib][None, :])
                    eta_n.append(np.array([zk[k] / real.L]))
                    ids.append(nxt)
                    nxt += 1
                ids.append(skin_id(ib, k))
                chain[k] = ids
            for k in range(k0, nk):
                lid = real.web_layup(name, 0.5 * (zk[k] + zk[k + 1]))
                for j in range(nw):
                    elems.append([chain[k][j], chain[k][j + 1], chain[k + 1][j + 1], chain[k + 1][j]])
                    surfaces.append(name)
                    par.append([[zk[k] / real.L, 0.0], [zk[k] / real.L, 0.0], [zk[k + 1] / real.L, 0.0], [zk[k + 1] / real.L, 0.0]])
                    lay.append(lid)
    nodes = np.vstack(nodes)
    eta_n = np.concatenate(eta_n)
    assert len(nodes) == len(eta_n)
    elements = np.array(elems, dtype=np.int64)
    # compact the laminate tables to the ones used
    tables = json.loads(bytes(real.raw["tables_json"]).decode())
    used = sorted(set(lay))
    remap = {u: i for i, u in enumerate(used)}
    tables["layups"] = [tables["layups"][u] for u in used]
    tk = float(spec.get("tk", 1.0))  # uniform multiplier on every ply thickness (a probe of the thin-wall scaling; the CLT of the same mesh scales with it)
    if tk != 1.0:
        tables["layups"] = [[[m, t * tk, a] for m, t, a in lay_] for lay_ in tables["layups"]]
    raw = {
        "nodes": nodes, "elements": elements, "params": np.array(par, dtype=float), "surfaces": np.array(surfaces), "layup_id": np.array([remap[v] for v in lay], dtype=np.int64),
        "normals": np.zeros((len(elements), 3)), "offsets": np.zeros(len(elements)), "tables_json": np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8), "key": key, "sizing": sizing,
    }
    raw["areas"] = vb._element_areas(nodes, elements)
    return raw, info, X


def geometry_facts(real, X, mesh_lay_thk, zs=(0.6, 2.7, 4.7, 7.1, 10.0)):
    """Extents (major / minor, PCA of the ring nodes), principal angle, centroid and mean wall thickness of the hand-built rings against the real contour at the same z."""
    out = []
    for z in zs:
        k = int(np.argmin(np.abs(X[:, 0, 2] - z)))
        for tag, p in (("hand", X[k, :, :2]), ("real", real.profile(X[k, 0, 2], real.GF))):
            c = p.mean(axis=0)
            w, v = np.linalg.eigh(np.cov((p - c).T))
            ext = [float(np.ptp((p - c) @ v[:, i])) for i in (1, 0)]
            out.append({"z": float(X[k, 0, 2]), "which": tag, "major": ext[0], "minor": ext[1], "angle_deg": float(np.degrees(np.arctan2(v[1, 1], v[0, 1])) % 180.0), "centroid": c.tolist()})
    return out


# ------------------------------------------------------------------------------------------------------------------------------ measurement (the T20 pure-moment reading, window fixed by the real blade's 49 stations)
def measure(sys_, mesh, props, centres, half, moment):
    from l3xm_t19_puremoment import couple_forces, section_distortion
    from l3xm_t19_sections import clt_section, mesh_arrays
    from l3xm_t20_rootclamp import station_geometry
    from tests.support.v2_sectional import V2SectionalExtractor, ring_ids_for_v2_mesh

    from aeroelast.postprocess.sectional import _local_quadratic, select_stations, station_rigid_rotation

    ring = ring_ids_for_v2_mesh(mesh)
    ext = V2SectionalExtractor(mesh, props, ring_ids=ring, assembler=sys_.dom)
    membership = ext.station_membership()
    sts = sorted(membership)
    zs_all = np.array([membership[s]["z"] for s in sts])
    xyz = np.asarray(ext.coords, float)
    dpn = sys_.dpn
    tip_nodes = membership[sts[-1]]["nodes"]
    sol = {}
    for name in ("flap", "edge"):
        f2 = couple_forces(xyz[tip_nodes][:, :2], moment if name == "flap" else 0.0, moment if name == "edge" else 0.0)
        f = np.zeros(sys_.n)
        f[np.asarray(tip_nodes) * dpn + 2] = f2
        sol[name] = sys_.solve(f)
        stamp(f"pure moment {name}: solved")
    sel = select_stations(zs_all, centres)
    zs = zs_all[sel]
    nodes_sel = [membership[sts[i]]["nodes"] for i in sel]
    t, edge_ax, flap_ax, _h = station_geometry(xyz, nodes_sel, zs)
    ei, theta = {}, {}
    for name, bend_axis, mom in (("flap", edge_ax, np.array([1.0, 0.0, 0.0])), ("edge", flap_ax, np.array([0.0, 1.0, 0.0]))):
        u = sol[name].reshape(-1, dpn)[:, :3]
        th = np.array([station_rigid_rotation(xyz, n, u, "all", None) for n in nodes_sel])
        theta[name] = th.tolist()
        kappa = np.column_stack([_local_quadratic(zs, th[:, k], half, True) for k in range(3)]) * t[:, 2:3]
        k_b = np.abs(np.einsum("ij,ij->i", kappa, bend_axis))
        ei[name] = np.where(k_b > 1e-12, abs(moment) * np.abs(bend_axis @ mom) / np.maximum(k_b, 1e-12), np.nan)
    dist = {k: [list(section_distortion(xyz[n], sol[k].reshape(-1, dpn)[:, :3][n])) for n in nodes_sel] for k in ("flap", "edge")}
    polys, a11, rho = mesh_arrays(mesh)
    zlo, zend = float(xyz[:, 2].min()) + 1e-3, float(xyz[:, 2].max()) - 1e-3
    c = [clt_section(polys, a11, rho, float(min(max(z, zlo), zend))) for z in zs]
    clt = {"flap": [x["ei_flap"] for x in c], "edge": [x["ei_edge"] for x in c]}
    return {"zs": zs.tolist(), "ei": {k: v.tolist() for k, v in ei.items()}, "clt": clt, "theta_rigid_fit": theta, "dist_planarity_inplane": dist, "half_window_m": half}


def add_diaphragms(sys_, mesh, every):
    """Rigid in-plane diaphragms (a mechanism probe, not a candidate): every ``every``-th ring of the hand-built mesh (row index, z >= 1 row) has its nodal (u_x, u_y) restricted to the in-plane rigid motions of the
    ring (translation + rotation about z: 3 free combinations); u_z and the rotations stay free.  Same elimination as the T20 supports (u = Z u_red); the section can no longer ovalize at those rings."""
    import scipy.sparse as sp
    from tests.support.v2_sectional import ring_ids_for_v2_mesh

    ring = ring_ids_for_v2_mesh(mesh)
    x = np.asarray(mesh.coords_array, float)
    dpn = sys_.dpn
    root = {int(i) for i in sys_.root}
    rows_sel = [r for r in range(1, int(ring.max()) + 1) if r % every == 0]
    cons, dia_dofs = [], []
    for r in rows_sel:
        nd = [int(i) for i in np.nonzero(ring == r)[0] if int(i) not in root]
        if len(nd) < 4:
            continue
        c = x[nd, :2].mean(axis=0)
        d = x[nd, :2] - c
        phi = np.zeros((2 * len(nd), 3))
        phi[0::2, 0], phi[1::2, 1] = 1.0, 1.0
        phi[0::2, 2], phi[1::2, 2] = -d[:, 1], d[:, 0]
        dofs = np.array([i * dpn + k for i in nd for k in range(2)])
        cons.append((dofs, phi))
        dia_dofs.extend(dofs.tolist())
    root_dofs = np.array([i * dpn + d for i in sys_.root for d in range(dpn)], dtype=np.int64)
    keep = np.setdiff1d(np.arange(sys_.n), np.concatenate([root_dofs, np.array(dia_dofs, dtype=np.int64)]))
    rr, cc, vv = [keep], [np.arange(len(keep))], [np.ones(len(keep))]
    n_red = len(keep)
    for dofs, phi in cons:
        rr.append(np.repeat(dofs, 3))
        cc.append(np.tile(n_red + np.arange(3), len(dofs)))
        vv.append(phi.ravel())
        n_red += 3
    sys_.Z = sp.coo_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))), shape=(sys_.n, n_red)).tocsr()
    sys_.Kred = (sys_.Z.T @ sys_.K @ sys_.Z).tocoo()
    sys_.zinfo.update({"diaphragm_every_rows": every, "diaphragm_rings": len(cons), "n_red": n_red})
    stamp(f"diaphragms every {every} rows: {len(cons)} rings, {n_red} reduced DOF")
    return sys_


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--models", nargs="+", required=True, choices=sorted(MODELS))
    ap.add_argument("--f", type=float, default=1.0, help="refinement factor of the hand-built mesh (1 = matched to the real N20 root)")
    ap.add_argument("--zmax", type=float, default=17.0)
    ap.add_argument("--moment", type=float, default=1.0e6)
    ap.add_argument("--diaphragm", type=int, default=0, help="probe: rigid in-plane diaphragm on every K-th ring (the output file gets the suffix _diaK)")
    ap.add_argument("--dry", action="store_true", help="build and report the geometry only (no FE solve)")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args(argv)
    run = B.Run.from_args(args)
    import l3xm_t3_common as C
    from l3xm_t20_rootclamp import System
    from tests.support import v2_blade as vb

    mesh0, _p0, ident0 = C.build_mesh(run)
    raw0 = vb._MEMO[mesh0.v2_info["cache_key"]]
    real = Real(raw0, run.blade.blade_length_m, run.blade.yaml)
    stamp(f"real mesh: {ident0}")
    stamp(f"yaml twist sign s={real.sign:+.0f}, {real.twist_fit}")
    sizing = {k: v for k, v in mesh0.v2_info.items() if k not in ("skin_reference", "n_nodes", "n_elements", "n_sections", "cache_key")}
    base = json.loads(Path("logs/l3xm/t22/base/result.json").read_text())["pm"]
    zs_real = np.array(base["zs"])
    half = 2.0 * float(np.median(np.diff(zs_real)))
    centres = zs_real[zs_real <= 13.0]
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for name in args.models:
        spec = MODELS[name]
        key = f"t22{name}f{args.f:g}z{args.zmax:g}-{str(raw0['key'])[:16]}"
        raw, info, X = build_raw(real, spec, args.f, args.zmax, key, sizing)
        vb._MEMO[key] = raw
        mesh, props = vb.mesh_from_raw(raw, "oml")
        ident = (f"hand-built T22 model {name} f={args.f:g}: {len(raw['nodes'])} nodes, {len(raw['elements'])} elements, nc={info['nc']} ring nodes, dz={info['dz_m']:.5f} m, "
                 f"{info['rows']} rows to z={info['zmax_m']:.2f} m, spec={spec}; real-mesh geometry/laminate source {ident0.split('cache=')[1][:16]}")
        stamp(ident)
        res = {"model": name, "f": args.f, "spec": spec, "mesh": ident, "build": info, "nodes": int(mesh.node_count), "elements": int(len(mesh.elements)), "jobid": os.environ.get("SLURM_JOB_ID"),
               "twist_sign": real.sign, "twist_fit": real.twist_fit, "geometry": geometry_facts(real, X, None)}
        if not args.dry:
            sys_ = System(mesh, props, "tube")
            if args.diaphragm:
                add_diaphragms(sys_, mesh, args.diaphragm)
            res["support"] = sys_.zinfo
            res["pm"] = measure(sys_, mesh, props, centres, half, args.moment)
            fe, cl = np.array(res["pm"]["ei"]["flap"]), np.array(res["pm"]["clt"]["flap"])
            zz = np.array(res["pm"]["zs"])
            m = (zz >= 2.6) & (zz <= 7.2)
            stamp(f"{name}: FE/CLT flap z2.7-7.1 mean {np.nanmean((fe / cl)[m]):.3f} min {np.nanmin((fe / cl)[m]):.3f}")
        res["elapsed_s"] = time.time() - T0
        (out / f"{name}{'_dia' + str(args.diaphragm) if args.diaphragm else ''}.json").write_text(json.dumps(res, indent=1) + "\n")
        stamp(f"written {out / f'{name}.json'}")


if __name__ == "__main__":
    main()
