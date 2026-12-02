"""T20 (odd/tasks/l3-cross-model-multiblade.md, S17): is the 0.48-0.66 FE / CLT flap EI of IEA-3.4 at z 2.7-7.1 m a root clamp end effect?

    scripts/aeroenv.sh python tools/l3xm_t20_rootclamp.py --variant {base,ext,rigid_uz,rigid_u,rigid_uth} [--ext-m 10.3] \
        [--what pm modal static] [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/t20/<name>

Diagnostic models only (nothing here is a production model; no production code, mesher, solver or band is touched).  Same mesh configuration as T19 throughout
(gmsh chord-scaled N20, AR 1, skin mid, the ``width_m`` yaml, mesh cache 065dda06aad3fc05); every variant is a change of the root support of THAT mesh:

* ``base``      the production clamp (all 6 DOF of the 62 root-ring nodes = 0).  Pipeline control: it must reproduce the T19 pure-moment EI, the stored parked modes and the stored S-2 tips.
* ``ext``       (a1) prismatic root extension: the root ring is extruded inboard by ``--ext-m`` metres (same circumferential nodes, one element row per root-band height, the layup /
                normal / offset of the root-band element on each edge copied; nodes of the original mesh are bit-identical, the mid-surface coordinates are pre-applied) and the clamp is the new
                root ring.  The original portion of the mesh (z >= 0) is unchanged; its elements are the same, the extension only adds elements below z = 0.
* ``rigid_uz``  (a2) the clamp does not restrain the axial warping: u_x = u_y = 0 and all rotations 0 on the root ring, u_z only through its weighted rigid-plane projection (3 equations
                sum w_i u_z,i {1, dx_i, dy_i} = 0): the section may warp, it may not translate axially or tilt.
* ``rigid_u``   (a2) as above but the in-plane translations are free too: 6 weighted rigid-body equations on the ring translations (t, omega), nodal rotations 0.
* ``tube``      (control c, not requested by S17) a straight prismatic tube built from the section of one mesh ring (``--tube-z`` m, ``--ext-m`` length): the same circumferential nodes, layup /
                normal / offset of the band above the ring, clamped at one end and loaded by the pure couple at the other; its FE / CLT is the FE-vs-CLT reading of that section with no clamp
                end effect and no taper.
* ``rigid_uth`` (a2) the translations as ``rigid_u`` and the nodal rotations free except their weighted mean (3 equations): the weakest support (no local edge clamp at all).

The weights ``w_i`` are the tributary axial stiffness of the root ring (A11_eff of the laminate x half the length of each root edge at the node), i.e. the traction a beam clamp would
transmit; the reaction of an ``rigid_*`` support is distributed over the ring as ``w_i x rigid mode``, not concentrated.  The constraints are imposed by elimination (u = Z u_red, K_red =
Z^T K Z, the same PETSc LU through ``_aeroelast.linear_static_solve_coo``), with the null-space basis of the constraint rows (SVD), so no penalty.

``--what`` selects the measurements: ``pm`` (pure tip moment flap / edge: EI per station against the plane-cut CLT of the same mesh, the warping residual of u_z per station and for every bay
z <= 15 m, plus for ``base`` the station-membership variants of question (b)), ``modal`` (12 parked modes, K only, as the S-4 tests at 0 rpm) and ``static`` (S-2 LC1-LC4 at the T10b
scaled loads, same nodal vectors as the S-2 test).  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import numpy as np
import scipy.sparse as sp
from scipy.linalg import null_space

VARIANTS = ("base", "ext", "rigid_uz", "rigid_u", "rigid_uth", "tube")
T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)


# ------------------------------------------------------------------------------------------------------------------------------ (a1) prismatic root extension
def extend_root_raw(raw, length_m, blade_length_m):
    """``(raw_ext, info)``: the cached raw arrays of the v2 mesh plus a prismatic extrusion of the root ring inboard by ``length_m`` (rounded to a whole number of rows of height ``dz`` = the
    median root-band height).  The returned ``nodes`` are the MID-SURFACE coordinates of the original mesh (``v2_blade._inset``) extended; build it with ``skin_reference="oml"`` (no further inset)
    so the original nodes are bit-identical to the ones of the production mesh."""
    from tests.support import v2_blade as vb

    x_mid = vb._inset(raw)
    el, params = np.asarray(raw["elements"]), np.asarray(raw["params"])
    n0 = len(x_mid)
    eta = np.full(n0, np.nan)
    for k, e in enumerate(el):
        for j, i in enumerate(e[e >= 0]):
            eta[i] = params[k, j, 0]
    lo = np.nanmin(eta)
    root = np.nonzero(eta == lo)[0]
    pos = {int(n): i for i, n in enumerate(root)}
    edge_use = {}
    for k, e in enumerate(el):
        ids = e[e >= 0]
        for j in range(len(ids)):
            p, q = int(ids[j]), int(ids[(j + 1) % len(ids)])
            if p in pos and q in pos:
                edge_use.setdefault(frozenset((p, q)), []).append((k, j, p, q))
    free = [v[0] for v in edge_use.values()]
    assert all(len(v) == 1 for v in edge_use.values()), "a root edge is shared by two elements"
    assert len(free) == len(root), f"root ring is not a single closed loop of edges ({len(free)} edges, {len(root)} nodes)"
    # height of the root band: mean z of the nodes one row above the root ring, over the root-edge elements
    band_h = []
    for k, _j, p, q in free:
        ids = el[k][el[k] >= 0]
        up = [i for i in ids if int(i) not in pos]
        band_h.append(float(np.mean(x_mid[up, 2]) - np.mean(x_mid[[p, q], 2])))
    dz = float(np.median(band_h))
    rows = max(1, int(round(length_m / dz)))
    n_r = len(root)
    new_x = np.vstack([x_mid[root] + np.array([0.0, 0.0, -kk * dz]) for kk in range(1, rows + 1)])

    def nid(node, kk):
        return int(node) if kk == 0 else n0 + (kk - 1) * n_r + pos[int(node)]

    new_el, new_par, new_src = [], [], []
    for kk in range(1, rows + 1):
        for k, _j, p, q in free:
            new_el.append([nid(p, kk), nid(q, kk), nid(q, kk - 1), nid(p, kk - 1)])
            ids = el[k][el[k] >= 0]
            jp, jq = int(np.nonzero(ids == p)[0][0]), int(np.nonzero(ids == q)[0][0])
            etas = [lo - kk * dz / blade_length_m, lo - kk * dz / blade_length_m, lo - (kk - 1) * dz / blade_length_m, lo - (kk - 1) * dz / blade_length_m]
            arcs = [params[k, jp, 1], params[k, jq, 1], params[k, jq, 1], params[k, jp, 1]]
            new_par.append(np.array([[e_, a_] for e_, a_ in zip(etas, arcs, strict=True)]))
            new_src.append(k)
    new_el, new_src = np.array(new_el, dtype=np.int64), np.array(new_src)
    nodes = np.vstack([x_mid, new_x])
    pad = np.full((len(new_el), el.shape[1]), -1, dtype=np.int64)
    pad[:, :4] = new_el
    pp = np.full((len(new_el), params.shape[1], 2), np.nan)
    pp[:, :4, :] = np.array(new_par)
    ext = dict(raw)
    ext.update({
        "nodes": nodes, "elements": np.vstack([el, pad]), "params": np.vstack([params, pp]),
        "surfaces": np.concatenate([np.asarray(raw["surfaces"]), np.asarray(raw["surfaces"])[new_src]]),
        "layup_id": np.concatenate([np.asarray(raw["layup_id"]), np.asarray(raw["layup_id"])[new_src]]),
        "normals": np.vstack([raw["normals"], np.asarray(raw["normals"])[new_src]]),
        "offsets": np.concatenate([raw["offsets"], np.asarray(raw["offsets"])[new_src]]),
    })
    ext["areas"] = vb._element_areas(nodes, ext["elements"])
    ext["key"] = f"t20ext{rows}x{dz:.6f}-{str(raw['key'])[:16]}"
    edge_len = np.array([np.linalg.norm(x_mid[p] - x_mid[q]) for _k, _j, p, q in free])
    info = {"rows": rows, "dz_m": dz, "length_m": rows * dz, "root_nodes": n_r, "new_nodes": len(new_x), "new_elements": len(new_el),
            "root_edge_len_m": [float(edge_len.min()), float(np.median(edge_len)), float(edge_len.max())],
            "aspect_dz_over_edge": [float(dz / edge_len.max()), float(dz / np.median(edge_len)), float(dz / edge_len.min())],
            "root_diameter_m": [float(np.ptp(x_mid[root, 0])), float(np.ptp(x_mid[root, 1]))], "root_xyz": x_mid[root].tolist()}
    return ext, info


def build_extended_mesh(run, length_m):
    """``(mesh, props, identity line, info)`` of the extended-root diagnostic mesh."""
    import l3xm_t3_common as C
    from tests.support import v2_blade as vb

    mesh0, _p0, ident0 = C.build_mesh(run)
    raw = vb._MEMO[mesh0.v2_info["cache_key"]]
    raw_ext, info = extend_root_raw(raw, length_m, run.blade.blade_length_m)
    vb._MEMO[raw_ext["key"]] = raw_ext
    raw_ext["sizing"] = dict(raw.get("sizing") or mesh0.v2_info)
    mesh, props = vb.mesh_from_raw(raw_ext, "oml")
    mesh.v2_info.update({k: v for k, v in raw_ext["sizing"].items() if k not in ("skin_reference", "n_nodes", "n_elements", "n_sections", "cache_key")})
    ident = vb.mesh_identity(mesh) + f" [T20 diagnostic: root extension {info['length_m']:.3f} m = {info['rows']} rows x {info['dz_m']:.4f} m, mid-surface coordinates pre-applied; original portion = {ident0.split('cache=')[1][:16]}]"
    return mesh, props, ident, info


def tube_raw(raw, z_target, length_m, blade_length_m, taper=0.0):
    """``(raw_tube, info)``: a straight prismatic tube of the section of the mesh ring (row) whose mean z is nearest ``z_target``, ``length_m`` long (whole rows of the median ring edge length), built
    from the cached raw arrays: ring nodes keep their (mid-surface) x, y and z offset; each ring edge takes the layup / normal / offset / surface of the element of the band ABOVE the ring that holds it."""
    from tests.support import v2_blade as vb
    from tests.support.v2_sectional import _rows_from_quads

    x_mid = vb._inset(raw)
    el, params = np.asarray(raw["elements"]), np.asarray(raw["params"])
    n0 = len(x_mid)
    eta = np.full(n0, np.nan)
    for k, e in enumerate(el):
        for j, i in enumerate(e[e >= 0]):
            eta[i] = params[k, j, 0]
    rows = _rows_from_quads(el, eta)
    zr = np.array([x_mid[rows == r, 2].mean() for r in range(rows.max() + 1)])
    r_star = int(np.argmin(np.abs(zr - z_target)))
    ring = np.nonzero(rows == r_star)[0]
    pos = {int(n): i for i, n in enumerate(ring)}
    edges = {}
    for k, e in enumerate(el):
        ids = e[e >= 0]
        if not np.all(rows[ids] >= r_star) or np.all(rows[ids] == r_star):
            continue  # only elements of the band above the ring
        for j in range(len(ids)):
            p, q = int(ids[j]), int(ids[(j + 1) % len(ids)])
            if p in pos and q in pos:
                edges.setdefault(frozenset((p, q)), []).append((k, j, p, q))
    free = [v[0] for v in edges.values()]
    assert all(len(v) == 1 for v in edges.values()) and len(free) == len(ring), f"ring {r_star}: {len(free)} edges for {len(ring)} nodes (not a single loop, or a web / junction on the ring)"
    edge_len = np.array([np.linalg.norm(x_mid[p] - x_mid[q]) for _k, _j, p, q in free])
    dz = float(np.median(edge_len))
    m = max(1, int(round(length_m / dz)))
    n_r = len(ring)
    c_xy = x_mid[ring, :2].mean(axis=0)

    def ring_at(kk):  # ``taper`` = relative growth of the section size per metre (scale about the ring centroid in x, y; thickness and layups unchanged)
        pts = x_mid[ring] + np.array([0.0, 0.0, kk * dz])
        pts[:, :2] = c_xy + (pts[:, :2] - c_xy) * (1.0 + taper * kk * dz)
        return pts

    new_x = np.vstack([ring_at(kk) for kk in range(1, m + 1)])

    def nid(node, kk):
        return int(node) if kk == 0 else n0 + (kk - 1) * n_r + pos[int(node)]

    new_el, new_par, new_src = [], [], []
    for kk in range(1, m + 1):
        for k, _j, p, q in free:
            new_el.append([nid(p, kk - 1), nid(q, kk - 1), nid(q, kk), nid(p, kk)])
            ids = el[k][el[k] >= 0]
            jp, jq = int(np.nonzero(ids == p)[0][0]), int(np.nonzero(ids == q)[0][0])
            e0, e1 = (kk - 1) * dz / blade_length_m, kk * dz / blade_length_m
            new_par.append(np.array([[e0, params[k, jp, 1]], [e0, params[k, jq, 1]], [e1, params[k, jq, 1]], [e1, params[k, jp, 1]]]))
            new_src.append(k)
    new_el, new_src = np.array(new_el, dtype=np.int64), np.array(new_src)
    # compact: keep the ring and the new nodes only
    keep = np.concatenate([ring, n0 + np.arange(len(new_x))])
    remap = {int(old): i for i, old in enumerate(keep)}
    nodes = np.vstack([x_mid[ring], new_x])
    el_new = np.vectorize(remap.get)(new_el)
    out = dict(raw)
    out.update({"nodes": nodes, "elements": el_new, "params": np.array(new_par), "surfaces": np.asarray(raw["surfaces"])[new_src], "layup_id": np.asarray(raw["layup_id"])[new_src],
                "normals": np.asarray(raw["normals"])[new_src], "offsets": np.asarray(raw["offsets"])[new_src]})
    out["areas"] = vb._element_areas(nodes, el_new)
    out["key"] = f"t20tube{r_star}x{m}s{taper:g}-{str(raw['key'])[:16]}"
    info = {"taper_per_m": float(taper), "row": r_star, "row_mean_z_m": float(zr[r_star]), "rows": m, "dz_m": dz, "length_m": m * dz, "ring_nodes": n_r, "edge_len_m": [float(edge_len.min()), float(np.median(edge_len)), float(edge_len.max())],
            "aspect_dz_over_edge": [float(dz / edge_len.max()), float(dz / np.median(edge_len)), float(dz / edge_len.min())], "root_xyz": nodes[:n_r].tolist()}
    return out, info


def build_tube_mesh(run, z_target, length_m, taper=0.0):
    import l3xm_t3_common as C
    from tests.support import v2_blade as vb

    mesh0, _p0, ident0 = C.build_mesh(run)
    raw = vb._MEMO[mesh0.v2_info["cache_key"]]
    raw_t, info = tube_raw(raw, z_target, length_m, run.blade.blade_length_m, taper)
    vb._MEMO[raw_t["key"]] = raw_t
    raw_t["sizing"] = dict(raw.get("sizing") or mesh0.v2_info)
    mesh, props = vb.mesh_from_raw(raw_t, "oml")
    ident = vb.mesh_identity(mesh) + f" [T20 control: prismatic tube of ring {info['row']} (mean z {info['row_mean_z_m']:.3f} m), {info['rows']} rows x {info['dz_m']:.4f} m = {info['length_m']:.2f} m, taper {info['taper_per_m']:g} /m, layups of {ident0.split('cache=')[1][:16]}]"
    return mesh, props, ident, info


# ------------------------------------------------------------------------------------------------------------------------------ (a2) root supports by elimination
def root_node_weights(mesh, root_idx, a11):
    """Tributary axial stiffness per root node: A11_eff x half the length of each root edge at the node (an element with two root nodes contributes its root edge)."""
    idx = mesh.node_id_to_index
    x = np.asarray(mesh.coords_array, float)
    pos = {int(n): i for i, n in enumerate(root_idx)}
    w = np.zeros(len(root_idx))
    for e, a in zip(mesh.elements, a11, strict=True):
        nd = [idx[n] for n in e.node_ids]
        r = [n for n in nd if n in pos]
        if len(r) == 2:
            ln = float(np.linalg.norm(x[r[0]] - x[r[1]]))
            for n in r:
                w[pos[n]] += 0.5 * a * ln
    assert np.all(w > 0), "a root node has no root edge"
    return w / w.mean()


def rigid_rows(d, w, dofs_per_node=3):
    """Rows (6, 3n) of Phi^T W: the weighted rigid-body projections of the translations ``u`` of nodes at offsets ``d`` (n, 3): (t_x, t_y, t_z, omega_x, omega_y, omega_z) of u = t + omega x d."""
    n = len(d)
    phi = np.zeros((3 * n, 6))
    for i in range(n):
        phi[3 * i:3 * i + 3, :3] = np.eye(3)
        phi[3 * i:3 * i + 3, 3:] = np.array([[0.0, d[i, 2], -d[i, 1]], [-d[i, 2], 0.0, d[i, 0]], [d[i, 1], -d[i, 0], 0.0]])
    return phi.T * np.repeat(w, 3)[None, :]


def build_Z(n_full, dpn, root_idx, xyz_root, w, variant):
    """Sparse (n_full, n_red) basis of the displacement space of ``variant`` and a dict of facts (constraint counts, root DOF split)."""
    root_dofs = np.array([i * dpn + d for i in root_idx for d in range(dpn)], dtype=np.int64)
    keep = np.setdiff1d(np.arange(n_full), root_dofs)
    cols_r, cols_c, cols_v = [keep], [np.arange(len(keep))], [np.ones(len(keep))]
    n_red = len(keep)
    info = {"hard_zero_root_dofs": len(root_dofs), "groups": []}
    if variant in ("base", "ext", "tube"):
        pass
    else:
        centre = (w[:, None] * xyz_root).sum(axis=0) / w.sum()
        d = xyz_root - centre
        nr = len(root_idx)
        groups = []
        if variant == "rigid_uz":
            dofs = np.array([i * dpn + 2 for i in root_idx])
            c = np.vstack([w, w * d[:, 0], w * d[:, 1]])
            groups.append((dofs, c, "u_z of the ring, plane projection (3 eq.)"))
        else:
            dofs = np.array([i * dpn + k for i in root_idx for k in range(3)])
            groups.append((dofs, rigid_rows(d, w), "translations of the ring, rigid-body projection (6 eq.)"))
            if variant == "rigid_uth":
                dofs_t = np.array([i * dpn + 3 + k for i in root_idx for k in range(3)])
                c = np.zeros((3, 3 * nr))
                for k in range(3):
                    c[k, k::3] = w
                groups.append((dofs_t, c, "rotations of the ring, weighted mean (3 eq.)"))
        for dofs, c, what in groups:
            zr = null_space(c)
            cols_r.append(np.repeat(dofs, zr.shape[1]))
            cols_c.append(np.tile(n_red + np.arange(zr.shape[1]), len(dofs)))
            cols_v.append(zr.ravel())
            info["groups"].append({"what": what, "dofs": int(len(dofs)), "equations": int(c.shape[0]), "free_combinations": int(zr.shape[1])})
            info["hard_zero_root_dofs"] -= len(dofs)
            n_red += zr.shape[1]
    z = sp.coo_matrix((np.concatenate(cols_v), (np.concatenate(cols_r), np.concatenate(cols_c))), shape=(n_full, n_red)).tocsr()
    return z, info


class System:
    """K (and M) of a mesh with a root support Z; ``solve(f_full)`` returns the full displacement vector."""

    def __init__(self, mesh, props, variant, root_idx=None, a11=None):
        from aeroelast.core.bc import BodyForce  # noqa: F401  (import check)
        from aeroelast.elements import ElementFamily
        from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver

        self.mesh = mesh
        model = {"solver": {}, "elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
        self.s = StaticLinearSolver(mesh, model)
        self.dom = self.s.domain
        self.dpn = self.dom.dofs_count // mesh.node_count
        self.n = self.dom.dofs_count
        xyz = np.asarray(mesh.coords_array, float)
        idx = mesh.node_id_to_index
        root = np.array(sorted(idx[n] for n in mesh.get_node_set("RootNodes").nodes), dtype=int)
        self.root = root
        w = root_node_weights(mesh, root, a11) if variant.startswith("rigid") else None
        self.Z, self.zinfo = build_Z(self.n, self.dpn, root, xyz[root], w, variant)
        self.zinfo.update({"n_full": self.n, "n_red": self.Z.shape[1], "root_nodes": len(root)})
        if w is not None:
            self.zinfo["weights_min_max_over_mean"] = [float(w.min()), float(w.max())]
        r, c, v = (np.asarray(a) for a in self.dom._rust.assemble_k())
        self.K = sp.coo_matrix((v, (r, c)), shape=(self.n, self.n)).tocsr()
        self.Kred = (self.Z.T @ self.K @ self.Z).tocoo()
        self._m = None
        stamp(f"system: {self.n} DOF -> {self.Z.shape[1]} reduced, {self.Kred.nnz} nnz")

    def solve(self, f_full):
        import _aeroelast

        f_red = np.asarray(self.Z.T @ f_full, dtype=np.float64)
        u = _aeroelast.linear_static_solve_coo(self.Kred.row.astype(np.int64), self.Kred.col.astype(np.int64), self.Kred.data.astype(np.float64), f_red, self.Z.shape[1],
                                               np.arange(self.Z.shape[1], dtype=np.int64))
        return np.asarray(self.Z @ np.asarray(u))

    def load_vector(self, body=None, nodal=None):
        from aeroelast.core.bc import BodyForce, NodalLoad

        self.s.body_forces, self.s.nodal_loads = [], []
        if body is not None:
            self.s.add_body_forces([BodyForce(list(body))])
        if nodal is not None:
            dofs, vals = [], []
            for i in np.nonzero(np.any(nodal != 0.0, axis=1))[0]:
                for d in range(3):
                    if nodal[i, d] != 0.0:
                        dofs.append(int(i) * self.dpn + d)
                        vals.append(float(nodal[i, d]))
            self.s.add_nodal_loads([NodalLoad(dofs, vals)])
        return self.s._build_f_ext()

    def modes(self, n_modes):
        import _aeroelast

        if self._m is None:
            r, c, v = (np.asarray(a) for a in self.dom._rust.assemble_m())
            self._m = sp.coo_matrix((v, (r, c)), shape=(self.n, self.n)).tocsr()
        mred = (self.Z.T @ self._m @ self.Z).tocoo()
        nr = self.Z.shape[1]
        freqs, modes = _aeroelast.modal_solve_coo(self.Kred.row.astype(np.int64), self.Kred.col.astype(np.int64), self.Kred.data.astype(np.float64), mred.row.astype(np.int64),
                                                  mred.col.astype(np.int64), mred.data.astype(np.float64), nr, np.arange(nr, dtype=np.int64), n_modes)
        freqs = np.asarray(freqs, float)
        modes = np.asarray(modes, float).reshape(n_modes, nr)
        order = np.argsort(freqs)
        full = np.asarray((self.Z @ modes[order].T).T)
        return freqs[order], full


# ------------------------------------------------------------------------------------------------------------------------------ pure-moment extraction (the T19 reading)
def station_geometry(xyz, nodes_sel, zs):
    """Tangent, edge and flap axes of every station (``SectionalExtractor._ei_tangent_frame`` as ``l3xm_t19_puremoment`` copies it) and the quadratic window."""
    from aeroelast.postprocess.sectional import _local_quadratic

    cen = np.array([xyz[n].mean(axis=0) for n in nodes_sel])
    half = 2.0 * float(np.median(np.diff(zs)))
    slope_xy = np.column_stack([_local_quadratic(zs, cen[:, d], half, True) for d in (0, 1)])
    t = np.column_stack([slope_xy, np.ones(len(zs))])
    t /= np.linalg.norm(t, axis=1, keepdims=True)
    edge_ax = np.array([1.0, 0.0, 0.0])[None, :] - (t @ np.array([1.0, 0.0, 0.0]))[:, None] * t
    edge_ax /= np.linalg.norm(edge_ax, axis=1, keepdims=True)
    return t, edge_ax, np.cross(t, edge_ax), half


def ei_pure_moment(xyz, sol, nodes_sel, zs, moment, dpn, theta_out=None):
    """``{flap, edge}`` EI per station of the pure-moment solutions ``sol`` (dict name -> full vector) at the stations ``nodes_sel`` (node index arrays) / ``zs``."""
    from aeroelast.postprocess.sectional import _local_quadratic, station_rigid_rotation

    t, edge_ax, flap_ax, half = station_geometry(xyz, nodes_sel, zs)
    out = {}
    for name, bend_axis, mom in (("flap", edge_ax, np.array([1.0, 0.0, 0.0])), ("edge", flap_ax, np.array([0.0, 1.0, 0.0]))):
        u = sol[name].reshape(-1, dpn)[:, :3]
        theta = np.array([station_rigid_rotation(xyz, n, u, "all", None) for n in nodes_sel])
        if theta_out is not None:
            theta_out[name] = theta.tolist()  # rigid-fit rotation vector of every station (rad): the integrated curvature is the difference of two of them
        kappa = np.column_stack([_local_quadratic(zs, theta[:, k], half, True) for k in range(3)]) * t[:, 2:3]
        m_b = abs(moment) * np.abs(bend_axis @ mom)
        k_b = np.abs(np.einsum("ij,ij->i", kappa, bend_axis))
        out[name] = np.where(k_b > 1e-12, m_b / np.maximum(k_b, 1e-12), np.nan)
    return out


def warping_profile(xyz, sol, membership, dpn, z_max):
    """Per bay (z <= ``z_max``) the T19 ``section_distortion`` of both pure-moment fields: z, node count, flap (planarity, in-plane), edge (planarity, in-plane)."""
    from l3xm_t19_puremoment import section_distortion

    rows = []
    for r in sorted(membership):
        n = membership[r]["nodes"]
        z = membership[r]["z"]
        if z > z_max:
            break
        rows.append([z, len(n), *section_distortion(xyz[n], sol["flap"].reshape(-1, dpn)[:, :3][n]), *section_distortion(xyz[n], sol["edge"].reshape(-1, dpn)[:, :3][n])])
    return rows


def membership_variants(xyz, membership, sts, zs_all, centres, z_flag=0.30, slab_halves=(0.10, 0.30), z_slab_max=20.0):
    """Station sets of question (b): ``{name: (nodes_list, zs, note)}`` (stations as index lists into the ring-bay membership, or slabs of node z)."""
    from aeroelast.postprocess.sectional import select_stations

    sel = list(select_stations(zs_all, centres))
    rng = np.array([np.ptp(xyz[membership[s]["nodes"], 2]) for s in sts])
    flagged = {i for i in range(len(sts)) if rng[i] > z_flag}
    out = {"b0 bays as T19": ([membership[sts[i]]["nodes"] for i in sel], zs_all[sel], f"{len(sel)} stations; {len(set(sel) & flagged)} with a node z range > {z_flag} m: {sorted(zs_all[sorted(set(sel) & flagged)].round(2).tolist())}")}
    keep = [i for i in sel if i not in flagged]
    out["b1a flagged multi-z bays dropped"] = ([membership[sts[i]]["nodes"] for i in keep], zs_all[keep], f"{len(keep)} stations")
    clean = np.array([i for i in range(len(sts)) if i not in flagged])
    swap = []
    for i in sel:
        swap.append(i if i not in flagged else int(clean[np.argmin(np.abs(zs_all[clean] - zs_all[i]))]))
    swap = sorted(set(swap))
    out["b1b flagged bays replaced by the nearest single-z bay"] = ([membership[sts[i]]["nodes"] for i in swap], zs_all[swap], f"{len(swap)} stations")
    zn = xyz[:, 2]
    for h in slab_halves:
        nodes, zz = [], []
        for c in centres:
            if c <= z_slab_max:
                m = np.nonzero(np.abs(zn - c) <= h)[0]
                nodes.append(m)
                zz.append(float(zn[m].mean()))
        for i in sel:  # beyond z_slab_max the stations stay the T19 bays (the quadratic window of z <= 14 m reaches ~17 m)
            if zs_all[i] > z_slab_max:
                nodes.append(membership[sts[i]]["nodes"])
                zz.append(float(zs_all[i]))
        out[f"b2 node-z slabs +-{h:g} m about the yaml bay centres (z <= {z_slab_max:g} m)"] = (nodes, np.array(zz), f"{len(nodes)} stations; slab node counts z<=14: {[len(n) for n, z in zip(nodes, zz, strict=True) if z <= 14][:14]}")
    return out


# ------------------------------------------------------------------------------------------------------------------------------ measurements
def measure_pm(sys_, mesh, props, ident, run, out, args, info_ext):
    from l3xm_t19_puremoment import couple_forces, section_distortion
    from l3xm_t19_sections import clt_section, mesh_arrays
    from tests.support.v2_sectional import V2SectionalExtractor, bay_centres_v2, ring_ids_for_v2_mesh

    from aeroelast.postprocess.sectional import select_stations

    blade = run.blade
    ring = ring_ids_for_v2_mesh(mesh)
    ext = V2SectionalExtractor(mesh, props, ring_ids=ring, assembler=sys_.dom)
    centres = bay_centres_v2(blade.yaml)
    membership = ext.station_membership()
    sts = sorted(membership)
    zs_all = np.array([membership[s]["z"] for s in sts])
    xyz = np.asarray(ext.coords, float)
    dpn = sys_.dpn
    tip_nodes = membership[sts[-1]]["nodes"]
    sol = {}
    for name in ("flap", "edge"):
        f2 = couple_forces(xyz[tip_nodes][:, :2], args.moment if name == "flap" else 0.0, args.moment if name == "edge" else 0.0)
        f = np.zeros(sys_.n)
        f[np.asarray(tip_nodes) * dpn + 2] = f2
        sol[name] = sys_.solve(f)
        stamp(f"pure moment {name}: solved (couple resultant {f2.sum():.2e} N)")
    if args.variant == "tube":  # the yaml stations do not exist on a tube: bays about every 1.05 m (the T19 median station spacing), 1.6 m inside both ends
        centres = np.arange(zs_all.min() + 1.6, zs_all.max() - 1.6, 1.05)
    sel = select_stations(zs_all, centres)
    zs = zs_all[sel]
    nodes_sel = [membership[sts[i]]["nodes"] for i in sel]
    theta = {}
    ei = ei_pure_moment(xyz, sol, nodes_sel, zs, args.moment, dpn, theta_out=theta)
    dist = {k: [section_distortion(xyz[n], sol[k].reshape(-1, dpn)[:, :3][n]) for n in nodes_sel] for k in ("flap", "edge")}
    polys, a11, rho = mesh_arrays(mesh)
    zlo, zend = float(xyz[:, 2].min()) + 1e-3, float(xyz[:, 2].max()) - 1e-3

    def clt_at(zz):
        c = [clt_section(polys, a11, rho, float(min(max(z, zlo), zend))) for z in zz]
        return {"flap": np.array([x["ei_flap"] for x in c]), "edge": np.array([x["ei_edge"] for x in c])}

    clt = clt_at(zs)
    res = {"zs": zs.tolist(), "theta_rigid_fit": theta, "ei": {k: v.tolist() for k, v in ei.items()}, "clt": {k: v.tolist() for k, v in clt.items()}, "dist_planarity_inplane": {k: [list(d) for d in v] for k, v in dist.items()}}
    res["warping_profile_z_le_15"] = warping_profile(xyz, sol, membership, dpn, 15.0 if args.variant != "tube" else 1e9)
    if args.variant == "ext":  # stations inside the prismatic extension: the FE-vs-CLT reading of the root section with no taper, away from both the clamp and the blade
        c_ext = np.arange(zs_all.min() + 1.6, -0.9, 1.05)
        if len(c_ext) >= 3:  # fewer stations than the 3-point quadratic window: not measured
            sel_e = select_stations(zs_all, c_ext)
            nodes_e = [membership[sts[i]]["nodes"] for i in sel_e]
            zz = zs_all[sel_e]
            e = ei_pure_moment(xyz, sol, nodes_e, zz, args.moment, dpn)
            cl = clt_at(zz)
            res["extension_region"] = {"z": zz.tolist(), "ei": {k: v.tolist() for k, v in e.items()}, "clt": {k: v.tolist() for k, v in cl.items()}}
    if args.variant == "base":
        centres_l = np.asarray(centres, float)
        mv = membership_variants(xyz, membership, sts, zs_all, centres_l)
        res["membership"] = {}
        for name, (nodes, zz, note) in mv.items():
            zz = np.asarray(zz, float)
            e = ei_pure_moment(xyz, sol, nodes, zz, args.moment, dpn)
            cl = clt_at(zz)
            res["membership"][name] = {"note": note, "z": zz.tolist(), "ei": {k: v.tolist() for k, v in e.items()}, "clt": {k: v.tolist() for k, v in cl.items()},
                                       "n_nodes": [int(len(n)) for n in nodes]}
            stamp(f"membership variant {name}: {note}")
    return res


def measure_modal(sys_, mesh, run):
    import l3xm_t3_common as C
    from run_s4_rotating_modal import classify_modes

    t = time.time()
    freqs, full = sys_.modes(C.N_MODES)
    labels = classify_modes(mesh, full, np.arange(sys_.n, dtype=np.int64))
    fam = C.pick_families(freqs, labels)
    stamp(f"modes: {time.time() - t:.0f} s; freqs {np.round(freqs, 6).tolist()}; labels {labels}")
    return {"freqs_hz": freqs.tolist(), "labels": labels, "families": fam, "wall_s": time.time() - t}


def measure_static(sys_, mesh, run, root0_xyz):
    import l3xm_t3_common as C
    from aeroelast.postprocess.sectional import rigid_rotation_fit

    loads = run.blade.s2_load_specs()
    x = np.asarray(mesh.coords_array, float)
    key = {tuple(np.round(p, 9)): i for i, p in enumerate(x)}
    r0 = np.array([key[tuple(np.round(p, 9))] for p in root0_xyz], dtype=int)
    z_lo = float(x[r0, 2].min())
    out = {}
    for lc, spec in loads.items():
        if lc == "LC1":
            f = sys_.load_vector(body=spec["value"])
        elif lc == "LC4":
            f3 = nodal_forces_lc4(mesh, spec, z_lo)
            f = sys_.load_vector(nodal=f3)
        else:
            f = sys_.load_vector(nodal=C.nodal_forces(mesh, lc, loads))
        u3 = sys_.solve(f).reshape(-1, sys_.dpn)[:, :3]
        tip = C.tip_readings(mesh, u3)
        ti = C.tip_indices(mesh)
        c0 = x[r0].mean(axis=0)
        om = rigid_rotation_fit(x[r0], c0, u3[r0])
        rel = u3[ti].mean(axis=0) - u3[r0].mean(axis=0) - np.cross(om, x[ti].mean(axis=0) - c0)
        out[lc] = {"tip": tip, "ring_plain_relative_to_z0_section": rel.tolist(), "z0_section_translation": u3[r0].mean(axis=0).tolist(), "z0_section_rotation": om.tolist()}
        stamp(f"{lc}: ring tip {np.round(tip['ring'], 5).tolist()}; relative to the z=0 section (plain ring) {np.round(rel, 5).tolist()}")
    return out


def nodal_forces_lc4(mesh, spec, z_lo):
    """LC4 as ``l3xm_t3_common.nodal_forces`` but with the 60 slices over [``z_lo``, max z] (the production blade span) so that an extended root receives no distributed load."""
    import run_s2_static_cases as s2c

    coords = np.asarray(mesh.coords_array, float)
    z = coords[:, 2]
    q = np.asarray(spec["value"], float)
    f = np.zeros((len(coords), 3))
    area = s2c.nodal_areas(mesh)
    edges = np.linspace(z_lo, z.max(), spec["n_slices"] + 1)
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        mask = (z >= a) & (z < b) if b < z.max() else (z >= a) & (z <= b)
        idxs = np.nonzero(mask)[0]
        if len(idxs):
            f[idxs] += np.outer(area[idxs] / area[idxs].sum(), q * (b - a))
    return f


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--variant", choices=VARIANTS, required=True)
    ap.add_argument("--ext-m", type=float, default=10.3, help="root extension length [m] (variant ext) / tube length (variant tube)")
    ap.add_argument("--taper", type=float, default=0.0, help="relative growth of the tube section per metre (variant tube)")
    ap.add_argument("--tube-z", type=float, default=4.7, help="z [m] of the ring whose section the tube repeats (variant tube)")
    ap.add_argument("--what", nargs="+", choices=("pm", "modal", "static"), default=["pm"])
    ap.add_argument("--moment", type=float, default=1.0e6)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args(argv)
    run = B.Run.from_args(args)
    import l3xm_t3_common as C
    from l3xm_t19_sections import mesh_arrays

    info_ext = None
    if args.variant == "ext":
        mesh, props, ident, info_ext = build_extended_mesh(run, args.ext_m)
        root0_xyz = np.array(info_ext["root_xyz"])
    elif args.variant == "tube":
        mesh, props, ident, info_ext = build_tube_mesh(run, args.tube_z, args.ext_m, args.taper)
        root0_xyz = np.array(info_ext["root_xyz"])
    else:
        mesh, props, ident = C.build_mesh(run)
        idx = mesh.node_id_to_index
        root0_xyz = np.asarray(mesh.coords_array, float)[[idx[n] for n in sorted(mesh.get_node_set("RootNodes").nodes)]]
    stamp(ident)
    a11 = mesh_arrays(mesh)[1] if args.variant.startswith("rigid") else None
    sys_ = System(mesh, props, args.variant, a11=a11)
    res = {"blade": run.blade.key, "chord_divisions": run.n, "variant": args.variant, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "nodes": int(mesh.node_count), "elements": int(len(mesh.elements)),
           "support": sys_.zinfo, "extension": None if info_ext is None else {k: v for k, v in info_ext.items() if k != "root_xyz"}, "moment_Nm": args.moment}
    if "pm" in args.what:
        res["pm"] = measure_pm(sys_, mesh, props, ident, run, args.out_dir, args, info_ext)
    if "modal" in args.what:
        res["modal"] = measure_modal(sys_, mesh, run)
    if "static" in args.what:
        res["static"] = measure_static(sys_, mesh, run, root0_xyz)
    res["elapsed_s"] = time.time() - T0
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    stamp(f"written {out / 'result.json'}")


if __name__ == "__main__":
    main()
