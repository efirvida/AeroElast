"""L5 two-way T9 (eigen gap): where does a nodal field / an eigenvector of K_T live on the N8 blade mesh?

    scripts/aeroenv.sh env V2_BLADE_MESHER=gmsh PYTHONPATH=<snapshot>/src:$PWD python tools/l5tw_t9_eigreport.py <N> <out.json> \
        [--field NAME=<npz with key u>]... [--vecs <t9_..._vecs.npz> --states lam0 lam0.04875 ...]

Builds the mesh only (no coupling, no factorisation).  For a displacement ``--field`` (n_dof): the rotation field ``|theta|``; the nodes with
``|theta| >= 0.5 max`` (``core``): count, z range, drilling (``theta . n``) vs bending-rotation share of ``sum theta^2``, the element footprint, and
the class enrichment (below).  For eigenvectors (``S`` = scaled, ``x``): the DOF-family shares of ``sum x^2`` of the lowest vectors, the support (nodes
carrying 90 % of the nodal ``x^2``), z range, footprint and the same class enrichment, and the overlap with the same-index vector of the first state.

Classes (per element, then per node): ``tri`` MITC3 element; ``warped`` quad with ``warp_ratio`` above the 90th percentile of the mesh quads;
``junction`` element touching a node that is in both ``allOuterShellNods`` and ``allWebNods``; ``web`` element with every node in ``allWebNods``;
``ply_drop`` element whose thickness differs from an edge neighbour by more than 50 % (``thickness_jump_percentiles`` in the output).  Enrichment = fraction of the footprint elements in the
class over the fraction of all mesh elements in it.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t9_shape as SH  # noqa: E402

PLY_DROP_REL = 0.50


class MeshInfo:
    def __init__(self, N: str):
        sys.argv = [sys.argv[0], N]
        import l7r_run as R  # noqa: PLC0415

        mesh, props, asm = R.R.build_structure("base")
        self.mesh, self.dpn, self.n_dof = mesh, asm.dofs_per_node, asm.dofs_count
        self.X = np.asarray(mesh.coords_array, float)
        els = mesh.elements
        els = list(els.values()) if isinstance(els, dict) else list(els)
        idx = mesh.node_id_to_index
        self.conn = [[idx[nd.id] for nd in e.nodes] for e in els]
        h_of_id = {}
        for name, es in mesh.element_sets.items():
            if name in props:
                for eid in es.element_ids:
                    h_of_id[eid] = float(props[name].total_thickness)
        self.h = np.array([h_of_id.get(e.id, float("nan")) for e in els])
        assert not np.isnan(self.h).any(), "elements without a section thickness"
        self.normals = SH.nodal_normals(self.X, self.conn)
        web = {idx[i] for i in mesh.get_node_set("allWebNods").node_ids}
        outer = {idx[i] for i in mesh.get_node_set("allOuterShellNods").node_ids}
        self.junction_nodes = web & outer
        n_el = len(self.conn)
        self.is_tri = np.array([len(c) == 3 for c in self.conn])
        self.warp = np.array([SH.warp_ratio(self.X[c]) if len(c) == 4 else 0.0 for c in self.conn])
        self.warp_thr = float(np.percentile(self.warp[~self.is_tri], 90))
        self.is_warped = self.warp > self.warp_thr
        self.is_junction = np.array([any(k in self.junction_nodes for k in c) for c in self.conn])
        self.is_web = np.array([all(k in web for k in c) for c in self.conn])
        # ply drop: thickness jump to an edge neighbour
        edge_el: dict[tuple[int, int], list[int]] = {}
        for e, c in enumerate(self.conn):
            for a, b in zip(c, c[1:] + c[:1], strict=True):
                edge_el.setdefault((min(a, b), max(a, b)), []).append(e)
        jump = np.zeros(n_el)
        for els2 in edge_el.values():
            if len(els2) == 2:
                a, b = els2
                r = abs(self.h[a] / self.h[b] - 1.0)
                jump[a], jump[b] = max(jump[a], r), max(jump[b], r)
        self.thick_jump = jump
        self.is_ply_drop = jump > PLY_DROP_REL
        self.classes = {"tri": self.is_tri, "warped": self.is_warped, "junction": self.is_junction, "web": self.is_web, "ply_drop": self.is_ply_drop}
        self.base_fraction = {k: float(v.mean()) for k, v in self.classes.items()}

    def enrichment(self, element_list) -> dict:
        el = np.asarray(element_list, int)
        out = {"n_elements": int(len(el))}
        for k, v in self.classes.items():
            f = float(v[el].mean()) if len(el) else float("nan")
            out[k] = {"fraction": f, "mesh_fraction": self.base_fraction[k], "enrichment": f / self.base_fraction[k] if self.base_fraction[k] > 0 else float("nan")}
        out["warp_median_footprint"] = float(np.median(self.warp[el][~self.is_tri[el]])) if len(el) and (~self.is_tri[el]).any() else float("nan")
        out["warp_median_mesh_quads"] = float(np.median(self.warp[~self.is_tri]))
        out["thickness_m_median_footprint"] = float(np.nanmedian(self.h[el])) if len(el) else float("nan")
        return out

    def node_block(self, nodes) -> dict:
        nodes = np.asarray(nodes, int)
        fp = SH.element_footprint(self.conn, nodes)
        z = self.X[nodes, 2]
        return {"n_nodes": int(len(nodes)), "z_min": float(z.min()), "z_max": float(z.max()), "z_median": float(np.median(z)),
                "nodes_in_junction": int(sum(1 for k in nodes if int(k) in self.junction_nodes)), "elements_touching": len(fp["touching"]), "elements_inside": len(fp["inside"]),
                "touching": self.enrichment(fp["touching"]), "inside": self.enrichment(fp["inside"]) if fp["inside"] else None}

    def inplane_rotation_mismatch(self, u, elements) -> dict:
        """Per quad element: drilling theta_n (mean of nodes) against the in-plane rotation implied by the nodal translations,
        ``w = 1/2 (du2/dx1 - du1/dx2)`` at the centre (local frame, bilinear shape functions)."""
        out_t, out_w = [], []
        U = np.column_stack([u[d :: self.dpn] for d in range(6)])
        for e in elements:
            c = self.conn[e]
            if len(c) != 4:
                continue
            P = self.X[c]
            ex = (P[1] - P[0] + P[2] - P[3]) * 0.5
            ey = (P[3] - P[0] + P[2] - P[1]) * 0.5
            nrm = np.cross(ex, ey)
            nrm /= np.linalg.norm(nrm)
            e1 = ex / np.linalg.norm(ex)
            e2 = np.cross(nrm, e1)
            xy = np.column_stack([(P - P.mean(0)) @ e1, (P - P.mean(0)) @ e2])
            ul = np.column_stack([U[c, :3] @ e1, U[c, :3] @ e2])
            dN = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]]) * 0.25  # d N_i / d(r, s) at the centre
            J = xy.T @ dN
            g = np.linalg.solve(J.T, dN.T).T  # dN/dx, dN/dy (4, 2)
            du = ul.T @ g  # [[du1/dx1, du1/dx2], [du2/dx1, du2/dx2]]
            out_w.append(0.5 * (du[1, 0] - du[0, 1]))
            out_t.append(float((U[c, 3:6] @ nrm).mean()))
        t, w = np.array(out_t), np.array(out_w)
        if not len(t):
            return {}
        return {"n_quads": int(len(t)), "median_abs_theta_n": float(np.median(np.abs(t))), "median_abs_inplane_rotation": float(np.median(np.abs(w))),
                "median_abs_mismatch": float(np.median(np.abs(t - w))), "max_abs_theta_n": float(np.abs(t).max()), "max_abs_mismatch": float(np.abs(t - w).max())}


def load_info(M: MeshInfo, f, u, core) -> dict:
    """Nodal load (translation components of ``f``) against the rotation field ``u``: how concentrated is the load, and is the core loaded."""
    F = np.column_stack([f[d :: M.dpn] for d in range(3)])
    mag = np.linalg.norm(F, axis=1)
    rot = np.linalg.norm(np.column_stack([u[d :: M.dpn] for d in (3, 4, 5)]), axis=1)
    top = np.argsort(-mag)[:10]
    k = int(np.argmax(rot))
    loaded = mag > 0
    return {"n_loaded_nodes": int(loaded.sum()), "force_N_percentiles_loaded": {str(q): float(np.percentile(mag[loaded], q)) for q in (50, 90, 99, 100)},
            "core_force_share": float(mag[core].sum() / mag.sum()), "core_nodes_loaded_fraction": float(loaded[core].mean()),
            "max_rot_node_force_N": float(mag[k]), "max_rot_node_force_over_loaded_median": float(mag[k] / np.median(mag[loaded])),
            "top10_loaded": [{"node": int(i), "z": float(M.X[i, 2]), "force_N": float(mag[i]), "rot_rad": float(rot[i])} for i in top],
            "mean_rot_loaded_nodes": float(rot[loaded].mean()), "mean_rot_unloaded_nodes": float(rot[~loaded].mean()) if (~loaded).any() else float("nan")}


def chord_fraction(M: MeshInfo, nodes, half_width: float = 0.3) -> np.ndarray:
    """Chordwise position in [0, 1] of ``nodes`` inside their own z-slice (PCA major axis of the slice nodes; 0/1 are the two chord ends)."""
    out = []
    for k in nodes:
        sl = np.nonzero(np.abs(M.X[:, 2] - M.X[k, 2]) < half_width)[0]
        P = M.X[sl, :2] - M.X[sl, :2].mean(0)
        _, _, vt = np.linalg.svd(P, full_matrices=False)
        t = P @ vt[0]
        out.append((float((M.X[k, :2] - M.X[sl, :2].mean(0)) @ vt[0]) - t.min()) / (t.max() - t.min()))
    return np.array(out)


def analyse_field(M: MeshInfo, u, f=None, lin=None, lam=None) -> dict:
    U6 = np.column_stack([u[d :: M.dpn] for d in range(6)])
    rot = np.linalg.norm(U6[:, 3:6], axis=1)
    k = int(np.argmax(rot))
    core = np.nonzero(rot >= 0.5 * rot[k])[0]
    t, drill, bend = SH.family_split(U6, M.normals)
    if lin is not None:
        lin_rot = np.linalg.norm(np.column_stack([lin[d :: M.dpn] for d in (3, 4, 5)]), axis=1)
    th2 = (U6[core, 3:6] ** 2).sum()
    fp = SH.element_footprint(M.conn, core)
    return {"max_rot_rad": float(rot[k]), "max_rot_node": k, "max_rot_node_xyz": M.X[k].tolist(), "max_rot_node_drilling_rad": float(drill[k]),
            "max_rot_node_bending_rad": float(np.linalg.norm(bend[k])), "core_threshold_rad": float(0.5 * rot[k]),
            "core_drilling_share_of_theta2": float((drill[core] ** 2).sum() / th2), "core_bending_share_of_theta2": float((bend[core] ** 2).sum() / th2),
            "core": M.node_block(core), "all_nodes_drilling_share_of_theta2": float((drill**2).sum() / (U6[:, 3:6] ** 2).sum()),
            "inplane_rotation_vs_drilling_core_elements": M.inplane_rotation_mismatch(u, fp["touching"]),
            "inplane_rotation_vs_drilling_all_quads": M.inplane_rotation_mismatch(u, range(len(M.conn))),
            "load": load_info(M, f, u, core) if f is not None else None,
            "chord_fraction_core_percentiles": {str(q): float(np.percentile(chord_fraction(M, core), q)) for q in (5, 25, 50, 75, 95)},
            "nl_over_lin_rotation": ({"lam": lam, "core_median": float(np.median(rot[core] / (lam * lin_rot[core]))), "all_nodes_median": float(np.median(rot[lin_rot > 0.1 * lin_rot.max()] / (lam * lin_rot[lin_rot > 0.1 * lin_rot.max()]))),
                                      "core_p10_p90": [float(x) for x in np.percentile(rot[core] / (lam * lin_rot[core]), [10, 90])]} if lin is not None else None),
            "rot_profile_z_max": {f"{z0}-{z0 + 5}": float(rot[(M.X[:, 2] >= z0) & (M.X[:, 2] < z0 + 5)].max()) for z0 in range(80, 120, 5)}}


def analyse_vector(M: MeshInfo, x, vref=None) -> dict:
    X6 = np.column_stack([x[d :: M.dpn] for d in range(6)])
    w = (X6**2).sum(1)
    sup = SH.support_nodes(w, 0.9)
    out = {"family_shares": SH.family_shares(X6, M.normals), "support": M.node_block(sup)}
    if vref is not None:
        out["mac_with_first_state"] = float((x @ vref) ** 2 / ((x @ x) * (vref @ vref)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("N")
    ap.add_argument("out", type=Path)
    ap.add_argument("--field", action="append", default=[], help="NAME=npz (key u)")
    ap.add_argument("--load", type=Path, default=None, help="npz with key f (channel-a nodal load, n_dof)")
    ap.add_argument("--lin", type=Path, default=None, help="npz u of the linear per-unit field (with --lam NAME=value for the nonlinear fields)")
    ap.add_argument("--lam", action="append", default=[], help="NAME=lambda of a --field")
    ap.add_argument("--vecs", type=Path, default=None)
    ap.add_argument("--states", nargs="+", default=[])
    ap.add_argument("--nvec", type=int, default=3)
    args = ap.parse_args()
    M = MeshInfo(args.N)
    doc = {"N": int(args.N), "n_nodes": len(M.X), "n_elements": len(M.conn), "warp_threshold_p90": M.warp_thr, "ply_drop_rel": PLY_DROP_REL, "mesh_class_fractions": M.base_fraction,
           "thickness_jump_percentiles": {str(q): float(np.percentile(M.thick_jump, q)) for q in (50, 75, 90, 95, 99)},
           "junction_nodes": len(M.junction_nodes), "fields": {}, "eigenvectors": {}}
    for spec in args.field:
        name, path = spec.split("=", 1)
        lam = dict(x.split("=") for x in args.lam).get(name)
        doc["fields"][name] = analyse_field(M, np.load(path)["u"], np.load(args.load)["f"] if args.load else None, np.load(args.lin)["u"] if args.lin and lam else None,
                                            float(lam) if lam else None)
    if args.vecs is not None:
        V = np.load(args.vecs)
        for st in args.states:
            doc["eigenvectors"][st] = {}
            for kind in ("S_x", "G_phi"):
                key = f"{st}_{kind}"
                if key not in V.files:
                    continue
                ref = V[f"{args.states[0]}_{kind}"]
                doc["eigenvectors"][st][kind] = [analyse_vector(M, V[key][i], ref[i] if i < len(ref) else None) for i in range(min(args.nvec, len(V[key])))]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(f"written {args.out}")


if __name__ == "__main__":
    main()
