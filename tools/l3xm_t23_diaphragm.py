"""T23 (S20): does the N-dependence of the IEA-3.4 inboard twist live in the in-plane distortion of the section?  The S-7 tip-torque solve with and without rigid in-plane diaphragms.

    scripts/aeroenv.sh python tools/l3xm_t23_diaphragm.py [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/t23/N20/diaphragm [--zones all inboard]

Diagnostic model, not a candidate (nothing in production, the mesher, the solvers or the bands changes).  Same mesh, load and clamp as ``l3xm_t23_torsion.py`` (the S-7 load of the test: 1000 N.m wall shear flow at the tip
ring, about the ring normal, clamped root).  Variants, all on the same mesh and the same K:

* ``base``      the production support: the solve must reproduce W of ``l3xm_t23_torsion.py`` (``w_vs_torsion_rel``);
* ``all``       rigid in-plane diaphragms at the physical rings nearest to z = 2, 3, ..., 62 m (|dz| < 0.2 m, full rings only): each ring's nodal (u_x, u_y) is restricted to the in-plane rigid motions of the ring (two
                translations and the rotation about z, same elimination as T20 / T22 ``add_diaphragms``: u = Z u_red, K_red = Z^T K Z, no penalty); u_z and the nodal rotations stay free, so axial warping and the
                torsion itself are unconstrained, only the ring can no longer ovalize / distort in its plane;
* ``inboard``   the same diaphragms at z = 2 ... 30 m only (the zone where the response does not converge).

Reading, the same on every variant: per diaphragm ring the rigid in-plane rotation about z by least squares over the ring's nodes (equal weights; for the diaphragm variants this IS the reduced coordinate), per ring the
membrane-free quantities needed to compare the N: z, node count.  Also W = 1/2 f.u.  The tip-region rings (z > 62) are not diaphragmed.  Nothing runs at import; SLURM only.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np
import scipy.sparse as sp

T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)


def pick_rings(rings, coords, z_grid, tol=0.2):
    """For every z of ``z_grid`` the physical ring with the nearest mean z (within ``tol``), full rings only (>= 0.9 of the median node count of the rings within +-1.5 m); ``None`` where none."""
    zc = np.array([coords[r][:, 2].mean() for r in rings])
    nn = np.array([len(r) for r in rings])
    out = []
    for z in z_grid:
        near = np.nonzero(np.abs(zc - z) < 1.5)[0]
        if len(near) == 0:
            out.append(None)
            continue
        med = np.median(nn[near])
        k = near[np.argmin(np.abs(zc[near] - z))]
        out.append(int(k) if abs(zc[k] - z) < tol and nn[k] >= 0.9 * med else None)
    return out


def rigid_basis(xy):
    """In-plane rigid-motion basis of a ring: columns (t_x, t_y, rotation about z), rows interleaved (u_x, u_y) per node."""
    d = xy - xy.mean(axis=0)
    phi = np.zeros((2 * len(xy), 3))
    phi[0::2, 0], phi[1::2, 1] = 1.0, 1.0
    phi[0::2, 2], phi[1::2, 2] = -d[:, 1], d[:, 0]
    return phi


def build_Z(n_full, dpn, root_nodes, rings_sel, coords):
    """Elimination matrix: root clamped (all 6 DOF), and the in-plane (u_x, u_y) of every selected ring restricted to its 3 rigid motions."""
    root_dofs = np.array([i * dpn + d for i in root_nodes for d in range(dpn)], dtype=np.int64)
    dia = []
    cons = []
    for r in rings_sel:
        nd = np.array([int(i) for i in r if int(i) not in {int(x) for x in root_nodes}])
        dofs = np.array([i * dpn + k for i in nd for k in range(2)], dtype=np.int64)
        cons.append((dofs, rigid_basis(coords[nd][:, :2])))
        dia.extend(dofs.tolist())
    keep = np.setdiff1d(np.arange(n_full), np.concatenate([root_dofs, np.array(dia, dtype=np.int64)]))
    rr, cc, vv = [keep], [np.arange(len(keep))], [np.ones(len(keep))]
    n_red = len(keep)
    first = []
    for dofs, phi in cons:
        rr.append(np.repeat(dofs, 3))
        cc.append(np.tile(n_red + np.arange(3), len(dofs)))
        vv.append(phi.ravel())
        first.append(n_red)
        n_red += 3
    z = sp.coo_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))), shape=(n_full, n_red)).tocsr()
    return z, first


def rigid_rotation_fit(coords, u, ring):
    """Least-squares rotation about z of a ring's in-plane displacement (equal node weights), and the rms residual over the rms of the rotational part."""
    phi = rigid_basis(coords[ring][:, :2])
    uxy = u[ring][:, :2].reshape(-1)
    c, *_ = np.linalg.lstsq(phi, uxy, rcond=None)
    res = uxy - phi @ c
    rot = phi[:, 2] * c[2]
    return float(c[2]), float(np.sqrt(np.mean(res**2)) / max(np.sqrt(np.mean(rot**2)), 1e-300))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--zones", nargs="+", default=["all", "inboard"], help="diaphragm zones: all (2-62 m), inboard (2-30 m) or lo:hi in metres (e.g. 9:13)")
    ap.add_argument("--result-name", default="result.json", help="output file name inside --out-dir (default result.json)")
    ap.add_argument("--read-z", type=float, nargs="+", default=[13.0, 20.0, 30.0, 40.0, 53.0], help="z of the rings where the skin-weighted S-7 estimator reads the twist on every variant")
    ap.add_argument("--torsion", default=None, help="result.json of l3xm_t23_torsion.py for the W cross-check (default logs/l3xm/t23/N<N>/result.json)")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    blade = run.blade
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    from tests.support.production_rings import mesh_rings, skin_wall_edges
    from tests.validation.blade.v2 import test_v2_iea15mw_s7_torsion as t7

    import _aeroelast
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.bem.force_projection import section_torque_wall_forces
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths
    from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver

    mesh, props, ident = C.build_mesh(run)
    stamp(ident)
    coords = np.asarray(mesh.coords_array, float)
    idx = mesh.node_id_to_index
    root = np.array(sorted(idx[n] for n in mesh.get_node_set("RootNodes").nodes), dtype=np.intp)
    tip = np.array(sorted(idx[n] for n in mesh.get_node_set("TipNodes").nodes), dtype=np.intp)
    span_hint = coords[tip].mean(axis=0) - coords[root].mean(axis=0)
    normal = t7._tip_ring_normal(coords, tip, span_hint)
    tip_nodes, f_tip = section_torque_wall_forces(mesh, tip, normal, props, t7.MOMENT_NM, coords=coords)
    model = {"solver": {}, "elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
    s = StaticLinearSolver(mesh, model)
    dom = s.domain
    dpn = dom.dofs_count // mesh.node_count
    n_full = dom.dofs_count
    r_, c_, v_ = (np.asarray(x) for x in dom._rust.assemble_k())
    k_full = sp.coo_matrix((v_, (r_, c_)), shape=(n_full, n_full)).tocsr()
    f_full = np.zeros(n_full)
    for t, f in zip(tip_nodes, f_tip, strict=True):
        for d in range(3):
            f_full[int(t) * dpn + d] += float(f[d])
    stamp(f"K {n_full} DOF, {k_full.nnz} nnz; physical rings...")
    rings = mesh_rings(mesh, min_nodes=20)
    z_all = np.arange(2.0, 62.01, 1.0)
    pick = pick_rings(rings, coords, z_all)
    ok = [k for k in pick if k is not None]
    stamp(f"rings {len(rings)} >= 20 nodes; grid rings found {len(ok)} of {len(z_all)}")

    edges_skin = skin_wall_edges(mesh)
    read_idx = pick_rings(rings, coords, np.array(a.read_z))
    dense_file = Path("logs/l3xm/t23") / f"N{run.n}" / "result.json"
    dense = json.loads(dense_file.read_text())["rings"] if dense_file.exists() else None

    def skin_readings(u):
        """Skin-weighted S-7 estimator (``ring_section_rotation``, wall-length weights, tangent of the stored dense profile) on the reading rings."""
        out_ = []
        u3 = u[:, :3]
        for zq, k in zip(a.read_z, read_idx, strict=True):
            if k is None or dense is None:
                out_.append(None)
                continue
            r = rings[k]
            zr = float(coords[r][:, 2].mean())
            t = np.array([np.interp(zr, dense["z"], np.array(dense["tangent"])[:, d]) for d in range(3)])
            t /= np.linalg.norm(t)
            th = ring_section_rotation(coords[r], u3[r], t, weights=ring_tributary_lengths(r, edges_skin, coords))
            out_.append({"z_request": zq, "z_ring": zr, "theta_rad": None if th is None else float(th)})
        return out_

    def solve(z_mask, name):
        sel = [rings[pick[j]] for j in range(len(z_all)) if pick[j] is not None and z_mask(z_all[j])]
        zmat, first = build_Z(n_full, dpn, root, sel, coords)
        kred = (zmat.T @ k_full @ zmat).tocoo()
        f_red = np.asarray(zmat.T @ f_full, dtype=np.float64)
        stamp(f"{name}: {len(sel)} diaphragms, {zmat.shape[1]} reduced DOF")
        u_red = _aeroelast.linear_static_solve_coo(kred.row.astype(np.int64), kred.col.astype(np.int64), kred.data.astype(np.float64), f_red, zmat.shape[1], np.arange(zmat.shape[1], dtype=np.int64))
        u = np.asarray(zmat @ np.asarray(u_red)).reshape(mesh.node_count, dpn)
        w = 0.5 * float(np.sum(f_full * u.reshape(-1)))
        th, resid, zz, nn = [], [], [], []
        for j in range(len(z_all)):
            if pick[j] is None:
                th.append(np.nan)
                resid.append(np.nan)
                zz.append(np.nan)
                nn.append(0)
                continue
            r = rings[pick[j]]
            rot, rs = rigid_rotation_fit(coords, u, r)
            th.append(rot)
            resid.append(rs)
            zz.append(float(coords[r][:, 2].mean()))
            nn.append(int(len(r)))
        stamp(f"{name}: W = {w:.6e} J")
        return {"W_J": w, "skin_readings": skin_readings(u), "theta_rad": th, "fit_residual_rel": resid, "z_ring": zz, "n_nodes": nn, "n_diaphragms": len(sel)}

    res = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "z_grid": z_all.tolist(), "variants": {}}
    res["variants"]["base"] = solve(lambda z: False, "base")
    res["read_z"] = list(a.read_z)
    tfile = Path(a.torsion) if a.torsion else Path("logs/l3xm/t23") / f"N{run.n}" / "result.json"
    if tfile.exists():
        w_ref = json.loads(tfile.read_text())["W_J"]
        res["w_vs_torsion_rel"] = abs(res["variants"]["base"]["W_J"] / w_ref - 1.0)
        stamp(f"base W vs l3xm_t23_torsion W: rel {res['w_vs_torsion_rel']:.2e}")
    (out / a.result_name).write_text(json.dumps(res) + "\n")
    for zone in a.zones:
        if zone == "all":
            res["variants"]["all"] = solve(lambda z: True, "all")
        elif zone == "inboard":
            res["variants"]["inboard"] = solve(lambda z: z <= 30.0, "inboard")
        else:
            lo, hi = (float(x) for x in zone.lstrip("z").split(":"))
            res["variants"][f"z{lo:g}-{hi:g}"] = solve(lambda z, lo=lo, hi=hi: lo - 1e-9 <= z <= hi + 1e-9, f"z{lo:g}-{hi:g}")
        (out / a.result_name).write_text(json.dumps(res) + "\n")
    res["elapsed_s"] = time.time() - T0
    (out / a.result_name).write_text(json.dumps(res) + "\n")
    stamp("done")


if __name__ == "__main__":
    main()
