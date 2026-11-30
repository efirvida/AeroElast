"""T73 / S49: clone of ``tools/l7l_comp.py`` (T67) with the stations of the solid windows (reads and loads at 62, 66, 71, 76, 81, 86, 90, 100, 110, 117) and the non-rotating state K0 only.
Original docstring: T67 / S47 (1) shell side: flap / edge / torsion unit loads at span stations -> the compliance blocks C(read station r, load station s), non-rotating and rated.

Shell: the v2 blade straight (precone 0), gmsh chord-scaled mid-surface at chord division N (``tests.support.v2_blade.build_v2_blade(0.25, skin_reference=mid,
mesher=gmsh, es_range=(0.05, 0.25), chord_divisions=N, span_aspect=1.0)``, cache key printed), K0 = K (non-rotating) and K2 = K + K_G + K_SP (rated 7.56 rpm about +y
through (0, 0, -3.97), the production K_eff).  For every station s of ``STATIONS`` (target span z; the nearest PHYSICAL ring of the shell mesh is used, its skin nodes carry
the load) and every unit load j in (flap force +y 1 N, edge force +x 1 N, torque about +z 1 N m) the nodal load is the production minimum-norm distribution
(``l7k_shell.min_norm``: sum f = F, sum d x f = M, d = node - the BeamDyn reference-axis point r0(z) of the ring, so the unit force acts at r0 and carries no couple
about it).  ``K^-1 f`` is solved for all 27 loads (K factorised once).

Reads at station r (3 responses i: flap = +y, edge = +x, twist = rotation about +z):
  conj  q_i = f_i(r) . u: the work-conjugate read, C = F^T K^-1 F is symmetric to solver precision (Maxwell) by construction: the reference value of the shell;
  mean  mean nodal displacement of the ring (flap, edge) and, for twist, the plain affine-fit section rotation with equal weights (``ring_section_rotation``,
        no bending removal: a single station has no centroid line) and with skin wall-length weights; this is how the T66 tip probes read;
  axis  displacement of the reference-axis point of the section (affine fit of the in-plane displacement evaluated at r0) and the 3-D rigid-fit rotation about +z
        (``u_k = d + phi x (X_k - X_c)``), the quantities BeamDyn reports.
The geometric reads need not be symmetric; their Maxwell asymmetry measures the read artefact.  ``tipnodes_probe``: the T66 tip probe (TipNodes, 1e4 N / 1e5 N m, mean
read) on K0 for continuity with ``logs/l3v2/p7k66``.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7l_comp.py <N> <out.json>
"""
from __future__ import annotations

import json
import logging
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7k_shell as S  # noqa: E402
import twist_p1 as tp  # noqa: E402

bp = S.bp
REPO = S.REPO
STATIONS = (62.0, 66.0, 71.0, 76.0, 81.0, 86.0, 90.0, 100.0, 110.0, 117.0)
LOADS = ("flap", "edge", "tors")
HUB = np.array([0.0, 0.0, -float(bp.tp.HUB_RADIUS)])


def unit(load):
    F, M = np.zeros(3), np.zeros(3)
    if load == "flap":
        F[1] = 1.0
    elif load == "edge":
        F[0] = 1.0
    else:
        M[2] = 1.0
    return F, M


def pick_rings(mesh, targets):
    """For each target z the nearest physical ring with a complete skin section: ``(skin nodes, zbar)``; the tip ring for the largest target."""
    from l7l_rings import mesh_rings, skin_wall_edges

    X = np.asarray(mesh.coords_array, float)
    skin = np.unique(skin_wall_edges(mesh))
    rings = [r[np.isin(r, skin)] for r in mesh_rings(mesh)]
    zb = np.array([X[r, 2].mean() for r in rings])
    sz = np.array([len(r) for r in rings])
    out = []
    for z in targets:
        near = np.abs(zb - z) < 3.0
        full = near & (sz >= 0.9 * sz[near].max())
        k = int(np.flatnonzero(full)[np.argmin(np.abs(zb[full] - z))])
        out.append((rings[k], float(zb[k])))
    return out, skin


def affine_axis(Xr, Ur, r0):
    cen = Xr[:, :2].mean(0)
    A = np.column_stack([Xr[:, :2] - cen, np.ones(len(Xr))])
    coef = np.linalg.lstsq(A, Ur[:, :2], rcond=None)[0]
    return np.array([*(r0[:2] - cen), 1.0]) @ coef  # (ux, uy) at the axis point


def rigid_phi_z(Xr, Ur):
    d = Xr - Xr.mean(0)
    A = np.zeros((3 * len(Xr), 6))
    for j, dj in enumerate(d):
        A[3 * j:3 * j + 3, :3] = np.eye(3)
        A[3 * j:3 * j + 3, 3:] = np.array([[0, dj[2], -dj[1]], [-dj[2], 0, dj[0]], [dj[1], -dj[0], 0]])
    return float(np.linalg.lstsq(A, Ur.reshape(-1), rcond=None)[0][5])


def reads(X, U, ring, w_skin, r0, f_conj):
    """Responses (flap, edge, twist) of one station ring for the displacement field ``U`` (n, 3) under the read definitions; ``f_conj`` (3 loads x nodes x 3)."""
    from aeroelast.solvers.bem.section_contour import ring_section_rotation

    Xr, Ur = X[ring], U[ring]
    ax = affine_axis(Xr, Ur, r0)
    span = np.array([0.0, 0.0, 1.0])
    tw_eq = ring_section_rotation(Xr, Ur, span)
    tw_sk = ring_section_rotation(Xr, Ur, span, weights=w_skin)
    return {"mean": [float(Ur[:, 1].mean()), float(Ur[:, 0].mean()), np.nan if tw_eq is None else float(tw_eq)],
            "mean_skinw": [float(Ur[:, 1].mean()), float(Ur[:, 0].mean()), np.nan if tw_sk is None else float(tw_sk)],
            "axis": [float(ax[1]), float(ax[0]), rigid_phi_z(Xr, Ur)]}


def main():
    N = float(sys.argv[1])
    out_path = Path(sys.argv[2])
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.ERROR)
    import aeroelast
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.bem.section_contour import ring_tributary_lengths
    from l7l_rings import skin_wall_edges
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    stamp(f"aeroelast.__file__ = {aeroelast.__file__}")
    mesh, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=N)
    ident = mesh_identity(mesh)
    key = (getattr(mesh, "v2_info", {}) or {}).get("cache_key", "?")
    stamp(f"shell mesh identity: {ident}; nodes {mesh.node_count}; cache key {key}")
    span = np.array([0.0, 0.0, 1.0])
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(span), "properties": props}})
    X = np.asarray(mesh.coords_array, float)
    n_full = mesh.node_count
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    rings, skin = pick_rings(mesh, STATIONS)
    edges = skin_wall_edges(mesh)
    wsk = [ring_tributary_lengths(r, edges, X) for r, _ in rings]
    r0s = [bp.ref_axis_mesh(kp_bd, zb)[0] for _, zb in rings]
    tipset = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    rings[-1] = (np.sort(tipset), float(X[tipset, 2].mean()))  # the tip station is the TipNodes set (z 117.0, as the T66 probes), not the last full ring (z 116.8)
    wsk[-1] = ring_tributary_lengths(rings[-1][0], edges, X)
    r0s[-1] = bp.ref_axis_mesh(kp_bd, rings[-1][1])[0]
    stamp("stations (target -> z of the ring, skin nodes): " + ", ".join(f"{t:g}->{zb:.3f} ({len(r)})" for t, (r, zb) in zip(STATIONS, rings)))
    stamp(f"tip station = TipNodes ({len(tipset)} nodes, {int((wsk[-1] > 0).sum())} with a skin edge inside the set); nearest full skin ring z {pick_rings(mesh, (117.0,))[0][0][1]:.3f}")

    def vec(f3):
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::6] = f3[:, d]
        return f

    cols, fcols = [], []  # column order (s, j)
    for (ring, zb), r0 in zip(rings, r0s):
        for load in LOADS:
            F, M = unit(load)
            f3 = np.zeros((n_full, 3))
            f3[ring] = S.min_norm(X[ring] - r0, F, M)
            fcols.append(f3)
            cols.append(vec(f3))
    probes = []
    z_tip = float(X[tipset, 2].mean())
    r0t = bp.ref_axis_mesh(kp_bd, z_tip)[0]
    for F, M in (([0, 1e4, 0], [0, 0, 0]), ([1e4, 0, 0], [0, 0, 0]), ([0, 0, 0], [0, 0, 1e5])):
        f3 = np.zeros((n_full, 3))
        f3[tipset] = S.min_norm(X[tipset] - r0t, np.array(F, float), np.array(M, float))
        probes.append(vec(f3))
    Fmat = np.array(cols).T  # (ndof, 27)
    K, Kg, Ksp, free = S.stiffness_pieces(asm, mesh, bp.OMEGA, float(bp.tp.HUB_RADIUS))
    stamp(f"stiffness pieces assembled; free dofs {len(free)}")
    doc = {"N": N, "mesh_identity": str(ident), "cache_key": key, "n_nodes": int(n_full), "n_elements": int(mesh.elements_count),
           "aeroelast_file": aeroelast.__file__, "jobid": os.environ.get("SLURM_JOB_ID"), "stations_target_z": list(STATIONS),
           "stations_zbar": [zb for _, zb in rings], "stations_n_skin_nodes": [len(r) for r, _ in rings], "r0_mesh": [r.tolist() for r in r0s],
           "loads": list(LOADS), "units": "flap m/N, edge m/N, twist rad per N or N m; index [r, i, s, j]", "states": {}}
    for kn, mat in (("K0", K),):
        st = S.Static(asm, mat, free)
        stamp(f"{kn} factorised")
        U = np.column_stack([st.solve(Fmat[:, c]) for c in range(Fmat.shape[1])])
        stamp(f"{kn}: {Fmat.shape[1]} solves")
        conj = (Fmat.T @ U).reshape(len(rings), 3, len(rings), 3)  # [s_row, i, s_col, j] with (station, load) blocks
        rec = {"conj": conj.tolist()}
        geo = {k: np.full((len(rings), 3, len(rings), 3), np.nan) for k in ("mean", "mean_skinw", "axis")}
        for c in range(U.shape[1]):
            s, j = divmod(c, 3)
            Uc = np.column_stack([U[d::6, c] for d in range(3)])
            for r, ((ring, _), w, r0) in enumerate(zip(rings, wsk, r0s)):
                rd = reads(X, Uc, ring, w, r0, None)
                for k in geo:
                    geo[k][r, :, s, j] = rd[k]
        rec.update({k: v.tolist() for k, v in geo.items()})
        asym = {"conj": float(np.abs(conj - conj.transpose(2, 3, 0, 1)).max() / np.abs(conj).max())}
        for k, v in geo.items():
            asym[k] = float(np.nanmax(np.abs(v - v.transpose(2, 3, 0, 1))) / np.nanmax(np.abs(v)))
        rec["max_rel_asymmetry"] = asym
        if kn == "K0":
            pr = []
            for f, unitv in zip(probes, (1e4, 1e4, 1e5)):
                u = st.solve(f)
                Uc = np.column_stack([u[d::6] for d in range(3)])
                pr.append([float(Uc[tipset, 1].mean()) / unitv, float(Uc[tipset, 0].mean()) / unitv])
            doc["tipnodes_probe_K0_flap_edge_per_unit"] = pr
        doc["states"][kn] = rec
        stamp(f"{kn}: Maxwell asymmetry (max |C - C^T| / max |C|) " + ", ".join(f"{k} {v:.2e}" for k, v in asym.items()))
        t = len(rings) - 1
        stamp(f"{kn}: tip 3x3 conj (rows flap/edge/twist, cols F flap/F edge/M tors):\n" + np.array2string(conj[t, :, t, :], precision=4))
        del st
    doc["elapsed_s"] = time.time() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main()
