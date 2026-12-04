"""L5 two-way T2 cause (S2 S5 S6, user L10): the production rated loads split in a force channel and a moment channel, shell and BeamDyn.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l5tw_t2c_run.py <N> <out.json> --sonata <blade.dat>

Same shell, same coupling mesh, same production load and same ``bin_rows`` BeamDyn station rows as ``tools/l5tw_t2_run.py`` (``l7r_run`` ->
``l7a_run``, unmodified).  Per load realisation (wall-flow, min-norm) the nodal load ``f`` is split by ``tools/l5tw_t2c_core.split_loads``
into ``f_a`` (strip force at the BeamDyn reference axis, no moment), ``f_b`` (pure couple with the strip moment) and ``f_c`` (zero strip
resultants); the shell is solved for ``f``, ``f_a``, ``f_b``, ``f_c`` with one factorisation each of the rotating ``K + K_G + K_SP`` (rated)
and of the parked ``K``; BeamDyn (deck blade and SONATA blade, the T2 / T3 construction) gets the rows ``(F, M)``, ``(F, 0)``, ``(0, M)``
at the rated speed with scales 1 (geometrically nonlinear) and 0.01 (rescaled: linear), and parked with scale 0.01.  Twist reads per field:
production (skin weights, bending and tangent aware), plain equal-weight in-plane affine fit, LE-TE chord vector, tangent-def equal weight,
and the equal-weight rigid read per 0.5 m strip.  Output: one JSON for ``tools/l5tw_t2c_report.py``.
"""

from __future__ import annotations

import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t2c_core as K  # noqa: E402

REALISATIONS = ("wall_flow", "min_norm")
CHANNELS = ("full", "a", "b", "c")
BD_SCALES = {"rot": [1.0, 0.01], "parked": [0.01]}


class Factorized:
    """``solve_static`` of ``tools/run_s5_oneway`` with the MUMPS factorisation kept for several right-hand sides."""

    def __init__(self, asm, K_csr, free):
        from petsc4py import PETSc

        self.asm, self.free = asm, free
        coo = K_csr.tocoo()
        Kp = asm._coo_to_petsc(np.asarray(coo.row, dtype=np.int64), np.asarray(coo.col, dtype=np.int64), np.asarray(coo.data, dtype=np.float64))
        is_free = PETSc.IS().createGeneral(free.astype(PETSc.IntType), comm=asm.comm)
        self.K_red = Kp.createSubMatrix(is_free, is_free)
        self.ksp = PETSc.KSP().create(asm.comm)
        self.ksp.setOperators(self.K_red)
        self.ksp.setType("preonly")
        pc = self.ksp.getPC()
        pc.setType("lu")
        pc.setFactorSolverType("mumps")
        self.ksp.setFromOptions()
        self.PETSc = PETSc

    def solve(self, f):
        u_red = self.PETSc.Vec().createSeq(len(self.free), comm=self.asm.comm)
        f_red = self.PETSc.Vec().createSeq(len(self.free), comm=self.asm.comm)
        f_red.setArray(f[self.free])
        self.ksp.solve(f_red, u_red)
        u = np.zeros(self.asm.dofs_count)
        u[self.free] = u_red.getArray()
        return u


def parked_k(asm):
    from scipy.sparse import coo_matrix

    r, c, v = asm._rust.assemble_k()
    n = asm.dofs_count
    return coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(n, n)).tocsr()


def blade_table(path, kp_bd):
    """Torsion / bending stiffness of the blade file BeamDyn ran (station arc fraction -> span z), for the closed forms."""
    import twist_p1 as tp

    eta, Kk, _ = tp.parse_blade(path)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp_bd, axis=0), axis=1))])
    z = np.interp(eta, arc / arc[-1], kp_bd[:, 2])
    return {"eta": eta.tolist(), "z": z.tolist(), "GJ": Kk[:, 5, 5].tolist(), "EI_bd_x": Kk[:, 3, 3].tolist(), "EI_bd_y": Kk[:, 4, 4].tolist(),
            "K16": Kk[:, 0, 5].tolist(), "K26": Kk[:, 1, 5].tolist(), "K36": Kk[:, 2, 5].tolist(), "path": str(path)}


def main():
    if len(sys.argv) != 5 or sys.argv[3] != "--sonata":
        raise SystemExit(__doc__)
    n, out_path, sonata = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[4])
    sonata_text = sonata.read_text()
    sys.argv = [sys.argv[0], n]  # l7r_run pops the chord division
    import l7r_run as R  # noqa: PLC0415

    A = R.R
    c, tp = A.c, A.tp
    bp = c.bp
    import l5tw_t2_run as T2  # noqa: PLC0415
    from aeroelast.solvers.bem.section_contour import ring_section_rotation  # noqa: PLC0415

    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    mesh, props, asm = A.build_structure("base")
    from tests.support.v2_blade import mesh_identity  # noqa: PLC0415

    ident = mesh_identity(mesh)
    stamp(f"shell mesh {ident}")
    cfg, cmesh, viz, ep_avail = c.load_coupling()
    ep_use = c.restrict_props(props, cmesh)
    hub, omega = tp.HUB_RADIUS, bp.OMEGA
    assert abs(hub - float(cfg["bem"]["hub_radius"])) < 1e-9
    stamp(f"coupling mesh {len(cmesh.nodes)} nodes")
    K_rot, free = bp.rotating_keff(asm, mesh, omega, hub)
    K_par = parked_k(asm)
    stamp("K_eff and K assembled")
    solvers = {"rot": Factorized(asm, K_rot, free), "parked": Factorized(asm, K_par, free)}
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    X = np.asarray(mesh.coords_array, float)
    n_node, dpn = mesh.node_count, asm.dofs_per_node
    tip = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    r0_of_z = lambda z: bp.ref_axis_mesh(kp_bd, np.array([z]))[0]  # noqa: E731

    def to_dof(f3):
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::dpn] = f3[:, d]
        return f

    doc = {"N": int(n), "mesh": ident, "n_nodes": int(n_node), "rpm": bp.RPM_RATED, "hub_radius": hub, "omega_rad_s": omega,
           "kp_bd": kp_bd.tolist(), "realisations": {}, "sonata_blade": str(sonata), "sonata_blade_sha256": tp.sha256(sonata)}
    for tag, ep in (("wall_flow", ep_avail or ep_use), ("min_norm", None)):  # as l7a_run.main for the base variant
        prod = c.make_participant(cfg, cmesh, viz, ep)
        idx = c.coupling_index(prod, mesh)
        f_cpl, _ = c.mean_load(prod)
        f3 = c.to_full(f_cpl, idx, n_node)
        support = np.zeros(n_node, bool)
        support[idx] = True
        fa, fb, fc, info = K.split_loads(X, f3, support, r0_of_z)
        loads = {"full": f3, "a": fa, "b": fb, "c": fc}
        rows, F_rows, M_rows, z_rows = bp.bin_rows(X, f3, kp_bd)
        z_chk, F_chk, M_chk = K.bin_resultants(X, f3, r0_of_z)
        assert np.allclose(z_rows, z_chk) and np.allclose(F_rows, F_chk) and np.allclose(M_rows, M_chk)
        stamp(f"{tag}: load F = {f_cpl.sum(0)}, {len(rows)} strips, |f_a|/|f| {np.linalg.norm(fa) / np.linalg.norm(f3):.3f} "
              f"|f_b| {np.linalg.norm(fb) / np.linalg.norm(f3):.3f} |f_c| {np.linalg.norm(fc) / np.linalg.norm(f3):.3f}")
        weights = K.rigid_read_weights(X, r0_of_z, support)
        z_ring = c.ring_z(prod)
        rings = [np.asarray(r) for r in prod._strip_ring_indices]
        Xc = np.asarray(prod._ref_coords, float)
        skin_chord_dz = [K.chord_dz_over_chord(Xc[r]) for r in rings]
        real = {"load": {"F_total": f_cpl.sum(0).tolist(), "strips_z": z_rows.tolist(), "strips_F_mesh": F_rows.tolist(),
                         "strips_M_mesh": M_rows.tolist(), "split_info_equal": bool(np.allclose(info["M"], M_rows)),
                         "norm": {k: float(np.linalg.norm(v)) for k, v in loads.items()}},
                "strips": {"z": z_ring.tolist(), "r": np.asarray(prod._ref_r).tolist(), "chord_dz_over_chord": skin_chord_dz},
                "fields": {}, "W_half_fu_J": {}, "bd": {}}
        for state in ("rot", "parked"):
            u_dof = {ch: solvers[state].solve(to_dof(loads[ch])) for ch in CHANNELS}
            U = {ch: np.column_stack([u_dof[ch][d::dpn] for d in range(3)]) for ch in CHANNELS}
            stamp(f"{tag}/{state}: shell solved (4 right-hand sides)")
            sup_err = float(np.max(np.abs(U["full"] - U["a"] - U["b"] - U["c"])))
            fields = {"additivity_max_abs_m": sup_err}
            for ch in CHANNELS:
                Uc = U[ch][idx]
                reads = {
                    "production": c.production_twist(prod, Uc),
                    "plain_equal_affine": np.array([np.nan if (v := ring_section_rotation(Xc[r], Uc[r], np.array([0.0, 0.0, 1.0]))) is None else v
                                                for r in rings]),
                    "chord_le_te": np.array([np.nan if (v := K.chord_rotation(Xc[r], Uc[r])) is None else v for r in rings]),
                    "tangent_def_equal": c.tangent_twist(prod, Uc, c.strip_tangents(prod, Uc, True, None)),
                }
                zb, thb = K.rigid_read(weights, U[ch])
                fields[ch] = {"tip_flap_y_m": float(U[ch][tip, 1].mean()), "tip_edge_x_m": float(U[ch][tip, 0].mean()),
                              "reads_deg": {k: np.rad2deg(v).tolist() for k, v in reads.items()},
                              "rigid_bin": {"z": zb.tolist(), "deg": np.rad2deg(thb).tolist()}}
            real["fields"][state] = fields
            real["W_half_fu_J"][state] = {f"{i}|{j}": 0.5 * float(np.sum(loads[i] * U[j])) for i in CHANNELS for j in CHANNELS}
        # BeamDyn: deck and SONATA, same station rows; channels a (F, 0) and b (0, M) from the rows themselves
        rows_case = {"full": rows, "a": rows.copy(), "b": rows.copy()}
        rows_case["a"][:, 4:7] = 0.0
        rows_case["b"][:, 1:4] = 0.0
        tables = {}
        for state, om in (("rot", omega), ("parked", 0.0)):
            real["bd"][state] = {}
            for ch in ("full", "a", "b"):
                real["bd"][state][ch] = {}
                for blade in ("deck", "sonata"):
                    work = Path(tempfile.gettempdir()) / f"bd_{out_path.stem}_{tag}_{state}_{ch}_{blade}"  # TMPDIR of the job
                    work.mkdir(parents=True, exist_ok=True)
                    if blade == "deck":
                        bd, hashes = bp.run_beamdyn(work, rows_case[ch], hub, BD_SCALES[state], om)
                    else:
                        bd, hashes = T2.run_beamdyn_sonata(bp, work, rows_case[ch], hub, BD_SCALES[state], om, sonata_text)
                    real["bd"][state][ch][blade] = {"z": np.asarray(bd["z"]).tolist(), **{
                        f"s{s:g}": {"u": np.asarray(bd[s]["u"]).tolist(), "twist_deg": np.rad2deg(np.asarray(bd[s]["twist"])).tolist()}
                        for s in BD_SCALES[state]}}
                    if blade not in tables:
                        tables[blade] = blade_table(work / "noload" / "IEA-15-240-RWT_BeamDyn_blade.dat", kp_bd)
            stamp(f"{tag}/{state}: beamdyn done")
        real["bd_tables"] = tables
        real["rows_beamdyn_frame_first3"] = rows[:3].tolist()
        doc["realisations"][tag] = real
    doc["elapsed_s"] = time.time() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main()
