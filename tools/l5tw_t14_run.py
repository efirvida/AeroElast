"""L5 two-way T14: split of the r/R 0.6 linear-structure twist gap (coned N20/N30, T5f mean loads, rigid-slab and production reads).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD IEA15_DECK_DIR=<deck> V2_BLADE_CHORD_DIVISIONS=<N> python -u tools/l5tw_t14_run.py \
        --means <nNN_means.npz> --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work <dir outside the repo> --out logs/l5_twoway/t14/run_nNN.json

Read ``tools/l5tw_t14_core.py`` first (the wrench groups).  Everything is linear: BeamDyn at load scale 0.01 rescaled (the T5f ``lin`` reading), the shell
K_eff = K + K_G + K_SP of the T5f cross-application, the same coned structure (``cone_mesh`` -4, root coned 4 deg in BeamDyn), the same strip binning of the mean nodal
field of the coned run.  Per model, the load-induced twist at r/R 0.6 under each wrench group; BeamDyn variants of the SONATA 6x6; tip-load experiments that expose the
local torsional stiffness and the twist couplings of each model.  No per-window field is read or written.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ.setdefault("V2_BLADE_CHORD_DIVISIONS", "20")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t14_core as K14  # noqa: E402

CONE = -4.0
HUB = K14.R_HUB
OMEGA = 7.56 * 2.0 * np.pi / 60.0
FRACS = (0.4, 0.5, 0.6, 0.7, 0.8, 0.95)
TIP_LOADS = {"Mz": (np.zeros(3), np.array([0, 0, 3.0e4])), "Mx": (np.zeros(3), np.array([3.0e5, 0, 0.0])), "My": (np.zeros(3), np.array([0, 3.0e5, 0.0])),
             "Fx": (np.array([2.0e4, 0, 0.0]), np.zeros(3)), "Fy": (np.array([0, 2.0e4, 0.0]), np.zeros(3))}  # N, N m in the mesh/blade frame at the reference-axis point of z = TIP_Z
TIP_Z = 100.0  # m; outboard of every station read (<= 0.8 R); the SONATA tip station has K66 = 7e4 N m^2, so a load at z = 117 does not converge in BeamDyn


def stamp_factory(t0):
    return lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)


def at_fracs(z, twist_deg) -> dict[str, float]:
    return K14.at_fracs(z, twist_deg, FRACS)


# ---------------------------------------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--means", type=Path, required=True)
    ap.add_argument("--sonata", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--chord-divisions", type=float, default=20.0)
    ap.add_argument("--bd-only", action="store_true", help="BeamDyn stage only, strips binned from the coupling nodes of the means file (prototype: strip z differs from the mesh strips)")
    ap.add_argument("--no-tip", action="store_true", help="skip the tip-load experiments")
    a = ap.parse_args(argv)
    t0 = time.time()
    stamp = stamp_factory(t0)
    logging.getLogger().setLevel(logging.WARNING)

    import l5_oneway_bd_parity as bp
    import l5tw_t2_run as T2
    import l5tw_t5d_cross as X5
    import l5tw_t5d_defs as D
    import l7c_cone_beamdyn as L7C
    import twist_p1 as tp

    sonata_text = a.sonata.read_text()
    mz = np.load(a.means)
    Xv, Fv = mz["X"], mz["F"]
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    MB = tp.MESH_TO_BD
    doc: dict = {"config": {"cone_deg": CONE, "means": str(a.means), "sonata": str(a.sonata), "chord_divisions": a.chord_divisions, "bd_only": a.bd_only,
                            "fracs": list(FRACS), "z_fracs": {str(x): K14.z_at(x) for x in FRACS}, "tip_loads": {k: [v[0].tolist(), v[1].tolist()] for k, v in TIP_LOADS.items()}, "tip_z": TIP_Z}}

    def save(tag):
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc) + "\n")
        stamp(f"saved after {tag}")

    # ---- mesh (full coned mesh unless --bd-only), loads in the blade frame --------------------------------------------
    if a.bd_only:
        Xc, support = Xv, np.arange(len(Xv))
        f_rotor = Fv
        mesh = asm = prod = idx = None
    else:
        from aeroelast.cli.run_bem_fsi import _build_mesh
        from scipy.spatial import cKDTree
        import l7a_common as c

        mesh, asm = build_shell(CONE, a.chord_divisions)
        Xc = np.asarray(mesh.coords_array, float)
        cfg = bp.production_cfg()
        cfg["bem"]["cone_structure"] = True
        cfg["mesh"]["generator"]["params"]["chord_divisions"] = int(a.chord_divisions)  # the one-way yaml is N20; the coupling mesh must be the shell mesh of this run
        cmesh, viz, _ep = _build_mesh(cfg, bp.FLUID_YAML)
        prod = c.make_participant(cfg, cmesh, viz, None)
        idx = c.coupling_index(prod, mesh)
        dist, j = cKDTree(Xc).query(Xv)
        if dist.max() > 1e-6 or len(np.unique(j)) != len(Xv):
            raise RuntimeError(f"run mesh is not the coned shell mesh: max distance {dist.max():.2e}")
        f_rotor = np.zeros((mesh.node_count, 3))
        f_rotor[j] = Fv
        support = np.flatnonzero(np.linalg.norm(f_rotor, axis=1) > 0.0)
        stamp(f"coned shell {mesh.node_count} nodes, coupling {len(idx)}, loaded nodes {len(support)}")
    Xb = C.to_blade_frame_points(Xc, CONE, (0.0, 0.0, -HUB))
    if a.bd_only:
        f_blade = C.to_blade_frame_vectors(f_rotor, CONE)
    else:
        f_blade = C.to_blade_frame_vectors(f_rotor, CONE)
    rows, F_all, M_all, z_all = bp.bin_rows(Xb, f_blade, kp_bd)
    eta = rows[:, 0]
    def ref_axis(z):
        return bp.ref_axis_mesh(kp_bd, z)

    r_all = ref_axis(z_all)
    r_root = ref_axis(0.0)[0]
    z_mid = 0.5 * (np.concatenate([[0.0], z_all[:-1]]) + z_all)
    groups = K14.wrench_groups(r_all, F_all, M_all, K14.axis_tangent(ref_axis, z_mid), r_root)
    chk = sum(groups.values())
    wr = np.hstack([F_all, M_all])
    doc["strips"] = {"n": int(len(z_all)), "z": z_all.tolist(), "sum_groups_max_abs_err": float(np.abs(chk - wr).max()),
                     "applied_root_flap_moment_MNm": L7C.applied_root_moment(rows, kp_bd) / 1e6,
                     "resultants_at_06R": {str(x): K14.section_resultants(ref_axis, z_all, F_all, M_all, K14.z_at(x)) for x in (0.4, 0.5, 0.6, 0.7)},
                     "group_norms": {k: float(np.linalg.norm(v)) for k, v in groups.items()}, "wrench_norm": float(np.linalg.norm(wr))}
    stamp(f"strips {len(z_all)}, groups sum error {doc['strips']['sum_groups_max_abs_err']:.2e}")

    def rows_of(g6):
        r = np.zeros_like(rows)
        r[:, 0] = eta
        r[:, 1:4] = g6[:, 0:3] @ MB.T
        r[:, 4:7] = g6[:, 3:6] @ MB.T
        return r

    # ---- BeamDyn ---------------------------------------------------------------------------------------------------------
    a.work.mkdir(parents=True, exist_ok=True)
    doc["bd"] = {"variants": {}, "groups": {}, "tip": {}}
    _sonata_head, eta_k, K_s, M_s = K14.parse_blade(sonata_text)
    doc["sonata"] = {"eta": eta_k.tolist(), "z": (eta_k * 117.0).tolist(), "k66": K_s[:, 5, 5].tolist(), **{k: v.tolist() for k, v in K14.sonata_offsets(K_s).items()},
                     "max_abs_twist_bend_coupling": [float(np.abs(K_s[:, 2:5, 5]).max()), float(np.abs(K_s[:, 5, 2:5]).max())]}

    def bd_case(tag, text, load_rows, scale=0.01):
        base = X5.bd_run(bp, tp, L7C, T2, a.work, f"{tag}_noload", 4.0, None, text)
        if load_rows is None:
            return base, base
        r = load_rows.copy()
        r[:, 1:] *= scale
        res = X5.bd_run(bp, tp, L7C, T2, a.work, f"{tag}_x{scale:g}", 4.0, L7C.rows_to_driver(r, 4.0), text)
        return base, X5.bd_total(base, res, scale)

    def bd_record(base, tot):
        inc = tot["twist_deg"] - base["twist_deg"]
        return {"base": at_fracs(base["z"], base["twist_deg"]), "total": at_fracs(tot["z"], tot["twist_deg"]), "inc": at_fracs(tot["z"], inc),
                "tip_flap": float(C.extrapolate_to(tot["z"], tot["td"][:, 0], 117.0)), "z": tot["z"].tolist(), "inc_twist_deg": inc.tolist()}

    texts = {"full": sonata_text,
             "no_twist_coupling": K14.modify_blade(sonata_text, K14.zero_twist_coupling),
             "no_shear_twist": K14.modify_blade(sonata_text, K14.zero_shear_twist),
             "no_ext_bend": K14.modify_blade(sonata_text, K14.zero_ext_bend),
             "diag_only": K14.modify_blade(sonata_text, K14.diag_only),
             "no_mass_offsets": K14.modify_blade(sonata_text, K14.zero_mass_offsets)}
    full_rows = rows_of(wr)
    for name, text in texts.items():
        base, tot = bd_case(f"v_{name}", text, full_rows)
        doc["bd"]["variants"][name] = bd_record(base, tot)
        stamp(f"BD {name}: base 0.6R {doc['bd']['variants'][name]['base']['0.6']:+.4f} inc {doc['bd']['variants'][name]['inc']['0.6']:+.4f}")
    for g in K14.GROUPS:
        base, tot = bd_case(f"g_{g}", sonata_text, rows_of(groups[g]))
        doc["bd"]["groups"][g] = bd_record(base, tot)
        stamp(f"BD group {g}: inc 0.6R {doc['bd']['groups'][g]['inc']['0.6']:+.4f}")
    # a group x variant matrix
    doc["bd"]["group_variants"] = {}
    for vname in ("no_shear_twist", "no_mass_offsets"):
        for g in K14.GROUPS:
            base, tot = bd_case(f"gv_{vname}_{g}", texts[vname], rows_of(groups[g]))
            doc["bd"]["group_variants"][f"{vname}/{g}"] = bd_record(base, tot)
    tip_eta = float(np.interp(TIP_Z, kp_bd[:, 2], np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp_bd, axis=0), axis=1))]) / np.linalg.norm(np.diff(kp_bd, axis=0), axis=1).sum()))
    if not a.no_tip:
        for name, (Fv_t, Mv_t) in TIP_LOADS.items():
            r = np.array([[tip_eta, *(Fv_t @ MB.T), *(Mv_t @ MB.T)]])
            base, tot = bd_case(f"tip_{name}", sonata_text, r, scale=1.0)
            doc["bd"]["tip"][name] = bd_record(base, tot)
    save("bd")
    if a.bd_only:
        doc["elapsed_s"] = time.time() - t0
        save("bd-only")
        return 0

    # ---- shell -----------------------------------------------------------------------------------------------------------
    from run_s5_oneway import solve_static  # noqa: PLC0415

    R_cone = C.cone_rotation(CONE)
    K, free, f_cf = X5.rotating_system(asm, mesh, bp)
    dpn = asm.dofs_per_node
    stamp("shell K_eff assembled")

    def dof(f3_rotor):
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::dpn] = f3_rotor[:, d]
        return f

    def solve(f3_rotor, extra=None):
        f = dof(f3_rotor) + (extra if extra is not None else 0.0)
        u = solve_static(asm, K, free, f)
        return np.column_stack([u[d::dpn] for d in range(3)])

    sup = np.zeros(len(Xb), bool)
    sup[idx] = True
    zr_ring = np.array([float(prod._ref_coords[np.asarray(rg), 2].mean()) for rg in prod._strip_ring_indices])

    def read(Ur):
        Ub = Ur @ R_cone  # rotor-frame displacement -> blade-frame components
        pr = D.ours_profiles(Xb[sup], Ub[sup], kp_bd)
        th = np.full(len(zr_ring), np.nan)
        for k, ring in enumerate(prod._strip_ring_indices):
            v = prod._section_rotation(Ur[idx], np.asarray(ring))
            th[k] = np.nan if v is None else np.degrees(v)
        ok = ~np.isnan(th)
        rec = {"slab_z": np.round(pr["z"], 4).tolist(), "slab_deg": pr["rot_deg"].tolist(), "slab": at_fracs(pr["z"], pr["rot_deg"]),
               "prod_z": zr_ring[ok].tolist(), "prod_deg": th[ok].tolist(), "prod": at_fracs(zr_ring[ok], th[ok]),
               "tip_flap": float(C.extrapolate_to(pr["z"], pr["flap"], 117.0))}
        return rec

    doc["shell"] = {"groups": {}, "tip": {}}
    u0 = solve(np.zeros_like(f_rotor), f_cf)
    doc["shell"]["base"] = read(u0)
    stamp(f"shell base twist 0.6R slab {doc['shell']['base']['slab']['0.6']:+.4f} prod {doc['shell']['base']['prod']['0.6']:+.4f}")

    # nodal realisation of each group, strip by strip (loaded nodes of the strip; the strip's own binning of bin_rows)
    k_strip = np.floor(Xb[:, 2] / bp.STRIP_M).astype(int)
    loaded = np.zeros(len(Xb), bool)
    loaded[support] = True
    bins = [b for b in np.unique(k_strip) if np.any(f_blade[k_strip == b])]
    assert len(bins) == len(z_all)
    f_group = {g: np.zeros_like(f_blade) for g in K14.GROUPS}
    for i, b in enumerate(bins):
        m = np.flatnonzero((k_strip == b) & loaded)
        r0 = bp.ref_axis_mesh(kp_bd, z_all[i])[0]
        for g in K14.GROUPS:
            f_group[g][m] += K14.distribute_wrench(Xb[m], r0, groups[g][i, :3], groups[g][i, 3:])
    f_intro = f_blade - sum(f_group.values())
    doc["shell"]["intro_force_norm_rel"] = float(np.linalg.norm(f_intro) / np.linalg.norm(f_blade))
    # the production field has zero net wrench left per strip beyond its own minimum-norm realisation
    resid = 0.0
    for i, b in enumerate(bins):
        m = (k_strip == b)
        r0 = bp.ref_axis_mesh(kp_bd, z_all[i])[0]
        w = np.concatenate([f_intro[m].sum(0), np.cross(Xb[m] - r0, f_intro[m]).sum(0)])
        resid = max(resid, float(np.abs(w).max() / (np.abs(wr[i]).max() + 1e-30)))
    doc["shell"]["intro_net_wrench_rel_max"] = resid
    stamp(f"intro load norm {doc['shell']['intro_force_norm_rel']:.3f} of the field; net wrench per strip {resid:.2e}")

    def to_rotor(fb):
        return fb @ R_cone.T

    for g in (*K14.GROUPS, "intro"):
        fb = f_intro if g == "intro" else f_group[g]
        Ur = solve(to_rotor(fb))
        doc["shell"]["groups"][g] = read(Ur)
        stamp(f"shell group {g}: twist 0.6R slab {doc['shell']['groups'][g]['slab']['0.6']:+.4f} prod {doc['shell']['groups'][g]['prod']['0.6']:+.4f}")
    save("shell groups")

    if not a.no_tip:
        tipn = np.flatnonzero(loaded & (np.abs(Xb[:, 2] - TIP_Z) <= 0.5))
        r0t = bp.ref_axis_mesh(kp_bd, float(Xb[tipn, 2].mean()))[0]
        for name, (Fv_t, Mv_t) in TIP_LOADS.items():
            f3 = np.zeros_like(f_blade)
            f3[tipn] = K14.distribute_wrench(Xb[tipn], r0t, Fv_t, Mv_t)
            doc["shell"]["tip"][name] = read(solve(to_rotor(f3)))
        doc["shell"]["tip_nodes"] = int(len(tipn))
        save("shell tip")

    # ---- BeamDyn with the shell's torsional stiffness (K66 <- shell equivalent GJ), the (a) closure ----------------------
    if not a.no_tip:
        T0 = float(TIP_LOADS["Mz"][1][2])
        zs, th = np.array(doc["shell"]["tip"]["Mz"]["slab_z"]), np.array(doc["shell"]["tip"]["Mz"]["slab_deg"])
        zk = eta_k * 117.0
        gj_sh = np.array([K14.torsion_stiffness(zs, th - th[0], T0, float(np.clip(z, zs[0] + 2.5, zs[-1] - 6.0)), 2.5) for z in zk])
        fac = gj_sh / K_s[:, 5, 5]
        doc["gj"] = {"z": zk.tolist(), "gj_shell": gj_sh.tolist(), "k66": K_s[:, 5, 5].tolist(), "factor": fac.tolist()}
        text_gj = K14.modify_blade(sonata_text, K14.scale_torsion(zk, zk, fac))
        for tag, rws in (("full", full_rows), ("torque", rows_of(groups["torque"]))):
            base, tot = bd_case(f"gj_{tag}", text_gj, rws)
            doc["bd"]["variants"][f"k66_shell/{tag}"] = bd_record(base, tot)
        base, tot = bd_case("gj_tip_Mz", text_gj, np.array([[tip_eta, *(np.zeros(3) @ MB.T), *(TIP_LOADS["Mz"][1] @ MB.T)]]), scale=1.0)
        doc["bd"]["variants"]["k66_shell/tip_Mz"] = bd_record(base, tot)
        save("gj closure")

    doc["elapsed_s"] = time.time() - t0
    save("all")
    return 0


def build_shell(cone_deg: float, chord_divisions: float):
    """``(mesh, asm)`` of the gmsh mid-surface blade at ``chord_divisions`` (a COPY coned about the hub, fibre span direction rotated)."""
    import copy

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh.cone import cone_directions, cone_mesh
    from aeroelast.elements import ElementFamily
    from tests.support.v2_blade import build_v2_blade

    mesh, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=float(chord_divisions))
    span = (0.0, 0.0, 1.0)
    if cone_deg != 0.0:
        mesh = copy.deepcopy(mesh)
        cone_mesh(mesh, cone_deg, (0.0, 0.0, -HUB))
        span = tuple(float(v) for v in cone_directions(cone_deg, span)[0])
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": span, "properties": props}}
    return mesh, MeshAssembler(mesh, model)


if __name__ == "__main__":
    sys.exit(main())
