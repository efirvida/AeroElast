"""L5 two-way T52 H-E1b: mechanism of the structural share of the tip-edge gap (tip probes, rated-load split, sign-convention 2 x 2), shell vs BeamDyn on ONE mesh.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD IEA15_DECK_DIR=<deck> python -u tools/l5tw_t52_probe.py --run-case-solid <run>/case/solid.yaml \
        --means logs/l5_twoway/t51/means.npz --l106-loads logs/l3v2/p7k66/loads_pm4.npz --cross logs/l5_twoway/t52/cross_t51.json \
        --sonata logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat --work $SCRATCH/l5_twoway/t52/bd --out logs/l5_twoway/t52/probe.json

The reading, the gates and the prediction rule are written in ``logs/l5_twoway/t52/README.md`` section 2 BEFORE this tool ran.  Built on the T5f cross-application pieces
(``l5tw_t5f_cross.build_shell_from_run_case``, ``l5tw_t5d_cross.rotating_system / bd_run``, ``l5tw_t5d_defs.ours_profiles``): coned shell, K_eff = K + K_G + K_SP rotating, BeamDyn root coned 4 deg.
The helpers at the top are pure (tested in ``tools/tests/test_l5tw_t52_probe.py``); the run itself is checked by its printed gates.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import types
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5d_core as C  # noqa: E402

CONE = -4.0
UP = 4.0
Z_TIP = 117.0
TOL_PREDICTION = 0.30  # pre-set, README 2.2
MESH_TO_BD = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])  # twist_p1.MESH_TO_BD: bd = mesh @ M^T, mesh = bd @ M


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def split_components(f_blade) -> dict:
    """Blade-frame nodal forces (rows, mesh components) split by direction: flap = BD x = mesh y, edge = BD y = mesh -x (column 0), axial = z."""
    f = np.asarray(f_blade, float)
    out = {}
    for name, col in (("flap", 1), ("edge", 0), ("axial", 2)):
        g = np.zeros_like(f)
        g[:, col] = f[:, col]
        out[name] = g
    return out


def tip_force_mesh(flap_N: float, edge_N: float) -> np.ndarray:
    """A BeamDyn-frame tip force (flap along BD x, edge along BD y) as blade-frame mesh components."""
    return np.array([flap_N, edge_N, 0.0]) @ MESH_TO_BD


def bd_tip_row(flap_N: float, edge_N: float) -> np.ndarray:
    """One BeamDyn point-load row ``(eta, F, M)`` at the tip (eta = 1), BD frame, no moment (``l7k_bd`` probe convention)."""
    return np.array([[1.0, flap_N, edge_N, 0.0, 0.0, 0.0, 0.0]])


def compliance(response_m: float, force_N: float) -> float:
    return response_m / force_N


def ratio(shell: float, bd: float) -> float:
    return shell / bd


def excess_pct(shell: float, bd: float) -> float:
    """shell / BeamDyn - 1 in percent (sign-free for same-direction responses)."""
    return (shell / bd - 1.0) * 100.0


def reciprocity_defect(c_ab: float, c_ba: float) -> float:
    return abs(c_ab - c_ba) / abs(c_ab)


def predict_linear_share(r_ee: float, r_ef: float, E_e: float, E_f: float) -> float:
    """Predicted shell-minus-BeamDyn-lin tip edge from the two compliance ratios and BeamDyn's edge response to the edge / flap load components: (r_ee - 1) E_e + (r_ef - 1) E_f."""
    return (r_ee - 1.0) * E_e + (r_ef - 1.0) * E_f


def prediction_reading(pred: float, meas: float, tol: float = TOL_PREDICTION) -> str:
    return "within" if abs(pred - meas) <= tol * abs(meas) else "outside"


def superposition_defect(parts, whole: float) -> float:
    return abs(float(np.sum(parts)) - whole) / abs(whole)


def main_effects(cells: dict) -> dict:
    """2 x 2 factorial on ``cells[(load, bd)]`` with load in {L106, T51} and bd in {deck, sonata}: the mean single-factor moves, adding up to (T51, sonata) - (L106, deck)."""
    c = cells
    e_bd = 0.5 * ((c[("L106", "sonata")] - c[("L106", "deck")]) + (c[("T51", "sonata")] - c[("T51", "deck")]))
    e_load = 0.5 * ((c[("T51", "deck")] - c[("L106", "deck")]) + (c[("T51", "sonata")] - c[("L106", "sonata")]))
    diff = c[("T51", "sonata")] - c[("L106", "deck")]
    explains = [n for n, e in (("bd_model", e_bd), ("load", e_load)) if e * diff > 0 and abs(e) >= 0.5 * abs(diff)]
    return {"bd_model": e_bd, "load": e_load, "difference": diff, "explains": explains}


# ------------------------------------------------------------------------------------------------------------
# the run
# ------------------------------------------------------------------------------------------------------------
def _gate(doc: dict, name: str, value: float, limit: float, note: str = "") -> None:
    ok = bool(value <= limit)
    doc.setdefault("gates", {})[name] = {"value": float(value), "limit": float(limit), "pass": ok, "note": note}
    print(f"GATE {name}: {value:.3e} (limit {limit:.3e}) {'PASS' if ok else 'FAIL'} {note}", flush=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run-case-solid", type=Path, required=True)
    ap.add_argument("--means", type=Path, required=True, help="T51 means.npz (X, F)")
    ap.add_argument("--l106-loads", type=Path, default=None, help="logs/l3v2/p7k66/loads_pm4.npz (X, f_prod): the L106 rigid-BEM rated load of L110")
    ap.add_argument("--cross", type=Path, required=True, help="H-E1a cross_t51.json (consistency gate on the shell total)")
    ap.add_argument("--sonata", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--probe-n", type=float, default=1000.0)
    ap.add_argument("--of-run", type=Path, default=None, help="OpenFAST run.out (with Mm): AeroDyn loads and root reactions for H-E1a-root (README 2.5)")
    a = ap.parse_args(argv)
    t0 = time.time()

    def stamp(m):
        print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)

    import logging

    logging.getLogger().setLevel(logging.WARNING)
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t5d_defs as D
    import l5tw_t5f_cross as F5
    import l7a_common as c
    import l7c_cone_beamdyn as L7C
    import l7k_shell as L7K
    import twist_p1 as tp
    from aeroelast.cli.run_bem_fsi import _build_mesh
    from run_s5_oneway import solve_static
    from scipy.spatial import cKDTree

    HUB = X5.HUB
    R = C.cone_rotation(CONE)
    sonata_text = a.sonata.read_text()
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    doc: dict = {"config": {"run_case_solid": str(a.run_case_solid), "means": str(a.means), "l106": str(a.l106_loads), "sonata": str(a.sonata), "deck_dir": str(bp.DECK_DIR),
                            "coned": CONE, "probe_N": a.probe_n, "omega_rad_s": X5.OMEGA, "hub_radius": HUB}}

    # ---- shell, participant, coupling nodes (the T5f construction) -------------------------------------------------
    mesh, asm, info = F5.build_shell_from_run_case(a.run_case_solid, CONE)
    doc["config"]["shell_mesh"] = info
    stamp(f"shell mesh {info['describe']} -> nodes={info['nodes']} elements={info['elements']}")
    Xc = np.asarray(mesh.coords_array, float)
    Xb = C.to_blade_frame_points(Xc, CONE, (0.0, 0.0, -HUB))
    cfg = bp.production_cfg()
    cfg["bem"]["cone_structure"] = True
    import yaml

    run_fluid = yaml.safe_load((a.run_case_solid.parent / "fluid.yaml").read_text())
    cfg["mesh"]["generator"]["params"] = run_fluid["mesh"]["generator"]["params"]
    cmesh, viz, _ep = _build_mesh(cfg, bp.FLUID_YAML)
    prod = c.make_participant(cfg, cmesh, viz, None)
    idx = c.coupling_index(prod, mesh)
    sup = np.zeros(mesh.node_count, bool)
    sup[idx] = True
    n_full = mesh.node_count
    tree = cKDTree(Xc)

    def map_loads(path: Path, key: str, tag: str):
        """Nodal loads of ``path`` on the run-case mesh.  Guard (README 2.4): every node that CARRIES a load matches a distinct mesh node within 1e-6 m (unloaded nodes may sit elsewhere:
        the L106 mesh of T66 differs from the run-case mesh on 5394 web / interior nodes, all unloaded); the resultant must survive the mapping."""
        z = np.load(path)
        dist, j = tree.query(z["X"])
        loaded = np.linalg.norm(z[key], axis=1) > 0.0
        info_g = {"file_nodes": int(len(z["X"])), "loaded_nodes": int(loaded.sum()), "max_distance_loaded_m": float(dist[loaded].max()), "unique_loaded": int(len(np.unique(j[loaded]))),
                  "unloaded_nodes_off_mesh": int(((dist > 1e-6) & ~loaded).sum()), "max_distance_all_m": float(dist.max())}
        doc.setdefault("load_guards", {})[tag] = info_g
        stamp(f"load guard {tag}: {info_g}")
        if dist[loaded].max() > 1e-6 or len(np.unique(j[loaded])) != int(loaded.sum()):
            return None
        f = np.zeros((n_full, 3))
        f[j[loaded]] = z[key][loaded]
        info_g["resultant_file_N"], info_g["resultant_mapped_N"] = z[key].sum(0).tolist(), f.sum(0).tolist()
        return f

    loads = {"T51": map_loads(a.means, "F", "T51")}
    if loads["T51"] is None:
        raise SystemExit("T51 means do not map on the run-case mesh (guard failed)")
    if a.l106_loads is not None:
        f106 = map_loads(a.l106_loads, "f_prod", "L106")
        if f106 is not None:
            loads["L106"] = f106
    doc["loads_resultant_N"] = {k: v.sum(0).tolist() for k, v in loads.items()}

    # ---- shell operator ---------------------------------------------------------------------------------------------
    K, free, f_cf = X5.rotating_system(asm, mesh, bp)
    dpn = asm.dofs_per_node
    stamp("K_eff assembled")

    def dof(f3):
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::dpn] = f3[:, d]
        return f

    def shell_solve(f3_rotor, with_cf=False):
        f = dof(f3_rotor) + (f_cf if with_cf else 0.0)
        u = solve_static(asm, K, free, f)
        return np.column_stack([u[d::dpn] for d in range(3)])  # rotor-frame displacement

    def shell_read(Ur):
        Ub = C.to_blade_frame_vectors(Ur, CONE)
        pr = D.ours_profiles(Xb[sup], Ub[sup], kp_bd)
        tipn = D.tip_node_means(Xb, Ub)
        return {"axis_flap": C.extrapolate_to(pr["z"], pr["flap"], Z_TIP), "axis_edge": C.extrapolate_to(pr["z"], pr["edge"], Z_TIP), "tipnode_flap": tipn["flap"], "tipnode_edge": tipn["edge"]}

    U0 = shell_solve(np.zeros((n_full, 3)), with_cf=True)
    sh_noload = shell_read(U0)
    stamp(f"shell no-load (centrifugal) axis edge {sh_noload['axis_edge']:+.5f}")

    def blade_to_rotor(fb):
        return fb @ R.T

    # ---- BeamDyn runners (SONATA and stock deck) --------------------------------------------------------------------
    a.work.mkdir(parents=True, exist_ok=True)
    import l5tw_t2_run as T2

    shims = {"sonata": (T2, sonata_text), "deck": (types.SimpleNamespace(_SonataDeck=lambda dmr, text: dmr), None)}  # stock deck blade: the stand-in returns the plain deck writer
    base = {m: X5.bd_run(bp, tp, L7C, shims[m][0], a.work, f"{m}_noload", UP, None, shims[m][1]) for m in shims}

    def bd_read(model, res, s):
        """Increment over the no-load state at full load: ``(loaded - base) / s``; axis read at z 117 and the last BeamDyn node."""
        td = (res["td"] - base[model]["td"]) / s
        z = base[model]["z"]
        return {"axis_flap": C.extrapolate_to(z, td[:, 0], Z_TIP), "axis_edge": C.extrapolate_to(z, td[:, 1], Z_TIP), "tipnode_flap": float(td[-1, 0]), "tipnode_edge": float(td[-1, 1])}

    def bd_case(model, name, rows, s):
        r = np.array(rows, float).copy()
        r[:, 1:] *= s
        res = X5.bd_run(bp, tp, L7C, shims[model][0], a.work, f"{model}_{name}_x{s:g}", UP, L7C.rows_to_driver(r, UP), shims[model][1])
        return bd_read(model, res, s)

    def rows_of(f3_rotor):
        return bp.bin_rows(Xb, C.to_blade_frame_vectors(f3_rotor, CONE), kp_bd)[0]

    def bd_noload_total(model):
        td, z = base[model]["td"], base[model]["z"]
        return {"axis_flap": C.extrapolate_to(z, td[:, 0], Z_TIP), "axis_edge": C.extrapolate_to(z, td[:, 1], Z_TIP), "tipnode_flap": float(td[-1, 0]), "tipnode_edge": float(td[-1, 1])}

    bd0 = {m: bd_noload_total(m) for m in base}
    doc["noload_total"] = {"shell": sh_noload, **bd0}

    # ---- the 2 x 2 table: loads x BeamDyn model, lin / nl, two reads -------------------------------------------------
    doc["totals"] = {}
    for lab, f3 in loads.items():
        rows = rows_of(f3)
        Uinc = shell_solve(f3)
        inc = shell_read(Uinc)
        tot = shell_read(U0 + Uinc)
        entry = {"shell_increment": inc, "shell_total": tot}
        for m in base:
            for kind, s in (("lin", 0.01), ("nl", 1.0)):
                bi = bd_case(m, f"{lab}_{kind}", rows, s)
                entry[f"{m}_{kind}_increment"] = bi
                entry[f"{m}_{kind}_total"] = {k: bi[k] + bd0[m][k] for k in bi}
        doc["totals"][lab] = entry
        stamp(f"{lab}: shell total axis edge {tot['axis_edge']:+.5f}; sonata lin {entry['sonata_lin_total']['axis_edge']:+.5f} nl {entry['sonata_nl_total']['axis_edge']:+.5f}; "
              f"deck lin {entry['deck_lin_total']['axis_edge']:+.5f} nl {entry['deck_nl_total']['axis_edge']:+.5f}")
    cells = {}
    for kind in ("lin", "nl"):
        for rd in ("axis", "tipnode"):
            cells[f"{kind}_{rd}"] = {f"{lab}|{m}": excess_pct(e["shell_total"][f"{rd}_edge"], e[f"{m}_{kind}_total"][f"{rd}_edge"]) for lab, e in doc["totals"].items() for m in ("deck", "sonata")}
    doc["table_2x2_excess_pct"] = cells
    doc["main_effects"] = {}
    if "L106" in loads:
        for key, tab in cells.items():
            doc["main_effects"][key] = main_effects({tuple(k.split("|")): v for k, v in tab.items()})

    # ---- tip probes ---------------------------------------------------------------------------------------------------
    tipset = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    z_tip = float(Xb[tipset, 2].mean())
    r0 = bp.ref_axis_mesh(kp_bd, z_tip)[0]
    off = Xb[tipset] - r0
    doc["probe_point"] = {"z_tip": z_tip, "r0": r0.tolist(), "tip_nodes": int(len(tipset))}
    probes = {}
    for name, (fl, ed) in {"flap": (a.probe_n, 0.0), "edge": (0.0, a.probe_n)}.items():
        fb = np.zeros((n_full, 3))
        fb[tipset] = L7K.min_norm(off, tip_force_mesh(fl, ed), np.zeros(3))
        res = {"shell": shell_read(shell_solve(blade_to_rotor(fb)))}
        for m in base:
            r = bd_case(m, f"probe_{name}", bd_tip_row(fl, ed), 1.0)
            res[m] = r
        probes[name] = res
    doc["probes_increment_m"] = probes
    comp = {}
    for model in ("sonata", "deck", "shell"):
        comp[model] = {"C_flap_flap": compliance(probes["flap"][model]["axis_flap"], a.probe_n), "C_edge_flap": compliance(probes["flap"][model]["axis_edge"], a.probe_n),
                       "C_flap_edge": compliance(probes["edge"][model]["axis_flap"], a.probe_n), "C_edge_edge": compliance(probes["edge"][model]["axis_edge"], a.probe_n)}
    doc["compliance_m_per_N"] = comp
    ratios = {}
    for model in ("sonata", "deck"):
        ratios[model] = {"r_ee": ratio(comp["shell"]["C_edge_edge"], comp[model]["C_edge_edge"]), "r_ef": ratio(comp["shell"]["C_edge_flap"], comp[model]["C_edge_flap"]),
                         "r_ff": ratio(comp["shell"]["C_flap_flap"], comp[model]["C_flap_flap"]), "r_fe": ratio(comp["shell"]["C_flap_edge"], comp[model]["C_flap_edge"])}
    doc["ratios_shell_over_bd"] = ratios
    _gate(doc, "shell_reciprocity", reciprocity_defect(comp["shell"]["C_edge_flap"], comp["shell"]["C_flap_edge"]), 1e-6, "|C_ef - C_fe| / |C_ef|, shell K_eff symmetric")
    doc["bd_lin_reciprocity_sonata"] = reciprocity_defect(comp["sonata"]["C_edge_flap"], comp["sonata"]["C_flap_edge"])
    stamp(f"ratios (shell/sonata) {ratios['sonata']}; (shell/deck) {ratios['deck']}")

    # ---- the rated load split ---------------------------------------------------------------------------------------
    fb_ours = C.to_blade_frame_vectors(loads["T51"], CONE)
    parts = split_components(fb_ours)
    parts_res = {}
    for name, fb in parts.items():
        f3 = blade_to_rotor(fb)
        parts_res[name] = {"shell": shell_read(shell_solve(f3)), "sonata_lin": bd_case("sonata", f"comp_{name}", rows_of(f3), 0.01)}
    doc["components_increment_m"] = parts_res
    whole = doc["totals"]["T51"]
    for key, who in (("shell", whole["shell_increment"]["axis_edge"]), ("sonata_lin", whole["sonata_lin_increment"]["axis_edge"])):
        _gate(doc, f"superposition_{key}", superposition_defect([parts_res[p][key]["axis_edge"] for p in parts_res], who), 0.02, "sum of the three components vs the whole load, tip edge")
    S_here = whole["shell_total"]["axis_edge"]
    S_cross = float(json.loads(a.cross.read_text())["shell"]["cone-4_ours"]["tip_edge"])
    _gate(doc, "shell_total_vs_H_E1a", abs(S_here - S_cross), 1e-5, f"here {S_here:+.7f} vs cross_t51.json {S_cross:+.7f}")

    # ---- H-E1a-root: root reactions of BeamDyn nl under the AeroDyn / our loads against OpenFAST (README 2.5) --------------------
    if a.of_run is not None:
        import dataclasses

        of = D.of_means(a.of_run)
        res0 = prod._bem_solver.compute(float(prod._bem_cfg["wind_speed"]), X5.OMEGA * 60.0 / (2 * np.pi), float(prod._bem_cfg.get("pitch", 0.0)), azimuth=0.0)
        z_ad = np.array(of["ad"]["BlSpn"])
        zq = np.clip(np.asarray(res0.r, float) - HUB, z_ad.min(), z_ad.max())
        fx, fy, mm = C.ad_to_strips(zq, z_ad, of["ad"]["Fx"], of["ad"]["Fy"], of["ad"]["Mm"])
        f_ad = np.zeros((n_full, 3))
        f_ad[idx] = prod._projector.project(dataclasses.replace(res0, Np=fx, Tp=fy, Mp=mm))
        names, dd = D.S.read_fast_out(a.of_run)
        ix = {k: i for i, k in enumerate(names)}
        msk = D.C5.rev_mask(dd[:, 0], 60.0, D.T_REV, 0)
        of_root = {k: float(dd[msk, ix[f"B1Root{k}"]].mean()) / 1e6 for k in ("Mxr", "Myr")}
        roots = {"openfast_MNm": of_root, "of_tip_edge_m": of["tip"]["TDyr"]}
        for lab, f3 in (("ad", f_ad), ("ours", loads["T51"])):
            rows = rows_of(f3)
            res = X5.bd_run(bp, tp, L7C, shims["sonata"][0], a.work, f"sonata_root_{lab}", UP, L7C.rows_to_driver(rows, UP), shims["sonata"][1])
            roots[f"bd_nl_{lab}_MNm"] = {"Mxr": res["root"]["RootMxr"] / 1e6, "Myr": res["root"]["RootMyr"] / 1e6, "applied_flap_MNm": L7C.applied_root_moment(rows, kp_bd) / 1e6}
        for k in ("Mxr", "Myr"):
            roots[f"rel_bd_ad_vs_openfast_{k}"] = (roots["bd_nl_ad_MNm"][k] - of_root[k]) / abs(of_root[k])
        flap_ok = abs(roots["rel_bd_ad_vs_openfast_Myr"]) <= 0.02
        dM = roots["rel_bd_ad_vs_openfast_Mxr"]
        roots["reading"] = ("frame sanity failed (flap root moment differs > 2 %): edge comparison not interpreted" if not flap_ok else
                            "load transfer matches (|dM| <= 1 %): t3 is a response difference" if abs(dM) <= 0.01 else
                            "load transfer differs (|dM| >= 2 %): projection / frame carries a share of t3" if abs(dM) >= 0.02 else "inconclusive (1 % < |dM| < 2 %)")
        doc["h_e1a_root"] = roots
        stamp(f"root reactions: OpenFAST {of_root}; BeamDyn nl under AeroDyn loads {roots['bd_nl_ad_MNm']}; under ours {roots['bd_nl_ours_MNm']} -> {roots['reading']}")

    # ---- prediction ---------------------------------------------------------------------------------------------------
    r = ratios["sonata"]
    E_e, E_f = parts_res["edge"]["sonata_lin"]["axis_edge"], parts_res["flap"]["sonata_lin"]["axis_edge"]
    E_a = parts_res["axial"]["sonata_lin"]["axis_edge"]
    B_lin, B_nl = whole["sonata_lin_total"]["axis_edge"], whole["sonata_nl_total"]["axis_edge"]
    M_lin, M_full, M_nl = S_here - B_lin, S_here - B_nl, B_lin - B_nl
    P_lin = predict_linear_share(r["r_ee"], r["r_ef"], E_e, E_f)
    doc["prediction"] = {"E_edge_comp_bd_lin": E_e, "E_flap_comp_bd_lin": E_f, "E_axial_comp_bd_lin": E_a, "r_ee": r["r_ee"], "r_ef": r["r_ef"],
                         "P_lin": P_lin, "M_lin": M_lin, "M_full": M_full, "M_nl": M_nl, "unexplained_lin": M_lin - P_lin, "reading_vs_M_lin": prediction_reading(P_lin, M_lin),
                         "reading_vs_M_full_secondary": prediction_reading(P_lin, M_full), "P_over_M_lin": P_lin / M_lin if M_lin else None,
                         "direct_component_shares": {p: parts_res[p]["shell"]["axis_edge"] - parts_res[p]["sonata_lin"]["axis_edge"] for p in parts_res}}
    stamp(f"prediction: P_lin {P_lin:+.5f} vs M_lin {M_lin:+.5f} (M_full {M_full:+.5f}, M_nl {M_nl:+.5f}) -> {doc['prediction']['reading_vs_M_lin']}")
    doc["elapsed_s"] = time.time() - t0
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"written {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
