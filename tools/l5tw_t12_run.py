"""L5 two-way T12 (S8.1): tip-cap effect on the localised trailing-edge panel mode of the T9 TL path (odd/tasks/l5-two-way.md L16, L17).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot of the tip-cap commit>/src:$PWD V2_BLADE_CACHE_DIR=<fresh dir> python -u tools/l5tw_t12_run.py <N> <out.json> --tip-cap {0,1}
        [--stages lin eig march] [--budget-s 4800]

The T8/T9 chain unchanged (``l5tw_t9_run.Setup``: parked, channel a, min-norm T8 load, production strip read) on ONE source snapshot; the only difference
is how the structural shell mesh is built.  ``tests.support.v2_blade.build_v2_blade`` (the T8/T9 builder) never applies the tip cap, so this wrapper
replaces ``l7a_run.build_structure`` by the production route of the snapshot: the cached raw gmsh arrays -> ``gmsh_blade.add_tip_cap`` (``--tip-cap 1``
only, built on the final mid-surface coordinates as 95e9904b does) -> ``gmsh_blade.mesh_from_arrays(..., "mid", renumber="rcm")`` (web-aware inset and final quality gate of
95e9904b, same in both variants; a gate rejection is recorded and the mesh then built with the gate off), i.e. what ``GmshBladeMesh.generate`` does with ``tip_cap`` set.  The coupling (load) mesh is built with ``tip_cap: False`` in both variants so the load is the same.

Stages (all parked, channel a):
  lin    linear field per unit load ``K u = f_a``: tip flap / edge, twist r/R 0.6 / 0.8 / 0.95, theta_max, its z and the core ``|theta| >= 0.5 max``
         (``l5tw_t9_eigreport.analyse_field``, the L16 analysis);
  eig    8 smallest eigenpairs of the symmetrised K_T (``l5tw_t9_eig.eig_state``: scaled and K phi = w2 M phi) at lambda 0, and at every continuation
         state kept (0.04, 0.04875, last reached); modes 5-8 location by ``analyse_vector``;
  march  TL continuation with the T9 sub-steps (0 -> 0.02 -> 0.04, then 0.0425 ... 0.06 and on, halving on failure, T8 criteria, max 25 its); every attempt
         is logged; ``barrier`` = last converged / first failed load.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t8_core as C8  # noqa: E402
import l5tw_t8_run as T8  # noqa: E402
import l5tw_t9_core as C9  # noqa: E402
import l5tw_t9_run as R9  # noqa: E402
import l5tw_t12_core as C12  # noqa: E402

FINE_TARGETS = [0.0425, 0.045, 0.0475, 0.04875, 0.05, 0.0525, 0.055, 0.0575, 0.06, 0.07, 0.08, 0.1]
EIG_LAMS = (0.04, 0.04875)


def raw_digest(raw) -> str:
    """sha256 of the raw mesh arrays that define the geometry and topology (nodes rounded to 1e-9 m so the digest survives an npz round trip)."""
    h = hashlib.sha256()
    h.update(np.round(np.asarray(raw["nodes"], float), 9).tobytes())
    h.update(np.asarray(raw["elements"], np.int64).tobytes())
    return h.hexdigest()


def install(n: str, tip_cap: bool, info: dict):
    """Replace the structure builder and the coupling-mesh loader of the T8/T9 chain (see the module docstring)."""
    sys.argv = [sys.argv[0], n]  # l7r_run pops the chord division
    import l7r_run  # noqa: PLC0415

    A = l7r_run.R
    c = A.c
    memo: dict = {}

    def build_structure(variant):
        if variant in memo:
            return memo[variant]
        from aeroelast.core.assembler import MeshAssembler  # noqa: PLC0415
        from aeroelast.core.mesh import gmsh_blade as GB  # noqa: PLC0415
        from aeroelast.elements import ElementFamily  # noqa: PLC0415
        from tests.support import v2_blade as V  # noqa: PLC0415

        raw = V.load_raw(0.25, mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=c.CHORD_DIVISIONS)
        info["raw_sha256"] = raw_digest(raw)
        arrays = dict(raw)
        if tip_cap:  # the production route of 95e9904b: the cap is zipped and measured on the final (mid-surface) coordinates
            arrays = GB.add_tip_cap(arrays, GB.inset(arrays))
        info["n_cap_elements"] = int(sum(1 for s in arrays["surfaces"] if str(s) == "tip_cap"))
        if "tip_cap_trim" in arrays:
            info["tip_cap_trim"] = [int(v) for v in np.atleast_1d(arrays["tip_cap_trim"])]
        gate = GB.final_quality_gate(arrays, GB.inset(arrays), raise_on_fail=False)  # report only: what the production gate sees on this mesh
        info["final_gate"] = {"passed": bool(gate["passed"]), "violations": gate["violations"], "per_surface": gate["per_surface"]}
        try:
            mesh, props = GB.mesh_from_arrays(arrays, "mid", renumber="rcm")  # enforce_gate default True, as GmshBladeMesh.generate
            info["gate_waived"] = False
        except Exception as exc:  # noqa: BLE001 - a rejected mesh is the finding; it is then built with the gate off, for measurement only, and flagged
            info["gate_waived"] = True
            info["gate_error"] = f"{type(exc).__name__}: {exc}"[:600]
            mesh, props = GB.mesh_from_arrays(arrays, "mid", renumber="rcm", enforce_gate=False)
        mesh.v2_info = {"cache_key": str(raw["key"]), "n_nodes": mesh.node_count, "n_elements": mesh.elements_count, "n_sections": len(props), "skin_reference": "mid",
                        "mesher": "gmsh", "element_size": 0.25, "chord_divisions": float(c.CHORD_DIVISIONS), "span_aspect": 1.0, "eta_bounds": (0.0, 1.0),
                        "min_band_elements": 2, "min_band_fraction": 1.0, "tip_cap": bool(tip_cap)}
        model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
        memo[variant] = (mesh, props, MeshAssembler(mesh, model))
        return memo[variant]

    def load_coupling():
        from aeroelast.cli.run_bem_fsi import _build_mesh  # noqa: PLC0415

        cfg = c.bp.production_cfg()
        params = cfg["mesh"]["generator"]["params"]
        params["chord_divisions"] = int(n)
        from aeroelast.core.mesh import gmsh_blade as GB  # noqa: PLC0415

        orig = GB.GmshBladeMesh

        class NoCap(orig):  # the snapshot's run_bem_fsi._build_mesh does not forward tip_cap: force it off for the load mesh (same in both variants, as in T9)
            def __init__(self, *a, **k):
                k["tip_cap"] = False
                super().__init__(*a, **k)

        GB.GmshBladeMesh = NoCap
        try:
            cmesh, viz, ep = _build_mesh(cfg, c.bp.FLUID_YAML)
        finally:
            GB.GmshBladeMesh = orig
        info["coupling_has_TipCapEls"] = "TipCapEls" in cmesh.element_sets
        return cfg, cmesh, viz, ep

    A.build_structure = build_structure
    c.load_coupling = load_coupling


def mode_blocks(ER, M, vecs_store, label, w2, nmodes=(5, 8)) -> dict:
    """Modes 5-8 of the generalised problem: w2 and the support (90 % of nodal phi^2) location of each, plus the scaled problem's same modes."""
    lo, hi = nmodes
    out = {"w2": C12.modes_slice(w2, lo, hi), "G_phi": [], "S_x": []}
    for kind, key in (("G_phi", f"{label}_G_phi"), ("S_x", f"{label}_S_x")):
        if key not in vecs_store:
            continue
        for i in range(lo - 1, min(hi, len(vecs_store[key]))):
            a = ER.analyse_vector(M, vecs_store[key][i])
            s = a["support"]
            out[kind].append({"mode": i + 1, "z_min": s["z_min"], "z_max": s["z_max"], "z_median": s["z_median"], "n_support_nodes": s["n_nodes"],
                              "bending_share": a["family_shares"]["bending_rotation"], "translation_share": a["family_shares"]["translation"]})
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("N")
    ap.add_argument("out", type=Path)
    ap.add_argument("--tip-cap", type=int, choices=[0, 1], required=True)
    ap.add_argument("--stages", nargs="+", default=["lin", "eig", "march"], choices=["lin", "eig", "march"])
    ap.add_argument("--load", choices=["ref", "native"], default="ref",
                    help="ref: the L15/L16 channel-a load of OUR src mapped by coordinates (isolates the structure); native: the snapshot's own participant load")
    ap.add_argument("--ref-load", type=Path, default=HERE.parent / "logs/l5_twoway/t12/ref_load_L15_N8.npz")
    ap.add_argument("--budget-s", type=float, default=4800.0, help="wall-clock budget of the march stage (a corrector started after it counts as failed)")
    args = ap.parse_args()
    tip_cap = bool(args.tip_cap)
    info: dict = {}
    install(args.N, tip_cap, info)
    import l5tw_t9_eig as ET  # noqa: PLC0415
    import l5tw_t9_eigreport as ER  # noqa: PLC0415
    from scipy.sparse import coo_matrix  # noqa: PLC0415

    import aeroelast  # noqa: PLC0415

    S = R9.Setup(args.N)
    n, free = S.n_dof, S.free
    fa_native = S.fa.copy()
    if args.load == "ref":
        ref = np.load(args.ref_load)
        S.fa = C12.map_dof_field(ref["X"], ref["f"], S.X, dpn=S.dpn)
        info["load_ref"] = {"file": str(args.ref_load), "norm_ref": float(np.linalg.norm(ref["f"])), "norm_mapped": float(np.linalg.norm(S.fa)),
                            "norm_native": float(np.linalg.norm(fa_native)), "rel_diff_native_vs_ref": float(np.linalg.norm(fa_native - S.fa) / np.linalg.norm(S.fa))}
    doc = {"N": int(args.N), "tip_cap": tip_cap, "snapshot_rev": os.environ.get("T12_SNAP_REV", "?"), "aeroelast_file": aeroelast.__file__, "mesh": S.ident,
           "n_nodes": int(S.n_node), "n_dofs": int(n), "n_free_dofs": int(len(free)), "channel": "a, parked", "load": args.load, "f_a_norm": float(np.linalg.norm(S.fa)),
           "f_a_sum": [float(S.fa[d :: S.dpn].sum()) for d in range(3)], "strips_r": S.strip_r.tolist(), "stages": args.stages, "info": info,
           "t8_criteria": {"rtol": T8.RTOL, "etol": T8.ETOL, "stall": T8.STALL, "max_it": T8.MAX_IT}}

    def dump():
        doc["elapsed_s"] = time.time() - R9.T0
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(doc) + "\n")

    R9.stamp(f"tip_cap={tip_cap} {info}")
    dump()
    stem = args.out.with_suffix("")
    M = ER.MeshInfo(args.N)  # same mesh again (memoised builder), geometry tables for the analysis
    doc["n_elements"] = len(M.conn)
    z = S.X[:, 2]
    u_lin = S.solve_csr(S.K_par, S.fa)
    rot_lin = np.linalg.norm(np.column_stack([u_lin[d :: S.dpn] for d in (3, 4, 5)]), axis=1)
    if "lin" in args.stages:
        doc["lin"] = {"summ": S.summ(u_lin), "W_half_fu_J": 0.5 * float(S.fa @ u_lin), "rotation": C12.rotation_core(rot_lin, z), "analysis": ER.analyse_field(M, u_lin, f=S.fa)}
        np.savez(f"{stem}_lin_u.npz", u=u_lin, f=S.fa, X=S.X)
        if args.load == "ref":  # the snapshot's own load on the same mesh, for the load-source comparison
            u_nat = S.solve_csr(S.K_par, fa_native)
            rn = np.linalg.norm(np.column_stack([u_nat[d :: S.dpn] for d in (3, 4, 5)]), axis=1)
            doc["lin_native_load"] = {"summ": S.summ(u_nat), "rotation": C12.rotation_core(rn, z), "W_half_fu_J": 0.5 * float(fa_native @ u_nat)}
        R9.stamp(f"lin: {doc['lin']['summ']}; rotation {doc['lin']['rotation']}")
        dump()

    vecs_store: dict[str, np.ndarray] = {}
    M_free = None

    def eig_at(u, label):
        nonlocal M_free
        if M_free is None:
            mr, mc, mv = S.asm._rust.assemble_m()
            M_free = coo_matrix((np.asarray(mv), (np.asarray(mr), np.asarray(mc))), shape=(n, n)).tocsr()[free][:, free]
        ET.eig_state(S, u, label, doc, vecs_store, M_free)
        rec = doc["eig"][label]
        w2 = rec.get("generalized_w2", {}).get("eigenvalues", [])
        if w2:
            rec["modes_5_8"] = mode_blocks(ER, M, vecs_store, label, w2)
        np.savez_compressed(f"{stem}_vecs.npz", **vecs_store)
        dump()

    if "eig" in args.stages:
        eig_at(np.zeros(n), "lam0")

    if "march" in args.stages:
        solver = T8.TangentSolver(S.asm, S.empty)
        res = C8.make_residual(S.fint, np.zeros(n), lambda u: np.zeros(n), S.fa)
        fnorm = float(np.linalg.norm(S.fa[free]))
        deadline = time.time() + args.budget_s
        attempts: list[dict] = []
        doc["march"] = {"attempts": attempts, "states": [], "budget_s": args.budget_s}

        def corrector(u_start, lam, max_it):
            t0 = time.time()
            if t0 > deadline:
                attempts.append({"lam": lam, "converged": False, "iterations": 0, "budget_exhausted": True})
                dump()
                return {"u": u_start, "converged": False, "iterations": 0, "residual": float("nan"), "history": []}
            o = C9.newton_ls(u_start, lambda u: res(u, lam), solver, free, ref_norm=lam * fnorm, rtol=T8.RTOL, etol=T8.ETOL, stall_rel=T8.STALL, max_it=max_it)
            rec = {"lam": lam, "converged": bool(o["converged"]), "iterations": o["iterations"], "rel_history": [h / (lam * fnorm) for h in o["history"]], "seconds": time.time() - t0}
            attempts.append(rec)
            R9.stamp(f"march -> lam={lam:g}: converged={rec['converged']} its={rec['iterations']} rel {[f'{h:.1e}' for h in rec['rel_history'][-4:]]} ({rec['seconds']:.0f} s)")
            dump()
            return o

        kept: dict[float, np.ndarray] = {}
        m1 = C8.march(corrector, np.zeros(n), 0.0, [0.02, 0.04], max_it=T8.MAX_IT, max_halvings=4, max_attempts=10)
        for st in m1["states"]:
            kept[st["lam"]] = st["u"]
        m = m1
        if m1["converged"]:
            m = C8.march(corrector, m1["u"], 0.04, FINE_TARGETS, max_it=T8.MAX_IT, max_halvings=5, max_attempts=24)
            for st in m["states"]:
                kept[st["lam"]] = st["u"]
        if m["lam"] > (max(kept) if kept else 0.0) + 1e-14:  # a halved sub-step beyond the last target is a reached state too
            kept[float(m["lam"])] = m["u"]
        reached = sorted(kept)
        if reached:  # every reached state to disk first, so a failure in the analysis below loses nothing
            np.savez(f"{stem}_states.npz", X=S.X, lams=np.array(reached), **{f"u_{lam:g}": kept[lam] for lam in reached})
        import traceback  # noqa: PLC0415

        def guarded(tag, fn):
            try:
                fn()
            except Exception:  # noqa: BLE001 - one failing analysis must not take the others down; the traceback goes to the log and the JSON
                tb = traceback.format_exc()
                print(tb, flush=True)
                doc.setdefault("errors", {})[tag] = tb
                dump()

        def record_states():
            for lam in reached:
                u = kept[lam]
                rot = np.linalg.norm(np.column_stack([u[d :: S.dpn] for d in (3, 4, 5)]), axis=1)
                doc["march"]["states"].append({"lam": lam, "rotation": C12.rotation_core(rot, z), "per_unit": S.summ(u, per=lam), "max_abs_u_m": float(np.abs(S.U3(u)).max())})

        guarded("march_states", record_states)
        doc["march"]["barrier"] = C12.barrier_summary(attempts)
        doc["march"]["last_lam"] = float(m["lam"]) if reached else 0.0
        doc["march"]["reached_all_targets"] = bool(m1["converged"] and m["converged"])
        R9.stamp(f"march done: barrier {doc['march']['barrier']} last lam {doc['march']['last_lam']}")
        dump()
        if reached:
            last = reached[-1]
            np.savez(f"{stem}_u_last.npz", u=kept[last], lam=last, X=S.X)
            analyse_lams = sorted({lam for lam in reached if any(abs(lam - e) < 1e-12 for e in EIG_LAMS)} | {last})
            doc["march"]["analysis"] = {}
            for lam in analyse_lams:
                guarded(f"analysis_{lam:g}", lambda lam=lam: doc["march"]["analysis"].__setitem__(f"lam{lam:g}", ER.analyse_field(M, kept[lam], f=S.fa, lin=u_lin, lam=lam)))
                dump()
                if "eig" in args.stages:
                    guarded(f"eig_{lam:g}", lambda lam=lam: eig_at(kept[lam], f"lam{lam:g}"))
    R9.stamp(f"written {args.out}")


if __name__ == "__main__":
    main()
