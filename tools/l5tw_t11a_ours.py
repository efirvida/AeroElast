"""L5 two-way T11a (S8 S2): our total-Lagrangian static path on the T10 uniform-thickness isotropic PROXY, parked and rotating, N8.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD V2_BLADE_MESHER=gmsh python -u tools/l5tw_t11a_ours.py 8 <out.json> \
        --t10-json logs/l5_twoway/t10/run/t10_N8.json [--kind lam|iso] [--states parked rot] [--lams 0.01 0.05 0.1 0.5 1] [--rot-only-if-parked-reaches 1.0]

The structure is the T10 proxy (``tools/l5tw_t11a_setup.install_proxy``): the SAME mesh object, the SAME dead min-norm channel-a nodal load, the SAME clamp, thickness
0.05 m, nu 0.3, rho 1900 and E from the T10 json (``proxy.E_Pa``); ``kind`` ``lam`` = one-ply laminate (the production composite element route), ``iso`` = the
isotropic shell property.  Everything else is the T8 / T9 code unchanged (``l5tw_t9_run.Setup``, ``l5tw_t8_run.TangentSolver``, ``l5tw_t8_core.newton / march``).

Per state: linear references (production ``K`` parked, ``K + K_G + K_SP`` rotating; the tangent at the reference state), then the TL Newton march (full Newton, MUMPS, the
T8 sub-step logic: a failed corrector halves the step, a success doubles it, 8 halvings in a row stop the march) through ``--lams``; the parked march also passes the
loads ``lam / s`` where ``s`` = (our linear tip flap) / (ccx linear tip flap): the reading of the proxy whose modulus is scaled by ``s`` (same linear tip flap as ccx) is
exactly ours at ``lam / s`` (``l5tw_t11a_core.scale_reading``).  Readings are per unit aero load of ``u(lam) - u0``; fields (translations, total) go to ``<out>.npz``.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t8_core as C8  # noqa: E402
import l5tw_t11a_core as C11  # noqa: E402
import l5tw_t11a_setup as S11  # noqa: E402

# the T8 criteria (``l5tw_t8_run``): rtol relative to lam |f_a|, the production energy criterion, the round-off floor accepted below STALL.  (A first
# attempt with rtol 1e-8 / stall 1e-6 on the login node, 2 threads, never returned from its first corrector in 14 min; cause not diagnosed, criteria reverted.)
RTOL = 1e-6
ETOL = 1e-10
STALL = 1e-4
MAX_IT = 15
MAX_HALVINGS = 6
MAX_ATTEMPTS = 60
T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:6.0f}s] {msg}", flush=True)


def targets_with_equivalent(lams, s):
    """Sorted unique march targets: ``lams`` and ``lams / s`` (the calibrated-modulus proxy at the same loads)."""
    return sorted({round(float(x), 12) for x in lams} | {round(float(x) / s, 12) for x in lams})


def run_state(S, T8, state, lams, ccx_flap_lin, doc, dump, npz):
    """Linear references and the TL march of one state; fills ``doc[state]``."""
    rot = state == "rot"
    fa, free, n = S.fa, S.free, S.n_dof
    ent = doc.setdefault(state, {})
    # --- linear references (production operator) and the tangent at the reference state
    if rot:
        cf, solver = S.centrifugal_state()
        ent["centrifugal"] = {"converged": bool(cf["converged"]), "iterations": int(cf["iterations"]), "rel_residual": float(cf["residual"] / np.linalg.norm(S.f_cf0[free]))}
        if not cf["converged"]:
            dump()
            return
        u0 = cf["u"]
        U0 = S.U3(u0)
        ent["centrifugal"].update(tip_flap=float(U0[S.tip, 1].mean()), tip_edge=float(U0[S.tip, 0].mean()), tip_axial=float(U0[S.tip, 2].mean()))
        u_lin = S.solve_csr(S.K_rot, fa)
        f_c0, ksp = S.f_cf0, (lambda u: S.Ksp @ u)
    else:
        solver, u0 = T8.TangentSolver(S.asm, S.empty), np.zeros(n)
        u_lin = S.solve_csr(S.K_par, fa)
        f_c0, ksp = np.zeros(n), (lambda u: np.zeros(n))
    ent["lin"] = {"reading": C11.reading_from_summ(S.summ(u_lin)), "W_J": 0.5 * float(fa @ u_lin)}
    u_t0 = solver(u0, fa, free)
    ent["lin_tangent"] = {"reading": C11.reading_from_summ(S.summ(u_t0)), "W_J": 0.5 * float(fa @ u_t0)}
    npz[f"{state}_u0"] = S.U3(u0)
    npz[f"{state}_lin"] = S.U3(u_lin)
    stamp(f"{state}: linear flap {ent['lin']['reading']['tip_flap']:.5f} (tangent {ent['lin_tangent']['reading']['tip_flap']:.5f}); ccx proxy linear flap {ccx_flap_lin}")
    s = ent["lin"]["reading"]["tip_flap"] / ccx_flap_lin if (ccx_flap_lin and not rot) else None
    targets = targets_with_equivalent(lams, s) if s is not None else sorted(float(x) for x in lams)
    ent.update(s_modulus_ratio=s, targets=targets, steps=[])
    dump()
    # --- TL Newton march
    res = C8.make_residual(S.fint, f_c0, ksp, fa)
    fnorm = float(np.linalg.norm(fa[free]))

    def corrector(u_start, lam, max_it):
        t0 = time.time()
        out = C8.newton(u_start, lambda u: res(u, lam), solver, free, ref_norm=lam * fnorm, rtol=RTOL, etol=ETOL, max_it=max_it, stall_rel=STALL,
                        log=lambda it, r, e: stamp(f"    {state} lam={lam:.6g} it {it} |R|/(lam|f|) {r:.2e}") if r is not None else None)
        ent["steps"].append({"lam": lam, "converged": bool(out["converged"]), "iterations": int(out["iterations"]), "stalled": bool(out.get("stalled")),
                             "rel_history": [h / (lam * fnorm) for h in out["history"]], "wall_s": time.time() - t0})
        stamp(f"  {state} corrector lam={lam:.6g}: converged={out['converged']} its={out['iterations']} |R|/(lam|f|) {out['history'][-1] / (lam * fnorm):.1e} ({time.time() - t0:.0f} s)")
        dump()
        return out

    t0 = time.time()
    march = C8.march(corrector, u0, 0.0, targets, max_it=MAX_IT, max_halvings=MAX_HALVINGS, max_attempts=MAX_ATTEMPTS)
    stop = C11.march_state(march, targets)
    ent["march"] = {**stop, "wall_s": time.time() - t0, "factorisations": int(solver.n_factor)}
    stamp(f"{state}: march complete={stop['complete']} reached {len(stop['reached'])}/{len(targets)} stop lam={stop['lam_stop']:.6g} halvings={stop['halvings']} attempts={stop['attempts']}")
    states = list(march["states"])
    if march["lam"] > 0.0 and (not states or abs(states[-1]["lam"] - march["lam"]) > 1e-12):
        states.append({"lam": march["lam"], "u": march["u"], "iterations": None, "residual": None, "partial": True})
    ent["nl"] = {}
    for st in states:
        lam, du = float(st["lam"]), st["u"] - u0
        rd = C11.reading_from_summ(S.summ(du, per=lam))
        rot_max, k_rot = S.rot_max(st["u"])
        ent["nl"][f"{lam:.12g}"] = {"lam": lam, "reading": rd, "W_per_unit_J": 0.5 * float(fa @ du) / lam, "iterations": st.get("iterations"), "partial": bool(st.get("partial")),
                                    "max_abs_u_m": float(np.abs(S.U3(st["u"])).max()), "max_rot_rad": rot_max, "max_rot_z": float(S.X[k_rot, 2])}
        npz[f"{state}_u_{lam:.12g}"] = S.U3(st["u"])
    dump()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("N")
    ap.add_argument("out", type=Path)
    ap.add_argument("--t10-json", type=Path, default=None, help="T10 run json of the same N: mesh identity and channel-a load are checked against it (skipped when absent)")
    ap.add_argument("--young-json", type=Path, default=None, help="json carrying ``proxy.E_Pa`` (default: --t10-json); T11b uses the N8 proxy for every N")
    ap.add_argument("--ccx-json", type=Path, default=None, help="json whose ccx.uni_parked_lin_a.1 is the ccx proxy linear reading of THIS mesh (the modulus ratio s, case B)")
    ap.add_argument("--ccx-wait-min", type=float, default=0.0, help="poll for --ccx-json this many minutes after the set-up (the ccx job writes it after its linear case)")
    ap.add_argument("--kind", choices=["lam", "iso"], default="lam")
    ap.add_argument("--states", nargs="+", default=["parked", "rot"], choices=["parked", "rot"])
    ap.add_argument("--lams", nargs="+", type=float, default=[0.01, 0.05, 0.1, 0.5, 1.0])
    ap.add_argument("--rot-only-if-parked-reaches", type=float, default=None, help="skip the rotating march unless the parked one reached this load")
    ap.add_argument("--young", type=float, default=None, help="override E [Pa] (default: proxy.E_Pa of --young-json / --t10-json)")
    args = ap.parse_args()
    yj = json.loads((args.young_json or args.t10_json).read_text())
    young = args.young or float(yj["proxy"]["E_Pa"])
    A = S11.import_chain(args.N)
    S11.install_proxy(A, args.kind, young)
    import l5tw_t8_run as T8  # noqa: PLC0415
    import l5tw_t9_run as T9  # noqa: PLC0415

    S = T9.Setup(str(args.N))
    fa_tot = S.fa.reshape(-1, S.dpn)[:, :3].sum(0)
    if args.t10_json is not None:
        t10 = json.loads(args.t10_json.read_text())
        if S.ident != t10["mesh"]:
            raise SystemExit(f"mesh differs from the T10 run: {S.ident!r} vs {t10['mesh']!r}")
        if not np.allclose(fa_tot, np.asarray(t10["load_a_F_total"], float), rtol=1e-9, atol=1e-6):
            raise SystemExit(f"channel-a load differs from the T10 run: {fa_tot} vs {t10['load_a_F_total']}")
    ccx_lin = None
    if args.ccx_json is not None:
        waited = 0.0
        ccx_lin = C11.read_ccx_parked_lin(args.ccx_json, S.ident)
        while ccx_lin is None:
            if waited >= args.ccx_wait_min * 60.0:
                raise SystemExit(f"{args.ccx_json} has no ccx parked linear reading after {args.ccx_wait_min} min")
            time.sleep(30.0)
            waited += 30.0
            ccx_lin = C11.read_ccx_parked_lin(args.ccx_json, S.ident)
        stamp(f"ccx proxy linear reading read from {args.ccx_json} (waited {waited:.0f} s): flap {ccx_lin['tip_flap']:.5f}")
    doc = {"N": int(args.N), "mesh": S.ident, "kind": args.kind, "E_Pa": young, "proxy": yj["proxy"], "n_nodes": int(S.n_node), "jobid": None, "criteria": {"rtol": RTOL, "etol": ETOL, "stall_rel": STALL, "max_it": MAX_IT},
           "lams": args.lams, "ccx_lin_parked": ccx_lin, "ccx_json": str(args.ccx_json) if args.ccx_json else None, "load_a_F_total": fa_tot.tolist(), "strips_r": S.strip_r.tolist()}
    import os  # noqa: PLC0415

    doc["jobid"] = os.environ.get("SLURM_JOB_ID")
    npz = {"fa3": S.fa.reshape(-1, S.dpn)[:, :3].copy()}

    def dump():
        doc["elapsed_s"] = time.time() - T0
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(doc) + "\n")
        np.savez_compressed(args.out.with_suffix(".npz"), **npz)

    for state in args.states:
        if state == "rot" and args.rot_only_if_parked_reaches is not None:
            reached = doc.get("parked", {}).get("march", {}).get("reached", [])
            if not any(abs(x - args.rot_only_if_parked_reaches) < 1e-9 for x in reached):
                stamp(f"rot skipped: the parked march did not reach {args.rot_only_if_parked_reaches}")
                doc["rot_skipped"] = True
                continue
        run_state(S, T8, state, args.lams, ccx_lin["tip_flap"] if ccx_lin else None, doc, dump, npz)
    stamp("done")
    dump()


if __name__ == "__main__":
    main()
