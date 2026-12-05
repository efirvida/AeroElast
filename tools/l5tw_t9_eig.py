"""L5 two-way T9 (eigen gap): smallest eigenpairs of K_T along the parked channel-a path of ``tools/l5tw_t9_run.py`` item 4.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l5tw_t9_eig.py <N> <out.json> --u04 <npz of u(0.04)> [--states z0 s04 s04875 failed]

States: ``z0`` = u 0; ``s04`` = the saved lambda 0.04 state; ``s04875`` = the march 0.04 -> 0.0425 -> 0.045 -> 0.0475 -> 0.04875 (T8 criteria, halving
on failure; saved as ``<out>_u04875.npz``); ``failed`` = plain Newton lambda 0.04875 -> 0.05 (12 iterations, T8 criteria), every iterate saved in
``<out>_failed_iterates.npz``, eigenpairs at the last iterate and at the lowest-residual iterate after the first.

Per state, on the free DOFs of the symmetrised ``K_T(u)``: (S) the ``l5tw_t8_run.diagnose`` definition, the smallest eigenvalues of the diagonally
scaled ``D^-1/2 K D^-1/2`` (``D = sqrt|diag K|``; K_T(0) smallest 431.2 in T8) with SLEPc shift-invert at 0, and (G) the smallest ``K phi = w2 M phi``
(consistent mass, w2 in rad^2/s^2).  Eigenvectors go to ``<out>_vecs.npz`` (S: the scaled vector ``x`` and ``phi = D^-1/2 x``; G: ``phi``), full length.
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
import l5tw_t8_run as T8  # noqa: E402
import l5tw_t9_core as C9  # noqa: E402
import l5tw_t9_run as R9  # noqa: E402

NEV = 8


def to_petsc(A):
    from petsc4py import PETSc

    A = A.tocsr()
    A.sort_indices()
    return PETSc.Mat().createAIJ(size=A.shape, csr=(A.indptr.astype(PETSc.IntType), A.indices.astype(PETSc.IntType), np.asarray(A.data, float)), comm=PETSc.COMM_SELF)


def smallest(A, B=None, nev: int = NEV, tol: float = 1e-9):
    """``nev`` eigenpairs nearest 0 (SLEPc shift-invert, MUMPS LU): ``(values ascending, vectors (nev, n), error estimates)``."""
    from petsc4py import PETSc
    from slepc4py import SLEPc

    eps = SLEPc.EPS().create(PETSc.COMM_SELF)
    eps.setOperators(A, B)
    eps.setProblemType(SLEPc.EPS.ProblemType.HEP if B is None else SLEPc.EPS.ProblemType.GNHEP)
    eps.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
    eps.setTarget(0.0)
    st = eps.getST()
    st.setType(SLEPc.ST.Type.SINVERT)
    ksp = st.getKSP()
    ksp.setType("preonly")
    ksp.getPC().setType("lu")
    ksp.getPC().setFactorSolverType("mumps")
    eps.setDimensions(nev, max(24, 4 * nev))
    eps.setTolerances(tol, 600)
    eps.solve()
    nc = min(eps.getConverged(), nev)
    vals, vecs, errs = [], [], []
    vr = A.createVecRight()
    for i in range(nc):
        lam = eps.getEigenpair(i, vr)
        vals.append(float(np.real(lam)))
        vecs.append(np.array(vr.getArray(), float))
        errs.append(float(eps.computeError(i)))
    order = np.argsort(vals)
    eps.destroy()
    return np.array(vals)[order], (np.array(vecs)[order] if vecs else np.zeros((0, A.getSize()[0]))), np.array(errs)[order]


def eig_state(S, u, label, doc, vecs_store, M_free):
    t0 = time.time()
    free = S.free
    K = S.kt_csr(u)
    asym = float(abs(K - K.T).sum() / abs(K).sum())
    Kf = K[free][:, free]
    Ksym = ((Kf + Kf.T) * 0.5).tocsr()
    rec = {"asymmetry_rel_L1": asym, "max_abs_u_m": float(np.abs(S.U3(u)).max()), "max_rot_rad": S.rot_max(u)[0]}
    from scipy.sparse import diags  # noqa: PLC0415

    d = np.sqrt(np.abs(Ksym.diagonal()))
    d[d == 0] = 1.0
    Dinv = diags(1.0 / d)
    As = (Dinv @ Ksym @ Dinv).tocsr()
    vals, vecs, errs = smallest(to_petsc(As))
    rec["scaled"] = {"eigenvalues": vals.tolist(), "errors": errs.tolist()}
    full_x, full_phi = np.zeros((len(vals), S.n_dof)), np.zeros((len(vals), S.n_dof))
    for i in range(len(vals)):
        full_x[i, free] = vecs[i]
        full_phi[i, free] = vecs[i] / d
    vecs_store[f"{label}_S_x"], vecs_store[f"{label}_S_phi"] = full_x, full_phi
    R9.stamp(f"eig {label} scaled: {np.array2string(vals, precision=5)} (err {errs.max() if len(errs) else float('nan'):.1e})")
    try:
        vals_g, vecs_g, errs_g = smallest(to_petsc(Ksym), to_petsc(M_free))
        rec["generalized_w2"] = {"eigenvalues": vals_g.tolist(), "freq_hz_signed_sqrt": [float(np.sign(v) * np.sqrt(abs(v)) / (2 * np.pi)) for v in vals_g], "errors": errs_g.tolist()}
        fg = np.zeros((len(vals_g), S.n_dof))
        for i in range(len(vals_g)):
            fg[i, free] = vecs_g[i]
        vecs_store[f"{label}_G_phi"] = fg
        R9.stamp(f"eig {label} K phi = w2 M phi: w2 {np.array2string(vals_g, precision=4)} (f {np.round(rec['generalized_w2']['freq_hz_signed_sqrt'], 4).tolist()} Hz)")
    except Exception as exc:  # noqa: BLE001 - the scaled problem is the primary result
        rec["generalized_w2"] = {"error": repr(exc)}
        R9.stamp(f"eig {label} generalized problem failed: {exc!r}")
    rec["elapsed_s"] = time.time() - t0
    doc.setdefault("eig", {})[label] = rec


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("N")
    ap.add_argument("out", type=Path)
    ap.add_argument("--u04", type=Path, required=True)
    ap.add_argument("--states", nargs="+", default=["z0", "s04", "s04875", "failed"], choices=["z0", "s04", "s04875", "failed"])
    args = ap.parse_args()
    S = R9.Setup(args.N)
    n, free = S.n_dof, S.free
    doc = {"N": int(args.N), "mesh": S.ident, "channel": "a, parked", "u04": str(args.u04), "criteria": "T8 (rtol 1e-6, etol 1e-10, stall 1e-4, max_it 25)"}

    def dump():
        doc["elapsed_s"] = time.time() - R9.T0
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(doc) + "\n")

    from scipy.sparse import coo_matrix  # noqa: PLC0415

    mr, mc, mv = S.asm._rust.assemble_m()
    Mfull = coo_matrix((np.asarray(mv), (np.asarray(mr), np.asarray(mc))), shape=(n, n)).tocsr()
    M_free = Mfull[free][:, free]
    vecs_store: dict[str, np.ndarray] = {}
    vec_path = args.out.with_name(f"{args.out.stem}_vecs.npz")

    def save_vecs():
        np.savez_compressed(vec_path, **vecs_store)

    solver = T8.TangentSolver(S.asm, S.empty)
    res = C8.make_residual(S.fint, np.zeros(n), lambda u: np.zeros(n), S.fa)
    fnorm = float(np.linalg.norm(S.fa[free]))

    def corrector(u_start, lam, max_it):
        t0 = time.time()
        o = C9.newton_ls(u_start, lambda u: res(u, lam), solver, free, ref_norm=lam * fnorm, rtol=T8.RTOL, etol=T8.ETOL, stall_rel=T8.STALL, max_it=max_it)
        R9.stamp(f"march -> lam={lam:g}: converged={o['converged']} its={o['iterations']} ({time.time() - t0:.0f} s)")
        doc.setdefault("march", []).append({"lam": lam, "converged": o["converged"], "iterations": o["iterations"]})
        dump()
        return o

    u04 = np.load(args.u04)["u"]
    if "z0" in args.states:
        eig_state(S, np.zeros(n), "lam0", doc, vecs_store, M_free)
        dump()
        save_vecs()
    if "s04" in args.states:
        eig_state(S, u04, "lam0.04", doc, vecs_store, M_free)
        dump()
        save_vecs()
    u0875 = None
    if "s04875" in args.states or "failed" in args.states:
        m = C8.march(corrector, u04, 0.04, [0.0425, 0.045, 0.0475, 0.04875], max_it=T8.MAX_IT, max_halvings=6, max_attempts=16)
        doc["march_result"] = {"reached_all": m["converged"], "lam": m["lam"]}
        dump()
        if m["converged"]:
            u0875 = m["u"]
            np.savez(args.out.with_name(f"{args.out.stem}_u04875.npz"), u=u0875)
    if "s04875" in args.states and u0875 is not None:
        eig_state(S, u0875, "lam0.04875", doc, vecs_store, M_free)
        dump()
        save_vecs()
    if "failed" in args.states and u0875 is not None:
        lam = 0.05
        iters, rels = [], []

        def on_iter(it, u, R, r):
            iters.append(u.copy())
            rels.append(r / (lam * fnorm))

        o = C9.newton_ls(u0875, lambda u: res(u, lam), solver, free, ref_norm=lam * fnorm, rtol=T8.RTOL, etol=T8.ETOL, stall_rel=T8.STALL, max_it=12, on_iter=on_iter)
        doc["failed_step"] = {"converged": o["converged"], "iterations": o["iterations"], "rel_history": rels, "from_lam": 0.04875, "to_lam": lam}
        R9.stamp(f"failed step 0.04875 -> 0.05: converged={o['converged']} rel {[f'{x:.1e}' for x in rels]}")
        np.savez(args.out.with_name(f"{args.out.stem}_failed_iterates.npz"), iterates=np.array(iters), rel=np.array(rels))
        dump()
        if len(iters) >= 2:
            best = 1 + int(np.argmin(rels[1:]))
            doc["failed_step"]["best_iterate_after_first"] = best
            eig_state(S, iters[-1], "failed_last", doc, vecs_store, M_free)
            dump()
            save_vecs()
            if best != len(iters) - 1:
                eig_state(S, iters[best], "failed_best", doc, vecs_store, M_free)
                dump()
                save_vecs()
    R9.stamp(f"written {args.out}")


if __name__ == "__main__":
    main()
