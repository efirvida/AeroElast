"""Nonlinear static of the real blade shell (logs/nl_blade/PRESET.md): load march with a pseudo-time fallback.

    python -u tools/nlblade_march.py --tag n20 --work <dir> [--budget-s 27000]

Restartable: every accepted state is saved in ``--work`` and the last one is the start of the next call.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
MU_PATH = (0.25, 0.5, 0.65, 0.8, 0.9, 1.0)
LAM_PATH = (0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 1.0)


def newton(u0, residual, solve, ref, rtol, max_it, log=None, grow=1e3):
    """Full Newton; ``None`` when it does not converge."""
    u, R = u0.copy(), residual(u0)
    r = float(np.linalg.norm(R))
    for it in range(max_it):
        if log:
            log(it, r / ref)
        if r <= rtol * ref:
            return u
        # the full step even when the residual rises: a membrane-dominated shell goes through |R| 25 times larger before it
        # converges (T56), and a backtracking on |R| then takes only tiny steps (0.529 -> 0.464 in the first smoke run)
        trial = u + solve(u, -R)
        Rt = residual(trial)
        rt = float(np.linalg.norm(Rt))
        if not np.isfinite(rt) or rt > grow * max(ref, r):
            return None
        u, R, r = trial, Rt, rt
    return u if r <= rtol * ref else None


def pseudo_time(u0, residual, solve, mass, ref, rtol, tau0, max_steps, log=None, inner_it=12, on_state=None):
    """Backward Euler of ``mass du/dtau = -residual(u)`` to a rest state; ``tau`` grows with success and shrinks with failure.

    ``solve(u, rhs, diag)`` solves ``(K_T(u) + diag) du = rhs``. Returns ``(u, converged)``; ``u`` satisfies the unmodified
    static equation when converged, because the inertia-like term is not part of the convergence test.
    """
    u, tau = u0.copy(), tau0
    for step in range(max_steps):
        r = float(np.linalg.norm(residual(u))) / ref
        if log:
            log(step, tau, r)
        if r <= rtol:
            return u, True
        diag, base = mass / tau, u
        out = newton(base, lambda v: residual(v) + diag * (v - base), lambda v, rhs: solve(v, rhs, diag), ref, max(rtol, 1e-3 * r), inner_it)
        if out is None:
            tau *= 0.2
            if tau < tau0 * 1e-9:
                return u, False
            continue
        u, tau = out, tau * 3.0
        if on_state:
            on_state(u)
    return u, float(np.linalg.norm(residual(u))) <= rtol * ref


def advance(u, a, b, equilibrium, halvings=3):
    """March the load parameter from ``a`` to ``b``: ``equilibrium(u, level, robust)`` returns the state or ``None``; the robust one is the last resort."""
    step, fails = b - a, 0
    while a < b - 1e-12:
        level = min(a + step, b)
        out = equilibrium(u, level, False)
        if out is None and fails < halvings:
            step, fails = step / 2, fails + 1
            continue
        if out is None:
            out = equilibrium(u, level, True)
            if out is None:
                return u, a, False
        u, a, fails = out, level, 0
        step = max(step, 1e-12) * 2
    return u, b, True


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", choices=("n20", "n30"), required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--budget-s", type=float, default=27000.0)
    ap.add_argument("--rtol", type=float, default=1e-6)
    a = ap.parse_args()
    t0 = time.time()

    def stamp(m):
        print(f"[{time.time() - t0:7.0f}s] {m}", flush=True)

    sys.path.insert(0, str(REPO / "tools"))
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t8_core as C8
    import l5tw_t8_run as R8
    import l5tw_t133_split as T133
    from scipy.sparse import coo_matrix

    lz = np.load(T133._p(a.tag)["loads"])
    mesh, asm, info = T133.solid_system(T133.RUN[a.tag], stamp)
    xs = np.asarray(mesh.coords_array, float)
    js = T133._match(lz["X"], xs)
    dpn, n = asm.dofs_per_node, asm.dofs_count
    _, free, f_cf0 = X5.rotating_system(asm, mesh, bp)
    free = np.asarray(free)
    mr, _, mv = asm._rust.assemble_m()
    nodal_m = C8.lumped_translational_mass(np.asarray(mr), np.asarray(mv), dpn, mesh.node_count)
    ksp = tuple(np.asarray(v) for v in C8.ksp_coo(nodal_m, dpn, bp.AXIS, X5.OMEGA))
    Ksp = coo_matrix((ksp[2], (ksp[0], ksp[1])), shape=(n, n)).tocsr()
    f_aero = np.zeros(n)
    mass = np.zeros(n)
    for d in range(3):
        f_aero[js * dpn + d] = lz["total"][:, d]
        mass[d::dpn] = nodal_m
    # the applied load of PRESET.md is the whole one, centrifugal and aerodynamic; with the aerodynamic part alone the round-off floor
    # of f_int (5e-3 N) sits at 1.06e-6 and a converged state is refused (first attempt, job 11802578)
    ref = float(np.linalg.norm((f_cf0 + f_aero)[free]))
    solver = R8.TangentSolver(asm, ksp)
    dofs = np.arange(n, dtype=np.int64)
    a.work.mkdir(parents=True, exist_ok=True)
    log_path = a.work / "march.json"
    doc = json.loads(log_path.read_text()) if log_path.exists() else {"mesh": info, "load_norm_N": ref, "states": []}
    stamp(f"{n} dofs, {len(free)} free, |f_cf0 + f_aero| {ref:.4e} N, |f_cf0| {np.linalg.norm(f_cf0[free]):.4e} N; resuming from {doc['states'][-1:] or 'zero'}")

    class Budget(Exception):
        pass

    def equilibrium(mu, lam):
        def full_residual(uf):
            u = np.zeros(n)
            u[free] = uf
            fint = np.asarray(asm._rust.assemble_fint(np.ascontiguousarray(u), True), float)
            return (fint - mu * f_cf0 + mu * (Ksp @ u) - lam * f_aero)[free]

        def solve(uf, rhs, diag=None):
            if time.time() - t0 > a.budget_s:
                raise Budget
            u = np.zeros(n)
            u[free] = uf
            v = mu * ksp[2]
            if diag is None:
                solver.ksp_triplets = (ksp[0], ksp[1], v)
            else:
                full = np.zeros(n)
                full[free] = diag
                solver.ksp_triplets = (np.concatenate([ksp[0], dofs]), np.concatenate([ksp[1], dofs]), np.concatenate([v, full]))
            b = np.zeros(n)
            b[free] = rhs
            return solver(u, b, free)[free]

        def run(uf, robust):
            tag = f"mu {mu:.4f} lam {lam:.4f}"
            if not robust:
                return newton(uf, full_residual, solve, ref, a.rtol, 14, log=lambda i, r: stamp(f"{tag} newton {i} residual {r:.3e} (LU {solver.n_factor})"))
            out, ok = pseudo_time(uf, full_residual, solve, mass[free], ref, a.rtol, 1e-2, 60, log=lambda i, tau, r: stamp(f"{tag} pseudo-time {i} tau {tau:.2e} residual {r:.3e}"),
                                  on_state=lambda v: np.save(a.work / "pseudo_last.npy", v))
            return out if ok else None

        return run

    def store(uf, mu, lam):
        name = f"u_mu{mu:.4f}_lam{lam:.4f}.npy"
        np.save(a.work / name, uf)
        doc["states"].append({"mu": mu, "lam": lam, "file": name, "t": time.time() - t0})
        log_path.write_text(json.dumps(doc, indent=1))
        u = np.zeros(n)
        u[free] = uf
        U = u.reshape(-1, dpn)[:, :3]
        k = int(np.argmax(xs[:, 2]))
        stamp(f"STATE mu {mu:.4f} lam {lam:.4f}: tip node u = {U[k].round(4).tolist()} m")

    last = doc["states"][-1] if doc["states"] else None
    u = np.load(a.work / last["file"]) if last else np.zeros(len(free))
    mu, lam = (last["mu"], last["lam"]) if last else (0.0, 0.0)
    try:
        for name, path in (("mu", MU_PATH), ("lam", LAM_PATH)):
            for target in path:
                start = mu if name == "mu" else lam
                if target <= start + 1e-12:
                    continue

                def eq(uf, level, robust, name=name):
                    out = equilibrium(level, 0.0)(uf, robust) if name == "mu" else equilibrium(1.0, level)(uf, robust)
                    if out is not None:
                        store(out, level if name == "mu" else 1.0, 0.0 if name == "mu" else level)
                    return out

                u, got, ok = advance(u, start, target, eq)
                if name == "mu":
                    mu = got
                else:
                    lam = got
                if not ok:
                    stamp(f"STOPPED at mu {mu:.4f} lam {lam:.4f}")
                    return 4
    except Budget:
        stamp(f"time budget reached at mu {mu:.4f} lam {lam:.4f}: resubmit to continue")
        return 3
    np.savez(a.work / "final.npz", X=xs, u=np.bincount(free, weights=u, minlength=n).reshape(-1, dpn))
    stamp("COMPLETE: mu = lam = 1")
    return 0


if __name__ == "__main__":
    sys.exit(main())
