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


def energy_step(u, du, R, residual, slack=0.5):
    """The state ``u + s du`` with ``s`` in (0, 1] near the minimum of the energy along ``du``, and its residual.

    The slope of the energy is ``g(s) = du . R(u + s du)``. The full step is taken unless it goes past the minimum by more than
    ``slack`` of the initial slope; then the zero of ``g`` is found (Brent). No search when ``du`` is not a descent
    direction, which means a tangent that is not positive definite.
    """
    trial = u + du
    Rt = residual(trial)
    g0, g1 = float(du @ R), float(du @ Rt)
    if not g0 < 0.0 or not np.isfinite(g1) or g1 <= slack * -g0:
        return trial, Rt
    from scipy.optimize import brentq

    known = {0.0: g0, 1.0: g1}
    best = brentq(lambda s: known[s] if s in known else float(du @ residual(u + s * du)), 0.0, 1.0, xtol=1e-4, rtol=1e-3)
    trial = u + best * du
    return trial, residual(trial)


def newton(u0, residual, solve, ref, rtol, max_it, log=None, grow=1e3, keep=0.0):
    """Newton iterations; ``None`` when they do not converge.

    ``keep`` > 0 reuses the factorised tangent while each iteration lowers the residual below ``keep`` times the previous one:
    a tangent of the blade costs 60 s and a residual 1.4 s. The converged state is the same, only the path to it differs.
    ``max_it`` counts tangents.
    """
    u, R = u0.copy(), residual(u0)
    r = float(np.linalg.norm(R))
    fresh, tangents, it = True, 0, 0
    while True:
        if log:
            log(it, r / ref)
        if r <= rtol * ref:
            return u
        if fresh and tangents >= max_it:
            return None
        tangents += fresh
        # The residual norm is no guide: a membrane-dominated shell goes through |R| 25 times larger before it converges, and a
        # soft panel is overshot by a step whose residual was already small. The energy is (dead loads, conservative problem).
        du = solve(u, -R) if fresh or not keep else solve.again(-R)
        trial, Rt = energy_step(u, du, R, residual)
        rt = float(np.linalg.norm(Rt))
        it += 1
        if not np.isfinite(rt) or rt > grow * max(ref, r):
            return None
        if not fresh and rt > r:  # the old tangent is worn out: drop the step and refresh
            fresh = True
            continue
        fresh = not keep or rt > keep * r
        u, R, r = trial, Rt, rt


class _Shifted:
    """``solve`` of the pseudo-time step: the same tangent plus ``diag``."""

    def __init__(self, solve, diag):
        self.solve, self.diag = solve, diag

    def __call__(self, u, rhs):
        return self.solve(u, rhs, self.diag)

    def again(self, rhs):
        return self.solve.again(rhs)


def minimise(u0, residual, solve, ref, rtol, tangents=4, per_tangent=60, memory=30, log=None):
    """Equilibrium as the minimum of the energy: L-BFGS preconditioned with a factorised tangent; ``None`` if it is not reached.

    Newton on a thin shell alternates between bending a soft panel and repairing the membrane strain that the bending spoiled, with
    a new tangent each time. Here the repair reuses one factorisation and the memory of the previous steps, at the cost of a residual
    per iteration. The equations and the convergence test are those of ``newton``.
    """
    u, R = u0.copy(), residual(u0)
    count = 0
    for _ in range(tangents):
        if np.linalg.norm(R) <= rtol * ref:
            return u
        solve(u, -R)  # factorises the tangent at u
        pairs = []
        for _ in range(per_tangent):
            r = float(np.linalg.norm(R))
            if log:
                log(count, r / ref)
            if r <= rtol * ref:
                return u
            q, alphas = R.copy(), []
            for s, y, rho in reversed(pairs):
                alphas.append(rho * float(s @ q))
                q -= alphas[-1] * y
            d = solve.again(q)
            for (s, y, rho), alpha in zip(pairs, reversed(alphas), strict=True):
                d += (alpha - rho * float(y @ d)) * s
            if not float(d @ R) > 0.0:
                if not pairs:
                    return None  # the tangent is not positive definite: not a minimum
                pairs = []
                continue
            trial, Rt = energy_step(u, -d, R, residual, slack=0.9)
            if not np.all(np.isfinite(Rt)):
                return None
            s, y = trial - u, Rt - R
            sy = float(s @ y)
            if sy > 1e-12 * np.linalg.norm(s) * np.linalg.norm(y):
                pairs = (pairs + [(s, y, 1.0 / sy)])[-memory:]
            u, R = trial, Rt
            count += 1
    return u if np.linalg.norm(R) <= rtol * ref else None


def pseudo_time(u0, residual, solve, mass, ref, rtol, tau0, max_steps, log=None, inner_it=12, on_state=None, keep=0.0):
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
        shifted = _Shifted(solve, diag)
        out = newton(base, lambda v: residual(v) + diag * (v - base), shifted, ref, max(rtol, 1e-3 * r), inner_it, keep=keep)
        if out is None:
            tau *= 0.2
            if tau < tau0 * 1e-9:
                return u, False
            continue
        u, tau = out, tau * 3.0
        if on_state:
            on_state(u)
    return u, float(np.linalg.norm(residual(u))) <= rtol * ref


def advance(u, a, b, equilibrium, halvings=3, before=None):
    """March the load parameter from ``a`` to ``b``: ``equilibrium(u, level, robust)`` returns the state or ``None``; the robust one is the last resort.

    A step starts from the line through the last two states; ``before`` is the ``(level, state)`` that precedes ``u``.
    """
    step, fails = b - a, 0
    while a < b - 1e-12:
        level = min(a + step, b)
        # never further than the last step itself: beyond a snap of a panel the line leads nowhere
        start = u if before is None else u + (u - before[1]) * min(1.0, (level - a) / (a - before[0]))
        out = equilibrium(start, level, False)
        if out is None and fails < halvings:
            step, fails = step / 2, fails + 1
            continue
        if out is None:
            out = equilibrium(u, level, True)
            if out is None:
                return u, a, False
        before, u, a, fails = (a, u), out, level, 0
        step = max(step, 1e-12) * 2
    return u, b, True


class Factorised:
    """``(K_T(u) + mu K_SP + diag) du = rhs`` on the free DOFs, MUMPS; ``again`` reuses the last factorisation.

    ``K_T`` is kept between calls at the same state, so a new ``diag`` (another pseudo-time step) costs a factorisation only.
    """

    def __init__(self, asm, free, ksp_triplets, mu, deadline, budget, counts):
        self.asm, self.free, self.triplets, self.mu = asm, free, ksp_triplets, mu
        self.deadline, self.budget, self.counts = deadline, budget, counts
        self.at = self.matrix = self.ksp = None

    def __call__(self, uf, rhs, diag=None):
        from petsc4py import PETSc

        if time.time() > self.deadline:
            raise self.budget
        if self.at is None or not np.array_equal(self.at, uf):
            u = np.zeros(self.asm.dofs_count)
            u[self.free] = uf
            r, c, v = self.asm._rust.assemble_kt(np.ascontiguousarray(u))
            rows, cols, vals = self.triplets
            full = self.asm._coo_to_petsc(np.concatenate([np.asarray(r, np.int64), rows]), np.concatenate([np.asarray(c, np.int64), cols]),
                                          np.concatenate([np.asarray(v, float), self.mu * vals]))
            index = PETSc.IS().createGeneral(self.free.astype(PETSc.IntType))
            self.matrix, self.at = full.createSubMatrix(index, index), uf.copy()
            full.destroy()
            self.counts[0] += 1
        A = self.matrix.copy()
        if diag is not None:
            shift = A.createVecLeft()
            shift.setArray(diag)
            A.setDiagonal(shift, addv=PETSc.InsertMode.ADD_VALUES)
            A.assemble()
        if self.ksp is not None:
            self.ksp.destroy()
        self.ksp = PETSc.KSP().create()
        self.ksp.setOperators(A)
        self.ksp.setType("preonly")
        self.ksp.getPC().setType("lu")
        self.ksp.getPC().setFactorSolverType("mumps")
        self.ksp.setErrorIfNotConverged(True)
        return self.again(rhs)

    def again(self, rhs):
        x, b = self.ksp.getOperators()[0].createVecs()
        b.setArray(rhs)
        self.ksp.solve(b, x)
        return x.getArray().copy()


#: an iteration that lowers the residual by this factor keeps its tangent
KEEP = 0.5


def march(u, level, eq, path=MU_PATH, before=None):
    """``advance`` through the levels of ``path`` above ``level``; ``before`` is the state before the first one, for the extrapolated start."""
    for target in path:
        if target <= level + 1e-12:
            continue
        old = (level, u)
        u, level, ok = advance(u, level, target, eq, before=before)
        if not ok:
            return u, level, False
        before = old
    return u, level, True


def same_path(doc, together, work):
    """Refuse to continue states of the other load path; a log written before the option existed is of the first path."""
    if doc.setdefault("together", False if doc["states"] else together) != together:
        raise SystemExit(f"{work} holds the states of the other load path")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", choices=("n20", "n30"), required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--budget-s", type=float, default=27000.0)
    ap.add_argument("--rtol", type=float, default=1e-6)
    ap.add_argument("--together", action="store_true", help="both loads in proportion (PRESET_2.md) instead of centrifugal first; needs its own --work")
    ap.add_argument("--robust", action="store_true", help="pseudo-time at once, without trying Newton and the minimiser: it follows a panel that snaps")
    a = ap.parse_args()
    t0 = time.time()

    def stamp(m):
        print(f"[{time.time() - t0:7.0f}s] {m}", flush=True)

    sys.path.insert(0, str(REPO / "tools"))
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t8_core as C8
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
    counts = [0]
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

        solve = Factorised(asm, free, ksp, mu, t0 + a.budget_s, Budget, counts)

        def run(uf, robust):
            tag = f"mu {mu:.4f} lam {lam:.4f}"
            robust = robust or a.robust
            if not robust and a.together:
                # the aerodynamic load bends the whole blade: Newton does that in a few tangents, the minimiser in hundreds of residuals
                out = newton(uf, full_residual, solve, ref, a.rtol, 12, log=lambda i, r: stamp(f"{tag} newton {i} residual {r:.3e} (tangents {counts[0]})"))
                if out is not None:
                    return out
            if not robust:
                return minimise(uf, full_residual, solve, ref, a.rtol, log=lambda i, r: stamp(f"{tag} minimise {i} residual {r:.3e} (tangents {counts[0]})") if i % 10 == 0 else None)
            out, ok = pseudo_time(uf, full_residual, solve, mass[free], ref, a.rtol, 1e-2, 200, keep=KEEP, log=lambda i, tau, r: stamp(f"{tag} pseudo-time {i} tau {tau:.2e} residual {r:.3e}"),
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

    def previous(name, level):
        """The state before ``level`` on the same branch of the path, for the extrapolated start."""
        on = [s for s in doc["states"] if (s["lam"] == 0.0 if name == "mu" else s["mu"] == 1.0) and s[name] < level - 1e-12]
        return (on[-1][name], np.load(a.work / on[-1]["file"])) if on else None

    same_path(doc, a.together, a.work)
    last = doc["states"][-1] if doc["states"] else None
    u = np.load(a.work / last["file"]) if last else np.zeros(len(free))
    mu, lam = (last["mu"], last["lam"]) if last else (0.0, 0.0)
    try:
        if a.together:

            def both(uf, level, robust):
                out = equilibrium(level, level)(uf, robust)
                if out is not None:
                    store(out, level, level)
                return out

            on = [s for s in doc["states"] if s["mu"] < mu - 1e-12]
            u, mu, ok = march(u, mu, both, path=LAM_PATH, before=(on[-1]["mu"], np.load(a.work / on[-1]["file"])) if on else None)
            lam = mu
            if not ok:
                stamp(f"STOPPED at mu = lam = {mu:.4f}")
                return 4
        for name, path in () if a.together else (("mu", MU_PATH), ("lam", LAM_PATH)):
            for target in path:
                start = mu if name == "mu" else lam
                if target <= start + 1e-12:
                    continue

                def eq(uf, level, robust, name=name):
                    out = equilibrium(level, 0.0)(uf, robust) if name == "mu" else equilibrium(1.0, level)(uf, robust)
                    if out is not None:
                        store(out, level if name == "mu" else 1.0, 0.0 if name == "mu" else level)
                    return out

                u, got, ok = advance(u, start, target, eq, before=previous(name, start))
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
