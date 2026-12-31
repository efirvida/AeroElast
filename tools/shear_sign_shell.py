"""Nonlinear equilibrium of the whole shell blade and its tangent response to the flap, edge and moment increments; rule in logs/shell_shear_sign/PRESET_shell.md, ADDENDUM_2.md and ADDENDUM_3.md.

Usage: shear_sign_shell.py <chord divisions 20|30> <budget in s> [largest load step] [name of the run] [saved state to start from] [its load fraction]
"""
import json, os, sys, time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]

import numpy as np  # noqa: E402
from petsc4py import PETSc  # noqa: E402

SHARE = {"F": 0.115, "E": 0.245, "M": 0.023}
HUB, R = 3.97, 120.97


class Pattern:
    """COO triplets of one fixed sparsity to a PETSc matrix on the free degrees of freedom; the order is worked out once."""

    def __init__(self, asm, free, trip):
        r, c = (np.asarray(t).astype(np.int64) for t in trip[:2])
        new = np.full(asm.dofs_count, -1, np.int64)
        new[free] = np.arange(len(free))
        self.keep = np.flatnonzero((new[r] >= 0) & (new[c] >= 0))
        n = len(free)
        key, self.slot = np.unique(new[r[self.keep]] * n + new[c[self.keep]], return_inverse=True)
        self.col = (key % n).astype(PETSc.IntType)
        self.ptr = np.r_[0, np.cumsum(np.bincount(key // n, minlength=n))].astype(PETSc.IntType)
        self.mirror = np.searchsorted(key, (key % n) * n + key // n)
        if not (key[self.mirror] == (key % n) * n + key // n).all():
            raise ValueError("the sparsity is not symmetric")
        self.n, self.comm = n, asm.comm

    def values(self, trip, symmetric=False):
        v = np.bincount(self.slot, np.asarray(trip[2])[self.keep], len(self.col))
        return 0.5 * (v + v[self.mirror]) if symmetric else v

    def matrix(self, trip, symmetric=False):
        v = self.values(trip, symmetric)
        A = PETSc.Mat().createAIJ((self.n, self.n), csr=(self.ptr, self.col, v), comm=self.comm)
        if symmetric:
            A.setOption(PETSc.Mat.Option.SYMMETRIC, True)
        return A


class Factor:
    """MUMPS factorisation of one tangent, kept for several right-hand sides."""

    def __init__(self, asm, free, trip, pattern, symmetric=False):
        self.A, self.pattern, self.symmetric = pattern.matrix(trip, symmetric), pattern, symmetric
        self.ksp = PETSc.KSP().create(asm.comm)
        self.ksp.setOperators(self.A)
        self.ksp.setType("preonly")
        self.ksp.getPC().setType("cholesky" if symmetric else "lu")
        self.ksp.getPC().setFactorSolverType("mumps")
        PETSc.Options()["mat_mumps_icntl_24"] = 1  # null pivots are reported; the inertia count needs it
        self.free, self.n = free, asm.dofs_count

    def update(self, trip):
        """New values in the same sparsity: the ordering is kept, only the numerical factorisation is repeated."""
        p = self.pattern
        self.A.setValuesCSR(p.ptr, p.col, p.values(trip, self.symmetric))
        self.A.assemble()
        self.ksp.setOperators(self.A)

    def solve_near(self, trip, f, its=40):
        """Solve with the new tangent by GMRES on the factorisation kept from an earlier one; refactorise when that is not enough. True second value = refactorised."""
        k = self.ksp
        self.update(trip)
        k.setType("gmres")
        k.setGMRESRestart(its)
        k.setNormType(PETSc.KSP.NormType.UNPRECONDITIONED)
        k.setPCSide(PETSc.PC.Side.RIGHT)
        k.setTolerances(rtol=1e-6, atol=0.0, max_it=its)
        k.getPC().setReusePreconditioner(True)
        u = self.solve(f)
        if k.getConvergedReason() > 0:
            return u, False
        k.getPC().setReusePreconditioner(False)
        k.setOperators(self.A)
        u = self.solve(f)
        if k.getConvergedReason() <= 0:
            raise RuntimeError(f"linear solve failed: {k.getConvergedReason()}")
        return u, True

    def negatives(self):
        self.ksp.setUp()
        return int(self.ksp.getPC().getFactorMatrix().getInertia()[0])

    def solve(self, f):
        b, x = self.A.createVecRight(), self.A.createVecLeft()
        b.setArray(f[self.free])
        self.ksp.solve(b, x)
        u = np.zeros(self.n)
        u[self.free] = x.getArray()
        return u

    def close(self):
        self.ksp.destroy()
        self.A.destroy()


def rigid_angle(P, U):
    """RDzr [deg] of the best-fit rigid rotation of a node set."""
    a, b = P - P.mean(0), (P + U) - (P + U).mean(0)
    w, _, vt = np.linalg.svd(a.T @ b)
    Rm = vt.T @ np.diag([1, 1, np.sign(np.linalg.det(vt.T @ w.T))]) @ w.T
    t = np.arccos(np.clip((np.trace(Rm) - 1) / 2, -1, 1))
    if t < 1e-12:
        return 0.0
    ax = np.array([Rm[2, 1] - Rm[1, 2], Rm[0, 2] - Rm[2, 0], Rm[1, 0] - Rm[0, 1]]) / (2 * np.sin(t))
    return float(np.degrees(4 * np.arctan(np.tan(t / 4) * ax[2])))


def main(n, budget, step, name, start=None, start_load=0.0):
    import l5tw_t5d_core as C5D
    import l5tw_t133_split as T
    from corotational_shell import CorotationalShell, newton, settle
    from l7k_shell import min_norm
    from l7l_rings import mesh_rings, skin_wall_edges
    from scipy.spatial import cKDTree
    from te_states_shell import SIZING

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from tests.support import v2_blade as V

    t0 = time.time()
    say = lambda *a: print(f"[{time.time() - t0:6.0f}s]", *a, flush=True)  # noqa: E731
    mesh, props = V.build_v2_blade(0.25, skin_reference="mid", chord_divisions=n, **SIZING)
    X = np.asarray(mesh.coords_array, float)
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
    idx = lambda s: np.array(sorted(mesh.node_id_to_index[i] for i in mesh.get_node_set(s).node_ids))  # noqa: E731
    skin, web, root = np.unique(skin_wall_edges(mesh)), idx("allWebNods"), idx("RootNodes")
    nd = asm.dofs_count
    free = np.setdiff1d(np.arange(nd), (root[:, None] * 6 + np.arange(6)).ravel())
    zmin = X[:, 2].min()
    d = np.load(T._p(f"n{n}")["loads"])
    XL = C5D.to_blade_frame_points(d["X"], T.PRECONE, (0.0, 0.0, -HUB))
    XL[:, 2] += zmin - XL[:, 2].min() if abs(zmin - XL[:, 2].min()) > 1.0 else 0.0
    dist, near = cKDTree(X).query(XL)
    say(f"N{n}: {len(X)} nodes, {nd} dofs, z {zmin:.3f}..{X[:, 2].max():.3f}; stored nodes {len(XL)}, largest mismatch {dist.max():.2e} m")
    if dist.max() > 1e-4 or len(np.unique(near)) != len(near):
        raise SystemExit("the stored load does not belong to this mesh")
    prod = {k: np.zeros_like(X) for k in ("total", "F", "E", "M")}
    for k in prod:
        prod[k][near] = C5D.to_blade_frame_vectors(d[k], T.PRECONE)

    rings, caps, where = [r for r in mesh_rings(mesh) if np.isin(r, skin).sum() >= 8], [], []
    for r in rings:
        s, j = r[np.isin(r, skin)], r[np.isin(r, skin) & np.isin(r, web)]
        if len(j) < 4:
            continue
        P = X[s, :2] - X[s, :2].mean(0)
        ax = np.linalg.eigh(P.T @ P)[1][:, -1]
        c, cj = X[s, :2] @ ax, X[j, :2] @ ax
        sel = s[(c >= cj.min() - 1e-6) & (c <= cj.max() + 1e-6)]
        caps.append(sel)
        where.append((X[r, 2].mean(), r[np.isin(r, web)]))
    zr = np.array([w[0] for w in where])
    owner = np.abs(X[:, 2][:, None] - zr[None]).argmin(1)

    def to_caps(f):
        g = np.zeros_like(f)
        for k, sel in enumerate(caps):
            m = np.flatnonzero((owner == k) & (np.abs(f).sum(1) > 0))
            if len(m):
                c0 = X[sel].mean(0)
                g[sel] += min_norm(X[sel] - c0, f[m].sum(0), np.cross(X[m] - c0, f[m]).sum(0))
        a, b = np.r_[f.sum(0), np.cross(X, f).sum(0)], np.r_[g.sum(0), np.cross(X, g).sum(0)]
        assert np.linalg.norm(a - b) < 1e-6 * np.linalg.norm(a), (a, b)
        return g

    def vec(f):
        v = np.zeros(nd)
        for i in range(3):
            v[i::6] = f[:, i]
        return v

    cap = {k: vec(to_caps(v)) for k, v in prod.items()}
    inc = {k: s * cap[k] for k, s in SHARE.items()}
    xyz = lambda u: np.column_stack([u[i::6] for i in range(3)])  # noqa: E731
    angle = lambda u: np.array([rigid_angle(X[w], xyz(u)[w]) for _, w in where])  # noqa: E731
    span = (zr - zmin + HUB) / R
    at = lambda v: [round(float(np.interp(x, span, v)), 4) for x in (0.4, 0.6, 0.8, 0.9)]  # noqa: E731

    def response(fac, u0, loads):
        """Central difference of the box angle along the tangent response."""
        out = {}
        for k, f in loads.items():
            du = fac.solve(f)
            e = 0.05
            out[k] = (angle(u0 + e * du) - angle(u0 - e * du)) / (2 * e)
        return out

    zero = np.zeros(nd)
    k0 = asm._rust.assemble_k()
    lin = Factor(asm, free, k0, Pattern(asm, free, k0))
    L = response(lin, zero, inc)
    Lp = response(lin, zero, {k: s * vec(prod[k]) for k, s in SHARE.items()})
    ul = lin.solve(cap["total"])
    lin.close()
    shell = CorotationalShell(asm, X)
    rest = shell.evaluate(shell.rest(), tangent=True)[1]
    pattern = Pattern(asm, free, rest)
    kt = Factor(asm, free, rest, pattern)
    L0 = response(kt, zero, inc)
    g1 = max(float(np.abs(L0[k] - L[k]).max() / np.abs(L[k]).max()) for k in L)
    say(f"G1 {g1:.2e}; tip of the linear mean {xyz(ul)[np.argmax(X[:, 2])].round(3)}")
    for k in L:
        say(f"linear {k} caps {at(L[k])} production loading {at(Lp[k])}  (0.4 0.6 0.8 0.9 R, deg)")

    rec = {"n": n, "G1": g1, "r_R": span.tolist(), "linear": {k: v.tolist() for k, v in L.items()}, "linear_production": {k: v.tolist() for k, v in Lp.items()}, "states": [], "failures": []}
    out = REPO / f"logs/shell_shear_sign/shell_n{n}_{name}.json"
    keep = Path(os.environ["SCRATCH"]) / "shear_sign_shell"
    keep.mkdir(exist_ok=True)
    F, fn = cap["total"], np.linalg.norm(cap["total"][free])
    kt.close()
    count = {"solve": 0, "refactor": 0, "inertia": 0}
    lu, ldl = Factor(asm, free, rest, pattern), Factor(asm, free, rest, pattern, symmetric=True)
    lu.ksp.setUp()

    def solve(K, r):
        count["solve"] += 1
        du, again = lu.solve_near(K, r)
        count["refactor"] += again
        return du

    def negatives(K):
        count["inertia"] += 1
        ldl.update(K)
        return ldl.negatives()

    def log(v):
        say(f"      eta {shell.eta:.3f} residual {v:.2e} largest local rotation {np.degrees(shell.local_rotation):.1f} deg")

    stable0 = negatives(rest)
    known = keep / "n20_0.0797.npz"
    past = negatives(shell.evaluate(tuple(np.load(known)[k] for k in "xR"), tangent=True)[1]) if n == 20 else None
    rec["G5_check"] = {"rest": stable0, "n20_0.0797": past}
    say(f"G5 negative eigenvalues: at rest {stable0}, at the saved state 0.0797 {past}")

    state, lam, dlam, eta = shell.rest(), 0.0, min(step, 0.03), 0.5
    if start:
        q = np.load(start)
        state, lam, dlam, eta = (q["x"], q["R"]), start_load, step, 2.0
        rec["start"] = {"file": str(start), "load": lam}
        say(f"start from {start} at load fraction {lam}")
    goals = [float(g) for g in os.environ.get("SHEAR_GOALS", "0.0625 0.15 0.30 0.50 0.75 1.0").split()]  # loads where a stable state is sought
    for goal in goals:
        if goal < lam - 1e-9:
            continue
        while lam < goal - 1e-12:
            if time.time() - t0 > budget or dlam < 1e-4 or eta > 1e4:
                out.write_text(json.dumps(rec) + "\n")
                say(f"end at load fraction {lam:.4f}, step {dlam:.1e}, eta {eta:.1e}, {count}")
                return
            neg = negatives(shell.evaluate(state, tangent=True)[1])
            shell.hold(state, eta)
            while neg and negatives(shell.evaluate(state, tangent=True)[1]):
                eta *= 2
                shell.hold(state, eta)
            nxt = goal if goal - lam < 1.3 * dlam else lam + dlam
            new, hist = newton(shell, state, nxt * F, solve, free, fn, tol=1e-4, max_it=10, log=log)
            shell.eta = 0.0
            ok = hist[-1] <= 1e-4
            say(f"  {lam:.4f} -> {nxt:.4f} eta {eta:.3f} negative {neg} iterations {len(hist)} {'ok' if ok else 'FAILED'} {count}")
            if ok:
                state, lam, dlam = new, nxt, min(step, 1.3 * dlam)
                eta = max(eta / 1.5, 0.2) if not neg else eta
                np.savez_compressed(keep / f"n{n}_{name}_last.npz", x=state[0], R=state[1], load=lam)
            else:
                dlam, eta = 0.5 * dlam, 4 * eta
        tol = min(1e-7, 1e-6 * lam)
        rest_, hist = settle(shell, state, lam * F, solve, negatives, free, fn, eta, tol, log=log, note=lambda i, k, e: say(f"    settling at {lam:.4f}: step {i}, {k} negative eigenvalues, eta {e:.3f}, {count}"),
                             save=lambda q: np.savez_compressed(keep / f"n{n}_{name}_settling.npz", x=q[0], R=q[1], load=lam))
        if hist is None:
            rec["failures"].append({"goal": goal, "why": "no stable static state found"})
            say(f"NO STATIC STATE at {goal}")
            continue
        state = rest_
        kt = Factor(asm, free, shell.evaluate(state, tangent=True)[1], pattern)
        u = np.zeros(nd)
        u.reshape(-1, 6)[:, :3] = state[0] - X
        N = response(kt, u, inc)
        kt.close()
        tip = xyz(u)[np.argmax(X[:, 2])]
        rec["states"].append({"load": lam, "residual": hist[-1] / lam, "tip": tip.tolist(), "local_rotation_deg": float(np.degrees(shell.local_rotation)), "mean_angle": angle(u).tolist(), **{k: v.tolist() for k, v in N.items()}})
        np.savez_compressed(keep / f"n{n}_{name}_{lam:.4f}.npz", x=state[0], R=state[1])
        out.write_text(json.dumps(rec) + "\n")
        say(f"load {lam:.4f} stable, residual/applied {hist[-1] / lam:.1e}, tip {tip.round(3)} | E {at(N['E'])} F {at(N['F'])} M {at(N['M'])}")
    say(f"end at load fraction {lam:.4f} {count}")


if __name__ == "__main__":
    main(int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 0.05, sys.argv[4] if len(sys.argv) > 4 else "damped", sys.argv[5] if len(sys.argv) > 5 else None, float(sys.argv[6]) if len(sys.argv) > 6 else 0.0)
