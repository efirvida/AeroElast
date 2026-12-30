"""Nonlinear equilibrium of the whole shell blade and its tangent response to the flap, edge and moment increments; rule in logs/shell_shear_sign/PRESET_shell.md and ADDENDUM_1.md.

Usage: shear_sign_shell.py <chord divisions 20|30> <budget in s> [first step]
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


class Factor:
    """MUMPS factorisation of one tangent, kept for several right-hand sides."""

    def __init__(self, asm, free, trip):
        r, c, v = (np.asarray(t) for t in trip)
        A = asm._coo_to_petsc(r.astype(np.int64), c.astype(np.int64), v.astype(float))
        s = PETSc.IS().createGeneral(free.astype(PETSc.IntType), comm=asm.comm)
        self.A = A.createSubMatrix(s, s)
        A.destroy()
        self.ksp = PETSc.KSP().create(asm.comm)
        self.ksp.setOperators(self.A)
        self.ksp.setType("preonly")
        self.ksp.getPC().setType("lu")
        self.ksp.getPC().setFactorSolverType("mumps")
        self.free, self.n = free, asm.dofs_count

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


def main(n, budget, step):
    import l5tw_t5d_core as C5D
    import l5tw_t133_split as T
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
    fint = lambda u: np.asarray(asm._rust.assemble_fint(np.ascontiguousarray(u), True))  # noqa: E731
    lin = Factor(asm, free, asm._rust.assemble_k())
    L = response(lin, zero, inc)
    Lp = response(lin, zero, {k: s * vec(prod[k]) for k, s in SHARE.items()})
    ul = lin.solve(cap["total"])
    lin.close()
    kt = Factor(asm, free, asm._rust.assemble_kt(zero))
    L0 = response(kt, zero, inc)
    g1 = max(float(np.abs(L0[k] - L[k]).max() / np.abs(L[k]).max()) for k in L)
    say(f"G1 {g1:.2e}; tip of the linear mean {xyz(ul)[np.argmax(X[:, 2])].round(3)}")
    for k in L:
        say(f"linear {k} caps {at(L[k])} production loading {at(Lp[k])}  (0.4 0.6 0.8 0.9 R, deg)")

    rec = {"n": n, "G1": g1, "r_R": span.tolist(), "linear": {k: v.tolist() for k, v in L0.items()}, "linear_production_element": {k: v.tolist() for k, v in L.items()}, "linear_production": {k: v.tolist() for k, v in Lp.items()}, "states": [], "failures": []}
    out = REPO / f"logs/shell_shear_sign/shell_n{n}.json"
    keep = Path(os.environ["SCRATCH"]) / "shear_sign_shell"
    keep.mkdir(exist_ok=True)
    s1 = ((X[:, 2] - zmin) / 117) ** 2
    q = {"flap": np.zeros(nd), "edge": np.zeros(nd)}
    q["flap"][1::6], q["flap"][3::6] = s1, -2 * (X[:, 2] - zmin) / 117**2
    q["edge"][0::6], q["edge"][4::6] = s1, 2 * (X[:, 2] - zmin) / 117**2
    tan = Factor(asm, np.arange(nd), asm._rust.assemble_kt(q["flap"]))  # never factorised, only multiplied
    rec["G5"] = {}
    for k, v in q.items():
        b, y = tan.A.createVecRight(), tan.A.createVecLeft()
        b.setArray(v)
        tan.A.mult(b, y)
        ref = y.getArray().copy()
        rec["G5"][k] = [float(np.linalg.norm((fint(q["flap"] + e * v) - fint(q["flap"] - e * v)) / (2 * e) - ref) / np.linalg.norm(ref)) for e in (1e-1, 1e-2, 1e-3)]
    tan.close()
    say("G5 tangent against differences (steps 0.1, 0.01, 0.001 m):", rec["G5"])
    F, fn = cap["total"], np.linalg.norm(cap["total"][free])
    u, lam, dlam = zero, 0.0, step
    while lam < 1 - 1e-12 and dlam > 1e-3 and time.time() - t0 < budget:
        goal = min(1.0, lam + dlam)
        w = u + kt.solve((goal - lam) * F)
        ok, hist = False, []
        for it in range(25):
            r = fint(w) - goal * F
            res = float(np.linalg.norm(r[free]) / (goal * fn))
            hist.append(res)
            if res * goal <= 1e-7:
                ok = True
                break
            if not np.isfinite(res) or res > 1e6 or time.time() - t0 > budget:
                break
            fac = Factor(asm, free, asm._rust.assemble_kt(np.ascontiguousarray(w)))
            du = fac.solve(-r)
            fac.close()
            a, g0 = 1.0, float(du[free] @ r[free])
            for _ in range(5):  # keep the residual along the step from reversing with more than 0.8 of its start
                g1a = float(du[free] @ (fint(w + a * du) - goal * F)[free])
                if np.isfinite(g1a) and abs(g1a) <= 0.8 * abs(g0):
                    break
                a *= 0.5
            w = w + a * du
        if not ok:
            e = (np.where(np.isin(np.arange(nd), free), r, 0).reshape(-1, 6)[:, :3] ** 2).sum(1)
            q = int(np.argmax(e))
            rec["failures"].append({"goal": goal, "residuals": hist, "z": float(X[q, 2]), "on_web": bool(q in web), "on_cap": bool(any(q in c for c in caps)), "xyz": X[q].tolist()})
            say(f"FAILED at {goal:.4f}: residuals {hist[0]:.1e} .. {hist[-1]:.1e} ({len(hist)}), largest at z {X[q, 2]:.2f} web {q in web}")
            dlam *= 0.5
            continue
        kt.close()
        u, lam = w, goal
        kt = Factor(asm, free, asm._rust.assemble_kt(np.ascontiguousarray(u)))
        N = response(kt, u, inc)
        tip = xyz(u)[np.argmax(X[:, 2])]
        rec["states"].append({"load": lam, "residual": res, "iterations": len(hist), "tip": tip.tolist(), "mean_angle": angle(u).tolist(), **{k: v.tolist() for k, v in N.items()}})
        np.save(keep / f"n{n}_{lam:.4f}.npy", u)
        out.write_text(json.dumps(rec) + "\n")
        say(f"load {lam:.4f} it {len(hist)} tip {tip.round(3)} | E {at(N['E'])} F {at(N['F'])} M {at(N['M'])}")
        dlam = dlam * 1.5 if len(hist) <= 6 else dlam
    out.write_text(json.dumps(rec) + "\n")
    say(f"end at load fraction {lam:.4f}")


if __name__ == "__main__":
    main(int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 0.02)
