"""Linear and nonlinear equilibrium of the outer blade alone under its production load; rule in logs/tip_nonlinear/PRESET.md.

Usage: tip_nonlinear.py <20|30> <clamp height, m> <budget, s> [largest load step] [highest load fraction]   (stable states are saved in $SCRATCH/tip_nonlinear)
"""
import json
import os
import sys
import time
from pathlib import Path

import shear_sign_shell as S
import numpy as np
from scipy.spatial.transform import Rotation
from shear_sign_shell import REPO, Factor, Pattern


def main():
    n, clamp, budget = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    step = float(sys.argv[4]) if len(sys.argv) > 4 else 0.05
    highest = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
    import l5tw_t5d_core as C5D
    import l5tw_t133_split as T
    from corotational_shell import CorotationalShell, newton, settle
    from scipy.spatial import cKDTree
    from te_states_shell import SIZING

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh.gmsh_blade import add_tip_cap, inset, mesh_from_arrays
    from aeroelast.elements import ElementFamily
    from aeroelast.models.blade.model import build_rust_properties
    from tests.support import v2_blade as V

    t0 = time.time()
    say = lambda *a: print(f"[{time.time() - t0:6.0f}s]", *a, flush=True)  # noqa: E731
    raw = V.load_raw(0.25, chord_divisions=n, **SIZING)
    mesh, _ = mesh_from_arrays(add_tip_cap(raw, inset(raw)), "mid", renumber="rcm")  # with the tip cap of the coupled runs; `build_v2_blade` leaves the tip open
    props = build_rust_properties(mesh.numad_mesh_data)
    X = np.asarray(mesh.coords_array, float)
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
    nd = asm.dofs_count
    zmin = X[:, 2].min()
    d = np.load(T._p(f"n{n}")["loads"])
    XL = C5D.to_blade_frame_points(d["X"], T.PRECONE, (0.0, 0.0, -S.HUB))
    XL[:, 2] += zmin - XL[:, 2].min() if abs(zmin - XL[:, 2].min()) > 1.0 else 0.0
    dist, near = cKDTree(X).query(XL)
    if dist.max() > 1e-4 or len(np.unique(near)) != len(near):
        raise SystemExit("the stored load does not belong to this mesh")
    f3 = np.zeros_like(X)
    f3[near] = C5D.to_blade_frame_vectors(d["total"], T.PRECONE)

    near_origin = X - X[X[:, 2] > clamp].mean(0)  # small coordinates: at 110 m from the origin their round-off alone leaves a residual of 1e-5 of a 2 % load
    shell = CorotationalShell(asm, near_origin)
    held = X[:, 2] <= clamp + 1e-9
    kept = []
    for k, nodes, dofs, Ke, Xc in shell.groups:
        e = ~held[nodes].all(1)
        kept.append((k, nodes[e], dofs[e], Ke[e], Xc[e]))
    shell.groups = kept
    used = np.unique(np.concatenate([g[1].ravel() for g in kept]))
    free_nodes = used[~held[used]]
    free = (free_nodes[:, None] * 6 + np.arange(6)).ravel()
    f3[held] = 0.0
    F = np.zeros(nd)
    for i in range(3):
        F[i::6] = f3[:, i]
    fn = np.linalg.norm(F[free])
    say(f"N{n} clamp {clamp}: {sum(len(g[1]) for g in kept)} elements, {len(free)} free dofs, load {f3.sum(0).round(0)} N")

    from aeroelast.solvers.bem import fsi_participant as fp
    from aeroelast.solvers.bem.box_cut import BoxCut

    index = mesh.node_id_to_index
    cap_nodes = np.array([index[i] for e in mesh.element_sets["TipCapEls"].elements for i in e.node_ids])
    top = float(X[cap_nodes, 2].min())
    box = BoxCut(X, fp.skin_corner_rows(mesh), fp.web_junction_edges(mesh, mesh), np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0]), top)
    whole = np.array([[-np.inf, np.inf]] * 2)
    heights = np.r_[np.arange(np.ceil(clamp) + 1, 112.1, 1.0), 112.6, 113.0, 113.6, 114.0, 114.6, 115.0, 115.6, 116.0, 116.4, top]
    heights = np.unique(np.r_[heights, 105.0, 110.0])
    cuts = [(box.contour(h), box.contour(h, whole)) for h in heights]
    say(f"webs {box.full_heights[[0, -1]].round(2)}, box read up to {box.box_end:.2f}, tip section {top:.2f}")

    def turn(c, u3, e):
        """Rotation (deg) of one clipped contour: affine fit of the displaced points over the section plane, then its polar decomposition."""
        at = lambda v: np.einsum("mk,mki->mi", c.shares, v[c.nodes])  # noqa: E731
        p0, w = at(X), c.weight / c.weight.sum()
        p = p0 + e * at(u3)
        A = (p0 - w @ p0)[:, :2]
        G = np.linalg.solve(A.T @ (w[:, None] * A), A.T @ (w[:, None] * (p - w @ p))).T  # (3, 2): images of the chordwise and thickness directions
        U, _, Vt = np.linalg.svd(G, full_matrices=False)
        Q = U @ Vt
        return Rotation.from_matrix(np.column_stack([Q, np.cross(Q[:, 0], Q[:, 1])])).as_rotvec(degrees=True)[2] / e

    def read(u3, e=1.0):
        """Rotation about the span (deg) of the box window and of the whole skin at every height, for the displacement e * u3, divided by e; positive nose-up as in the BEM."""
        return -np.array([(turn(b, u3, e), turn(w, u3, e)) for b, w in cuts])

    disp = lambda s: s[0] - near_origin  # noqa: E731
    near_z = lambda h: int(np.argmin(abs(heights - h)))  # noqa: E731
    z, tip, tip_nodes = heights, len(heights) - 1, cap_nodes

    def show(a):
        B, W = a.T
        i, k, m = near_z(105.0), near_z(110.0), near_z(114.6)
        return {"W-B(105)": W[i] - B[i], "T-B(110)": B[tip] - B[k], "B(110)-B(105)": B[k] - B[i], "B(105)": B[i], "B(114.6)": B[m], "W(110)": W[k], "T": B[tip], "T whole": W[tip]}

    fmt = lambda s, lam: " ".join(f"{k} {v / lam:+.3f}" for k, v in s.items())  # noqa: E731
    rest = shell.evaluate(shell.rest(), tangent=True)[1]
    pattern = Pattern(asm, free, rest)
    lu, ldl = Factor(asm, free, rest, pattern), Factor(asm, free, rest, pattern, symmetric=True)
    ul = lu.solve(F).reshape(-1, 6)[:, :3]
    linear = read(ul, 1e-4)
    say(f"linear          {fmt(show(linear), 1.0)}  (deg at full load); tip {ul[tip_nodes].mean(0).round(3)} m")
    rec = {"n": n, "clamp": clamp, "z": z.tolist(), "linear": linear.tolist(), "states": []}
    out = REPO / f"logs/tip_nonlinear/n{n}_z{clamp:.0f}{'' if highest >= 1 else '_states'}.json"
    keep = Path(os.environ["SCRATCH"]) / "tip_nonlinear"
    keep.mkdir(exist_ok=True)
    solve = lambda K, r: lu.solve_near(K, r)[0]  # noqa: E731

    def negatives(K):
        ldl.update(K)
        return ldl.negatives()

    state, lam, dlam, eta = shell.rest(), 0.0, min(step, 0.02), 0.3
    for goal in [g for g in (0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0) if g <= highest]:  # below 5 % the closing tolerance (1e-6 of the applied load) is under the round-off of the residual (2e-8 to 4e-8 of the full load)
        while lam < goal - 1e-12:
            if time.time() - t0 > budget or dlam < 1e-5 or eta > 1e4:
                say(f"end at {lam:.4f} step {dlam:.1e} eta {eta:.1e}")
                return
            neg = negatives(shell.evaluate(state, tangent=True)[1])
            shell.hold(state, eta)
            while neg and negatives(shell.evaluate(state, tangent=True)[1]):
                eta *= 2
                shell.hold(state, eta)
            nxt = goal if goal - lam < 1.3 * dlam else lam + dlam
            new, hist = newton(shell, state, nxt * F, solve, free, fn, tol=1e-4, max_it=12)
            shell.eta = 0.0
            ok = hist[-1] <= 1e-4
            say(f"  {lam:.4f} -> {nxt:.4f} eta {eta:.2f} negative {neg} {len(hist)} {'ok' if ok else 'FAILED'}")
            if ok:
                state, lam, dlam = new, nxt, min(step, 1.5 * dlam)
                eta = max(eta / 1.5, 0.1) if not neg else eta
            else:
                dlam, eta = 0.5 * dlam, 4 * eta
        done, hist = settle(shell, state, lam * F, solve, negatives, free, fn, eta, 1e-6 * lam, log=lambda v: say(f"        eta {shell.eta:.3f} residual {v / lam:.1e} of the applied load"),
                            note=lambda i, k, e: say(f"    settling at {lam:.3f}: step {i}, {k} negative eigenvalues, eta {e:.3f}"))
        if hist is None:
            say(f"NO STABLE STATE at {goal}")
            continue
        state = done
        a = read(disp(state))
        rec["states"].append({"load": lam, "residual": hist[-1] / lam, "read": a.tolist(), "tip": disp(state)[tip_nodes].mean(0).tolist()})
        np.savez_compressed(keep / f"n{n}_z{clamp:.0f}_{lam:.2f}.npz", X=near_origin, x=state[0], linear=ul, load=lam)
        out.write_text(json.dumps(rec) + "\n")
        say(f"load {lam:.3f} STABLE {fmt(show(a), lam)}  (divided by the load)")
    say("done")


if __name__ == "__main__":
    main()
