"""Two causal checks on the N20 / N30 blade shell, same mean load as `shear_sign_shell.py`.

nobuckle <aft|skin>: nonlinear march with extra bending stiffness on the skin behind the webs (aft) or on all the skin outside the box (skin). The layer that gives
    it is thick and soft, so it adds little in-plane stiffness (printed). If the extra twist under the mean load comes from buckled panels it must vanish here.
ribs: linear response with the sections kept from changing shape in their plane, which is what a beam assumes (rigid: only rigid motion of each ring;
    stretch: also uniform stretch in two directions, so that most of the Poisson contraction stays free).
nobuckle held: the nonlinear march with the same condition (`HeldSections`). The skin cannot buckle either, so what is left is the nonlinear twist of a beam.

Usage: shear_mechanism_check.py <20|30> nobuckle <aft|skin|held|heldskin> | ribs
"""
import json, os, sys, time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]

import numpy as np  # noqa: E402

from shear_sign_shell import HUB, R, SHARE, Factor, Pattern, rigid_angle  # noqa: E402

PENALTY = 1e10  # against a change of shape of a ring in its plane [N/m]; ten times more leaves a rounding error above the tolerance of the march
LAYER, BENDING, Z0 = 0.2, 3000.0, 50.0  # thickness [m] and bending stiffness [N m] of the added layer, and where it starts [m]


def held_modes(p, lift):
    """In-plane motions of a ring that do not deform it: two shifts, the turn, and the two tilts of a ring that is not flat."""
    z, o = np.zeros(len(p)), np.ones(len(p))
    modes = [np.c_[o, z], np.c_[z, o], np.c_[-p[:, 1], p[:, 0]]] + ([np.c_[lift, z], np.c_[z, lift]] if np.ptp(lift) > 1e-9 else [])
    return np.linalg.qr(np.column_stack([m.ravel() for m in modes]))[0]


class HeldSections:
    """A corotational shell whose rings keep their shape in their own plane, whatever the size of their displacement and rotation.

    Each ring has a frame that turns with it (best fit). In that frame, the part of the in-plane displacement that deforms the ring costs `PENALTY`.
    Force and tangent follow as for the elements in `corotational_shell.py`."""

    def __init__(self, shell, rings):
        self.shell, self.eta, self.rings = shell, 0.0, []
        for r in rings:
            Y = shell.X[r] - shell.X[r].mean(0)
            Q = held_modes(Y[:, :2], Y[:, 2])
            P = np.zeros((3 * len(r), 3 * len(r)))
            at = (3 * np.arange(len(r))[:, None] + np.arange(2)).ravel()
            P[np.ix_(at, at)] = PENALTY * (np.eye(len(at)) - Q @ Q.T)
            self.rings.append((r, (6 * r[:, None] + np.arange(3)).ravel(), Y, P))

    def rest(self):
        return self.shell.rest()

    def move(self, state, du):
        return self.shell.move(state, du)

    def evaluate(self, state, tangent=False):
        from corotational_shell import skew

        out = self.shell.evaluate(state, tangent)
        f, trips = (out[0], [out[1]]) if tangent else (out, [])
        self.strain = 0.0  # largest in-plane deformation left [m]
        for r, dof, Y, P in self.rings:
            m, xc = len(r), state[0][r] - state[0][r].mean(0)
            U, _, Vt = np.linalg.svd(xc.T @ Y)
            R = U @ np.diag([1, 1, np.sign(np.linalg.det(U) * np.linalg.det(Vt))]) @ Vt
            y = xc @ R
            q = P @ (y - Y).ravel()
            self.strain = max(self.strain, np.abs(q).max() / PENALTY)
            Mi = np.linalg.inv((y * Y).sum() * np.eye(3) - y.T @ Y)
            G = (Mi @ skew(Y)).transpose(1, 0, 2).reshape(3, 3 * m)  # spin of the frame
            B = np.eye(3 * m) - np.tile(np.eye(3) / m, (m, m)) + skew(y).reshape(3 * m, 3) @ G
            g = B.T @ q
            f[dof] += (g.reshape(m, 3) @ R.T).ravel()
            if not tangent:
                continue
            nq = q.reshape(m, 3)
            K = B.T @ P @ B - skew(g.reshape(m, 3)).reshape(3 * m, 3) @ G
            v = Mi.T @ np.cross(y, nq).sum(0)
            N = v[:, None] * Y[:, None, :]
            K += G.T @ ((skew(nq) + N - N.transpose(0, 2, 1)).transpose(1, 0, 2).reshape(3, 3 * m) @ B)
            K = np.einsum("ij,ajbk,lk->aibl", R, K.reshape(m, 3, m, 3), R, optimize=True).reshape(3 * m, 3 * m)
            trips.append((np.repeat(dof, 3 * m), np.tile(dof, 3 * m), K.ravel()))
        return (f, tuple(np.concatenate(t) for t in zip(*trips))) if tangent else f


def main(n, mode, where_added=None):
    import l5tw_t5d_core as C5D
    import l5tw_t133_split as T
    from corotational_shell import CorotationalShell, newton
    from l7k_shell import min_norm
    from l7l_rings import mesh_rings, skin_wall_edges
    from scipy.spatial import cKDTree
    from te_states_shell import SIZING

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.material import IsotropicMaterial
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
    if dist.max() > 1e-4 or len(np.unique(near)) != len(near):
        raise SystemExit("the stored load does not belong to this mesh")
    prod = {k: np.zeros_like(X) for k in ("total", "F", "E", "M")}
    for k in prod:
        prod[k][near] = C5D.to_blade_frame_vectors(d[k], T.PRECONE)

    all_rings = [r for r in mesh_rings(mesh) if np.isin(r, skin).sum() >= 8]
    caps, where, sections, edge = [], [], [], []
    for r in all_rings:
        s, j = r[np.isin(r, skin)], r[np.isin(r, skin) & np.isin(r, web)]
        if len(j) < 4:
            continue
        P = X[s, :2] - X[s, :2].mean(0)
        ax = np.linalg.eigh(P.T @ P)[1][:, -1]
        c, cj = X[s, :2] @ ax, X[j, :2] @ ax
        caps.append(s[(c >= cj.min() - 1e-6) & (c <= cj.max() + 1e-6)])
        where.append((X[r, 2].mean(), r[np.isin(r, web)]))
        sections.append(s)
        aft = np.sign((c.max() - cj.max()) - (cj.min() - c.min()))  # the longer side is the trailing one
        edge.append((ax, cj.min(), cj.max(), aft))
    zr = np.array([w[0] for w in where])
    owner = np.abs(X[:, 2][:, None] - zr[None]).argmin(1)

    def to_caps(f):
        g = np.zeros_like(f)
        for k, sel in enumerate(caps):
            m = np.flatnonzero((owner == k) & (np.abs(f).sum(1) > 0))
            if len(m):
                c0 = X[sel].mean(0)
                g[sel] += min_norm(X[sel] - c0, f[m].sum(0), np.cross(X[m] - c0, f[m]).sum(0))
        return g

    def vec(f):
        v = np.zeros(nd)
        for i in range(3):
            v[i::6] = f[:, i]
        return v

    xyz = lambda u: np.column_stack([u[i::6] for i in range(3)])  # noqa: E731
    span = (zr - zmin + HUB) / R
    read = lambda u, sets: np.array([rigid_angle(X[w], xyz(u)[w]) for w in sets])  # noqa: E731
    box = [w for _, w in where]
    grid = (0.15, 0.2, 0.25, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9, 0.94)
    at = lambda v: [round(float(np.interp(x, span, v)), 3) for x in grid]  # noqa: E731
    small = lambda u, sets: read(1e-3 * u, sets) * 1e3  # noqa: E731
    trip = tuple(np.asarray(t) for t in asm._rust.assemble_k())
    result = {"n": n, "mode": mode, "grid": grid, "r_R": span.tolist()}

    if mode == "ribs":
        def rib(free_stretch):
            r_, c_, v_ = [], [], []
            for r in all_rings:
                p = X[r, :2] - X[r, :2].mean(0)
                z, o = np.zeros(len(r)), np.ones(len(r))
                lift = X[r, 2] - X[r, 2].mean()  # a ring is not flat: when the section tilts, its nodes move in the plane with their height
                modes = [np.c_[o, z], np.c_[z, o], np.c_[-p[:, 1], p[:, 0]], np.c_[lift, z], np.c_[z, lift]]
                if np.ptp(lift) < 1e-9:
                    modes = modes[:3]
                if free_stretch:
                    modes += [np.c_[p[:, 0], z], np.c_[z, p[:, 1]]]
                Q = np.linalg.qr(np.column_stack([m.ravel() for m in modes]))[0]
                P = 1e11 * (np.eye(2 * len(r)) - Q @ Q.T)
                dof = (6 * r[:, None] + np.arange(2)).ravel()
                r_.append(np.repeat(dof, len(dof))); c_.append(np.tile(dof, len(dof))); v_.append(P.ravel())
            return tuple(np.concatenate([a, *b]) for a, b in zip(trip, (r_, c_, v_)))

        loads = {k: vec(v) for k, v in prod.items()}
        heights = np.array([np.ptp(X[r, 2]) for r in all_rings])
        say(f"height of the rings [m]: median {np.median(heights):.3f}, largest {heights.max():.3f}")
        say("r/R", grid)
        for name, K in (("as built", trip), ("rigid", rib(False)), ("stretch", rib(True))):
            fac = Factor(asm, free, K, Pattern(asm, free, K))
            for k, f in loads.items():
                u = fac.solve(f)
                a, b = small(u, box), small(u, sections)
                result[f"{name}|{k}"] = {"box": a.tolist(), "skin": b.tolist(), "tip": xyz(u)[np.argmax(X[:, 2])].tolist()}
                say(f"{name:9s} {k:6s} tip {np.round(result[f'{name}|{k}']['tip'], 2)} box {at(a)}\n{'':27s}skin {at(b)}")
            fac.close()
        out = f"mechanism_ribs_n{n}"
    else:
        held = where_added in ("held", "heldskin")
        if held:
            K = HeldSections(CorotationalShell(asm, X), all_rings).evaluate((X.copy(), np.tile(np.eye(3), (len(X), 1, 1))), tangent=True)[1]
        else:
            E = 12 * BENDING * (1 - 0.3**2) / LAYER**3
            layer = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "material": IsotropicMaterial(name="layer", E=E, nu=0.3, rho=1.0), "thickness": LAYER}})
            extra = np.asarray(layer._rust.assemble_k()[2])
            size = np.array([(6 * len(e.node_ids)) ** 2 for e in asm.elements])
            index = mesh.node_id_to_index
            on = np.zeros(len(size), bool)
            skin_set, web_set = np.isin(np.arange(len(X)), skin), np.isin(np.arange(len(X)), web)
            for i, e in enumerate(asm.elements):
                q = np.array([index[a] for a in e.node_ids])
                c = X[q].mean(0)
                if c[2] < Z0 or not skin_set[q].all() or web_set[q].all():
                    continue
                ax, lo, hi, aft = edge[owner[q[0]]]
                s = c[:2] @ ax
                behind = s > hi if aft > 0 else s < lo
                on[i] = behind or (where_added == "skin" and (s > hi or s < lo))
            K = (trip[0], trip[1], trip[2] + extra * np.repeat(on, size))
            say(f"layer on {on.sum()} of {len(on)} elements, E {E:.3g} Pa, in-plane {E * LAYER:.3g} N/m")
        # heldskin: the load where the coupled solver puts it. The other marches move it to the caps, and all of it beyond the webs to the last section with webs.
        cap = {k: vec(v if where_added == "heldskin" else to_caps(v)) for k, v in prod.items()}
        lin, full = {}, {}
        for name, K_ in (("as built", trip), ("with layer", K)):
            fac = Factor(asm, free, K_, Pattern(asm, free, K_))
            lin[name] = {k: small(fac.solve(f), box) for k, f in {**cap, "E_skin": vec(prod["E"])}.items()}
            fac_total = small(fac.solve(cap["total"]), sections)
            fac.close()
            full[name] = fac_total
            for k in lin[name]:
                say(f"linear {name:10s} {k:6s} {at(lin[name][k])}")
        result["linear"] = {a: {k: v.tolist() for k, v in b.items()} for a, b in lin.items()}

        class Wrapped:  # the stiffness the corotational shell reads, with the layer added
            dofs_count, elements, comm = asm.dofs_count, asm.elements, asm.comm

            class _rust:  # noqa: N801
                assemble_k = staticmethod(lambda: K)

        shell = HeldSections(CorotationalShell(asm, X), all_rings) if held else CorotationalShell(Wrapped, X)
        rest = shell.evaluate(shell.rest(), tangent=True)[1]
        pattern = Pattern(asm, free, rest)
        lu, ldl = Factor(asm, free, rest, pattern), Factor(asm, free, rest, pattern, symmetric=True)
        lu.ksp.setUp()
        # the residual is measured against the load on the caps in every march: the same tolerance in newtons
        F, fn = cap["total"], np.linalg.norm(vec(to_caps(prod["total"]))[free])
        say(f"norm of the load {np.linalg.norm(F[free]):.3g} N, reference of the residual {fn:.3g} N")
        state, lam, step = shell.rest(), 0.0, 0.0625
        result["states"] = []
        for goal in (0.0625, 0.15, 0.3, 0.5, 0.75, 1.0):
            while lam < goal - 1e-12:
                nxt = min(goal, lam + step)
                new, hist = newton(shell, state, nxt * F, lambda k, r: lu.solve_near(k, r)[0], free, fn, tol=1e-7, max_it=15)
                if hist[-1] <= 1e-7:
                    state, lam, step = new, nxt, min(1.5 * step, 0.0625 if held else 0.125)
                else:
                    step /= 2
                    say(f"  step to {nxt:.4f} failed ({hist[-1]:.1e}); step {step:.4f}")
                    if step < 2e-3:
                        break
            if lam < goal - 1e-12:
                say(f"stopped at {lam:.4f}")
                break
            Kt = shell.evaluate(state, tangent=True)[1]
            ldl.update(Kt)
            neg = ldl.negatives()
            u = np.zeros(nd)
            u.reshape(-1, 6)[:, :3] = state[0] - X
            mean = read(u, box)
            tan = {}
            kt = Factor(asm, free, Kt, pattern)
            for k, f in {**{k: cap[k] for k in SHARE}, "E_skin": vec(prod["E"])}.items():
                du = SHARE[k[0]] * kt.solve(f)
                tan[k] = (read(u + 0.05 * du, box) - read(u - 0.05 * du, box)) / (0.1 * SHARE[k[0]])
            kt.close()
            change = mean - lam * lin["with layer"]["total"]
            change_skin = read(u, sections) - lam * full["with layer"]
            result["states"].append({"load": lam, "negative": neg, "mean_angle": mean.tolist(), "change": change.tolist(), "change_skin": change_skin.tolist(), **{k: v.tolist() for k, v in tan.items()}})
            say(f"load {lam:.4f} negative eigenvalues {neg} tip {xyz(u)[np.argmax(X[:, 2])].round(2)}\n   mean   {at(mean)}\n   change {at(change)}\n   skin   {at(change_skin)}\n" + "\n".join(f"   {k}      {at(v)}" for k, v in tan.items()))
            np.savez_compressed(Path(os.environ["SCRATCH"]) / f"shear_sign_shell/n{n}_layer_{where_added}_{lam:.4f}.npz", x=state[0], R=state[1])
            (REPO / f"logs/shell_shear_sign/mechanism_{where_added}_n{n}.json").write_text(json.dumps(result) + "\n")
        return
    (REPO / f"logs/shell_shear_sign/{out}.json").write_text(json.dumps(result) + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
