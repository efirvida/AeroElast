"""Is the shell blade close to a buckling point where the nonlinear march stops? Read-only on the states saved by shear_sign_shell.py.

At each saved state: (a) the tangent against central differences of the internal force, along the lowest mode and along a random direction;
(b) the lowest eigenvalues of K_T x = lam K_0 x (1 = the unloaded stiffness, 0 = buckling) and where each mode moves.
Usage: buckling_at_state.py <chord divisions 20|30> <load> [<load> ...]
"""
import json, os, sys, time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]

import numpy as np  # noqa: E402
from petsc4py import PETSc  # noqa: E402
from slepc4py import SLEPc  # noqa: E402


def main(n, loads):
    import l5tw_t5d_core as C5D
    import l5tw_t133_split as T
    from corotational_shell import CorotationalShell
    from l7l_rings import skin_wall_edges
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
    shell = CorotationalShell(asm, X)
    s = PETSc.IS().createGeneral(free.astype(PETSc.IntType), comm=asm.comm)

    def matrix(trip):
        r, c, v = (np.asarray(t) for t in trip)
        A = asm._coo_to_petsc(np.r_[r, c].astype(np.int64), np.r_[c, r].astype(np.int64), 0.5 * np.r_[v, v].astype(float))
        B = A.createSubMatrix(s, s)
        A.destroy()
        return B

    say(f"N{n}: {len(X)} nodes")
    K0, rec = matrix(asm._rust.assemble_k()), []
    rng = np.random.default_rng(0)
    for lam in loads:
        z = np.load(Path(os.environ["SCRATCH"]) / f"shear_sign_shell/n{n}_{lam}.npz")
        state = (z["x"], z["R"])
        _, trip = shell.evaluate(state, tangent=True)
        K = matrix(trip)
        eps = SLEPc.EPS().create(asm.comm)
        eps.setOperators(K, K0)
        eps.setProblemType(SLEPc.EPS.ProblemType.GHEP)
        eps.setDimensions(8)
        eps.setTarget(0.0)
        eps.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
        st = eps.getST()
        st.setType("sinvert")
        st.getKSP().setType("preonly")
        st.getKSP().getPC().setType("lu")
        st.getKSP().getPC().setFactorSolverType("mumps")
        eps.setTolerances(1e-8, 300)
        eps.solve()
        x, modes = K.createVecRight(), []
        for i in range(min(8, eps.getConverged())):
            w = eps.getEigenpair(i, x).real
            v = np.zeros(nd)
            v[free] = x.getArray()
            t = np.linalg.norm(v.reshape(-1, 6)[:, :3], axis=1)
            q = int(t.argmax())
            part = t**2 / (t**2).sum()
            zc = float((part * X[:, 2]).sum())
            modes.append({"value": float(w), "xyz": X[q].tolist(), "z_mean": zc, "z_spread": float(np.sqrt((part * (X[:, 2] - zc) ** 2).sum())), "skin": bool(q in skin), "web": bool(q in web)})
            say(f"load {lam} mode {i} value {w:+.5f} peak at {X[q].round(2)} mean z {zc:.1f} +- {modes[-1]['z_spread']:.1f} m skin {q in skin} web {q in web}")
            if i == 0:
                first = v / t.max()
        r, c, k = trip
        fd = {}
        for name, v, h in (("mode", first, 1e-6), ("random", rng.standard_normal(nd), 1e-8)):
            v = v.copy()
            v[np.setdiff1d(np.arange(nd), free)] = 0
            num = (shell.evaluate(shell.move(state, h * v)) - shell.evaluate(shell.move(state, -h * v))) / (2 * h)
            ana = np.bincount(r, k * v[c], nd)
            fd[name] = float(np.linalg.norm((num - ana)[free]) / np.linalg.norm(num[free]))
            fd[name + "_quotient"] = [float(v @ num), float(v @ ana)]
        say(f"load {lam} tangent against differences {fd}")
        rec.append({"load": lam, "modes": modes, "tangent": fd})
        (REPO / f"logs/shell_shear_sign/buckling_n{n}.json").write_text(json.dumps(rec) + "\n")
        eps.destroy()
        K.destroy()


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2:])
