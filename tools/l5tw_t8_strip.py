"""L5 two-way T8: the Newton driver of ``tools/l5tw_t8_core`` + ``TangentSolver`` on the dead-loaded narrow strip vs the exact elastica.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l5tw_t8_strip.py [nx ny]

Reference: Bisshopp & Drucker 1945 (Bathe & Bolourchi 1979 table) as ``tests/support/strip_cantilever.ELASTICA``; the narrow strip b = 0.025 has a
plate effect below 0.5 % (``test_static_nonlinear_newton_elastica``).  Also times one ``assemble_fint`` / ``assemble_kt`` / factorisation and prints the
residual history, so the tolerance of the blade run is chosen from a measured floor.
"""

import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t8_core as C  # noqa: E402
import l5tw_t8_run as T8  # noqa: E402
from tests.support import strip_cantilever as S  # noqa: E402


def main():
    nx, ny = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) == 3 else (64, 2)
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.properties import ShellProperty
    from aeroelast.elements import ElementFamily

    b = 0.025
    mesh = S.build_cantilever_mesh(L=S.L, b=b, nx=nx, ny=ny)
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (1.0, 0.0, 0.0), "properties": {"plate": ShellProperty(material=S.STEEL, thickness=S.H)}}}
    asm = MeshAssembler(mesh, model)
    dpn, n = asm.dofs_per_node, asm.dofs_count
    clamped = {mesh.node_id_to_index[nd.id] for nd in mesh.get_node_set("clamped").nodes.values()}
    free = np.array(sorted(set(range(n)) - {i * dpn + d for i in clamped for d in range(dpn)}), dtype=np.int64)
    edge = [mesh.node_id_to_index[nd.id] for nd in mesh.get_node_set("free_edge").nodes.values()]
    ctr = mesh.node_id_to_index[S.get_center_node(mesh, S.L, b).id]
    empty = (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0))
    solver = T8.TangentSolver(asm, empty)
    fint = lambda u: np.asarray(asm._rust.assemble_fint(np.ascontiguousarray(u), True), float)  # noqa: E731
    u = np.zeros(n)
    t = time.time(); fint(u); t_f = time.time() - t
    t = time.time(); asm._rust.assemble_kt(u); t_k = time.time() - t
    print(f"{n} dofs: assemble_fint {t_f:.3f} s, assemble_kt {t_k:.3f} s")
    for alpha in (1.0, 2.0):
        f = np.zeros(n)
        P = alpha * S.E * b * S.H**3 / 12.0 / S.L**2
        for i in edge:
            f[i * dpn + 2] = P / len(edge)
        res = C.make_residual(fint, np.zeros(n), lambda u: np.zeros(n), f)
        fn = float(np.linalg.norm(f[free]))
        out = C.march(lambda us, lam, mi: C.newton(us, lambda uu: res(uu, lam), solver, free, ref_norm=lam * fn, rtol=1e-7, max_it=25), np.zeros(n), 0.0, [0.25, 0.5, 1.0])
        w, ref = abs(out["states"][-1]["u"][ctr * dpn + 2]) / S.L, S.ELASTICA[alpha][0]
        print(f"alpha {alpha}: converged={out['converged']} halvings={out['halvings']} its={[s['iterations'] for s in out['states']]} "
              f"res={[f'{s['residual']:.1e}' for s in out['states']]} w/L {w:.5f} vs elastica {ref:.5f} ({100 * (w / ref - 1):+.2f} %)")
        # one direct Newton from zero at full load, residual history
        r = C.newton(np.zeros(n), lambda uu: res(uu, 1.0), solver, free, ref_norm=fn, rtol=1e-7, max_it=25)
        print("  direct full-load Newton:", r["converged"], r["iterations"], [f"{h:.1e}" for h in r["history"]])
    print(f"factorisations {solver.n_factor}, {solver.t_factor:.1f} s")


if __name__ == "__main__":
    main()
