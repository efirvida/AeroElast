"""Why does one rated mode of the 22 MW blade differ from CalculiX? (validation report, chapter 3)

Before it looks for the modes of a rotating blade, CalculiX solves the static response to the centrifugal load.  The modes then include the stress of that state AND its
deformation (manual, *FREQUENCY with PERTURBATION).  Our linear modal solver includes the stress only.  Here the deformation is added to ours: the elastic stiffness is
assembled on the blade displaced by the centrifugal load; everything else stays the same.

Usage: rated_mode_preload_check.py iea22 [iea15 iea34]        writes logs/l3xm/preload_modes.json
"""
import copy
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]

import argparse  # noqa: E402

import _aeroelast  # noqa: E402
import l3xm_blade  # noqa: E402
import l3xm_t3_common as common  # noqa: E402
import l5_oneway_bd_parity as bp  # noqa: E402
import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from l3xm_t3_shell import make_assembler  # noqa: E402
from l5tw_t98_core import FactoredSolver  # noqa: E402

MODES = 7


def stiffness(asm):
    r, c, v = (np.asarray(a) for a in asm._rust.assemble_k())
    return sp.coo_matrix((v, (r, c)), shape=(asm.dofs_count,) * 2).tocsr()


def modes(k, asm, free):
    k = k.tocoo()
    r, c, v = (np.asarray(a) for a in asm._rust.assemble_m())
    f, _ = _aeroelast.modal_solve_coo(k.row.astype(np.int64), k.col.astype(np.int64), k.data.astype(float), r.astype(np.int64), c.astype(np.int64), v.astype(float), asm.dofs_count, free, MODES)
    return np.sort(np.asarray(f))


def stored_calculix(blade):
    """Frequencies of the stored CalculiX run. Same mesh for iea22 and iea34; the iea15 run is from before the correction of the trailing edge of the mesh."""
    path = REPO / f"logs/l3xm/{blade}/N20/ccx_ps/{blade}/N20/modal_ccx_rated/result.json"  # plane stress through the thickness, as the shell
    return sorted(json.loads(path.read_text())["freqs_hz"])[:MODES]


def main(blade):
    parser = argparse.ArgumentParser()
    l3xm_blade.add_blade_args(parser)
    run = l3xm_blade.Run.from_args(parser.parse_args(["--blade", blade, "--chord-divisions", "20"]))
    mesh, props, _ = common.build_mesh(run)
    asm = make_assembler(mesh, props)
    points = np.asarray(mesh.coords_array, float)
    omega = run.blade.rated_rpm * 2 * np.pi / 60
    turning, free = bp.rotating_keff(asm, mesh, omega, 0.0)
    still = stiffness(asm)

    r, _, v = (np.asarray(a) for a in asm._rust.assemble_m())
    mass = np.bincount(r[r % 6 < 3] // 6, weights=v[r % 6 < 3], minlength=len(points)) / 3
    load = np.zeros((len(points), 6))
    load[:, :3] = omega**2 * mass[:, None] * (points - np.outer(points @ bp.AXIS, bp.AXIS))
    move = FactoredSolver(asm, still, free).solve(load.ravel()).reshape(-1, 6)[:, :3].copy()

    moved = copy.deepcopy(mesh)
    for node, x in zip(moved.nodes, points + move, strict=True):
        node.coords[:] = x
    if hasattr(moved, "_coords_array"):
        moved._coords_array = None
    displaced = make_assembler(moved, props)
    gap = np.abs(np.asarray(displaced.mesh.coords_array if hasattr(displaced, "mesh") else moved.coords_array) - points - move).max()
    if gap > 1e-9:
        raise SystemExit(f"the nodes were not moved ({gap})")
    k_moved = stiffness(displaced)
    change = abs(k_moved - still).max() / abs(still).max()
    out = {"tip_move_m": move[np.argmax(points[:, 2])].round(3).tolist(), "stiffness_change": float(change), "parked": modes(still, asm, free).tolist(), "stress only": modes(turning, asm, free).tolist(),
           "stress and deformation": modes(turning + k_moved - still, asm, free).tolist()}
    for name, v in out.items():
        print(blade, name, np.round(v, 4), flush=True)
    return out


if __name__ == "__main__":
    target = REPO / "logs/l3xm/preload_modes.json"
    known = json.loads(target.read_text()) if target.exists() else {}
    for blade in sys.argv[1:]:
        known[blade] = main(blade) | {"calculix": stored_calculix(blade)}
        target.write_text(json.dumps(known, indent=1) + "\n")
