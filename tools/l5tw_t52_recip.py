"""L5 two-way T52 H-E1b: work-conjugate reciprocity of the shell tip probes and symmetry of K_eff (``logs/l5_twoway/t52/README.md`` section 2.6, written before this ran).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD IEA15_DECK_DIR=<deck> python -u tools/l5tw_t52_recip.py --run-case-solid <run>/case/solid.yaml --out logs/l5_twoway/t52/recip.json

The probe forces are those of ``tools/l5tw_t52_probe.py`` (1000 N at the BeamDyn reference-axis tip point, minimum-norm over the TipNodes, along BD x = flap and BD y = edge, blade frame, rotated to the
rotor frame of the coned shell); the solve is the production K_eff = K + K_G + K_SP of ``l5tw_t5d_cross.rotating_system``.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5d_core as C  # noqa: E402

CONE = -4.0
LIMIT_W = 1e-8  # pre-set, README 2.6
LIMIT_K = 1e-10


def work_asymmetry(f_a, u_a, f_b, u_b) -> float:
    """``|f_b . u_a - f_a . u_b| / max(|f_b . u_a|, |f_a . u_b|)``: zero for a symmetric operator (``u = K^-1 f``)."""
    w_ab, w_ba = float(np.dot(f_b, u_a)), float(np.dot(f_a, u_b))
    return abs(w_ab - w_ba) / max(abs(w_ab), abs(w_ba))


def matrix_asymmetry(K) -> float:
    """``||K - K^T||_F / ||K||_F`` of a scipy sparse matrix."""
    from scipy.sparse.linalg import norm as spnorm

    return float(spnorm(K - K.T) / spnorm(K))


def reading(a_w: float, a_k: float) -> str:
    if a_w <= LIMIT_W and a_k <= LIMIT_K:
        return "symmetric to solver precision: the gate failure is the (non work-conjugate) read, no defect shown in K_eff"
    return f"NOT symmetric (a_W {a_w:.3e}, a_K {a_k:.3e}): K_eff or its solve is a code finding"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run-case-solid", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--probe-n", type=float, default=1000.0)
    a = ap.parse_args(argv)
    t0 = time.time()

    import logging

    logging.getLogger().setLevel(logging.WARNING)
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t5f_cross as F5
    import l5tw_t52_probe as P
    import l7k_shell as L7K
    import twist_p1 as tp
    from run_s5_oneway import solve_static

    mesh, asm, info = F5.build_shell_from_run_case(a.run_case_solid, CONE)
    print(f"[{time.time() - t0:6.0f}s] shell mesh {info['describe']} -> nodes={info['nodes']} elements={info['elements']}", flush=True)
    HUB = X5.HUB
    Xb = C.to_blade_frame_points(np.asarray(mesh.coords_array, float), CONE, (0.0, 0.0, -HUB))
    R = C.cone_rotation(CONE)
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    tipset = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    r0 = bp.ref_axis_mesh(kp_bd, float(Xb[tipset, 2].mean()))[0]
    off = Xb[tipset] - r0
    K, free, _f_cf = X5.rotating_system(asm, mesh, bp)
    dpn = asm.dofs_per_node
    vec, sol = {}, {}
    for name, (fl, ed) in {"flap": (a.probe_n, 0.0), "edge": (0.0, a.probe_n)}.items():
        fb = np.zeros((mesh.node_count, 3))
        fb[tipset] = L7K.min_norm(off, P.tip_force_mesh(fl, ed), np.zeros(3))
        f3 = fb @ R.T
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::dpn] = f3[:, d]
        vec[name], sol[name] = f, solve_static(asm, K, free, f)
        print(f"[{time.time() - t0:6.0f}s] solved {name}", flush=True)
    a_w = work_asymmetry(vec["flap"], sol["flap"], vec["edge"], sol["edge"])
    a_k = matrix_asymmetry(K)
    doc = {"work_asymmetry": a_w, "matrix_asymmetry": a_k, "limits": {"work": LIMIT_W, "matrix": LIMIT_K}, "reading": reading(a_w, a_k),
           "W_edge_through_flap_solution": float(np.dot(vec["edge"], sol["flap"])), "W_flap_through_edge_solution": float(np.dot(vec["flap"], sol["edge"])), "probe_N": a.probe_n,
           "shell_mesh": info, "elapsed_s": time.time() - t0}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("work_asymmetry", "matrix_asymmetry", "reading")}), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
