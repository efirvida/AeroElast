"""L5 two-way T9 (eigen gap): the LINEAR channel-a displacement field per unit load (K u = f_a, free DOFs) as an npz for ``l5tw_t9_eigreport.py --field``.

    scripts/aeroenv.sh env V2_BLADE_MESHER=gmsh PYTHONPATH=<snapshot>/src:$PWD python tools/l5tw_t9_linfield.py <N> <out.npz>
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t9_run as R9  # noqa: E402


def main():
    n, out = sys.argv[1], sys.argv[2]  # Setup rewrites sys.argv
    S = R9.Setup(n)
    u = S.solve_csr(S.K_par, S.fa)
    np.savez(out, u=u, f=S.fa)
    R9.stamp(f"linear field written {out}: tip flap {S.summ(u)['tip_flap_y_m']:.4f} m, max |theta| {S.rot_max(u)[0]:.4f} rad")


if __name__ == "__main__":
    main()
