"""L5 two-way T5d: mean fields of the settled revolution of a T5 run (nodal Force and Displacement, strip loads and twist).

    scripts/aeroenv.sh python tools/l5tw_t5d_means.py <run dir> <out.npz> [--t-end 60.0]

``<run dir>/bem_fsi_results/<t>/fields.vtu`` (point data ``Force`` = the converged coupling load on every mesh node, ``Displacement``) and
``bem_sectional.csv`` (53 strips: r, dr, chord, twist, Np, Tp, Mp, ...) of EVERY window of the last whole revolution (794 windows of 0.01 s at
7.56 rpm) are averaged with equal weights.  The mesh frame is the blade frame, so the means are blade-fixed mean loads and the mean section
displacement.  Written: ``X`` (n, 3), ``F`` (n, 3), ``U`` (n, 3), ``strips`` (53, 12) with the column names in ``strip_cols`` and the window
list.  No aeroelast import (meshio only).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5d_core as C  # noqa: E402

T_REV = 60.0 / 7.56
STRIP_COLS = ("r[m]", "dr[m]", "chord[m]", "twist[deg]", "Np[N/m]", "Tp[N/m]", "Mp[N.m/m]", "alpha[deg]", "W[m/s]", "cl", "cd", "cm")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--t-end", type=float, default=60.0)
    a = ap.parse_args(argv)
    import meshio

    root = a.run_dir / "bem_fsi_results"
    times = C.last_rev_times(a.t_end, T_REV)
    mf, mu, ms = C.RunningMean(), C.RunningMean(), C.RunningMean()
    X0 = None
    for t in times:
        d = root / C5.window_dir_name(t)
        m = meshio.read(d / "fields.vtu")
        if X0 is None:
            X0 = np.asarray(m.points, float)
        elif not np.array_equal(X0, np.asarray(m.points, float)):
            raise RuntimeError(f"{d}: the mesh points differ from the first window")
        mf.add(m.point_data["Force"])
        mu.add(m.point_data["Displacement"])
        s = C5.read_csv_columns(d / "bem_sectional.csv")
        ms.add(np.column_stack([s[k] for k in STRIP_COLS]))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez(a.out, X=X0, F=mf.mean(), U=mu.mean(), strips=ms.mean(), strip_cols=np.array(STRIP_COLS), times=np.array(times))
    F = mf.mean()
    print(f"{len(times)} windows {times[0]}..{times[-1]} s; {len(X0)} nodes; sum F = {F.sum(0)}; max |U| = {np.abs(mu.mean()).max(0)}; written {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
