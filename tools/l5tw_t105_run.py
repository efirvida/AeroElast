"""L5 two-way T105 drivers (run on dev jobs): ``shell`` (M1) and ``solid`` (M2) for one level and one case (``taper`` / ``twin``); each writes ``z`` and the planar rigid twist ``w_z`` of every
row for the load cases ``F-0.10``, ``F+0.00``, ``F+0.10`` (a tip force of 1e4 N along +y at x = p), ``M`` (the pure tip moment 1e4 N m, vector -x_hat) and ``T`` (a tip torque of 1e3 N m).

    scripts/aeroenv.sh python tools/l5tw_t105_run.py shell --level B --case taper --out logs/l5_twoway/t105/shell_B_taper.json
    scripts/aeroenv.sh python tools/l5tw_t105_run.py solid --level B --case taper --threads 4 --work $SCRATCH/l5_twoway/t105/solid_B_taper --out logs/l5_twoway/t105/solid_B_taper.json
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t105_core as C  # noqa: E402


def cmd_shell(a) -> int:
    import l5tw_t105_shell as S

    t0 = time.time()
    m = S.build(a.level, a.case == "taper")
    t1 = time.time()
    res = S.solve(m)
    doc = {"model": "M1", "level": a.level, "case": a.case, "z": res["z"].tolist(), "w": {k: v.tolist() for k, v in res["w"].items()}, "force": res["force"], "moment": res["moment"],
           "n_nodes": int(len(m["X"])), "n_elements": int(sum(len(r) for r in m["rings"][:-1])), "volume": m["volume"], "t_build_s": t1 - t0, "t_solve_s": time.time() - t1}
    Path(a.out).write_text(json.dumps(doc) + "\n")
    print(f"shell {a.level} {a.case}: {doc['n_nodes']} nodes, build {doc['t_build_s']:.1f} s, solve {doc['t_solve_s']:.1f} s", flush=True)
    return 0


def cmd_solid(a) -> int:
    import l5tw_t105_solid as S

    t0 = time.time()
    m = S.build(a.level, a.case == "taper")
    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    cases = {}
    for p in C.P_POS:
        cases[f"F{p:+.2f}"] = ((0.0, C.FORCE, 0.0), (0.0, 0.0, p * C.FORCE))
    cases["M"] = ((0.0, 0.0, 0.0), (-C.MOMENT, 0.0, 0.0))
    cases["T"] = ((0.0, 0.0, 0.0), (0.0, 0.0, 1.0e3))
    inp = S.write_inp(work / "box.inp", m, cases, ref_xyz=(0.0, 0.0, C.LENGTH))
    t1 = time.time()
    S.run_ccx(inp, threads=a.threads)
    t2 = time.time()
    U = S.read_frd(inp.with_suffix(".frd"), len(cases))
    idx = m["lattice_idx"]
    n_z = len(m["z_rows"]) - 1
    w = {}
    for (name, _), Uc in zip(cases.items(), U, strict=True):
        w[name] = []
        for j in range(n_z + 1):
            nodes = np.flatnonzero(idx[:, 2] == 2 * j)
            w[name].append(C.planar_twist(m["nodes"][nodes], Uc[nodes + 1]))
    doc = {"model": "M2", "level": a.level, "case": a.case, "z": m["z_rows"].tolist(), "w": {k: list(map(float, v)) for k, v in w.items()}, "force": C.FORCE, "moment": C.MOMENT,
           "n_nodes": int(len(m["nodes"])), "n_elements": int(len(m["elems"])), "t_mesh_inp_s": t1 - t0, "t_ccx_s": t2 - t1, "threads": a.threads}
    Path(a.out).write_text(json.dumps(doc) + "\n")
    print(f"solid {a.level} {a.case}: {doc['n_elements']} C3D20R, {doc['n_nodes']} nodes, mesh+inp {doc['t_mesh_inp_s']:.0f} s, ccx {doc['t_ccx_s']:.0f} s", flush=True)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("shell", "solid"):
        s = sub.add_parser(name)
        s.add_argument("--level", choices=tuple(C.LEVELS), required=True)
        s.add_argument("--case", choices=("taper", "twin"), required=True)
        s.add_argument("--out", type=Path, required=True)
        if name == "solid":
            s.add_argument("--threads", type=int, default=1)
            s.add_argument("--work", type=Path, required=True)
    a = ap.parse_args(argv)
    return {"shell": cmd_shell, "solid": cmd_solid}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
