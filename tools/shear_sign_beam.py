"""Twist increment of the beam (linear, nonlinear about the mean load) by load component and rotation speed; rule in logs/shell_shear_sign/PRESET_beam.md.

Usage: shear_sign_beam.py <omega_factor: 0 or 1> <component: all|F|E|M> [fraction of the mean load]
"""
import json, os, sys
from pathlib import Path

import numpy as np

sys.path[:0] = [".", "tools"]
import l5tw_t53_bd as B
import l5tw_t133_split as T

SHARE = {"F": 0.115, "E": 0.245, "M": 0.023}


def main():
    factor, comp, mean = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    B.SONATA, B.OMEGA = T.BLADE_0R.resolve(), B.OMEGA * factor
    h, d = B.harness(), json.loads(Path(T._p("n20")["bd"]).read_text())
    slab = d["config"]["slab_m"]
    key = lambda z: np.floor(np.asarray(z) / slab).astype(int)  # as the slabs were made; rounding would merge neighbours
    tot = np.array(d["rows"]["total"], float)
    pos = {int(a): i for i, a in enumerate(key(d["z_rows"]["total"]))}
    inc = np.zeros_like(tot)
    inc[:, 0] = tot[:, 0]
    for c in SHARE if comp == "all" else [comp]:
        for a, row in zip(key(d["z_rows"][c]), np.array(d["rows"][c], float)):
            inc[pos[int(a)], 1:7] += SHARE[c] * row[1:7]

    def around(s):
        x = tot.copy()
        x[:, 1:7] *= mean
        x[:, 1:7] += s * inc[:, 1:7]
        return x

    work = Path(os.environ["SCRATCH"]) / "beam_increment" / (f"w{factor:g}_{comp}" + ("" if mean == 1 else f"_m{mean:g}"))
    A = {}
    for n, rows in {"noload": None, "lin": B.scaled(inc, 0.01), "plus": around(1), "minus": around(-1)}.items():
        (work / n).mkdir(parents=True, exist_ok=True)
        r = B.bd_run_full(h, work / n, f"up4_{n}", rows)
        A[n], z = {a: np.asarray(v) for a, v in B.angles(r).items()}, r["z"]
    out = {"omega_factor": factor, "component": comp, "z": z.tolist()}
    for a in ("rdzr", "flap", "edge"):
        out[a] = {"linear": ((A["lin"][a] - A["noload"][a]) * 100).tolist(), "nonlinear": ((A["plus"][a] - A["minus"][a]) / 2).tolist()}
    Path(f"logs/shell_shear_sign/beam_w{factor:g}_{comp}{"" if mean == 1 else f"_m{mean:g}"}.json").write_text(json.dumps(out) + "\n")
    at = lambda v, x: float(np.interp(x * 120.97 - 3.97, z, v))
    for x in (0.4, 0.6, 0.8, 0.9, 0.95):
        print(f"w{factor:g} {comp:3s} mean {mean:g} {x:.2f} " + " | ".join(f"{a} {at(out[a]['linear'], x):+.4f} {at(out[a]['nonlinear'], x):+.4f}" for a in ("rdzr", "flap", "edge")))


main()
