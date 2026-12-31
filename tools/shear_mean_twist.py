"""Twist under the MEAN load, linear and nonlinear, of the beam and of the shell states of `shear_sign_shell.py`: same loads, no rotation.

Usage: shear_mean_twist.py    (runs BeamDyn, a few minutes; writes logs/shell_shear_sign/mean_twist.json)
The shell's linear value is the sum of its linear responses to the three load components, each stored as a fixed share of the mean load.
Both angles are the span component of the rotation vector (RDzr of BeamDyn); the beam also with the angle about its own deformed tangent.
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [".", "tools"]
import l5tw_t53_bd as B
import l5tw_t133_split as T

SHARE = {"F": 0.115, "E": 0.245, "M": 0.023}
STATIONS = (0.4, 0.6, 0.7, 0.8, 0.9)
OUT = Path("logs/shell_shear_sign")


def main():
    B.SONATA, B.OMEGA = T.BLADE_0R.resolve(), 0.0
    h, d = B.harness(), json.loads(Path(T._p("n20")["bd"]).read_text())
    tot = np.array(d["rows"]["total"], float)
    work = Path(os.environ["SCRATCH"]) / "beam_increment/mean"

    def run(name, rows):
        (work / name).mkdir(parents=True, exist_ok=True)
        r = B.bd_run_full(h, work / name, f"m_{name}", rows)
        return {k: np.asarray(v) for k, v in B.angles(r).items()}, r["z"]

    zero, z = run("noload", None)
    lin, _ = run("lin", B.scaled(tot, 0.01))
    beam = {"z": z.tolist(), "linear": {k: ((lin[k] - zero[k]) * 100).tolist() for k in zero}, "nonlinear": {}}
    for f in (0.0625, 0.15, 0.3, 0.5, 0.75, 1.0):
        a, _ = run(f"f{f:g}", B.scaled(tot, f))
        beam["nonlinear"][f"{f:g}"] = {k: (a[k] - zero[k]).tolist() for k in zero}
    rows = []
    for name in ("n20_half", "n20_full", "n30_main", "n30_direct3", "n30_full"):
        p = OUT / f"shell_{name}.json"
        if not p.exists():
            continue
        s = json.loads(p.read_text())
        for q in s["states"]:
            for x in STATIONS:
                at = lambda v: float(np.interp(x * 120.97 - 3.97, z, v))  # noqa: B023, E731
                b = beam["nonlinear"][f"{round(q['load'], 4):g}"]
                sl = q["load"] * sum(np.interp(x, s["r_R"], s["linear"][c]) / SHARE[c] for c in SHARE)
                rows.append(dict(run=name, load=q["load"], station=x, shell_linear=float(sl), shell_nonlinear=float(np.interp(x, s["r_R"], q["mean_angle"])),
                                 beam_linear=q["load"] * at(beam["linear"]["rdzr"]), beam_nonlinear=at(b["rdzr"]),
                                 beam_change_tangent=at(b["tangent"]) - q["load"] * at(beam["linear"]["tangent"])))
    (OUT / "mean_twist.json").write_text(json.dumps({"beam": beam, "rows": rows}) + "\n")
    for r in rows:
        ds, db = r["shell_nonlinear"] - r["shell_linear"], r["beam_nonlinear"] - r["beam_linear"]
        print(f"{r['run']:12s} {r['load']:.4f} {r['station']}R shell {r['shell_linear']:+.3f} {r['shell_nonlinear']:+.3f} change {ds:+.3f} | beam {r['beam_linear']:+.3f} {r['beam_nonlinear']:+.3f} change {db:+.3f} (tangent {r['beam_change_tangent']:+.3f}) ratio {ds / db:.2f}")


if __name__ == "__main__":
    main()
