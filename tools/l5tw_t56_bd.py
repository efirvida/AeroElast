"""L5 two-way T56 Part B fallback (README B.2): BeamDyn ``D(s) = nl(s) - lin`` at 0.95 R (RDzr, deg, mesh sense) at arbitrary load scales, under the T51 stored nodal loads, with the T53 recipe unchanged
(``tools/l5tw_t53_bd.py``: SONATA blade, rotating 7.56 rpm, root coned +4, rows = ``bin_rows`` of the blade-frame field; ``nl(s)`` = the run at scale ``s`` rescaled to unit load, ``lin`` = scale 0.01 rescaled).
Needed only when the shell march stops short of lam = 1 and the lower-load comparison of the README is read.  Control: scale 1 reproduces the stored T53 F3 (``logs/l5_twoway/t53/table.json``) within 1e-4 deg.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python -u tools/l5tw_t56_bd.py --work $SCRATCH/l5_twoway/t56/bd --scales 0.03 0.05 1 --out logs/l5_twoway/t56/bd_scales.json
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t53_bd as B53  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--scales", nargs="+", type=float, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    t0 = time.time()
    h = B53.harness()
    a.work.mkdir(parents=True, exist_ok=True)
    base_run = B53.bd_run_full(h, a.work, "t56_noload", None)
    base = B53.angles(base_run)
    z = base_run["z"]
    rows = B53.load_rows(h, "t51")

    def state(s: float, name: str) -> dict:
        run = B53.bd_run_full(h, a.work, name, B53.scaled(rows, s))
        if not np.array_equal(run["z"], z):
            raise RuntimeError("quadrature points differ between runs")
        return B53.stations(z, B53.total(base, B53.angles(run), s))["0.95"]

    lin = state(B53.LIN_SCALE, "t56_lin")
    doc = {"lin_scale": B53.LIN_SCALE, "lin": lin, "scales": {}}
    for s in a.scales:
        st = state(s, f"t56_s{s:g}")
        doc["scales"][f"{s:g}"] = {"rdzr": st["rdzr"], "tangent": st["tangent"], "D_rdzr": st["rdzr"] - lin["rdzr"], "D_tangent": st["tangent"] - lin["tangent"]}
        print(f"[{time.time() - t0:6.0f}s] scale {s:g}: RDzr {st['rdzr']:+.5f}, D = {st['rdzr'] - lin['rdzr']:+.5f} deg", flush=True)
    t53 = json.loads((REPO / "logs/l5_twoway/t53/table.json").read_text())
    if "1" in doc["scales"]:
        doc["control_vs_t53_F3"] = doc["scales"]["1"]["rdzr"] - t53["F3"]["t51"]
        doc["control_vs_t53_F2"] = lin["rdzr"] - t53["F2"]["t51"]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
