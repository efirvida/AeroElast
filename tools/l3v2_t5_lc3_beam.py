"""L3 v2 closure T5 (odd/tasks/l3-v2-closure.md): is the S-2 LC3 edgewise tip excess the static face of S-1 EI_edge?

Euler-Bernoulli tip deflection under a tip force, delta ~ int_0^L (L - z)^2 / EI(z) dz, evaluated once with the shell's own
sectional EI (S-1 extraction, same mesh as the S-2 test) and once with the BeamDyn deck EI on the same stations. The ratio
is the tip excess the sectional stiffness alone predicts. Flap (LC2, measured +4.95 %) is the control channel. Principal-axis
twist coupling is ignored on both sides alike, so it enters the ratio only to second order.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l3v2_t5_lc3_beam.py logs/l3v2/t5_beam.json
"""

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))

from tests.validation.blade.v2.test_v2_iea15mw_s1_sectional import compute_s1_v2, mid_errors  # noqa: E402


def tip_compliance(z, ei, length):
    m = np.isfinite(ei) & (ei > 0)
    return float(np.trapezoid((length - z[m]) ** 2 / ei[m], z[m]))


def main():
    out = Path(sys.argv[1])
    r = compute_s1_v2()
    z = np.asarray(r["z"], float)
    length = float(z.max())
    res = {"mid_errors": mid_errors(r), "z": z.tolist()}
    for ch in ("edge", "flap"):
        a, b = np.asarray(r[f"ei_{ch}"], float), np.asarray(r[f"ei_{ch}_bd"], float)
        ratio = tip_compliance(z, a, length) / tip_compliance(z, b, length) - 1
        res[ch] = {"predicted_tip_excess_pct": 100 * ratio, "ei": a.tolist(), "ei_bd": b.tolist()}
        print(f"{ch}: sectional EI predicts tip deflection {100 * ratio:+.2f} % vs deck", flush=True)
    print("measured S-2: LC3 edge +10.87 % (ring +10.84 %), LC2 flap +4.95 %; S-1 mid errors", res["mid_errors"])
    out.write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
