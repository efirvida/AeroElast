"""Tip flap deflection (row F1) for the change of load measured by `tools/boxcut_outer_check.py`: beam influence line with the flap stiffness of the BeamDyn blade file and the stored nodal load of the closing runs.

The change of load is placed at its own lever arm (change of root moment / change of thrust), so it needs no profile. Straight cantilever, bending only.
Usage: python tools/boxcut_outer_flap.py <BeamDyn blade file>
"""
import json
import sys
from pathlib import Path

import numpy as np

import l5tw_t133_split as T
from l5tw_t132_d3 import read_blade_tables

eta, K, _ = read_blade_tables(Path(sys.argv[1]).read_text())
L = 117.0
s = np.linspace(0.0, L, 4001)
EI = {k: np.interp(s, eta * L, K[:, i, i]) for k, i in (("K44", 3), ("K55", 4))}
flap = min(EI, key=lambda k: EI[k][: len(s) // 2].mean())
print("flap stiffness taken from", flap, {k: f"{v[len(s) // 2]:.2e}" for k, v in EI.items()})


def tip(z):
    """Tip deflection per unit force at height z above the root."""
    y = np.clip(np.asarray(z, float)[..., None] - s, 0, None) * (L - s) / EI[flap]
    return ((y[..., 1:] + y[..., :-1]) / 2 * np.diff(s)).sum(-1)


for n in ("n20", "n30"):
    d = np.load(T._p(n)["loads"])
    X, F = d["X"], d["total"]
    z = X[:, 2] - X[:, 2].min()
    k = np.argmax(np.abs(F.sum(0)))
    bins = np.linspace(0, L + 0.1, 400)
    f, m = np.histogram(z, bins, weights=F[:, k])[0], np.histogram(z, bins, weights=F[:, k] * z)[0]
    base = abs(float((f * tip((bins[1:] + bins[:-1]) / 2)).sum()))
    out = {q: np.array(v) for q, v in json.loads((T.REPO / f"logs/box_twist_read/outer_{n}.json").read_text()).items()}
    print(f"{n}: load axis {k}, total {F.sum(0).round(0)} N, stored mean load gives {base:.2f} m at the tip; thrust in the check {out['flat_cut'][0]:.0f} N")
    for q in ("held", "far", "flat_cut"):
        dv = out[q] - out["anchored"]
        arm = dv[2] / dv[0]
        low = X[:, 2].min()
        print(f"   {q:8s} minus anchored: thrust {dv[0]:+.0f} N at {arm:.1f} m from the rotor axis or root datum -> F1 {100 * dv[0] * tip(arm) / base:+.3f} % of the tip deflection   (lowest node z {low:.2f})")
