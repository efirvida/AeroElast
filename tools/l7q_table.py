"""T73 / S49: compact tables of the lever fit D = a + b * lever (flap D_F, edge D_E), shell (N15 / N20 / N30, two twist reads) against every solid run, per window.

For each window the lever is z_s - (z_ra + z_rb) / 2 at the shell load stations beyond the window (``shell_comp_N<N>.json``, ``tools/l7q_shellcomp.py``); the solid is evaluated at the SAME load points (z_s, y0(z_s)).
Columns: b_F, a_F (fit over the stations), D_F at the last station (lever to the tip), gap to the straight-beam recon of the SONATA own-adhesive 6x6 at the tip lever (the taper term the L118 text calls b * lever + a),
b_E gap (D_E minus the recon: the L118 D_E slope), and the same fit over the FAR stations only (load points >= 1.5 chords beyond the window end: levers >= 24 m), where the load-introduction end effect of the shell
rings (min-norm distribution on one ring) has decayed.

    python tools/l7q_table.py <out.txt> <shell1.json> [<shell2.json> ...] -- <solid1.json> [<solid2.json> ...]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7q_report as RP  # noqa: E402

WIN = ((71.0, 76.0), (76.0, 81.0), (71.0, 81.0))
FAR = 24.0


def fitline(lev, y, mask=None):
    if mask is not None:
        lev, y = lev[mask], y[mask]
    p = np.polyfit(lev, y, 1)
    return p[0], p[1]


def row(name, lev, dF, dE, gF, gE):
    far = lev >= FAR
    bF, aF = fitline(lev, dF)
    bFf, aFf = fitline(lev, dF, far) if far.sum() >= 2 else (np.nan, np.nan)
    bG, aG = fitline(lev, gF)
    bE, aE = fitline(lev, gE)
    return (f"{name:26s} b_F {bF:+.5f} a_F {aF:+.4f} | far b_F {bFf:+.5f} a_F {aFf:+.4f} | D_F(tip) {dF[-1]:+.4f} gap_F(tip) {gF[-1]:+.4f} | gap b_F {bG:+.5f} a {aG:+.4f} | gap b_E {bE:+.5f} a {aE:+.3f}", bF, bFf, dF[-1], gF[-1], bE)


def main():
    out = Path(sys.argv[1])
    sep = sys.argv.index("--")
    shells = [json.load(open(f)) for f in sys.argv[2:sep]]
    names = [Path(f).stem.replace("shell_comp_", "shell ") for f in sys.argv[2:sep]]
    solids = sys.argv[sep + 1:]
    r0 = RP.r0_func(shells[0])
    lines = []
    for ra, rb in WIN:
        mid = 0.5 * (ra + rb)
        lines.append(f"\n=== window z {ra:g}-{rb:g} (mid {mid:g})   [lever = z_s - mid; far = lever >= {FAR:g} m]")
        for sh, nm in zip(shells, names, strict=False):
            for kind in ("mean", "mean_skinw"):
                rows = RP.shell_D(sh, kind, ra, rb)
                lev = rows[:, 0] - mid
                g = RP.recon_gap(mid, rows[:, 0])
                lines.append(row(f"{nm} {kind.replace('mean_skinw', 'skinw')}", lev, rows[:, 1], rows[:, 2], rows[:, 1] - g[:, 0], rows[:, 2] - g[:, 1])[0])
        rows = RP.shell_D(shells[0], "mean", ra, rb)
        zs, ys = rows[:, 0], rows[:, 4]
        lev = zs - mid
        g = RP.recon_gap(mid, zs)
        for f in solids:
            res = json.load(open(f))
            tag = Path(f).stem
            for read in RP.READS:
                try:
                    S = RP.solid_D(res, ra, rb, zs, ys, read=read)
                except KeyError:
                    continue
                lines.append(row(f"solid {tag} {read}", lev, S[:, 0], S[:, 1], S[:, 0] - g[:, 0], S[:, 1] - g[:, 1])[0])
    out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
