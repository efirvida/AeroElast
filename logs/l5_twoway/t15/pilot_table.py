"""T15c pilot table: python3 -I pilot_table.py <run dir> [<run dir> ...]  (stdlib only).

Per run: element/node counts of solid.log, Max Vel [m/s] at steps 21/41/71/100/150, max-displacement node + position at 150,
preCICE iterations per window over windows 100-150 (fluid.log "coupling iter" lines: window w has iteration 0..k, k+1 iterations).
"""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

STEPS = (21, 41, 71, 100, 150)

for d in map(Path, sys.argv[1:]):
    rows = list(csv.DictReader(open(d / "results" / "structural_report.csv")))
    by = {int(r["TimeStep"]): r for r in rows}
    m = re.search(r"nodes=(\d+) elements=(\d+)", (d / "solid.log").read_text())
    it = defaultdict(int)
    for line in open(d / "fluid.log", errors="replace"):
        g = re.search(r"coupling iter: window=(\d+) iteration=(\d+)", line)
        if g:
            it[int(g[1])] = max(it[int(g[1])], int(g[2]) + 1)
    w = [it[k] for k in range(100, 150) if k in it]
    last = max(by)
    vel = " ".join(f"{s}:{float(by[s]['Max Vel [m/s]']):.3g}" if s in by else f"{s}:-" for s in STEPS)
    r = by[min(150, last)]
    print(f"{d.name}: nodes={m[1] if m else '?'} elements={m[2] if m else '?'} steps={last}")
    print(f"   MaxVel {vel}")
    print(f"   maxdisp@{r['TimeStep']} {float(r['Max Disp [m]']):.4g} m node {r['Max Disp Node']} pos {r['Max Disp Pos (x;y;z)']}")
    print(f"   iterations/window 100-150: mean {sum(w)/max(len(w),1):.2f} min {min(w, default=0)} max {max(w, default=0)} (n={len(w)})")
