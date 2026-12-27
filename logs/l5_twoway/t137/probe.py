"""T137 FINDINGS probe (login, numpy only): junction counts and windows of the strip rings of the new field, T53 tool definitions."""
import sys
from pathlib import Path
import numpy as np
OUT = Path(__file__).resolve().parent; REPO = OUT.parents[2]; sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33
orig = T33.structure_path
T33.structure_path = lambda mesh: OUT / f"structure_{mesh}.npz" if mesh == "t137" else orig(mesh)
T33.FIELDS["t137"] = ("t137", REPO / "logs/l5_twoway/t128/ring_n20/long/means.npz")
T33.use_snapshot(REPO)
m = T33.Mesh("t137")
reg = []
for zz, skin in m.groups:
    full = m.full_ring(skin); g = T33.ring_geometry(m, full); w = T33.junction_window(g)
    j = full[g["deg"] >= 3]
    reg.append((zz, w, len(j), int(m.touches_web[j].sum()), len(full) - len(skin)))
zr = np.array([r[0] for r in reg]); has = np.array([r[1] is not None for r in reg])
print("rings", len(reg), "z from", zr.min(), "regular", int(has.sum()), "| regular rings whose 4 junctions do NOT all touch a web:", [(round(r[0], 2), r[3], r[4]) for r in reg if r[1] is not None and r[3] < 4])
print("z of last ring with web interior nodes:", max(r[0] for r in reg if r[4] > 0))
for k in (4, 10, 11, 12, 36, 37, 38, 39, 46, 47, 48, 49, 50, 51, 52):
    ring = m.strip_rings[k]; z = float(m.Xb[ring, 2].mean()); full = m.full_ring(ring); g = T33.ring_geometry(m, full)
    j = g["deg"] >= 3; own = T33.junction_window(g); win = m.window(z, g)
    near = np.abs(zr - z); i = int(np.argmin(np.where(has, near, np.inf)))
    print(f"strip {k} z {z:.2f} n_skin {len(ring)} n_full {len(full)} junctions {int(j.sum())} (touch web {int(m.touches_web[full[j]].sum())}) f_j {np.round(np.sort(g['f'][j]), 3).tolist()} own {own is not None} window {None if win is None else tuple(round(x, 3) for x in win)} nearest regular ring dz {zr[i] - z:+.2f} (web-touching junctions {reg[i][3]}, web interior nodes {reg[i][4]})")
