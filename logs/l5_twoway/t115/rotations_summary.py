"""T115 follow-up 3: where the rotation dofs above 0.5 rad of the stored fields are (distribution by part, chord fraction and span; the web-end group), on the stored products only."""
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t115_strip47 as S  # noqa: E402

for n in ("N20_t14", "N30_t14", "N30s", "N40s"):
    span = np.asarray(np.load(S.REFS[n][0])["span_dir"], float)
    for op in ("K", "Keff"):
        d = np.load(S.T115 / "fields" / f"{n}_{op}.npz")
        X, u6, sup = np.asarray(d["X"], float), np.asarray(d["u"], float), np.asarray(d["sup"], bool)
        loc = S.locate_rotations(X, sup, u6, span, threshold=0.5)
        rows = loc["rows"]
        rot = np.abs(u6[:, 3:6])
        nodes_big = np.flatnonzero((rot > 0.5).any(axis=1))
        cf = np.array([r["chord_fraction"] for r in rows])
        sp = np.array([r["span_m"] for r in rows])
        part = np.array([r["part"] for r in rows])
        val = np.array([abs(r["value"]) for r in rows])
        npart = np.array([abs(r["normal_part"]) for r in rows])
        tang = np.array([r["tangential_norm"] for r in rows])
        web_end = (sp > 112.0) & (sp < 112.35)
        te = (cf > 0.85) | (cf < 0.05)
        print(f"{n}_{op}: nodes with a dof > 0.5 rad: {len(rows)} (of {len(X)}); dofs {loc['n_dofs_above']}; max {rot.max():.2f} rad")
        print(f"   skin {int((part == 'skin').sum())} / non-coupling {int((part != 'skin').sum())}; span range of the big-rotation nodes {sp.min():.1f} - {sp.max():.1f} m; median |n.rot| / |rot_tangential| of the nodes: {np.median(npart):.3f} / {np.median(tang):.3f}")
        h, _ = np.histogram(cf, bins=[0, 0.05, 0.15, 0.3, 0.45, 0.6, 0.85, 0.95, 1.0001])
        print("   chord-fraction bins [0,.05,.15,.3,.45,.6,.85,.95,1]:", h.tolist())
        hs, _ = np.histogram(sp, bins=[0, 60, 80, 100, 105, 110, 112, 112.35, 117.5])
        print("   span bins [0,60,80,100,105,110,112,112.35,117.5] m:", hs.tolist())
        we = [r for r in rows if 112.0 < r["span_m"] < 112.35 and r["part"] != "skin"]
        print(f"   WEB-END group (non-coupling, span 112.0 - 112.35 m): {len(we)} nodes, max |rot| {max([abs(r['value']) for r in we], default=0):.2f}; all non-coupling nodes with dof > 0.5: {int((part != 'skin').sum())}; those within 112.0 - 112.35 m: {len(we)}")
        te_skin = [r for r in rows if r["part"] == "skin" and (r["chord_fraction"] > 0.85 or r["chord_fraction"] < 0.05)]
        print(f"   skin nodes at the TE / LE ends (fraction > 0.85 or < 0.05): {len(te_skin)} of {int((part == 'skin').sum())} skin nodes; their max |rot| {max([abs(r['value']) for r in te_skin], default=0):.2f}; component z share {np.mean([r['component'] == 'z' for r in te_skin]) if te_skin else 0:.2f}")
