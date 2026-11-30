"""T76 / S52: facts about the configuration actually built, read from the cached shell mesh arrays and from the solid template (no solve; seconds):

  shell (N = 15 / 20 / 30 raw arrays of the gmsh chord-scaled mesh):
    * surfaces and the materials of their layups, whether any layup uses the yaml ``adhesive`` (it does not);
    * the TE: nodes shared by elements of the arc coordinate s = 0 and of s = 1 (the SS and PS skins close in ONE node line, no adhesive / filler laminate);
    * the web junction: web elements' nodes shared with skin elements (their inset to the skin mid-surface, ``tests.support.v2_blade._inset``) and web-only nodes (not moved): the web
      spans the skin mid-surfaces; web height end-to-end after the inset vs before; elements across the web height.
  solid (template at z 76, tmax 0.03 / 0.02, and the true-loft levels 71 / 76 / 81):
    * skin cells at the web feet (cell index, total laminate depth), web layers, web chart line length, TE band limits (a_end, A_b), film, adhesive gap thickness at the band tip,
      depth of the inner foot node and of the mid-surface node of the foot columns.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7t_facts.py > logs/l3v2/p7t76/facts.txt
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
CACHE = Path(os.environ.get("V2_BLADE_CACHE_DIR", Path(os.environ.get("SCRATCH", "")) / "tmp/v2_blade_cache"))
KEYS = {15: "f672b20c1a569cc0eb493d0a", 20: "b2eef6e47cbe93c909118f39", 30: "85cfd818f48d67a2e238a90d"}


def shell_facts(N):
    import tests.support.v2_blade as VB

    raw = dict(np.load(CACHE / f"v2blade-{KEYS[N]}.npz", allow_pickle=True))
    t = json.loads(bytes(raw["tables_json"]).decode())
    surf = np.asarray(raw["surfaces"])
    lid = np.asarray(raw["layup_id"])
    el = np.asarray(raw["elements"])
    X0 = np.asarray(raw["nodes"], float)
    X1 = VB._inset(raw)
    P = np.asarray(raw["params"])
    print(f"\n## shell N{N}: nodes {len(X0)}, elements {len(el)} (skin {int((surf == 'skin').sum())}, web0 {int((surf == 'web0').sum())}, web1 {int((surf == 'web1').sum())}), layups {len(t['layups'])}")
    for s in t["surfaces"]:
        mats = sorted({n for i in np.unique(lid[surf == s]) for n, _, _ in t["layups"][i]})
        print(f"  surface {s}: materials {mats}")
    print(f"  layups using 'adhesive': {sum(any(n == 'adhesive' for n, _, _ in l) for l in t['layups'])} (yaml material 'adhesive' is not in the shell material table: {'adhesive' in t['materials']})")
    # TE closure: node appearing with s ~ 0 in some element and s ~ 1 in another
    s0, s1 = set(), set()
    for k in np.flatnonzero(surf == "skin"):
        for j, n in enumerate(el[k]):
            if n < 0:
                continue
            sv = P[k, j, 1]
            if sv < 1e-9:
                s0.add(int(n))
            if sv > 1 - 1e-9:
                s1.add(int(n))
    both = s0 & s1
    zte = X0[sorted(both), 2] if both else np.array([])
    print(f"  TE: nodes with arc coordinate s = 0: {len(s0)}, s = 1: {len(s1)}, the SAME node ids in both: {len(both)} (span {zte.min() if len(zte) else float('nan'):.1f} .. {zte.max() if len(zte) else float('nan'):.1f} m) "
          "-> the SS and PS skins close in one shared node line; no filler / adhesive element")
    # web junction at the ring nearest 76
    skin_nodes = set(el[surf == "skin"].ravel().tolist()) - {-1}
    for w in ("web0", "web1"):
        wn = sorted(set(el[surf == w].ravel().tolist()) - {-1})
        slope = 0.057  # dz/dy of the tilted yaml section planes at z 76 (L120: 0.050 at z 70, 0.065 at z 85)
        zp = X0[wn, 2] - slope * X0[wn, 1]
        zref = zp[np.argmin(np.abs(X0[wn, 2] - 76.0))]
        ring = [n for n, v in zip(wn, zp, strict=True) if abs(v - zref) < 0.03]  # the web nodes of the ring nearest z 76 (tilted section plane)
        zr = X0[ring, 2].mean()
        sh_r = [n for n in ring if n in skin_nodes]
        wo_r = [n for n in ring if n not in skin_nodes]
        if not ring:
            continue
        # order along the web by y: the two shared nodes are the ends
        sh_r = sorted(sh_r, key=lambda n: X0[n, 1])
        d = np.linalg.norm(X1[sh_r] - X0[sh_r], axis=1) if sh_r else np.array([])
        L0 = np.linalg.norm(X0[sh_r[0]] - X0[sh_r[-1]]) if len(sh_r) >= 2 else float("nan")
        L1 = np.linalg.norm(X1[sh_r[0]] - X1[sh_r[-1]]) if len(sh_r) >= 2 else float("nan")
        moved_only = np.linalg.norm(X1[wo_r] - X0[wo_r], axis=1).max() if wo_r else 0.0
        print(f"  {w} (ring z {zr:.2f}): nodes {len(ring)}: shared with skin {len(sh_r)} (inset distance {np.round(d * 1e3, 1).tolist()} mm), web-only {len(wo_r)} (max move {moved_only:.1e} m); "
              f"end-to-end length OML {L0:.4f} m -> after inset {L1:.4f} m ({(L1 / L0 - 1) * 100:+.2f} %); elements across the height {len(ring) - 1}")


def solid_facts():
    import l7q_geom as G
    import l7q_loft as Lq

    pv = G.Prov()
    for z in (71.0, 76.0, 81.0):
        lv = pv.lev(z)
        print(f"\n## solid / yaml z {z:g}: chord {lv.chord:.4f} m, OML closed at the TE (|P(0) - P(1)| = {np.linalg.norm(lv.P(0.0) - lv.P(1.0)):.1e} m)")
        for w in lv.webs:
            ci = lv.cell_index(w["sA"]), lv.cell_index(w["sB"])
            ln = float(np.linalg.norm(w["B"] - w["A"]))
            tw = sum(t for _, t in w["layers"])
            dA, dB = lv.depth_total(w["sA"]), lv.depth_total(w["sB"])
            print(f"  {w['name']}: chart line length {ln:.4f} m, laminate {tw * 1e3:.2f} mm (biax / foam / biax), feet in skin cells {ci} with laminate depth {dA * 1e3:.2f} / {dB * 1e3:.2f} mm; "
                  f"inner-face to inner-face {ln - dA - dB:.4f} m (approx., chart line minus the two depths), mid-surface to mid-surface {ln - 0.5 * (dA + dB):.4f} m")
        DS, DP = lv.cell_cum[1][-1], lv.cell_cum[16][-1]
        a_end, A_b = Lq.band_limits(lv, DS, DP)
        r = lv.ray_partner(lv.s_at_arc(np.array([a_end, A_b])))
        print(f"  TE band: stacks of cells 1 / 16 ({DS * 1e3:.2f} / {DP * 1e3:.2f} mm), from the wedge fit f >= {Lq.FMIN} at arc {a_end * 1e3:.1f} mm to A_b {A_b * 1e3:.1f} mm; normal-ray thickness there {r[0][1] * 1e3:.2f} / {r[1][1] * 1e3:.2f} mm; "
              f"film {Lq.GMIN * 1e3:.2f} mm: adhesive gap {(r[0][1] - min(1.0, (r[0][1] - Lq.GMIN) / (DS + DP)) * (DS + DP)) * 1e3:.2f} mm at the tip of the band")
    for tmax in (0.03, 0.02, 0.01):
        R = pv.lev(76.0)
        T = Lq.build_template(R, 0.036 * R.chord, tmax, "bonded")
        foot = {}
        for wd in T.webs:
            for end in ("A", "B"):
                c = T.foot_col[("foot", wd["wi"], end, 0)]
                kt = T.ktot_col[c]
                k = int(np.argmin(np.abs(T.Dn[: kt + 1] - 0.5 * T.Dn[kt])))
                foot[(wd["name"], end)] = (kt, round(float(T.Dn[kt]) * 1e3, 2), k, round(float(T.Dn[k]) * 1e3, 2), round(float(T.Dn[k] / T.Dn[kt]), 4))
        print(f"\n## solid template z 76, tmax {tmax}: N2 {T.N2}, NQ {T.NQ}, columns {T.nc}, band stations {T.nb}, depth levels {len(T.Dn)}; web grid Q = {[wd['Q'] for wd in T.webs]}, J = {[wd.get('J') for wd in T.webs]}")
        print("  foot column 0 of each web end: (inner level, inner depth mm, level nearest half depth, its depth mm, fraction):", foot)


if __name__ == "__main__":
    for N in (15, 20, 30):
        shell_facts(N)
    solid_facts()
