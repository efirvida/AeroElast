"""T71 / S48 (1): S14 section table of SONATA (2026 + ANBA4) on the repo yaml in the deck frame, and the section-level shear-centre / tension-centre comparison vs the deck 6x6.

Reads the SONATA station files (``tools/l7n_sonata.py``) through ``l7n_bd.load_sonata`` (a station SONATA cannot build is the linear interpolation of its neighbours, flagged), writes
``logs/l3v2/p7n71/sections/sonata_yaml.json`` (``{"source","provenance","eta","z_m","K","M","notes"}`` as S14, deck frame and DOF order [Fx Fy Fz Mx My Mz], x flap, y = -edge) and prints,
per deck station, SONATA / deck for the diagonals, the section shear centre (SC) and tension centre (TC) from the compliance S = K^-1:

  SC: shear force Fx at (x0, y0) from the reference axis twists no section: kappa_z = S[5,0] Fx - S[5,5] y0 Fx = 0  ->  y0 = S[5,0] / S[5,5];  Fy at x0: x0 = -S[5,1] / S[5,5].
  TC: axial force at (x0, y0) bends no section: [y0, -x0] = -inv(S[3:5,3:5]) S[3:5,2].
  GJ_eff = 1 / S[5,5] (torsional stiffness with the shear coupling condensed out, free shear), EI_eff = 1 / S[3,3], 1 / S[4,4].

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7n_tables.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l7n_bd as NB  # noqa: E402
import twist_p1 as tp  # noqa: E402

DECK = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
OUT = REPO / "logs/l3v2/p7n71/sections"
R = 117.0


def centres(K):
    S = np.linalg.inv(K)
    sc = np.array([-S[5, 1] / S[5, 5], S[5, 0] / S[5, 5]])
    m = -np.linalg.solve(S[3:5, 3:5], S[3:5, 2])  # [y0, -x0]
    tc = np.array([-m[1], m[0]])
    return sc, tc, 1.0 / S[5, 5], 1.0 / S[3, 3], 1.0 / S[4, 4]


def table(name, eta, K):
    rows = [centres(k) for k in K]
    return {"sc": np.array([r[0] for r in rows]), "tc": np.array([r[1] for r in rows]), "gj": np.array([r[2] for r in rows]), "ei_x": np.array([r[3] for r in rows]),
            "ei_y": np.array([r[4] for r in rows]), "name": name}


def main():
    eta, Kd, Md = tp.parse_blade(DECK)
    noadh = len(sys.argv) > 1 and sys.argv[1] == "noadh"
    root = NB.NOADH_DIR if noadh else None
    Ks, Ms = NB.load_sonata(eta, root)
    have = NB._station_files(root)
    interp = [float(e) for e in eta if not any(abs(e - h) < 1e-9 for h in have)]
    notes = ["SONATA 2026 (c067e7a) + ANBA4 (9204862) on tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml, mesh 400, SONATA's own TE adhesive; the pipeline of the official deck "
             "(beam_struct_eval: BeamDyn frame + twist rotation), validated: eta 0.7 equals SONATA's regression reference to 3e-13.",
             f"deck stations SONATA could not build and filled by linear interpolation of the neighbouring SONATA stations: {interp}"]
    OUT.mkdir(parents=True, exist_ok=True)
    z = np.interp(eta, [0, 1], [0, R])
    (OUT / ("sonata_noadh.json" if noadh else "sonata_yaml.json")).write_text(json.dumps({"source": "sonata_noadh" if noadh else "sonata_yaml", "provenance": notes[0], "eta": eta.tolist(), "z_m": z.tolist(), "K": Ks.tolist(), "M": Ms.tolist(), "notes": notes}) + "\n")
    td, ts = table("deck", eta, Kd), table("sonata", eta, Ks)
    np.set_printoptions(precision=4, linewidth=200)
    print("eta    z    | EA s/d  EI_edge s/d EI_flap s/d  GJ s/d | GJeff s/d  EIx s/d  EIy s/d | SC (x,y) m deck | SC sonata | TC deck | TC sonata | k16 k26 deck | son [N]")
    for i, e in enumerate(eta):
        d = np.diag(Kd[i])
        s = np.diag(Ks[i])
        print(f"{e:5.3f} {e * R:6.1f} | {s[2] / d[2]:6.3f} {s[3] / d[3]:6.3f} {s[4] / d[4]:6.3f} {s[5] / d[5]:6.3f} | {ts['gj'][i] / td['gj'][i]:6.3f} {ts['ei_x'][i] / td['ei_x'][i]:6.3f} "
              f"{ts['ei_y'][i] / td['ei_y'][i]:6.3f} | SC d ({td['sc'][i][0]:+.3f},{td['sc'][i][1]:+.3f}) s ({ts['sc'][i][0]:+.3f},{ts['sc'][i][1]:+.3f}) | TC d ({td['tc'][i][0]:+.3f},{td['tc'][i][1]:+.3f}) "
              f"s ({ts['tc'][i][0]:+.3f},{ts['tc'][i][1]:+.3f}) | k16 {Kd[i][0, 5]:+.3e} {Ks[i][0, 5]:+.3e} k26 {Kd[i][1, 5]:+.3e} {Ks[i][1, 5]:+.3e}")
    res = {"eta": eta.tolist(), "deck": {k: v.tolist() for k, v in td.items() if k != "name"}, "sonata": {k: v.tolist() for k, v in ts.items() if k != "name"}}
    (OUT / ("centres_deck_noadh.json" if noadh else "centres_deck_sonata.json")).write_text(json.dumps(res) + "\n")


if __name__ == "__main__":
    main()
