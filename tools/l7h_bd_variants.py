"""T64 (b)/(c): BeamDyn (L5 deck, rated, hub 3.97, K via the deck) under load-set variants, precone -4 (up+4) and 0 (up+0).

Reuses ``tools/l7c_cone_beamdyn`` for the cone mapping (``rows_to_driver``, ``_coned_write_driver``; T70 / L115: blade-frame rows, ``GlbRotBladeT0 = True``; the T64 numbers used the defective rotated rows) and copies
``run_one`` only to also keep every node's deflection and all root channels.  The rows are the cached ``rows_v2_v3.json``
(``tools/l7h_loads.py``): BeamDyn-frame point loads (eta, F, M) per 0.5 m bin from the L95 (v2, old frame) and the S40 (v3) nodal loads.
Variants: v2 | v3 | v3_noax (spanwise force zeroed) | v2_axdelta (v2 + the v3-v2 spanwise force only) | v3_axflip (spanwise sign flipped).
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l7c_cone_beamdyn as C  # noqa: E402
import twist_p1 as tp  # noqa: E402


def run_one(work, name, up, rows_global):
    import diagnose_radii_beamdyn as dmr
    import l5_oneway_bd_parity as p

    C.CFG["up"] = up
    tp.write_driver = C._coned_write_driver
    try:
        ctx = {"work": Path(work), "deck_dir": p.DECK_DIR, "beamdyn": p.BEAMDYN, "dmr": dmr, "hashes": {}}
        deck, names, data = tp.run_case(ctx, name, dynamic=True, omega=C.OMEGA, rows=rows_global)
    finally:
        tp.write_driver = C._ORIG_WRITE_DRIVER
    row = tp.pick_row(data, True)
    td, rd = tp.node_fields(names, row, len(deck.eta))
    col = {h: i for i, h in enumerate(names)}
    twist = np.rad2deg(tp.wm_z_angle(rd[:, 2]))
    return {"tip_flap_m": float(td[-1, 0]), "tip_edge_m": float(-td[-1, 1]), "tip_axial_m": float(td[-1, 2]),
            "tip_twist_deg": float(twist[-1]), "root": {k: float(row[col[k]]) for k in names if k.startswith("Root")},
            "td": td.tolist(), "z_qp": np.asarray(deck.qp)[:, 2].tolist(), "twist_deg": twist.tolist()}


def variants(r2, r3):
    v = {"v2": r2.copy(), "v3": r3.copy()}
    a = r3.copy(); a[:, 3] = 0.0; v["v3_noax"] = a
    b = r2.copy(); b[:, 3] += r3[:, 3] - r2[:, 3]; v["v2_axdelta"] = b
    c = r3.copy(); c[:, 3] = -c[:, 3]; v["v3_axflip"] = c
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--rows", type=Path, default=REPO / "logs/l3v2/p7h/rows_v2_v3.json")
    ap.add_argument("--out", type=Path, default=REPO / "logs/l3v2/p7h/bd_variants.json")
    ap.add_argument("--ups", type=float, nargs="+", default=[4.0, 0.0])
    ap.add_argument("--only", nargs="*", default=None)
    args = ap.parse_args()
    d = json.loads(args.rows.read_text())
    r2, r3 = np.array(d["rows_v2"]), np.array(d["rows_v3"])
    out = {}
    for up in args.ups:
        for name, rows in variants(r2, r3).items():
            if args.only and name not in args.only:
                continue
            res = run_one(args.work, f"up{up:+g}_{name}", up, C.rows_to_driver(rows, up))
            out[f"up{up:+g}/{name}"] = res
            print(f"up{up:+g} {name:11s} flap {res['tip_flap_m']:8.4f} edge {res['tip_edge_m']:7.4f} twist {res['tip_twist_deg']:8.4f} "
                  f"RootMyr {res['root']['RootMyr'] / 1e6:8.3f} RootFzr {res['root']['RootFzr'] / 1e3:8.2f} kN", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
