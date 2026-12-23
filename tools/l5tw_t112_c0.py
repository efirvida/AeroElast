"""L5 two-way T112 step 0 (C0; README amendment A7): T105's wall-network taper correction (``l5tw_t105_blade``: axial and flows parts of the net coupling tau_h, tau_c per unit bending moment) evaluated at
the stations of T105 (eta 0.25 - 0.65, unchanged) and at eta 0.70 - 0.95 (plus the two study stations eta 0.7932 / 0.9483), integrated with the production loads and GJ = K66 of the 0R table exactly as T105's
``l5tw_t105_blade_run.py`` does (``h = -y`` of T100, the full and the axial-only part, the inboard value held ``const`` or ramped to ``zero``).

A stored COMPARATOR for the shell's A_K, not a prediction and not a gate: it replaces the constant extrapolation of T106's B-tau outboard of eta 0.65.  Login node, no mesh, no solve::

    IEA15_DECK_DIR=<deck> scripts/aeroenv.sh python tools/l5tw_t112_c0.py [--out logs/l5_twoway/t112]

A station whose network does not build is recorded with its error and left out (the interpolation then holds the last good value; ``last_good_eta`` says where).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
import l5tw_t105_blade as BL  # noqa: E402
import l5tw_t105_blade_run as R105  # noqa: E402

ETAS = sorted(set(R105.ETAS) | {0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.7932, 0.9483})
FRACS = (0.6, 0.8, 0.95)
L_BLADE, HUB, R_ROTOR = R105.L_BLADE, R105.HUB, R105.R_ROTOR


def network_twist_deg(zq, mh, mc, gj, z_st, tau_h, tau_c, z_s: float, inboard: str) -> float:
    """``deg(integral_0^{z_s} (M_h tau_h + M_c tau_c) / GJ dz)`` with the station values interpolated onto ``zq`` (held beyond the last station); ``inboard == "zero"`` ramps them to zero at the root."""
    zq = np.asarray(zq, float)
    z_st = np.asarray(z_st, float)

    def on_grid(vals):
        out = np.interp(zq, z_st, np.asarray(vals, float))
        if inboard == "zero":
            out = np.where(zq < z_st[0], out * np.clip(zq / z_st[0], 0.0, 1.0), out)
        return out

    return BL.twist_increment(zq, np.asarray(mh, float) * on_grid(tau_h) + np.asarray(mc, float) * on_grid(tau_c), gj, z_s)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t112")
    a = ap.parse_args(argv)
    sys.path.insert(0, str(REPO))
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_core as C5
    import l5tw_t79_yaml as Y
    import l5tw_t97_run as R97
    import l5tw_t102_arith as A102
    import twist_p1 as tp

    t0 = time.time()
    blade = Y.load(R97.YAML)
    tb = A102.table_0r(REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat")
    kp = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())
    mz = np.load(REPO / "logs/l5_twoway/t64/long/means.npz")
    Xb, fb = C5.to_blade_frame_points(mz["X"], -4.0, (0.0, 0.0, -HUB)), C5.to_blade_frame_vectors(mz["F"], -4.0)
    _rows, F_all, _M_all, z_all = bp.bin_rows(Xb, fb, kp[:, :3])
    Fh, Fc = -F_all[:, 1], -F_all[:, 0]  # T100 axes: h = mesh -y, c = mesh -x (as T105's run)
    zq = np.linspace(0.0, 0.95 * R_ROTOR - HUB, 2401)
    gj = np.interp(zq, tb["z"], tb["gj"])
    mh = np.array([np.sum(Fh[z_all > z0] * (z_all[z_all > z0] - z0)) for z0 in zq])
    mc = np.array([np.sum(Fc[z_all > z0] * (z_all[z_all > z0] - z0)) for z0 in zq])
    doc: dict = {"etas": ETAS, "variants": {}, "M_h_0.6R_MNm": float(np.interp(0.6 * R_ROTOR - HUB, zq, mh) / 1e6), "last_good_eta": {}}
    for d in (0.01, 0.02):
        taus, failed = [], {}
        for eta in ETAS:
            try:
                lo, mid, hi = R105.station_nets(blade, eta, d)
                t = BL.taper_tau(lo, mid, hi, 2.0 * d * L_BLADE)
                t["eta"] = eta
                taus.append(t)
            except Exception as exc:  # noqa: BLE001 - a station that does not build is a finding, recorded and left out
                failed[str(eta)] = f"{type(exc).__name__}: {exc}"[:300]
        key = f"d{d}"
        doc["variants"][key] = {"stations": taus, "failed": failed}
        doc["last_good_eta"][key] = max(t["eta"] for t in taus) if taus else None
        z_st = np.array([t["eta"] * L_BLADE for t in taus])
        for part in ("full", "axial_only"):
            for inb in ("const", "zero"):
                th = [t["axial_h" if part == "axial_only" else "tau_h"] for t in taus]
                tc = [t["axial_c" if part == "axial_only" else "tau_c"] for t in taus]
                doc["variants"][key][f"h=-y (T100)|{part}|inboard_{inb}"] = {str(f): network_twist_deg(zq, mh, mc, gj, z_st, th, tc, f * R_ROTOR - HUB, inb) for f in FRACS}
        print(f"d={d}: {len(taus)} stations, failed {sorted(failed)}; net (full, const) at 0.6 / 0.8 / 0.95 R "
              + " / ".join(f"{doc['variants'][key]['h=-y (T100)|full|inboard_const'][str(f)]:+.4f}" for f in FRACS), flush=True)
    base = doc["variants"]["d0.01"]
    for t in base["stations"]:
        print(f"eta {t['eta']:.4f} c_sc {t['c_sc']:+.4f} h_sc {t['h_sc']:+.4f} tau_h {t['tau_h']:+.5f} (axial {t['axial_h']:+.5f} flows {t['flows_h']:+.5f}) tau_c {t['tau_c']:+.5f}")
    doc["elapsed_s"] = time.time() - t0
    (a.out / "c0.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
