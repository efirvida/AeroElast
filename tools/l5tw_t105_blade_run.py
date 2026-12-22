"""L5 T105 step 3 one-off (README plan item 3; run ONLY because the canonical case decided SHELL RIGHT): the taper correction M4 on the IEA-15 blade sections with the stored production loads.

Reads: the official windIO v2 yaml (T97 / T102 wall networks at eta -+ d), the 0R BeamDyn table (GJ = K66), the stored t64 means file (production loads, as T102 A5), T96 / T101 / T93 numbers
quoted in the output as constants.  Reports and arithmetic only; the pure machinery (``l5tw_t105_blade``) is tested on the canonical box.
    IEA15_DECK_DIR=<deck> scripts/aeroenv.sh python tools/l5tw_t105_blade_run.py [--out logs/l5_twoway/t105]
Axes (T100): the network's c points to the trailing edge = mesh -x, its h = mesh -y (T79 / T99's h axis is the opposite of its label), so F_c = -F_x, F_h = -F_y of the mesh-frame production
strip forces; (c, h, z) right-handed, so the twist about +z is the mesh twist (positive = less nose-down).  The h-sign is also run flipped (sensitivity).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
REPO = Path(__file__).resolve().parents[1]
ETAS = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65]
L_BLADE, HUB, R_ROTOR = 117.0, 3.97, 120.97


def station_nets(blade, eta, d):
    import l5tw_t79_section as S
    import l5tw_t79_yaml as Y
    import l5tw_t97_run as R97
    import l5tw_t97_shear_centre as SC

    out = []
    for e in (eta - d, eta, eta + d):
        st = Y.station(blade, e, R97.M_PRIMARY, "linear")
        res = S.integrate(st.outline, st.stacks, st.webs)
        out.append(SC.network_from_section(st.outline, res, st.webs))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t105")
    a = ap.parse_args(argv)
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_core as C5
    import l5tw_t79_yaml as Y
    import l5tw_t97_run as R97
    import l5tw_t102_arith as A102
    import l5tw_t105_blade as BL
    import twist_p1 as tp

    blade = Y.load(R97.YAML)
    tb = A102.table_0r(REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat")
    z_tab, gj_tab = tb["z"], tb["gj"]
    kp = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())
    mz = np.load(REPO / "logs/l5_twoway/t64/long/means.npz")
    Xb = C5.to_blade_frame_points(mz["X"], -4.0, (0.0, 0.0, -HUB))
    fb = C5.to_blade_frame_vectors(mz["F"], -4.0)
    _rows, F_all, _M_all, z_all = bp.bin_rows(Xb, fb, kp[:, :3])
    Fx, Fy = F_all[:, 0], F_all[:, 1]

    doc: dict = {"etas": ETAS, "variants": {}}
    for d in (0.01, 0.02):
        taus = []
        for eta in ETAS:
            lo, mid, hi = station_nets(blade, eta, d)
            t = BL.taper_tau(lo, mid, hi, 2.0 * d * L_BLADE)
            t["eta"] = eta
            taus.append(t)
        z_st = np.array([t["eta"] * L_BLADE for t in taus])
        key = f"d{d}"
        doc["variants"][key] = {"stations": taus}
        zq = np.linspace(0.0, 0.7 * R_ROTOR - HUB, 1401)
        gj = np.interp(zq, z_tab, gj_tab)
        for hs_name, hs in (("h=-y (T100)", -1.0), ("h=+y (flipped)", +1.0)):
            Fh, Fc = hs * Fy, -Fx
            Mh = np.array([np.sum(Fh[z_all > z0] * (z_all[z_all > z0] - z0)) for z0 in zq])
            Mc = np.array([np.sum(Fc[z_all > z0] * (z_all[z_all > z0] - z0)) for z0 in zq])
            for part in ("full", "axial_only", "median"):
                for inb in ("const", "zero"):
                    def tau_of(name):
                        vals = np.array([(t[f"axial_{name}"] if part == "axial_only" else t[f"tau_{name}"]) for t in taus])
                        if part == "median":  # one value for the whole span: the median of the stations eta >= 0.35 (removes the layout-noise of the inboard stations)
                            vals = np.full_like(vals, np.median(vals[z_st >= 0.35 * L_BLADE - 1e-9]))
                        out = np.interp(zq, z_st, vals)
                        if inb == "zero":
                            out = np.where(zq < z_st[0], out * np.clip(zq / z_st[0], 0.0, 1.0), out)
                        return out
                    Tx = Mh * tau_of("h") + Mc * tau_of("c")
                    Tf = Mh * tau_of("h")
                    res = {}
                    for fr in (0.4, 0.5, 0.6, 0.7):
                        zs = fr * R_ROTOR - HUB
                        res[f"{fr}"] = {"total": BL.twist_increment(zq, Tx, gj, zs), "flap_part": BL.twist_increment(zq, Tf, gj, zs), "edge_part": BL.twist_increment(zq, Tx - Tf, gj, zs)}
                    doc["variants"][key][f"{hs_name}|{part}|inboard_{inb}"] = res
    doc["canonical_validation_fraction_of_m4_shift"] = "M1 C: 0.98 / 0.88 / 0.80; M2 B: 0.94 / 0.83 / 0.77 (windows a / b / c, report.json)"
    doc["reference_numbers"] = {"S_0.6R_slab_minus_BDlin": 0.3175, "W1_linear_box_read": 0.2671, "P_rest_T101_0.6R": 0.309, "T102_lever_law_estimate": [0.23, 0.24], "D3_gain_pp_per_deg_T96": 1.64}
    (a.out / "blade.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    base = doc["variants"]["d0.01"]
    for k, v in base.items():
        if k == "stations":
            for t in v:
                print(f"eta {t['eta']:.2f} c_sc {t['c_sc']:+.4f} h_sc {t['h_sc']:+.4f} tau_h {t['tau_h']:+.5f} (axial {t['axial_h']:+.5f} flows {t['flows_h']:+.5f}) tau_c {t['tau_c']:+.5f} (axial {t['axial_c']:+.5f} flows {t['flows_c']:+.5f})")
        else:
            print(k, {fr: {q: round(x, 4) for q, x in r.items()} for fr, r in v.items() if fr == "0.6"})
    return 0


if __name__ == "__main__":
    sys.exit(main())
