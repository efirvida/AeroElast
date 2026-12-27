"""T134, diagnostic AFTER the corrected closing check (addenda 7 / 8): the part of F's torque about z the band model left out (-f_x y: F's chordwise forces at flap offsets), per band, as twist. Run from the repository root."""
import json
import sys

sys.path.insert(0, "tools")
import l5_oneway_bd_parity as bp
import l5tw_t5d_core as C5D
import l5tw_t134_section as T
import numpy as np
import twist_p1 as tp
from l5tw_t133_split import _match

bt = json.load(open("logs/l5_twoway/t134/u1_bendtwist.json"))
ck = json.load(open("logs/l5_twoway/t134/u1_check.json"))
kp = tp.read_keypoints((T.T133DIR / "n20/bd/up4_noload/bd_primary.dat").read_text())[:, :3]
for tag in T.TAGS:
    sh = T.load_shell(tag)
    lz = np.load(T.T133DIR / tag / "loads.npz")
    to = _match(lz["X"], sh["X"])
    Xf, Ff = sh["Xb"][to], C5D.to_blade_frame_vectors(np.asarray(lz["F"], float), -4.0)
    for r, c, k in zip(bt[tag][1:5], bt["beamdyn"][1:5], ck[tag]):
        w = r["box_without_edge_load"]
        zm = 0.5 * (T.station_z(r["band"][0]) + T.station_z(r["band"][1]))
        ax = bp.ref_axis_mesh(kp, np.array([zm]))[0]
        m = Xf[:, 2] > zm
        mz_x, mz_y = float(np.sum(Ff[m, 1] * (Xf[m, 0] - ax[0]))), float(-np.sum(Ff[m, 0] * (Xf[m, 1] - ax[1])))
        ex_s, ex_b = np.degrees(w["dtheta_T_mean"] * mz_y), np.degrees(c["dtheta_T_mean"] * mz_y)
        print(f"{tag} {r['band']} Mz of F: f_y x {mz_x / 1e3:.1f} kN m, -f_x y {mz_y / 1e3:.1f} kN m | twist of the left-out part: shell {ex_s:+.4f} BeamDyn {ex_b:+.4f} deg | "
              f"model + left-out against actual: shell {k['shell_model_deg'] + ex_s:+.4f} / {k['shell_actual_deg']:+.4f}, BeamDyn {k['beamdyn_model_deg'] + ex_b:+.4f} / {k['beamdyn_actual_deg']:+.4f}")
