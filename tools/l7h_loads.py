"""T64 (a): BeamDyn input loads before (p7c cache v2, L95) and after (p7g cache v3, S40): per bin and integrated.

Read-only: uses the cached nodal loads and ``tools/l5_oneway_bd_parity.bin_rows`` (the mapping as built).
"""
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_oneway_bd_parity as p  # noqa: E402
import l7c_loads as L  # noqa: E402
import twist_p1 as tp  # noqa: E402

S = Path("/scratch/leahk/eduardo.donestevez")
OUT = REPO / "logs/l3v2/p7h"


def main():
    kp_bd = tp.read_keypoints((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    res = {}
    for tag, f in (("v2", S / "l7c/mesh_loads_v2.npz"), ("v3", S / "l7g/mesh_loads_v3.npz")):
        m = L.mesh_loads(f)
        X = m["X"]
        res[tag] = m
        rows, F, M, z = p.bin_rows(X, m["f_prod"], kp_bd)
        res[tag + "_rows"] = rows
        res[tag + "_z"] = z
        fm = m["f_prod"]
        print(tag, "nodes", len(X), "sum F mesh (x edge, y flap, z span) kN", np.round(fm.sum(0) / 1e3, 3),
              "| bins", len(rows), "| sum F BD (flap, -edge, span)", np.round(rows[:, 1:4].sum(0) / 1e3, 3))
        r = np.cross(X, fm).sum(0)
        print(tag, "root moment about mesh origin (x,y,z) MN m", np.round(r / 1e6, 4))
    print("same X:", np.array_equal(res["v2"]["X"], res["v3"]["X"]))
    d = res["v3"]["f_prod"] - res["v2"]["f_prod"]
    print("nodal diff sum kN (x,y,z)", np.round(d.sum(0) / 1e3, 3))
    r2, r3 = res["v2_rows"], res["v3_rows"]
    print("rows equal eta:", np.allclose(r2[:, 0], r3[:, 0]), len(r2), len(r3))
    out = {"z": res["v3_z"].tolist(), "eta": r3[:, 0].tolist(), "rows_v2": r2.tolist(), "rows_v3": r3.tolist()}
    (OUT / "rows_v2_v3.json").write_text(json.dumps(out))
    # per-station flap/edge/axial and cumulative root quantities
    print(" z      F_flap v2 / v3 (kN)   F_edge v2 / v3    F_ax v2 / v3     ratio flap  angle(deg)=atan(Fax/Fflap)")
    for i in range(0, len(r2), 8):
        a, b = r2[i], r3[i]
        print(f"{res['v3_z'][i]:7.2f} {a[1]/1e3:9.2f} {b[1]/1e3:9.2f}  {-a[2]/1e3:8.2f} {-b[2]/1e3:8.2f}  {a[3]/1e3:8.3f} {b[3]/1e3:8.3f}   {b[1]/a[1]:.5f}  {np.degrees(np.arctan2(b[3], b[1])):6.2f}")
    # moments about root (BD frame): sum over bins pos x F + M, undeformed
    kp = kp_bd
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    for tag, rows in (("v2", r2), ("v3", r3)):
        pos = np.column_stack([np.interp(rows[:, 0] * arc[-1], arc, kp[:, a]) for a in range(3)]) - kp[0]
        Mt = np.cross(pos, rows[:, 1:4]) + rows[:, 4:7]
        Mf = np.cross(pos, rows[:, 1:4])
        print(tag, "root moment BD (Mx,My,Mz) MN m total", np.round(Mt.sum(0) / 1e6, 4), " r x F only", np.round(Mf.sum(0) / 1e6, 4), " sum M rows", np.round(rows[:, 4:7].sum(0) / 1e6, 4))


if __name__ == "__main__":
    main()


def global_frame():
    """Integrated root force and moment of the rows rotated by D^T, the (defective, T70 / L115) T55-T64 mapping, kept to reproduce the L106 numbers; since T70 the driver gets the blade-frame rows."""
    import l7c_cone_beamdyn as C

    d = json.loads((OUT / "rows_v2_v3.json").read_text())
    kp = tp.read_keypoints((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    for up in (4.0, 0.0):
        D = C.blade_dcm(up)
        for tag in ("rows_v2", "rows_v3"):
            r = np.array(d[tag])
            g = C.rows_rotated_by_cone_legacy(r, up)
            pos_b = np.column_stack([np.interp(r[:, 0] * arc[-1], arc, kp[:, a]) for a in range(3)]) - kp[0]
            pos_g = pos_b @ D  # blade-frame offsets -> global
            Mg = np.cross(pos_g, g[:, 1:4]) + g[:, 4:7]
            print(f"up{up:+g} {tag}: sum F_global (x_g rotor axis, y_g, z_g radial-in-plane) kN {np.round(g[:, 1:4].sum(0) / 1e3, 3)}  root M_global MN m {np.round(Mg.sum(0) / 1e6, 4)}")


if __name__ == "__main__":
    global_frame()
