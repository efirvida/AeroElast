"""T72 / S48: lever dependence of the shell D_F (Resal / taper test) from the T67 compliance blocks (``logs/l3v2/p7l67/comp_N<N>.json``, shell K0, unit loads at 9 span stations, read at the same 9 stations).

For a read window [ra, rb] and a load station s >= rb:  D_F(window; s) = -(th_F(rb) - th_F(ra)) / (th_M(rb) - th_M(ra)),  th_F / th_M = twist at the read station per unit flap force / unit torque at s
(force at the BeamDyn reference-axis point of s, no couple).  A prismatic section beam gives a D_F that does not depend on s except through the (load-line arm - shear-centre offset);
a tapered body adds M(z) dlnH/dz = (s - z) dlnH/dz of cap-inclination shear: D_F grows linearly with the lever.  The slope dD_F/ds is the quantity to compare with the CalculiX tapered solid.
    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7p_lever.py [N]
"""
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
N = sys.argv[1] if len(sys.argv) > 1 else "20"
d = json.loads((REPO / f"logs/l3v2/p7l67/comp_N{N}.json").read_text())
zs = np.asarray(d["stations_zbar"], float)
r0 = np.asarray(d["r0_mesh"], float)
print("stations", np.round(zs, 1))
for kind in ("mean", "mean_skinw", "conj"):
    C = np.asarray(d["states"]["K0"][kind], float)  # [r, i, s, j]
    print(f"\n== read {kind}: D_F (m) per window [ra, rb] and load station s")
    for ia, ib in ((2, 3), (3, 4), (4, 5), (5, 6)):
        row = []
        for s in range(ib + 1, len(zs)):
            num = -(C[ib, 2, s, 0] - C[ia, 2, s, 0])
            den = C[ib, 2, s, 2] - C[ia, 2, s, 2]
            row.append((zs[s], num / den if den else np.nan, 1.0 / den if den else np.nan))
        z_mid = 0.5 * (zs[ia] + zs[ib])
        print(f"  window z {zs[ia]:.0f}-{zs[ib]:.0f} (mid {z_mid:.1f}): " + "  ".join(f"s={z:.0f}: {v:+.3f}" for z, v, _ in row))
        x = np.array([z - z_mid for z, _, _ in row])
        y = np.array([v for _, v, _ in row])
        if len(x) >= 2:
            p = np.polyfit(x, y, 1)
            print(f"      slope dD_F/d(lever) = {p[0]:+.5f} /m, intercept (lever 0) {p[1]:+.3f}   GJ_eff {np.mean([g for _, _, g in row]):.3e}")


# ---- edge force and the straight-beam recon of the deck / SONATA 6x6 at the same read window and load station -------------------------------------------------------------------------
sys.path.insert(0, str(REPO / "tools"))
import l7p_recon as RC  # noqa: E402

print("\n== D_F and D_E per window and load station: shell ('mean' read) vs straight-beam recon of the 6x6 at the window centre (same load station, same arms)")
sets = RC.sets()
C = np.asarray(d["states"]["K0"]["mean"], float)
for ia, ib in ((2, 3), (3, 4), (4, 5)):
    zm = 0.5 * (zs[ia] + zs[ib])
    for s in range(ib + 1, len(zs)):
        den = C[ib, 2, s, 2] - C[ia, 2, s, 2]
        dF = -(C[ib, 2, s, 0] - C[ia, 2, s, 0]) / den
        dE = (C[ib, 2, s, 1] - C[ia, 2, s, 1]) / den
        rec = {nm: RC.recon_set(K, eta, zm, float(zs[s])) for nm, (eta, K) in sets.items()}
        print(f"  window z {zs[ia]:.0f}-{zs[ib]:.0f} s={zs[s]:.0f} lever {zs[s] - zm:5.1f}: shell D_F {dF:+.3f} D_E {dE:+.3f} | deck D_F {rec['deck']['D_F']:+.3f} D_E {rec['deck']['D_E']:+.3f} | "
              f"SONATA own D_F {rec['sonata_own_adhesive']['D_F']:+.3f} D_E {rec['sonata_own_adhesive']['D_E']:+.3f}")

# ---- gap (shell - straight-beam recon) as a function of the lever: gap = a + b * lever; a = the section-level difference, b = the non-prismatic (taper) term ---------------------------------
print("\n== gap = shell - recon(SONATA own adhesive) = a + b * lever  (read 'mean'; windows 40-55 are mesh-unconverged, L117)")
for n in ("15", "20", "30"):
    dd = json.loads((REPO / f"logs/l3v2/p7l67/comp_N{n}.json").read_text())
    z_ = np.asarray(dd["stations_zbar"], float)
    C_ = np.asarray(dd["states"]["K0"]["mean"], float)
    eta_s, K_s = sets["sonata_own_adhesive"]
    for ia, ib in ((2, 3), (3, 4), (4, 5)):
        zm = 0.5 * (z_[ia] + z_[ib])
        lev, gF, gE = [], [], []
        for s in range(ib + 1, len(z_)):
            den = C_[ib, 2, s, 2] - C_[ia, 2, s, 2]
            r = RC.recon_set(K_s, eta_s, zm, float(z_[s]))
            lev.append(z_[s] - zm)
            gF.append(-(C_[ib, 2, s, 0] - C_[ia, 2, s, 0]) / den - r["D_F"])
            gE.append((C_[ib, 2, s, 1] - C_[ia, 2, s, 1]) / den - r["D_E"])
        pF, pE = np.polyfit(lev, gF, 1), np.polyfit(lev, gE, 1)
        print(f"  N{n} window z {z_[ia]:.0f}-{z_[ib]:.0f}: D_F gap a {pF[1]:+.3f} m, b {pF[0]:+.5f} /m | D_E gap a {pE[1]:+.3f} m, b {pE[0]:+.5f} /m   (levers {lev[0]:.0f}..{lev[-1]:.0f} m, {len(lev)} stations)")
