"""T73 / S49: D_F / D_E of the true-loft solid at the shell's load stations and levers, lever fit D = a + b * lever, comparison with the shell compliance blocks of the same windows.

Solid: ``logs/l3v2/p7q73/res/<tag>.json`` (``tools/l7q_loft.py analyze``): twist angle of every printed plane per unit end load (FX, FY, FZ, MX, MY, MZ at the end-B reference point).  A unit force F at the load point
r_s = (0, y0(z_s), z_s) (the BeamDyn reference-axis point of the shell comp run: ``r0_mesh``) acts on the end-B reference point r_B as F plus M_B = (r_s - r_B) x F, by linearity
    theta_F = theta(FY) - (z_s - z_B) theta(MX) + (x_s - x_B) theta(MZ)           (flap force +y)
    theta_E = theta(FX) + (z_s - z_B) theta(MY) - (y_s - y_B) theta(MZ)           (edge force +x),    theta_M = theta(MZ)  (torque about +z at s: M_B = (0, 0, 1)),
    D_F = -(theta_F(rb) - theta_F(ra)) / (theta_M(rb) - theta_M(ra)),   D_E = (theta_E(rb) - theta_E(ra)) / (theta_M(rb) - theta_M(ra))   (the L117 / ``l7p_lever.py`` definitions).
Shell: ``shell_comp_N<N>.json`` (``tools/l7q_shellcomp.py``): same D from C[read r, 2, load s, j].  Levers are z_s - (z_ra + z_rb)/2.

    python tools/l7q_report.py <shell_comp.json> <solid-result.json> [<solid-result.json> ...]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parent))

WINDOWS = ((71.0, 76.0), (76.0, 81.0), (71.0, 81.0))
READS = ("area", "oml")


def r0_func(shell):
    z = np.array(shell["stations_zbar"])
    r0 = np.array(shell["r0_mesh"])
    assert np.abs(r0[:, 0]).max() < 1e-9
    cs = CubicSpline(z, r0[:, 1])
    return cs


def solid_D(res, ra, rb, zs, ys, xs=0.0, read="oml"):
    cB = np.array(res["meta"]["cB"])
    pl = {v["z_nom"]: v["theta"][read] for v in res["planes"].values()}

    def th(case, z):
        return pl[z][case]

    def dd(case):
        return th(case, rb) - th(case, ra)

    out = []
    for z_s, y_s in zip(zs, ys, strict=False):
        tF = dd("FY") - (z_s - cB[2]) * dd("MX") + (xs - cB[0]) * dd("MZ")
        tE = dd("FX") + (z_s - cB[2]) * dd("MY") - (y_s - cB[1]) * dd("MZ")
        tM = dd("MZ")
        out.append((-tF / tM, tE / tM, 1.0 / tM))
    return np.array(out)


def shell_D(shell, kind, ra, rb):
    tz = shell["stations_target_z"]
    ia, ib = tz.index(ra), tz.index(rb)
    zb = np.array(shell["stations_zbar"])
    C = np.array(shell["states"]["K0"][kind], float)  # [r, i, s, j]
    rows = []
    for s in range(ib + 1, len(tz)):
        den = C[ib, 2, s, 2] - C[ia, 2, s, 2]
        rows.append((zb[s], -(C[ib, 2, s, 0] - C[ia, 2, s, 0]) / den, (C[ib, 2, s, 1] - C[ia, 2, s, 1]) / den, 1.0 / den, shell["r0_mesh"][s][1]))
    return np.array(rows)


_SETS = {}


def recon_gap(zm, zs):
    """Straight-beam recon (SONATA own-adhesive 6x6 of T71, the L118 reference) at the window centre ``zm`` for tip loads at ``zs``: (D_F, D_E) arrays."""
    import l7p_recon as RC

    if not _SETS:
        _SETS.update(RC.sets())
    eta, K = _SETS["sonata_own_adhesive"]
    rows = [RC.recon_set(K, eta, zm, float(z)) for z in zs]
    return np.array([[r["D_F"], r["D_E"]] for r in rows])


def fit(lev, y):
    p = np.polyfit(lev, y, 1)
    r = y - np.polyval(p, lev)
    return p[0], p[1], float(np.abs(r).max())


def main():
    shell = json.load(open(sys.argv[1]))
    print(f"shell {shell['mesh_identity'][:90]}")
    r0 = r0_func(shell)
    for ra, rb in WINDOWS:
        mid = 0.5 * (ra + rb)
        print(f"\n=== window z {ra:g}-{rb:g} (mid {mid:g})")
        for kind in ("mean", "mean_skinw"):
            rows = shell_D(shell, kind, ra, rb)
            lev = rows[:, 0] - mid
            bF, aF, eF = fit(lev, rows[:, 1])
            bE, aE, eE = fit(lev, rows[:, 2])
            print(f"  shell {kind:10s} stations lever {np.round(lev, 1).tolist()}  D_F {np.round(rows[:, 1], 4).tolist()}  D_E {np.round(rows[:, 2], 3).tolist()}")
            print(f"        fit D_F: a {aF:+.4f} b {bF:+.5f} /m (resid {eF:.4f})   D_E: a {aE:+.3f} b {bE:+.5f} /m (resid {eE:.3f})")
            g = recon_gap(mid, rows[:, 0])
            gbF, gaF, _ = fit(lev, rows[:, 1] - g[:, 0])
            gbE, gaE, _ = fit(lev, rows[:, 2] - g[:, 1])
            print(f"        gap = shell - recon(SONATA own, straight): D_F a {gaF:+.4f} b {gbF:+.5f} | D_E a {gaE:+.3f} b {gbE:+.5f}")
        rows = shell_D(shell, "mean", ra, rb)
        zs, ys = rows[:, 0], rows[:, 4]
        for f in sys.argv[2:]:
            res = json.load(open(f))
            tag = f.split("/")[-1].replace(".json", "")
            for read in READS:
                try:
                    S = solid_D(res, ra, rb, zs, ys, read=read)
                except KeyError:
                    continue
                lev = zs - mid
                bF, aF, eF = fit(lev, S[:, 0])
                bE, aE, eE = fit(lev, S[:, 1])
                # continuous levers incl. 0: z_s = mid + lever
                lv = np.array([0.0, 1 / 3, 2 / 3, 1.0]) * (117.0 - mid)
                zz = mid + lv
                S2 = solid_D(res, ra, rb, zz, r0(zz), read=read)
                bF2, aF2, _ = fit(lv, S2[:, 0])
                bE2, aE2, _ = fit(lv, S2[:, 1])
                print(f"  solid {tag:14s} {read:4s} at shell stations  D_F {np.round(S[:, 0], 4).tolist()}  D_E {np.round(S[:, 1], 3).tolist()}")
                print(f"        fit (shell stations) D_F a {aF:+.4f} b {bF:+.5f}   D_E a {aE:+.3f} b {bE:+.5f} | levers 0, 1/3, 2/3, 1 of (117 - mid): D_F {np.round(S2[:, 0], 4).tolist()} (a {aF2:+.4f} b {bF2:+.5f}) "
                      f"D_E {np.round(S2[:, 1], 3).tolist()} (a {aE2:+.3f} b {bE2:+.5f})  1/theta_M {S2[0, 2]:.3e}")
                g = recon_gap(mid, zs)
                gbF, gaF, _ = fit(lev, S[:, 0] - g[:, 0])
                gbE, gaE, _ = fit(lev, S[:, 1] - g[:, 1])
                g2 = recon_gap(mid, zz)
                g2bF, g2aF, _ = fit(lv, S2[:, 0] - g2[:, 0])
                g2bE, g2aE, _ = fit(lv, S2[:, 1] - g2[:, 1])
                print(f"        gap = solid - recon(SONATA own, straight) (shell stations): D_F a {gaF:+.4f} b {gbF:+.5f} | D_E a {gaE:+.3f} b {gbE:+.5f}; (levers 0, 1/3, 2/3, 1 of (117 - mid)): D_F a {g2aF:+.4f} b {g2bF:+.5f} | D_E a {g2aE:+.3f} b {g2bE:+.5f}")


if __name__ == "__main__":
    main()
