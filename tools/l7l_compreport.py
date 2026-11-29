"""T67 / S47 (1): compliance report: shell (``l7l_comp.py``, N15 / N20 / N30) vs BeamDyn (``l7l_bd.py comp``) vs the closed-form deck (``l7l_closed.py``).

Index layout everywhere ``C[r, i, s, j]``: response i (0 flap = +y mesh, 1 edge = +x mesh, 2 twist about +z [rad]) read at station r per unit load j (flap force,
edge force, torque) at station s.  Stations are the z of the shell rings (``stations_zbar``); the BeamDyn runs apply the load at exactly those z, so station
mismatch is not a term.  BeamDyn reads are the quadrature-point fields interpolated linearly at z_r; the shell reads are ``conj`` (work-conjugate, symmetric), ``axis``
(reference-axis point of the section, rigid-fit twist) and ``mean`` (ring mean, plain affine twist).

Sections printed:
  1  tip 3x3 (load and read at z 117, the TipNodes set): flap / edge terms, coupling coefficient k = C_fe / sqrt(C_ff C_ee), Maxwell asymmetry |C_fe - C_ef| / mean;
  2  remote reads: unit load at the tip, read at z 40..110 (no load-introduction distortion at the read ring): shell / BD ratios of the four bending entries;
  3  tip read for loads at interior stations s: C_edge,tip<-flap(s) and C_flap,tip<-edge(s) and the production-weighted sum (rows of the production load);
  4  local cross ratio rho(z) = u_edge'' / u_flap'' from the second difference of the tip-load response over three consecutive stations (= S_fe / S_ff of the section if
     the load were a pure flap moment field), shell vs BD vs closed form vs the deck 6x6 (L44's fe/ff on the solid section: -0.0615 at z 45);
  5  Maxwell asymmetry of every model (BeamDyn, closed form, shell reads).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7l_compreport.py <dir> <N list e.g. 15,20,30> <bd variant> <out.json>
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l7l_bd as BD  # noqa: E402

LOADS = ("flap", "edge", "tors")


def bd_matrix(bdcomp, variant, state, zs):
    """``C[r, i, s, j]`` from the BeamDyn unit-load runs (profiles interpolated at the station z)."""
    rec = bdcomp["states"][variant][state]
    z = np.array(rec["z_qp"])
    n = len(zs)
    C = np.zeros((n, 3, n, 3))
    for s, zst in enumerate(bdcomp["stations_z"]):
        for j, ld in enumerate(LOADS):
            prof = rec["cols"][f"{zst:g}/{ld}"]["profile"]
            for i, k in enumerate(("flap", "edge", "twist")):
                C[:, i, s, j] = np.interp(zs, z, prof[k])
    return C


def sym_asym(C, idx=(0, 1)):
    """max |C - C^T| / max |C| over the bending entries (flap, edge) only."""
    n = C.shape[0]
    A = C[:, list(idx), :, :][:, :, :, list(idx)]
    return float(np.abs(A - A.transpose(2, 3, 0, 1)).max() / np.abs(A).max())


def fd_rho(C, zs, s, ks):
    """rho = u_edge'' / u_flap'' at the middle read station of ``ks`` (3 consecutive), load flap force at station index ``s`` (beyond them)."""
    z = [zs[k] for k in ks]

    def d2(vals):
        (z0, z1, z2), (v0, v1, v2) = z, vals
        return 2.0 * ((v2 - v1) / (z2 - z1) - (v1 - v0) / (z1 - z0)) / (z2 - z0)

    return d2([C[k, 1, s, 0] for k in ks]) / d2([C[k, 0, s, 0] for k in ks])


def main():
    d = Path(sys.argv[1])
    Ns = [int(x) for x in sys.argv[2].split(",")]
    variant = sys.argv[3]
    out = {"variant": variant, "N": {}}
    prod = BD.production_rows()  # BD frame rows: eta, F(3), M(3)
    kp = BD.keypoints()
    for N in Ns:
        sh = json.loads((d / f"comp_N{N}.json").read_text())
        zs = np.array(sh["stations_zbar"])
        n = len(zs)
        bdc = json.loads((d / f"bdcomp_N{N}.json").read_text())
        cl = json.loads((d / f"closed_N{N}.json").read_text())
        print(f"\n################ N{N}: shell mesh {sh['mesh_identity'][:110]}.. cache {sh['cache_key'][:12]} jobs {sh.get('jobid')}; BD disc {bdc['disc']} variant {variant}; stations {np.round(zs, 3).tolist()}")
        o = out["N"][N] = {}
        for state, bds in (("K0", "stat"), ("K2", "rot")):
            M = {rd: np.array(sh["states"][state][rd]) for rd in ("conj", "axis", "mean")}
            M["BD"] = bd_matrix(bdc, variant, bds, zs)
            M["BD_deck"] = bd_matrix(bdc, "deck", bds, zs) if "deck" in bdc["states"] else None
            M["closed"] = np.array(cl["variants"]["full_tab" if variant != "deck" else "full"]) if state == "K0" else None
            M["closed_deck"] = np.array(cl["variants"]["full"]) if state == "K0" else None
            t = n - 1
            print(f"\n== {state} (shell {'non-rotating' if state == 'K0' else 'rated K+K_G+K_SP'}) vs BeamDyn {bds} ({variant}); units m/N, tip load and read at z {zs[t]:.2f}")
            names = [k for k in ("conj", "axis", "mean", "BD", "BD_deck", "closed", "closed_deck") if M[k] is not None]
            print(f"{'':11s}" + "".join(f"{k:>12s}" for k in names))
            for lab, (i, j) in (("Cff flap", (0, 0)), ("Cee edge", (1, 1)), ("Cfe e<-Ff", (1, 0)), ("Cef f<-Fe", (0, 1))):
                print(f"{lab:11s}" + "".join(f"{M[k][t, i, t, j]:12.4e}" for k in names))
            kk = {k: M[k][t, 1, t, 0] / np.sqrt(M[k][t, 0, t, 0] * M[k][t, 1, t, 1]) for k in names}
            print(f"{'k=Cfe/sqrt':11s}" + "".join(f"{kk[k]:12.4f}" for k in names))
            asy = {k: 2 * (M[k][t, 1, t, 0] - M[k][t, 0, t, 1]) / (M[k][t, 1, t, 0] + M[k][t, 0, t, 1]) for k in names}
            print(f"{'Maxwell as':11s}" + "".join(f"{asy[k]:12.3f}" for k in names) + "   (2 (Cfe - Cef) / (Cfe + Cef))")
            ratio = {k: M[k][t, 1, t, 0] / M["BD"][t, 1, t, 0] for k in ("conj", "axis", "mean", "closed", "closed_deck") if M[k] is not None}
            print("tip Cfe shell/BD: " + "  ".join(f"{k} {v:.3f}" for k, v in ratio.items()))
            o[state] = {"tip": {k: M[k][t, :, t, :].tolist() for k in names}, "k": kk, "maxwell": asy, "cfe_over_BD": ratio}
            # 2. remote reads
            print(f"-- remote reads (tip load), shell conj / BD ratio per entry (flap<-Ff, edge<-Ff, flap<-Fe, edge<-Fe) [axis in brackets]")
            o[state]["remote"] = {}
            for r in range(2, n - 1):
                row = []
                for (i, j) in ((0, 0), (1, 0), (0, 1), (1, 1)):
                    row.append((M["conj"][r, i, t, j] / M["BD"][r, i, t, j], M["axis"][r, i, t, j] / M["BD"][r, i, t, j]))
                o[state]["remote"][f"{zs[r]:.2f}"] = row
                print(f"  z {zs[r]:7.2f}: " + "  ".join(f"{a:6.3f} [{b:6.3f}]" for a, b in row) + f"   BD Cfe {M['BD'][r, 1, t, 0]:.3e} Cef {M['BD'][r, 0, t, 1]:.3e}; shell conj Cfe {M['conj'][r, 1, t, 0]:.3e} Cef {M['conj'][r, 0, t, 1]:.3e}")
            # 3. tip read per load station
            print("-- tip read, load at station s: Cfe(tip<-Ff at s) and Cef(tip<-Fe at s) [m/N]: conj | axis | BD | closed")
            for s in range(1, n):
                print(f"  s {zs[s]:7.2f}: Cfe " + " | ".join(f"{M[k][t, 1, s, 0]:10.3e}" for k in ("conj", "axis", "BD") + (("closed",) if M["closed"] is not None else ())) + "   Cef " +
                      " | ".join(f"{M[k][t, 0, s, 1]:10.3e}" for k in ("conj", "axis", "BD") + (("closed",) if M["closed"] is not None else ())))
            # production-weighted tip edge from the unit loads: sum over bins of (F_flap C_e<-Ff + F_edge C_e<-Fe + Mz C_e<-M)(s) with C interpolated in s
            Zb = BD.z_of_eta(prod[:, 0])
            F_flap, F_edge, Mz = prod[:, 1], -prod[:, 2], prod[:, 6]
            pw = {}
            for k in ("conj", "axis", "mean", "BD") + (("closed",) if M["closed"] is not None else ()):
                tip_edge = sum(np.interp(Zb, zs[1:], M[k][t, 1, 1:, jj]) @ ff for jj, ff in ((0, F_flap), (1, F_edge), (2, Mz)))
                tip_flap = sum(np.interp(Zb, zs[1:], M[k][t, 0, 1:, jj]) @ ff for jj, ff in ((0, F_flap), (1, F_edge), (2, Mz)))
                pw[k] = (tip_flap, tip_edge)
            print("-- production-load superposition of the unit loads (F_flap, F_edge, M_z of the rows; M_x, M_y of the rows neglected), tip flap / edge [m]: " +
                  " | ".join(f"{k} {v[0]:.4f} / {v[1]:.4f}" for k, v in pw.items()))
            o[state]["production_superposition"] = pw
            # 3b. production-load superposition at every read station (flap, edge, twist [deg]) vs the direct solves: shows whether the unit-load matrices (structure) explain the
            #     production-load differences shell vs BD (flap / edge / twist profile), or the remainder sits in the load realisation / ring estimator
            if state == "K0":
                shp = json.loads((d / "shell_p0.json").read_text())["solves"]["K0/mn"]["profile"]
                bdm = json.loads((d / "bd_main_o32.json").read_text())["cases"]["up+0"]["full_m"]["stat"]
                zq = np.array(bdm["z_qp"])
                zr_ring = np.array(shp["z"])
                print("-- production superposition at read stations (K0, loads: F_flap, F_edge, M_z of the rows) vs direct solves; flap m / edge m / twist deg")
                o[state]["superposition"] = {}
                for r in range(1, n - 1):
                    line = {}
                    for k in ("conj", "axis", "BD") + (("closed",) if M["closed"] is not None else ()):
                        vals = []
                        for i in range(3):
                            v = sum(np.interp(Zb, zs, M[k][r, i, :, jj]) @ ff for jj, ff in ((0, F_flap), (1, F_edge), (2, Mz)))
                            vals.append(v if i < 2 else np.rad2deg(v))
                        line[k] = vals
                    k_ring = int(np.argmin(np.abs(zr_ring - zs[r])))
                    line["direct_shell_mn"] = [shp["flap_axis_m"][k_ring], shp["edge_axis_m"][k_ring], shp["eq_deg"][k_ring], shp["skin_deg"][k_ring]]
                    line["direct_BD_full_m"] = [100 * float(np.interp(zs[r], zq, bdm[k + "_qp"])) for k in ("flap", "edge")] + [100 * float(np.interp(zs[r], zq, bdm["twist_qp_deg"]))]
                    o[state]["superposition"][f"{zs[r]:.1f}"] = line
                    print(f"  z {zs[r]:6.1f}: " + " | ".join(f"{k} " + "/".join(f"{x:8.4f}" for x in v) for k, v in line.items()))
            if state == "K0":
                # structure-only twist: production rows at least 10 m outboard of the read station only, so that the (shell-specific) local distortion of the loaded rings never enters
                print("-- twist [deg] at read station r from the production rows with z >= z_r + 10 m only (no loaded ring within 10 m of the read): conj | axis | BD | closed")
                o[state]["twist_outboard_only"] = {}
                for r in range(1, n - 2):
                    sel = Zb >= zs[r] + 10.0
                    vals = {}
                    for k in ("conj", "axis", "BD") + (("closed",) if M["closed"] is not None else ()):
                        v = sum(np.interp(Zb[sel], zs, M[k][r, 2, :, jj]) @ ff[sel] for jj, ff in ((0, F_flap), (1, F_edge), (2, Mz)))
                        vf = sum(np.interp(Zb[sel], zs, M[k][r, 2, :, 0]) @ F_flap[sel] for _ in (0,))
                        ve = sum(np.interp(Zb[sel], zs, M[k][r, 2, :, 1]) @ F_edge[sel] for _ in (0,))
                        vm = sum(np.interp(Zb[sel], zs, M[k][r, 2, :, 2]) @ Mz[sel] for _ in (0,))
                        vals[k] = [np.rad2deg(v), np.rad2deg(vf), np.rad2deg(ve), np.rad2deg(vm)]
                    o[state]["twist_outboard_only"][f"{zs[r]:.1f}"] = vals
                    print(f"  z {zs[r]:6.1f}: " + " | ".join(f"{k} {v[0]:8.4f} (F_flap {v[1]:+.4f} F_edge {v[2]:+.4f} M_z {v[3]:+.4f})" for k, v in vals.items()))
            # 4. local rho from the tip-load response
            print(f"-- local cross ratio rho = u_e''/u_f'' (tip flap load), stations -> mid z:")
            rho = {}
            for km in range(2, n - 2):
                ks = (km - 1, km, km + 1)
                rho[f"{zs[km]:.1f}"] = {k: fd_rho(M[k], zs, t, ks) for k in ("conj", "axis", "BD") + (("closed",) if M["closed"] is not None else ())}
                print(f"  z {zs[km]:6.1f}: " + "  ".join(f"{k} {v:+.4f}" for k, v in rho[f'{zs[km]:.1f}'].items()))
            o[state]["rho"] = rho
            # 5. Maxwell of all models (bending block)
            o[state]["maxwell_block"] = {k: sym_asym(M[k]) for k in names}
            print("-- max |C - C^T| / max|C| over the bending block (all stations): " + "  ".join(f"{k} {v:.3f}" for k, v in o[state]["maxwell_block"].items()))
        print("\n-- deck 6x6 sectional (closed form, BD twist sign): z, fe/ff, principal angle of the flap/edge compliance, K45 / sqrt(K44 K55)")
        for r in cl["sectional"]:
            print(f"   z {r['z']:7.2f}  fe_ff {r['fe_ff']:+.4f}  psi {r['principal_angle_deg']:+8.3f}  K45n {r['K45_over_sqrt_K44K55']:+.4f}")
    Path(sys.argv[4]).write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
