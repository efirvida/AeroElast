"""T66 / S43: partition of the shell vs LINEARISED BeamDyn gap (L106) from ``tools/l7k_shell.py`` and ``tools/l7k_bd.py`` outputs.

Gap ``G = S_tot - BDlin_tot(deck)``; ``S_tot = S_aero(K2, mn) + S_cf(K2)`` (production K_eff, min-norm load: the L106 shell), ``BDlin_tot = noload +
100 (x0.01 - noload)`` (BeamDyn linearised about the centrifugal state, deck 6x6, as run).  Telescoping chain, every term measured:

  c1k  stiffness  : BD(S-1 EI_flap/EI_edge/GJ/EA table in the deck 6x6, omega rated) - BD(deck)              [BeamDyn]
  c1m  mass       : BD(+ shell/deck mass ratio) - BD(table only)                                              [BeamDyn, mostly the centrifugal state]
  c2a  rotation   : [S_aero(K2) - S_aero(K0)] - [BD_aero(omega) - BD_aero(omega=0)]  (both with the shell properties)   [K_G + K_SP vs BeamDyn rotation]
  c2b  centrifugal pre-deflection : S_cf(K2) - BD noload(shell properties)
  c3   load application : S_aero(K0, min-norm) - S_aero(K0, wall-flow torque realisation)   (Saint-Venant shear-flow torque vs min-norm couples)
  R    remainder : S_aero(K0, wall-flow) - BD_aero(omega = 0, shell properties)  (couplings and 3D effects not in the 4-number table, BD discretisation,
                   the difference of the two load realisations' static resultants)
  sum  c1k + c1m + c2a + c2b + c3 + R = G  (exact by construction; printed as a check)

The chain is repeated for both BeamDyn discretisations of ``l7k_bd`` (``asrun``: the deck as OpenFAST runs it, order 10 / trapezoid refine 2; ``conv``:
order 16 / refine 16).  Twist is partitioned for three shell estimators.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7k_partition.py logs/l3v2/p7k66 [prop_variant=full_m]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

METRICS = (("flap", "tip_flap_m", "tip_flap_m"), ("edge", "tip_edge_m", "tip_edge_m"), ("twist(prod)", "tip_twist_prod_deg", "tip_twist_deg"),
           ("twist(dof)", "tip_twist_dof_local_deg", "tip_twist_deg"), ("twist(rigid3d)", "tip_twist_rigid3d_deg", "tip_twist_deg"))


def bdl(case, var, key):
    r = case[var]
    n0 = r["noload"][key]
    return {"noload": n0, "aero": 100 * (r["rot"][key] - n0), "tot": n0 + 100 * (r["rot"][key] - n0), "aero0": 100 * r["stat"][key] if "stat" in r else None}


def partition(sh, bd, disc, up, mkey_sh, mkey_bd, prop="full_m", prop_k="full"):
    case = bd["cases"][disc][up]
    S = sh["solves"]
    s_aero2, s_cf, s_aero0, s_wf0 = S["K2/mn"][mkey_sh], S["K2/cf"][mkey_sh], S["K0/mn"][mkey_sh], S["K0/wf"][mkey_sh]
    deck, kfull, kfm = bdl(case, "deck", mkey_bd), bdl(case, prop_k, mkey_bd), bdl(case, prop, mkey_bd)
    G = s_aero2 + s_cf - deck["tot"]
    c1k = kfull["tot"] - deck["tot"]
    c1m = kfm["tot"] - kfull["tot"]
    c2a = (s_aero2 - s_aero0) - (kfm["aero"] - kfm["aero0"])
    c2b = s_cf - kfm["noload"]
    c3 = s_aero0 - s_wf0
    R = s_wf0 - kfm["aero0"]
    return {"G": G, "BDlin_tot_deck": deck["tot"], "S_tot": s_aero2 + s_cf, "c1k": c1k, "c1m": c1m, "c2a": c2a, "c2b": c2b, "c3": c3, "R": R,
            "sum_check": c1k + c1m + c2a + c2b + c3 + R - G, "S_aero_K2": s_aero2, "S_cf": s_cf, "S_aero_K0": s_aero0, "S_aero_K0_wf": s_wf0,
            "BD_aero_deck": deck["aero"], "BD_cf_deck": deck["noload"], "BD_aero0_deck": deck["aero0"], "BD_aero_fm": kfm["aero"], "BD_aero0_fm": kfm["aero0"], "BD_cf_fm": kfm["noload"]}


def profile_fit(sh, bd, up, stage, zmin=90.0, disc="asrun"):
    """Twist profile ratio alpha = sum(s b) / sum(b^2) and rms(s - b), rings with z >= zmin, shell estimator profile ``s`` vs BeamDyn aero twist ``b`` at the ring z.

    stage: (shell solve, BD variant, 'rot'|'stat').  Averages the ring noise that makes the last-ring tip read of every estimator unreliable."""
    sol, var, kind = stage
    case = bd["cases"][disc][up][var]
    zq = np.array(case["rot"]["z_qp"])
    if kind == "rot":
        b = 100 * (np.array(case["rot"]["twist_deg"]) - np.array(case["noload"]["twist_deg"]))
    else:
        b = 100 * np.array(case["stat"]["twist_deg"])
    prof = sh["solves"][sol]["profile"]
    z = np.array(prof["z"])
    sel = z >= zmin
    bb = np.interp(z[sel], zq, b)
    res = {}
    for est in ("prod_deg", "dof_local_deg", "rigid3d_deg"):
        s = np.array(prof[est])[sel]
        ok = np.isfinite(s)
        alpha = float((s[ok] * bb[ok]).sum() / (bb[ok] ** 2).sum())
        res[est] = {"alpha": alpha, "rms": float(np.sqrt(np.mean((s[ok] - bb[ok]) ** 2))), "rms_scaled": float(np.sqrt(np.mean((s[ok] - alpha * bb[ok]) ** 2))), "n": int(ok.sum())}
    return res


def fmt_row(name, p, unit):
    ref = p["BDlin_tot_deck"]
    pc = lambda x: f"{100 * x / abs(ref):+7.2f}%"  # noqa: E731
    return (f"{name:15s} S {p['S_tot']:9.4f} BDlin {ref:9.4f} G {p['G']:+8.4f}{unit} ({pc(p['G'])}) | stiff {p['c1k']:+8.4f} ({pc(p['c1k'])}) mass {p['c1m']:+8.4f} ({pc(p['c1m'])})"
            f" rot {p['c2a']:+8.4f} ({pc(p['c2a'])}) cf {p['c2b']:+8.4f} ({pc(p['c2b'])}) load {p['c3']:+8.4f} ({pc(p['c3'])}) R {p['R']:+8.4f} ({pc(p['R'])}) | sum-G {p['sum_check']:+.1e}")


def main():
    d = Path(sys.argv[1])
    prop = sys.argv[2] if len(sys.argv) > 2 else "full_m"
    sh = {0.0: json.loads((d / "shell_p0.json").read_text()), -4.0: json.loads((d / "shell_pm4.json").read_text())}
    bd = json.loads((d / "bd.json").read_text())
    out = {"prop_variant": prop, "partition": {}}
    for disc in bd["discs"]:
        out["partition"][disc] = {}
        for pc, up in ((0.0, "up+0"), (-4.0, "up+4")):
            print(f"== BeamDyn discretisation {disc} {bd['discs'][disc]}; precone {pc:+g} (BD {up}); properties {prop}")
            out["partition"][disc][up] = {}
            for name, ks, kb in METRICS:
                p = partition(sh[pc], bd, disc, up, ks, kb, prop)
                out["partition"][disc][up][name] = p
                print("  " + fmt_row(name, p, " m" if "twist" not in name else " deg"))
    print("== twist profile ratio shell/BD (rings z >= 90, aero part), alpha = sum(s b)/sum(b^2) and rms(s-b) [deg], estimators prod / dof / rigid3d")
    out["profile_fit"] = {}
    stages = (("K2/mn", "deck", "rot", "production shell vs BD linear (deck)"), ("K2/mn", "full_m", "rot", "production shell vs BD linear (S-1 table + mass)"),
              ("K0/mn", "full_m", "stat", "non-rotating, min-norm vs BD omega 0 (table + mass)"), ("K0/wf", "full_m", "stat", "non-rotating, wall-flow vs BD omega 0 (table + mass)"),
              ("K2/wf", "full_m", "rot", "rated, wall-flow vs BD linear (table + mass)"))
    for pc, up in ((0.0, "up+0"), (-4.0, "up+4")):
        for sol, var, kind, label in stages:
            r = profile_fit(sh[pc], bd, up, (sol, var, kind))
            out["profile_fit"][f"{up}/{sol}/{var}"] = r
            print(f"  precone {pc:+g} {label:55s} " + " | ".join(f"{k[:-4]:12s} a {v['alpha']:.3f} rms {v['rms']:.3f}" for k, v in r.items()))
    # stiffness variants (BD only, relative change of the linear total vs deck, as-run)
    out["stiffness_variants"] = {}
    print("== BeamDyn linear total (noload + aero) change vs the deck, per property variant (% of the deck value)")
    for disc in bd["discs"]:
        for up in ("up+0", "up+4"):
            case = bd["cases"][disc][up]
            rowtxt = []
            for vn in case:
                if vn == "deck":
                    continue
                vals = []
                for _, kb in (("flap", "tip_flap_m"), ("edge", "tip_edge_m"), ("twist", "tip_twist_deg")):
                    dk, v = bdl(case, "deck", kb)["tot"], bdl(case, vn, kb)["tot"]
                    vals.append(100 * (v - dk) / abs(dk))
                out["stiffness_variants"][f"{disc}/{up}/{vn}"] = vals
                rowtxt.append(f"{vn}: {vals[0]:+.2f}/{vals[1]:+.2f}/{vals[2]:+.2f}")
            print(f"  {disc} {up} (flap/edge/twist %): " + " | ".join(rowtxt))
    # end-load probes: per unit load
    if "probes" in bd:
        print("== tip end-load compliance (omega 0, precone 0), shell K0 vs BeamDyn; flap m/N, edge m/N, twist deg/N (F probes) or deg/(N m) (torque)")
        sp = sh[0.0]["solves"]
        unit = {"F_flap": 1e4, "F_edge": 1e4, "M_z": 1e5}
        bdu = {"F_flap": 1e2, "F_edge": 1e2, "M_z": 1e3}
        out["probes"] = {}
        for nm in unit:
            s = sp[f"K0/{nm}"]
            row = {"shell": [s["tip_flap_m"] / unit[nm], s["tip_edge_m"] / unit[nm], s["tip_twist_prod_deg"] / unit[nm], s["tip_twist_dof_local_deg"] / unit[nm], s["tip_twist_rigid3d_deg"] / unit[nm]]}
            for key, pr in bd["probes"].items():
                r = pr[nm]
                row[key] = [r["tip_flap_m"] / bdu[nm], r["tip_edge_m"] / bdu[nm], r["tip_twist_deg"] / bdu[nm]]
            out["probes"][nm] = row
            print(f"  {nm:7s} shell flap {row['shell'][0]:.4e} edge {row['shell'][1]:.4e} twist prod/dof/rigid3d {row['shell'][2]:.4e}/{row['shell'][3]:.4e}/{row['shell'][4]:.4e}")
            for key in bd["probes"]:
                print(f"          BD {key:11s} flap {row[key][0]:.4e} edge {row[key][1]:.4e} twist {row[key][2]:.4e}   shell/BD: {row['shell'][0] / row[key][0]:.3f} {row['shell'][1] / row[key][1]:.3f} {row['shell'][4] / row[key][2]:.3f}")
    (d / "partition.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
