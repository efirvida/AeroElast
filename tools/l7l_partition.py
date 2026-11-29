"""T67 / S47 (3)-(4): the T66 partition of the shell vs LINEARISED BeamDyn gap re-stated against the converged BeamDyn, both twist reads, both realisations.

Inputs: ``shell_p0.json`` / ``shell_pm4.json`` (``tools/l7l_shell.py``, frozen HEAD 2c248d1) and ``bd_main_o32.json`` (``tools/l7l_bd.py main``, trapezoid order 32 refine 32, the converged discretisation; ``bd_main_o24/o40.json`` give the spread),
all in one directory.  Chain per realisation X in (wf = wall-flow, primary S45; mn = min-norm, secondary) and metric (tip flap, tip edge, tip twist with the ``eq`` / ``skin``
read; precone 0 also flap/edge at the reference-axis point), exactly as ``tools/l7k_partition.py`` (telescoping, sums to the gap):

  G    = S2_X + S_cf - BDlin(deck)           shell total (K2 aero + centrifugal) minus BeamDyn linearised about the centrifugal state, deck 6x6
  c1k  = BDlin(table) - BDlin(deck)          S-1 EI_flap/EI_edge/GJ/EA table in the deck 6x6 (stiffness)
  c1m  = BDlin(table+mass) - BDlin(table)    mass ratio
  c2a  = [S2_X - S0_X] - [BDaero(table+mass, rated) - BDaero(table+mass, omega 0)]   rotation (K_G + K_SP vs BeamDyn rotation)
  c2b  = S_cf - BD noload(table+mass)        centrifugal pre-deflection
  R    = S0_X - BDaero(table+mass, omega 0)  remainder: non-rotating shell with load X vs BeamDyn omega 0, same properties (couplings, 3-D effects, load realisation, BD error)
  sum  = G.   The load term of T66 is R_mn - R_wf (the two chains differ only there).

Also: the z >= 90 twist profile ratio alpha = sum(s b) / sum(b^2) and rms(s - b) per read, the edge/flap profile ratio shell/BD along z (precone 0, reference-axis read), and the
rated torque / power / thrust sensitivity of every term: ``bem_sensitivity_total_X`` of the shell JSON gives the rigid-relative change of the production BEM for the elastic
twist scaled by s (twist-only feedback) and for the edge / flap displacement scaled (radius feedback); a term t of a tip response whose total is S is equivalent to the
profile scale 1 + t / S, hence ``d = slope x t / S`` (slope = central difference of the table between s = 0.8 and 1.25; uniform-profile assumption stated).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7l_partition.py <dir> <out.json>
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

METR = (("flap", "tip_flap_m", "tip_flap_m"), ("edge", "tip_edge_m", "tip_edge_m"), ("twist(eq)", "tip_twist_eq_deg", "tip_twist_deg"),
        ("twist(skin)", "tip_twist_skin_deg", "tip_twist_deg"), ("flap(axis)", "tip_flap_axis_m", "tip_flap_m"), ("edge(axis)", "tip_edge_axis_m", "tip_edge_m"))
TERMS = ("c1k", "c1m", "c2a", "c2b", "R")


def bdl(case, var, key):
    r = case[var]
    n0 = r["noload"][key]
    return {"noload": n0, "aero": 100 * (r["rot"][key] - n0), "tot": n0 + 100 * (r["rot"][key] - n0), "aero0": 100 * r["stat"][key]}


def chain(sh, case, real, skey, bkey):
    S = sh["solves"]
    s2, scf, s0 = S[f"K2/{real}"][skey], S["K2/cf"][skey], S[f"K0/{real}"][skey]
    deck, kfull, kfm = bdl(case, "deck", bkey), bdl(case, "full", bkey), bdl(case, "full_m", bkey)
    d = {"S_tot": s2 + scf, "BDlin_deck": deck["tot"], "G": s2 + scf - deck["tot"], "c1k": kfull["tot"] - deck["tot"], "c1m": kfm["tot"] - kfull["tot"],
         "c2a": (s2 - s0) - (kfm["aero"] - kfm["aero0"]), "c2b": scf - kfm["noload"], "R": s0 - kfm["aero0"]}
    d["sum_check"] = sum(d[t] for t in TERMS) - d["G"]
    d["S2_aero"], d["S0_aero"], d["S_cf"] = s2, s0, scf
    d["BD_aero_fm"], d["BD_aero0_fm"] = kfm["aero"], kfm["aero0"]
    return d


def fmt(name, p, unit):
    ref = p["BDlin_deck"]
    pc = lambda x: f"{100 * x / abs(ref):+7.2f}%"  # noqa: E731
    return (f"{name:12s} S {p['S_tot']:9.4f} BDlin {ref:9.4f} G {p['G']:+8.4f}{unit} ({pc(p['G'])}) | stiff {pc(p['c1k'])} mass {pc(p['c1m'])} rot {pc(p['c2a'])} "
            f"cf {pc(p['c2b'])} R {pc(p['R'])} | sum-G {p['sum_check']:+.0e}")


def prof_fit(sh, case, real, est, zmin=90.0):
    prof = sh["solves"][f"K2/{real}"]["profile"]
    z = np.array(prof["z"])
    sel = z >= zmin
    zq = np.array(case["deck"]["rot"]["z_qp"])
    b = 100 * (np.array(case["deck"]["rot"]["twist_qp_deg"]) - np.array(case["deck"]["noload"]["twist_qp_deg"]))
    bb = np.interp(z[sel], zq, b)
    s = np.array(prof[est])[sel]
    ok = np.isfinite(s)
    a = float((s[ok] * bb[ok]).sum() / (bb[ok] ** 2).sum())
    return {"alpha": a, "rms": float(np.sqrt(np.mean((s[ok] - bb[ok]) ** 2))), "rms_scaled": float(np.sqrt(np.mean((s[ok] - a * bb[ok]) ** 2))), "n": int(ok.sum())}


def edge_profile(sh, case, real, key, bkey):
    """shell aero (K2) reference-axis profile / BD linear aero profile at selected z (precone 0)."""
    prof = sh["solves"][f"K2/{real}"]["profile"]
    z = np.array(prof["z"])
    s = np.array(prof[key])
    zq = np.array(case["deck"]["rot"]["z_qp"])
    b = 100 * (np.array(case["deck"]["rot"][bkey]) - np.array(case["deck"]["noload"][bkey]))
    out = {}
    for zz in (25.0, 40.0, 55.0, 70.0, 85.0, 100.0, 110.0, 116.0):
        k = int(np.argmin(np.abs(z - zz)))
        out[f"{z[k]:.1f}"] = {"shell": float(s[k]), "BD": float(np.interp(z[k], zq, b)), "ratio": float(s[k] / np.interp(z[k], zq, b))}
    return out


def sensitivity(sh, real):
    """slopes d(rel to rigid)/d(scale) per BEM channel (torque, power, thrust) from the scale 0.8 / 1.25 entries, in pp per unit scale."""
    rel = sh[f"bem_sensitivity_total_{real}"]["rel_to_rigid"]
    out = {}
    for nm in ("twist_eq", "twist_skin", "radius_edge", "radius_flap"):
        a, b = rel[f"{nm}_x0.8"], rel[f"{nm}_x1.25"]
        out[nm] = {m: 100.0 * (b[m] - a[m]) / 0.45 for m in ("torque", "power", "thrust")}
        out[nm]["x1_rel_to_rigid_pp"] = {m: 100.0 * rel[f"{nm}_x1"][m] for m in ("torque", "power", "thrust")}
    return out


def main():
    d = Path(sys.argv[1])
    sh = {pc: json.loads((d / fn).read_text()) for pc, fn in ((0.0, "shell_p0.json"), (-4.0, "shell_pm4.json")) if (d / fn).exists()}
    bd = json.loads((d / "bd_main_o32.json").read_text())
    out = {"bd_disc": bd["disc"], "shell": {str(k): {"mesh": v["mesh_identity"], "jobid": v["jobid"], "revision": v["revision"]} for k, v in sh.items()}, "partition": {}, "profile_fit": {},
           "edge_profile": {}, "sensitivity": {}, "term_sensitivity": {}}
    print(f"BeamDyn discretisation {bd['disc']}; shell {sh[0.0]['mesh_identity'][:120]}")
    # BeamDyn discretisation spread of the deck tip response and the defect-corrected twist: closed-form exact omega-0 aero twist minus the BeamDyn omega-0 aero twist added to the
    # linear total (the error of the K66 cliff representation is the same for the rated and the omega-0 aero response: the corrected value collapses across orders)
    import l7l_cvreport as CV

    cf = CV.closed_form()["full"]
    out["closed_form_omega0_deck"] = {k: cf[k] for k in ("flap", "edge", "twist_deg")}
    out["bd_spread"] = {}
    print(f"closed form omega 0 (deck 6x6, production rows): flap {cf['flap']:.4f} edge {cf['edge']:.4f} twist {cf['twist_deg']:.4f}")
    for path in sorted(d.glob("bd_main_o*.json")):
        b = json.loads(path.read_text())
        for ck in ("up+0", "up+4"):
            c = b["cases"][ck]["deck"]
            raw = [bdl(b["cases"][ck], "deck", k)["tot"] for k in ("tip_flap_m", "tip_edge_m", "tip_twist_deg")]
            aero0 = [bdl(b["cases"][ck], "deck", k)["aero0"] for k in ("tip_flap_m", "tip_edge_m", "tip_twist_deg")]
            corr = raw[2] + (cf["twist_deg"] - aero0[2])
            out["bd_spread"][f"{path.stem}/{ck}"] = {"lin_flap_edge_twist": raw, "omega0_aero": aero0, "twist_lin_corrected": corr, "nonlin": [c["x1"][k] for k in ("tip_flap_m", "tip_edge_m", "tip_twist_deg")]}
            print(f"  {path.stem} {ck}: BD lin flap {raw[0]:.4f} edge {raw[1]:.4f} twist {raw[2]:.4f} | omega0 aero twist {aero0[2]:.4f} (closed {cf['twist_deg']:.4f}, {100 * (aero0[2] / cf['twist_deg'] - 1):+.2f} %)"
                  f" -> lin twist corrected {corr:.4f} | nonlinear flap {c['x1']['tip_flap_m']:.4f} edge {c['x1']['tip_edge_m']:.4f} twist {c['x1']['tip_twist_deg']:.4f}")
    for pc, up in ((0.0, "up+0"), (-4.0, "up+4")):
        if pc not in sh:
            continue
        case = bd["cases"][up]
        for real in ("wf", "mn"):
            print(f"== precone {pc:+g} (BD {up}), realisation {real} ({'primary S45' if real == 'wf' else 'secondary, model-form spread'}), properties full_m")
            for name, ks, kb in METR:
                if ks not in sh[pc]["solves"][f"K2/{real}"]:
                    continue
                p = chain(sh[pc], case, real, ks, kb)
                out["partition"][f"{pc:+g}/{real}/{name}"] = p
                print("  " + fmt(name, p, " m" if "twist" not in name else " deg"))
            for est in ("eq_deg", "skin_deg"):
                r = prof_fit(sh[pc], case, real, est)
                out["profile_fit"][f"{pc:+g}/{real}/{est}"] = r
            print("  twist profile z>=90 vs BD linear aero: " + " | ".join(f"{k[:-4]} alpha {v['alpha']:.3f} rms {v['rms']:.3f} deg (scaled rms {v['rms_scaled']:.3f}, n {v['n']})" for k, v in
                                                                      ((e, out["profile_fit"][f"{pc:+g}/{real}/{e}"]) for e in ("eq_deg", "skin_deg"))))
            if pc == 0.0:
                for key, bkey in (("edge_axis_m", "edge_qp"), ("flap_axis_m", "flap_qp")):
                    ep = edge_profile(sh[pc], case, real, key, bkey)
                    out["edge_profile"][f"{real}/{key}"] = ep
                    print(f"  {key[:4]} aero profile shell/BD at z: " + "  ".join(f"{z}: {v['shell']:.4f}/{v['BD']:.4f}={v['ratio']:.3f}" for z, v in ep.items()))
            sens = sensitivity(sh[pc], real)
            out["sensitivity"][f"{pc:+g}/{real}"] = sens
            print("  BEM slope (pp of rigid torque/power/thrust per unit profile scale): " + " | ".join(f"{k} {v['torque']:+.2f}/{v['power']:+.2f}/{v['thrust']:+.2f}" for k, v in sens.items()))
            for name, mkey in (("twist(eq)", "twist_eq"), ("twist(skin)", "twist_skin"), ("edge", "radius_edge"), ("flap", "radius_flap")):
                p = out["partition"].get(f"{pc:+g}/{real}/{name}")
                if p is None:
                    continue
                for t in ("G",) + TERMS:
                    eq_scale = p[t] / p["S_tot"]  # the term as a fraction of the shell total tip response
                    dq = {m: sens[mkey][m] * eq_scale for m in ("torque", "power", "thrust")}
                    out["term_sensitivity"][f"{pc:+g}/{real}/{name}/{t}"] = {"term": p[t], "fraction_of_S": eq_scale, **dq}
                rr = out["term_sensitivity"][f"{pc:+g}/{real}/{name}/R"]
                gg = out["term_sensitivity"][f"{pc:+g}/{real}/{name}/G"]
                print(f"  sens {name:11s} remainder R {rr['term']:+8.4f} ({100 * rr['fraction_of_S']:+6.1f}% of S): torque/power/thrust {rr['torque']:+.3f}/{rr['power']:+.3f}/{rr['thrust']:+.3f} pp; "
                      f"whole gap G ({100 * gg['fraction_of_S']:+6.1f}%): {gg['torque']:+.3f}/{gg['power']:+.3f}/{gg['thrust']:+.3f} pp")
    Path(sys.argv[2]).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
