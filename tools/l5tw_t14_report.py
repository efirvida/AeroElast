"""L5 two-way T14: tables of the r/R 0.6 linear-structure twist split from ``tools/l5tw_t14_run.py`` JSONs (small artifacts, no fields).

    scripts/aeroenv.sh python tools/l5tw_t14_report.py logs/l5_twoway/t14/run_n20.json [logs/l5_twoway/t14/run_n30.json] --out logs/l5_twoway/t14/report

Pure post-processing: reads the run JSONs (and, for the independent torsion reference, ``logs/l3v2/t1_n30.json`` thin-wall Bredt GJ of the yaml and, for the N20 reproduction
check, ``logs/l5_twoway/t5f/cross_n20.json``), writes ``<out>.md`` and ``<out>.json``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t14_core as K  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
CROSS = REPO / "logs/l5_twoway/t5f/cross_n20.json"
BREDT = REPO / "logs/l3v2/t1_n30.json"
STATES = ("torque", "bend", "shear")
READS = ("slab", "prod")
Z_CUT = 30.0  # m (r/R 0.28): the root transition; the shell bend and shear states each carry a cancelling twist step of ~0.27 deg between z 15 and 30
BD_HALF_WINDOW = 6.0  # m: BeamDyn nodes are ~2.9 m apart at 0.4-0.7 R, a +-6 m window holds >= 4 of them
RR = "0.6"


def split(run: dict, read: str, rr: str = RR) -> dict:
    """Exact telescoping of ``BD total - shell total`` at ``rr`` for one read: preload state, the three BD states vs the shell's, the shell-only introduction term, BD closure."""
    sh, bd = run["shell"], run["bd"]
    shell_g = {g: sh["groups"][g][read][rr] for g in (*STATES, "intro")}
    shell_base = sh["base"][read][rr]
    bd_g = {g: bd["groups"][g]["inc"][rr] for g in STATES}
    bd_full = bd["variants"]["full"]
    bd_total = bd_full["total"][rr]
    shell_total = shell_base + sum(shell_g.values())
    parts = {
        "(a) torque state (torsional stiffness)": bd_g["torque"] - shell_g["torque"],
        "(b) bend state (bend-twist coupling)": bd_g["bend"] - shell_g["bend"],
        "(c) shear state (elastic axis)": bd_g["shear"] - shell_g["shear"],
        "(c') load introduction (shell only, min-norm vs production field)": -shell_g["intro"],
        "(d) preload state (cone + centrifugal, no aero)": bd_full["base"][rr] - shell_base,
        "(d') BeamDyn superposition closure (full - sum of states)": bd_full["inc"][rr] - sum(bd_g.values()),
    }
    total = sum(parts.values())
    return {"bd_total": bd_total, "shell_total": shell_total, "gap": bd_total - shell_total, "parts_sum": total, "parts": parts, "bd_states": bd_g, "shell_states": shell_g,
            "bd_base": bd_full["base"][rr], "shell_base": shell_base, "bd_full_inc": bd_full["inc"][rr]}


def region_split(run: dict, read: str, rr: str = RR, z_cut: float = Z_CUT) -> dict:
    """Where along the span each state's twist is generated: the value at ``z_cut`` (root transition, 0 - z_cut) and the increment from there to ``rr`` (mid-span), BeamDyn vs shell.

    Needs the stored profiles (BeamDyn node twist increments ``z`` / ``inc_twist_deg``, shell ``slab_z`` / ``slab_deg`` or ``prod_z`` / ``prod_deg``); profiles are interpolated linearly.
    """
    z06 = K.z_at(float(rr))
    zk = "slab" if read == "slab" else "prod"
    out: dict = {"z_cut": z_cut, "z_end": z06}
    for g in (*STATES, "intro"):
        sh = run["shell"]["groups"][g]
        s_cut = float(np.interp(z_cut, sh[f"{zk}_z"], sh[f"{zk}_deg"]))
        s_end = float(np.interp(z06, sh[f"{zk}_z"], sh[f"{zk}_deg"]))
        if g == "intro":
            b_cut = b_end = 0.0
        else:
            bd = run["bd"]["groups"][g]
            b_cut = float(np.interp(z_cut, bd["z"], bd["inc_twist_deg"]))
            b_end = float(np.interp(z06, bd["z"], bd["inc_twist_deg"]))
        out[g] = {"bd_root": b_cut, "shell_root": s_cut, "bd_mid": b_end - b_cut, "shell_mid": s_end - s_cut, "gap_root": b_cut - s_cut, "gap_mid": (b_end - b_cut) - (s_end - s_cut)}
    out["gap_root_sum"] = sum(out[g]["gap_root"] for g in (*STATES, "intro"))
    out["gap_mid_sum"] = sum(out[g]["gap_mid"] for g in (*STATES, "intro"))
    out["gap_bend_plus_shear_root"] = out["bend"]["gap_root"] + out["shear"]["gap_root"]
    out["gap_bend_plus_shear_mid"] = out["bend"]["gap_mid"] + out["shear"]["gap_mid"]
    return out


def shear_split(run: dict, rr: str = RR) -> dict:
    """The (c) part split into BeamDyn's own shear-twist coupling (K16, K26) and the rest."""
    bd = run["bd"]
    s = bd["groups"]["shear"]["inc"][rr]
    s_nst = bd["group_variants"]["no_shear_twist/shear"]["inc"][rr]
    return {"bd_shear_state": s, "bd_shear_state_no_K16_K26": s_nst, "bd_K16_K26_effect": s - s_nst}


def gj_table(run: dict, bredt: dict | None) -> list[dict]:
    """Shell equivalent GJ (uniform tip torque response) vs SONATA K66 vs thin-wall Bredt at the SONATA stations of 0.4-0.7 R, with the BeamDyn extraction check."""
    if "gj" not in run:
        return []
    g = run["gj"]
    z, gjs, k66 = np.array(g["z"]), np.array(g["gj_shell"]), np.array(g["k66"])
    zb = zbd = None
    bd = run["bd"]["tip"].get("Mz")
    T0 = run["config"]["tip_loads"]["Mz"][1][2]
    if bd is not None:
        zbd, twbd = np.array(bd["z"]), np.array(bd["inc_twist_deg"])
    if bredt is not None:
        c = bredt["est"]["c_thin_wall"]
        zb, gb = np.array(c["z"]), np.array(c["gj"])
    rows = []
    for i, zi in enumerate(z):
        if not (K.z_at(0.35) <= zi <= K.z_at(0.75)):
            continue
        row = {"z": float(zi), "k66": float(k66[i]), "gj_shell": float(gjs[i]), "shell_over_k66": float(gjs[i] / k66[i])}
        if zb is not None:
            row["bredt"] = float(np.interp(zi, zb, gb))
            row["bredt_over_k66"] = row["bredt"] / row["k66"]
            row["shell_over_bredt"] = row["gj_shell"] / row["bredt"]
        if zbd is not None:
            row["bd_extracted"] = K.torsion_stiffness(zbd, twbd, T0, float(zi), BD_HALF_WINDOW)
            row["bd_extracted_over_k66"] = row["bd_extracted"] / row["k66"]
        rows.append(row)
    return rows


def closure_lines(cl: dict) -> list[str]:
    """Markdown of ``tools/l5tw_t14_closure.py``: BeamDyn with the shear-twist coupling scaled to the shell's effective offset, vs the shell total."""
    f = cl["factor"]
    head = (f"f = (shell (bend + shear) - BD(K16 = K26 = 0)) / (BD (bend + shear) - BD(K16 = K26 = 0)) = ({fmt(f['shell_bend_plus_shear'], 4)} - {fmt(f['bd_bend_plus_shear_no_k16_k26'], 4)}) / "
            f"({fmt(f['bd_bend_plus_shear'], 4)} - {fmt(f['bd_bend_plus_shear_no_k16_k26'], 4)}) = {f['f']:.3f} (the pair is mesh-stable, each state alone is not).")
    L = ["### One-parameter closure (BeamDyn K16, K26 scaled to the shell's bend + shear response)", "", head, "",
         "| BeamDyn variant | load-induced 0.6 R deg | total 0.6 R deg | total - shell total |", "|---|---|---|---|"]
    for k, v in cl["variants"].items():
        L.append(f"| {k} | {fmt(v['inc'][RR], 4)} | {fmt(v['total'][RR], 4)} | {fmt(v['total'][RR] - cl['shell']['total_slab'], 4)} |")
    L.append(f"| shell (rigid-slab read) | {fmt(cl['shell']['inc_slab'], 4)} | {fmt(cl['shell']['total_slab'], 4)} | 0 |")
    L.append("")
    return L


def fmt(v, p=3) -> str:
    return f"{v:+.{p}f}"


def run_section(name: str, run: dict, bredt: dict | None) -> tuple[list[str], dict]:
    L: list[str] = []
    out: dict = {"name": name}
    sh = {rd: split(run, rd) for rd in READS}
    out["split"] = sh
    out["shear_split"] = shear_split(run)
    L.append(f"## {name}")
    L.append("")
    L.append(f"strips {run['strips']['n']}, sum of the three states = strip wrench to {run['strips']['sum_groups_max_abs_err']:.1e}; shell intro load = "
             f"{run['shell']['intro_force_norm_rel']:.3f} of the nodal field norm, net wrench per strip {run['shell']['intro_net_wrench_rel_max']:.1e}.")
    L.append("")
    r = run["strips"]["resultants_at_06R"][RR]
    L.append(f"Section resultants at r/R 0.6 (z {r['z0']:.2f}, mesh frame, N / N m): V = {np.round(r['V_N'], 0).tolist()}, torque about the axis tangent {r['torque_Nm']:.4g}, "
             f"strip M_z only {r['strip_Mz_only_Nm']:.4g}, bending {np.round(r['bending_Nm'], 0).tolist()}.")
    L.append("")
    L.append("### Split of the twist gap at r/R 0.6 (BeamDyn SONATA linear - shell linear, deg; share of the gap)")
    L.append("")
    L.append("| part | slab deg | slab share | production deg | production share |")
    L.append("|---|---|---|---|---|")
    for key in sh["slab"]["parts"]:
        a, b = sh["slab"], sh["prod"]
        L.append(f"| {key} | {fmt(a['parts'][key])} | {100 * a['parts'][key] / a['gap']:+.0f} % | {fmt(b['parts'][key])} | {100 * b['parts'][key] / b['gap']:+.0f} % |")
    a, b = sh["slab"], sh["prod"]
    L.append(f"| **gap (BD total - shell total)** | {fmt(a['gap'])} | 100 % | {fmt(b['gap'])} | 100 % |")
    L.append(f"| check: sum of the parts | {fmt(a['parts_sum'])} | | {fmt(b['parts_sum'])} | |")
    L.append("")
    L.append("| twist 0.6 R, deg | BeamDyn | shell slab | shell production |")
    L.append("|---|---|---|---|")
    L.append(f"| total | {fmt(a['bd_total'], 4)} | {fmt(a['shell_total'], 4)} | {fmt(b['shell_total'], 4)} |")
    L.append(f"| preload state | {fmt(a['bd_base'], 4)} | {fmt(a['shell_base'], 4)} | {fmt(b['shell_base'], 4)} |")
    for g in STATES:
        L.append(f"| {g} state | {fmt(a['bd_states'][g], 4)} | {fmt(a['shell_states'][g], 4)} | {fmt(b['shell_states'][g], 4)} |")
    L.append(f"| intro (shell only) | 0 | {fmt(a['shell_states']['intro'], 4)} | {fmt(b['shell_states']['intro'], 4)} |")
    L.append("")
    comb = {rd: sh[rd]["parts"]["(b) bend state (bend-twist coupling)"] + sh[rd]["parts"]["(c) shear state (elastic axis)"] for rd in READS}
    L.append(f"(b) + (c) together (the non-torsional states): {fmt(comb['slab'])} deg slab ({100 * comb['slab'] / sh['slab']['gap']:+.0f} % of the gap), {fmt(comb['prod'])} deg production "
             f"({100 * comb['prod'] / sh['prod']['gap']:+.0f} %); the (b)/(c) division of the two reads differs by the bending-induced rotation about z that the in-plane ring estimator does not see.")
    L.append("")
    rg = {rd: region_split(run, rd) for rd in READS}
    out["regions"] = rg
    L.append(f"### Where along the span the gap is generated (BD - shell, deg; root = 0 - {Z_CUT:.0f} m, mid = {Z_CUT:.0f} m - r/R 0.6)")
    L.append("")
    L.append("| state | slab root | slab mid | production root | production mid |")
    L.append("|---|---|---|---|---|")
    for g in (*STATES, "intro"):
        L.append(f"| {g} | {fmt(rg['slab'][g]['gap_root'])} | {fmt(rg['slab'][g]['gap_mid'])} | {fmt(rg['prod'][g]['gap_root'])} | {fmt(rg['prod'][g]['gap_mid'])} |")
    L.append(f"| bend + shear | {fmt(rg['slab']['gap_bend_plus_shear_root'])} | {fmt(rg['slab']['gap_bend_plus_shear_mid'])} | {fmt(rg['prod']['gap_bend_plus_shear_root'])} | {fmt(rg['prod']['gap_bend_plus_shear_mid'])} |")
    L.append(f"| all states | {fmt(rg['slab']['gap_root_sum'])} | {fmt(rg['slab']['gap_mid_sum'])} | {fmt(rg['prod']['gap_root_sum'])} | {fmt(rg['prod']['gap_mid_sum'])} |")
    L.append("")
    ss = out["shear_split"]
    L.append(f"(c) inside BeamDyn: the shear state twists {fmt(ss['bd_shear_state'], 4)} deg with the SONATA 6x6, {fmt(ss['bd_shear_state_no_K16_K26'], 4)} deg with K16/K26 zeroed: "
             f"the shear-twist coupling (the elastic-axis offset of the 6x6) is {fmt(ss['bd_K16_K26_effect'], 4)} deg of it.")
    L.append("")
    L.append("### BeamDyn variants (load-induced twist and preload twist at r/R 0.4 / 0.6 / 0.8, deg)")
    L.append("")
    L.append("| variant | inc 0.4 | inc 0.6 | inc 0.8 | preload 0.6 | inc 0.6 vs full |")
    L.append("|---|---|---|---|---|---|")
    full = run["bd"]["variants"]["full"]["inc"][RR]
    for k, v in run["bd"]["variants"].items():
        L.append(f"| {k} | {fmt(v['inc']['0.4'], 4)} | {fmt(v['inc'][RR], 4)} | {fmt(v['inc']['0.8'], 4)} | {fmt(v['base'][RR], 4)} | {fmt(v['inc'][RR] - full, 4)} |")
    L.append("")
    if run["bd"].get("group_variants"):
        L.append("State x variant (BeamDyn, inc 0.6 R, deg): " + "; ".join(f"{k} {fmt(v['inc'][RR], 4)}" for k, v in run["bd"]["group_variants"].items()))
        L.append("")
    rows = gj_table(run, bredt)
    out["gj"] = rows
    if rows:
        L.append("### Torsional stiffness (a): shell equivalent GJ (uniform torque from z 100) vs SONATA K66 vs thin-wall Bredt of the yaml")
        L.append("")
        L.append("| z m | K66 SONATA | shell GJ | shell/K66 | Bredt | Bredt/K66 | shell/Bredt | BD extraction/K66 |")
        L.append("|---|---|---|---|---|---|---|---|")
        for w in rows:
            L.append(f"| {w['z']:.1f} | {w['k66']:.3e} | {w['gj_shell']:.3e} | {w['shell_over_k66']:.3f} | {w.get('bredt', float('nan')):.3e} | {w.get('bredt_over_k66', float('nan')):.3f} | "
                     f"{w.get('shell_over_bredt', float('nan')):.3f} | {w.get('bd_extracted_over_k66', float('nan')):.3f} |")
        L.append("")
        kv = run["bd"]["variants"]
        if "k66_shell/torque" in kv:
            L.append(f"BeamDyn with K66 replaced by the shell GJ profile: torque state {fmt(kv['k66_shell/torque']['inc'][RR], 4)} deg (SONATA {fmt(a['bd_states']['torque'], 4)}, shell "
                     f"{fmt(a['shell_states']['torque'], 4)}), full load {fmt(kv['k66_shell/full']['inc'][RR], 4)} deg (SONATA {fmt(a['bd_full_inc'], 4)}).")
            L.append("")
    L.append("### Canonical tip-load responses at r/R 0.6 (load at z 100; twist deg per unit load)")
    L.append("")
    L.append("| load | magnitude | BeamDyn | shell slab | shell production | shell/BD (slab) |")
    L.append("|---|---|---|---|---|---|")
    tip = {}
    for k, (F, Mv) in run["config"]["tip_loads"].items():
        mag = float(np.linalg.norm(F) + np.linalg.norm(Mv))
        bdv = run["bd"]["tip"][k]["inc"][RR]
        shv = run["shell"]["tip"][k]["slab"][RR]
        shp = run["shell"]["tip"][k]["prod"][RR]
        tip[k] = {"magnitude": mag, "bd": bdv, "shell_slab": shv, "shell_prod": shp}
        ratio = shv / bdv if abs(bdv) > 1e-6 else float("nan")
        L.append(f"| {k} | {mag:.3g} | {fmt(bdv, 4)} | {fmt(shv, 4)} | {fmt(shp, 4)} | {ratio:.2f} |")
    out["tip"] = tip
    L.append("")
    so = run["sonata"]
    zk = np.array(so["z"])
    sel = (zk >= K.z_at(0.35)) & (zk <= K.z_at(0.75))
    L.append("### SONATA 6x6 offsets (m) at 0.35-0.75 R (K16/K11, K26/K22: shear-centre offsets; K34/K33, K35/K33: tension-centre offsets); twist-bending couplings K36 K46 K56 max |.| "
             f"{max(so['max_abs_twist_bend_coupling']):.1e} N m (exactly zero in the file)")
    L.append("")
    L.append("| z | K16/K11 | K26/K22 | K34/K33 | K35/K33 |")
    L.append("|---|---|---|---|---|")
    for i in np.flatnonzero(sel):
        L.append(f"| {zk[i]:.1f} | {so['k16_k11'][i]:+.4f} | {so['k26_k22'][i]:+.4f} | {so['k34_k33'][i]:+.4f} | {so['k35_k33'][i]:+.4f} |")
    L.append("")
    return L, out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("runs", type=Path, nargs="+")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    bredt = json.loads(BREDT.read_text()) if BREDT.exists() else None
    md = ["# L5 two-way T14: r/R 0.6 linear-structure twist gap, split", ""]
    doc = {"runs": {}}
    for p in a.runs:
        run = json.loads(p.read_text())
        name = f"N{int(run['config']['chord_divisions'])}"
        lines, out = run_section(name, run, bredt)
        md += lines
        cpath = p.with_name(f"closure_n{int(run['config']['chord_divisions'])}.json")
        if cpath.exists():
            cl = json.loads(cpath.read_text())
            md += closure_lines(cl)
            out["closure"] = cl
        doc["runs"][name] = out
        if name == "N20" and CROSS.exists():
            cj = json.loads(CROSS.read_text())["shell"]["cone-4_ours"]
            bj = json.loads(CROSS.read_text())["bd"]["up4_ours_lin"]
            s = out["split"]
            md.append(f"Reproduction of the T5f cross-application (N20): shell slab total {s['slab']['shell_total']:+.4f} vs {cj['twist_0.6']:+.4f} deg, production "
                      f"{s['prod']['shell_total']:+.4f} vs {cj['production_twist']['0.6']:+.4f}; BeamDyn lin {s['slab']['bd_total']:+.4f} vs {bj['twist_0.6']:+.4f}.")
            md.append("")
            doc["reproduction"] = {"shell_slab": [s["slab"]["shell_total"], cj["twist_0.6"]], "shell_prod": [s["prod"]["shell_total"], cj["production_twist"]["0.6"]],
                                   "bd": [s["slab"]["bd_total"], bj["twist_0.6"]]}
    if len(doc["runs"]) == 2:
        n20, n30 = doc["runs"]["N20"], doc["runs"]["N30"]
        md += ["## Mesh sensitivity N20 -> N30 (deg, rigid-slab read; band 0.2 pp of the gap not defined for a twist: reported, not judged)", "",
               "| part | N20 | N30 | N30 - N20 |", "|---|---|---|---|"]
        for k in n20["split"]["slab"]["parts"]:
            v20, v30 = n20["split"]["slab"]["parts"][k], n30["split"]["slab"]["parts"][k]
            md.append(f"| {k} | {fmt(v20)} | {fmt(v30)} | {fmt(v30 - v20)} |")
        md.append(f"| gap | {fmt(n20['split']['slab']['gap'])} | {fmt(n30['split']['slab']['gap'])} | {fmt(n30['split']['slab']['gap'] - n20['split']['slab']['gap'])} |")
        md.append("")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.with_suffix(".md").write_text("\n".join(md) + "\n")
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1) + "\n")
    print(f"written {a.out.with_suffix('.md')} and .json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
