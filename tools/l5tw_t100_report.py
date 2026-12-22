"""L5 two-way T100: the arithmetic from the job JSON and the stored products to ``result.json`` and ``tables.md`` (README section 5 and addenda).

    scripts/aeroenv.sh python tools/l5tw_t100_report.py

Nothing here edits a stored product.  Pure functions are tested (``tools/tests/test_l5tw_t100_core.py`` / ``..._prism.py``); this module only arranges them.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t100_core as C  # noqa: E402
import l5tw_t100_prism as P  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
T100 = REPO / "logs/l5_twoway/t100"
T98 = REPO / "logs/l5_twoway/t98"
HUB, R_ROTOR, L_BLADE = 3.97, 120.97, 117.0
ETA_STATIONS = np.array([0.25, 0.40, 0.50, 0.60])
SOLID = {"c": np.array([-0.1403, -0.0803, -0.0709, -0.0816]), "h": np.array([-0.0591, -0.0424, -0.0365, -0.0413]), "GJ": np.array([9.996e8, 3.569e8, 2.151e8, 1.232e8])}  # T99 RESULT section 3
SONATA_0R_C = np.array([-0.1274, -0.0855, -0.1072, -0.1164])
K_DEG_PER_M = 3.64  # deg of twist at 0.6 R per metre of shear-centre offset (T96: -0.424 deg for c = -0.116 m)
FRACS = (0.4, 0.5, 0.6, 0.7)
SEGMENTS = ((0.4, 0.5), (0.5, 0.6), (0.6, 0.7))


def jl(path) -> dict:
    return json.loads(Path(path).read_text())


def frac_to_eta(x: float) -> float:
    return (x * R_ROTOR - HUB) / L_BLADE


def solid_segment(a: float, b: float) -> dict:
    """GJ-weighted mean of T99's solid c_sc and of SONATA 0R's over the segment between two r/R readings (piecewise linear c and 1 / GJ between the T99 stations; a segment past 0.6 is outside them)."""
    ea, eb = frac_to_eta(a), frac_to_eta(b)
    if eb > ETA_STATIONS[-1] + 1e-9:
        return {"c_solid": None, "c_0R_table": None, "eta": [ea, eb]}
    return {"c_solid": C.gj_weighted_mean(ETA_STATIONS, SOLID["c"], SOLID["GJ"], ea, eb), "c_0R_table_T99": C.gj_weighted_mean(ETA_STATIONS, SONATA_0R_C, SOLID["GJ"], ea, eb), "eta": [ea, eb]}


def blade_sweeps(doc: dict, bd_full: dict, bd_nok: dict) -> dict:
    """T-b of one operator: per loaded station and read, the line of every reading radius, the segment zeros, the BeamDyn lines at z = 100 m and the geometry-corrected effective offsets."""
    p = np.array(doc["config"]["positions"])
    out = {}
    for key, rec in doc["sweeps"].items():
        res = {"z_ring": rec["z_ring"], "chord": rec["chord"], "ring_nodes": rec["n_ring_nodes"], "reads": {}}
        c_hat, h_hat = np.array(rec["c_hat"]), np.array(rec["h_hat"])
        for rd in ("skin", "all"):
            th = {x: np.array([r[str(x)] for r in rec["theta"][rd]]) for x in FRACS}
            r_out = {"lines": {str(x): C.fit_sweep(p, th[x]) for x in FRACS}, "torque_unit_deg": {str(x): rec["theta_torque"][rd][str(x)] for x in FRACS}, "segments": {}}
            for a, b in SEGMENTS:
                seg = C.segment_zero(p, th[a], th[b])
                r_out["segments"][f"{a}-{b}"] = {"p0": seg["p0"], "slope_deg_per_m": seg["slope"], "max_residual": seg["max_residual"], **solid_segment(a, b)}
            res["reads"][rd] = r_out
        if key == "zL100":
            force = doc["config"]["force_N"]
            lines = {}
            for tag, bd in (("BD0R", bd_full), ("BD0R_noK", bd_nok)):
                lines[tag] = {}
                for x in FRACS:
                    unit = {n: bd["bd"]["tip"][n]["inc"][str(x)] for n in ("Fx", "Fy", "Mz")}
                    lines[tag][x] = np.array([C.bd_line(unit, force * h_hat, pp * c_hat) for pp in p])
            for a, b in SEGMENTS:
                s_full, s_nok = C.segment_zero(p, lines["BD0R"][a], lines["BD0R"][b]), C.segment_zero(p, lines["BD0R_noK"][a], lines["BD0R_noK"][b])
                res.setdefault("bd", {})[f"{a}-{b}"] = {"p0_BD0R": s_full["p0"], "p0_noK": s_nok["p0"], "e_BD0R": s_full["p0"] - s_nok["p0"], "slope_BD0R": s_full["slope"], "slope_noK": s_nok["slope"]}
                for rd in ("skin", "all"):
                    sg = res["reads"][rd]["segments"][f"{a}-{b}"]
                    sg["e_shell"] = sg["p0"] - s_nok["p0"]
                    sg["slope_ratio_shell_over_BD0R"] = sg["slope_deg_per_m"] / s_full["slope"]
        out[key] = res
    return out


def z_of(frac: float) -> float:
    return frac * R_ROTOR - HUB


def blade_lever(doc: dict, bd_full: dict, bd_nok: dict) -> dict:
    """Job 3: per operator, read and segment, ``p*(z_L)`` over the loaded stations, ``lever = z_L - z_mid(segment)``, the straight line ``p* = e0 - kappa lever`` (uncorrected: the geometric lever term of
    the curved axis vanishes with the lever, so ``e0`` needs no baseline); ``kappa_c = kappa - p*_noK(100) / lever(100)`` (the BeamDyn no-coupling baseline taken as linear in the lever: an assumption).
    Stations whose load is closer than 6 m to the upper reading radius of the segment are listed but not fitted."""
    p = np.array(doc["config"]["positions"])
    out: dict = {}
    for rd in ("skin", "all"):
        out[rd] = {}
        for a, b in SEGMENTS:
            z_mid, z_hi = 0.5 * (z_of(a) + z_of(b)), z_of(b)
            rows = []
            for key, rec in doc["sweeps"].items():
                th = {x: np.array([r[str(x)] for r in rec["theta"][rd]]) for x in FRACS}
                seg = C.segment_zero(p, th[a], th[b])
                rows.append({"z_L": float(key[2:]), "z_ring": rec["z_ring"], "lever": rec["z_ring"] - z_mid, "p0": seg["p0"], "slope": seg["slope"], "usable": bool(rec["z_ring"] - z_hi >= 6.0)})
            rows.sort(key=lambda r: r["lever"])
            use = [r for r in rows if r["usable"]]
            entry = {"rows": rows}
            if len(use) >= 2:
                lev, p0 = np.array([r["lever"] for r in use]), np.array([r["p0"] for r in use])
                sl, e0 = np.polyfit(lev, p0, 1)
                entry.update({"e0": float(e0), "kappa": float(-sl), "fit_max_residual": float(np.abs(p0 - (sl * lev + e0)).max()), "n_fit": len(use)})
                # the geometric baseline of the BeamDyn run at z = 100 m (no K16 / K26), linear in the lever
                rec100 = doc["sweeps"].get("zL100")
                if rec100 is not None:
                    c_hat, h_hat = np.array(rec100["c_hat"]), np.array(rec100["h_hat"])
                    f = doc["config"]["force_N"]
                    lines = {x: np.array([C.bd_line({n: bd_nok["bd"]["tip"][n]["inc"][str(x)] for n in ("Fx", "Fy", "Mz")}, f * h_hat, pp * c_hat) for pp in p]) for x in FRACS}
                    p_nok = C.segment_zero(p, lines[a], lines[b])["p0"]
                    lever100 = rec100["z_ring"] - z_mid
                    entry["p0_noK_100"] = p_nok
                    entry["kappa_geo"] = p_nok / lever100
                    entry["kappa_c"] = entry["kappa"] - entry["kappa_geo"]
            out[rd][f"{a}-{b}"] = entry
    return out


def chain(res: dict) -> dict:
    """The decomposition of the shell-minus-BeamDyn offset difference in segment 0.5 - 0.6 r/R at z_L = 100 m (D, arithmetic on the results above; the uncertainty of each step is ~0.01 m)."""
    out: dict = {}
    key = "0.5-0.6"
    try:
        k100, ke100 = res["blade"]["K"]["sweeps"]["zL100"], res["blade"]["Keff"]["sweeps"]["zL100"]
        e_bd = ke100["bd"][key]["e_BD0R"]
        e_K, e_Keff = k100["reads"]["skin"]["segments"][key]["e_shell"], ke100["reads"]["skin"]["segments"][key]["e_shell"]
        sec = None
        if all(k in res.get("prism", {}) for k in ("e050_n20_P_free", "e060_n20_P_free")):
            pf = res["prism"]
            eta = np.array([0.5, 0.6])
            c = np.array([pf["e050_n20_P_free"]["c_sc"], pf["e060_n20_P_free"]["c_sc"]])
            gj = np.array([pf["e050_n20_P_free"]["GJ_torque"], pf["e060_n20_P_free"]["GJ_torque"]])
            sec = C.gj_weighted_mean(eta, c, gj, frac_to_eta(0.5), frac_to_eta(0.6))  # eta 0.483 - 0.586: the 0.5 station is clamped at its value below it (np.interp)
        lv = res["blade"]["K"].get("lever", {}).get("skin", {}).get(key, {})
        lvk = res["blade"].get("Keff", {}).get("lever", {}).get("skin", {}).get(key, {})
        steps = {"BD0R_e": e_bd, "prism_section_c": sec, "blade_K_e0_lever0": lv.get("e0"), "blade_K_e_zL100": e_K, "blade_Keff_e0_lever0": lvk.get("e0"), "blade_Keff_e_zL100": e_Keff}
        out["segment"] = key
        out["offsets_m"] = steps
        seq = [("BD0R -> shell section (prism)", e_bd, sec), ("section -> blade at lever 0 (K)", sec, lv.get("e0")), ("lever 0 -> lever of z_L = 100 m (K)", lv.get("e0"), e_K), ("preload K -> K_eff at z_L = 100 m", e_K, e_Keff)]
        out["steps"] = [{"step": n, "delta_m": (b - a) if (a is not None and b is not None) else None, "deg_at_0.6R": (K_DEG_PER_M * (b - a)) if (a is not None and b is not None) else None} for n, a, b in seq]
        out["total_delta_m"] = e_Keff - e_bd
        out["total_deg_at_0.6R"] = K_DEG_PER_M * (e_Keff - e_bd)
    except KeyError as exc:  # pieces not present yet
        out["missing"] = str(exc)
    return out


def lever_table(docs: dict) -> dict:
    out = {}
    for name, d in docs.items():
        lv = d["lever"]
        out[name] = {"e0": lv["e0"], "kappa": lv["kappa"], "levels": [{"lever": x["lever"], "p0": x["p0"], "reads": {k: v["p0"] for k, v in x["reads"].items()}} for x in lv["levels"]], "gates": d["gates"],
                     "source_variant": d["config"].get("source_variant", "taper" if d["config"].get("taper") else None), "variant": d["config"]["variant"]}
    return out


def prism_table(sweeps: dict) -> dict:
    """The prism results with the solid beside them and the D1 inputs."""
    out = {}
    for k, d in sweeps.items():
        r = d["result"]["reads"]
        out[k] = {"eta": d["config"]["eta"], "n": d["config"]["n"], "inset": d["config"]["inset"], "variant": d["config"]["variant"], "c_sc": d["result"]["c_sc"], "c_sc_mid": d["result"]["c_sc_mid"], "h_sc": d["result"]["h_sc"],
                  "GJ_torque": d["result"]["GJ_torque"], "GJ_sweep": d["result"]["GJ_from_sweep"], "kappa": d["result"]["kappa"], "bend_twist_c": d["result"]["bend_twist_c"], "bend_twist_h": d["result"]["bend_twist_h"],
                  "reads_c": {n: r[n]["c_sc"] for n in r}, "reads_h": {n: r[n]["h_sc"] for n in r}, "reads_GJ": {n: r[n]["GJ_torque"] for n in r}, "gates": d["gates"], "solid": d["solid"], "variant_info": d["variant_info"],
                  "web_geometry": d["web_geometry"], "laminate_audit": d["laminate_audit"]}
    return out


def decisions(pt: dict, eps_ver: float) -> dict:
    """README section 5, D1: per eta, c and h."""
    out = {}
    for eta in (0.5, 0.4, 0.6):
        key = f"e{int(round(eta * 100)):03d}_n20_P_free"
        if key not in pt:
            continue
        free = pt[key]
        n14 = pt.get("e050_n14_P_free")  # the N14 - N20 difference of eta 0.5 is the mesh resolution of every station (README section 5)
        eps_mesh_c = abs(free["c_sc"] - n14["c_sc"]) if (n14 and eta == 0.5) else (abs(pt["e050_n20_P_free"]["c_sc"] - n14["c_sc"]) if n14 else 0.0)
        eps_mesh_h = abs(free["h_sc"] - n14["h_sc"]) if n14 else 0.0
        reads_c, reads_h = list(free["reads_c"].values()), list(free["reads_h"].values())
        base = {"c": free["c_sc"], "h": P.H_SIGN * free["h_sc"]}  # T79 / T99's h axis is the mesher's -y (addendum 2)
        out[str(eta)] = {}
        for q, reads, eps_mesh in (("c", reads_c, eps_mesh_c), ("h", reads_h, eps_mesh_h)):
            eps = P.eps_P(eps_ver, 0.0, eps_mesh, reads)
            solid = P.SOLID[eta]["c_sc" if q == "c" else "h_sc"]
            variants = {}
            for name, suffix in (("rigid", "P_rigid"), ("Q", "Q_free"), ("web", "P_web")):
                kk = f"e{int(round(eta * 100)):03d}_n20_{suffix}"
                if kk in pt:
                    variants[name] = pt[kk]["c_sc"] if q == "c" else P.H_SIGN * pt[kk]["h_sc"]
            out[str(eta)][q] = {"value": base[q], "solid": solid, "eps_P": eps, "eps_mesh": eps_mesh, "eps_read": float(np.max(reads) - np.min(reads)), "variants": variants, "D1": P.decide_D1(base[q], solid, eps, variants)}
        out[str(eta)]["GJ_ratio_to_solid"] = free["GJ_torque"] / P.SOLID[eta]["GJ"]
    return out


def v1_table(doc: dict) -> dict:
    v = doc["v1"]
    fr = v["fracs"]
    tot = {str(x): v["total"]["web"][str(x)] - v["total"]["skin"][str(x)] for x in fr}
    comps = {n: {str(x): c["web"][str(x)] - c["skin"][str(x)] for x in fr} for n, c in v["components"].items()}
    ssum = {str(x): sum(comps[n][str(x)] for n in comps) for x in fr}
    share = {n: {str(x): (comps[n][str(x)] / tot[str(x)] if abs(tot[str(x)]) > 1e-6 else None) for x in fr} for n in comps}
    return {"total_web_minus_skin": tot, "components": comps, "sum_components": ssum, "gate_max_abs": float(max(abs(ssum[k] - tot[k]) for k in tot)), "share_of_total": share, "fields_gate": v["fields_gate"], "meta": v["meta"]}


def main(argv=None) -> int:
    res: dict = {}
    ver = jl(T100 / "verify.json")
    res["verify"] = ver
    bd_full, bd_nok = jl(T98 / "bd_r0_tip.json"), jl(T98 / "bd_r0nok_tip.json")
    res["blade"] = {}
    for op in ("K", "Keff"):
        f = T100 / f"blade_{op}.json"
        if f.exists():
            doc = jl(f)
            res["blade"][op] = {"sweeps": blade_sweeps(doc, bd_full, bd_nok), "gates": doc["gates"], "timing": doc["timing"]}
            if op == "Keff":
                res["blade"][op]["t64_total_slab"] = doc["t64_total_slab"]
                res["blade"][op]["v1"] = v1_table(doc)
                res["blade"][op]["audit"] = doc["audit"]
                a98 = jl(T98 / "shell_A.json")["cases"]["t64_total"]["slab"]
                res["blade"][op]["C-A1b_max_abs_deg"] = float(max(abs(doc["t64_total_slab"][k] - a98[k]) for k in a98))
    for op in ("K", "Keff", "KG", "KSP"):
        f = T100 / f"blade_{op}3.json"
        if f.exists():
            d3 = jl(f)
            res["blade"].setdefault(op, {})["lever"] = blade_lever(d3, bd_full, bd_nok)
            res["blade"][op]["lever_job3_config"] = d3["config"]
            res["blade"][op]["gates3"] = d3["gates"]
            f1 = T100 / f"blade_{op}.json"
            if f1.exists():  # reproducibility of the two jobs at the shared stations
                d1 = jl(f1)
                p = np.array(d3["config"]["positions"])
                diffs = [abs(d3["sweeps"][k]["theta"]["skin"][i][str(x)] - d1["sweeps"][k]["theta"]["skin"][i][str(x)]) for k in d1["sweeps"] if k in d3["sweeps"] for i in range(len(p)) for x in FRACS]
                res["blade"][op]["job1_vs_job3_max_abs_deg"] = float(max(diffs))
    levers = {p.stem.replace("lever_", ""): jl(p) for p in sorted(T100.glob("lever_*.json"))}
    if levers:
        res["prism_lever"] = lever_table(levers)
    sweeps = {p.stem.replace("sweep_", ""): jl(p) for p in sorted(T100.glob("sweep_*.json"))}
    if sweeps:
        res["prism"] = prism_table(sweeps)
        res["decisions"] = decisions(res["prism"], ver["eps_ver"])
    res["chain"] = chain(res)
    (T100 / "result.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    print(json.dumps({"verify": {k: ver[k] for k in ("eps_ver", "accepted")}, "decisions": {e: {q: v[q]["D1"]["class"] for q in ("c", "h")} for e, v in res.get("decisions", {}).items()}}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
