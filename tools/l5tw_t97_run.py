"""L5 T97 one-off driver (README section 11 stage 2): the thin-wall shear centre of the yaml at the stations, its resolution, the comparison with the 6x6 tables, the shell-effective inference, the
derived twist at 0.6 R and the HAWC2 column.  Reports and arithmetic only: the physics and the decision rule are in the tested tool ``l5tw_t97_shear_centre`` (test-first N/A here).
Reads: the yaml, the stored 6x6 tables, ``logs/l5_twoway/t96/{stage2,bd_r0_t5f}.json``, T79 ``clt_stations.json``, the HAWC2 st file (only after ``README_addendum1.md`` was hashed).

    scripts/aeroenv.sh python tools/l5tw_t97_run.py [--out logs/l5_twoway/t97]        (about 5-10 minutes on the login node; run it in the background)
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(REPO / "tools" / "tests"))
import l5tw_t14_core as K14  # noqa: E402
import l5tw_t79_section as S  # noqa: E402
import l5tw_t79_tables as TB  # noqa: E402
import l5tw_t79_yaml as Y  # noqa: E402
import l5tw_t97_shear_centre as SC  # noqa: E402
import test_l5tw_t97_shear_centre as V  # noqa: E402  (the verification cases: references and builders)

L5 = REPO / "logs" / "l5_twoway"
YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
LENGTH = 117.0
ETAS = [0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65]
BAND = [e for e in ETAS if e >= 0.25 - 1e-9]
TABLES = {"0R": L5 / "t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat", "s2": L5 / "t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"}
JSON_TABLES = {"sonata_yaml": REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json", "deck": REPO / "logs/l3v2/bd_variants/deck_table.json"}
HAWC2 = L5 / "t97/upstream_hawc2/IEA_15MW_RWT_Blade_st_noFPM.st"
VARIANTS = {
    "te_open": {"net": {"te": "open"}},
    "ecentroid": {"net": {"place": "ecentroid"}},
    "gcentroid": {"net": {"place": "gcentroid"}},
    "bridge0": {"net": {"bridge": "zero"}},
    "pchip": {"interp": "pchip"},
    "hoopc": {"integ": {"hoop_free": False}, "net": {"hoop_free": False}},
    "notrunc": {"integ": {"truncate": False}},
    "webgap_lo": {"net": {"te_scale": 0.1}},
    "webgap_hi": {"net": {"te_scale": 10.0}},
}
M_PRIMARY, M_CONV = 4000, (1000, 2000, 8000)


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_hashes(out: Path) -> dict:
    res = {}
    for name, f in (("README.md", "preset_sha256.txt"), ("README_addendum1.md", "addendum1_sha256.txt")):
        want = (out / f).read_text().split()[0]
        got = sha(out / name)
        if got != want:
            raise SystemExit(f"{name} does not match {f}")
        res[name] = got
    return res


def run_one(blade: Y.Blade, eta: float, *, M: int = M_PRIMARY, interp: str = "linear", integ: dict | None = None, net: dict | None = None) -> dict:
    st = Y.station(blade, eta, M, interp)
    if len(st.webs) != 2:
        raise SystemExit(f"eta {eta}: {len(st.webs)} webs, the pre-set model has two")
    res = S.integrate(st.outline, st.stacks, st.webs, **(integ or {}))
    kw = dict(net or {})
    if kw.get("place") in ("ecentroid", "gcentroid"):
        kw["stacks"] = st.stacks
    sol = SC.solve(SC.network_from_section(st.outline, res, st.webs, **kw))
    return {"c_sc": sol.c_sc, "h_sc": sol.h_sc, "ec_c": float(sol.ec[0]), "ec_h": float(sol.ec[1]), "EA": sol.EA, "Icc": float(sol.B[0, 0] + sol.EA * sol.ec[0] ** 2),
            "Ihh": float(sol.B[1, 1] + sol.EA * sol.ec[1] ** 2), "n_cells": sol.n_cells, "checks": sol.checks, "chord": st.chord, "web_arcs": st.web_arcs}


def verification_errors() -> dict:
    """Relative errors |c_code - c_ref| / W of the cases of README section 3 (the numbers behind eps_ver); direct networks and the adapter."""
    E, G = V.E, V.G
    out = {}
    o = S.Outline.circle(1.0, 2000)
    s = SC.solve(SC.network_from_section(o, S.integrate(o, [[(V.ISO, 0.01)] for _ in range(o.M)], []), []))
    out["V1_tube_adapter"] = {"c": abs(s.c_sc) / 2.0, "h": abs(s.h_sc) / 2.0}
    th = np.linspace(0.0, 2 * np.pi, 721)
    pts = np.stack([np.cos(th), np.sin(th)], 1)
    s = SC.solve(SC.Network(2, [SC.polyline_branch(pts, np.full(720, E * 0.01), np.full(720, G * 0.01), 1, 0, 1)]))
    out["V2_slit_tube"] = {"c": abs(s.c_sc + 2.0) / 2.0, "h": abs(s.h_sc) / 2.0}
    b, h, tw, tf = 0.5, 1.0, 0.012, 0.004
    pts = np.array([[b, h / 2], [0.0, h / 2], [0.0, -h / 2], [b, -h / 2]])
    s = SC.solve(SC.Network(2, [SC.polyline_branch(pts, np.array([E * tf, E * tw, E * tf]), np.array([G * tf, G * tw, G * tf]), 400, 0, 1)]))
    out["V3_channel"] = {"c": abs(s.c_sc - V.ref_channel(b, h, tw, tf)[0]) / b, "h": abs(s.h_sc) / b}
    s = SC.solve(V.box_loop(1.0, 0.5, 0.008, 0.002, 0.004))
    out["V4_box_direct"] = {"c": abs(s.c_sc - V.ref_box_single(1.0, 0.5, 0.008, 0.002, 0.004)), "h": abs(s.h_sc)}
    width, height, tl, tr, tf = 2.0, 1.0, 0.008, 0.002, 0.004
    o = S.Outline.rectangle(width, height, 6000)
    stacks = [[(V.ISO, tr if p[0] > width / 2 - 1e-9 else (tl if p[0] < -width / 2 + 1e-9 else tf))] for p in o.P]
    s = SC.solve(SC.network_from_section(o, S.integrate(o, stacks, []), []))
    ref = (tl - tr) / 4 + V.ref_box_single(width - (tl + tr) / 2, height - tf, tl, tr, tf)
    out["V4_box_adapter"] = {"c": abs(s.c_sc - ref) / width, "h": abs(s.h_sc) / width}
    for b1, b2 in ((0.5, 0.5), (0.3, 0.7), (0.8, 0.2)):
        s = SC.solve(V.two_cell_loop(b1, b2, 0.5, 0.006, 0.003, 0.004, 0.005))
        c_ref, _ = V.sympy_two_cell(b1, b2, 0.5, 0.006, 0.003, 0.004, 0.005)
        out[f"V5_two_cell_direct_{b1}"] = {"c": abs(s.c_sc - c_ref) / (b1 + b2), "h": abs(s.h_sc) / (b1 + b2)}
    t, xw = 0.004, 0.5
    o = S.Outline.rectangle(2.0, 1.0, 6000)
    web = S.Web(a=(xw, 0.5), b=(xw, -0.5), plies=[(V.ISO, t)])
    s = SC.solve(SC.network_from_section(o, S.integrate(o, [[(V.ISO, t)] for _ in range(o.M)], [web]), [web]))
    b, a = 2.0 - t, 1.0 - t
    c_ref, _ = V.sympy_two_cell(xw + b / 2, b / 2 - xw, a, t, t, t, t)
    out["V5_two_cell_adapter"] = {"c": abs(s.c_sc - c_ref) / 2.0, "h": abs(s.h_sc) / 2.0}
    out["max_rel_c"] = max(v["c"] for v in out.values() if isinstance(v, dict))
    out["max_rel_h"] = max(v["h"] for v in out.values() if isinstance(v, dict))
    return out


def load_tables() -> dict:
    tabs = {}
    for k, p in TABLES.items():
        _h, eta, K, _m = K14.parse_blade(p.read_text())
        tabs[k] = (np.asarray(eta), np.asarray(K))
    for k, p in JSON_TABLES.items():
        d = TB.load(p)
        tabs[k] = (np.asarray(d["eta"], float), np.array(d["K"]))
    return tabs


def table_row(tabs, key, eta):
    e, K = tabs[key]
    i = int(np.argmin(np.abs(e - eta)))
    if abs(e[i] - eta) > 1e-6:
        return None
    Ki = K[i]
    c, h = SC.shear_centre_from_6x6(Ki)
    e16, e26 = SC.stiffness_offsets(Ki)
    return {"c_sc": c, "h_sc": h, "e16": e16, "e26": e26, "k12_rel": float(Ki[0, 1] / np.sqrt(Ki[0, 0] * Ki[1, 1])), "ec_c": float(Ki[3, 2] / Ki[2, 2]), "ec_h": float(Ki[4, 2] / Ki[2, 2])}


# ---------------------------------------------------------------------------------------------------- HAWC2 (README_addendum1 section B)
def parse_hawc2(path: Path) -> dict:
    sets, cols, cur = {}, None, None
    for ln in path.read_text().splitlines():
        s = ln.strip()
        if s.startswith("#"):
            cur = s.split(";")[0].strip()
            sets[cur] = []
        elif s and cur is not None and s[0].isalpha():
            cols = [c.split("_[")[0] for c in s.split()]
        elif s and cur is not None and (s[0].isdigit() or s[0] in "-+."):
            sets[cur].append([float(v) for v in s.split()])
    return {k: {"cols": cols, "rows": np.array(v)} for k, v in sets.items() if v}


def hawc2_mapping(h2: dict, etas_band: list[float], clt: dict) -> dict:
    d1 = h2["#1"]
    ci = {c: i for i, c in enumerate(d1["cols"])}
    rows = d1["rows"]
    eta_r = rows[:, ci["r"]] / LENGTH
    sel = []
    for e in etas_band:
        j = int(np.argmin(np.abs(eta_r - e)))
        if abs(eta_r[j] - e) > 1e-3:
            return {"usable": False, "reason": f"no station at eta {e}: nearest {eta_r[j]:.5f}"}
        sel.append(j)
    ec_ref = np.array([[clt[round(e, 2)]["offset_c"], clt[round(e, 2)]["offset_h"]] for e in etas_band])
    pitch = np.radians(rows[sel, ci["pitch"]])
    xe, ye = rows[sel, ci["x_e"]], rows[sel, ci["y_e"]]
    cands = []
    for swap in (False, True):
        for s1 in (1, -1):
            for s2 in (1, -1):
                for pm in (0, 1, -1):
                    u, v = (ye, xe) if swap else (xe, ye)
                    a, b = s1 * u, s2 * v
                    phi = pm * pitch
                    c = np.cos(phi) * a - np.sin(phi) * b
                    h = np.sin(phi) * a + np.cos(phi) * b
                    dist = np.hypot(c - ec_ref[:, 0], h - ec_ref[:, 1])
                    cands.append({"swap": swap, "s1": s1, "s2": s2, "rot": pm, "rms": float(np.sqrt(np.mean(dist**2))), "max": float(dist.max())})
    cands.sort(key=lambda x: x["rms"])
    best, second = cands[0], cands[1]
    ok = best["rms"] <= 0.03 and best["rms"] <= 0.5 * second["rms"] and best["max"] <= 0.06
    differ = {}
    if "#2" in h2:
        r2 = h2["#2"]["rows"]
        for name in ("x_sh", "y_sh", "x_e", "y_e"):
            n = min(len(rows), len(r2))
            differ[name] = float(np.abs(rows[:n, ci[name]] - r2[:n, ci[name]]).max())
    return {"usable": bool(ok), "best": best, "second": second, "top5": cands[:5], "stations": [int(j) for j in sel], "r": [float(rows[j, ci["r"]]) for j in sel], "set2_minus_set1_max_abs": differ, "ci": ci}


def hawc2_apply(h2: dict, mp: dict) -> list[dict]:
    rows = h2["#1"]["rows"]
    ci = mp["ci"]
    b = mp["best"]
    out = []
    for j in mp["stations"]:
        pitch = np.radians(rows[j, ci["pitch"]])
        phi = b["rot"] * pitch
        u, v = (rows[j, ci["y_sh"]], rows[j, ci["x_sh"]]) if b["swap"] else (rows[j, ci["x_sh"]], rows[j, ci["y_sh"]])
        a, bb = b["s1"] * u, b["s2"] * v
        out.append({"c_sc": float(np.cos(phi) * a - np.sin(phi) * bb), "h_sc": float(np.sin(phi) * a + np.cos(phi) * bb)})
    return out


# ---------------------------------------------------------------------------------------------------- derived twist (README section 9)
def cum(z, rate):
    z = np.asarray(z, float)
    return np.concatenate([[0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(z))])


def derived_twist(ratio_by_eta: dict) -> dict:
    bd = json.loads((L5 / "t96/bd_r0_t5f.json").read_text())["bd"]
    zs = np.asarray(bd["groups"]["shear"]["z"], float)
    inc_c = np.asarray(bd["groups"]["shear"]["inc_twist_deg"], float) - np.asarray(bd["group_variants"]["no_shear_twist/shear"]["inc_twist_deg"], float)
    rate = np.gradient(inc_c, zs)
    ze = np.array(sorted(ratio_by_eta)) * LENGTH
    re = np.array([ratio_by_eta[k] for k in sorted(ratio_by_eta)])
    prof_tw = cum(zs, rate * np.interp(zs, ze, re))
    prof_1 = cum(zs, rate)
    st2 = json.loads((L5 / "t96/stage2.json").read_text())
    out = {"control_r_eq_1_vs_stored": {}, "c_tw": {}, "c_0R": {}, "inboard_share_below_eta_0.20": {}, "shell_c_eff": {}, "S_T5f": {}, "S_T5f_implied": {}}
    for r in ("0.4", "0.5", "0.6"):
        z = K14.z_at(float(r))
        c1, ctw = float(np.interp(z, zs, prof_1)), float(np.interp(z, zs, prof_tw))
        stored = st2["BD0R_T5f_measured"][r]["c"]
        n20 = st2["S_T5f_by_state"]["N20"]["slab"][r]
        out["control_r_eq_1_vs_stored"][r] = c1 - stored
        out["c_0R"][r] = stored
        out["c_tw"][r] = ctw
        out["inboard_share_below_eta_0.20"][r] = float(np.interp(0.20 * LENGTH, zs, prof_1)) / c1
        out["shell_c_eff"][r] = n20["shell_c_eff"]
        out["S_T5f"][r] = n20["S_T5f"]
        out["S_T5f_implied"][r] = n20["S_T5f"] + (stored - ctw)
    out["L_stored_t64_0.6R"] = st2["classes_on_S"]["0.6"]["L"]
    out["L_implied_0.6R"] = out["L_stored_t64_0.6R"] + (out["c_0R"]["0.6"] - out["c_tw"]["0.6"])
    return out


# ---------------------------------------------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=L5 / "t97")
    a = ap.parse_args(argv)
    doc: dict = {"hashes": check_hashes(a.out)}
    blade = Y.load(YAML)
    doc["yaml_sha256"] = sha(YAML)
    doc["verification"] = verification_errors()
    print("verification done: max rel c", doc["verification"]["max_rel_c"], flush=True)

    st_doc: dict = {}
    for eta in ETAS:
        rec = {"primary": run_one(blade, eta)}
        for name, kw in VARIANTS.items():
            rec[name] = run_one(blade, eta, **kw)
        for m in M_CONV:
            rec[f"M{m}"] = run_one(blade, eta, M=m)
        st_doc[f"{eta:.2f}"] = rec
        print("station", eta, "c_sc", rec["primary"]["c_sc"], "h_sc", rec["primary"]["h_sc"], flush=True)
    doc["stations"] = st_doc

    tabs = load_tables()
    doc["tables_6x6"] = {k: {f"{e:.2f}": table_row(tabs, k, e) for e in ETAS} for k in tabs}
    st2 = json.loads((L5 / "t96/stage2.json").read_text())
    f20 = {"0.40": st2["S_T5f_by_state"]["N20"]["slab"]["0.4"]["f_cum"], "0.50": st2["S_T5f_by_state"]["N20"]["slab"]["0.5"]["f_cum"], "0.60": st2["S_T5f_by_state"]["N20"]["slab"]["0.6"]["f_cum"]}
    f30 = {"0.40": st2["S_T5f_by_state"]["N30"]["slab"]["0.4"]["f_cum"], "0.50": st2["S_T5f_by_state"]["N30"]["slab"]["0.5"]["f_cum"], "0.60": st2["S_T5f_by_state"]["N30"]["slab"]["0.6"]["f_cum"]}
    fbar = float(np.mean(list(f20.values())))
    doc["f"] = {"N20": f20, "N30": f30, "mean_N20": fbar}

    eps_ver_rel_c, eps_ver_rel_h = doc["verification"]["max_rel_c"], doc["verification"]["max_rel_h"]
    res_rows = {}
    for e in ETAS:
        k = f"{e:.2f}"
        rec = st_doc[k]
        p = rec["primary"]
        chord = p["chord"]
        sens = {n: {"c": rec[n]["c_sc"] - p["c_sc"], "h": rec[n]["h_sc"] - p["h_sc"]} for n in VARIANTS}
        conv = {f"M{m}": {"c": rec[f"M{m}"]["c_sc"] - p["c_sc"], "h": rec[f"M{m}"]["h_sc"] - p["h_sc"]} for m in M_CONV}
        eps_c = eps_ver_rel_c * chord + abs(conv["M8000"]["c"]) + max(abs(v["c"]) for v in sens.values())
        eps_h = eps_ver_rel_h * chord + abs(conv["M8000"]["h"]) + max(abs(v["h"]) for v in sens.values())
        t0 = doc["tables_6x6"]["0R"][k]
        f = f20.get(k, fbar)
        c_S, c_sh = t0["c_sc"], f * t0["c_sc"]
        h_S, h_sh = t0["h_sc"], f * t0["h_sc"]
        row = {"chord": chord, "eps_ver_c": eps_ver_rel_c * chord, "eps_conv_c": abs(conv["M8000"]["c"]), "eps_sens_c": max(abs(v["c"]) for v in sens.values()), "eps_c": eps_c,
               "eps_ver_h": eps_ver_rel_h * chord, "eps_conv_h": abs(conv["M8000"]["h"]), "eps_sens_h": max(abs(v["h"]) for v in sens.values()), "eps_h": eps_h,
               "sens": sens, "conv": conv, "f_used": f, "f_is_stored": k in f20, "c_S": c_S, "c_sh": c_sh, "c_sh_N30": (f30[k] * c_S if k in f30 else None), "h_S": h_S, "h_sh": h_sh,
               "c_tw": p["c_sc"], "h_tw": p["h_sc"], "Delta_c": abs(c_S - c_sh), "d_S_c": abs(p["c_sc"] - c_S), "d_H_c": abs(p["c_sc"] - c_sh), "Delta_h": abs(h_S - h_sh),
               "d_S_h": abs(p["h_sc"] - h_S), "d_H_h": abs(p["h_sc"] - h_sh),
               "class_c": SC.classify_station(p["c_sc"], c_S, c_sh, eps_c), "class_h": SC.classify_station(p["h_sc"], h_S, h_sh, eps_h)}
        res_rows[k] = row
    doc["decision"] = {"stations": res_rows}
    band_c = [res_rows[f"{e:.2f}"]["class_c"] for e in BAND]
    band_h = [res_rows[f"{e:.2f}"]["class_h"] for e in BAND]
    doc["decision"]["band_c"] = {"classes": band_c, "class": SC.classify_band(band_c)}
    doc["decision"]["band_h"] = {"classes": band_h, "class": SC.classify_band(band_h)}
    bm = lambda key: float(np.mean([res_rows[f"{e:.2f}"][key] for e in BAND]))  # noqa: E731
    doc["decision"]["band_means"] = {"c_tw": bm("c_tw"), "c_S": bm("c_S"), "c_sh": bm("c_sh"), "eps_c": bm("eps_c"), "h_tw": bm("h_tw"), "h_S": bm("h_S"), "h_sh": bm("h_sh"), "eps_h": bm("eps_h")}

    ratio = {e: res_rows[f"{e:.2f}"]["c_tw"] / res_rows[f"{e:.2f}"]["c_S"] for e in ETAS}
    doc["derived_twist"] = {"ratio_by_eta": {f"{k:.2f}": v for k, v in ratio.items()}, **derived_twist(ratio)}

    # HAWC2 (addendum 1 section B): only now are its numbers read
    h2_doc = {"file_sha256": sha(HAWC2)}
    if h2_doc["file_sha256"] != "69039bfbae9a2554e21bcf43beecd2baacc117a72e2b192912b85769f4f60d76":
        raise SystemExit("HAWC2 file does not match the recorded sha256")
    h2 = parse_hawc2(HAWC2)
    t79 = json.loads((L5 / "t79/clt_stations.json").read_text())
    clt = {round(e, 2): c["a"] for e, c in zip(t79["etas"], t79["clt"], strict=True)}
    mp = hawc2_mapping(h2, BAND, clt)
    h2_doc["mapping"] = {k: v for k, v in mp.items() if k != "ci"}
    if mp.get("usable"):
        vals = hawc2_apply(h2, mp)
        h2_doc["shear_centre"] = {f"{e:.2f}": v for e, v in zip(BAND, vals, strict=True)}
    else:
        # informational only: the raw numbers under the best candidate and the raw columns, not transformed into the axes
        ci = mp.get("ci") or {}
        if ci:
            rows = h2["#1"]["rows"]
            h2_doc["raw_not_transformed"] = {f"{e:.2f}": {c: float(rows[j, ci[c]]) for c in ("x_sh", "y_sh", "x_e", "y_e", "pitch")} for e, j in zip(BAND, mp["stations"], strict=True)}
    doc["hawc2"] = h2_doc
    (a.out / "stations.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    print("wrote", a.out / "stations.json")
    bad = [k for k, v in st_doc.items() for n, r in v.items() if r["checks"]["force"] > 1e-3 or max(r["checks"]["node"], r["checks"]["cycle"], r["checks"]["source"]) > 1e-9]
    print("identity violations:", bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
