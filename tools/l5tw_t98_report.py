"""L5 two-way T98 (odd/tasks/l5-two-way.md S5 S6 S12; pre-set ``logs/l5_twoway/t98/README.md`` sections 4 and 7): the decision rule, the controls' tolerance and the T96 definitions,
as pure functions, and (``main``) the arithmetic from the stored products and the job's JSON to the tables of RESULT.md.

Sign: shell - BeamDyn(0R), nose-down negative.  Nothing here edits a stored product.
"""

from __future__ import annotations

EPS_T93 = {0.8: 0.1288, 0.95: 0.2014}  # T93 W-row resolution [deg]; 0.6 R: 0.0225; 0.4 / 0.5 / 0.7 R use T96's 0.0225 (labelled)
EPS_DEFAULT = 0.0225
LEVEL = {"CONTRADICTED": 0, "PARTLY": 1, "SUPPORTED": 2}
SHARE_SUPPORTED, SHARE_PARTLY = 0.8, 0.2
VALID_LINE_DEG = 3.0  # T96: a shell slab state above this is not a valid split
OVERREACH_REL = 0.01  # README P6


def eps(r: float) -> float:
    """Resolution of the twist reads at r/R ``r``."""
    return EPS_T93.get(round(r, 2), EPS_DEFAULT)


def recovered_share(res_a: float, res_b: float) -> float:
    """``1 - |res_b| / |res_a|``: the share of the free shell's residual that the constraint removes (negative if it made it worse)."""
    return 1.0 - abs(res_b) / abs(res_a)


def class_of(res_a: float, res_b: float, eps_r: float) -> str:
    """README section 7 for one radius, read and spacing: SUPPORTED needs a share >= 0.8 AND the residual inside eps; PARTLY a share >= 0.2; else CONTRADICTED.

    A free residual already inside eps has nothing to recover: ``INSIDE EPS``.
    """
    if abs(res_a) <= eps_r:
        return "INSIDE EPS"
    q = recovered_share(res_a, res_b)
    if q >= SHARE_SUPPORTED and abs(res_b) <= eps_r:
        return "SUPPORTED"
    if q >= SHARE_PARTLY:
        return "PARTLY"
    return "CONTRADICTED"


def combine_spacings(c_all: str, c_1m: str) -> tuple[str, bool]:
    """``(class, spacing_dependent)``: equal classes stand; one level apart the lower one with the flag; two levels apart NOT DECIDED (spacing)."""
    gap = abs(LEVEL[c_all] - LEVEL[c_1m])
    if gap == 0:
        return c_all, False
    if gap == 1:
        return min(c_all, c_1m, key=LEVEL.get), True
    return "NOT DECIDED (spacing)", True


def overreach(tip_a: float, tip_b: float) -> bool:
    """True if the constrained tip displacement moved by more than 1 % of the free one (README P6)."""
    return abs(tip_b - tip_a) > OVERREACH_REL * abs(tip_a)


def radius_class(cls: dict[str, str], overreach: dict[str, bool]) -> tuple[str, bool]:
    """The class at a radius from the classes of the two dense spacings (``ALL``, ``1m``) and their overreach flags."""
    ok = [k for k in ("ALL", "1m") if not overreach[k]]
    if not ok:
        return "NOT DECIDED (overreach)", False
    if len(ok) == 1:
        return cls[ok[0]], False
    return combine_spacings(cls["ALL"], cls["1m"])


def control_tol(value: float) -> float:
    """README section 4, C-A1: ``max(0.01 deg, 0.002 |value|)``."""
    return max(0.01, 0.002 * abs(value))


def f_cum(pair_sh: float, pair_bd0: float, pair_bd: float) -> float:
    """T96's share of the BeamDyn K16 / K26 effect the shell reproduces: ``(pair_sh - pair_bd0) / (pair_bd - pair_bd0)`` (pair = bend + shear state)."""
    return (pair_sh - pair_bd0) / (pair_bd - pair_bd0)


def valid_split(bend: float, shear: float, limit: float = VALID_LINE_DEG) -> bool:
    """T96 validity line: both slab states below ``limit`` degrees."""
    return max(abs(bend), abs(shear)) < limit


def ratio_if_resolved(shell_effect: float, beam_effect: float, floor: float = 0.001) -> float | None:
    """Share of a beam effect the shell reproduces, ``None`` if the beam effect is below ``floor`` degrees (README P9: a ratio of noise is not reported)."""
    if abs(beam_effect) < floor:
        return None
    return shell_effect / beam_effect


def compare_to_stored(new: dict, stored: dict, tol_fn) -> dict:
    """Control comparison of two keyed sets: ``n``, ``n_over`` (``|new - stored| > tol_fn(stored)``), the worst key and ``max_excess`` = the largest ``|diff| / tol``; ``KeyError`` if the keys differ."""
    if set(new) != set(stored):
        raise KeyError(f"keys differ: {sorted(set(new) ^ set(stored))}")
    excess = {k: abs(new[k] - stored[k]) / tol_fn(stored[k]) for k in new}
    worst = max(excess, key=excess.get)
    n_over = sum(1 for v in excess.values() if v > 1.0)
    return {"n": len(new), "n_over": n_over, "worst_key": worst, "max_excess": float(excess[worst]), "met": n_over == 0}


# ---------------------------------------------------------------------------------------------------------------
# the arithmetic from the stored products and the job's JSON (README sections 4 - 7)
# ---------------------------------------------------------------------------------------------------------------
import json  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
T98 = REPO / "logs/l5_twoway/t98"
FR = ("0.4", "0.5", "0.6", "0.7", "0.8", "0.95")
FR_NUM = {x: float(x) for x in FR}
SPACINGS = (("ALL", "B_all"), ("1m", "B_1m"), ("4m", "B_4m"))
STATES = ("torque", "bend", "shear")
TIPS = ("Mz", "Mx", "My", "Fx", "Fy")
READS_C1 = (("slab", "slab"), ("prod", "ring_t14"))  # (stored T14 key, this tool's key)
W_PP = {"0.6": 0.437, "0.8": 0.740, "0.95": 0.291}  # T96 / T93: D3 twist-channel pp of the W1 / W2 / W3 linear terms, our chain's gains
D3_UREST_PP = 2.025


def jl(path) -> dict:
    return json.loads(Path(path).read_text())


def controls(sh: dict, st: dict) -> dict:
    """Gates G0, G1, C-A1, C-A2, C-A3, C-B, C-BD (README section 4 and addendum 1)."""
    A, A14 = sh["A"], sh["A_t14"]
    out: dict = {"G0": {k: v["gates"]["G0"] for k, v in sh.items()}, "G1_rel": A14["gates"].get("G1_rel")}
    # C-A1: A_t14 against the stored T14 N20 shell values (T5f loads)
    new, old = {}, {}
    stored = st["t14"]["shell"]
    for case, node in [("base", stored["base"])] + [(f"t5f_{g}", stored["groups"][g]) for g in (*STATES, "intro")] + [(f"tip_{t}", stored["tip"][t]) for t in TIPS]:
        for skey, mkey in READS_C1:
            for r in FR:
                new[f"{case}/{mkey}/{r}"] = A14["cases"][case][mkey][r]
                old[f"{case}/{mkey}/{r}"] = node[skey][r]
    out["C-A1"] = compare_to_stored(new, old, control_tol)
    # C-A2: read machinery on the stored coupled mean U (A and A_t14)
    t83 = st["t83"]["profiles"]["stored"]
    bd64 = st["bd64"]["bd"]["variants"]["full"]["total"]
    ca2 = {}
    for name, cfg in (("A", A), ("A_t14", A14)):
        u = cfg["cases"]["stored_U_t64"]
        per_strip = {"box": float(np.nanmax(np.abs(np.array(u["box_strip_deg"]) - np.array(t83["box_skin"])))), "ring": float(np.nanmax(np.abs(np.array(u["ring_strip_deg"]) - np.array(t83["single"]))))}
        sl = {}
        for r in ("0.6", "0.8", "0.95"):
            ref = st["t96"]["classes_on_S"][r]
            sl[r] = {"S": u["slab"][r] - bd64[r], "S_T96": ref["target_S"], "L": u["box"][r] - bd64[r], "L_T96": ref["L"]}
            sl[r]["dS"], sl[r]["dL"] = sl[r]["S"] - sl[r]["S_T96"], sl[r]["L"] - sl[r]["L_T96"]
        ca2[name] = {"per_strip_max_abs_deg": per_strip, "stations": sl, "met": bool(max(per_strip.values()) <= 0.005 and all(abs(v["dS"]) <= 0.005 and abs(v["dL"]) <= 0.005 for v in sl.values()))}
    out["C-A2"] = ca2
    # C-A3: static A under the t64 loads against the coupled mean U of the run
    ca3 = {}
    for name, cfg in (("A", A), ("A_t14", A14)):
        tot, u = cfg["cases"]["t64_total"], cfg["cases"]["stored_U_t64"]
        diffs = {r: tot["slab"][r] - u["slab"][r] for r in FR}
        ca3[name] = {"slab_diff": diffs, "tip_flap_rel": (tot["tip_flap"] - u["tip_flap"]) / u["tip_flap"], "met": bool(all(abs(diffs[r]) <= eps(FR_NUM[r]) for r in FR) and abs((tot["tip_flap"] - u["tip_flap"]) / u["tip_flap"]) <= 0.01)}
    out["C-A3"] = ca3
    # C-B: the stations are rigid; a constraint cannot soften
    cb = {}
    for k in ("B_all", "B_1m", "B_4m"):
        B = sh[k]
        dist = {c: v["station_distortion_deg_max"] for c, v in B["cases"].items() if "station_distortion_deg_max" in v}
        soft = {c: B["cases"][c]["work_J"] / A["cases"][c]["work_J"] - 1.0 for c in B["cases"] if c in A["cases"] and "work_J" in B["cases"][c] and "work_J" in A["cases"][c]}
        cb[k] = {"max_station_distortion_deg": max(dist.values()), "max_work_ratio_minus_1": max(soft.values()), "met": bool(max(dist.values()) <= 1e-6 and max(soft.values()) <= 1e-9),
                 "n_stations": B["station_info"]["n_stations"], "n_nodes_slaved": B["station_info"]["n_nodes_slaved"], "n_claim_conflicts": B["station_info"]["n_claim_conflicts"]}
    out["C-B"] = cb
    # C-BD: the unchanged BeamDyn tool on the 0R table reproduces the stored 0R t64 totals
    tot = st["bd_tip"]["bd"]["variants"]["full"]["total"]
    out["C-BD"] = {"max_abs": float(max(abs(tot[r] - st["bd64"]["bd"]["variants"]["full"]["total"][r]) for r in FR))}
    out["C-BD"]["met"] = out["C-BD"]["max_abs"] == 0.0
    # C-rep: the rerun of A (job 2) against the first job's A (same operator, same loads): bitwise up to round-off
    j1 = st.get("A_job1")
    if j1 is not None:
        d = {}
        for case in ("base", "t64_total", "t5f_torque", "t5f_bend", "t5f_shear"):
            for r in FR:
                d[f"{case}/slab/{r}"] = A["cases"][case]["slab"][r] - j1["cases"][case]["slab"][r]
        out["C-rep"] = {"max_abs_deg": float(max(abs(v) for v in d.values())), "met": bool(max(abs(v) for v in d.values()) <= 1e-9)}
    out["issued"] = bool(out["C-A1"]["met"] and all(v["met"] for v in ca2.values()))
    return out


def totals_table(sh: dict, st: dict) -> dict:
    """t64 totals: S, L of A and of each B against the stored BeamDyn 0R total, shares, classes per spacing, class per radius."""
    bd = st["bd64"]["bd"]["variants"]["full"]["total"]
    A = sh["A"]["cases"]["t64_total"]
    tab: dict = {}
    for r in FR:
        e = eps(FR_NUM[r])
        row = {"eps": e, "BD0R": bd[r], "S_A": A["slab"][r] - bd[r], "L_A": A["box"][r] - bd[r], "ring_A": A["ring"][r] - bd[r], "B": {}}
        cls_s, cls_l, over = {}, {}, {}
        for name, key in SPACINGS:
            Bc = sh[key]["cases"]["t64_total"]
            sB, lB = Bc["slab"][r] - bd[r], Bc["box"][r] - bd[r]
            row["B"][name] = {"S": sB, "L": lB, "ring": Bc["ring"][r] - bd[r], "q_S": recovered_share(row["S_A"], sB), "q_L": recovered_share(row["L_A"], lB), "class_S": class_of(row["S_A"], sB, e), "class_L": class_of(row["L_A"], lB, e),
                              "tip_flap_rel": (Bc["tip_flap"] - A["tip_flap"]) / A["tip_flap"], "tip_edge_rel": (Bc["tip_edge"] - A["tip_edge"]) / A["tip_edge"],
                              "overreach": bool(overreach(A["tip_flap"], Bc["tip_flap"]) or overreach(A["tip_edge"], Bc["tip_edge"]))}
            cls_s[name], cls_l[name], over[name] = row["B"][name]["class_S"], row["B"][name]["class_L"], row["B"][name]["overreach"]
        for tag, cls in (("S", cls_s), ("L", cls_l)):
            if cls["ALL"] == "INSIDE EPS":
                row[f"class_{tag}"] = ("INSIDE EPS", False)
            else:
                row[f"class_{tag}"] = radius_class({"ALL": cls["ALL"], "1m": cls["1m"]}, {"ALL": over["ALL"], "1m": over["1m"]})
        tab[r] = row
    return tab


def states_table(sh: dict, st: dict) -> dict:
    """T5f states, slab read: shell (A_t14 / A / B) against the stored BeamDyn 0R states (T96), gaps, f_cum, validity."""
    g0 = st["bd5f"]["bd"]
    out: dict = {}
    for r in FR:
        bd = {g: g0["groups"][g]["inc"][r] for g in STATES}
        rest_bend = g0["group_variants"]["no_shear_twist/bend"]["inc"][r]
        rest_shear = g0["group_variants"]["no_shear_twist/shear"]["inc"][r]
        row = {"BD0R": bd, "BD0R_no_K1626": {"bend": rest_bend, "shear": rest_shear}, "shell": {}}
        for name in ("A_t14", "A", "B_all", "B_1m", "B_4m"):
            cs = sh[name]["cases"]
            s = {g: cs[f"t5f_{g}"]["slab"][r] for g in STATES}
            pair_sh, pair_bd0, pair_bd = s["bend"] + s["shear"], rest_bend + rest_shear, bd["bend"] + bd["shear"]
            row["shell"][name] = {**s, "intro": cs["t5f_intro"]["slab"][r], "shear_web": cs["t5f_shear_web"]["slab"][r], "a": s["torque"] - bd["torque"], "b": s["bend"] - bd["bend"], "c": s["shear"] - bd["shear"],
                                  "pair_gap": pair_sh - pair_bd, "f_cum": f_cum(pair_sh, pair_bd0, pair_bd), "valid_split": valid_split(s["bend"], s["shear"]),
                                  "V1_minus_skin": cs["t5f_shear_web"]["slab"][r] - s["shear"]}
        out[r] = row
    return out


def tip_table(sh: dict, st: dict) -> dict:
    """The five T14 tip loads at 0.4 .. 0.7 R: shell A / B against BeamDyn 0R (full and K16 = K26 = 0): the shear-centre effect and the share the shell reproduces."""
    full, nok = st["bd_tip"]["bd"]["tip"], st["bd_nok"]["bd"]["tip"]
    out: dict = {}
    for t in TIPS:
        out[t] = {}
        for r in FR[:4]:
            row = {"BD0R": full[t]["inc"][r], "BD0R_noK": nok[t]["inc"][r], "beam_effect": full[t]["inc"][r] - nok[t]["inc"][r]}
            for name in ("A", "B_all", "B_1m", "B_4m"):
                v = sh[name]["cases"][f"tip_{t}"]["slab"][r]
                row[name] = v
                row[f"share_{name}"] = ratio_if_resolved(v - nok[t]["inc"][r], row["beam_effect"])
            out[t][r] = row
    return out


def mesh_effect(sh: dict) -> dict:
    """A (run mesh) minus A_t14 (T14 mesh): t64 totals and T5f states, slab and box."""
    a, b = sh["A"]["cases"], sh["A_t14"]["cases"]
    out = {"t64_total": {r: {"slab": a["t64_total"]["slab"][r] - b["t64_total"]["slab"][r], "box": a["t64_total"]["box"][r] - b["t64_total"]["box"][r]} for r in FR}}
    out["t64_total"]["tip_flap_rel"] = (a["t64_total"]["tip_flap"] - b["t64_total"]["tip_flap"]) / b["t64_total"]["tip_flap"]
    out["t5f_states"] = {g: {r: a[f"t5f_{g}"]["slab"][r] - b[f"t5f_{g}"]["slab"][r] for r in FR} for g in (*STATES, "intro")}
    return out


def distortion_table(sh: dict) -> dict:
    """Ring distortion (rms residual from the best rigid in-plane motion over the rms radius, degrees) of the strip ring nearest each radius, t64 total."""
    return {name: {r: sh[name]["cases"]["t64_total"]["distortion"][r]["deg"] for r in FR} for name in ("A_t14", "A", "B_all", "B_1m", "B_4m")}


def load_all() -> tuple[dict, dict]:
    sh = {k: jl(T98 / f"shell_{k}.json") for k in ("A_t14", "A", "B_all", "B_1m", "B_4m")}
    L5 = REPO / "logs/l5_twoway"
    st = {"t14": jl(L5 / "t14/run_n20.json"), "t83": jl(L5 / "t83/reads_n20.json"), "t96": jl(L5 / "t96/stage2.json"), "bd5f": jl(L5 / "t96/bd_r0_t5f.json"), "bd64": jl(L5 / "t96/bd_r0_t64.json"),
          "bd_tip": jl(T98 / "bd_r0_tip.json"), "bd_nok": jl(T98 / "bd_r0nok_tip.json")}
    if (T98 / "job1_shell_A.json").exists():
        st["A_job1"] = jl(T98 / "job1_shell_A.json")
    return sh, st


def predictions(res: dict) -> list[dict]:
    """README section 6: every prediction against the measurement, hit / miss; tier G priors at the end."""
    tot, stt, tips, dist, mesh = res["totals"], res["states"], res["tips"], res["distortion"], res["mesh_effect"]
    out: list[dict] = []

    def add(pid, text, measured, hit):
        out.append({"id": pid, "prediction": text, "measured": measured, "hit": bool(hit)})

    dense = ("ALL", "1m")
    add("P1", "S_B(0.6 R) inside +-0.0225 at ALL and 1 m", {sp: tot["0.6"]["B"][sp]["S"] for sp in dense}, all(abs(tot["0.6"]["B"][sp]["S"]) <= 0.0225 for sp in dense))
    add("P2", "L_B(0.6 R) inside +-0.0225 at ALL and 1 m", {sp: tot["0.6"]["B"][sp]["L"] for sp in dense}, all(abs(tot["0.6"]["B"][sp]["L"]) <= 0.0225 for sp in dense))
    bk = {"ALL": "B_all", "1m": "B_1m", "4m": "B_4m"}
    p3 = {sp: {r: {"pair_gap": stt[r]["shell"][bk[sp]]["pair_gap"], "f": stt[r]["shell"][bk[sp]]["f_cum"]} for r in ("0.4", "0.5", "0.6", "0.7")} for sp in dense}
    add("P3", "pair gap (b + c) inside +-0.0225 at 0.4 / 0.5 / 0.6 R and f_B >= 0.8 at 0.4 .. 0.7 R", p3,
        all(abs(p3[sp][r]["pair_gap"]) <= 0.0225 for sp in dense for r in ("0.4", "0.5", "0.6")) and all(p3[sp][r]["f"] >= 0.8 for sp in dense for r in ("0.4", "0.5", "0.6", "0.7")))
    p4 = {sp: {r: stt[r]["shell"][bk[sp]]["a"] - stt[r]["shell"]["A"]["a"] for r in ("0.4", "0.5", "0.6")} for sp in dense}
    add("P4", "|a_B - a_A| <= 0.02 deg at 0.4 .. 0.6 R", p4, all(abs(v) <= 0.02 for sp in dense for v in p4[sp].values()))
    p5 = {sp: {r: {"valid": stt[r]["shell"][bk[sp]]["valid_split"], "S": tot[r]["B"][sp]["S"], "L": tot[r]["B"][sp]["L"], "a": stt[r]["shell"][bk[sp]]["a"]} for r in ("0.8", "0.95")} for sp in dense}
    add("P5", "at 0.8 / 0.95 R: valid split, |S_B|, |L_B|, |a_B| inside eps(R)", p5,
        all(v["valid"] and abs(v["S"]) <= eps(float(r)) and abs(v["L"]) <= eps(float(r)) and abs(v["a"]) <= eps(float(r)) for sp in dense for r, v in p5[sp].items()))
    p6 = {sp: {r: {"flap": tot[r]["B"][sp]["tip_flap_rel"], "edge": tot[r]["B"][sp]["tip_edge_rel"]} for r in ("0.6",)} for sp, _ in SPACINGS}
    add("P6", "tip flap and tip edge move <= 1 % between A and B", p6, all(not tot["0.6"]["B"][sp]["overreach"] for sp in dense))
    d_a = dist["A"]["0.6"]
    add("P7", "premise: D_A(0.6 R) >= 0.16 deg (< 0.05 deg: the free section is already rigid)", {"D_A_0.6": d_a, "reading": "MET" if d_a >= 0.16 else ("CANNOT CARRY" if d_a < 0.05 else "BETWEEN")}, d_a >= 0.16)
    p8a = {r: stt[r]["shell"]["A"]["V1_minus_skin"] for r in ("0.4", "0.5", "0.6")}
    p8b = {sp: {r: stt[r]["shell"][bk[sp]]["V1_minus_skin"] for r in ("0.4", "0.5", "0.6")} for sp in dense}
    add("P8", "V1 (web realisation) minus skin realisation of the shear state: < 0.05 deg in A, < 0.02 deg in B, at 0.4 .. 0.6 R", {"A": p8a, **p8b}, all(abs(v) < 0.05 for v in p8a.values()) and all(abs(v) < 0.02 for sp in dense for v in p8b[sp].values()))
    p9a = {sp: {r: tips["Mz"][r][bk[sp]] - tips["Mz"][r]["A"] for r in ("0.4", "0.5", "0.6")} for sp in dense}
    p9b = {t: {sp: {r: tips[t][r][f"share_{bk[sp]}"] for r in ("0.4", "0.5", "0.6")} for sp in dense} for t in ("Fx", "Fy")}
    resolved = [v for t in p9b.values() for sp in t.values() for v in sp.values() if v is not None]
    add("P9", "tip Mz: |B - A| <= 0.02 deg at 0.4 .. 0.6 R; shear tips (Fx, Fy): shell reproduces >= 0.8 of the resolved beam effect", {"Mz_B_minus_A": p9a, "shares": p9b},
        all(abs(v) <= 0.02 for sp in dense for v in p9a[sp].values()) and bool(resolved) and all(v >= 0.8 for v in resolved))
    # tier G priors (README section 1, 6 and addendum 1)
    sb = {sp: tot["0.6"]["B"][sp]["S"] for sp in dense}
    add("G1", "prior: S_B(0.6 R) between +0.20 and +0.32", sb, all(0.20 <= v <= 0.32 for v in sb.values()))
    fb = {sp: stt["0.6"]["shell"][bk[sp]]["f_cum"] for sp in dense}
    add("G2", "prior: f_B(0.6 R) in 0.14 .. 0.35", fb, all(0.14 <= v <= 0.35 for v in fb.values()))
    add("G3", "prior: D_A(0.6 R) < 0.10 deg", d_a, d_a < 0.10)
    me = {r: {"slab": mesh["t64_total"][r]["slab"], "box": mesh["t64_total"][r]["box"]} for r in FR}
    add("G4", "prior (addendum 1): |A - A_t14| inside eps(R) on the t64 slab and box reads", me, all(abs(v) <= eps(FR_NUM[r]) for r in FR for v in me[r].values()))
    return out


def render_markdown(res: dict) -> str:
    """tables.md: the arithmetic of ``result.json`` as markdown (every number is from the job JSON and the stored products, none typed)."""
    f = lambda v, nd=4: "n/a" if v is None else f"{v:+.{nd}f}"  # noqa: E731
    out = ["# L5 T98 tables (generated by `tools/l5tw_t98_report.py` from `result.json`)\n"]
    c = res["controls"]
    out.append("## Controls\n")
    out.append(f"* G1 (FactoredSolver vs solve_static, A_t14): {c['G1_rel']}; C-A1 (A_t14 vs the stored T14 N20 shell values, {c['C-A1']['n']} values): n over tolerance {c['C-A1']['n_over']}, worst excess {c['C-A1']['max_excess']:.2e} of the tolerance ({c['C-A1']['worst_key']}) -> met {c['C-A1']['met']}")
    for k, v in c["C-A2"].items():
        out.append(f"* C-A2 ({k}, read machinery on the stored coupled mean U): per-strip max |diff| box {v['per_strip_max_abs_deg']['box']:.1e}, ring {v['per_strip_max_abs_deg']['ring']:.1e}; stations dS / dL against T96: "
                   + ", ".join(f"{r}: {x['dS']:+.5f} / {x['dL']:+.5f}" for r, x in v["stations"].items()) + f" -> met {v['met']}")
    for k, v in c["C-A3"].items():
        out.append(f"* C-A3 ({k}, static t64 solve minus the coupled mean U, slab): " + ", ".join(f"{r}: {x:+.4f}" for r, x in v["slab_diff"].items()) + f"; tip flap rel {v['tip_flap_rel']:+.1e} -> met {v['met']}")
    for k, v in c["C-B"].items():
        out.append(f"* C-B ({k}): stations {v['n_stations']}, slaved nodes {v['n_nodes_slaved']}, claim conflicts {v['n_claim_conflicts']}, max station distortion {v['max_station_distortion_deg']:.1e} deg, max (W_B / W_A - 1) {v['max_work_ratio_minus_1']:+.4f} -> met {v['met']}")
    out.append(f"* C-BD (unchanged BeamDyn tool on 0R vs the stored 0R t64 totals): max |diff| {c['C-BD']['max_abs']} -> met {c['C-BD']['met']}; C-rep (A job 2 vs A job 1): {c.get('C-rep')}")
    out.append(f"* class issued under the pre-set (C-A1 and C-A2 both met): **{c['issued']}**\n")
    out.append("## t64 production loads, total twist, shell - BeamDyn(0R) [deg] (README section 5; S = slab, L = box_skin)\n")
    out.append("| r/R | eps | S_A | L_A | spacing | S_B | L_B | q_S | q_L | class S | class L | tip flap B/A-1 | tip edge B/A-1 | overreach |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r, row in res["totals"].items():
        for sp, b in row["B"].items():
            out.append(f"| {r} | {row['eps']} | {f(row['S_A'])} | {f(row['L_A'])} | {sp} | {f(b['S'])} | {f(b['L'])} | {b['q_S']:+.2f} | {b['q_L']:+.2f} | {b['class_S']} | {b['class_L']} | {100 * b['tip_flap_rel']:+.2f} % | {100 * b['tip_edge_rel']:+.2f} % | {b['overreach']} |")
    out.append("\nClass at the radius (README section 7, strict): " + "; ".join(f"{r}: S {v['class_S'][0]}, L {v['class_L'][0]}" for r, v in res["totals"].items()) + "\n")
    out.append("## T5f states, slab read, shell - BeamDyn(0R) [deg]\n")
    out.append("| r/R | config | torque | bend | shear | a | b | c | pair b+c | f | valid split | V1 - skin |\n|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r, row in res["states"].items():
        bd = row["BD0R"]
        out.append(f"| {r} | BD0R | {f(bd['torque'])} | {f(bd['bend'])} | {f(bd['shear'])} | | | | | | | |")
        for n, s in row["shell"].items():
            out.append(f"| {r} | {n} | {f(s['torque'])} | {f(s['bend'])} | {f(s['shear'])} | {f(s['a'])} | {f(s['b'])} | {f(s['c'])} | {f(s['pair_gap'])} | {s['f_cum']:.3f} | {s['valid_split']} | {f(s['V1_minus_skin'])} |")
    out.append("\n## Ring distortion (rms residual from the best rigid body motion over the rms radius, equivalent degrees), t64 total\n")
    out.append("| config | " + " | ".join(FR) + " |\n|---|" + "---|" * len(FR))
    for k, v in res["distortion"].items():
        out.append(f"| {k} | " + " | ".join(f"{v[r]:.3f}" for r in FR) + " |")
    out.append("\n## Mesh effect A (run mesh) - A_t14 (T14 mesh), t64 total [deg]\n")
    out.append("| r/R | " + " | ".join(FR) + " |\n|---|" + "---|" * len(FR))
    me = res["mesh_effect"]["t64_total"]
    out.append("| slab | " + " | ".join(f"{me[r]['slab']:+.4f}" for r in FR) + " |")
    out.append("| box | " + " | ".join(f"{me[r]['box']:+.4f}" for r in FR) + " |")
    out.append("\n## Tip loads at z = 100 m (T14), load-induced twist [deg]; beam effect = BD0R full - BD0R with K16 = K26 = 0\n")
    out.append("| load | r/R | BD0R | BD0R noK | beam effect | A | B_all | B_1m | B_4m |\n|---|---|---|---|---|---|---|---|---|")
    for t, v in res["tips"].items():
        for r, row in v.items():
            out.append(f"| {t} | {r} | {f(row['BD0R'])} | {f(row['BD0R_noK'])} | {f(row['beam_effect'])} | {f(row['A'])} | {f(row['B_all'])} | {f(row['B_1m'])} | {f(row['B_4m'])} |")
    out.append("\n## Predictions (README section 6; G = my own prior)\n")
    out.append("| id | prediction | hit |\n|---|---|---|")
    for p in res["predictions"]:
        out.append(f"| {p['id']} | {p['prediction']} | {'HIT' if p['hit'] else 'MISS'} |")
    return "\n".join(out) + "\n"


def main(argv=None) -> int:
    sh, st = load_all()
    res = {"controls": controls(sh, st), "totals": totals_table(sh, st), "states": states_table(sh, st), "tips": tip_table(sh, st), "mesh_effect": mesh_effect(sh), "distortion": distortion_table(sh)}
    res["predictions"] = predictions(res)
    tot = res["totals"]
    res["shares"] = {r: {sp: {"q_S": tot[r]["B"][sp]["q_S"], "q_L": tot[r]["B"][sp]["q_L"]} for sp, _ in SPACINGS} for r in ("0.6", "0.8", "0.95")}
    (T98 / "result.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    (T98 / "tables.md").write_text(render_markdown(res))
    print(json.dumps({"issued": res["controls"]["issued"], "classes_S": {r: tot[r]["class_S"] for r in FR}, "classes_L": {r: tot[r]["class_L"] for r in FR}}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
