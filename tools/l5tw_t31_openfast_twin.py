"""L5 two-way T31 (S12), second part: OpenFAST rigid-structure twins whose AeroDyn blade carries the F4 deformed shape (T4 recipe), against our BEM on the identical geometry.

    scripts/aeroenv.sh python tools/l5tw_t31_openfast_twin.py decks              # write $SCRATCH/l5_twoway/t31/<case>/
    scripts/aeroenv.sh python tools/l5tw_t31_openfast_twin.py run <case> [...]   # OpenFAST, ~2 min each (T4 ran them on the login node)
    scripts/aeroenv.sh python tools/l5tw_t31_openfast_twin.py means              # r0 control + rotor means -> logs/l5_twoway/t31/twin_means.json
    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> PYTHONPATH=<snap>/src:$PWD python tools/l5tw_t31_openfast_twin.py compare         # -> twin_compare.json (BEM only, ~2 min)
    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> PYTHONPATH=<snap>/src:$PWD python tools/l5tw_t31_openfast_twin.py strips <case> [...]  # -> twin_strips.json (BEM only, ~40 s;
                                                                                                                                       # list every case: the file holds only the cases of the last call)

Cases (all: L3 rigid deck = BeamDyn stiffness x1e3, UA_Mod 3, 60 s, last revolution; AeroDyn15.dat is the T5d flexible-run file, identical to the L3 one except the extra outputs):
 r0 null control; r1 flap + radius + AeroDyn twist (Theta - BlTwist of the L3 flexible run); r2 as r1 with the twist change from BeamDyn RDzr (T30 mapping); r3 r1 + edge;
 r4 r1 + edge sign flipped; singles: flap, twist (AeroDyn), radius; r8 flap + AeroDyn twist without radius.
Geometry carried: AeroDyn blade file ``BlSpn += axial``, ``BlCrvAC += flap``, ``BlSwpAC += edge``, ``BlCrvAng`` from the slope of the new polyline (incremental, so a zero shape returns the file),
``BlTwist += twist change`` (deg, the sense of ``Theta``); BeamDyn key points ``kp_xr += flap``, ``kp_yr += edge``, ``kp_zr += axial`` (same interpolants).  Profiles: the F4 field of T30
(BeamDyn nodes at their quadrature arc -> blade z, PCHIP), radius = ``inextensible_axial`` with prebend, flap and edge, as ``l5tw_t30_delta_split.beam_field``.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from unittest import mock

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t4_run as T4  # noqa: E402
import l5tw_t4_shape as S  # noqa: E402

SCRATCH = Path(os.environ.get("SCRATCH", ""))
OFD = SCRATCH / "l5_twoway"
RIGID = OFD / "t3/rigid"  # the L3 rigid deck
COMMON = OFD / "t3/common"
AD_FLEX_DECK = OFD / "t5d/of_flex/AeroDyn15.dat"  # same settings as the L3 deck + Mm, Cl, Cd, Cm, Theta, Phi, Curve outputs
OF_FLEX = OFD / "t5d/of_flex/run.out"
RUNDIR = OFD / "t31"
OUT = REPO / "logs/l5_twoway/t31"
OPENFAST = T4.OPENFAST
T_REV, TMAX = T4.T_REV, T4.TMAX
CASES = {  # name: (flap, radius, twist source, edge sign)
    "r0": (0, 0, None, 0), "r1": (1, 1, "ad", 0), "r2": (1, 1, "rdzr", 0), "r3": (1, 1, "ad", 1), "r4": (1, 1, "ad", -1),
    "s_flap": (1, 0, None, 0), "s_twist": (0, 0, "ad", 0), "s_radius": (0, 1, None, 0), "r8": (1, 0, "ad", 0),
}


def field():
    """Profiles of F4 at the 50 AeroDyn nodes: ``z, flap, edge, axial, twist_ad_deg, twist_rdzr_deg`` (BEM / Theta sense, deg)."""
    import l5tw_t5d_defs as D

    of = D.of_means(OF_FLEX)
    z = np.array(of["ad"]["BlSpn"])
    zq = np.array(of["z_qp"])
    flap = S.shape_at(zq, of["bd"]["flap"], z)
    edge = S.shape_at(zq, of["bd"]["edge"], z)
    pre = np.array(of["ad"]["BlCrvAC"])
    ax = S.inextensible_axial(z, pre, flap, edge)
    tw_ad = np.array(of["ad"]["Theta"]) - np.array(of["ad"]["BlTwist"])
    tw_rd = -S.shape_at(zq, of["bd"]["rdzr_deg"], z)  # BEM sense = -mesh sense (T30: twist = ref + radians(-RDzr))
    return {"z": z, "flap": flap, "edge": edge, "axial": ax, "tw_ad": tw_ad, "tw_rd": tw_rd, "zq": zq, "of": of}


def ad_blade_text(src: str, f: dict, flap, radius, twist, edge_sgn) -> tuple[str, dict]:
    lines = src.splitlines()
    i0 = next(k for k, ln in enumerate(lines) if ln.strip().startswith("BlSpn")) + 2
    n = int(next(ln for ln in lines if "NumBlNds" in ln).split()[0])
    rows = [lines[i0 + k].split() for k in range(n)]
    z0, crv0, swp0, ang0, tw0 = (np.array([float(r[c]) for r in rows]) for c in range(5))
    if not np.allclose(z0, f["z"], atol=1e-9):
        raise RuntimeError("AeroDyn blade nodes differ from the field nodes")
    fl = f["flap"] * flap
    ed = f["edge"] * edge_sgn
    ax = f["axial"] * radius
    z1 = z0 + ax
    crv1 = crv0 + fl
    swp1 = swp0 + ed
    # incremental slope: tan(ang_new) = tan(ang_old) + [d crv_new / d z_new - d crv_old / d z_old]  (a zero shape returns the file exactly)
    slope = np.tan(np.radians(ang0)) + np.gradient(crv1, z1) - np.gradient(crv0, z0)
    ang1 = np.degrees(np.arctan(slope))
    tw1 = tw0 + (0.0 if twist is None else f["tw_ad" if twist == "ad" else "tw_rd"])
    for k in range(n):
        r = rows[k]
        r[0], r[1], r[2], r[3], r[4] = (f"{v[k]:.15e}" for v in (z1, crv1, swp1, ang1, tw1))
        lines[i0 + k] = " " + "  ".join(r)
    return "\n".join(lines) + "\n", {"tip_z": z1[-1], "tip_crv": crv1[-1], "tip_swp": swp1[-1], "tip_ang": ang1[-1], "tip_tw": tw1[-1]}


def bd_main_text(src: str, f: dict, flap, radius, edge_sgn) -> str:
    kp, i0, lines = T4.kp_rows(src)
    zk = kp[:, 2]

    def at(v):
        return S.shape_at(f["z"], v, zk)

    xr = kp[:, 0] + flap * at(f["flap"])
    yr = kp[:, 1] + edge_sgn * at(f["edge"])
    zr = kp[:, 2] + radius * at(f["axial"])
    for k in range(len(kp)):
        lines[i0 + k] = f"\t {xr[k]:.9e} \t {yr[k]:.9e} \t {zr[k]:.9e} \t {kp[k, 3]:.9e} "
    return "\n".join(lines) + "\n"


def cmd_decks(_a) -> int:
    f = field()
    for name, (flap, radius, twist, esg) in CASES.items():
        d = RUNDIR / name
        d.mkdir(parents=True, exist_ok=True)
        txt, info = ad_blade_text((COMMON / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text(), f, flap, radius, twist, esg)
        (d / "IEA-15-240-RWT_AeroDyn15_blade.dat").write_text(txt)
        (d / "BeamDyn.dat").write_text(bd_main_text((RIGID / "BeamDyn.dat").read_text(), f, flap, radius, esg))
        for fn, src in (("IEA-15-240-RWT_BeamDyn_blade.dat", RIGID), ("ElastoDyn.dat", RIGID), ("AeroDyn15.dat", None), ("run.fst", RIGID)):
            t = (AD_FLEX_DECK if src is None else src / fn).read_text().replace("../common/", f"{COMMON}/")
            if fn == "AeroDyn15.dat":
                t = t.replace(f"{COMMON}/IEA-15-240-RWT_AeroDyn15_blade.dat", "IEA-15-240-RWT_AeroDyn15_blade.dat")
            if fn == "run.fst":
                t = re.sub(r'"ES10\.3E2"(\s+OutFmt)', r'"ES14.6E3"\1', t)
            (d / fn).write_text(t)
        print(name, {k: round(float(v), 4) for k, v in info.items()})
    return 0


def cmd_run(a) -> int:
    for case in a.cases:
        d = RUNDIR / case
        subprocess.run(["bash", "-c", f"ulimit -t 1800; nice {OPENFAST} run.fst > run.log 2>&1"], cwd=d, check=False)
        tail = (d / "run.log").read_text().strip().splitlines()[-3:] if (d / "run.log").exists() else ["no log"]
        print(case, " | ".join(t.strip() for t in tail))
    return 0


CH = ("RtAeroFxh", "RtAeroMxh", "RtAeroPwr", "RotThrust", "RotTorq", "RotPwr")


def rotor_means(path: Path) -> dict:
    names, d = S.read_fast_out(path)
    ix = {k: i for i, k in enumerate(names)}
    out = {}
    for ch in CH:
        m, sd, n = S.window_mean(d[:, 0], d[:, ix[ch]], TMAX, T_REV)
        out[ch] = {"mean": m, "std": sd, "n": n}
    return out


def cmd_means(_a) -> int:
    res = {"stock_rigid_L3": rotor_means(RIGID / "run.out"), "flex_L3_t5d": rotor_means(OF_FLEX)}
    for c in CASES:
        p = RUNDIR / c / "run.out"
        if p.exists():
            res[c] = rotor_means(p)
    ref = res["stock_rigid_L3"]
    if "r0" in res:
        res["r0_vs_stock_rigid_pct"] = {ch: 100.0 * (res["r0"][ch]["mean"] / ref[ch]["mean"] - 1.0) for ch in CH}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "twin_means.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: res[k] for k in res if k.endswith("pct")}, indent=1))
    for k, v in res.items():
        if not k.endswith("pct"):
            print(f"{k:16s} thrust {v['RtAeroFxh']['mean'] / 1e6:.6f} MN  torque {v['RtAeroMxh']['mean'] / 1e6:.6f} MN m  power {v['RtAeroPwr']['mean'] / 1e6:.6f} MW")
    return 0


def pct(x, ref):
    return 100.0 * (x / ref - 1.0)


def ours_geometries(su, f4, rigid, f) -> dict:
    """Case -> ``(prebend, r_def, twist, presweep)`` on our 53 strips: the identical geometry of each twin (T30 field; AeroDyn twist = tw_ref + Theta - BlTwist)."""
    zs = su.z
    tw_ad = su.tw_ref + np.radians(np.interp(zs, f["z"], f["tw_ad"]))
    pb, r, tw_rd = f4
    edge = S.shape_at(f["zq"], f["of"]["bd"]["edge"], zs)
    pre, r0, tw0 = rigid
    return {"r1": (pb, r, tw_ad, None), "r2": (pb, r, tw_rd, None), "r3": (pb, r, tw_ad, edge), "r4": (pb, r, tw_ad, -edge), "s_flap": (pb, r0, tw0, None),
            "s_twist": (pre, r0, tw_ad, None), "s_radius": (pre, r, tw0, None), "r8": (pb, r0, tw_ad, None), "r0": (pre, r0, tw0, None)}


def cmd_compare(a) -> int:
    import l5tw_t31_aero_term as M

    T30, su = M.setup(a.snap)
    rec, _t30 = M.rigid_record()
    of, rigid, f4 = M.fields(T30, su)
    f = field()
    mk = ours_geometries(su, f4, rigid, f)
    ours = {}
    for c, (p_, r_, t_, sw) in mk.items():
        ours[c] = su.T4.evaluate(su.T4.with_prebend(su.ba, p_), su.ba, su.kw, su.v, su.rpm, su.pitch, r_def=r_, twist_def=t_, presweep=sw)
    mean = json.loads((OUT / "twin_means.json").read_text())
    key = {"thrust": "RtAeroFxh", "torque": "RtAeroMxh", "power": "RtAeroPwr"}
    rig_ad = {q: mean["r0"][key[q]]["mean"] for q in key}
    rig_o = su.rigid()
    scale = {"thrust": rig_o["thrust"] / 1e6, "torque": rig_o["torque"] / 1e6, "power": rig_o["power"] / 1e6}  # pp -> MN, MN m, MW
    rows = {}
    for c in ours:
        if c == "r0" or c not in mean:
            continue
        d_o = {q: pct(ours[c][q], rig_o[q]) for q in key}
        d_a = {q: pct(mean[c][key[q]]["mean"], rig_ad[q]) for q in key}
        rows[c] = {"ours_delta_pct": d_o, "AeroDyn_delta_pct": d_a, "ours_minus_AD_pp": {q: d_o[q] - d_a[q] for q in key},
                   "ours_minus_AD_units": {q: (d_o[q] - d_a[q]) * scale[q] / 100.0 for q in key}}
    flex = {q: pct(mean["flex_L3_t5d"][key[q]]["mean"], rig_ad[q]) for q in key}
    out = {"rows": rows, "AD_flex_L3_delta_pct": flex, "AD_rigid_abs": rig_ad, "ours_rigid_abs": rig_o, "units": {"thrust": "MN", "torque": "MN m", "power": "MW"},
           "pp_to_unit_factor": {q: scale[q] / 100.0 for q in key}}
    out["r1_minus_flex_pp"] = {q: pct(mean["r1"][key[q]]["mean"], rig_ad[q]) - flex[q] for q in key} if "r1" in mean else None
    if all(c in mean for c in ("r1", "r3", "r4")):
        out["edge_AD_pp"] = {c: {q: rows[c]["AeroDyn_delta_pct"][q] - rows["r1"]["AeroDyn_delta_pct"][q] for q in key} for c in ("r3", "r4")}
        out["edge_ours_pp"] = {c: {q: rows[c]["ours_delta_pct"][q] - rows["r1"]["ours_delta_pct"][q] for q in key} for c in ("r3", "r4")}
    (OUT / "twin_compare.json").write_text(json.dumps(out, indent=1) + "\n")
    for c, v in rows.items():
        print(f"{c:9s} ours {v['ours_delta_pct']['thrust']:+8.3f} {v['ours_delta_pct']['power']:+8.3f} | AD {v['AeroDyn_delta_pct']['thrust']:+8.3f} {v['AeroDyn_delta_pct']['power']:+8.3f}"
              f" | ours-AD {v['ours_minus_AD_pp']['thrust']:+7.3f} {v['ours_minus_AD_pp']['power']:+7.3f}")
    print("flex L3:", flex, "r1 - flex:", out["r1_minus_flex_pp"])
    return 0


def ad_case(M, case: str) -> dict:
    """AeroDyn node means of a twin run with the weights of ITS blade file (``ad_weights`` reads the module-level blade path)."""
    M.AD_BLADE = RUNDIR / case / "IEA-15-240-RWT_AeroDyn15_blade.dat"
    ad = M.ad_nodes(RUNDIR / case / "run.out")
    ad["w"], ad["cone"] = M.ad_weights(ad, -4.0)
    return ad


def ours_strips(M, su, geom) -> dict:
    """``M.our_strips`` on a twin geometry; its solver rebuild has no presweep, so the edge case sets it the way ``T4.evaluate`` does."""
    pb, r, tw, sw = geom
    if sw is None:
        return M.our_strips(su, pb, r, tw)
    build = M.build_solver

    def with_sweep(su_, pb_, r_, tw_):
        sol = build(su_, pb_, r_, tw_)
        sol.rotor.presweep = np.asarray(sw, float).copy()
        sol.rotor.presweepTip = float(sw[-1])
        return sol

    with mock.patch.object(M, "build_solver", with_sweep):
        return M.our_strips(su, pb, r, tw)


def cmd_strips(a) -> int:
    """Per span region and per strip quantity: ours (identical geometry) against the AeroDyn twin, flexible-minus-rigid style (case minus r0), pp of each code's own rigid."""
    import l5tw_t31_aero_term as M

    T30, su = M.setup(a.snap)
    of, rigid, f4 = M.fields(T30, su)
    f = field()
    mk = ours_geometries(su, f4, rigid, f)
    hub = float(su.ba.hub_radius)
    R = hub + float(su.z[-1])
    m50 = np.array([int(np.argmin(np.abs(su.z - z))) for z in f["z"]])
    rr_o, rr_a = (su.z + hub) / R, (f["z"] + hub) / R
    A0 = ad_case(M, "r0")
    O0 = M.our_strips(su, *rigid)
    T0o, T0a = float(np.sum(O0["wT"] * O0["Np"])), 3.0 * float(np.sum(A0["w"] * np.cos(np.radians(A0["cone"])) * A0["Fx"]))
    Q0o = float(np.sum(O0["wQ"] * O0["Tp"]))
    Q0a = 3.0 * float(np.sum(A0["w"] * A0["Fy"] * O0["z_az"][m50]))
    doc = {"closure_r0": {"AD_thrust_node_sum_vs_RtAeroFxh": T0a / A0["rotor"]["thrust"] - 1.0, "AD_torque_node_sum_vs_RtAeroMxh": Q0a / A0["rotor"]["torque"] - 1.0}, "cases": {}}
    for c in a.cases:
        O = ours_strips(M, su, mk[c])
        A = ad_case(M, c)
        dTo = O["wT"] * O["Np"] - O0["wT"] * O0["Np"]
        dTa = 3.0 * A["w"] * np.cos(np.radians(A["cone"])) * A["Fx"] - 3.0 * A0["w"] * np.cos(np.radians(A0["cone"])) * A0["Fx"]
        dQo = O["wQ"] * O["Tp"] - O0["wQ"] * O0["Tp"]
        dQa = 3.0 * (A["w"] * A["Fy"] * O["z_az"][m50] - A0["w"] * A0["Fy"] * O0["z_az"][m50])
        Ta = 3.0 * float(np.sum(A["w"] * np.cos(np.radians(A["cone"])) * A["Fx"]))
        Qa = 3.0 * float(np.sum(A["w"] * A["Fy"] * O["z_az"][m50]))
        reg = []
        for lo, hi in M.REGIONS:
            mo = (rr_o >= lo) & (rr_o < hi + (1e-9 if hi == 1.0 else 0.0))
            ma = (rr_a >= lo) & (rr_a < hi + (1e-9 if hi == 1.0 else 0.0))
            reg.append({"r_over_R": [lo, hi], "thrust_ours_pp": 100 * dTo[mo].sum() / T0o, "thrust_AD_pp": 100 * dTa[ma].sum() / T0a, "torque_ours_pp": 100 * dQo[mo].sum() / Q0o,
                        "torque_AD_pp": 100 * dQa[ma].sum() / Q0a})
        for r_ in reg:
            r_["thrust_diff_pp"] = r_["thrust_ours_pp"] - r_["thrust_AD_pp"]
            r_["torque_diff_pp"] = r_["torque_ours_pp"] - r_["torque_AD_pp"]
        loc = {}
        for qo, qa in (("alpha", "Alpha"), ("W", "Vrel"), ("a", "AxInd"), ("ap", "TnInd"), ("Np", "Fx"), ("Tp", "Fy")):
            loc[qo] = {"ours": (O[qo][m50] - O0[qo][m50]).tolist(), "AD": (A[qa] - A0[qa]).tolist()}
        # O["cone_deg"] is at the deck sign (``M.deck_sign_geometry``, since T45), the sign of AeroDyn's ``precone + Curve``: the difference below compares like with like
        loc["cone_deg"] = {"ours": (O["cone_deg"][m50] - O0["cone_deg"][m50]).tolist(), "AD": (A["cone"] - A0["cone"]).tolist()}
        doc["cases"][c] = {"closure": {"AD_thrust_node_sum_vs_RtAeroFxh": Ta / A["rotor"]["thrust"] - 1.0, "AD_torque_node_sum_vs_RtAeroMxh": Qa / A["rotor"]["torque"] - 1.0},
                           "quadrature_vs_ccblade": {"thrust": O["T_quad"] / O["T_ccblade"] - 1.0, "torque": O["Q_quad"] / O["Q_ccblade"] - 1.0}, "regions": reg, "sum_thrust_diff_pp": sum(x["thrust_diff_pp"] for x in reg), "sum_torque_diff_pp": sum(x["torque_diff_pp"] for x in reg), "local": loc}
        print(c, "closure", {k: round(v, 5) for k, v in doc["cases"][c]["closure"].items()}, "| regions thrust diff", [round(float(x["thrust_diff_pp"]), 3) for x in reg],
              "sum", round(doc["cases"][c]["sum_thrust_diff_pp"], 3), "| torque diff", [round(float(x["torque_diff_pp"]), 3) for x in reg], "sum", round(doc["cases"][c]["sum_torque_diff_pp"], 3))
    doc["rr_nodes"] = rr_a.tolist()
    doc["ours_vs_AD_rigid_node_sum"] = {"thrust_ours_MN": T0o / 1e6, "thrust_AD_MN": T0a / 1e6}
    (OUT / "twin_strips.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(doc["closure_r0"])
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("decks")
    r = sp.add_parser("run")
    r.add_argument("cases", nargs="+", choices=sorted(CASES))
    sp.add_parser("means")
    st = sp.add_parser("strips")
    st.add_argument("cases", nargs="+", choices=sorted(CASES))
    st.add_argument("--snap", type=Path, default=SCRATCH / "tmp/l5_t22/snap")
    c = sp.add_parser("compare")
    c.add_argument("--snap", type=Path, default=SCRATCH / "tmp/l5_t22/snap")
    a = ap.parse_args(argv)
    return {"decks": cmd_decks, "run": cmd_run, "means": cmd_means, "compare": cmd_compare, "strips": cmd_strips}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
