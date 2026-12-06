"""L5 two-way T5d (verdict, torque delta): our production BEM evaluated on the deformed field of OpenFAST and of our T5 run, channel by channel.

    scripts/aeroenv.sh python tools/l5tw_t5d_delta.py --means $SCRATCH/l5_twoway/t5d/n20_means.npz \
        --of-run $SCRATCH/l5_twoway/t5d/of_flex/run.out --out logs/l5_twoway/t5d/delta

The flexible-minus-rigid delta is the thesis quantity.  It is produced by (i) the deformed FIELD the aerodynamics sees (twist, radius, flap channel) and (ii) the
aerodynamic model that turns the field into loads.  Evaluating ONE aerodynamic model (our production BEM, ``tools/l5tw_t4_run.evaluate``, 36 azimuths, the
``cases/l5_oneway_rated`` block) on the two fields separates (i) from (ii): ``BEM(OpenFAST field) - BEM(our field)`` is the field (structure) share of the delta gap,
``AeroDyn - BEM(OpenFAST field)`` the aerodynamic-model share, ``BEM(our field) - our two-way`` the closure of a static evaluation on the mean field.  Channels
(``twist``, ``radius``, ``flap``) are swapped one at a time from our field to the OpenFAST field.  Fields: OpenFAST = B1N###_TDxr/TDyr/RDzr means of the last revolution
(twist = RDzr, radius = inextensible axis shortening, flap channel = prebend + TDxr), ours = the mean strip csv of the last revolution (twist_def, deformed radius of the
production path) and the rigid-slab flap profile of the mean field.  Nothing here changes a band.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t4_run as T4  # noqa: E402
import l5tw_t4_shape as S  # noqa: E402
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t5d_defs as D  # noqa: E402

T5_REPORT = REPO / "logs/l5_twoway/t5/report.json"
T5_RIGID = REPO / "logs/l5_twoway/t5/rigid_N20.json"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--means", type=Path, required=True)
    ap.add_argument("--of-run", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cross-bd", type=Path, default=None, help="cross_bd.json: also evaluate the BeamDyn static fields")
    a = ap.parse_args(argv)

    mz = np.load(a.means)
    X, U, strips, cols = mz["X"], mz["U"], mz["strips"], list(mz["strip_cols"])
    sc = {k: strips[:, i] for i, k in enumerate(cols)}
    support = np.linalg.norm(U, axis=1) > 0.0
    of = D.of_means(a.of_run)
    kp = np.array(of["kp"])
    rig = json.loads(T5_RIGID.read_text())
    rep = json.loads(T5_REPORT.read_text())

    ba, kw, v, rpm, pitch = T4.production_bem()
    z = ba.r - ba.hub_radius
    pre = np.array([s.prebend for s in ba.stations])
    tw_ref = np.array([s.twist for s in ba.stations])
    if len(z) != len(rig["r_m"]) or np.abs(ba.r - np.array(rig["r_m"])).max() > 1e-6:
        raise RuntimeError("BEM strips differ from the T5 strip record")

    # fields -------------------------------------------------------------------------------------------------------
    zq = np.array(of["z_qp"])
    flap_of = S.shape_at(zq, of["bd"]["flap"], z)
    edge_of = S.shape_at(zq, of["bd"]["edge"], z)
    r_of = ba.r + S.inextensible_axial(z, pre, flap_of, edge_of)
    twist_of = tw_ref + np.radians(-1.0 * S.shape_at(zq, of["bd"]["rdzr_deg"], z))
    pr = D.ours_profiles(X[support], U[support], kp)
    flap_ours = S.shape_at(pr["z"], pr["flap"], z)
    r_ours = sc["r[m]"]
    twist_ours = np.radians(sc["twist[deg]"])

    def run(name, f_flap, f_r, f_tw):
        ba_c = T4.with_prebend(ba, S.compose_shape(pre, f_flap))
        out = T4.evaluate(ba_c, ba, kw, v, rpm, pitch, r_def=f_r, twist_def=f_tw)
        print(f"{name:34s} T {out['thrust'] / 1e3:9.2f} kN  Q {out['torque'] / 1e3:9.2f} kNm  P {out['power'] / 1e6:8.4f} MW", flush=True)
        return out

    cases = {"rigid": T4.evaluate(ba, ba, kw, v, rpm, pitch)}
    rigid = cases["rigid"]
    cases["bem_of_field"] = run("BEM on the OpenFAST field", **{"f_flap": flap_of, "f_r": r_of, "f_tw": twist_of})
    cases["bem_our_field"] = run("BEM on our mean field", f_flap=flap_ours, f_r=r_ours, f_tw=twist_ours)
    for ch in ("twist", "radius", "flap"):
        f = {"flap": flap_ours, "r": r_ours, "tw": twist_ours}
        if ch == "twist":
            f["tw"] = twist_of
        elif ch == "radius":
            f["r"] = r_of
        else:
            f["flap"] = flap_of
        cases[f"our_field_with_of_{ch}"] = run(f"our field, OpenFAST {ch}", f_flap=f["flap"], f_r=f["r"], f_tw=f["tw"])
    # and the reverse: OpenFAST field with ours, one channel at a time
    for ch in ("twist", "radius", "flap"):
        f = {"flap": flap_of, "r": r_of, "tw": twist_of}
        if ch == "twist":
            f["tw"] = twist_ours
        elif ch == "radius":
            f["r"] = r_ours
        else:
            f["flap"] = flap_ours
        cases[f"of_field_with_our_{ch}"] = run(f"OpenFAST field, our {ch}", f_flap=f["flap"], f_r=f["r"], f_tw=f["tw"])


    # static BeamDyn fields of the cross-application (nodes of the BeamDyn run): BEM on each, one aerodynamic model.  The static SHELL fields are NOT evaluated: their twist is
    # the rigid-slab read, not the production skin-weight read our BEM is fed (they differ by up to 0.6 deg at 0.95 R), so the number would not be our BEM's input.
    def field_case(name, prof):
        zp = np.array(prof["z"])
        fl = S.shape_at(zp, prof["flap"], z)
        ed = S.shape_at(zp, prof["edge"], z)
        tw = tw_ref + np.radians(-1.0 * S.shape_at(zp, prof["twist_deg"], z))
        cases[name] = run(name, fl, ba.r + S.inextensible_axial(z, pre, fl, ed), tw)

    if a.cross_bd is not None and a.cross_bd.exists():
        bdj = json.loads(a.cross_bd.read_text())["bd"]
        for key in ("up4_ad_nl", "up4_ours_nl", "up4_ours_lin", "up0_ours_nl"):
            if key in bdj:
                field_case(f"static_bd_{key}", bdj[key]["profile"])

    delta = {k: C.rel_dict(v_, rigid) for k, v_ in cases.items() if k != "rigid"}
    base = delta["bem_our_field"]
    swaps = C.channel_swap_effects(base, {k: v_ for k, v_ in delta.items() if k.startswith("our_field_with_of_")})
    reverse = C.channel_swap_effects(delta["bem_of_field"], {k: v_ for k, v_ in delta.items() if k.startswith("of_field_with_our_")})
    tab = json.loads((REPO / "logs/l5_twoway/t3/means.json").read_text())["table"]
    of_delta = {k: C.pct(tab["sonata_flex"][k], tab["sonata_rigid"][k]) for k in ("power_MW", "thrust_MN", "torque_MNm")}
    ours = {k: C.pct(rep["runs"]["n20"][k], {"power_MW": rig["power_W"] * 1e-6, "thrust_MN": rig["thrust_N"] * 1e-6, "torque_MNm": rig["torque_Nm"] * 1e-6}[k])
            for k in ("power_MW", "thrust_MN", "torque_MNm")}

    ch_names = ("structure (our shell field -> BeamDyn straight, our loads)", "cone (BeamDyn straight -> coned)", "load (our -> AeroDyn mean loads, BeamDyn coned)",
                "reference closure (BeamDyn static -> OpenFAST coupled field)", "aero model (BEM -> AeroDyn)")
    chains = {}
    if all(f"static_bd_{k}" in delta for k in ("up0_ours_nl", "up4_ours_nl", "up4_ad_nl")):
        for q, key in (("torque", "torque_MNm"), ("thrust", "thrust_MN")):
            vals = [delta["bem_our_field"][q if q != "torque" else "torque"], delta["static_bd_up0_ours_nl"][q], delta["static_bd_up4_ours_nl"][q], delta["static_bd_up4_ad_nl"][q],
                    delta["bem_of_field"][q], of_delta[key]]
            chains[q] = C.chain_split(ch_names, vals)
            chains[q]["values"] = vals
    doc = {"cases_abs": cases, "delta_pct": delta, "swap_our_field_with_of_pp": swaps, "swap_of_field_with_our_pp": reverse,
           "chain_delta_pp": chains, "openfast_two_way_delta_pct": of_delta, "ours_two_way_delta_pct": ours,
           "split_torque_pp": {"total_gap_ours_minus_of": ours["torque_MNm"] - of_delta["torque_MNm"],
                               "field_share(BEM our field - BEM OF field)": delta["bem_our_field"]["torque"] - delta["bem_of_field"]["torque"],
                               "aero_model_share(BEM OF field - AeroDyn)": delta["bem_of_field"]["torque"] - of_delta["torque_MNm"],
                               "static_closure(ours two-way - BEM our field)": ours["torque_MNm"] - delta["bem_our_field"]["torque"]},
           "split_thrust_pp": {"total_gap_ours_minus_of": ours["thrust_MN"] - of_delta["thrust_MN"],
                               "field_share(BEM our field - BEM OF field)": delta["bem_our_field"]["thrust"] - delta["bem_of_field"]["thrust"],
                               "aero_model_share(BEM OF field - AeroDyn)": delta["bem_of_field"]["thrust"] - of_delta["thrust_MN"],
                               "static_closure(ours two-way - BEM our field)": ours["thrust_MN"] - delta["bem_our_field"]["thrust"]}}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1))
    L = ["# L5 two-way T5d: flexible-minus-rigid delta, our BEM on both fields (percent of rigid)", "",
         f"OpenFAST (AeroDyn, SONATA) two-way: torque {of_delta['torque_MNm']:+.3f}, thrust {of_delta['thrust_MN']:+.3f}; ours two-way (N20 min-norm): torque {ours['torque_MNm']:+.3f}, thrust {ours['thrust_MN']:+.3f}", "",
         "| case | thrust % | torque % | power % |", "|---|---|---|---|"]
    for k, d in delta.items():
        L.append(f"| {k} | {d['thrust']:+.3f} | {d['torque']:+.3f} | {d['power']:+.3f} |")
    L += ["", "Swap one channel of our field for the OpenFAST one (pp change, thrust / torque):"]
    L += [f"- {k}: {d['thrust']:+.3f} / {d['torque']:+.3f}" for k, d in swaps.items()]
    L += ["", "Swap one channel of the OpenFAST field for ours (pp change, thrust / torque):"]
    L += [f"- {k}: {d['thrust']:+.3f} / {d['torque']:+.3f}" for k, d in reverse.items()]
    for q, ch in chains.items():
        L += ["", f"{q} delta chain, ours -> OpenFAST (pp, a step = before - after, total = ours - OpenFAST): " + json.dumps({k: round(v, 3) for k, v in ch.items() if k != "values"})]
    L += ["", "Torque split (pp): " + json.dumps(doc["split_torque_pp"]), "Thrust split (pp): " + json.dumps(doc["split_thrust_pp"]), ""]
    a.out.with_suffix(".md").write_text("\n".join(L))
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    sys.exit(main())
