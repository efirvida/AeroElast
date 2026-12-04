"""L5 two-way T2 follow-up (S5): run the twist sensitivity (``tools/l5tw_t2s_sens.py``) on the stored T2 profiles.

Inputs: ``logs/l5_twoway/t2/run/t2_N20_base.json`` (shell strip twist, ``realisations.<r>.strips``: z, r, twist_mesh_deg; skin-weighted
production read, 53 strips) and ``t2_N20_base_bd.json`` (BeamDyn phi_z at its 51 stations, deck and SONATA blade; sign as in
``l5tw_t2_verdict.bd_fields``: nose-up about +z, same sense as the shell read).

Primary BEM: the production blade of ``cases/l5_oneway_rated/fluid/fluid.yaml`` (windIO v2 yaml, NeuralFoil polars, 53 strips,
10.59 m/s, 7.56 rpm, pitch 0, tilt -6, precone -4, shear 0), 36-azimuth mean, built by ``l5tw_t4_run.production_bem`` / ``evaluate``
(the L4 / L8 path).  Cross-check: the AeroDyn-deck blade of the existing harness ``l5_twist_torque_sensitivity`` (azimuth 0).

    scripts/aeroenv.sh python tools/l5tw_t2s_run.py logs/l5_twoway/t2s
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(REPO))

import l5tw_t2s_sens as S  # noqa: E402

T2 = REPO / "logs/l5_twoway/t2"
OPENFAST_DELTA = {  # L3, flexible minus rigid, % of rigid (OpenFAST, last revolution)
    "sonata": {"thrust": -11.78, "torque": -2.72, "power": -2.73},
    "deck": {"thrust": -11.72, "torque": -2.46, "power": -2.47},
}
MESH_BAND_PP = {"torque": 0.26, "thrust": 0.42}  # L7 wall-flow, |N26 - N30| of the deformed-minus-rigid deltas (power = torque)
R_ROTOR = 120.97
REALISATIONS = ("wall_flow", "min_norm")
BLADES = ("sonata", "deck")  # SONATA first: the arbiter


def inputs():
    run = json.loads((T2 / "run/t2_N20_base.json").read_text())["realisations"]
    bd = json.loads((T2 / "run/t2_N20_base_bd.json").read_text())
    return run, bd


def case_pair(run, bd, real, blade, z_stations):
    st = run[real]["strips"]
    shell = S.sample_to_stations(z_stations, st["z"], st["twist_mesh_deg"])
    b = bd[real][blade]
    bdt = S.sample_to_stations(z_stations, b["z"], np.rad2deg(np.asarray(b["twist_rad"], float)))
    return shell, bdt


def study(evaluate, ref_rad, z_st, r_over_R, run, bd):
    out = {}
    for real in REALISATIONS:
        for blade in BLADES:
            shell, bdt = case_pair(run, bd, real, blade, z_st)
            a = S.analyse(evaluate, ref_rad, r_over_R, shell, bdt)
            a["compare_total"] = S.compare(a["total"]["delta_change_pp"], OPENFAST_DELTA[blade], MESH_BAND_PP)
            a["compare_without_tip"] = S.compare(a["without_tip"]["delta_change_pp"], OPENFAST_DELTA[blade], MESH_BAND_PP)
            a["twist_deg"] = {"shell": shell.tolist(), "beamdyn": bdt.tolist(), "z": z_st.tolist(), "r_over_R": r_over_R.tolist()}
            out[f"{real}/{blade}"] = a
    return out


def tables(summary: dict) -> str:
    """Markdown tables of ``summary.json`` (change of the two-way delta, pp, = replacing the shell twist by the BeamDyn one)."""
    lines = []
    for key, title in (("production_bem", "Production BEM (fluid.yaml blade, 36-azimuth mean)"),
                       ("deck_harness", "Cross-check: AeroDyn-deck blade, existing harness (azimuth 0)")):
        lines += [f"### {title}", "",
                  ("| realisation / BeamDyn | twist-only flex-rigid torque, shell -> BD (%) | change of delta, all span: torque=power / thrust (pp) | "
                   "r/R <= 0.95 only: torque / thrust | inboard < 0.6 | mid 0.6-0.95 | tip > 0.95 | torque change / OpenFAST delta | "
                   "torque change / 0.26 pp |"),
                  "|---|---|---|---|---|---|---|---|---|"]
        for name, a in summary[key]["cases"].items():
            t, w, rg = a["total"]["delta_change_pp"], a["without_tip"]["delta_change_pp"], a["regions"]
            fr, br = a["compare_total"]["fraction_of_openfast_delta"]["torque"], a["compare_total"]["over_mesh_band"]["torque"]
            f = a["flex_minus_rigid_pct"]
            reg = " | ".join(f"{rg[k]['delta_change_pp']['torque']:+.3f} / {rg[k]['delta_change_pp']['thrust']:+.3f}" for k in ("inboard", "mid", "tip"))
            lines.append(f"| {name} | {f['shell']['torque']:+.3f} -> {f['beamdyn']['torque']:+.3f} | {t['torque']:+.3f} / {t['thrust']:+.3f} | "
                         f"{w['torque']:+.3f} / {w['thrust']:+.3f} | {reg} | {fr:+.2f} | {br:+.2f} |")
        lines.append("")
    return "\n".join(lines)


def main(argv=None):
    argv = argv or sys.argv[1:]
    if argv[0] == "--tables":
        print(tables(json.loads(Path(argv[1]).read_text())))
        return 0
    outdir = Path(argv[0])
    outdir.mkdir(parents=True, exist_ok=True)
    run, bd = inputs()
    t0 = time.time()

    import l5tw_t4_run as T4

    ba, kw, v, rpm, pitch = T4.production_bem()
    z_st = ba.r - ba.hub_radius
    ref = np.array([s.twist for s in ba.stations])
    r_over_R = ba.r / float(ba.r[-1])
    assert abs(ba.r[-1] - R_ROTOR) < 0.01, ba.r[-1]

    def ev_prod(theta):
        return T4.evaluate(ba, ba, kw, v, rpm, pitch, twist_def=np.asarray(theta, float))

    prod = study(ev_prod, ref, z_st, r_over_R, run, bd)
    print(f"production BEM done {time.time() - t0:.0f} s", flush=True)

    import l5_twist_torque_sensitivity as H

    bad = H.build_blade_aero()
    z_d = bad.r - bad.hub_radius
    ref_d = bad.twist

    def ev_deck(theta):
        return H.evaluate(bad, np.asarray(theta, float), kw["tilt"], kw["precone"], kw["mu"])

    deck = study(ev_deck, ref_d, z_d, bad.r / float(bad.r[-1]), run, bd)
    print(f"deck-polar harness done {time.time() - t0:.0f} s", flush=True)

    summary = {
        "task": "l5-two-way T2 follow-up S5", "inputs": {"shell": "t2/run/t2_N20_base.json", "beamdyn": "t2/run/t2_N20_base_bd.json"},
        "operating_point": {"wind": v, "rpm": rpm, "pitch": pitch, "tilt": kw["tilt"], "precone": kw["precone"], "shear": kw["shear_exp"],
                            "R": float(ba.r[-1]), "hub_radius": float(ba.hub_radius)},
        "mesh_to_bem_sense": S.MESH_TO_BEM_SENSE, "regions_r_over_R": {"inboard": "< 0.6", "mid": "0.6-0.95", "tip": "> 0.95"},
        "openfast_delta_pct": OPENFAST_DELTA, "mesh_band_pp": MESH_BAND_PP,
        "production_bem": {"description": "fluid.yaml blade, NeuralFoil, 53 strips, 36-azimuth mean (l5tw_t4_run.evaluate)",
                           "n_stations": len(z_st), "cases": prod},
        "deck_harness": {"description": "l5_twist_torque_sensitivity AeroDyn-deck blade, azimuth 0 (cross-check)",
                         "n_stations": len(z_d), "cases": deck},
        "elapsed_s": time.time() - t0,
    }
    (outdir / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(f"summary.json written ({summary['elapsed_s']:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
