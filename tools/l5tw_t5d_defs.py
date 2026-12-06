"""L5 two-way T5d (1) and (2): definitions, the common-definition recomputation, and the spanwise loads vs AeroDyn.

    scripts/aeroenv.sh python tools/l5tw_t5d_defs.py --means $SCRATCH/l5_twoway/t5d/n20_means.npz \
        --of-run $SCRATCH/l5_twoway/t5d/of_flex/run.out --out logs/l5_twoway/t5d/defs

Inputs: the settled-revolution mean fields of the T5 N20 run (``tools/l5tw_t5d_means.py``), the OpenFAST SONATA flexible rerun with the extra AeroDyn
blade-node outputs (``Mm``, ``Theta``, ``Curve`` ...; same deck as ``logs/l5_twoway/t3``, means reproduce T3 to the printed digits), the T5 report and the
rigid record (twist reference).  Output ``<out>.json`` / ``<out>.md``.  The common definition is stated in ``tools/l5tw_t5d_core.py``.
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
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5d_core as C  # noqa: E402

T_REV = 60.0 / 7.56
RR = (0.6, 0.8, 0.95)
R, HUB, L_BLADE = C5.R_ROTOR, C5.R_HUB, 117.0
AD_BLADE = Path("/scratch/leahk/eduardo.donestevez/l5_twoway/t3/common/IEA-15-240-RWT_AeroDyn15_blade.dat")
BD_MAIN = Path("/scratch/leahk/eduardo.donestevez/l5_twoway/t3/flex/BeamDyn.dat")
T5_REPORT = REPO / "logs/l5_twoway/t5/report.json"
T5_RIGID = REPO / "logs/l5_twoway/t5/rigid_N20.json"
PRECONE = -4.0
# region break points in r/R for the load tables
REGIONS = ((0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 0.9), (0.9, 1.0))


# ------------------------------------------------------------------------------------------------------------
# OpenFAST side
# ------------------------------------------------------------------------------------------------------------
def of_means(run_out: Path) -> dict:
    names, d = S.read_fast_out(run_out)
    ix = {k: i for i, k in enumerate(names)}
    t = d[:, 0]
    m = C5.rev_mask(t, 60.0, T_REV, 0)
    mean = lambda n: float(d[m, ix[n]].mean())  # noqa: E731
    kp, _, _ = T4.kp_rows(BD_MAIN.read_text())
    z_qp = S.arc_to_z(kp[:, 0], kp[:, 2], T4.qp_arcs())
    out = {"n_samples": int(m.sum()), "kp": kp.tolist(), "z_qp": z_qp.tolist(),
           "tip": {k: mean(f"B1Tip{k}") for k in ("TDxr", "TDyr", "TDzr")},
           "tip_rdzr_deg": float(C5.wm_angle_deg(mean("B1TipRDzr"))),
           "rotor": {"power_MW": mean("RtAeroPwr") * 1e-6, "thrust_MN": mean("RtAeroFxh") * 1e-6, "torque_MNm": mean("RtAeroMxh") * 1e-6},
           "bd": {"flap": [mean(f"B1N{k:03d}_TDxr") for k in range(1, 52)], "edge": [mean(f"B1N{k:03d}_TDyr") for k in range(1, 52)],
                  "rdzr_deg": [float(C5.wm_angle_deg(mean(f"B1N{k:03d}_RDzr"))) for k in range(1, 52)]}}
    cols = ("Fn", "Ft", "Fx", "Fy", "Mm", "Theta", "Curve", "Alpha", "Vrel", "Cl", "Cd", "Cm")
    out["ad"] = {c: [mean(f"AB1N{j:03d}{c}") for j in range(1, 51)] for c in cols}
    bl = np.array([[float(v) for v in ln.split()[:6]] for ln in AD_BLADE.read_text().splitlines()[6:56]])
    out["ad"].update({"BlSpn": bl[:, 0].tolist(), "BlCrvAC": bl[:, 1].tolist(), "BlSwpAC": bl[:, 2].tolist(), "BlTwist": bl[:, 4].tolist(), "BlChord": bl[:, 5].tolist()})
    return out


def ref_axis_mesh_xy(kp: np.ndarray, z) -> np.ndarray:
    """Mesh ``(x, y)`` of the BeamDyn reference axis at span ``z``: BD ``(x flap, y edge)`` -> mesh ``(-y, x)``."""
    z = np.atleast_1d(np.asarray(z, float))
    bx, by = np.interp(z, kp[:, 2], kp[:, 0]), np.interp(z, kp[:, 2], kp[:, 1])
    return np.column_stack([-by, bx])


# ------------------------------------------------------------------------------------------------------------
# our side, common definition
# ------------------------------------------------------------------------------------------------------------
def ours_profiles(X, U, kp) -> dict:
    """Per 0.5 m slab: z, reference-axis displacement (BD frame flap / edge), axial displacement of the axis point, rigid-fit rotation about z [deg] (mesh sense).

    The slab is fitted by the 6-parameter rigid motion about the reference-axis point (``rigid_slab_fit``): exact for bending rotations, so ``w_z`` has no slope leakage.
    """
    z, flap, edge, ax, rot = [], [], [], [], []
    for zr, idx in C.slab_groups(X[:, 2], 0.5, 24):
        r0 = np.array([*ref_axis_mesh_xy(kp, zr)[0], zr])
        t, w = C.rigid_slab_fit(X[idx], U[idx], r0)
        bd = C.mesh_to_bd(t[None, :])[0]
        z.append(zr), flap.append(bd[0]), edge.append(bd[1]), ax.append(float(t[2])), rot.append(float(np.degrees(w[2])))
    return {"z": np.array(z), "flap": np.array(flap), "edge": np.array(edge), "axial": np.array(ax), "rot_deg": np.array(rot)}


def tip_node_means(X, U, z_min: float = 116.99) -> dict:
    """Mean displacement of the nodes at the very tip (z >= 116.99), BD frame."""
    sel = X[:, 2] >= z_min
    u = C.mesh_to_bd(U[sel].mean(0)[None, :])[0]
    return {"n_nodes": int(sel.sum()), "flap": float(u[0]), "edge": float(u[1])}


# ------------------------------------------------------------------------------------------------------------
# report
# ------------------------------------------------------------------------------------------------------------
def build(means_path: Path, of_run: Path) -> dict:
    mz = np.load(means_path)
    X, F, U, strips = mz["X"], mz["F"], mz["U"], mz["strips"]
    support = np.linalg.norm(U, axis=1) > 0.0  # the coupling (skin) nodes: web nodes carry no preCICE displacement and read zero in fields.vtu
    X, F, U = X[support], F[support], U[support]
    cols = list(mz["strip_cols"])
    sc = {k: strips[:, i] for i, k in enumerate(cols)}
    of = of_means(of_run)
    kp = np.array(of["kp"])
    z_qp = np.array(of["z_qp"])
    rep = json.loads(T5_REPORT.read_text())["runs"]["n20"]
    rig = json.loads(T5_RIGID.read_text())
    doc: dict = {"of": {k: of[k] for k in ("n_samples", "tip", "tip_rdzr_deg", "rotor")}, "t5_reported": {k: rep[k] for k in ("tip_flap_m", "tip_edge_m", "tip_axial_m")}}
    # ---- (1) flap / edge ------------------------------------------------------------------------------------------
    pr = ours_profiles(X, U, kp)
    zt = L_BLADE
    flap_axis_tip = C.extrapolate_to(pr["z"], pr["flap"], zt)
    edge_axis_tip = C.extrapolate_to(pr["z"], pr["edge"], zt)
    tipn = tip_node_means(X, U)
    doc["flap_edge"] = {
        "channels": {"OpenFAST": "B1TipTDxr (flap, +downwind) / B1TipTDyr (edge) = BeamDyn tip node (z = 117, reference axis) displacement in the blade root frame "
                                 "(r system: coned by the precone, pitch 0), relative to the undeformed blade (prebend included in the undeformed shape)",
                     "ours_reported": "T5 bem_report 'Tip Disp Y/X' = displacement of the preCICE watchpoint NODE (a surface node at z = 116.37, y = -3.757), mesh frame "
                                      "(= rotor frame of the straight blade), mean of the last revolution; edge sign: BD y = -mesh x",
                     "ours_common": "rigid-slab fit (0.5 m slab, 6 parameters) of the mean displacement of the coupling nodes, evaluated at the BeamDyn reference-axis point, BD frame"},
        "z_last_slab": float(pr["z"][-1]), "n_slabs": int(len(pr["z"])),
        "of_reported": {"flap": of["tip"]["TDxr"], "edge": of["tip"]["TDyr"], "axial_TDzr": of["tip"]["TDzr"]},
        "of_node51": {"flap": of["bd"]["flap"][-1], "edge": of["bd"]["edge"][-1]},
        "ours_reported": {"flap": rep["tip_flap_m"], "edge": -rep["tip_edge_m"]},
        "ours_tip_nodes_mean": tipn, "ours_axis_at_117": {"flap": flap_axis_tip, "edge": edge_axis_tip},
        "ours_axis_last_slab": {"flap": float(pr["flap"][-1]), "edge": float(pr["edge"][-1])},
    }
    # ---- profiles at the BD node z -------------------------------------------------------------------------------------
    zq = np.clip(z_qp, pr["z"][0], pr["z"][-1])
    doc["flap_edge"]["profile_z_qp"] = {"z": z_qp.tolist(), "of_flap": of["bd"]["flap"], "of_edge": of["bd"]["edge"],
                                        "ours_flap": np.interp(zq, pr["z"], pr["flap"]).tolist(), "ours_edge": np.interp(zq, pr["z"], pr["edge"]).tolist()}
    # ---- (1) twist --------------------------------------------------------------------------------------------------
    sense = float(rig["twist_mesh_to_bem"])
    tw_prod = C5.elastic_twist_mesh_deg(sc["twist[deg]"], np.array(rig["twist_ref_deg"]), sense)
    r_str = sc["r[m]"]
    ad = of["ad"]
    ad_z = np.array(ad["BlSpn"])
    ad_eff_mesh = -(np.array(ad["Theta"]) - np.array(ad["BlTwist"]))  # mesh sense: BEM twist change = -omega_mesh
    tw = {}
    for x in RR:
        z = x * R - HUB
        tw[str(x)] = {"z_m": z,
                      "of_RDzr_deg": float(np.interp(z, z_qp, of["bd"]["rdzr_deg"])),
                      "of_AeroDyn_effective_deg": float(np.interp(z, ad_z, ad_eff_mesh)),
                      "ours_production_strip_deg": C5.at_rR(r_str, tw_prod, x),
                      "ours_rigid_slab_deg": float(np.interp(z, pr["z"], pr["rot_deg"]))}
    doc["twist"] = {"definitions": {"OpenFAST RDzr": "BeamDyn B1N###_RDzr, 4 atan(c/4), rotation of the node about the blade z axis, mesh sense (nose-down negative at the tip)",
                                    "OpenFAST AeroDyn effective": "-(AB1N###Theta - BlTwist): the angle AeroDyn feeds its BEM (pitch + twist + elastic), mesh sense; derived from the node orientation matrix (bending slope included)",
                                    "ours production": "(twist_def - twist_ref)/sense of bem_sectional.csv: skin wall-length weighted affine fit of the ring (the T5 report number)",
                                    "ours rigid slab": "6-parameter rigid-motion fit of the mean displacement of all nodes of the 0.5 m slab of the coupling (skin) nodes of the 0.5 m slab, rotation about +z (no bending leakage)"},
                    "at_rR": tw, "tip_of_RDzr_deg": of["tip_rdzr_deg"], "ours_last_strip_deg": float(tw_prod[-1])}
    # ---- (2) loads ------------------------------------------------------------------------------------------------------
    r = np.array(rig["r_m"])  # reference strip radii (the csv r is the deformed radius)
    dr = sc["dr[m]"]
    z_s = np.clip(np.array(rig["r_m"]) - HUB, ad_z.min(), ad_z.max())  # reference strip positions (r_def of the csv is the deformed radius)
    fx_ad, fy_ad, mm_ad, al_ad, vr_ad = C.ad_to_strips(z_s, ad_z, ad["Fx"], ad["Fy"], ad["Mm"], ad["Alpha"], ad["Vrel"])
    cosc = np.cos(np.radians(PRECONE))
    rows = []
    for lo, hi in REGIONS:
        m = (r / R >= lo) & (r / R < hi + (1e-9 if hi < 1 else 1.0))
        thr = lambda q: 3 * float(np.sum(q[m] * dr[m])) * cosc  # noqa: E731
        tq = lambda q: 3 * float(np.sum(q[m] * dr[m] * r[m]))  # noqa: E731
        rows.append({"r_over_R": [lo, hi], "thrust_ours_MN": thr(sc["Np[N/m]"]) * 1e-6, "thrust_AD_MN": thr(fx_ad) * 1e-6,
                     "torque_ours_MNm": tq(sc["Tp[N/m]"]) * 1e-6, "torque_AD_MNm": tq(fy_ad) * 1e-6,
                     "Mp_ours_kNm": 3 * float(np.sum(sc["Mp[N.m/m]"][m] * dr[m])) * 1e-3, "Mm_AD_kNm": 3 * float(np.sum(mm_ad[m] * dr[m])) * 1e-3,
                     "alpha_ours_mean": float(sc["alpha[deg]"][m].mean()), "alpha_AD_mean": float(al_ad[m].mean()),
                     "W_ours_mean": float(sc["W[m/s]"][m].mean()), "Vrel_AD_mean": float(vr_ad[m].mean())})
    tot = lambda k: sum(x[k] for x in rows)  # noqa: E731
    doc["loads"] = {"definitions": "per unit blade length, strip quadrature of OUR 53 strips for both (AeroDyn interpolated to the strip radii): Np = AeroDyn Fx, Tp = Fy, Mp = Mm; "
                                   "thrust = 3 sum Np cos(cone) dr; torque = 3 sum Tp r dr (hub-datum r)",
                    "regions": rows,
                    "totals": {k: tot(k) for k in ("thrust_ours_MN", "thrust_AD_MN", "torque_ours_MNm", "torque_AD_MNm", "Mp_ours_kNm", "Mm_AD_kNm")},
                    "reported": {"ours_thrust_MN": rep["thrust_MN"], "of_thrust_MN": of["rotor"]["thrust_MN"], "ours_torque_MNm": rep["torque_MNm"], "of_torque_MNm": of["rotor"]["torque_MNm"]},
                    "strips": {"r": r.tolist(), "Np": sc["Np[N/m]"].tolist(), "Fx_AD": fx_ad.tolist(), "Tp": sc["Tp[N/m]"].tolist(), "Fy_AD": fy_ad.tolist(),
                               "Mp": sc["Mp[N.m/m]"].tolist(), "Mm_AD": mm_ad.tolist(), "alpha": sc["alpha[deg]"].tolist(), "alpha_AD": al_ad.tolist(),
                               "W": sc["W[m/s]"].tolist(), "Vrel_AD": vr_ad.tolist(), "dr": dr.tolist()}}
    doc["force_resultant_mesh_frame_N"] = F.sum(0).tolist()
    doc["n_support_nodes"] = int(support.sum())
    return doc


def markdown(doc: dict) -> str:
    fe, tw, ld = doc["flap_edge"], doc["twist"], doc["loads"]
    L = ["# L5 two-way T5d: definitions, common-definition table, spanwise loads", ""]
    L += ["## (1) Tip flap / edge, BD frame, relative to the undeformed blade [m]", "",
          "| quantity | OpenFAST reported (B1TipTD) | OpenFAST node 51 | ours reported (watch node) | ours tip nodes (z>=116.99, mean) | ours axis, last slab | ours axis at z=117 (common) |", "|---|---|---|---|---|---|---|"]
    for k, nm in (("flap", "flap"), ("edge", "edge")):
        L.append(f"| {nm} | {fe['of_reported'][k]:.3f} | {fe['of_node51'][k]:.3f} | {fe['ours_reported'][k]:.3f} | {fe['ours_tip_nodes_mean'][k]:.3f} | {fe['ours_axis_last_slab'][k]:.3f} | {fe['ours_axis_at_117'][k]:.3f} |")
    L += ["", f"last 0.5 m slab z = {fe['z_last_slab']:.3f} m ({fe['n_slabs']} slabs); the axis value at z = 117 continues the last two slabs linearly.", "",
          "## (1) Twist (mesh sense, deg)", "", "| r/R | OpenFAST RDzr | OpenFAST AeroDyn effective | ours production strip | ours rigid slab (mean field) |", "|---|---|---|---|---|"]
    for x, v in tw["at_rR"].items():
        L.append(f"| {x} | {v['of_RDzr_deg']:+.3f} | {v['of_AeroDyn_effective_deg']:+.3f} | {v['ours_production_strip_deg']:+.3f} | {v['ours_rigid_slab_deg']:+.3f} |")
    L += ["", "## (2) Spanwise loads (our strip quadrature for both; AeroDyn Fx, Fy, Mm interpolated to our strip radii)", "",
          "| r/R | thrust ours MN | thrust AD MN | diff % | torque ours MN m | torque AD MN m | diff % | Mp ours kN m | Mm AD kN m | alpha ours / AD deg | W ours / Vrel AD m/s |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for x in ld["regions"]:
        t0, t1, q0, q1 = x["thrust_ours_MN"], x["thrust_AD_MN"], x["torque_ours_MNm"], x["torque_AD_MNm"]
        L.append(f"| {x['r_over_R'][0]:.2f}-{x['r_over_R'][1]:.2f} | {t0:.4f} | {t1:.4f} | {100 * (t0 / t1 - 1):+.2f} | {q0:.3f} | {q1:.3f} | {100 * (q0 / q1 - 1):+.2f} | {x['Mp_ours_kNm']:.1f} | {x['Mm_AD_kNm']:.1f} | {x['alpha_ours_mean']:.2f} / {x['alpha_AD_mean']:.2f} | {x['W_ours_mean']:.1f} / {x['Vrel_AD_mean']:.1f} |")
    t = ld["totals"]
    L.append(f"| all | {t['thrust_ours_MN']:.4f} | {t['thrust_AD_MN']:.4f} | {100 * (t['thrust_ours_MN'] / t['thrust_AD_MN'] - 1):+.2f} | {t['torque_ours_MNm']:.3f} | {t['torque_AD_MNm']:.3f} | {100 * (t['torque_ours_MNm'] / t['torque_AD_MNm'] - 1):+.2f} | {t['Mp_ours_kNm']:.1f} | {t['Mm_AD_kNm']:.1f} | | |")
    rp = ld["reported"]
    L += ["", f"Reported rotor values: thrust ours {rp['ours_thrust_MN']:.4f} / OpenFAST {rp['of_thrust_MN']:.4f} MN; torque {rp['ours_torque_MNm']:.3f} / {rp['of_torque_MNm']:.3f} MN m.", ""]
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--means", type=Path, required=True)
    ap.add_argument("--of-run", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    doc = build(a.means, a.of_run)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1))
    md = markdown(doc)
    a.out.with_suffix(".md").write_text(md)
    print(md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
