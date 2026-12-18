"""L5 T68 (odd/tasks/l5-two-way.md S5 S11; README logs/l5_twoway/t68/README.md B4, B5, sections 2.2 and 2.6): the loads by span of run 11790528 against OpenFAST's AeroDyn per-node loads.

    scripts/aeroenv.sh python tools/l5tw_t68_loads.py --instrument logs/l5_twoway/t68/instrument_all.json --out logs/l5_twoway/t68

Ours: the 53 strips' ``Np`` / ``Tp`` of the mean field (``means.npz``, four snapshots, flexible) and of the rigid twin of the instrument job (24 azimuths); OpenFAST: ``AB1N###Fx`` / ``Fy`` (blade 1, N/m) of the flexible and
rigid run of each set interpolated to the strips' reference radii.  Weights and levers are COMMON to both codes (the strips' reference CCBlade path weights and ``r cos(cone)``: CCBlade's integrals), so the split compares load
distributions only; the OpenFAST reconstruction of its own rotor rows (gate G-B4) uses the node weights and levers of README 2.6 (B4-ref, B4-def, and the post hoc B4-def-total).

The weights are CCBlade's path weights ``L_k`` (``aeroelast.solvers.bem.force_projection.ccblade_strip_lengths``, the function the production projector integrates ``Np`` / ``Tp`` over, AGENTS "strip integration length"), NOT the csv
``dr[m]`` (the radial strip width, a mirrored half cell: end strips 2.388 / 0.585 m against CCBlade's 1.194 / 0.2925 m).  They are formed by calling the production function on the reference blade (the rigid twin's radii, the windIO yaml's
prebend, ``Rhub``, ``Rtip``, no sweep: what ``ForceProjector.integration_lengths`` uses when no BEM path is handed; :func:`reference_strip_lengths` says why the twin's radii and not the yaml's), because the ``L_applied[m]`` column does not exist in the inputs of this tool (``means.npz`` carries 12 strip columns
and run 11790528's sectional csv, snap60, has no ``L_applied[m]``); ``L_applied[m]`` of a flexible run is the deformed path and would differ strip by strip between flexible and rigid, the common weights are the reference ones by design (2.2 B4).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402

GATE_B4_TOTAL_REL = 0.01
GATE_B4_D_PP = 0.10
BLADES = 3
AD_BLADE = Path("/scratch/leahk/eduardo.donestevez/l5_twoway/t3/common/IEA-15-240-RWT_AeroDyn15_blade.dat")
CONE_DEG = 4.0  # |precone|
R_ROTOR, R_HUB = C5.R_ROTOR, C5.R_HUB


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def common_contributions(np_, tp_, r_ref, lengths, cone_deg: float, blades: int = BLADES) -> dict:
    """Per-strip thrust ``blades Np L cos(cone)`` [N] and torque ``blades Tp L r cos(cone)`` [N m] (CCBlade's integrands: ``lengths`` = CCBlade's path weights ``L_k``, NOT the radial strip width ``dr``; ``r`` the hub-datum radius)."""
    c = np.cos(np.radians(cone_deg))
    np_, tp_, r_ref, lengths = (np.asarray(v, float) for v in (np_, tp_, r_ref, lengths))
    return {"thrust": blades * np_ * lengths * c, "torque": blades * tp_ * lengths * r_ref * c}


def reference_strip_lengths(blade, r_ref, tol: float = 1e-6) -> np.ndarray:
    """CCBlade's path weights of the reference blade: production ``ccblade_strip_lengths`` on the radii the BEM of the rigid twin HELD (``r_ref``), the blade's ``prebend``, ``hub_radius`` and ``tip_radius``, no sweep.  ``r_ref`` must be the blade's
    station radii to ``tol`` (checked).  The radii are the run's, not the yaml's, on purpose: CCBlade's constructor moves a first (last) station that sits EXACTLY on ``Rhub`` (``Rtip``) to the 1 % (99 %) point, and the twin's BEM held
    ``r[0] = 3.9699999999999993`` (the deformed-radius arithmetic of a zero displacement), not the yaml's exact 3.97; the yaml's radii would give the moved path (total 116.4 m, second strip 1.80 m instead of 2.39 m), a path CCBlade did not integrate."""
    from aeroelast.solvers.bem.force_projection import ccblade_strip_lengths

    r_blade, r_ref = np.asarray(blade.r, float), np.asarray(r_ref, float)
    if r_blade.shape != r_ref.shape or float(np.max(np.abs(r_blade - r_ref))) > tol:
        raise ValueError(f"the strip radii of the run are not the blade's station radii (shape {r_ref.shape} against {r_blade.shape}, tolerance {tol} m): the path weights would belong to other strips")
    return ccblade_strip_lengths(r_ref, np.asarray(blade.prebend, float), None, float(blade.hub_radius), float(blade.tip_radius))


def split_block(chosen_variant, gate: dict, make) -> dict:
    """README 2.2 B4: the OpenFAST thrust / torque split by span is a result only when a G-B4 variant passed; else it is NOT SHOWN, with the reason and the gate values that failed (``make()`` is not called)."""
    if chosen_variant is not None:
        return make()
    return {"not_shown": True,
            "reason": f"G-B4 failed for every variant (limits: thrust / torque within {GATE_B4_TOTAL_REL:.0%}, reconstructed D within {GATE_B4_D_PP} pp of the run's own): the OpenFAST thrust / torque split by span is NOT SHOWN (README 2.2, 3.5)",
            "failed_gate_values": {v: g["gates"] for v, g in gate.items()}}


def radial_coordinate(z, flap, shortening, cone_deg: float) -> np.ndarray:
    """Distance of a node from the rotor axis along the rotor-plane radial axis (README 2.6): ``z' = cos(g) (3.97 + z + s) + sin(g) flap``; ``s`` the (negative) shortening, ``flap`` the downwind displacement."""
    g = np.radians(cone_deg)
    return np.cos(g) * (R_HUB + np.asarray(z, float) + np.asarray(shortening, float)) + np.sin(g) * np.asarray(flap, float)


def gate_b4(recon: dict, actual: dict, d_recon: dict, d_actual: dict) -> dict:
    """README 2.6 G-B4: thrust and torque within 1 % of the run's own rotor rows and the reconstructed D1 / D3 within 0.10 pp of the run's own."""
    rel = {k: recon[k] / actual[k] - 1.0 for k in ("thrust", "torque")}
    dd = {k: d_recon[k] - d_actual[k] for k in ("D1", "D3")}
    return {"rel": rel, "d_pp": dd, "pass": bool(max(abs(v) for v in rel.values()) <= GATE_B4_TOTAL_REL and max(abs(v) for v in dd.values()) <= GATE_B4_D_PP)}


def cumulative_moment(s, q) -> np.ndarray:
    """``M_i = integral_{s_i}^{L} q (s - s_i) ds`` (trapezoid on the nodes): the moment of the load outboard of each node about that node."""
    s, q = np.asarray(s, float), np.asarray(q, float)
    out = np.zeros(len(s))
    for i in range(len(s) - 1):
        f = q[i:] * (s[i:] - s[i])
        out[i] = float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(s[i:])))
    return out


def compliance_ratio(deflection_ours: float, moment_ours: float, deflection_ref: float, moment_ref: float) -> float:
    """``(deflection / root moment)`` of ours over the same of the reference: 1 = the deflection gap is the load gap, != 1 = the structure (or what the load-only moment leaves out)."""
    return (deflection_ours / moment_ours) / (deflection_ref / moment_ref)


def delta_load_at(r, flex, rigid, stations, r_ref: float) -> np.ndarray:
    """Flexible minus rigid per-unit-length load [N/m] interpolated at ``station * r_ref`` (hub-datum radius); ``r`` must increase."""
    r = np.asarray(r, float)
    if not np.all(np.diff(r) > 0):
        raise ValueError("radii must be strictly increasing")
    d = np.asarray(flex, float) - np.asarray(rigid, float)
    return np.interp(np.asarray(stations, float) * r_ref, r, d)


# ------------------------------------------------------------------------------------------------------------
# the builder
# ------------------------------------------------------------------------------------------------------------
def _node_geometry(rd: dict, z_qp, s, shortening_profile) -> dict:
    """OpenFAST flap and shortening at the AeroDyn node heights ``s`` (BeamDyn node profile interpolated)."""
    flap = np.interp(s, z_qp, rd["bd"]["flap"])
    sh = np.interp(s, z_qp, shortening_profile) if shortening_profile is not None else np.zeros(len(s))
    return {"flap": flap, "shortening": sh}


def _reconstruct(rd: dict, s, z_prime) -> dict:
    return SP.reconstruct_rotor(rd["ad"]["Fx"], rd["ad"]["Fy"], s, z_prime, CONE_DEG)


def build(of: dict, means: Path, instrument: dict, rebase_rows: list[dict], lengths) -> dict:
    """``lengths``: CCBlade's path weights of the 53 strips (:func:`reference_strip_lengths`)."""
    ad = np.array([[float(v) for v in ln.split()[:6]] for ln in AD_BLADE.read_text().splitlines()[6:56]])
    s = ad[:, 0]
    mz = np.load(means)
    cols = list(mz["strip_cols"])
    st = {k: mz["strips"][:, cols.index(k)] for k in ("r[m]", "dr[m]", "Np[N/m]", "Tp[N/m]")}
    rig = instrument["rigid"]["strips"]
    r_ref = np.asarray(rig["r"], float)  # rigid twin: reference radii (hub datum)
    lengths = np.asarray(lengths, float)
    if lengths.shape != r_ref.shape:
        raise ValueError(f"{len(lengths)} path weights for {len(r_ref)} strips")
    edges = SP.BIN_EDGES_RR
    rows = {r["id"]: r for r in rebase_rows}
    out: dict = {"bins": list(edges), "sets": {}, "ours_totals": {}}
    ours = {"flex": common_contributions(st["Np[N/m]"], st["Tp[N/m]"], r_ref, lengths, CONE_DEG), "rigid": common_contributions(rig["Np"], rig["Tp"], r_ref, lengths, CONE_DEG)}
    tot_o = {k: {q: float(v[q].sum()) for q in v} for k, v in ours.items()}
    out["ours_totals"] = {"flex": tot_o["flex"], "rigid": tot_o["rigid"], "note": "common weights (CCBlade path weights of the reference blade, r cos(cone)); not the nodal / CCBlade rotor values", "weights": "ccblade_strip_lengths", "weights_sum_m": float(lengths.sum())}
    bins_o = {k: {q: SP.bin_sums(r_ref / R_ROTOR, v[q], edges) for q in v} for k, v in ours.items()}
    for sname in ("stored", "carrier_fo"):
        sd = of["sets"][sname]
        z_qp = np.asarray(sd["flex"]["z_qp"], float)
        post = sd["shortening"]["posthoc_total_axis"]["profile"]
        pre = sd["shortening"]["s_est_profile_flex"]
        gate = {}
        for vname, sh_flex in (("B4-ref", "ref"), ("B4-def", pre), ("B4-def-total (post hoc)", post)):
            rec, actual = {}, {}
            for rname in ("flex", "rigid"):
                rd = sd[rname]
                geo = _node_geometry(rd, z_qp, s, sh_flex if (rname == "flex" and sh_flex != "ref") else None)
                zp = radial_coordinate(s, np.zeros(len(s)), np.zeros(len(s)), CONE_DEG) if sh_flex == "ref" else radial_coordinate(s, geo["flap"], geo["shortening"], CONE_DEG)
                rec[rname] = _reconstruct(rd, s, zp)
                actual[rname] = {"thrust": rd["rotor"]["thrust_MN"] * 1e6, "torque": rd["rotor"]["torque_MNm"] * 1e6}
            d_rec = {"D1": C5.delta_pct(rec["flex"]["torque"], rec["rigid"]["torque"]), "D3": C5.delta_pct(rec["flex"]["thrust"], rec["rigid"]["thrust"])}
            d_act = {"D1": sd["D"]["D2"], "D3": sd["D"]["D3"]}  # torque delta = power delta up to the omega relation; D2 is the torque row
            g = {rn: gate_b4(rec[rn], actual[rn], d_rec, d_act) for rn in ("flex", "rigid")}
            gate[vname] = {"recon": rec, "actual": actual, "D_recon": d_rec, "D_actual": d_act, "gates": g, "pass": bool(all(x["pass"] for x in g.values()))}
        chosen = next((v for v, g in gate.items() if g["pass"]), None)
        r_ad = s + R_HUB
        of_c = {}
        for rname in ("flex", "rigid"):
            fx = np.interp(r_ref, r_ad, sd[rname]["ad"]["Fx"])
            fy = np.interp(r_ref, r_ad, sd[rname]["ad"]["Fy"])
            of_c[rname] = common_contributions(fx, fy, r_ref, lengths, CONE_DEG)
        tot_f = {k: {q: float(v[q].sum()) for q in v} for k, v in of_c.items()}
        bins_f = {k: {q: SP.bin_sums(r_ref / R_ROTOR, v[q], edges) for q in v} for k, v in of_c.items()}
        def make_split():
            split = {}
            for q, dname in (("thrust", "D3"), ("torque", "D2")):
                d_o = 100.0 * (bins_o["flex"][q] - bins_o["rigid"][q]) / tot_o["rigid"][q]
                d_f = 100.0 * (bins_f["flex"][q] - bins_f["rigid"][q]) / tot_f["rigid"][q]
                gap = d_o - d_f
                total = float(gap.sum())
                split[q] = {"D_ours_by_bin_pp": d_o.tolist(), "D_of_by_bin_pp": d_f.tolist(), "gap_by_bin_pp": gap.tolist(), "total_gap_pp": total,
                            "D_ours_common_pp": float(d_o.sum()), "D_of_common_pp": float(d_f.sum()), "D_reference_nodal_row": dname,
                            "share_by_bin": (gap / total).tolist() if abs(total) > 1e-12 else None, "bins_with_25pct": [i for i in range(len(gap)) if abs(total) > 1e-12 and abs(gap[i] / total) >= 0.25]}
            return split

        split = split_block(chosen, gate, make_split)
        # B5: cumulative moments of the common-weight loads about the root (strip nodes as trapezoid nodes) and the load-normalised compliance
        s_k = r_ref - R_HUB
        mom = {}
        for tag, (n_o, t_o, n_f, t_f) in {"flap": (st["Np[N/m]"], None, np.interp(r_ref, r_ad, sd["flex"]["ad"]["Fx"]), None), "edge": (None, st["Tp[N/m]"], None, np.interp(r_ref, r_ad, sd["flex"]["ad"]["Fy"]))}.items():
            q_o = n_o if tag == "flap" else t_o
            q_f = n_f if tag == "flap" else t_f
            m_o, m_f = float(cumulative_moment(s_k, q_o)[0]), float(cumulative_moment(s_k, q_f)[0])
            defl_row = rows["F1" if tag == "flap" else "E1"]
            ref_defl = defl_row["stored" if sname == "stored" else "q0"]
            mom[tag] = {"root_moment_ours": m_o, "root_moment_of": m_f, "moment_ratio": m_o / m_f, "tip_deflection_ours": defl_row["ours"], "tip_deflection_of": ref_defl,
                        "deflection_ratio": defl_row["ours"] / ref_defl, "compliance_ratio": compliance_ratio(defl_row["ours"], m_o, ref_defl, m_f)}
        stations = SP.STATIONS
        dl = {"stations": list(stations), "r_over_R": "hub datum"}
        for nm, o_f, o_r, f_f, f_r in (("Np_vs_Fx", st["Np[N/m]"], rig["Np"], sd["flex"]["ad"]["Fx"], sd["rigid"]["ad"]["Fx"]), ("Tp_vs_Fy", st["Tp[N/m]"], rig["Tp"], sd["flex"]["ad"]["Fy"], sd["rigid"]["ad"]["Fy"])):
            dl[nm] = {"ours_flex_minus_rigid": delta_load_at(r_ref, o_f, o_r, stations, R_ROTOR).tolist(), "of_flex_minus_rigid": delta_load_at(r_ad, f_f, f_r, stations, R_ROTOR).tolist(),
                      "ours_flex": np.interp(np.asarray(stations) * R_ROTOR, r_ref, o_f).tolist(), "of_flex": np.interp(np.asarray(stations) * R_ROTOR, r_ad, f_f).tolist()}
        out["sets"][sname] = {"delta_loads_Nm": dl, "gate_G_B4": gate, "chosen_variant": chosen, "common_totals_of": tot_f, "split": split, "moments": mom,
                              "load_ratio_by_bin": {q: (bins_o["flex"][q] / bins_f["flex"][q]).tolist() for q in ("thrust", "torque")} if chosen is not None else None}
    return out


def render(doc: dict) -> str:
    L = ["# L5 T68 B4 / B5: loads by span (common weights and levers; flexible minus rigid), run 11790528 against OpenFAST\n", "Bins of r/R (hub datum): " + ", ".join(f"{x}" for x in doc["bins"]) + "\n"]
    for sname, sd in doc["sets"].items():
        L += [f"## set `{sname}`\n", "### G-B4 (OpenFAST reconstruction of its own rotor rows, README 2.6)\n", "| variant | flex thrust rel | flex torque rel | rigid thrust rel | rigid torque rel | D3 recon - actual | D1 recon - D2 actual | pass |", "|---|---|---|---|---|---|---|---|"]
        for v, g in sd["gate_G_B4"].items():
            gf, gr = g["gates"]["flex"], g["gates"]["rigid"]
            L.append(f"| {v} | {gf['rel']['thrust']:+.4f} | {gf['rel']['torque']:+.4f} | {gr['rel']['thrust']:+.4f} | {gr['rel']['torque']:+.4f} | {gf['d_pp']['D3']:+.4f} | {gf['d_pp']['D1']:+.4f} | {g['pass']} |")
        if sd["split"].get("not_shown"):
            L += ["", f"**NOT SHOWN: the OpenFAST thrust / torque split by span.**  {sd['split']['reason']}.  What is reported below is the per-strip load difference in N/m and B5; the failed gate values are the table above.\n"]
        else:
            L.append(f"\nVariant used for the OpenFAST split: {sd['chosen_variant']} (the split below uses the strips' common weights and does not depend on it; the gate says whether OpenFAST's own totals are reproduced)\n")
        for q, name in (("thrust", "thrust delta D3"), ("torque", "torque delta D2 / D1")):
            if sd["split"].get("not_shown"):
                continue
            sp = sd["split"][q]
            L += [f"### {name}: contribution of each bin to D (pp of the rigid total of the same code, common weights)\n", "| bin r/R | " + " | ".join(f"{doc['bins'][i]}-{doc['bins'][i + 1]}" for i in range(len(doc["bins"]) - 1)) + " | sum |", "|---|" + "---|" * len(sp["gap_by_bin_pp"]) + "---|",
                  "| ours | " + " | ".join(f"{x:+.3f}" for x in sp["D_ours_by_bin_pp"]) + f" | {sp['D_ours_common_pp']:+.4f} |", "| OpenFAST | " + " | ".join(f"{x:+.3f}" for x in sp["D_of_by_bin_pp"]) + f" | {sp['D_of_common_pp']:+.4f} |",
                  "| gap (ours - OF) | " + " | ".join(f"{x:+.3f}" for x in sp["gap_by_bin_pp"]) + f" | {sp['total_gap_pp']:+.4f} |", f"\nBins carrying >= 25 % of the load gap: {sp['bins_with_25pct']}\n"]
        dl = sd["delta_loads_Nm"]
        L += ["### per-strip loads (N/m), flexible and flexible minus rigid, at the stations r/R (hub datum); ours Np / Tp, OpenFAST Fx / Fy\n", "| series | " + " | ".join(f"{x}" for x in dl["stations"]) + " |", "|---|" + "---|" * len(dl["stations"])]
        for nm in ("Np_vs_Fx", "Tp_vs_Fy"):
            for k, lab in (("ours_flex", "ours flex"), ("of_flex", "OpenFAST flex"), ("ours_flex_minus_rigid", "ours flex - rigid"), ("of_flex_minus_rigid", "OpenFAST flex - rigid")):
                L.append(f"| {nm.split('_')[0]} {lab} | " + " | ".join(f"{x:+.2f}" for x in dl[nm][k]) + " |")
        L.append("")
        L += ["### B5: root moment of the loads and load-normalised compliance (flexible)\n", "| channel | root moment ours | root moment OpenFAST | moment ratio | tip deflection ours | reference | deflection ratio | compliance ratio |", "|---|---|---|---|---|---|---|---|"]
        for tag, m in sd["moments"].items():
            L.append(f"| {tag} | {m['root_moment_ours']:.4e} | {m['root_moment_of']:.4e} | {m['moment_ratio']:.4f} | {m['tip_deflection_ours']:+.4f} | {m['tip_deflection_of']:+.4f} | {m['deflection_ratio']:.4f} | {m['compliance_ratio']:.4f} |")
        L.append("")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--instrument", type=Path, required=True)
    ap.add_argument("--of", type=Path, default=REPO / "logs/l5_twoway/t68/of_sets.json")
    ap.add_argument("--means", type=Path, default=REPO / "logs/l5_twoway/t64/long/means.npz")
    ap.add_argument("--rebase", type=Path, default=REPO / "logs/l5_twoway/t64/long/rebase/table.json")
    ap.add_argument("--blade", type=Path, default=REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml", help="windIO blade the run was built from (CCBlade's reference path weights)")
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t68")
    a = ap.parse_args(argv)
    from aeroelast.models.blade.aerodynamics import load_blade_aero

    instrument = json.load(open(a.instrument))
    blade = load_blade_aero(str(a.blade), default_re=1e7, neuralfoil_model="large", hub_radius=R_HUB, n_blades=BLADES)
    lengths = reference_strip_lengths(blade, instrument["rigid"]["strips"]["r"])
    doc = build(json.load(open(a.of)), a.means, instrument, json.load(open(a.rebase))["rows"], lengths)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "loads.json").write_text(json.dumps(doc))
    (a.out / "loads.md").write_text(render(doc))
    print(render(doc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
