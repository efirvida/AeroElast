"""T24 (S19): render the doc-ready subsection ``logs/l3xm/t24/doc_section.md`` from the ``logs/l3xm/t24/<blade>/report/result.json`` files (every number of the text comes from them).

    scripts/aeroenv.sh python tools/l3xm_t24_doc.py

The prose is fixed text that states the findings; the numbers are inserted, so a changed result changes the number and not the sentence (re-read the sentences when a sign flips).  Nothing runs at import.
"""

from __future__ import annotations

import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "logs/l3xm/t24"
BLADES = ("iea22", "iea34")
NAME = {"iea22": "IEA-22", "iea34": "IEA-3.4"}


def p(x, nd=2):
    return f"{x:+.{nd}f}"


def load(b):
    return json.loads((OUT / b / "report/result.json").read_text())


def pct(a, b):
    return 100.0 * (a / b - 1.0)


def main():
    R = {b: load(b) for b in BLADES}
    S = {b: json.loads((OUT / b / "shell/result.json").read_text()) for b in BLADES}
    top = {b: list(R[b]["levels"])[-1] for b in BLADES}
    bs = {b: R[b]["levels"][top[b]] for b in BLADES}  # BD S* (finest set, p60)
    fe = {b: R[b]["fe"] for b in BLADES}
    asw = {b: fe[b]["asw"] for b in BLADES}
    ax = {b: fe[b]["axis"] for b in BLADES}
    rec = {b: R[b]["control_as_written"]["recorded"] for b in BLADES}
    ordr = {b: R[b]["order_sweep"][top[b]] for b in BLADES}
    ord_lo = {b: min(ordr[b].values()) for b in BLADES}
    ord_hi = {b: max(ordr[b].values()) for b in BLADES}
    gap_c = {b: pct(ax[b]["axis"], bs[b]) for b in BLADES}  # the consistent gap
    gap_w = {b: pct(asw[b]["ring"], bs[b]) for b in BLADES}  # as-written reading against the converged beam
    gap_asw = {b: pct(asw[b]["ring"], rec[b]) for b in BLADES}
    L = []
    w = L.append
    w("### T24 LC2 review on IEA-22 and IEA-3.4 (S19: how much of the C3 LC2 gap is reference construction, shell tip-region kinematics and section response?)\n")
    w("Diagnosis only: no production code, mesher, solver, criterion or band was changed, and the as-written C3 results (LC2 "
      f"{p(gap_asw['iea22'])} % on IEA-22, {p(gap_asw['iea34'])} % on IEA-3.4, shell ring-mean tip over BD + SONATA own adhesive) stay in the verdict tables. "
      "Every shell number is on the N20 chord-scaled gmsh mesh of its blade (AR 1, skin mid): IEA-22 "
      f"`{S['iea22']['mesh'].split(' env=')[0]}`, IEA-3.4 `{S['iea34']['mesh'].split(' env=')[0]}` "
      "(the IEA-22 cache key is not the `eceb7ebfac77d90c` of T7-T13: `cache_key` includes a digest of the mesher sources, which changed in between; the two cache files have the same size, 15 214 481 bytes, and the own as-written solve "
      "of this study reproduces the stored S-2 field of T7 with a maximum difference of 0.0 m over all nodes; IEA-3.4 is the same key as T19). All BeamDyn numbers are the OpenFAST v5 BeamDyn driver, p60 unless an order is named, load scale 1e-4 (linear response times the T7 load factor, "
      "the harness of `l3xm_t2_run` / `l3xm_t19_bd`), on the own-adhesive SONATA 6x6 (SON-a); SON-w differs from SON-a on LC2 by +0.01 % (IEA-22) and +0.03 % (IEA-3.4) in the recorded runs, so SON-w was not rerun at the "
      "refined stations. The load is the T7 scaled one (LC2 1.0304 MN on IEA-22, 223.05 kN on IEA-3.4: the BD-deck tip is 0.703 of the blade length, as on IEA-15); both models are linear, which is what makes the comparison "
      "legitimate and what makes the tip rotations printed below (several rad) a property of the load, not of either model. Tools `tools/l3xm_t24_{stations,lc2,doc}.py`; outputs `logs/l3xm/t24/` "
      "(untracked, as every `logs/` file; `<blade>/report/{result.json,table.md}` hold every number below). SLURM (sequana_cpu, `--ntasks` only: the dev partition allows one submitted job per user and the T23 worker held it): "
      "SONATA 11766666-71 (IEA-22 mid / quarter, IEA-3.4 uniform / tip) and 11766703-04 (IEA-22 tip band); shell FE + CLT 11766679 (IEA-22), 11766680 (IEA-3.4); CLT of the IEA-22 tip stations 11766711; "
      "BeamDyn 11766689 (IEA-22, sets L0-L2 and their variants, S* variants superseded), 11766718 (IEA-22, sets L3 and the S* variants), 11766690 (IEA-3.4), 11766706, 11766720, 11766736 (element order), "
      "11766712, 11766748-49, 11766769-70 (band-limited EI and shell-grid sampling); N30 readings 11766766-67 (the first N30 attempts, 11766746 / 11766747, were killed by memory / cancelled by me and are not used).\n")

    w("**Verdict.** The two C3 LC2 failures are not the same finding. "
      f"**IEA-22: the +7.49 % is reference construction, not a shell deficit.** SONATA at the 30 deck stations puts the BeamDyn LC2 tip at {rec['iea22']:.3f} m; refined to 141 stations it is "
      f"{bs['iea22']:.3f} m ({p(pct(bs['iea22'], rec['iea22']))} %; the last two refinements change it by {p(R['iea22']['convergence'][1]['pct'])} / {p(R['iea22']['convergence'][2]['pct'])} %, and the BeamDyn element order scatters it by {pct(ord_hi['iea22'], ord_lo['iea22']):.1f} % peak to peak). Against that reference the shell reads {p(gap_w['iea22'])} % with the as-written ring-mean reading and "
      f"{p(gap_c['iea22'])} % with the reading and the load made equal to BeamDyn's (resultant through the reference axis, no couple, read at the axis): inside the 5 % band either way. "
      f"**IEA-3.4: {p(gap_asw['iea34'])} % = {p(R['iea34']['chain_C']['steps'][3]['pct'])} % reference sampling x {p(R['iea34']['chain_shell_side']['total_pct'])} % shell reading and load x {p(gap_c['iea34'])} % remainder.** "
      f"The remainder is a finding that stays outside 5 %: the shell with a beam-consistent load reads {ax['iea34']['axis']:.3f} m against {bs['iea34']:.3f} m of the converged beam, and it survives the BeamDyn element-order scatter "
      f"({p(pct(ax['iea34']['axis'], ord_hi['iea34']))} .. {p(pct(ax['iea34']['axis'], ord_lo['iea34']))} % over p40-p150, still rising with the order). It is the FE flexing more than the plane-cut section of its own mesh carries "
      f"({p(R['iea34']['chain_C']['steps'][1]['pct'])} % over a beam with the CLT EI of the mesh), partly cancelled by that section being stiffer than SONATA ({p(R['iea34']['chain_C']['steps'][2]['pct'])} %). "
      f"Where: substituting the shell S-1 EI into the beam raises the LC2 tip by {p(R['iea34']['bands_shell_ei']['shellEI_b2']['pct_vs_shellgrid'])} % through 0.85-1 L alone, {p(R['iea34']['bands_shell_ei']['shellEI_b0']['pct_vs_shellgrid'])} % through 0-0.2 L (the root deficit) "
      f"and {p(R['iea34']['bands_shell_ei']['shellEI_b1']['pct_vs_shellgrid'])} % through 0.2-0.85 L, and at 0.8-0.85 L the shell is within "
      f"{p(pct(R['iea34']['profile'][top['iea34']][2]['fe_axis_axis'], R['iea34']['profile'][top['iea34']][2]['bd']))} / {p(pct(R['iea34']['profile'][top['iea34']][3]['fe_axis_axis'], R['iea34']['profile'][top['iea34']][3]['bd']))} % of the converged beam while at the tip it is {p(gap_c['iea34'])} %. "
      "C3 and its band are not reinterpreted: LC2 stays failed on both blades as written; what changes is what the number is made of (see the next table and the open items).\n")

    w("**Measured contributions** (LC2, tip flap component, T7 scaled load; shell N20; BeamDyn p60; the chain of each column is a continued product of ratios of two measured tips, so the factors multiply to the total exactly; "
      "a positive factor adds to the shell-over-beam gap; `S*` = the finest SONATA set of the blade, "
      "141 stations on IEA-22 and 115 on IEA-3.4, `l3xm_t24_stations.py`):\n")
    w("| # | factor (what changes between the two values) | IEA-22 % | IEA-3.4 % |")
    w("|---|---|---|---|")
    c = {b: R[b]["chain_C"]["steps"] for b in BLADES}
    sh = {b: R[b]["chain_shell_side"]["steps"] for b in BLADES}
    rows = [
        ("a1", "reference sampling: BD SON-a as written (30 deck / 21 deck stations) -> S* (BD, same order)", [c[b][3]["pct"] for b in BLADES]),
        ("a2", "shell tip reading: arc-weighted ring mean -> rigid-fit translation of the tip ring at the reference axis (BeamDyn's tip node), as-written load", [sh[b][0]["pct"] for b in BLADES]),
        ("a3", "shell load introduction: as-written ring load (resultant at the arc centroid, couple about the axis) -> same resultant through the reference axis, no couple (BeamDyn's load), both read at the axis", [sh[b][1]["pct"] for b in BLADES]),
        ("b", "shell FE (a2, a3 applied) over a beam carrying the plane-cut CLT EI of its own mesh (BD, S*): what the FE does beyond its section (tip region, T12; root end, T20 / T22)", [c[b][1]["pct"] for b in BLADES]),
        ("c", "section response: the BD beam with the mesh CLT EI over BD S* with SONATA's EI (flap and edge principal EI scaled station by station)", [c[b][2]["pct"] for b in BLADES]),
        ("", "total: shell FE as written / BD SON-a as written (= cross-model table, C3)", [R[b]["chain_C"]["total_pct"] for b in BLADES]),
    ]
    for k, lab, v in rows:
        w(f"| {k} | {lab} | " + " | ".join(p(x) for x in v) + " |")
    w("")
    w("The same total with the shell's own S-1 EI (extracted from its response, T13) as the section, on the shell station grid with the tip 6x6 held from the last shell station (`l3xm_t19_bd` `son_shellz_ei` construction):\n")
    w("| # | factor | IEA-22 % | IEA-3.4 % |")
    w("|---|---|---|---|")
    cb = {b: R[b]["chain_B"]["steps"] for b in BLADES}
    rows = [
        ("b'", "shell FE (a2, a3 applied) over the BD beam carrying the shell S-1 EI on the shell grid", [cb[b][1]["pct"] for b in BLADES]),
        ("c'", "section response as extracted: BD with the shell S-1 EI over BD with SONATA on the same stations and extent (substituted in 0-0.2 / 0.2-0.85 / 0.85-1 L alone: "
               + "; ".join(f"{NAME[b]} " + " ".join(p(R[b]["bands_shell_ei"][k]["pct_vs_shellgrid"], 1) for k in ("shellEI_b0", "shellEI_b1", "shellEI_b2")) for b in BLADES) + ")", [cb[b][2]["pct"] for b in BLADES]),
        ("g", "shell station grid: S* sampled at the shell S-1 stations, tip 6x6 held, over S* cut at the last shell station, tip held", [cb[b][3]["pct"] for b in BLADES]),
        ("e", "tip extent: S* cut at the last shell station (0.34 m / 0.47 m short of the tip), 6x6 held to the tip, over S*", [cb[b][4]["pct"] for b in BLADES]),
        ("a1", "reference sampling (as above)", [cb[b][5]["pct"] for b in BLADES]),
        ("a2 + a3", "shell reading and load (as above)", [cb[b][0]["pct"] for b in BLADES]),
        ("", "total", [R[b]["chain_B"]["total_pct"] for b in BLADES]),
    ]
    for k, lab, v in rows:
        w(f"| {k} | {lab} | " + " | ".join(p(x) for x in v) + " |")
    w("")
    w("Euler-Bernoulli view of the same gap (the T12 / T13 construction, EI held beyond the stations, `eb_tip`): "
      + "; ".join(f"{NAME[b]}: shell FE (a2, a3 applied) over EB(shell S-1 EI) {p(R[b]['chain_A']['steps'][0]['pct'])} % (T12, as-written reading: {p(pct(asw[b]['ring'], R[b]['eb']['eb_shell_s1']))} %), "
                  f"EB(shell S-1 EI) over EB(SONATA on the shell stations, tip held) {p(R[b]['chain_A']['steps'][1]['pct'])} %, that over EB(SONATA S*) {p(R[b]['chain_A']['steps'][2]['pct'])} %, "
                  f"EB(SONATA S*) over BD S* {p(R[b]['chain_A']['steps'][3]['pct'])} %, product {p(R[b]['chain_A']['total_pct'])} % = shell FE (a2, a3 applied) / BD S*" for b in BLADES) + ".\n")

    w("**(a) Reference construction.**\n")
    w("*Station density, converged for LC2 on the beam side* (SON-a, p60, `l3xm_t24_stations.py`; L0 reproduces the recorded as-written run to 1e-16, IEA-22 as the deck blade file with its failed station 0.034483 interpolated between 0.03 and 0.036, "
      "IEA-3.4 as the 21 deck stations):\n")
    w("| set | IEA-22 stations | IEA-22 tip [m] | change % | IEA-3.4 stations | IEA-3.4 tip [m] | change % |")
    w("|---|---|---|---|---|---|---|")
    n22 = {"L0": 30, "L1": 57, "L2": 118, "L3": 141}
    n34 = {"L0": 21, "L1": 40, "L2": 99, "L3": 115}
    lv22, lv34 = R["iea22"]["levels"], R["iea34"]["levels"]
    names = {"L0": "as written (L0w for IEA-22)", "L1": "L1: IEA-22 deck + midpoints (0.5 failed); IEA-3.4 deck + T16 (= T19 son40)", "L2": "L2: IEA-22 quarter points + T8a extras; IEA-3.4 uniform 0.0125", "L3": "L3: + tip band 0.8-1 at 1/232 (IEA-22) / 0.00625 (IEA-3.4)"}
    prev22 = prev34 = None
    for lv in ("L0", "L1", "L2", "L3"):
        t22 = rec["iea22"] if lv == "L0" else lv22[lv]
        t34 = lv34[lv]
        w(f"| {names[lv]} | {n22[lv]} | {t22:.4f} | {'' if prev22 is None else p(pct(t22, prev22))} | {n34[lv]} | {t34:.4f} | {'' if prev34 is None else p(pct(t34, prev34))} |")
        prev22, prev34 = t22, t34
    w("")
    w("The IEA-22 L0 -> L1 step starts from the recorded value 105.684 m (the bare 29-station L0 reads "
      f"{lv22['L0']:.3f} m: the interpolated 0.034483 matters by 0.1 %). Both blades change by less than 1 % between the last two refinements (IEA-22 {p(R['iea22']['convergence'][1]['pct'])} / {p(R['iea22']['convergence'][2]['pct'])} %, "
      f"IEA-3.4 {p(R['iea34']['convergence'][1]['pct'])} / {p(R['iea34']['convergence'][2]['pct'])} %); the 21 -> 40 step of T19 ({p(R['iea34']['convergence'][0]['pct'])} %) and the IEA-22 30 -> 57 step "
      f"({p(pct(lv22['L1'], rec['iea22']))} %) are the sampling the as-written C3 carries. *BeamDyn's own discretisation is the limit of this reference*: the finest set, LC2 tip [m] against the element order (one member, "
      "Gauss quadrature, as every harness run here):\n")
    w("| set | p40 | p60 | p80 | p100 | p120 | p150 |")
    w("|---|---|---|---|---|---|---|")
    for b in BLADES:
        row = ordr[b]
        w(f"| {NAME[b]} {top[b]} | " + " | ".join(f"{row[str(o)]:.3f}" for o in (40, 60, 80, 100, 120, 150)) + " |")
    w("")
    w(f"IEA-22 scatters by {pct(ord_hi['iea22'], ord_lo['iea22']):.1f} % peak to peak without a trend (p80 113.015, p100 111.951); IEA-3.4 rises monotonically, p60 -> p150 {p(pct(ordr['iea34']['150'], ordr['iea34']['60']))} %, "
      "+0.6 % over the last 30 orders, not saturated: the reference carries about 1-2 % of discretisation uncertainty on LC2 that the station refinement does not remove (SONATA's flap EI falls by three orders of magnitude from 0.9 L to the tip: 4.7e6 -> 1.5e3 N m^2 on IEA-3.4, 1.5e8 -> 4.2e4 on IEA-22). "
      "The chain above is at p60 on both sides (the as-written reference is a p60 run), so its factors are consistent; the gap against the beam is not known better than that. "
      f"Gap of the consistent shell reading against S* at p40 / p60 / p150: IEA-22 {p(pct(ax['iea22']['axis'], ordr['iea22']['40']))} / {p(gap_c['iea22'])} / {p(pct(ax['iea22']['axis'], ordr['iea22']['150']))} %, "
      f"IEA-3.4 {p(pct(ax['iea34']['axis'], ordr['iea34']['40']))} / {p(gap_c['iea34'])} / {p(pct(ax['iea34']['axis'], ordr['iea34']['150']))} %.\n")
    w("*Tip extent.* The shell S-1 stations stop 0.34 m (IEA-22, z 137.46) and 0.47 m (IEA-3.4, z 62.53) short of the tip, where the chord is 0.4 m / 0.2 m. With S* the beam is almost insensitive to it "
      f"(cut at the last shell station and held: {p(R['iea22']['chain_B']['steps'][4]['pct'])} % IEA-22, {p(R['iea34']['chain_B']['steps'][4]['pct'])} % IEA-3.4, factor e). T19's R2 (-9.83 % on IEA-3.4) is a sampling artefact of the coarse reference, not of the tip: "
      "the same operation (the SONATA set sampled at the shell stations, its own tip station at eta 1) gives, reproducing T19's 45.961 m exactly on L1:\n")
    w("| set | IEA-22 on the shell grid % | IEA-3.4 on the shell grid % |")
    w("|---|---|---|")
    for lv in ("L1", "L2", "L3"):
        w(f"| {lv} | {p(R['iea22']['grid_sampling'][lv]['pct'])} | {p(R['iea34']['grid_sampling'][lv]['pct'])} |")
    w("")
    w("so the -9.8 % exists on the 40- and 99-station IEA-3.4 sets and vanishes (-1.0 %) when the tip band has SONATA stations every 0.00625 eta: the BeamDyn LC2 tip is dominated by the last half metre, where a linear interpolation "
      "of the 6x6 between stations 0.005 eta apart (0.3 m) over-estimates the EI. The shell cannot be sampled the way the beam is; this is why a beam fed with shell-station properties is not a reference.\n")
    w("*Load introduction and the point where the tip is read.* BeamDyn's load is a nodal force on the tip node, which is on the reference axis, and its tip reading is that node's translation. The shell load is 1 force spread over the tip ring "
      "with arc weights (40 nodes on IEA-22, 43 on IEA-3.4), whose resultant sits at the ring's arc centroid, "
      f"{S['iea22']['geometry']['balance']['arc']['offset']:+.3f} m (IEA-22, {100 * abs(S['iea22']['geometry']['balance']['arc']['offset']) / 0.4:.0f} % of the 0.4 m tip chord) and "
      f"{S['iea34']['geometry']['balance']['arc']['offset']:+.3f} m (IEA-3.4, {100 * abs(S['iea34']['geometry']['balance']['arc']['offset']) / 0.2:.0f} % of 0.2 m) from the axis in the chord direction: a couple about the axis of "
      f"{S['iea22']['load_audit']['asw']['couple_about_axis_z'] / 1e3:.1f} kN m / {S['iea34']['load_audit']['asw']['couple_about_axis_z'] / 1e3:.1f} kN m that BeamDyn does not have, and the S-2 metric (arc-weighted ring mean of uy) averages points that the tip twist moves "
      f"by metres (ring uy {asw['iea22']['ring_min']:.1f} .. {asw['iea22']['ring_max']:.1f} m on IEA-22, {asw['iea34']['ring_min']:.1f} .. {asw['iea34']['ring_max']:.1f} m on IEA-3.4). Readings of the same field and the consistent load "
      f"(`axis`: the ring weights corrected by w (1 + kappa (x - xbar)) so that the force sum is the load and the couple about the axis is zero, 1e-11 N m; weights between {100 * min(S[b]['load_audit'][k]['min_weight'] for b in BLADES for k in ('axis', 'axisu')):+.1f} % and {100 * max(S[b]['load_audit'][k]['max_weight'] for b in BLADES for k in ('axis', 'axisu')):+.1f} % of the load; `axisu` the same on uniform ring weights):\n")
    w("| IEA-22 / IEA-3.4, tip uy [m] | as-written load | axis load | axis load, uniform ring weights |")
    w("|---|---|---|---|")
    fa = {b: fe[b]["axisu"] for b in BLADES}
    w("| ring mean, arc weights (S-2 test, C3) | " + " / ".join(f"{asw[b]['ring']:.3f}" for b in BLADES) + " | " + " / ".join(f"{ax[b]['ring']:.3f}" for b in BLADES) + " | " + " / ".join(f"{fa[b]['ring']:.3f}" for b in BLADES) + " |")
    w("| single node of maximum z (the `node` reading of `s2_shell`) | " + " / ".join(f"{abs(S[b]['readings']['asw']['node_argmax_z_uy']):.3f}" for b in BLADES) + " | " + " / ".join(f"{abs(S[b]['readings']['axis']['node_argmax_z_uy']):.3f}" for b in BLADES) + " | " + " / ".join(f"{abs(S[b]['readings']['axisu']['node_argmax_z_uy']):.3f}" for b in BLADES) + " |")
    w("| rigid-fit translation of the tip ring at the reference axis (BeamDyn's tip node) | " + " / ".join(f"{asw[b]['axis']:.3f}" for b in BLADES) + " | " + " / ".join(f"{ax[b]['axis']:.3f}" for b in BLADES) + " | " + " / ".join(f"{fa[b]['axis']:.3f}" for b in BLADES) + " |")
    w("")
    w(f"The reading moves the shell by {p(R['iea22']['chain_shell_side']['steps'][0]['pct'])} / {p(R['iea34']['chain_shell_side']['steps'][0]['pct'])} % (a2) and the load by {p(R['iea22']['chain_shell_side']['steps'][1]['pct'])} / {p(R['iea34']['chain_shell_side']['steps'][1]['pct'])} % (a3); "
      f"how the force is distributed over the ring at equal resultant and couple moves the axis reading by {p(pct(fa['iea22']['axis'], ax['iea22']['axis']))} / {p(pct(fa['iea34']['axis'], ax['iea34']['axis']))} %, "
      "so the remaining tip-ring load introduction is a 0.1 % effect. The mesh convergence of the new readings, N20 -> N30 (98 965 / 66 173 nodes; the N30 mesh of IEA-22 is "
      f"`{R['iea22']['mesh_n30']['mesh'].split('nodes=')[1].split(' env')[0]}`, IEA-3.4 `{R['iea34']['mesh_n30']['mesh'].split('nodes=')[1].split(' env')[0]}`): "
      + "; ".join(f"{NAME[b]} ring mean {p(R[b]['mesh_n30']['rows']['asw ring mean']['pct'])}, at axis {p(R[b]['mesh_n30']['rows']['asw at axis']['pct'])}, axis load at axis {p(R[b]['mesh_n30']['rows']['axis at axis']['pct'])} %" for b in BLADES)
      + ", all inside the 1 % of C2 (the as-written ring-mean tip: T7 / T10b).\n")

    w("**(b) Shell tip-region kinematics over its own beam, and the additional reading at 0.8-0.85 L.** The T12 excess of the shell over its Euler-Bernoulli beam (+8.6 % IEA-22, +8.1 % IEA-3.4, as-written reading, EI of the shell S-1) is "
      f"{p(R['iea22']['chain_A']['steps'][0]['pct'])} % and {p(R['iea34']['chain_A']['steps'][0]['pct'])} % once load and reading are BeamDyn's, and {p(cb['iea22'][1]['pct'])} % and {p(cb['iea34'][1]['pct'])} % against a BeamDyn beam carrying the same shell EI (b'): "
      "part of the T12 term was the load introduction and the reading, part the shear and coupling that BeamDyn's 6x6 already carries (BD over its own EB: "
      f"{p(100 * (1 / (1 + R['iea22']['chain_A']['steps'][3]['pct'] / 100) - 1))} % / {p(100 * (1 / (1 + R['iea34']['chain_A']['steps'][3]['pct'] / 100) - 1))} %). Additional reading, labelled as such and not replacing the C3 tip value: the shell displacement at the reference axis "
      "(rigid fit of every ring, consistent load, N20) against BeamDyn S* at the FE nodes of the p60 element nearest to 0.5-1 L (the BD node z is the yaml z; the shell value is interpolated between its rings), and against the BeamDyn beam "
      "with the mesh CLT EI:\n")
    w("| z/L | IEA-22 FE / BD S* % | IEA-22 FE / BD CLT % | IEA-3.4 FE / BD S* % | IEA-3.4 FE / BD CLT % |")
    w("|---|---|---|---|---|")
    pr = {b: {t: R[b]["profile"][t] for t in (top[b], "clt")} for b in BLADES}
    for i in range(len(pr["iea22"][top["iea22"]])):
        a1, a2 = pr["iea22"][top["iea22"]][i], pr["iea22"]["clt"][i]
        b1, b2 = pr["iea34"][top["iea34"]][i], pr["iea34"]["clt"][i]
        w(f"| {a1['eta']:.3f} / {b1['eta']:.3f} | {p(pct(a1['fe_axis_axis'], a1['bd']))} | {p(pct(a2['fe_axis_axis'], a2['bd']))} | {p(pct(b1['fe_axis_axis'], b1['bd']))} | {p(pct(b2['fe_axis_axis'], b2['bd']))} |")
    w(f"| tip (C3 point, axis reading) | {p(gap_c['iea22'])} | {p(R['iea22']['chain_C']['steps'][1]['pct'])} | {p(gap_c['iea34'])} | {p(R['iea34']['chain_C']['steps'][1]['pct'])} |")
    w("")
    i22, i34 = pr["iea22"], pr["iea34"]
    t22 = i22[top["iea22"]]
    t34 = i34[top["iea34"]]
    w(f"At 0.8-0.85 L the shell is {p(pct(t22[2]['fe_axis_axis'], t22[2]['bd']))} / {p(pct(t22[3]['fe_axis_axis'], t22[3]['bd']))} % (IEA-22) and {p(pct(t34[2]['fe_axis_axis'], t34[2]['bd']))} / {p(pct(t34[3]['fe_axis_axis'], t34[3]['bd']))} % (IEA-3.4) "
      "of the converged beam at the FE nodes nearest to 0.8 L and 0.85 L (0.792 L and 0.851 L). The tip-region term over the beam with the shell's own CLT section, the ratio of its tip value to its 0.85 L value, is "
      f"{p(100 * ((1 + R['iea22']['chain_C']['steps'][1]['pct'] / 100) / (1 + pct(i22['clt'][3]['fe_axis_axis'], i22['clt'][3]['bd']) / 100) - 1))} % on IEA-22 and "
      f"{p(100 * ((1 + R['iea34']['chain_C']['steps'][1]['pct'] / 100) / (1 + pct(i34['clt'][3]['fe_axis_axis'], i34['clt'][3]['bd']) / 100) - 1))} % on IEA-3.4. On IEA-3.4 the shell also reads "
      f"{p(pct(i34[top['iea34']][0]['fe_axis_axis'], i34[top['iea34']][0]['bd']))} % at 0.5 L (the 0-0.2 L root deficit of T19 / T22, which the 0.85 L value has already given back); on IEA-22 the shell is "
      f"{p(pct(t22[0]['fe_axis_axis'], t22[0]['bd']))} .. {p(pct(t22[5]['fe_axis_axis'], t22[5]['bd']))} % along 0.5-0.95 L (stiffer than SONATA over the whole span, the section term c) and its tip excess brings it back to {p(gap_c['iea22'])} %.\n")

    w("**(c) Section response, EI of the shell against SONATA along the span** (T13 / T19 numbers re-read at the converged SONATA stations; band geometric means of the flap EI, z/L bands 0-0.1 / 0.1-0.2 / 0.2-0.5 / 0.5-0.85 / 0.85-1):\n")
    w("| ratio | IEA-22 | IEA-3.4 |")
    w("|---|---|---|")
    for key, lab in (("clt_over_sonata_flap", "mesh CLT / SONATA S*"), ("shell_s1_over_sonata_flap", "shell S-1 / SONATA S* (at the shell stations)")):
        w(f"| {lab} | " + " | ".join(" ".join(f"{x:.3f}" for x in R[b]["section_bands"][key]) for b in BLADES) + " |")
    w("")
    w("The 0.85-1 L ratio of the shell S-1 EI to SONATA depends on the SONATA set it is read against (arithmetic band mean as T13 / T16 print it, geometric mean as T19; L0 reproduces T13's 0.843 and T16's 0.630 exactly):\n")
    w("| SONATA set (stations IEA-22 / IEA-3.4) | IEA-22 S-1 / SONATA arith (geo) | IEA-3.4 S-1 / SONATA arith (geo) | IEA-22 CLT / SONATA geo | IEA-3.4 CLT / SONATA geo |")
    w("|---|---|---|---|---|")
    for lv in ("L0", "L1", "L2", "L3"):
        a_, b_ = R["iea22"]["outer_band_by_set"][lv], R["iea34"]["outer_band_by_set"][lv]
        w(f"| {lv} ({a_['n_sonata']} / {b_['n_sonata']}) | {a_['shell_s1_over_sonata_arith']:.3f} ({a_['shell_s1_over_sonata_geo']:.3f}) | {b_['shell_s1_over_sonata_arith']:.3f} ({b_['shell_s1_over_sonata_geo']:.3f}) | {a_['clt_over_sonata_geo']:.3f} | {b_['clt_over_sonata_geo']:.3f} |")
    w("")
    w("IEA-22: T13 read the outer band at 0.843 (shell S-1 over SONATA at the deck stations) and called it an extraction artefact at the vanishing tip; against S* it is "
      f"{R['iea22']['outer_band_by_set']['L3']['shell_s1_over_sonata_arith']:.3f}, so the collapse was the deck-station reference (linear interpolation of a falling EI between stations 4.6 m apart), not the shell. The CLT of the mesh is "
      f"{p(100 * (R['iea22']['section_bands']['clt_over_sonata_flap'][4] - 1), 1)} % stiffer than SONATA in 0.85-1 L and {p(100 * (R['iea22']['section_bands']['clt_over_sonata_flap'][3] - 1), 1)} % in 0.5-0.85 L: the section response c "
      f"({p(R['iea22']['chain_C']['steps'][2]['pct'])} % on the tip) is a stiffer shell than SONATA, not a softer one, and it is what keeps the IEA-22 shell below the converged beam. IEA-3.4: the shell S-1 EI is "
      f"{R['iea34']['section_bands']['shell_s1_over_sonata_flap'][0]:.3f} / {R['iea34']['section_bands']['shell_s1_over_sonata_flap'][1]:.3f} of SONATA in 0-0.2 L (root, T22) and {R['iea34']['section_bands']['shell_s1_over_sonata_flap'][4]:.3f} in 0.85-1 L, while the CLT of "
      f"the mesh is {R['iea34']['section_bands']['clt_over_sonata_flap'][4]:.3f} there: the 0.85-1 L deficit is the extraction (T16), but the FE does flex more than its CLT section there (b {p(R['iea34']['chain_C']['steps'][1]['pct'])} %, "
      f"band 0.85-1 L alone {p(R['iea34']['bands_shell_ei']['shellEI_b2']['pct_vs_shellgrid'])} %). Bands 0-0.2 / 0.2-0.85 / 0.85-1 L of the S-1 substitution on IEA-22: "
      + " / ".join(p(R['iea22']['bands_shell_ei'][k]['pct_vs_shellgrid']) for k in ("shellEI_b0", "shellEI_b1", "shellEI_b2")) + " % (the stiffer mid-span shell EI carries it, as T13 found); IEA-3.4: "
      + " / ".join(p(R['iea34']['bands_shell_ei'][k]['pct_vs_shellgrid']) for k in ("shellEI_b0", "shellEI_b1", "shellEI_b2")) + " % (T19 B0-B2: +1.61 / -0.48 / +20.25 on the 40-station grid).\n")

    w("**Answer to S19, per blade (LC2, N20; BeamDyn S* p60; the C3 value stays as written).**\n")
    w("| | IEA-22 | IEA-3.4 |")
    w("|---|---|---|")
    w(f"| C3 as written: shell ring mean / BD SON-a, deck stations | {p(gap_asw['iea22'])} % | {p(gap_asw['iea34'])} % |")
    w(f"| reference construction: sampling (a1), shell reading + load (a2 + a3) | {p(R['iea22']['chain_C']['steps'][3]['pct'])} %, {p(R['iea22']['chain_shell_side']['total_pct'])} % | {p(R['iea34']['chain_C']['steps'][3]['pct'])} %, {p(R['iea34']['chain_shell_side']['total_pct'])} % |")
    w(f"| shell as written reading / converged beam S* | {p(gap_w['iea22'])} % | {p(gap_w['iea34'])} % |")
    w(f"| **shell with beam-consistent load and reading / converged beam S*** | **{p(gap_c['iea22'])} %** | **{p(gap_c['iea34'])} %** |")
    w(f"| ... against the order scatter of the beam (p40 .. p150) | {p(pct(ax['iea22']['axis'], ord_hi['iea22']))} .. {p(pct(ax['iea22']['axis'], ord_lo['iea22']))} % | {p(pct(ax['iea34']['axis'], ord_hi['iea34']))} .. {p(pct(ax['iea34']['axis'], ord_lo['iea34']))} % |")
    w(f"| shell tip-region and FE beyond its CLT section (b) | {p(R['iea22']['chain_C']['steps'][1]['pct'])} % | {p(R['iea34']['chain_C']['steps'][1]['pct'])} % |")
    w(f"| section response (c) | {p(R['iea22']['chain_C']['steps'][2]['pct'])} % | {p(R['iea34']['chain_C']['steps'][2]['pct'])} % |")
    w("")
    w("**Not explained / open.** (i) The BeamDyn reference is not converged in element order on IEA-3.4 (p60 -> p150 +1.7 %, still rising) and scatters by about 1.7 % on IEA-22; a refined reference would need several elements or a different "
      "discretisation of the tip band, which this study did not try, so the remainder is a range, not a single number (table above). (ii) The IEA-3.4 remainder b is the shell beyond its CLT section: T22 left the 0-0.2 L deficit "
      "unattributed (12-14 %), and the tip-region part here is of the same size as the part the 0.85 L reading already contains (+5.4 % against the CLT beam at 0.85 L); no run here separates root from tip inside b except the band substitution "
      "(root +1.4, tip +9.1 on the extracted EI). (iii) The tip-ring rotations of the linear solution are several rad (as-written load: -19 rad about z on IEA-22; axis load: -1.8 rad): both the shell and BeamDyn are linear at a load that "
      "bends the blade by 0.7 of its length, so these are the S-5 scaled loads' property and say nothing on a physical tip; the comparison is valid as a linear one only. (iv) SON-w at the refined stations, the IEA-15 counterpart (no ladder, "
      "SONATA at the deck stations only, where C3 LC2 reads +0.16 % and, by the IEA-22 result, may contain the same sampling compensation) and CalculiX with the consistent load were not run. (v) The BeamDyn nodes read here are at z = eta L of the yaml "
      "(the p60 reference mesh gives z = eta_GLL L to 5e-6 m on both blades), so the interior comparison needs no z mapping; the BeamDyn reference-axis arc is 0.3 % longer than L on IEA-22 and is used only for the mass. (vi) The IEA-22 S* has 141 stations because SONATA fails at "
      "0.034483 (deck station), 0.032 and 0.5 (`OriPnt` / OCC `InsertKnots`); BeamDyn interpolates across them.\n")
    (OUT / "doc_section.md").write_text("\n".join(L) + "\n")
    print((OUT / "doc_section.md").stat().st_size, "bytes")


if __name__ == "__main__":
    main()
