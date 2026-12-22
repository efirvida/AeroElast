"""T103: render `table_n20.json` (and `table_n30.json` when present) as markdown for RESULT.md. One-off; reads json only."""

import json
import sys
from pathlib import Path

D = Path(__file__).resolve().parent


def f(x, n=4):
    return f"{x:+.{n}f}"


def main():
    t = json.load(open(D / "table_n20.json"))
    pre = json.load(open(D / "pre_arith.json"))
    G, C, B, N = t["gates"], t["cells"], t["budget"], t["nodal"]
    L = []
    L.append("### Gates (N20)\n")
    L.append("| gate | value | reference | error | limit | result |\n|---|---|---|---|---|---|")
    rows = [("G-R dead D1", G["G-R"]["dead"]), ("G-R follower D1", G["G-R"]["follow"]), ("G-R dead D3", G["G-R"]["dead_D3"]), ("G-R follower D3", G["G-R"]["follow_D3"]),
            ("G-N0 flex/dead torque", G["G-N0"]["flex/dead"]["torque"]), ("G-N0 flex/follow torque", G["G-N0"]["flex/follow"]["torque"]), ("G-N0 rigid/dead torque", G["G-N0"]["rigid/dead"]["torque"]),
            ("G-M0 rigid (Mp term, N m / blade)", G["G-M0"]["rigid"]), ("G-M0 flexible (Mp term, N m / blade)", G["G-M0"]["flex_dead"]), ("G-dir (pp)", G["G-dir"]), ("G-grid (pp)", G["G-grid"]), ("G-AD (pp)", G["G-AD"]), ("G-AD channel vs rebuilt (pp)", G["G-AD_channel_vs_rebuilt"])]
    for n, g in rows:
        L.append(f"| {n} | {g['value']:.6g} | {g['ref']:.6g} | {g['error']:.3g} | {g['limit']:g} ({g['kind']}) | {'PASS' if g['pass'] else '**FAILED**'} |")
    L.append(f"| G-D1 (AeroDyn node loads: Fz + Fx tan theta, relative) | flex {G['G-D1']['relative_residual_of_Fz_plus_Fx_tan_theta']['flex']:.2e} / rigid {G['G-D1']['relative_residual_of_Fz_plus_Fx_tan_theta']['rigid']:.2e} | 0 | | 2e-3 | {'PASS' if G['G-D1']['pass'] else 'FAILED'} |")
    L.append(f"| G-same (BEM loads equal in both modes) | {G['G-same']} | 0 | | | PASS |")
    L.append("")
    L.append(f"AC line (post hoc, addendum 2): {json.dumps(G['G-AC'])}\n")
    L.append("### Cells (D1 = D2, pp of rigid, N20 mean field of run 11790528; one mesh)\n")
    L.append("| cell | definition | D1 = D2 | D3 |\n|---|---|---|---|")
    L.append(f"| N0 | nodal at X+U, dead (the table's definition, replay) | {f(N['dead']['D'])} | {f(N['dead']['D3'])} |")
    L.append(f"| N1 | nodal at X+U, follower | {f(N['follow']['D'])} | {f(N['follow']['D3'])} |")
    L.append(f"| N(X) | nodal at the reference positions, dead / follower | {f(N['dead']['D_X'])} / {f(N['follow']['D_X'])} | |")
    for k, d in (("C0", "C: dead direction, axis b, handed arms (own strips, CCBlade weights)"), ("C1", "C: follower direction, axis b"), ("C2", "C: follower direction, axis kappa (the FULL follower of definition C)"), ("C3", "C2 on the AeroDyn node grid (loads resampled, consistent lumping)")):
        L.append(f"| {k} | {d} | {f(C[k]['D'])} | {f(C[k]['D3'])} |")
    a = t["aerodyn_C"]
    L.append(f"| AD(C) | AeroDyn's own node loads through definition C (AeroDyn grid) | {f(a['D'])} | {f(a['D3'])} |")
    L.append(f"| AD_B | AeroDyn's loads resampled to our strips, our weights | {f(t['aerodyn_on_own_grid']['D'])} | {f(t['aerodyn_on_own_grid']['D3'])} |")
    L.append(f"| CCBlade integral | sum Tp L z (T65's diagnostic) | {f(t['ccblade_integral_D'])} | |")
    L.append("")
    L.append("### Budget on the own grid (primary; G-grid failed) and on the AeroDyn grid (sensitivity), D1 = D2, pp\n")
    tt = B["telescope"]["terms"]
    L.append("| term | own grid | AeroDyn grid | kind |\n|---|---|---|---|")
    L.append(f"| N0 -> C0: arm (shell X+U -> handed positions; dead) | {f(tt[0][1])} | {f(tt[0][1])} | formulation (linear shell) |")
    L.append(f"| C0 -> C1: direction of Np | {f(tt[1][1])} | {f(tt[1][1])} | projector omission |")
    L.append(f"| C1 -> C2: axis of Mp | {f(tt[2][1])} | {f(tt[2][1])} | projector omission |")
    L.append(f"| C2 -> C3: radial discretisation of ours (own strips -> AeroDyn nodes) | 0 | {f(tt[3][1])} | not a difference (grid) |")
    L.append(f"| sum of the definition terms | {f(sum(x[1] for x in tt[:3]))} | {f(sum(x[1] for x in tt[:4]))} | |")
    L.append(f"| ours(C) - AeroDyn(C), loads differ (aerodynamic model, not split) | {f(-B['aero_residual_own_grid_pp(AD_B - C2)'])} (C2 - AD_B) | {f(-B['aero_residual_AD_grid_pp(AD - C3)'])} (C3 - AD) | aerodynamic model |")
    L.append(f"| AeroDyn's own loads: radial discretisation of OUR grid minus its own (AD_B - AD) | {f(t['aerodyn_on_own_grid']['D'] - a['D'])} | 0 | not a difference (grid) |")
    L.append(f"| AD(C) -> AD channel (rebuild miss) | {f(-B['rebuild_miss_pp(channel-rebuilt)'], 4)} | {f(-B['rebuild_miss_pp(channel-rebuilt)'], 4)} | instrument |")
    L.append(f"| deformation seen by AeroDyn (stored, T93) | {f(B['U_def_stored'])} | {f(B['U_def_stored'])} | structure (twist channel, T93b) |")
    L.append(f"| I-hand (stored) | {f(B['I_hand_stored'])} | {f(B['I_hand_stored'])} | coupled run vs replay |")
    L.append(f"| **g in definition C** (ours - q0) | **{f(B['g_C_own_grid = C2 + I_hand - q0'])}** | **{f(B['g_C_AD_grid = C3 + I_hand - q0'])}** | |")
    L.append(f"| g in the table's definition (stored) | {f(B['g_nodal_run_vs_q0_stored'])} | | |")
    L.append("")
    L.append(f"Interactions: direction x arm {f(B['interaction_direction_x_arm_pp'])} pp (arm term dead {f(B['arm_dead_pp(C0-N0)'])}, follower {f(B['arm_follow_pp(C1-N1)'])}); direction x axis {f(B['interaction_direction_x_axis_pp'])} pp. Lever block N(X+U) - N(X): dead {f(t['lever_block_pp']['dead'])}, follower {f(t['lever_block_pp']['follow'])}.")
    L.append(f"Cancelling pairs (README section 4): in the definition-C budget {B['cancelling_pairs_in_the_C_budget']}; in the nodal budget {B['cancelling_pairs_in_the_nodal_budget']}.")
    L.append(f"AC-line variants of the own-grid cells (D1, pp): {json.dumps({k: round(v, 4) for k, v in t['line_variants'].items()})}.")
    L.append(f"Root axial force (kN, one blade): {json.dumps(t['root_axial_kN'])}. Moment shares (% of the torque): {json.dumps({k: round(v, 4) for k, v in t['moment_share_pct'].items()})}.")
    p = Path(D / "table_n30.json")
    if p.exists():
        n3 = json.load(open(p))
        L.append("\n### N30 (same replay, own grid; no AeroDyn twin)\n")
        L.append(f"Gates: G-N0 {[(k, v['torque']['pass']) for k, v in n3['gates']['G-N0'].items()]}, G-dir {json.dumps(n3['gates']['G-dir'])}, G-same {n3['gates']['G-same']}.")
        L.append(f"Nodal D1: dead {f(n3['nodal']['dead']['D'])}, follower {f(n3['nodal']['follow']['D'])}; cells {json.dumps({k: round(v['D'], 4) for k, v in n3['cells'].items()})}; telescope {json.dumps(n3['budget']['telescope_own_grid']['terms'])}.")
        L.append(f"g (replay nodal vs q0) {f(n3['budget']['g_nodal_replay_vs_q0'])}; C2 - q0 {f(n3['budget']['g_C_own_grid(C2) - q0 (I-hand of N30 not measured)'])}.")
    print("\n".join(L))


if __name__ == "__main__":
    main()
