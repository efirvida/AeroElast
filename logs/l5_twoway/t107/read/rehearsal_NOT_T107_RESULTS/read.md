# REHEARSAL (run 11791380, T68 direction-only follower): plumbing only, NOT T107 results

**GATE FAILED: G-P1 proof.out: T107 PROOF OK, G-P1 case diff: only the two key lines, G-P2 fluid.log construction line of bem.deformed_moment_axis, G-P4 case/fluid.yaml equals the committed one, G-P3 bem_sectional.csv provenance columns, last revolution.** The products are written; the numbers a failed gate guards are NOT read as results.

## Gates

| gate | pass | detail |
|---|---|---|
| G-S job COMPLETED 0:0 | PASS | job 11791380, state COMPLETED/0:0 |
| G-P1 proof.out: T107 PROOF OK | FAIL |  |
| G-P1 case diff: only the two key lines | FAIL | added {"deformed_load_direction": 1, "deformed_moment_axis": 0}, extra_lines [] |
| G-P2 fluid.log construction line of bem.deformed_moment_axis | FAIL | lines 0 |
| G-P4 case/fluid.yaml equals the committed one | FAIL | bytes_run 3198, bytes_committed 3389 |
| G-P3 bem_sectional.csv provenance columns, last revolution | FAIL | windows_read 794, bad [["52.07", "columns"], ["52.08", "columns"], ["52.09", "columns"], ["52.1", "columns"], ["52.11", "columns"]], bad_count 794, min_tip_departure_deg None, limit_deg 5.0 |
| G-H health | PASS | converged 6000 (min 5999), iterations ratio 1.024, non-finite 0, growth 0.9999481352859096, drift power +4.4e-06, thrust +2.1e-06, torque +4.4e-06 (limit 1e-04); CCBlade root failures: unknown (no file) |
| G-R2 rigid twin of the run's keys = the pre-set's replay rigid cell (replay_n20.json) | PASS |  |
| G-R2b rigid twin = the rigid cell of this run's own replay | PASS |  |
| G-T65 measure.json failed_gates | not evaluated | not recorded (older tool) |
| G-T65 flex.json failed_gates | not evaluated | not recorded (older tool) |
| G-T65 table.json failed_gates | not evaluated | not recorded (older tool) |
| G-C G-N0/rigid/dead/torque | PASS | T103 table gate |
| G-C G-N0/rigid/dead/thrust | PASS | T103 table gate |
| G-C G-N0/rigid/follow/torque | PASS | T103 table gate |
| G-C G-N0/rigid/follow/thrust | PASS | T103 table gate |
| G-C G-N0/flex/dead/torque | PASS | T103 table gate |
| G-C G-N0/flex/dead/thrust | PASS | T103 table gate |
| G-C G-N0/flex/follow/torque | PASS | T103 table gate |
| G-C G-N0/flex/follow/thrust | PASS | T103 table gate |
| G-C G-dir | PASS | T103 table gate |
| G-B0a re-read of the ring twist vs the run's csv | PASS | station 0.0013 deg, strips 0.0014 deg |

## Rows against the three q0 columns (N20, ONE mesh; no S6 band: one run)

| id | definition | ours | q0 style 0R (judges; T92 flags) | q0 style 0 (beside) | q0 style 2 (stored, history) | T65 5 % colour (q0 style 2) |
|---|---|---|---|---|---|---|
| P1 | T64 table definition | +15.2499 | +15.274: rel -0.16 % gap -0.0239 **PASS** | +15.262: rel -0.08 % gap -0.0125 **PASS** | +15.255: rel -0.03 % gap -0.0049 **PASS** | PASS |
| P2 | T64 table definition | +19.2627 | +19.293: rel -0.16 % gap -0.0302 **PASS** | +19.278: rel -0.08 % gap -0.0158 **PASS** | +19.269: rel -0.03 % gap -0.0062 **PASS** | PASS |
| P3 | T64 table definition | +2.22264 | +2.175: rel +2.19 % gap +0.0476 **PASS** | +2.1768: rel +2.11 % gap +0.0459 **PASS** | +2.1815: rel +1.89 % gap +0.0412 **PASS** | PASS |
| D1 | nodal at X+U (reported) | -2.40345 | -3.8421: rel -37.44 % gap +1.4386 **resolved+** | -3.9142: rel -38.60 % gap +1.5107 **resolved+** | -3.9618: rel -39.33 % gap +1.5584 **resolved+** | RED |
| D1 | CCBlade integral (diagnostic) | -3.66897 | -3.8421: rel -4.51 % gap +0.1731 **not resolved** | -3.9142: rel -6.26 % gap +0.2452 **resolved+** | -3.9618: rel -7.39 % gap +0.2929 **resolved+** | RED |
| D2 | nodal at X+U (reported) | -2.40234 | -3.8421: rel -37.47 % gap +1.4397 **resolved+** | -3.9142: rel -38.62 % gap +1.5118 **resolved+** | -3.9618: rel -39.36 % gap +1.5595 **resolved+** | RED |
| D2 | CCBlade integral (diagnostic) | -3.66897 | -3.8421: rel -4.51 % gap +0.1731 **not resolved** | -3.9142: rel -6.26 % gap +0.2452 **resolved+** | -3.9618: rel -7.39 % gap +0.2928 **resolved+** | RED |
| D3 | nodal at X+U (reported) | -10.703 | -12.429: rel -13.88 % gap +1.7257 **resolved+** | -12.36: rel -13.40 % gap +1.6566 **resolved+** | -12.171: rel -12.06 % gap +1.4685 **resolved+** | RED |
| D3 | CCBlade integral (diagnostic) | -10.7001 | -12.429: rel -13.91 % gap +1.7286 **resolved+** | -12.36: rel -13.43 % gap +1.6595 **resolved+** | -12.171: rel -12.09 % gap +1.4714 **resolved+** | RED |
| F1 | T64 table definition | +13.8262 | +13.608: rel +1.61 % gap +0.2187 **PASS** | +14.151: rel -2.29 % gap -0.3247 **PASS** | +14.999: rel -7.82 % gap -1.1730 **RED-** | RED |
| E1 | T64 table definition | -1.4363 | -1.4343: rel +0.14 % gap -0.0020 **PASS** | -1.476: rel -2.69 % gap +0.0397 **PASS** | -1.5602: rel -7.94 % gap +0.1239 **RED-** | RED |
| W1 | T64 table definition | -0.409692 | -0.97102: rel -57.81 % gap +0.5613 **diag RED-** | -0.93952: rel -56.39 % gap +0.5298 **diag RED-** | -0.90809: rel -54.88 % gap +0.4984 **diag RED-** | RED |
| W2 | T64 table definition | -2.21042 | -2.5525: rel -13.40 % gap +0.3421 **diag RED-** | -2.5141: rel -12.08 % gap +0.3037 **diag RED-** | -2.4071: rel -8.17 % gap +0.1967 **diag RED-** | RED |
| W3 | T64 table definition | -4.33267 | -3.8499: rel +12.54 % gap -0.4827 **RED+** | -3.7934: rel +14.22 % gap -0.5393 **RED+** | -3.6706: rel +18.04 % gap -0.6621 **RED+** | RED |
| R1 | T64 table definition | +15.8307 | +15.884: rel -0.34 % gap -0.0534 **PASS** | +15.884: rel -0.34 % gap -0.0535 **PASS** | +15.884: rel -0.34 % gap -0.0535 **PASS** | PASS |
| R2 | T64 table definition | +19.9963 | +20.064: rel -0.34 % gap -0.0675 **PASS** | +20.064: rel -0.34 % gap -0.0676 **PASS** | +20.064: rel -0.34 % gap -0.0676 **PASS** | PASS |
| R3 | T64 table definition | +2.48896 | +2.4837: rel +0.21 % gap +0.0052 **PASS** | +2.4837: rel +0.21 % gap +0.0052 **PASS** | +2.4838: rel +0.21 % gap +0.0052 **PASS** | PASS |

## Predicted against measured (README section 5; classes of the pre-set)

| key | quantity | centre and bands | measured | measured - centre | class | contradicted by | pre-set verdict |
|---|---|---|---|---|---|---|---|
| D1 | D1 = D2 nodal at X+U (reported) [pp] | -3.0299, HIT +- 0.06, contradicted > 0.12 | -2.40345 | +0.6265 | **CONTRADICTED** | - | RED (-22.7 %) at the point -2.97; gap to q0 0R +0.87 (+0.81 at the replay value) |
| D1_C | D1 = D2 in AeroDyn's definition C (replay of the run's field + own hand-off) [pp] | -3.4379, HIT +- 0.06, contradicted only by the rules of the last column | -3.35349 | +0.0844 | **INSIDE-NEITHER** | - | g_C = D1_C - q0 0R about +0.43, > 0.2: stays 'not explained' |
| D3 | D3 nodal at X+U [pp] | -10.671, HIT +- 0.06, contradicted > 0.12 | -10.703 | -0.0316 | **HIT** | - | RED (-14.0 %) at the printed -10.69 (-13.9 % at -10.703), gap +1.74 (+1.73) |
| D3_C_gap | D3 in definition C, gap to q0 0R [pp] | +1.75, HIT +- 0.12, outside = contradicted | +1.7257 | -0.0243 | **HIT** | - | RED, gap +1.75 |
| D1_diag | D1 / D2 CCBlade integral (diagnostic) [pp] | -3.669, HIT +- 0.06, contradicted > 0.12 | -3.66897 | +0.0000 | **HIT** | - | PASS (-4.5 %), not a verdict row |
| P1 | P1 power flexible [MW] | +15.25, HIT +- 0.04575, contradicted only by the rules of the last column | +15.2499 | -0.0000 | **HIT** | - | PASS (-0.16 %) |
| P2 | P2 torque flexible [MN m] | +19.263, HIT +- 0.05779, contradicted only by the rules of the last column | +19.2627 | -0.0000 | **HIT** | - | PASS (-0.16 %) |
| P3 | P3 thrust flexible [MN] | +2.2226, HIT +- 0.006668, contradicted only by the rules of the last column | +2.22264 | +0.0000 | **HIT** | - | PASS (+2.19 %) |
| R1 | R1 power rigid [MW] | +15.831, HIT +- 1.583e-08, outside = contradicted | +15.8307 | +0.0000 | **HIT** | - | PASS |
| R2 | R2 torque rigid [MN m] | +19.996, HIT +- 2e-08, outside = contradicted | +19.9963 | +0.0000 | **HIT** | - | PASS |
| R3 | R3 thrust rigid [MN] | +2.489, HIT +- 2.489e-09, outside = contradicted | +2.48896 | +0.0000 | **HIT** | - | PASS |
| F1 | F1 tip flap [m] | +13.826, HIT +- 0.1, contradicted > 0.2 | +13.8262 | +0.0002 | **HIT** | - | PASS (+1.60 %) |
| E1 | E1 tip edge [m] | -1.4363, HIT +- 0.02, contradicted only by the rules of the last column | -1.4363 | -0.0000 | **HIT** | - | PASS (+0.14 %) |
| W1 | W1 twist 0.6 R, production ring read [deg] | -0.4097, HIT +- 0.03, contradicted only by the rules of the last column | -0.409692 | +0.0000 | **HIT** | - | RED (-57.8 %) |
| W2 | W2 twist 0.8 R, production ring read [deg] | -2.2104, HIT +- 0.05, contradicted only by the rules of the last column | -2.21042 | -0.0000 | **HIT** | - | RED (-13.4 %) |
| W3 | W3 twist 0.95 R, production ring read [deg] | -4.3327, HIT +- 0.05, contradicted only by the rules of the last column | -4.33267 | +0.0000 | **HIT** | - | RED (+12.5 %) |
| W1_box | W1 box_skin read of the same field (beside) [deg] | -0.504, HIT +- 0.1, contradicted > 0.2 | -0.501019 | +0.0030 | **HIT** | - | no verdict row |
| W2_box | W2 box_skin read of the same field (beside) [deg] | -1.911, HIT +- 0.1, contradicted > 0.2 | -1.9105 | +0.0005 | **HIT** | - | no verdict row |
| W3_box | W3 box_skin read of the same field (beside) [deg] | -3.339, HIT +- 0.1, contradicted > 0.2 | -3.36062 | -0.0216 | **HIT** | - | no verdict row |

Run /scratch/leahk/eduardo.donestevez/l5_twoway/t68/n20_sv_tight60_t68_follow_kgu_false-11791380 read in option state `follow` (case keys {deformed_load_direction: True, deformed_moment_axis: None}). Pre-set sha256 49795e00d785b6054bb0630ef300c20fe8ae55c0713752aa91eeb6ce26d267f7. A number is a T107 result only if every gate of the table above passed.

q0 style 0R carries the T92 flags (L212, CLOSING_TABLE): (1) the OpenFAST-level control CO was NOT met as pre-set (window diagnostics; the nine row-value reads reproduce within 2.9e-6), so the style-0R-against-style-0 comparison is void as written; (2) K was symmetrised at eta 0.50 (the station whose SONATA mesh is not converged); (3) OpenFAST q0 is the Richardson value of four DT, first order, not asymptotic for the twist rows; one SONATA build per station. Style 0 and style 2 are beside as history. Nothing is mesh-converged.

D1 / D3 judged by the resolution rule of L185 (1) (gap in pp of rigid, <= 0.2 pp not resolved); the 5 % colour of the T65 tool is the last column, a diagnostic. Everything is N20, one mesh (AGENTS 9).

Hand-off (coupled nodal minus the replay of this run's own field, state `follow`): D1 +0.0193, D3 -0.0084 pp. Against N2 (replay of run 11790528's field, the pre-set's `h`): D1 +0.6265, D3 -0.0316 pp. Replay steps on this field (information): {"direction_D1": 1.8545111128366547, "direction_D3": 0.5023374333311352, "axis_D1": -0.5556750563718849, "axis_D3": 0.0, "axis_alone_D1": 0.00682787612607072}

Definition C on this field (own radial grid; T103 convention: C2 cell + own hand-off): D1_C = -3.3728 +0.0193 = -3.3535 (g_C = +0.4886 pp to q0 0R); D3_C = -10.7030, gap +1.7257. Telescope on this field: {"terms": [["N0 -> C0", -0.3855626096211484], ["C0 -> C1", 1.8411840017796721], ["C1 -> C2", -0.5511482362189901]], "start": -4.277256833991694, "end": -3.3727836780521603, "identity_error": 0.0}

Twist reads of this field at r/R [0.6, 0.8, 0.95]: ring [-0.4093, -2.2096, -4.3315], box_skin [-0.501, -1.9105, -3.3606], ring - box [0.0917, -0.2991, -0.9709] deg (pre-set transplanted offsets +0.0939 / -0.2990 / -0.9942).

