# L5 T107 reading, run 11796547 (N20, one mesh)

## Gates

| gate | pass | detail |
|---|---|---|
| G-S job COMPLETED 0:0 | PASS | job 11796547, state COMPLETED/0:0 |
| G-P1 proof.out: T107 PROOF OK | PASS |  |
| G-P1 case diff: only the two key lines | PASS | added {"deformed_load_direction": 1, "deformed_moment_axis": 1}, extra_lines [] |
| G-P2 fluid.log construction line of bem.deformed_moment_axis | PASS | lines 1 |
| G-P4 case/fluid.yaml equals the committed one | PASS | bytes_run 3389, bytes_committed 3389 |
| G-P3 bem_sectional.csv provenance columns, last revolution | PASS | windows_read 794, bad [], bad_count 0, min_tip_departure_deg 12.146902114008011, limit_deg 5.0 |
| G-H health | PASS | converged 5999 (min 5999), iterations ratio 1.028, non-finite 0, growth 0.9999662043468249, drift power -4.2e-07, thrust -2.1e-07, torque -4.2e-07 (limit 1e-04); CCBlade root failures: recorded, none |
| G-R2 rigid twin of the run's keys = the pre-set's replay rigid cell (replay_n20.json) | PASS |  |
| G-R2b rigid twin = the rigid cell of this run's own replay | PASS |  |
| G-T65 measure.json failed_gates | PASS |  |
| G-T65 flex.json failed_gates | PASS |  |
| G-T65 table.json failed_gates | PASS |  |
| G-C G-N0/rigid/dead/torque | PASS | T103 table gate |
| G-C G-N0/rigid/dead/thrust | PASS | T103 table gate |
| G-C G-N0/rigid/follow/torque | PASS | T103 table gate |
| G-C G-N0/rigid/follow/thrust | PASS | T103 table gate |
| G-C G-N0/flex/dead/torque | PASS | T103 table gate |
| G-C G-N0/flex/dead/thrust | PASS | T103 table gate |
| G-C G-N0/flex/follow/torque | PASS | T103 table gate |
| G-C G-N0/flex/follow/thrust | PASS | T103 table gate |
| G-C G-dir | PASS | T103 table gate |
| G-B0a re-read of the ring twist vs the run's csv | PASS | station 0.0012 deg, strips 0.0013 deg |

## Rows against the three q0 columns (N20, ONE mesh; no S6 band: one run)

| id | definition | ours | q0 style 0R (judges; T92 flags) | q0 style 0 (beside) | q0 style 2 (stored, history) | T65 5 % colour (q0 style 2) |
|---|---|---|---|---|---|---|
| P1 | T64 table definition | +15.2851 | +15.274: rel +0.07 % gap +0.0114 **PASS** | +15.262: rel +0.15 % gap +0.0228 **PASS** | +15.255: rel +0.20 % gap +0.0303 **PASS** | PASS |
| P2 | T64 table definition | +19.3072 | +19.293: rel +0.07 % gap +0.0143 **PASS** | +19.278: rel +0.15 % gap +0.0287 **PASS** | +19.269: rel +0.20 % gap +0.0383 **PASS** | PASS |
| P3 | T64 table definition | +2.23333 | +2.175: rel +2.68 % gap +0.0583 **PASS** | +2.1768: rel +2.60 % gap +0.0566 **PASS** | +2.1815: rel +2.38 % gap +0.0519 **PASS** | PASS |
| D1 | nodal at X+U (reported) | -2.70683 | -3.8421: rel -29.55 % gap +1.1352 **resolved+** | -3.9142: rel -30.85 % gap +1.2074 **resolved+** | -3.9618: rel -31.68 % gap +1.2550 **resolved+** | RED |
| D1 | CCBlade integral (diagnostic) | -3.44635 | -3.8421: rel -10.30 % gap +0.3957 **resolved+** | -3.9142: rel -11.95 % gap +0.4678 **resolved+** | -3.9618: rel -13.01 % gap +0.5155 **resolved+** | RED |
| D2 | nodal at X+U (reported) | -2.70601 | -3.8421: rel -29.57 % gap +1.1360 **resolved+** | -3.9142: rel -30.87 % gap +1.2082 **resolved+** | -3.9618: rel -31.70 % gap +1.2558 **resolved+** | RED |
| D2 | CCBlade integral (diagnostic) | -3.44635 | -3.8421: rel -10.30 % gap +0.3957 **resolved+** | -3.9142: rel -11.95 % gap +0.4678 **resolved+** | -3.9618: rel -13.01 % gap +0.5155 **resolved+** | RED |
| D3 | nodal at X+U (reported) | -10.2731 | -12.429: rel -17.34 % gap +2.1556 **resolved+** | -12.36: rel -16.88 % gap +2.0865 **resolved+** | -12.171: rel -15.60 % gap +1.8983 **resolved+** | RED |
| D3 | CCBlade integral (diagnostic) | -10.2705 | -12.429: rel -17.36 % gap +2.1582 **resolved+** | -12.36: rel -16.90 % gap +2.0891 **resolved+** | -12.171: rel -15.62 % gap +1.9009 **resolved+** | RED |
| F1 | T64 table definition | +13.9495 | +13.608: rel +2.51 % gap +0.3419 **PASS** | +14.151: rel -1.42 % gap -0.2014 **PASS** | +14.999: rel -7.00 % gap -1.0497 **RED-** | RED |
| E1 | T64 table definition | -1.43459 | -1.4343: rel +0.02 % gap -0.0003 **PASS** | -1.476: rel -2.81 % gap +0.0415 **PASS** | -1.5602: rel -8.05 % gap +0.1256 **RED-** | RED |
| W1 | T64 table definition | -0.383964 | -0.97102: rel -60.46 % gap +0.5871 **diag RED-** | -0.93952: rel -59.13 % gap +0.5556 **diag RED-** | -0.90809: rel -57.72 % gap +0.5241 **diag RED-** | RED |
| W2 | T64 table definition | -2.13036 | -2.5525: rel -16.54 % gap +0.4222 **diag RED-** | -2.5141: rel -15.27 % gap +0.3838 **diag RED-** | -2.4071: rel -11.50 % gap +0.2768 **diag RED-** | RED |
| W3 | T64 table definition | -4.18766 | -3.8499: rel +8.77 % gap -0.3377 **RED+** | -3.7934: rel +10.39 % gap -0.3943 **RED+** | -3.6706: rel +14.09 % gap -0.5171 **RED+** | RED |
| R1 | T64 table definition | +15.8307 | +15.884: rel -0.34 % gap -0.0534 **PASS** | +15.884: rel -0.34 % gap -0.0535 **PASS** | +15.884: rel -0.34 % gap -0.0535 **PASS** | PASS |
| R2 | T64 table definition | +19.9963 | +20.064: rel -0.34 % gap -0.0675 **PASS** | +20.064: rel -0.34 % gap -0.0676 **PASS** | +20.064: rel -0.34 % gap -0.0676 **PASS** | PASS |
| R3 | T64 table definition | +2.48896 | +2.4837: rel +0.21 % gap +0.0052 **PASS** | +2.4837: rel +0.21 % gap +0.0052 **PASS** | +2.4838: rel +0.21 % gap +0.0052 **PASS** | PASS |

## Predicted against measured (README section 5; classes of the pre-set)

| key | quantity | centre and bands | measured | measured - centre | class | contradicted by | pre-set verdict |
|---|---|---|---|---|---|---|---|
| D1 | D1 = D2 nodal at X+U (reported) [pp] | -3.0299, HIT +- 0.06, contradicted > 0.12 | -2.70683 | +0.3231 | **CONTRADICTED** | - | RED (-22.7 %) at the point -2.97; gap to q0 0R +0.87 (+0.81 at the replay value) |
| D1_C | D1 = D2 in AeroDyn's definition C (replay of the run's field + own hand-off) [pp] | -3.4379, HIT +- 0.06, contradicted only by the rules of the last column | -3.10947 | +0.3284 | **CONTRADICTED** | g_C = +0.7326 outside +0.43 +- 0.12 | g_C = D1_C - q0 0R about +0.43, > 0.2: stays 'not explained' |
| D3 | D3 nodal at X+U [pp] | -10.671, HIT +- 0.06, contradicted > 0.12 | -10.2731 | +0.3983 | **CONTRADICTED** | |D3 - D3(direction-only run -10.703)| = 0.4299 > 0.12 | RED (-14.0 %) at the printed -10.69 (-13.9 % at -10.703), gap +1.74 (+1.73) |
| D3_C_gap | D3 in definition C, gap to q0 0R [pp] | +1.75, HIT +- 0.12, outside = contradicted | +2.1556 | +0.4056 | **CONTRADICTED** | - | RED, gap +1.75 |
| D1_diag | D1 / D2 CCBlade integral (diagnostic) [pp] | -3.669, HIT +- 0.06, contradicted > 0.12 | -3.44635 | +0.2227 | **CONTRADICTED** | - | PASS (-4.5 %), not a verdict row |
| P1 | P1 power flexible [MW] | +15.25, HIT +- 0.04575, contradicted only by the rules of the last column | +15.2851 | +0.0352 | **HIT** | - | PASS (-0.16 %) |
| P2 | P2 torque flexible [MN m] | +19.263, HIT +- 0.05779, contradicted only by the rules of the last column | +19.3072 | +0.0445 | **HIT** | - | PASS (-0.16 %) |
| P3 | P3 thrust flexible [MN] | +2.2226, HIT +- 0.006668, contradicted only by the rules of the last column | +2.23333 | +0.0107 | **INSIDE-NEITHER** | - | PASS (+2.19 %) |
| R1 | R1 power rigid [MW] | +15.831, HIT +- 1.583e-08, outside = contradicted | +15.8307 | +0.0000 | **HIT** | - | PASS |
| R2 | R2 torque rigid [MN m] | +19.996, HIT +- 2e-08, outside = contradicted | +19.9963 | +0.0000 | **HIT** | - | PASS |
| R3 | R3 thrust rigid [MN] | +2.489, HIT +- 2.489e-09, outside = contradicted | +2.48896 | +0.0000 | **HIT** | - | PASS |
| F1 | F1 tip flap [m] | +13.826, HIT +- 0.1, contradicted > 0.2 | +13.9495 | +0.1235 | **INSIDE-NEITHER** | - | PASS (+1.60 %) |
| E1 | E1 tip edge [m] | -1.4363, HIT +- 0.02, contradicted only by the rules of the last column | -1.43459 | +0.0017 | **HIT** | - | PASS (+0.14 %) |
| W1 | W1 twist 0.6 R, production ring read [deg] | -0.4097, HIT +- 0.03, contradicted only by the rules of the last column | -0.383964 | +0.0257 | **HIT** | - | RED (-57.8 %) |
| W2 | W2 twist 0.8 R, production ring read [deg] | -2.2104, HIT +- 0.05, contradicted only by the rules of the last column | -2.13036 | +0.0800 | **INSIDE-NEITHER** | - | RED (-13.4 %) |
| W3 | W3 twist 0.95 R, production ring read [deg] | -4.3327, HIT +- 0.05, contradicted only by the rules of the last column | -4.18766 | +0.1450 | **INSIDE-NEITHER** | - | RED (+12.5 %) |
| W1_box | W1 box_skin read of the same field (beside) [deg] | -0.504, HIT +- 0.1, contradicted > 0.2 | -0.477123 | +0.0269 | **HIT** | - | no verdict row |
| W2_box | W2 box_skin read of the same field (beside) [deg] | -1.911, HIT +- 0.1, contradicted > 0.2 | -1.83897 | +0.0720 | **HIT** | - | no verdict row |
| W3_box | W3 box_skin read of the same field (beside) [deg] | -3.339, HIT +- 0.1, contradicted > 0.2 | -3.23399 | +0.1050 | **INSIDE-NEITHER** | - | no verdict row |

Run /scratch/leahk/eduardo.donestevez/l5_twoway/t107/n20_sv_tight60_t107_follow_axis_kgu_false-11796547 read in option state `full` (case keys {deformed_load_direction: True, deformed_moment_axis: True}). Pre-set sha256 49795e00d785b6054bb0630ef300c20fe8ae55c0713752aa91eeb6ce26d267f7. A number is a T107 result only if every gate of the table above passed.

q0 style 0R carries the T92 flags (L212, CLOSING_TABLE): (1) the OpenFAST-level control CO was NOT met as pre-set (window diagnostics; the nine row-value reads reproduce within 2.9e-6), so the style-0R-against-style-0 comparison is void as written; (2) K was symmetrised at eta 0.50 (the station whose SONATA mesh is not converged); (3) OpenFAST q0 is the Richardson value of four DT, first order, not asymptotic for the twist rows; one SONATA build per station. Style 0 and style 2 are beside as history. Nothing is mesh-converged.

D1 / D3 judged by the resolution rule of L185 (1) (gap in pp of rigid, <= 0.2 pp not resolved); the 5 % colour of the T65 tool is the last column, a diagnostic. Everything is N20, one mesh (AGENTS 9).

Hand-off (coupled nodal minus the replay of this run's own field, state `full`): D1 +0.0209, D3 -0.0082 pp. Against N2 (replay of run 11790528's field, the pre-set's `h`): D1 +0.3231, D3 +0.3983 pp. Replay steps on this field (information): {"direction_D1": 1.8918285713322986, "direction_D3": 0.49593798794983535, "axis_D1": -0.561279275184301, "axis_D3": 0.0, "axis_alone_D1": 0.006615953519828466}

Definition C on this field (own radial grid; T103 convention: C2 cell + own hand-off): D1_C = -3.1304 +0.0209 = -3.1095 (g_C = +0.7326 pp to q0 0R); D3_C = -10.2731, gap +2.1556. Telescope on this field: {"terms": [["N0 -> C0", -0.3936480891267857], ["C0 -> C1", 1.87822768323056], ["C1 -> C2", -0.556678924140197]], "start": -4.058318107886327, "end": -3.13041743792275, "identity_error": 0.0}

Twist reads of this field at r/R [0.6, 0.8, 0.95]: ring [-0.3836, -2.1295, -4.1866], box_skin [-0.4771, -1.839, -3.234], ring - box [0.0936, -0.2906, -0.9526] deg (pre-set transplanted offsets +0.0939 / -0.2990 / -0.9942).

