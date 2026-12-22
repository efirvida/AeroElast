# L5 T92: the S5 closing table with three reference columns (production configuration)

References: style 2 = stored q0 (`dt_refs5.json`); style 0 = OpenFAST q0 of the style-0 blade (T84 flexible ladder, T3 rigid ladder; `logs/sonata_style0/t3/reads.json`); style 0R = OpenFAST q0 of the resampled-master style-0 blade of this task. Ours = the stored production values of run 11790528 (N20) and run 11791945 (N30), NOT re-run. Reading rule: README section 4 (5 % band for P, R, F1, E1, W3; D by attribution, 0.2 pp; W1 / W2 diagnostic colours; S6 band as stored). **Everything is one mesh pair: the shell N20 / N30 fields as stored and SONATA mesh 400, one build per station; nothing here is mesh-converged.**

| id | row | ours N20 / N30 | q0 style 2 | q0 style 0 | q0 style 0R (+- Richardson) | rel N20 / N30 style 2 | rel N20 / N30 style 0 | rel N20 / N30 style 0R | class style 2 | class style 0 | class style 0R | 0R moved vs style 0 | gap N20 (0R) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | power_MW/flex | +15.2348 / +15.2326 | +15.2548 | +15.2624 | +15.2738 (+- 2e-05) | -0.13 / -0.15 | -0.18 / -0.20 | -0.25 / -0.27 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | -0.038948 |
| P2 | torque_MNm/flex | +19.2436 / +19.2408 | +19.2689 | +19.2784 | +19.2928 (+- 2.5e-05) | -0.13 / -0.15 | -0.18 / -0.20 | -0.26 / -0.27 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | -0.049197 |
| P3 | thrust_MN/flex | +2.22321 / +2.22231 | +2.18146 | +2.17676 | +2.17503 (+- 1.8e-06) | +1.91 / +1.87 | +2.13 / +2.09 | +2.22 / +2.17 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | +0.04818 |
| D1 | delta_power | -4.3363 / -4.34874 | -3.96183 | -3.91418 | -3.84206 (+- 0.0011) | +9.45 / +9.77 | +10.78 / +11.10 | +12.86 / +13.19 | resolved- / mesh-stable | resolved- / mesh-stable | resolved- / mesh-stable | no | -0.49424 |
| D1 (CCBlade diag) | delta_power | -3.76409 / -3.77813 | -3.96183 | -3.91418 | -3.84206 (+- 0.0011) | -4.99 / -4.64 | -3.83 / -3.48 | -2.03 / -1.66 | not resolved / mesh-stable | not resolved / mesh-stable | not resolved / mesh-stable | no | +0.077967 |
| D2 | delta_torque | -4.33554 / -4.34791 | -3.96182 | -3.91418 | -3.84206 (+- 0.0011) | +9.43 / +9.75 | +10.76 / +11.08 | +12.84 / +13.17 | resolved- / mesh-stable | resolved- / mesh-stable | resolved- / mesh-stable | no | -0.49348 |
| D2 (CCBlade diag) | delta_torque | -3.76409 / -3.77813 | -3.96182 | -3.91418 | -3.84206 (+- 0.0011) | -4.99 / -4.64 | -3.83 / -3.48 | -2.03 / -1.66 | not resolved / mesh-stable | not resolved / mesh-stable | not resolved / mesh-stable | no | +0.077964 |
| D3 | delta_thrust | -11.1594 / -11.202 | -12.1715 | -12.3596 | -12.4287 (+- 3.6e-05) | -8.31 / -7.96 | -9.71 / -9.37 | -10.21 / -9.87 | resolved+ / mesh-stable | resolved+ / mesh-stable | resolved+ / mesh-stable | no | +1.2693 |
| D3 (CCBlade diag) | delta_thrust | -10.6771 / -10.7134 | -12.1715 | -12.3596 | -12.4287 (+- 3.6e-05) | -12.28 / -11.98 | -13.61 / -13.32 | -14.09 / -13.80 | resolved+ / mesh-stable | resolved+ / mesh-stable | resolved+ / mesh-stable | no | +1.7516 |
| F1 | tip_flap_m/flex | +14.1195 / +14.069 | +14.9992 | +14.1509 | +13.6076 (+- 0.00061) | -5.86 / -6.20 | -0.22 / -0.58 | +3.76 / +3.39 | RED- / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | +0.51195 |
| E1 | tip_edge_m/flex | -1.42548 / -1.42507 | -1.56022 | -1.47604 | -1.4343 (+- 0.00019) | -8.64 / -8.66 | -3.43 / -3.45 | -0.61 / -0.64 | RED- / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | +0.0088184 |
| W1 | twist_0.6/flex | -0.394635 / -0.396137 | -0.908093 | -0.939519 | -0.971015 (+- 3.7e-05) | -56.54 / -56.38 | -58.00 / -57.84 | -59.36 / -59.20 | diag RED- / mesh-stable | diag RED- / mesh-stable | diag RED- / mesh-stable | no | +0.57638 |
| W2 | twist_0.8/flex | -2.18626 / -2.06921 | -2.40714 | -2.51415 | -2.55255 (+- 6.9e-05) | -9.18 / -14.04 | -13.04 / -17.70 | -14.35 / -18.94 | diag RED- / mesh-open (S6 outside) | diag RED- / mesh-open (S6 outside) | diag RED- / mesh-open (S6 outside) | no | +0.36629 |
| W3 | twist_0.95/flex | -4.32249 / -4.30978 | -3.67061 | -3.79341 | -3.84993 (+- 0.00025) | +17.76 / +17.41 | +13.95 / +13.61 | +12.27 / +11.94 | RED+ / mesh-stable | RED+ / mesh-stable | RED+ / mesh-stable | no | -0.47256 |
| R1 | power_MW/rigid | +15.8307 / +15.8307 | +15.8842 | +15.8842 | +15.8842 (+- 0.00017) | -0.34 / -0.34 | -0.34 / -0.34 | -0.34 / -0.34 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | -0.053449 |
| R2 | torque_MNm/rigid | +19.9963 / +19.9963 | +20.0639 | +20.0639 | +20.0638 (+- 0.00022) | -0.34 / -0.34 | -0.34 / -0.34 | -0.34 / -0.34 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | -0.067514 |
| R3 | thrust_MN/rigid | +2.48896 / +2.48896 | +2.48377 | +2.48375 | +2.48373 (+- 2.9e-06) | +0.21 / +0.21 | +0.21 / +0.21 | +0.21 / +0.21 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | +0.0052306 |

## Predicted against measured (README section 3 and 4)

| id | class predicted | class measured | class hit | change style 0 -> 0R predicted | measured | unit | hit (resolution) | rel N20 predicted | measured |
|---|---|---|---|---|---|---|---|---|---|
| P1 | PASS | PASS | yes | +0.03824 | +0.07473 | % | **MISS** (0.0013) | -0.22 | -0.25 |
| P2 | PASS | PASS | yes | +0.03824 | +0.07473 | % | **MISS** (0.0013) | -0.22 | -0.26 |
| P3 | PASS | PASS | yes | -0.1653 | -0.0795 | % | **MISS** (0.0015) | +2.30 | +2.22 |
| D1 | resolved- | resolved- | yes | +0.03663 | +0.07212 | pp | **MISS** (0.0027) | +11.83 | +12.86 |
| D1 (diag) | not resolved | not resolved | yes | +0.03663 | +0.07212 | pp | **MISS** (0.0027) | -2.93 | -2.03 |
| D2 | resolved- | resolved- | yes | +0.03663 | +0.07212 | pp | **MISS** (0.0027) | +11.81 | +12.84 |
| D2 (diag) | not resolved | not resolved | yes | +0.03663 | +0.07212 | pp | **MISS** (0.0027) | -2.93 | -2.03 |
| D3 | resolved+ | resolved+ | yes | -0.1446 | -0.06913 | pp | **MISS** (0.0013) | -10.75 | -10.21 |
| D3 (diag) | resolved+ | resolved+ | yes | -0.1446 | -0.06913 | pp | **MISS** (0.0013) | -14.61 | -14.09 |
| F1 | PASS | PASS | yes | -4.348 | -3.84 | % | yes (0.011) | +4.31 | +3.76 |
| E1 | PASS | PASS | yes | -0.2592 | -2.828 | % | **MISS** (0.012) | -3.17 | -0.61 |
| W1 | diag RED- | diag RED- | yes | +2.661 | +3.352 | % | yes (0.078) | -59.08 | -59.36 |
| W2 | diag RED- | diag RED- | yes | +3.417 | +1.527 | % | **MISS** (0.027) | -15.92 | -14.35 |
| W3 | RED+ | RED+ | yes | +2.572 | +1.49 | % | yes (0.04) | +11.09 | +12.27 |
| R1 | PASS | PASS | yes | +1.014e-05 | -0.0003528 | % | yes (0.0029) | -0.34 | -0.34 |
| R2 | PASS | PASS | yes | +1.061e-05 | -0.0003474 | % | yes (0.0029) | -0.34 | -0.34 |
| R3 | PASS | PASS | yes | -8.508e-05 | -0.0006522 | % | **MISS** (0.00042) | +0.21 | +0.21 |
