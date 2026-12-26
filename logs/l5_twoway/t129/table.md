# L5 T129: follower load beside the accepted dead-load table (T128), N20 and N30

Rows, references (OpenFAST BeamDyn style 0R), bands and classes: T128's, unchanged. Dead column: `logs/l5_twoway/t128/result.json`. Two meshes are a difference, not a convergence proof.

## Runs and health gates (checked before any row)

| case | run | dead-load partner | failed gates | fallback strips (partner) | root-search failures |
|---|---|---|---|---|---|
| fol_n20 | /scratch/leahk/eduardo.donestevez/l5_twoway/t129/fol_n20-11800866 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n20-11800099 | none | [0] ([0]) | recorded, none |
| fol_n30 | /scratch/leahk/eduardo.donestevez/l5_twoway/t129/fol_n30-11800867 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n30-11800097 | none | [0] ([0]) | recorded, none |

## N20

| row (unit) | 0R | follower | gap | class | dead (T128) | gap | class | follower - dead | class changed |
|---|---|---|---|---|---|---|---|---|---|
| P1 (MW) | +15.274 | +15.317 | +0.04287 | PASS | +15.267 | -0.007036 | PASS | +0.04991 | no |
| P2 (MN m) | +19.293 | +19.347 | +0.05415 | PASS | +19.284 | -0.008889 | PASS | +0.06304 | no |
| P3 (MN) | +2.175 | +2.2424 | +0.06732 | PASS | +2.2323 | +0.05724 | PASS | +0.01008 | no |
| D1 nodal (pp) | -3.8421 | -2.4875 | +1.355 | resolved+ | -4.1406 | -0.2985 | resolved- | +1.653 | YES |
| D1 diag, CCBlade (pp) | -3.8421 | -3.2473 | +0.5948 | resolved+ | -3.5625 | +0.2795 | resolved+ | +0.3153 | no |
| D2 nodal (pp) | -3.8421 | -2.4866 | +1.355 | resolved+ | -4.1398 | -0.2977 | resolved- | +1.653 | YES |
| D2 diag, CCBlade (pp) | -3.8421 | -3.2473 | +0.5948 | resolved+ | -3.5625 | +0.2795 | resolved+ | +0.3153 | no |
| D3 nodal (pp) | -12.429 | -9.9105 | +2.518 | resolved+ | -10.793 | +1.636 | resolved+ | +0.8824 | no |
| D3 diag, CCBlade (pp) | -12.429 | -9.9081 | +2.521 | resolved+ | -10.313 | +2.116 | resolved+ | +0.405 | no |
| F1 (m) | +13.608 | +14.027 | +0.4199 | PASS | +14.202 | +0.594 | PASS | -0.1741 | no |
| E1 (m) | -1.4343 | -1.4411 | -0.006847 | PASS | -1.4322 | +0.002144 | PASS | -0.008991 | no |
| W1 (deg) | -0.97102 | -0.37644 | +0.5946 | diag RED- | -0.38704 | +0.584 | diag RED- | +0.0106 | no |
| W2 (deg) | -2.5525 | -1.9087 | +0.6439 | diag RED- | -1.9603 | +0.5923 | diag RED- | +0.05158 | no |
| W3 (deg) | -3.8499 | -4.0945 | -0.2446 | NOT CLASSED (L274) | -4.2285 | -0.3786 | NOT CLASSED (L274) | +0.134 | no |
| R1 (MW) | +15.884 | +15.831 | -0.05345 | PASS | +15.831 | -0.05345 | PASS | +0 | no |
| R2 (MN m) | +20.064 | +19.996 | -0.06751 | PASS | +19.996 | -0.06751 | PASS | +0 | no |
| R3 (MN) | +2.4837 | +2.489 | +0.005231 | PASS | +2.489 | +0.005231 | PASS | +0 | no |

## N30

| row (unit) | 0R | follower | gap | class | dead (T128) | gap | class | follower - dead | class changed |
|---|---|---|---|---|---|---|---|---|---|
| P1 (MW) | +15.274 | +15.319 | +0.04538 | PASS | +15.27 | -0.004222 | PASS | +0.0496 | no |
| P2 (MN m) | +19.293 | +19.35 | +0.05732 | PASS | +19.288 | -0.005334 | PASS | +0.06266 | no |
| P3 (MN) | +2.175 | +2.2433 | +0.06826 | PASS | +2.2332 | +0.05821 | PASS | +0.01005 | no |
| D1 nodal (pp) | -3.8421 | -2.4701 | +1.372 | resolved+ | -4.1225 | -0.2804 | resolved- | +1.652 | YES |
| D1 diag, CCBlade (pp) | -3.8421 | -3.2314 | +0.6107 | resolved+ | -3.5447 | +0.2973 | resolved+ | +0.3133 | no |
| D2 nodal (pp) | -3.8421 | -2.4693 | +1.373 | resolved+ | -4.1216 | -0.2796 | resolved- | +1.652 | YES |
| D2 diag, CCBlade (pp) | -3.8421 | -3.2314 | +0.6107 | resolved+ | -3.5447 | +0.2973 | resolved+ | +0.3133 | no |
| D3 nodal (pp) | -12.429 | -9.8727 | +2.556 | resolved+ | -10.756 | +1.673 | resolved+ | +0.8828 | no |
| D3 diag, CCBlade (pp) | -12.429 | -9.8702 | +2.558 | resolved+ | -10.274 | +2.155 | resolved+ | +0.4038 | no |
| F1 (m) | +13.608 | +14.023 | +0.4156 | PASS | +14.197 | +0.5891 | PASS | -0.1735 | no |
| E1 (m) | -1.4343 | -1.4427 | -0.008393 | PASS | -1.4338 | +0.0005485 | PASS | -0.008942 | no |
| W1 (deg) | -0.97102 | -0.3755 | +0.5955 | diag RED- | -0.38601 | +0.585 | diag RED- | +0.01051 | no |
| W2 (deg) | -2.5525 | -1.8892 | +0.6634 | diag RED- | -1.9405 | +0.612 | diag RED- | +0.05136 | no |
| W3 (deg) | -3.8499 | -4.0795 | -0.2296 | NOT CLASSED (L274) | -4.2142 | -0.3643 | NOT CLASSED (L274) | +0.1347 | no |
| R1 (MW) | +15.884 | +15.831 | -0.05345 | PASS | +15.831 | -0.05345 | PASS | +0 | no |
| R2 (MN m) | +20.064 | +19.996 | -0.06751 | PASS | +19.996 | -0.06751 | PASS | +0 | no |
| R3 (MN) | +2.4837 | +2.489 | +0.005231 | PASS | +2.489 | +0.005231 | PASS | +0 | no |

## Mesh statement (as T128: d_mesh = abs(N30 - N20); S6 = 1 % on values, 0.2 pp on deltas)

| row | follower d_mesh (share) | S6 | dead d_mesh (share) | S6 |
|---|---|---|---|---|
| P1 | 0.0025 (0.33 % of band) | inside | 0.0028 (0.37 % of band) | inside |
| P2 | 0.0032 (0.33 % of band) | inside | 0.0036 (0.37 % of band) | inside |
| P3 | 0.00094 (0.87 % of band) | inside | 0.00097 (0.89 % of band) | inside |
| D1 | 0.017 (0.09 of 0.2 pp) | inside | 0.018 (0.09 of 0.2 pp) | inside |
| D1 diag | 0.016 (0.08 of 0.2 pp) | inside | 0.018 (0.09 of 0.2 pp) | inside |
| D2 | 0.017 (0.09 of 0.2 pp) | inside | 0.018 (0.09 of 0.2 pp) | inside |
| D2 diag | 0.016 (0.08 of 0.2 pp) | inside | 0.018 (0.09 of 0.2 pp) | inside |
| D3 | 0.038 (0.19 of 0.2 pp) | inside | 0.037 (0.19 of 0.2 pp) | inside |
| D3 diag | 0.038 (0.19 of 0.2 pp) | inside | 0.039 (0.20 of 0.2 pp) | inside |
| F1 | 0.0043 (0.63 % of band) | inside | 0.0049 (0.72 % of band) | inside |
| E1 | 0.0015 (2.2 % of band) | inside | 0.0016 (2.2 % of band) | inside |
| W1 | 0.00094 (1.9 % of band) | inside | 0.001 (2.1 % of band) | inside |
| W2 | 0.02 (15 % of band) | OUTSIDE | 0.02 (15 % of band) | OUTSIDE |
| W3 | 0.015 (7.8 % of band) | inside | 0.014 (7.4 % of band) | inside |
| R1 | 0 (0 % of band) | inside | 0 (0 % of band) | inside |
| R2 | 0 (0 % of band) | inside | 0 (0 % of band) | inside |
| R3 | 0 (0 % of band) | inside | 0 (0 % of band) | inside |

## Prediction of the pre-set (section 4): follower minus dead, nodal D rows, HIT within 0.2 pp

| row, mesh | predicted (pp) | measured (pp) | measured - predicted | verdict |
|---|---|---|---|---|
| D1 nodal N20 | +1.63 | +1.6530 | +0.0230 | HIT |
| D1 nodal N30 | +1.63 | +1.6524 | +0.0224 | HIT |
| D2 nodal N20 | +1.63 | +1.6532 | +0.0232 | HIT |
| D2 nodal N30 | +1.63 | +1.6524 | +0.0224 | HIT |
| D3 nodal N20 | +0.89 | +0.8824 | -0.0076 | HIT |
| D3 nodal N30 | +0.89 | +0.8828 | -0.0072 | HIT |

Class changes against the dead-load partner on the same mesh: D1 N20: resolved- -> resolved+; D1 N30: resolved- -> resolved+; D2 N20: resolved- -> resolved+; D2 N30: resolved- -> resolved+. A MISS has its cause NOT SHOWN unless a measurement shows it.

## Rigid twins: this task's (the run's own `case/fluid.yaml`) beside T128's dead-load twins

| mesh | quantity | this task | T128 dead | relative difference |
|---|---|---|---|---|
| N20 | CCBlade thrust_N | 2488961.92 | 2488961.92 | +0.000e+00 |
| N20 | CCBlade torque_Nm | 19996329.6 | 19996329.6 | +0.000e+00 |
| N20 | CCBlade power_W | 15830721.2 | 15830721.2 | +0.000e+00 |
| N20 | nodal thrust | 2488972.42 | 2488972.42 | +0.000e+00 |
| N20 | nodal torque | 20028674.7 | 19994536.9 | +1.707e-03 |
| N20 | nodal power | 15856328.2 | 15829302 | +1.707e-03 |
| N20 | bem keys that differ | {'deformed_load_direction': [True, None], 'deformed_moment_axis': [True, None]} | | r max abs 0 m, reference twist max abs 0 deg |
| N30 | CCBlade thrust_N | 2488961.92 | 2488961.92 | +0.000e+00 |
| N30 | CCBlade torque_Nm | 19996329.6 | 19996329.6 | +0.000e+00 |
| N30 | CCBlade power_W | 15830721.2 | 15830721.2 | +0.000e+00 |
| N30 | nodal thrust | 2488972.42 | 2488972.42 | -3.331e-16 |
| N30 | nodal torque | 20029954.8 | 19995817.1 | +1.707e-03 |
| N30 | nodal power | 15857341.6 | 15830315.4 | +1.707e-03 |
| N30 | bem keys that differ | {'deformed_load_direction': [True, None], 'deformed_moment_axis': [True, None]} | | r max abs 0 m, reference twist max abs 0 deg |
