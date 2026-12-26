# DRY VALIDATION, NOT T129 RESULTS. L5 T129: follower load beside the accepted dead-load table (T128), N20 and N30

**DRY VALIDATION: the dead-load partner runs of T126 stand in for the follower runs. No number here is a T129 result.**

Rows, references (OpenFAST BeamDyn style 0R), bands and classes: T128's, unchanged. Dead column: `logs/l5_twoway/t128/result.json`. Two meshes are a difference, not a convergence proof.

## Runs and health gates (checked before any row)

| case | run | dead-load partner | failed gates | fallback strips (partner) | root-search failures |
|---|---|---|---|---|---|
| fol_n20 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n20-11800099 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n20-11800099 | none | [0] ([0]) | recorded, none |
| fol_n30 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n30-11800097 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n30-11800097 | none | [0] ([0]) | recorded, none |

## N20

| row (unit) | 0R | follower | gap | class | dead (T128) | gap | class | follower - dead | class changed |
|---|---|---|---|---|---|---|---|---|---|
| P1 (MW) | +15.274 | +15.267 | -0.007036 | PASS | +15.267 | -0.007036 | PASS | +0 | no |
| P2 (MN m) | +19.293 | +19.284 | -0.008889 | PASS | +19.284 | -0.008889 | PASS | +0 | no |
| P3 (MN) | +2.175 | +2.2323 | +0.05724 | PASS | +2.2323 | +0.05724 | PASS | +0 | no |
| D1 nodal (pp) | -3.8421 | -4.1406 | -0.2985 | resolved- | -4.1406 | -0.2985 | resolved- | -1.359e-13 | no |
| D1 diag, CCBlade (pp) | -3.8421 | -3.5625 | +0.2795 | resolved+ | -3.5625 | +0.2795 | resolved+ | +0 | no |
| D2 nodal (pp) | -3.8421 | -4.1398 | -0.2977 | resolved- | -4.1398 | -0.2977 | resolved- | -1.43e-13 | no |
| D2 diag, CCBlade (pp) | -3.8421 | -3.5625 | +0.2795 | resolved+ | -3.5625 | +0.2795 | resolved+ | +0 | no |
| D3 nodal (pp) | -12.429 | -10.793 | +1.636 | resolved+ | -10.793 | +1.636 | resolved+ | +0 | no |
| D3 diag, CCBlade (pp) | -12.429 | -10.313 | +2.116 | resolved+ | -10.313 | +2.116 | resolved+ | +0 | no |
| F1 (m) | +13.608 | +14.202 | +0.594 | PASS | +14.202 | +0.594 | PASS | +0 | no |
| E1 (m) | -1.4343 | -1.4322 | +0.002144 | PASS | -1.4322 | +0.002144 | PASS | +0 | no |
| W1 (deg) | -0.97102 | -0.38704 | +0.584 | diag RED- | -0.38704 | +0.584 | diag RED- | +0 | no |
| W2 (deg) | -2.5525 | -1.9603 | +0.5923 | diag RED- | -1.9603 | +0.5923 | diag RED- | +0 | no |
| W3 (deg) | -3.8499 | -4.2285 | -0.3786 | NOT CLASSED (L274) | -4.2285 | -0.3786 | NOT CLASSED (L274) | +0 | no |
| R1 (MW) | +15.884 | +15.831 | -0.05345 | PASS | +15.831 | -0.05345 | PASS | +0 | no |
| R2 (MN m) | +20.064 | +19.996 | -0.06751 | PASS | +19.996 | -0.06751 | PASS | +0 | no |
| R3 (MN) | +2.4837 | +2.489 | +0.005231 | PASS | +2.489 | +0.005231 | PASS | +0 | no |

## N30

| row (unit) | 0R | follower | gap | class | dead (T128) | gap | class | follower - dead | class changed |
|---|---|---|---|---|---|---|---|---|---|
| P1 (MW) | +15.274 | +15.27 | -0.004222 | PASS | +15.27 | -0.004222 | PASS | +0 | no |
| P2 (MN m) | +19.293 | +19.288 | -0.005334 | PASS | +19.288 | -0.005334 | PASS | +0 | no |
| P3 (MN) | +2.175 | +2.2332 | +0.05821 | PASS | +2.2332 | +0.05821 | PASS | +0 | no |
| D1 nodal (pp) | -3.8421 | -4.1225 | -0.2804 | resolved- | -4.1225 | -0.2804 | resolved- | -2.478e-13 | no |
| D1 diag, CCBlade (pp) | -3.8421 | -3.5447 | +0.2973 | resolved+ | -3.5447 | +0.2973 | resolved+ | +0 | no |
| D2 nodal (pp) | -3.8421 | -4.1216 | -0.2796 | resolved- | -4.1216 | -0.2796 | resolved- | -2.496e-13 | no |
| D2 diag, CCBlade (pp) | -3.8421 | -3.5447 | +0.2973 | resolved+ | -3.5447 | +0.2973 | resolved+ | +0 | no |
| D3 nodal (pp) | -12.429 | -10.756 | +1.673 | resolved+ | -10.756 | +1.673 | resolved+ | +0 | no |
| D3 diag, CCBlade (pp) | -12.429 | -10.274 | +2.155 | resolved+ | -10.274 | +2.155 | resolved+ | +0 | no |
| F1 (m) | +13.608 | +14.197 | +0.5891 | PASS | +14.197 | +0.5891 | PASS | +0 | no |
| E1 (m) | -1.4343 | -1.4338 | +0.0005485 | PASS | -1.4338 | +0.0005485 | PASS | +0 | no |
| W1 (deg) | -0.97102 | -0.38601 | +0.585 | diag RED- | -0.38601 | +0.585 | diag RED- | +0 | no |
| W2 (deg) | -2.5525 | -1.9405 | +0.612 | diag RED- | -1.9405 | +0.612 | diag RED- | +0 | no |
| W3 (deg) | -3.8499 | -4.2142 | -0.3643 | NOT CLASSED (L274) | -4.2142 | -0.3643 | NOT CLASSED (L274) | +0 | no |
| R1 (MW) | +15.884 | +15.831 | -0.05345 | PASS | +15.831 | -0.05345 | PASS | +0 | no |
| R2 (MN m) | +20.064 | +19.996 | -0.06751 | PASS | +19.996 | -0.06751 | PASS | +0 | no |
| R3 (MN) | +2.4837 | +2.489 | +0.005231 | PASS | +2.489 | +0.005231 | PASS | +0 | no |

## Mesh statement (as T128: d_mesh = abs(N30 - N20); S6 = 1 % on values, 0.2 pp on deltas)

| row | follower d_mesh (share) | S6 | dead d_mesh (share) | S6 |
|---|---|---|---|---|
| P1 | 0.0028 (0.37 % of band) | inside | 0.0028 (0.37 % of band) | inside |
| P2 | 0.0036 (0.37 % of band) | inside | 0.0036 (0.37 % of band) | inside |
| P3 | 0.00097 (0.89 % of band) | inside | 0.00097 (0.89 % of band) | inside |
| D1 | 0.018 (0.09 of 0.2 pp) | inside | 0.018 (0.09 of 0.2 pp) | inside |
| D1 diag | 0.018 (0.09 of 0.2 pp) | inside | 0.018 (0.09 of 0.2 pp) | inside |
| D2 | 0.018 (0.09 of 0.2 pp) | inside | 0.018 (0.09 of 0.2 pp) | inside |
| D2 diag | 0.018 (0.09 of 0.2 pp) | inside | 0.018 (0.09 of 0.2 pp) | inside |
| D3 | 0.037 (0.19 of 0.2 pp) | inside | 0.037 (0.19 of 0.2 pp) | inside |
| D3 diag | 0.039 (0.20 of 0.2 pp) | inside | 0.039 (0.20 of 0.2 pp) | inside |
| F1 | 0.0049 (0.72 % of band) | inside | 0.0049 (0.72 % of band) | inside |
| E1 | 0.0016 (2.2 % of band) | inside | 0.0016 (2.2 % of band) | inside |
| W1 | 0.001 (2.1 % of band) | inside | 0.001 (2.1 % of band) | inside |
| W2 | 0.02 (15 % of band) | OUTSIDE | 0.02 (15 % of band) | OUTSIDE |
| W3 | 0.014 (7.4 % of band) | inside | 0.014 (7.4 % of band) | inside |
| R1 | 0 (0 % of band) | inside | 0 (0 % of band) | inside |
| R2 | 0 (0 % of band) | inside | 0 (0 % of band) | inside |
| R3 | 0 (0 % of band) | inside | 0 (0 % of band) | inside |

## Prediction of the pre-set (section 4): follower minus dead, nodal D rows, HIT within 0.2 pp

| row, mesh | predicted (pp) | measured (pp) | measured - predicted | verdict |
|---|---|---|---|---|
| D1 nodal N20 | +1.63 | -0.0000 | -1.6300 | MISS |
| D1 nodal N30 | +1.63 | -0.0000 | -1.6300 | MISS |
| D2 nodal N20 | +1.63 | -0.0000 | -1.6300 | MISS |
| D2 nodal N30 | +1.63 | -0.0000 | -1.6300 | MISS |
| D3 nodal N20 | +0.89 | +0.0000 | -0.8900 | MISS |
| D3 nodal N30 | +0.89 | +0.0000 | -0.8900 | MISS |

Class changes against the dead-load partner on the same mesh: none. A MISS has its cause NOT SHOWN unless a measurement shows it.

## Rigid twins: this task's (the run's own `case/fluid.yaml`) beside T128's dead-load twins

| mesh | quantity | this task | T128 dead | relative difference |
|---|---|---|---|---|
| N20 | CCBlade thrust_N | 2488961.92 | 2488961.92 | +0.000e+00 |
| N20 | CCBlade torque_Nm | 19996329.6 | 19996329.6 | +0.000e+00 |
| N20 | CCBlade power_W | 15830721.2 | 15830721.2 | +0.000e+00 |
| N20 | nodal thrust | 2488972.42 | 2488972.42 | +0.000e+00 |
| N20 | nodal torque | 19994536.9 | 19994536.9 | +0.000e+00 |
| N20 | nodal power | 15829302 | 15829302 | +0.000e+00 |
| N20 | bem keys that differ | none | | r max abs 0 m, reference twist max abs 0 deg |
| N30 | CCBlade thrust_N | 2488961.92 | 2488961.92 | +0.000e+00 |
| N30 | CCBlade torque_Nm | 19996329.6 | 19996329.6 | +0.000e+00 |
| N30 | CCBlade power_W | 15830721.2 | 15830721.2 | +0.000e+00 |
| N30 | nodal thrust | 2488972.42 | 2488972.42 | +0.000e+00 |
| N30 | nodal torque | 19995817.1 | 19995817.1 | +0.000e+00 |
| N30 | nodal power | 15830315.4 | 15830315.4 | +0.000e+00 |
| N30 | bem keys that differ | none | | r max abs 0 m, reference twist max abs 0 deg |
