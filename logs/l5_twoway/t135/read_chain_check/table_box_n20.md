# DRY VALIDATION, NOT T135 RESULTS. L5 T135: BEM fed by the box_skin read beside the accepted flat_cut table (T128), box_n20 only (the other run not finished)

**DRY VALIDATION: the flat_cut partner runs of T126 stand in for the box runs. No number here is a T135 result.**

Rows, references (OpenFAST BeamDyn style 0R), bands and classes: T128's, unchanged. Box column: the coupled runs whose BEM is fed by `twist_estimator: box_skin` over the whole span; their W rows are the read that fed the BEM (a box read; a fallback strip reads the ring). Cut column: `logs/l5_twoway/t128/result.json`, the `flat_cut` partner that differs by the one estimator line. Two meshes are a difference, not a convergence proof; a row nearer to OpenFAST is not thereby more correct.

## Runs and health gates (checked before any row)

| case | run | flat_cut partner | failed gates | strips reading the box | fallback strips (read the ring) | W stations a fallback strip brackets | root-search failures |
|---|---|---|---|---|---|---|---|
| box_n20 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n20-11800099 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n20-11800099 | none | flat_cut run (stand-in) | [0] | not applicable | recorded, none |
| box_n30 | run not finished | cut_n30 | | | | | |

## N20

| row (unit) | 0R | box | gap | class | cut (T128) | gap | class | box - cut | class changed |
|---|---|---|---|---|---|---|---|---|---|
| P1 (MW) | +15.274 | +15.267 | -0.007036 | PASS | +15.267 | -0.007036 | PASS | +0 | no |
| P2 (MN m) | +19.293 | +19.284 | -0.008889 | PASS | +19.284 | -0.008889 | PASS | +0 | no |
| P3 (MN) | +2.175 | +2.2323 | +0.05724 | PASS | +2.2323 | +0.05724 | PASS | +0 | no |
| D1 nodal (pp) | -3.8421 | -4.1406 | -0.2985 | resolved- | -4.1406 | -0.2985 | resolved- | -6.839e-14 | no |
| D1 diag, CCBlade (pp) | -3.8421 | -3.5625 | +0.2795 | resolved+ | -3.5625 | +0.2795 | resolved+ | +0 | no |
| D2 nodal (pp) | -3.8421 | -4.1398 | -0.2977 | resolved- | -4.1398 | -0.2977 | resolved- | -7.105e-14 | no |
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

| row (unit) | 0R | box | gap | class | cut (T128) | gap | class | box - cut | class changed |
|---|---|---|---|---|---|---|---|---|---|
| P1 (MW) | +15.274 | run not finished |  |  | +15.27 | -0.004222 | PASS |  |  |
| P2 (MN m) | +19.293 | run not finished |  |  | +19.288 | -0.005334 | PASS |  |  |
| P3 (MN) | +2.175 | run not finished |  |  | +2.2332 | +0.05821 | PASS |  |  |
| D1 nodal (pp) | -3.8421 | run not finished |  |  | -4.1225 | -0.2804 | resolved- |  |  |
| D1 diag, CCBlade (pp) | -3.8421 | run not finished |  |  | -3.5447 | +0.2973 | resolved+ |  |  |
| D2 nodal (pp) | -3.8421 | run not finished |  |  | -4.1216 | -0.2796 | resolved- |  |  |
| D2 diag, CCBlade (pp) | -3.8421 | run not finished |  |  | -3.5447 | +0.2973 | resolved+ |  |  |
| D3 nodal (pp) | -12.429 | run not finished |  |  | -10.756 | +1.673 | resolved+ |  |  |
| D3 diag, CCBlade (pp) | -12.429 | run not finished |  |  | -10.274 | +2.155 | resolved+ |  |  |
| F1 (m) | +13.608 | run not finished |  |  | +14.197 | +0.5891 | PASS |  |  |
| E1 (m) | -1.4343 | run not finished |  |  | -1.4338 | +0.0005485 | PASS |  |  |
| W1 (deg) | -0.97102 | run not finished |  |  | -0.38601 | +0.585 | diag RED- |  |  |
| W2 (deg) | -2.5525 | run not finished |  |  | -1.9405 | +0.612 | diag RED- |  |  |
| W3 (deg) | -3.8499 | run not finished |  |  | -4.2142 | -0.3643 | NOT CLASSED (L274) |  |  |
| R1 (MW) | +15.884 | run not finished |  |  | +15.831 | -0.05345 | PASS |  |  |
| R2 (MN m) | +20.064 | run not finished |  |  | +19.996 | -0.06751 | PASS |  |  |
| R3 (MN) | +2.4837 | run not finished |  |  | +2.489 | +0.005231 | PASS |  |  |

## W rows: the fed read (the row) beside the `flat_cut` RE-READ of the same mean field (a re-read, not a row)

| row, mesh | fed read of the box run (row) | flat_cut re-read of the box run's mean field | status of the re-read | fed read of the flat_cut partner (T128) |
|---|---|---|---|---|
| W1 N20 | -0.38704 | -0.38664 | re-read | -0.38704 |
| W1 N30 | run not finished | - | no re-read product | -0.38601 |
| W2 N20 | -1.9603 | -1.9595 | re-read | -1.9603 |
| W2 N30 | run not finished | - | no re-read product | -1.9405 |
| W3 N20 | -4.2285 | -4.2275 | re-read | -4.2285 |
| W3 N30 | run not finished | - | no re-read product | -4.2142 |

## Mesh statement (as T128: d_mesh = abs(N30 - N20); S6 = 1 % on values, 0.2 pp on deltas)

Needs both meshes: one run not finished. Nothing is said of the mesh dependence of the box column.

## Prediction of the pre-set (section 3), written before the runs

D3 nodal: box minus cut against the point +1.9 / +1.6 pp (N20 / N30), HIT within 0.2 pp. D1, D2 nodal: box minus cut inside +0.3 to +1.5 pp. W1 - W3: the fed read against -0.48 / -1.85 / -3.25 deg, HIT within 0.05 deg.

| cell | predicted | measured | measured - predicted | beyond the HIT limit by | verdict |
|---|---|---|---|---|---|
| D1 nodal N20 | +0.30 to +1.50 pp (shift) | -0.0000 | interval | 0.3000 | MISS |
| D2 nodal N20 | +0.30 to +1.50 pp (shift) | -0.0000 | interval | 0.3000 | MISS |
| D3 nodal N20 | +1.90 pp (shift) | +0.0000 | -1.9000 | 1.7000 | MISS |
| W1 N20 | -0.48 deg (value) | -0.3870 | +0.0930 | 0.0430 | MISS |
| W2 N20 | -1.85 deg (value) | -1.9603 | -0.1103 | 0.0603 | MISS |
| W3 N20 | -3.25 deg (value) | -4.2285 | -0.9785 | 0.9285 | MISS |

Stated in the pre-set without a HIT rule (listed, no verdict):

- P3 N20: stated up by about +0.02 MN; measured box - cut +0.0000 MN.
- F1 N20: stated up by 0.05 - 0.15 m and "may leave the 5 % band"; measured box - cut +0.0000 m (outside the stated range); class changed: no.

Class changes against the flat_cut partner on the same mesh: none. A MISS is reported with its size; its cause is NOT SHOWN unless a measurement shows it.

## Rigid twins: this task's (the run's own `case/fluid.yaml`) beside T128's (expected equal: the estimator does not act on a rigid blade)

| mesh | quantity | this task | T128 | relative difference |
|---|---|---|---|---|
| N20 | CCBlade thrust_N | 2488961.92 | 2488961.92 | +0.000e+00 |
| N20 | CCBlade torque_Nm | 19996329.6 | 19996329.6 | +0.000e+00 |
| N20 | CCBlade power_W | 15830721.2 | 15830721.2 | +0.000e+00 |
| N20 | nodal thrust | 2488972.42 | 2488972.42 | +0.000e+00 |
| N20 | nodal torque | 19994536.9 | 19994536.9 | +0.000e+00 |
| N20 | nodal power | 15829302 | 15829302 | +0.000e+00 |
| N20 | bem keys that differ | none | | r max abs 0 m, reference twist max abs 0 deg |
| N30 | run not finished | | | |
