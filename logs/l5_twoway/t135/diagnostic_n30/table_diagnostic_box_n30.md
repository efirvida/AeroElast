# DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows): L5 T135 box_n30 (BEM fed by box_skin) beside its flat_cut partner of the accepted table (T128)

**This is not a row of the T135 table and no verdict of the pre-set is issued for it.** The run failed one health gate of the pre-set (`converged_ok`: 5998 converged windows of 6000 against the minimum 5999; windows [43, 45] at the iteration cap), so under the pre-set none of its rows is read. It is read here by the user's decision of 2026-12-27, recorded with its ground and limits in `logs/l5_twoway/t135/diagnostic_n30/README.md` (sha256 f94a5a3813f2...). Rows, references (OpenFAST BeamDyn style 0R), bands and classes are T128's, unchanged; classes are listed as information. T135 stays a one-mesh result under the pre-set (N20). A row nearer to OpenFAST is not thereby more correct.

## DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows): Run and health read

| case | run | flat_cut partner | failed under the pre-set | strips reading the box | fallback strips (read the ring) | W stations a fallback strip brackets | root-search failures |
|---|---|---|---|---|---|---|---|
| box_n30 | /scratch/leahk/eduardo.donestevez/l5_twoway/t135/box_n30-11801339 | /scratch/leahk/eduardo.donestevez/l5_twoway/t126/cut_n30-11800097 | health (T61 verdict and drift) (converged_ok alone) | 44 of 53 | [0, 1, 2, 3, 48, 49, 50, 51, 52] | none | recorded, none |

## DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows): box_n30 beside its `flat_cut` partner cut_n30-11800097 (classes as information)

| row (unit) | 0R | box | gap | class (information) | cut (T128) | gap | class | box - cut | class differs |
|---|---|---|---|---|---|---|---|---|---|
| P1 (MW) | +15.274 | +15.425 | +0.1508 | PASS | +15.27 | -0.004222 | PASS | +0.1551 | no |
| P2 (MN m) | +19.293 | +19.483 | +0.1905 | PASS | +19.288 | -0.005334 | PASS | +0.1959 | no |
| P3 (MN) | +2.175 | +2.2762 | +0.1011 | PASS | +2.2332 | +0.05821 | PASS | +0.04294 | no |
| D1 nodal (pp) | -3.8421 | -3.1714 | +0.6707 | resolved+ | -4.1225 | -0.2804 | resolved- | +0.9511 | YES |
| D1 diag, CCBlade (pp) | -3.8421 | -2.5653 | +1.277 | resolved+ | -3.5447 | +0.2973 | resolved+ | +0.9795 | no |
| D2 nodal (pp) | -3.8421 | -3.1692 | +0.6728 | resolved+ | -4.1216 | -0.2796 | resolved- | +0.9524 | YES |
| D2 diag, CCBlade (pp) | -3.8421 | -2.5653 | +1.277 | resolved+ | -3.5447 | +0.2973 | resolved+ | +0.9795 | no |
| D3 nodal (pp) | -12.429 | -8.9818 | +3.447 | resolved+ | -10.756 | +1.673 | resolved+ | +1.774 | no |
| D3 diag, CCBlade (pp) | -12.429 | -8.5489 | +3.88 | resolved+ | -10.274 | +2.155 | resolved+ | +1.725 | no |
| F1 (m) | +13.608 | +14.834 | +1.226 | RED+ | +14.197 | +0.5891 | PASS | +0.6373 | YES |
| E1 (m) | -1.4343 | -1.4733 | -0.03903 | PASS | -1.4338 | +0.0005485 | PASS | -0.03957 | no |
| W1 (deg) | -0.97102 | -0.4408 | +0.5302 | diag RED- | -0.38601 | +0.585 | diag RED- | -0.05478 | no |
| W2 (deg) | -2.5525 | -1.7818 | +0.7708 | diag RED- | -1.9405 | +0.612 | diag RED- | +0.1587 | no |
| W3 (deg) | -3.8499 | -3.2113 | +0.6386 | NOT CLASSED (L274) | -4.2142 | -0.3643 | NOT CLASSED (L274) | +1.003 | no |
| R1 (MW) | +15.884 | +15.831 | -0.05345 | PASS | +15.831 | -0.05345 | PASS | +0 | no |
| R2 (MN m) | +20.064 | +19.996 | -0.06751 | PASS | +19.996 | -0.06751 | PASS | +0 | no |
| R3 (MN) | +2.4837 | +2.489 | +0.005231 | PASS | +2.489 | +0.005231 | PASS | +0 | no |

## DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows): W rows: the fed read beside the `flat_cut` RE-READ of the same mean field (a re-read, not a row)

| row | fed read of box_n30 | flat_cut re-read of its mean field | status of the re-read | fed read of the flat_cut partner (T128) |
|---|---|---|---|---|
| W1 | -0.4408 | -0.34136 | re-read | -0.38601 |
| W2 | -1.7818 | -1.8667 | re-read | -1.9405 |
| W3 | -3.2113 | -4.1763 | re-read | -4.2142 |

## DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows): Fed elastic twist per strip from 0.9 R to the tip (deg, mesh sense; mean of the last revolution of the csv the BEM read)

Status: re-read gates passed. Fallback strips of the run (read the ring): [0, 1, 2, 3, 48, 49, 50, 51, 52].
Sign changes of the strip-to-strip step: 2 (a monotonic profile has none).

| strip | r (m) | r/R | reads | fed twist | step from the previous strip | flat_cut re-read | ring read |
|---|---|---|---|---|---|---|---|
| 44 | 109.031 | 0.9013 | box | -2.8884 | - | -3.7900 | -3.7788 |
| 45 | 111.419 | 0.9210 | box | -2.9703 | -0.0819 | -3.7722 | -3.7627 |
| 46 | 113.807 | 0.9408 | box | -3.0135 | -0.0432 | -3.8333 | -3.8303 |
| 47 | 116.194 | 0.9605 | box | -3.4372 | -0.4238 | -4.5680 | -4.5407 |
| 48 | 118.582 | 0.9803 | ring (fallback) | -3.7620 | -0.3248 | -3.7828 | -3.7609 |
| 49 | 119.215 | 0.9855 | ring (fallback) | -3.3561 | +0.4059 | -3.3926 | -3.3549 |
| 50 | 119.800 | 0.9903 | ring (fallback) | -3.1779 | +0.1782 | -3.2121 | -3.1766 |
| 51 | 120.385 | 0.9952 | ring (fallback) | -3.3503 | -0.1724 | -3.3539 | -3.3490 |
| 52 | 120.970 | 1.0000 | ring (fallback) | -3.7550 | -0.4047 | -3.7339 | -3.7538 |

## DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows): N30 minus N20 of the box column (diagnostic, not a mesh statement of the pre-set)

N20: `result_box_n20.json` (read under the pre-set). N30: this diagnostic read. The S6 arithmetic (1 % on values, 0.2 pp on deltas) is shown as information: diagnostic, not a mesh statement of the pre-set. Two meshes are a difference, not a convergence proof.

| row | box N20 | box N30 (diagnostic) | N30 - N20 | share | S6 arithmetic | cut d_mesh (T128) | cut S6 |
|---|---|---|---|---|---|---|---|
| P1 | +15.434 | +15.425 | -0.00984 | 1.3 % of band | inside | 0.0028 | inside |
| P2 | +19.496 | +19.483 | -0.01243 | 1.3 % of band | inside | 0.0036 | inside |
| P3 | +2.2809 | +2.2762 | -0.004689 | 4.3 % of band | inside | 0.00097 | inside |
| D1 | -3.1116 | -3.1714 | -0.05975 | 0.30 of 0.2 pp | inside | 0.018 | inside |
| D1 diag | -2.5031 | -2.5653 | -0.06216 | 0.31 of 0.2 pp | inside | 0.018 | inside |
| D2 | -3.1107 | -3.1692 | -0.05851 | 0.29 of 0.2 pp | inside | 0.018 | inside |
| D2 diag | -2.5031 | -2.5653 | -0.06216 | 0.31 of 0.2 pp | inside | 0.018 | inside |
| D3 | -8.7817 | -8.9818 | -0.2002 | 1.00 of 0.2 pp | OUTSIDE | 0.037 | inside |
| D3 diag | -8.3606 | -8.5489 | -0.1884 | 0.94 of 0.2 pp | inside | 0.039 | inside |
| F1 | +14.931 | +14.834 | -0.09744 | 14 % of band | inside | 0.0049 | inside |
| E1 | -1.4762 | -1.4733 | +0.002883 | 4 % of band | inside | 0.0016 | inside |
| W1 | -0.43807 | -0.4408 | -0.002724 | 5.6 % of band | inside | 0.001 | inside |
| W2 | -1.7644 | -1.7818 | -0.0174 | 14 % of band | inside | 0.02 | OUTSIDE |
| W3 | -3.1518 | -3.2113 | -0.0595 | 31 % of band | OUTSIDE | 0.014 | inside |
| R1 | +15.831 | +15.831 | +0 | 0 % of band | inside | 0 | inside |
| R2 | +19.996 | +19.996 | +0 | 0 % of band | inside | 0 | inside |
| R3 | +2.489 | +2.489 | +0 | 0 % of band | inside | 0 | inside |

## DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows): Figures of the pre-set (section 3) beside the measurement: listed, no verdict of the pre-set is issued

| cell | figure written before the runs | measured | measured - figure |
|---|---|---|---|
| P3 N30 | up by about +0.02 (box - cut) | +0.0429 | - |
| D1 N30 | +0.30 to +1.50 pp (box - cut) | +0.9511 | - |
| D2 N30 | +0.30 to +1.50 pp (box - cut) | +0.9524 | - |
| D3 N30 | +1.60 pp (box - cut) | +1.7737 | +0.1737 |
| F1 N30 | up by 0.05 - 0.15 (box - cut) | +0.6373 | - |
| W1 N30 | -0.48 deg (fed read) | -0.4408 | +0.0392 |
| W2 N30 | -1.85 deg (fed read) | -1.7818 | +0.0682 |
| W3 N30 | -3.25 deg (fed read) | -3.2113 | +0.0387 |

## DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows): Rigid twin: this read's (the run's own `case/fluid.yaml`) beside T128's (expected equal: the estimator does not act on a rigid blade)

| mesh | quantity | this read | T128 | relative difference |
|---|---|---|---|---|
| N30 | CCBlade thrust_N | 2488961.92 | 2488961.92 | +0.000e+00 |
| N30 | CCBlade torque_Nm | 19996329.6 | 19996329.6 | +0.000e+00 |
| N30 | CCBlade power_W | 15830721.2 | 15830721.2 | +0.000e+00 |
| N30 | nodal thrust | 2488972.42 | 2488972.42 | +0.000e+00 |
| N30 | nodal torque | 19995817.1 | 19995817.1 | +1.332e-15 |
| N30 | nodal power | 15830315.4 | 15830315.4 | +1.332e-15 |
| N30 | bem keys that differ | {'twist_estimator': ['box_skin', 'flat_cut']} | | |
