# L5 T34: HEAD reproduction n20_sv_tight60_kgu_false-11782193 vs reference n20_sv_tight60_kgu_false-11780239 (N20, kg false, 1e-6, structural velocity on, 60 s)

Same rigid twin in both (thrust / torque / power of the BEM-only rigid record: 2488961.9207933424 / 19996329.613736656 / 15830721.197745327; reference record equal: True).
d = (HEAD - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 1e-4 (0.01 pp), SCATTER <= 1e-3 (0.1 pp), DIFFERENT above; see the docstring.

| quantity | reference | HEAD | HEAD - reference | d | class | S5 verdict ref / HEAD |
|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.397796 | +15.397808 | +1.243e-05 | +8.073e-05 % | IDENTICAL | PASS / PASS |
| torque MN m | +19.449487 | +19.449502 | +1.539e-05 | +7.913e-05 % | IDENTICAL | PASS / PASS |
| thrust MN | +2.2361463 | +2.2361471 | +8.111e-07 | +3.627e-05 % | IDENTICAL | PASS / PASS |
| flex-rigid power % of rigid | -2.7347154 | -2.7346368 | +7.852e-05 | +7.852e-05 pp | IDENTICAL | PASS / PASS |
| flex-rigid torque % | -2.7347156 | -2.7346386 | +7.697e-05 | +7.697e-05 pp | IDENTICAL | PASS / PASS |
| flex-rigid thrust % | -10.157472 | -10.15744 | +3.259e-05 | +3.259e-05 pp | IDENTICAL | RED / RED |
| tip flap m, axis read z 117 | +14.190964 | +14.190936 | -2.861e-05 | -2.016e-04 % | IDENTICAL | RED / RED |
| tip edge m, axis read z 117 | -1.4345064 | -1.4345067 | -2.097e-07 | -1.462e-05 % | IDENTICAL | RED / RED |
| tip flap m, tip node (csv) | +14.095371 | +14.095393 | +2.175e-05 | +1.543e-04 % | IDENTICAL | RED / RED |
| tip edge m, tip node (csv) | +1.4393554 | +1.4393581 | +2.657e-06 | +1.846e-04 % | IDENTICAL | RED / RED |
| twist 0.6 R deg, production read | -0.37884117 | -0.37883937 | +1.801e-06 | +4.753e-04 % | IDENTICAL | RED / RED |
| twist 0.6 R deg, rigid-slab read | -0.42278742 | -0.42279862 | -1.120e-05 | -2.648e-03 % | IDENTICAL | RED / RED |
| twist 0.8 R deg, production read | -2.1444258 | -2.1444229 | +2.870e-06 | +1.338e-04 % | IDENTICAL | RED / RED |
| twist 0.8 R deg, rigid-slab read | -2.361726 | -2.3617327 | -6.716e-06 | -2.843e-04 % | IDENTICAL | PASS / PASS |
| twist 0.95 R deg, production read | -4.2702315 | -4.2702347 | -3.267e-06 | -7.650e-05 % | IDENTICAL | RED / RED |
| twist 0.95 R deg, rigid-slab read | -5.0172491 | -5.017235 | +1.409e-05 | +2.808e-04 % | IDENTICAL | RED / RED |

IDENTICAL 16 / SCATTER 0 / DIFFERENT 0 of 16 quantities
SCATTER: none
DIFFERENT: none

## Per-window agreement (bem_report.csv, 6000 common windows; relative difference HEAD vs reference)

| column | windows bit-identical | first differing window | max abs rel | max abs rel over windows 5001-6000 | last window |
|---|---|---|---|---|---|
| Tip Disp Y [m] | 565 / 6000 | 16 | 4.231e-05 | 1.127e-05 | -1.127e-05 |
| Tip Disp X [m] | 391 / 6000 | 14 | 5.308e-05 | 1.379e-05 | -6.214e-06 |
| Thrust [N] | 316 / 6000 | 19 | 2.287e-05 | 1.567e-05 | +1.795e-06 |
| Torque [N.m] | 130 / 6000 | 18 | 5.778e-05 | 4.457e-05 | +1.190e-05 |
| Power [W] | 176 / 6000 | 20 | 5.813e-05 | 4.451e-05 | +1.176e-05 |

## Health (logs/l5_twoway/t22/health.py, labels ref / head)

| | reference | HEAD |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.999348 | 0.99934 |
| tip_flap_pk_pk_last_rev_m | 0.22652 | 0.22648 |
| power_drift_last_vs_prev_rev | -4.41687e-08 | 2.04485e-07 |
| thrust_drift_last_vs_prev_rev | -3.60462e-08 | 7.82878e-08 |
| torque_drift_last_vs_prev_rev | -5.4394e-08 | 1.94264e-07 |

K_G rebuilds (tool, solid.log): reference step 1 def_ratio 0; HEAD step 1 def_ratio 0

Iterations / cost / early windows: read_t34_main-<job>.out (health_early.py, cost.py, analyze.py).
