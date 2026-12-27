# L5 T34: HEAD reproduction n20_sv_tight60_kgu_false-11780239 vs reference n20_sv_tight60_kgu_false-11780239 (N20, kg false, 1e-6, structural velocity on, 60 s)

Same rigid twin in both (thrust / torque / power of the BEM-only rigid record: 2488961.9207933424 / 19996329.613736656 / 15830721.197745327; reference record equal: True).
d = (HEAD - reference) / |reference| in % (pp for the flexible-minus-rigid deltas). IDENTICAL <= 1e-4 (0.01 pp), SCATTER <= 1e-3 (0.1 pp), DIFFERENT above; see the docstring.

| quantity | reference | HEAD | HEAD - reference | d | class | S5 verdict ref / HEAD |
|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.397796 | +15.397796 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS |
| torque MN m | +19.449487 | +19.449487 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS |
| thrust MN | +2.2361463 | +2.2361463 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS |
| flex-rigid power % of rigid | -2.7347154 | -2.7347154 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | PASS / PASS |
| flex-rigid torque % | -2.7347156 | -2.7347156 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | PASS / PASS |
| flex-rigid thrust % | -10.157472 | -10.157472 | +0.000e+00 | +0.000e+00 pp | IDENTICAL | RED / RED |
| tip flap m, axis read z 117 | +14.190964 | +14.190964 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED |
| tip edge m, axis read z 117 | -1.4345064 | -1.4345064 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED |
| tip flap m, tip node (csv) | +14.095371 | +14.095371 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED |
| tip edge m, tip node (csv) | +1.4393554 | +1.4393554 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED |
| twist 0.6 R deg, production read | -0.37884117 | -0.37884117 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED |
| twist 0.6 R deg, rigid-slab read | -0.42278742 | -0.42278742 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED |
| twist 0.8 R deg, production read | -2.1444258 | -2.1444258 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED |
| twist 0.8 R deg, rigid-slab read | -2.361726 | -2.361726 | +0.000e+00 | +0.000e+00 % | IDENTICAL | PASS / PASS |
| twist 0.95 R deg, production read | -4.2702315 | -4.2702315 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED |
| twist 0.95 R deg, rigid-slab read | -5.0172491 | -5.0172491 | +0.000e+00 | +0.000e+00 % | IDENTICAL | RED / RED |

IDENTICAL 16 / SCATTER 0 / DIFFERENT 0 of 16 quantities
SCATTER: none
DIFFERENT: none

## Per-window agreement (bem_report.csv, 6000 common windows; relative difference HEAD vs reference)

| column | windows bit-identical | first differing window | max abs rel | max abs rel over windows 5001-6000 | last window |
|---|---|---|---|---|---|
| Tip Disp Y [m] | 6000 / 6000 | None | 0.000e+00 | 0.000e+00 | +0.000e+00 |
| Tip Disp X [m] | 6000 / 6000 | None | 0.000e+00 | 0.000e+00 | +0.000e+00 |
| Thrust [N] | 6000 / 6000 | None | 0.000e+00 | 0.000e+00 | +0.000e+00 |
| Torque [N.m] | 6000 / 6000 | None | 0.000e+00 | 0.000e+00 | +0.000e+00 |
| Power [W] | 6000 / 6000 | None | 0.000e+00 | 0.000e+00 | +0.000e+00 |

## Health (logs/l5_twoway/t22/health.py, labels ref / head)

| | reference | HEAD |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.999348 | 0.999348 |
| tip_flap_pk_pk_last_rev_m | 0.22652 | 0.22652 |
| power_drift_last_vs_prev_rev | -4.41687e-08 | -4.41687e-08 |
| thrust_drift_last_vs_prev_rev | -3.60462e-08 | -3.60462e-08 |
| torque_drift_last_vs_prev_rev | -5.4394e-08 | -5.4394e-08 |

K_G rebuilds (tool, solid.log): reference step 1 def_ratio 0; HEAD step 1 def_ratio 0

Iterations / cost / early windows: read_t34_main-<job>.out (health_early.py, cost.py, analyze.py).
