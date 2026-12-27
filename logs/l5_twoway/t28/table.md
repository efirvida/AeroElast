# L5 T28: S6 band N20 (n20_sv_tight60_kgu_false-11780239) vs N30 (n30_sv_tight60_kgu_false-11781412); expected: kg_use_deformed_coords false, 1e-6, structural velocity on, 60 s

Meshes: merged gmsh chord_divisions 20 (33091 coupling nodes) and 30 (70681), tip_cap True, web_min_thickness 0.001; ONE configuration otherwise (case diff in README). One run per mesh, one rigid twin (BEM-only, same numbers at both meshes).
Means: per-window csv, last whole revolution; axis tip and rigid-slab twist: 4 snapshots 54/56/58/60 s; production twist: skin-weight strip read of the run. Band difference = (N20 - N30) / |N30| in %, pp for the deltas.

| quantity | N20 | N30 | N20 - N30 | difference (% of |N30|, pp for deltas) | S6 band (1 % / 0.2 pp) | S5 verdict N20 / N30 | OpenFAST SONATA |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.398 | +15.393 | +0.0048631 | +0.032 % | inside | PASS / PASS | +15.3109 |
| torque MN m (last-revolution mean) | +19.449 | +19.443 | +0.006143 | +0.032 % | inside | PASS / PASS | +19.3399 |
| thrust MN (last-revolution mean) | +2.2361 | +2.235 | +0.0011263 | +0.050 % | inside | PASS / PASS | +2.1843 |
| flex-rigid power % of rigid | -2.7347 | -2.7654 | +0.030719 | +0.031 pp | inside | PASS / PASS | -2.7261 |
| flex-rigid torque % | -2.7347 | -2.7654 | +0.030721 | +0.031 pp | inside | PASS / PASS | -2.7170 |
| flex-rigid thrust % | -10.157 | -10.203 | +0.045251 | +0.045 pp | inside | RED / RED | -11.7799 |
| tip flap m, axis read z 117 | +14.191 | +14.142 | +0.048969 | +0.346 % | inside | RED / RED | +15.0352 |
| tip edge m, axis read z 117 (BD frame, - toward LE) | -1.4345 | -1.434 | -0.0004742 | -0.033 % | inside | RED / RED | -1.5665 |
| tip flap m, tip node (csv) | +14.095 | +14.044 | +0.05111 | +0.364 % | inside | RED / RED | +15.0352 |
| tip edge m, tip node (csv, + toward LE) | +1.4394 | +1.4381 | +0.0012871 | +0.090 % | inside | RED / RED | -1.5665 |
| twist 0.6 R deg, production read | -0.37884 | -0.3805 | +0.0016628 | +0.437 % | inside | RED / RED | -0.9086 |
| twist 0.6 R deg, rigid-slab read | -0.42279 | -0.42961 | +0.0068199 | +1.587 % | OUTSIDE | RED / RED | -0.9086 |
| twist 0.8 R deg, production read | -2.1444 | -2.0284 | -0.11605 | -5.721 % | OUTSIDE | RED / RED | -2.4085 |
| twist 0.8 R deg, rigid-slab read | -2.3617 | -2.5312 | +0.16943 | +6.694 % | OUTSIDE | PASS / RED | -2.4085 |
| twist 0.95 R deg, production read | -4.2702 | -4.259 | -0.011247 | -0.264 % | inside | RED / RED | -3.6716 |
| twist 0.95 R deg, rigid-slab read | -5.0172 | -5.2838 | +0.26651 | +5.044 % | OUTSIDE | RED / RED | -3.6716 |

Verdicts are the tool's (S5, 5 %), nothing widened. 'NEAR THE LIMIT' = within 20 % of the S6 limit: one run per mesh cannot decide it.

Outside the band (4): twist 0.6 R deg, rigid-slab read; twist 0.8 R deg, production read; twist 0.8 R deg, rigid-slab read; twist 0.95 R deg, rigid-slab read
Near the limit (0): none
S5 verdict changed N20 -> N30: twist 0.8 R deg, rigid-slab read

## Rigid twins (flex-rigid deltas use the same rigid numbers at both meshes?)

- thrust_N: N20 twin 2488961.9207933424, N30 twin 2488961.9207933424, difference +0.000e+00
- torque_Nm: N20 twin 19996329.613736656, N30 twin 19996329.613736656, difference +0.000e+00
- power_W: N20 twin 15830721.197745327, N30 twin 15830721.197745327, difference +0.000e+00
- nodes N20 33091, N30 70681 (the BEM-only rigid record does not depend on them); r_m and twist_ref_deg identical: True

## Health (logs/l5_twoway/t22/health.py)

| | N20 | N30 |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.999348 | 0.99937 |
| tip_flap_pk_pk_last_rev_m | 0.22652 | 0.22109 |
| power_drift_last_vs_prev_rev | -4.41687e-08 | 1.99313e-06 |
| thrust_drift_last_vs_prev_rev | -3.60462e-08 | 8.99919e-07 |
| torque_drift_last_vs_prev_rev | -5.4394e-08 | 1.96917e-06 |

K_G rebuilds (tool, solid.log): n20 step 1 def_ratio 0; n30 step 1 def_ratio 0
