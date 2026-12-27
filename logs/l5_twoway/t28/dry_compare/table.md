# L5 T28: S6 band N20 (n20_sv_on-11778983) vs N30 (n30_sv_on-11779446); expected: kg_use_deformed_coords false, 1e-6, structural velocity on, 60 s

Meshes: merged gmsh chord_divisions 20 (33091 coupling nodes) and 30 (70681), tip_cap True, web_min_thickness 0.001; ONE configuration otherwise (case diff in README). One run per mesh, one rigid twin (BEM-only, same numbers at both meshes).
Means: per-window csv, last whole revolution; axis tip and rigid-slab twist: 4 snapshots 54/56/58/60 s; production twist: skin-weight strip read of the run. Band difference = (N20 - N30) / |N30| in %, pp for the deltas.

| quantity | N20 | N30 | N20 - N30 | difference (% of |N30|, pp for deltas) | S6 band (1 % / 0.2 pp) | S5 verdict N20 / N30 | OpenFAST SONATA |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.342 | +15.335 | +0.0066493 | +0.043 % | inside | PASS / PASS | +15.3109 |
| torque MN m (last-revolution mean) | +19.379 | +19.37 | +0.008399 | +0.043 % | inside | PASS / PASS | +19.3399 |
| thrust MN (last-revolution mean) | +2.2253 | +2.2239 | +0.0013829 | +0.062 % | inside | PASS / PASS | +2.1843 |
| flex-rigid power % of rigid | -3.0887 | -3.1307 | +0.042003 | +0.042 pp | inside | RED / RED | -2.7261 |
| flex-rigid torque % | -3.0887 | -3.1307 | +0.042003 | +0.042 pp | inside | RED / RED | -2.7170 |
| flex-rigid thrust % | -10.593 | -10.649 | +0.05556 | +0.056 pp | inside | RED / RED | -11.7799 |
| tip flap m, axis read z 117 | +14.086 | +14.029 | +0.056792 | +0.405 % | inside | RED / RED | +15.0352 |
| tip edge m, axis read z 117 (BD frame, - toward LE) | -1.4222 | -1.4214 | -0.00081036 | -0.057 % | inside | RED / RED | -1.5665 |
| tip flap m, tip node (csv) | +13.991 | +13.933 | +0.05884 | +0.422 % | inside | RED / RED | +15.0352 |
| tip edge m, tip node (csv, + toward LE) | +1.427 | +1.4252 | +0.001749 | +0.123 % | inside | RED / RED | -1.5665 |
| twist 0.6 R deg, production read | -0.38731 | -0.38899 | +0.0016788 | +0.432 % | inside | RED / RED | -0.9086 |
| twist 0.6 R deg, rigid-slab read | -0.4321 | -0.4389 | +0.0067972 | +1.549 % | OUTSIDE | RED / RED | -0.9086 |
| twist 0.8 R deg, production read | -2.1815 | -2.0481 | -0.13346 | -6.517 % | OUTSIDE | RED / RED | -2.4085 |
| twist 0.8 R deg, rigid-slab read | -2.407 | -2.6351 | +0.22814 | +8.658 % | OUTSIDE | PASS / RED | -2.4085 |
| twist 0.95 R deg, production read | -4.3124 | -4.3262 | +0.013774 | +0.318 % | inside | RED / RED | -3.6716 |
| twist 0.95 R deg, rigid-slab read | -5.3955 | -5.8516 | +0.45607 | +7.794 % | OUTSIDE | RED / RED | -3.6716 |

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
| maxU_growth_last5s_over_prev5s | 0.999414 | 0.999437 |
| tip_flap_pk_pk_last_rev_m | 0.22004 | 0.21409 |
| power_drift_last_vs_prev_rev | 6.56741e-09 | 3.28513e-08 |
| thrust_drift_last_vs_prev_rev | -1.13194e-08 | -2.8316e-09 |
| torque_drift_last_vs_prev_rev | 9.09877e-09 | 2.14564e-08 |

K_G rebuilds (tool, solid.log): n20 step 1 def_ratio 4.76e-08, step 663 def_ratio 0.01; n30 step 1 def_ratio 4.61e-08, step 664 def_ratio 0.01
