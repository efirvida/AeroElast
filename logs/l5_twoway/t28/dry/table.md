# L5 T28: S6 band N20 (n20_sv_tight60_kgu_false-11780239) vs N30 (n30_sv_on-11779446); expected: kg_use_deformed_coords false, 1e-6, structural velocity on, 60 s

Meshes: merged gmsh chord_divisions 20 (33091 coupling nodes) and 30 (70681), tip_cap True, web_min_thickness 0.001; ONE configuration otherwise (case diff in README). One run per mesh, one rigid twin (BEM-only, same numbers at both meshes).
Means: per-window csv, last whole revolution; axis tip and rigid-slab twist: 4 snapshots 54/56/58/60 s; production twist: skin-weight strip read of the run. Band difference = (N20 - N30) / |N30| in %, pp for the deltas.

| quantity | N20 | N30 | N20 - N30 | difference (% of |N30|, pp for deltas) | S6 band (1 % / 0.2 pp) | S5 verdict N20 / N30 | OpenFAST SONATA |
|---|---|---|---|---|---|---|---|
| power MW (last-revolution mean) | +15.398 | +15.335 | +0.062688 | +0.409 % | inside | PASS / PASS | +15.3109 |
| torque MN m (last-revolution mean) | +19.449 | +19.37 | +0.079183 | +0.409 % | inside | PASS / PASS | +19.3399 |
| thrust MN (last-revolution mean) | +2.2361 | +2.2239 | +0.012233 | +0.550 % | inside | PASS / PASS | +2.1843 |
| flex-rigid power % of rigid | -2.7347 | -3.1307 | +0.39599 | +0.396 pp | OUTSIDE | PASS / RED | -2.7261 |
| flex-rigid torque % | -2.7347 | -3.1307 | +0.39599 | +0.396 pp | OUTSIDE | PASS / RED | -2.7170 |
| flex-rigid thrust % | -10.157 | -10.649 | +0.4915 | +0.491 pp | OUTSIDE | RED / RED | -11.7799 |
| tip flap m, axis read z 117 | +14.191 | +14.029 | +0.16167 | +1.152 % | NEAR THE LIMIT | RED / RED | +15.0352 |
| tip edge m, axis read z 117 (BD frame, - toward LE) | -1.4345 | -1.4214 | -0.013155 | -0.926 % | NEAR THE LIMIT | RED / RED | -1.5665 |
| tip flap m, tip node (csv) | +14.095 | +13.933 | +0.16278 | +1.168 % | NEAR THE LIMIT | RED / RED | +15.0352 |
| tip edge m, tip node (csv, + toward LE) | +1.4394 | +1.4252 | +0.014153 | +0.993 % | NEAR THE LIMIT | RED / RED | -1.5665 |
| twist 0.6 R deg, production read | -0.37884 | -0.38899 | +0.010148 | +2.609 % | OUTSIDE | RED / RED | -0.9086 |
| twist 0.6 R deg, rigid-slab read | -0.42279 | -0.4389 | +0.016112 | +3.671 % | OUTSIDE | RED / RED | -0.9086 |
| twist 0.8 R deg, production read | -2.1444 | -2.0481 | -0.096368 | -4.705 % | OUTSIDE | RED / RED | -2.4085 |
| twist 0.8 R deg, rigid-slab read | -2.3617 | -2.6351 | +0.27336 | +10.374 % | OUTSIDE | PASS / RED | -2.4085 |
| twist 0.95 R deg, production read | -4.2702 | -4.3262 | +0.055983 | +1.294 % | OUTSIDE | RED / RED | -3.6716 |
| twist 0.95 R deg, rigid-slab read | -5.0172 | -5.8516 | +0.83436 | +14.259 % | OUTSIDE | RED / RED | -3.6716 |

Verdicts are the tool's (S5, 5 %), nothing widened. 'NEAR THE LIMIT' = within 20 % of the S6 limit: one run per mesh cannot decide it.

Outside the band (9): flex-rigid power % of rigid; flex-rigid torque %; flex-rigid thrust %; twist 0.6 R deg, production read; twist 0.6 R deg, rigid-slab read; twist 0.8 R deg, production read; twist 0.8 R deg, rigid-slab read; twist 0.95 R deg, production read; twist 0.95 R deg, rigid-slab read
Near the limit (4): tip flap m, axis read z 117; tip edge m, axis read z 117 (BD frame, - toward LE); tip flap m, tip node (csv); tip edge m, tip node (csv, + toward LE)
S5 verdict changed N20 -> N30: flex-rigid power % of rigid; flex-rigid torque %; twist 0.8 R deg, rigid-slab read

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
| maxU_growth_last5s_over_prev5s | 0.999348 | 0.999437 |
| tip_flap_pk_pk_last_rev_m | 0.22652 | 0.21409 |
| power_drift_last_vs_prev_rev | -4.41687e-08 | 3.28513e-08 |
| thrust_drift_last_vs_prev_rev | -3.60462e-08 | -2.8316e-09 |
| torque_drift_last_vs_prev_rev | -5.4394e-08 | 2.14564e-08 |

K_G rebuilds (tool, solid.log): n20 step 1 def_ratio 0; n30 step 1 def_ratio 4.61e-08, step 664 def_ratio 0.01
