# L5 T24 tight60: key true minus key false, 1e-6 / 60 s, against the single 1e-4 pair of L69

**Mesh of every number: merged gmsh N20** (GmshBladeMesh chord_divisions 20, span_aspect 1, tip_cap True, web_min_thickness 0.001, skin_reference mid; coupling 33091 nodes / 33138 elements, shell 38485 nodes), T22 snapshot (3d2c90af + T20 .so) for the 1e-6 runs, T20 snapshot for the 1e-4 true run, T22 for the 1e-4 false run (L69 twin check). One rigid twin (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`) for all four columns.

Difference = key true minus key false (abs; % of |key false|, pp for the deltas). Last column: |difference| inside the S6 band (1 % relative, 0.2 pp) as a criterion, not a statement that the key is a mesh effect. Verdicts: S5 band 5 %, the tool's, `ours vs SONATA [deck]`.

| quantity | true 1e-6 (11780238) | false 1e-6 (11780239) | **true - false, 1e-6** | true - false, 1e-4 (11778983 - 11779467, L69) | change of the effect 1e-6 vs 1e-4 | SONATA [deck] | verdict true 1e-6 | verdict false 1e-6 | in S6 band (1e-6) |
|---|---|---|---|---|---|---|---|---|---|
| power MW (last rev mean) | 15.3428 | 15.3978 | -0.0550; -0.357 % | -0.0509; -0.330 % | -0.027 % | 15.3109 | PASS [PASS] | PASS [PASS] | yes |
| torque MN m (last rev mean) | 19.3800 | 19.4495 | -0.0695; -0.357 % | -0.0643; -0.330 % | -0.027 % | 19.3399 | PASS [PASS] | PASS [PASS] | yes |
| thrust MN (last rev mean) | 2.2254 | 2.2361 | -0.0108; -0.482 % | -0.0105; -0.469 % | -0.013 % | 2.1843 | PASS [PASS] | PASS [PASS] | yes |
| flex-rigid power % (pp) | -3.082 | -2.735 | -0.3475; -0.348 | -0.3213; -0.321 | -0.026 pp | -2.726 | RED [RED] | PASS [RED] | no |
| flex-rigid torque % (pp) | -3.082 | -2.735 | -0.3475; -0.348 | -0.3213; -0.321 | -0.026 pp | -2.717 | RED [RED] | PASS [RED] | no |
| flex-rigid thrust % (pp) | -10.590 | -10.157 | -0.4328; -0.433 | -0.4213; -0.421 | -0.011 pp | -11.780 | RED [RED] | RED [RED] | no |
| tip flap m, axis read z 117 (|.|) | 14.0877 | 14.1910 | -0.1033; -0.728 % | -0.0973; -0.686 % | -0.042 % | 15.0352 | RED | RED | yes |
| tip edge m, axis read z 117 (|.|) | 1.4223 | 1.4345 | -0.0122; -0.848 % | -0.0115; -0.799 % | -0.049 % | 1.5665 | RED | RED | yes |
| tip flap m, tip node csv (|.|) | 13.9929 | 14.0954 | -0.1025; -0.727 % | -0.0968; -0.687 % | -0.040 % | 15.0352 | RED [PASS] | RED [PASS] | yes |
| tip edge m, tip node csv (|.|) | 1.4271 | 1.4394 | -0.0122; -0.850 % | -0.0116; -0.804 % | -0.046 % | 1.5665 | RED [RED] | RED [RED] | yes |
| twist 0.6 R production deg | -0.3872 | -0.3788 | -0.0083; -2.201 % | -0.0078; -2.042 % | -0.158 % | -0.9086 | RED | RED | no |
| twist 0.6 R rigid-slab deg | -0.4320 | -0.4228 | -0.0092; -2.172 % | -0.0086; -2.032 % | -0.140 % | -0.9086 | RED | RED | no |
| twist 0.8 R production deg | -2.1812 | -2.1444 | -0.0368; -1.716 % | -0.0358; -1.666 % | -0.050 % | -2.4085 | RED | RED | no |
| twist 0.8 R rigid-slab deg | -2.4067 | -2.3617 | -0.0450; -1.905 % | -0.0438; -1.855 % | -0.050 % | -2.4085 | PASS | PASS | no |
| twist 0.95 R production deg | -4.3071 | -4.2702 | -0.0369; -0.864 % | -0.0444; -1.041 % | +0.176 % | -3.6716 | RED | RED | yes |
| twist 0.95 R rigid-slab deg | -5.3949 | -5.0172 | -0.3776; -7.527 % | -0.3764; -7.499 % | -0.028 % | -3.6716 | RED | RED | no |
