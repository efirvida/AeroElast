# L5 T24 table: K_G on deformed coordinates (11778983, T23) vs K_G on reference coordinates (11779467)

**Mesh of every number: merged gmsh N20** (GmshBladeMesh chord_divisions 20, span_aspect 1, tip_cap True, web_min_thickness 0.001, skin_reference mid; coupling mesh 33091 nodes / 33138 elements, shell 38485 nodes). Same case except `kg_use_deformed_coords` (true / false) and the explicit-vs-default velocity keys; structural velocity on, WF false, cone_structure true, 60 s, 6000 windows. Flexible-minus-rigid uses ONE rigid twin (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`: 2.4890 MN, 19.9963 MN m, 15.8307 MW; BEM-only, independent of K_G) for both columns.

Reference = OpenFAST SONATA (deck in brackets where the tool has one). Verdict = S5 band 5 % (relative to the reference; for the flex-rigid rows the relative deviation of the delta), the tool's own. Last column: |K_G(ref) - K_G(def)| inside the S6 mesh band (1 % relative on means / tip displacements / twists, 0.2 pp on the deltas), applied as the declared criterion, not a statement that the K_G choice is a mesh effect.

| quantity | K_G deformed (11778983) | K_G reference (11779467) | difference ref - def (abs; % of |deformed|) | OpenFAST SONATA [deck] | verdict deformed | verdict reference | inside S6 band |
|---|---|---|---|---|---|---|---|
| power MW (last rev mean) | 15.3418 | 15.3926 | +0.0509; +0.33 % | 15.3109 [15.3513] | PASS [PASS] | PASS [PASS] | yes |
| torque MN m (last rev mean) | 19.3787 | 19.4430 | +0.0643; +0.33 % | 19.3399 [19.3908] | PASS [PASS] | PASS [PASS] | yes |
| thrust MN (last rev mean) | 2.2253 | 2.2358 | +0.0105; +0.47 % | 2.1843 [2.1857] | PASS [PASS] | PASS [PASS] | yes |
| flex-rigid power % (pp of rigid) | -3.089 | -2.767 | +0.321 pp; +10.4 % of the delta | -2.726 [-2.469] | RED [RED] | PASS [RED] | no |
| flex-rigid torque % (pp of rigid) | -3.089 | -2.767 | +0.321 pp; +10.4 % of the delta | -2.717 [-2.461] | RED [RED] | PASS [RED] | no |
| flex-rigid thrust % (pp of rigid) | -10.593 | -10.172 | +0.421 pp; +4.0 % of the delta | -11.780 [-11.723] | RED [RED] | RED [RED] | no |
| tip flap m, axis read z 117 (|.|) | 14.086 | 14.183 | +0.0973; +0.69 % | 15.035 | RED | RED | yes |
| tip edge m, axis read z 117 (|.|) | 1.422 | 1.434 | +0.0115; +0.81 % | 1.567 | RED | RED | yes |
| tip flap m, tip node csv (|.|) | 13.991 | 14.088 | +0.0968; +0.69 % | 15.035 [14.583] | RED [PASS] | RED [PASS] | yes |
| tip edge m, tip node csv (|.|) | 1.427 | 1.439 | +0.0116; +0.81 % | 1.567 [1.324] | RED [RED] | RED [RED] | yes |
| twist 0.6 R production read deg | -0.387 | -0.380 | +0.0078; +2.00 % | -0.909 | RED | RED | no |
| twist 0.6 R rigid-slab read deg | -0.432 | -0.423 | +0.0086; +1.99 % | -0.909 | RED | RED | no |
| twist 0.8 R production read deg | -2.182 | -2.146 | +0.0358; +1.64 % | -2.409 | RED | RED | no |
| twist 0.8 R rigid-slab read deg | -2.407 | -2.363 | +0.0438; +1.82 % | -2.409 | PASS | PASS | no |
| twist 0.95 R production read deg | -4.312 | -4.268 | +0.0444; +1.03 % | -3.672 | RED | RED | no |
| twist 0.95 R rigid-slab read deg | -5.396 | -5.019 | +0.3764; +6.98 % | -3.672 | RED | RED | no |
