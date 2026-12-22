## 2. Source register (every number below carries one of these ids; tags per R7)

| id | quantity | value | source (file:line) | tag |
|---|---|---|---|---|
| S1 | Zhou rigid_thrust | 2.53 | tests/validation/blade/test_blade_rated_twist.py:76 | M (paper constant) |
| S2 | Zhou rigid_power | 16.11 | tests/validation/blade/test_blade_rated_twist.py:77 | M (paper constant) |
| S3 | Zhou flex_thrust | 2.2 | tests/validation/blade/test_blade_rated_twist.py:79 | M (paper constant) |
| S4 | Zhou flex_power | 14.76 | tests/validation/blade/test_blade_rated_twist.py:80 | M (paper constant) |
| S5 | Zhou flap | 13.86 | tests/validation/blade/test_blade_rated_twist.py:82 | M (paper constant) |
| S6 | Zhou edge | -1.22 | tests/validation/blade/test_blade_rated_twist.py:83 | M (paper constant) |
| S7 | Zhou twist | -3.6 | tests/validation/blade/test_blade_rated_twist.py:84 | M (paper constant) |
| S8 | Zhou D thrust = 100(2.20/2.53-1) | -13.0435 | formula of S3,S1 | D |
| S9 | Zhou D power = 100(14.76/16.11-1) | -8.37989 | formula of S4,S2 | D |
| S10 | spread of Zhou's two codes: flap 0.24 m, edge 0.05 m, torsion 0.17 deg | 0.24 / 0.05 / 0.17 | logs/l5_twoway/t71/README.md:63 | M (paper Table 4 / ALM-GEBT) |
| S11 | S5 band 5 % (T71 section 2 table, rule column); Table 6 has no spread | 5 % | logs/l5_twoway/t71/README.md:52 | M (S5) |
| S12 | ours rigid_thrust (T71 run 11792251, N20) | 2.54447 | logs/l5_twoway/t71/zhou.json:5 | M |
| S13 | ours rigid_power (T71 run 11792251, N20) | 16.3957 | logs/l5_twoway/t71/zhou.json:21 | M |
| S14 | ours flex_thrust (T71 run 11792251, N20) | 2.25077 | logs/l5_twoway/t71/zhou.json:37 | M |
| S15 | ours flex_power (T71 run 11792251, N20) | 15.273 | logs/l5_twoway/t71/zhou.json:53 | M |
| S16 | ours D_thrust (T71 run 11792251, N20) | -11.5427 | logs/l5_twoway/t71/zhou.json:69 | M |
| S17 | ours D_power (T71 run 11792251, N20) | -6.84711 | logs/l5_twoway/t71/zhou.json:86 | M |
| S18 | ours flap (T71 run 11792251, N20) | 13.7782 | logs/l5_twoway/t71/zhou.json:103 | M |
| S19 | ours edge (T71 run 11792251, N20) | -1.39187 | logs/l5_twoway/t71/zhou.json:135 | M |
| S20 | ours twist_a (T71 run 11792251, N20) | -3.76363 | logs/l5_twoway/t71/zhou.json:167 | M |
| S21 | ours twist_b (T71 run 11792251, N20) | -3.33196 | logs/l5_twoway/t71/zhou.json:183 | M |
| S22 | ours twist_c (T71 run 11792251, N20) | -3.31564 | logs/l5_twoway/t71/zhou.json:199 | M |
| S23 | OpenFAST style 2 rigid_bem_lc.last.thrust_MN | 2.53814 | logs/l5_twoway/t38/means.json:1 (single-line json) key path rigid_bem_lc.last.thrust_MN; printed logs/l5_twoway/t38/README.md:30 | M |
| S24 | OpenFAST style 0 rigid_bem_lc.last.thrust_MN | 2.53812 | logs/sonata_style0/t7/means_style0.json:5123; printed logs/sonata_style0/t7/table_z.md:10 | M |
| S25 | OpenFAST style 2 rigid_ed_w8.last.thrust_MN | 2.57931 | logs/l5_twoway/t38/means.json:1 (single-line json) key path rigid_ed_w8.last.thrust_MN; printed logs/l5_twoway/t38/wake.md:8 | M |
| S26 | OpenFAST style 2 rigid_ed_w8z.last.thrust_MN | 2.52082 | logs/l5_twoway/t38/means.json:1 (single-line json) key path rigid_ed_w8z.last.thrust_MN; printed logs/l5_twoway/t38/wake.md:13 | M |
| S27 | OpenFAST style 2 rigid_bem_lc.last.power_MW | 16.4168 | logs/l5_twoway/t38/means.json:1 (single-line json) key path rigid_bem_lc.last.power_MW; printed logs/l5_twoway/t38/README.md:30 | M |
| S28 | OpenFAST style 0 rigid_bem_lc.last.power_MW | 16.4167 | logs/sonata_style0/t7/means_style0.json:4495; printed logs/sonata_style0/t7/table_z.md:10 | M |
| S29 | OpenFAST style 2 rigid_ed_w8.last.power_MW | 17.1296 | logs/l5_twoway/t38/means.json:1 (single-line json) key path rigid_ed_w8.last.power_MW; printed logs/l5_twoway/t38/wake.md:8 | M |
| S30 | OpenFAST style 2 rigid_ed_w8z.last.power_MW | 15.9505 | logs/l5_twoway/t38/means.json:1 (single-line json) key path rigid_ed_w8z.last.power_MW; printed logs/l5_twoway/t38/wake.md:13 | M |
| S31 | OpenFAST style 2 flex_bem_lc.last.thrust_MN | 2.19607 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_bem_lc.last.thrust_MN; printed logs/l5_twoway/t38/README.md:688 | M |
| S32 | OpenFAST style 0 flex_bem_lc.last.thrust_MN | 2.19583 | logs/sonata_style0/t7/means_style0.json:791; printed logs/sonata_style0/t7/table_z.md:13 | M |
| S33 | OpenFAST style 2 flex_w8.last.thrust_MN | 2.25842 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_w8.last.thrust_MN; printed logs/l5_twoway/t38/README.md:688 | M |
| S34 | OpenFAST style 0 flex_w8.last.thrust_MN | 2.25112 | logs/sonata_style0/t7/means_style0.json:2235 | M |
| S35 | OpenFAST style 2 flex_w8z.last.thrust_MN | 2.22342 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_w8z.last.thrust_MN; printed logs/l5_twoway/t38/README.md:688 | M |
| S36 | OpenFAST style 0 flex_w8z.last.thrust_MN | 2.2181 | logs/sonata_style0/t7/means_style0.json:3679 | M |
| S37 | OpenFAST style 2 flex_bem_lc.last.power_MW | 15.2581 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_bem_lc.last.power_MW; printed logs/l5_twoway/t38/README.md:688 | M |
| S38 | OpenFAST style 0 flex_bem_lc.last.power_MW | 15.304 | logs/sonata_style0/t7/means_style0.json:163; printed logs/sonata_style0/t7/table_z.md:13 | M |
| S39 | OpenFAST style 2 flex_w8.last.power_MW | 15.8257 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_w8.last.power_MW; printed logs/l5_twoway/t38/README.md:688 | M |
| S40 | OpenFAST style 0 flex_w8.last.power_MW | 15.7983 | logs/sonata_style0/t7/means_style0.json:1607 | M |
| S41 | OpenFAST style 2 flex_w8z.last.power_MW | 15.1544 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_w8z.last.power_MW; printed logs/l5_twoway/t38/README.md:688 | M |
| S42 | OpenFAST style 0 flex_w8z.last.power_MW | 15.1664 | logs/sonata_style0/t7/means_style0.json:3051 | M |
| S43 | 0.2 pp resolution (S5 / S6, L185 (1)) | 0.2 | odd/tasks/l5-two-way.md:12 (S5) and :1732 (L185 (1)) | M (user decision) |
| S44 | T86 swap F1 effect on D3 (OpenFAST profile substituted into our chain) | -0.373125 | logs/l5_twoway/t86/table.json:1 (single-line json) (key rows[id=F1].effect.D3); printed logs/l5_twoway/t86/RESULT.md:32 | M |
| S45 | T86 swap E1 effect on D3 (OpenFAST profile substituted into our chain) | -0.0340216 | logs/l5_twoway/t86/table.json:1 (single-line json) (key rows[id=E1].effect.D3); printed logs/l5_twoway/t86/RESULT.md:33 | M |
| S46 | T86 swap whole twist effect on D3 (OpenFAST profile substituted into our chain) | -1.11561 | logs/l5_twoway/t86/table.json:1 (single-line json) (key rows[id=whole twist].effect.D3); printed logs/l5_twoway/t86/RESULT.md:38 | M |
| S47 | C07 swap F1 effect on D3 (OpenFAST profile substituted into our chain) | 0.0292004 | logs/sonata_style0/t7/c07/table.json:1 (single-line json) (key rows[id=F1].effect.D3); printed logs/sonata_style0/t7/table_c07.md:3 | M |
| S48 | C07 swap E1 effect on D3 (OpenFAST profile substituted into our chain) | -9.16256e-05 | logs/sonata_style0/t7/c07/table.json:1 (single-line json) (key rows[id=E1].effect.D3); printed logs/sonata_style0/t7/table_c07.md:5 | M |
| S49 | C07 swap whole twist effect on D3 (OpenFAST profile substituted into our chain) | -1.55303 | logs/sonata_style0/t7/c07/table.json:1 (single-line json) (key rows[id=whole twist].effect.D3); printed logs/sonata_style0/t7/table_c07.md:15 | M |
| S50 | T86 swap F1 effect on D1 (OpenFAST profile substituted into our chain) | -0.554462 | logs/l5_twoway/t86/table.json:1 (single-line json) (key rows[id=F1].effect.D1); printed logs/l5_twoway/t86/RESULT.md:32 | M |
| S51 | T86 swap E1 effect on D1 (OpenFAST profile substituted into our chain) | -0.09412 | logs/l5_twoway/t86/table.json:1 (single-line json) (key rows[id=E1].effect.D1); printed logs/l5_twoway/t86/RESULT.md:33 | M |
| S52 | T86 swap whole twist effect on D1 (OpenFAST profile substituted into our chain) | -0.0598793 | logs/l5_twoway/t86/table.json:1 (single-line json) (key rows[id=whole twist].effect.D1); printed logs/l5_twoway/t86/RESULT.md:38 | M |
| S53 | C07 swap F1 effect on D1 (OpenFAST profile substituted into our chain) | 0.0558583 | logs/sonata_style0/t7/c07/table.json:1 (single-line json) (key rows[id=F1].effect.D1); printed logs/sonata_style0/t7/table_c07.md:4 | M |
| S54 | C07 swap E1 effect on D1 (OpenFAST profile substituted into our chain) | -0.00111298 | logs/sonata_style0/t7/c07/table.json:1 (single-line json) (key rows[id=E1].effect.D1); printed logs/sonata_style0/t7/table_c07.md:6 | M |
| S55 | C07 swap whole twist effect on D1 (OpenFAST profile substituted into our chain) | -0.29988 | logs/sonata_style0/t7/c07/table.json:1 (single-line json) (key rows[id=whole twist].effect.D1); printed logs/sonata_style0/t7/table_c07.md:16 | M |
| S56 | OpenFAST style 2 deck_flex_bem_g.last.tip_flap_m | 14.152 | logs/l5_twoway/t38/means.json:1 (single-line json) key path deck_flex_bem_g.last.tip_flap_m; printed logs/l5_twoway/t38/README.md:300,299,301 (rounded) | M |
| S57 | OpenFAST style 2 deck_flex_bem_g.last.tip_edge_m | -1.28446 | logs/l5_twoway/t38/means.json:1 (single-line json) key path deck_flex_bem_g.last.tip_edge_m; printed logs/l5_twoway/t38/README.md:300,299,301 (rounded) | M |
| S58 | OpenFAST style 2 deck_flex_bem_g.last.tip_twist_deg | -3.38779 | logs/l5_twoway/t38/means.json:1 (single-line json) key path deck_flex_bem_g.last.tip_twist_deg; printed logs/l5_twoway/t38/README.md:300,299,301 (rounded) | M |
| S59 | OpenFAST style 2 flex_bem_lc.last.tip_flap_m | 14.4952 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_bem_lc.last.tip_flap_m; printed logs/l5_twoway/t38/README.md:688 | M |
| S60 | OpenFAST style 0 flex_bem_lc.last.tip_flap_m | 13.6756 | logs/sonata_style0/t7/means_style0.json:795; printed logs/sonata_style0/t7/table_z.md:13 | M |
| S61 | OpenFAST style 2 flex_w8.last.tip_flap_m | 14.9031 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_w8.last.tip_flap_m; printed logs/l5_twoway/t38/README.md:688 | M |
| S62 | OpenFAST style 0 flex_w8.last.tip_flap_m | 14.0159 | logs/sonata_style0/t7/means_style0.json:2239 | M |
| S63 | OpenFAST style 2 flex_w8z.last.tip_flap_m | 14.4579 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_w8z.last.tip_flap_m; printed logs/l5_twoway/t38/README.md:688 | M |
| S64 | OpenFAST style 0 flex_w8z.last.tip_flap_m | 13.6067 | logs/sonata_style0/t7/means_style0.json:3683 | M |
| S65 | our shell under Zhou's digitised chord-frame loads: tip edge (static proxy job 11782781, closure 3.5e-6) | -1.3059 | logs/l5_twoway/t38/README.md:198 | M (digitised input, reading error; gravity off in the proxy; N20 operator of T38) |
| S66 | e_Z8 = proxy(his loads) - ours T71 = -1.3059 - (-1.3919) | 0.0859737 | S65 - S19 | D |
| S67 | gravity effect on our tip edge (proxy has gravity off): 0.012 m | 0.012 | logs/l5_twoway/t38/README.md:214 | M (T32-era) |
| S68 | digitised power integral 14.096 MW vs Zhou Table 6 flexible 14.76 MW (reading inconsistency of the input) | 14.096 | logs/l5_twoway/t38/README.md:198 | M |
| S69 | OpenFAST style 2 flex_bem_lc.last.tip_edge_m | -1.50996 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_bem_lc.last.tip_edge_m; printed logs/l5_twoway/t38/README.md:688 | M |
| S70 | OpenFAST style 0 flex_bem_lc.last.tip_edge_m | -1.43084 | logs/sonata_style0/t7/means_style0.json:793; printed logs/sonata_style0/t7/table_z.md:13 | M |
| S71 | OpenFAST style 2 flex_w8.last.tip_edge_m | -1.5461 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_w8.last.tip_edge_m; printed logs/l5_twoway/t38/README.md:688 | M |
| S72 | OpenFAST style 0 flex_w8.last.tip_edge_m | -1.45924 | logs/sonata_style0/t7/means_style0.json:2237 | M |
| S73 | OpenFAST style 2 flex_w8z.last.tip_edge_m | -1.47435 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_w8z.last.tip_edge_m; printed logs/l5_twoway/t38/README.md:688 | M |
| S74 | OpenFAST style 0 flex_w8z.last.tip_edge_m | -1.39359 | logs/sonata_style0/t7/means_style0.json:3681 | M |
| S75 | OpenFAST style 2 flex_bem_lc.last.tip_twist_deg | -3.70396 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_bem_lc.last.tip_twist_deg; printed logs/l5_twoway/t38/README.md:688 | M |
| S76 | OpenFAST style 0 flex_bem_lc.last.tip_twist_deg | -3.83065 | logs/sonata_style0/t7/means_style0.json:797; printed logs/sonata_style0/t7/table_z.md:13 | M |
| S77 | OpenFAST style 2 flex_w8.last.tip_twist_deg | -3.74309 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_w8.last.tip_twist_deg; printed logs/l5_twoway/t38/README.md:688 | M |
| S78 | OpenFAST style 0 flex_w8.last.tip_twist_deg | -3.87464 | logs/sonata_style0/t7/means_style0.json:2241 | M |
| S79 | OpenFAST style 2 flex_w8z.last.tip_twist_deg | -3.73232 | logs/l5_twoway/t38/means.json:1 (single-line json) key path flex_w8z.last.tip_twist_deg; printed logs/l5_twoway/t38/README.md:688 | M |
| S80 | OpenFAST style 0 flex_w8z.last.tip_twist_deg | -3.86119 | logs/sonata_style0/t7/means_style0.json:3685 | M |
| S81 | regularisation scan, rigid twin 6 D, 7 points: twin FLUID delta thrust range [-0.579,+0.172], power range [-1.234,+4.215] pp | 0.751 / 5.449 pp | logs/l5_twoway/t38/README.md:668-674 | M (spread) / D (range) |

## 3. The rows: ours, Zhou, gap, class (rule of section 1; N20 ONE mesh for ours, CCBlade integral for Z1-Z6)

Gap G = ours - Zhou; relative = (ours - Zhou)/|Zhou| recomputed by hand (stored print: see section 5). Mesh of ours: N20 merged (33091 nodes / 33138 elements), one run, NO convergence shown for any Z row (T71 10.5). OpenFAST side: BeamDyn 50 key points order 10, SONATA mesh 400, one run per case, no shell mesh.

| id | row | unit | ours [src] | Zhou [src] | G | rel % | r [src] | definition of ours | class | reason |
|---|---|---|---|---|---|---|---|---|---|---|
| Z1 | rigid thrust | MN | +2.5445 [S12] | +2.5300 [S1] | +0.0145 | +0.57 | 0.1265 [S11] | CCBlade integral (twin of the T71 run) | **ATTRIBUTED (V)** | |G| = 0.0145 <= r = 0.1265: no resolved gap; claims nothing |
| Z2 | rigid power | MW | +16.3957 [S13] | +16.1100 [S2] | +0.2857 | +1.77 | 0.8055 [S11] | CCBlade integral (twin) | **ATTRIBUTED (V)** | |G| = 0.2857 <= r = 0.8055: no resolved gap; claims nothing |
| Z3 | flexible thrust | MN | +2.2508 [S14] | +2.2000 [S3] | +0.0508 | +2.31 | 0.11 [S11] | CCBlade integral, per-window csv, last revolution | **ATTRIBUTED (V)** | |G| = 0.0508 <= r = 0.1100: no resolved gap; claims nothing |
| Z4 | flexible power | MW | +15.2730 [S15] | +14.7600 [S4] | +0.5130 | +3.48 | 0.738 [S11] | CCBlade integral, per-window csv, last revolution | **ATTRIBUTED (V)** | |G| = 0.5130 <= r = 0.7380: no resolved gap; claims nothing |
| Z5 | flexible-minus-rigid thrust (D3) | pp of rigid | -11.5427 [S16] | -13.0435 [S8] | +1.5008 | (pp row: see section 5) | 0.2 [S43] | CCBlade integral, NOT nodal; D = 100(flex/rigid - 1) | **NOT ATTRIBUTABLE HERE** | every component > r is between OpenFAST and Zhou or <= W = 1.6879 |
| Z6 | flexible-minus-rigid power (D1) | pp of rigid | -6.8471 [S17] | -8.3799 [S9] | +1.5328 | (pp row: see section 5) | 0.2 [S43] | CCBlade integral, NOT nodal; D = 100(flex/rigid - 1) | **NOT ATTRIBUTABLE HERE** | every component > r is between OpenFAST and Zhou or <= W = 2.8562 |
| Z7 | tip flap | m | +13.7782 [S18] | +13.8600 [S5] | -0.0818 | -0.59 | 0.24 [S10] | axis read z 117, BD frame, mean of 4 snapshots 54-60 s | **ATTRIBUTED (V)** | |G| = 0.0818 <= r = 0.2400: no resolved gap; claims nothing |
| Z8 | tip edge | m | -1.3919 [S19] | -1.2200 [S6] | -0.1719 | -14.09 | 0.05 [S10] | axis read z 117, BD frame, edge = -mesh X, mean of 4 snapshots 54-60 s | **NOT ATTRIBUTABLE HERE** | every component > r is between OpenFAST and Zhou or <= W = 0.2616 |
| Z9a | tip torsion, production tip strip | deg | -3.7636 [S20] | -3.6000 [S7] | -0.1636 | -4.55 | 0.17 [S10] | outermost BEM strip r 120.97 m, skin weights; OpenFAST value is the BeamDyn tip-node rotation: DEFINITIONS DIFFER (G) | **ATTRIBUTED (V)** | |G| = 0.1636 <= r = 0.1700: no resolved gap; claims nothing |
| Z9b | tip torsion, rigid-slab extrapolated to z 117 | deg | -3.3320 [S21] | -3.6000 [S7] | +0.2680 | +7.45 | 0.17 [S10] | 6-parameter slab fit extrapolated; OpenFAST value is the BeamDyn tip-node rotation: DEFINITIONS DIFFER (G) | **NOT ATTRIBUTABLE HERE (d)** | default: nothing measured (share 0.0000 < r) and remainder outside W = 0.4868: R[BEM s0]=+0.4987 > max(r, W); R[w8 s0]=+0.5427 > max(r, W); R[w8z s0]=+0.5292 > max(r, W) |
| Z9c | tip torsion, last slab z 116.79 | deg | -3.3156 [S22] | -3.6000 [S7] | +0.2844 | +7.90 | 0.17 [S10] | last slab, no extrapolation; OpenFAST value is the BeamDyn tip-node rotation: DEFINITIONS DIFFER (G) | **NOT ATTRIBUTABLE HERE (d)** | default: nothing measured (share 0.0000 < r) and remainder outside W = 0.4868: R[BEM s0]=+0.5150 > max(r, W); R[w8 s0]=+0.5590 > max(r, W); R[w8z s0]=+0.5455 > max(r, W) |

## 4. The split ours-minus-OpenFAST (A) / OpenFAST-minus-Zhou (B), both blade tables, per carrier (D = arithmetic on the registered numbers; A + B = G)

Carriers: BEM loose DT 0.01 (gravity off), OLAF 8 D w8 (0.6 / 0.6) and w8z (Zhou's 0.7 / 0.4), each on blade table style 2 (stored, T38) and style 0 (T7); tip rows add the official-deck blade (`deck_flex_bem_g`: BEM TIGHT DT 0.01, gravity ON, a different scheme: its A / B are not comparable at the 0.01 level with the loose carriers, flagged). Rigid OLAF carriers are ElastoDyn rigid blades, blade-independent (`CompElast 1`, L17).

**Z1 rigid thrust** (unit MN; G = +0.0145; W = +0.0585 over 6 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | +2.5381 [S23] | +0.0063 | +0.0081 | - | - |
| BEM s0 | +2.5381 [S24] | +0.0063 | +0.0081 | - | - |
| w8 s2 | +2.5793 [S25] | -0.0348 | +0.0493 | - | - |
| w8 s0 | +2.5793 [S25] | -0.0348 | +0.0493 | - | - |
| w8z s2 | +2.5208 [S26] | +0.0236 | -0.0092 | - | - |
| w8z s0 | +2.5208 [S26] | +0.0236 | -0.0092 | - | - |

**Z2 rigid power** (unit MW; G = +0.2857; W = +1.1791 over 6 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | +16.4168 [S27] | -0.0211 | +0.3068 | - | - |
| BEM s0 | +16.4167 [S28] | -0.0211 | +0.3067 | - | - |
| w8 s2 | +17.1296 [S29] | -0.7339 | +1.0196 | - | - |
| w8 s0 | +17.1296 [S29] | -0.7339 | +1.0196 | - | - |
| w8z s2 | +15.9505 [S30] | +0.4452 | -0.1595 | - | - |
| w8z s0 | +15.9505 [S30] | +0.4452 | -0.1595 | - | - |

**Z3 flexible thrust** (unit MN; G = +0.0508; W = +0.0626 over 6 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | +2.1961 [S31] | +0.0547 | -0.0039 | - | - |
| BEM s0 | +2.1958 [S32] | +0.0549 | -0.0042 | - | - |
| w8 s2 | +2.2584 [S33] | -0.0077 | +0.0584 | - | - |
| w8 s0 | +2.2511 [S34] | -0.0004 | +0.0511 | - | - |
| w8z s2 | +2.2234 [S35] | +0.0273 | +0.0234 | - | - |
| w8z s0 | +2.2181 [S36] | +0.0327 | +0.0181 | - | - |

**Z4 flexible power** (unit MW; G = +0.5130; W = +0.6713 over 6 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | +15.2581 [S37] | +0.0150 | +0.4981 | - | - |
| BEM s0 | +15.3040 [S38] | -0.0310 | +0.5440 | - | - |
| w8 s2 | +15.8257 [S39] | -0.5527 | +1.0657 | - | - |
| w8 s0 | +15.7983 [S40] | -0.5253 | +1.0383 | - | - |
| w8z s2 | +15.1544 [S41] | +0.1186 | +0.3944 | - | - |
| w8z s0 | +15.1664 [S42] | +0.1066 | +0.4064 | - | - |

**Z5 flexible-minus-rigid thrust (D3)** (unit pp of rigid; G = +1.5008; W = +1.6879 over 6 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | -13.4772 [D(S31,S23)] | +1.9345 | -0.4337 | +0.4117 | -1.5228 |
| BEM s0 | -13.4858 [D(S32,S24)] | +1.9431 | -0.4423 | +0.4192 | -1.5239 |
| w8 s2 | -12.4407 [D(S33,S25)] | +0.8981 | +0.6028 | - | - |
| w8 s0 | -12.7239 [D(S34,S25)] | +1.1812 | +0.3196 | - | - |
| w8z s2 | -11.7979 [D(S35,S26)] | +0.2552 | +1.2456 | - | - |
| w8z s0 | -12.0090 [D(S36,S26)] | +0.4663 | +1.0345 | - | - |

**Z6 flexible-minus-rigid power (D1)** (unit pp of rigid; G = +1.5328; W = +2.8562 over 6 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | -7.0580 [D(S37,S27)] | +0.2109 | +1.3218 | -0.4975 | -0.7085 |
| BEM s0 | -6.7780 [D(S38,S28)] | -0.0691 | +1.6019 | -0.3143 | -0.2451 |
| w8 s2 | -7.6117 [D(S39,S29)] | +0.7646 | +0.7682 | - | - |
| w8 s0 | -7.7718 [D(S40,S29)] | +0.9247 | +0.6081 | - | - |
| w8z s2 | -4.9907 [D(S41,S30)] | -1.8564 | +3.3892 | - | - |
| w8z s0 | -4.9156 [D(S42,S30)] | -1.9315 | +3.4643 | - | - |

**Z7 tip flap** (unit m; G = -0.0818; W = +1.2964 over 7 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | +14.4952 [S59] | -0.7170 | +0.6352 | - | - |
| BEM s0 | +13.6756 [S60] | +0.1027 | -0.1844 | - | - |
| w8 s2 | +14.9031 [S61] | -1.1249 | +1.0431 | - | - |
| w8 s0 | +14.0159 [S62] | -0.2376 | +0.1559 | - | - |
| w8z s2 | +14.4579 [S63] | -0.6796 | +0.5979 | - | - |
| w8z s0 | +13.6067 [S64] | +0.1715 | -0.2533 | - | - |
| deck (tight, g on) | +14.1520 [S56] | -0.3737 | +0.2920 | - | - |

**Z8 tip edge** (unit m; G = -0.1719; W = +0.2616 over 7 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | -1.5100 [S69] | +0.1181 | -0.2900 | - | - |
| BEM s0 | -1.4308 [S70] | +0.0390 | -0.2108 | - | - |
| w8 s2 | -1.5461 [S71] | +0.1542 | -0.3261 | - | - |
| w8 s0 | -1.4592 [S72] | +0.0674 | -0.2392 | - | - |
| w8z s2 | -1.4744 [S73] | +0.0825 | -0.2544 | - | - |
| w8z s0 | -1.3936 [S74] | +0.0017 | -0.1736 | - | - |
| deck (tight, g on) | -1.2845 [S57] | -0.1074 | -0.0645 | - | - |

Kind-Z share: e_Z = +0.0860 [S66]; remainder to Zhou R_Z = G + e_Z = -0.0859.

**Z9a tip torsion, production tip strip** (unit deg; G = -0.1636; W = +0.4868 over 7 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | -3.7040 [S75] | -0.0597 | -0.1040 | - | - |
| BEM s0 | -3.8306 [S76] | +0.0670 | -0.2306 | - | - |
| w8 s2 | -3.7431 [S77] | -0.0205 | -0.1431 | - | - |
| w8 s0 | -3.8746 [S78] | +0.1110 | -0.2746 | - | - |
| w8z s2 | -3.7323 [S79] | -0.0313 | -0.1323 | - | - |
| w8z s0 | -3.8612 [S80] | +0.0976 | -0.2612 | - | - |
| deck (tight, g on) | -3.3878 [S58] | -0.3758 | +0.2122 | - | - |

**Z9b tip torsion, rigid-slab extrapolated to z 117** (unit deg; G = +0.2680; W = +0.4868 over 7 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | -3.7040 [S75] | +0.3720 | -0.1040 | - | - |
| BEM s0 | -3.8306 [S76] | +0.4987 | -0.2306 | - | - |
| w8 s2 | -3.7431 [S77] | +0.4111 | -0.1431 | - | - |
| w8 s0 | -3.8746 [S78] | +0.5427 | -0.2746 | - | - |
| w8z s2 | -3.7323 [S79] | +0.4004 | -0.1323 | - | - |
| w8z s0 | -3.8612 [S80] | +0.5292 | -0.2612 | - | - |
| deck (tight, g on) | -3.3878 [S58] | +0.0558 | +0.2122 | - | - |

**Z9c tip torsion, last slab z 116.79** (unit deg; G = +0.2844; W = +0.4868 over 7 carriers)

| carrier | OpenFAST value [src] | A = ours - OF | B = OF - Zhou | after shares R_c | share on c |
|---|---|---|---|---|---|
| BEM s2 | -3.7040 [S75] | +0.3883 | -0.1040 | - | - |
| BEM s0 | -3.8306 [S76] | +0.5150 | -0.2306 | - | - |
| w8 s2 | -3.7431 [S77] | +0.4274 | -0.1431 | - | - |
| w8 s0 | -3.8746 [S78] | +0.5590 | -0.2746 | - | - |
| w8z s2 | -3.7323 [S79] | +0.4167 | -0.1323 | - | - |
| w8z s0 | -3.8612 [S80] | +0.5455 | -0.2612 | - | - |
| deck (tight, g on) | -3.3878 [S58] | +0.0721 | +0.2122 | - | - |

### 4.1 Measured shares (R3) used by the rule

**Z5** kind O (OpenFAST profile substituted into our N20 chain; thrust D3 for Z5, power D1 for Z6):

| carrier | swap | effect (pp) [src] |
|---|---|---|
| BEM s2 | T86 F1 | -0.3731 [S44] |
| BEM s2 | T86 E1 | -0.0340 [S45] |
| BEM s2 | T86 whole twist | -1.1156 [S46] |
| BEM s0 | C07 F1 | +0.0292 [S47] |
| BEM s0 | C07 E1 | -0.0001 [S48] |
| BEM s0 | C07 whole twist | -1.5530 [S49] |
| BEM s2 | **sum flap + edge + whole twist** | **-1.5228** (D) |
| BEM s0 | **sum flap + edge + whole twist** | **-1.5239** (D) |

**Z6** kind O (OpenFAST profile substituted into our N20 chain; thrust D3 for Z5, power D1 for Z6):

| carrier | swap | effect (pp) [src] |
|---|---|---|
| BEM s2 | T86 F1 | -0.5545 [S50] |
| BEM s2 | T86 E1 | -0.0941 [S51] |
| BEM s2 | T86 whole twist | -0.0599 [S52] |
| BEM s0 | C07 F1 | +0.0559 [S53] |
| BEM s0 | C07 E1 | -0.0011 [S54] |
| BEM s0 | C07 whole twist | -0.2999 [S55] |
| BEM s2 | **sum flap + edge + whole twist** | **-0.7085** (D) |
| BEM s0 | **sum flap + edge + whole twist** | **-0.2451** (D) |

### 4.2 Spreads (R5), and the second measured range

| row | W over the six carriers (max A - min A) | W with the deck carrier (tip rows) | blade table alone at BEM loose (style 2 vs style 0) | wake set alone at style 2 (BEM, w8, w8z) | wake set alone at style 0 |
|---|---|---|---|---|---|
| Z1 | 0.0585 | - | 0.0000 | 0.0585 | 0.0585 |
| Z2 | 1.1791 | - | 0.0000 | 1.1791 | 1.1791 |
| Z3 | 0.0626 | - | 0.0002 | 0.0624 | 0.0553 |
| Z4 | 0.6713 | - | 0.0460 | 0.6713 | 0.6319 |
| Z5 | 1.6879 | - | 0.0086 | 1.6793 | 1.4768 |
| Z6 | 2.8562 | - | 0.2801 | 2.6211 | 2.8562 |
| Z7 | 1.2964 | 1.2964 | 0.8197 | 0.4452 | 0.4091 |
| Z8 | 0.1525 | 0.2616 | 0.0791 | 0.0717 | 0.0657 |
| Z9a | 0.1707 | 0.4868 | 0.1267 | 0.0391 | 0.0440 |
| Z9b | 0.1707 | 0.4868 | 0.1267 | 0.0391 | 0.0440 |
| Z9c | 0.1707 | 0.4868 | 0.1267 | 0.0391 | 0.0440 |

Second measured range (rigid twin, 6 D, 7 regularisation points; effect of BEM -> OLAF on the twin's delta, `S81`): thrust delta range 0.751 pp, power delta range 5.449 pp (points: w6 -0.111/+1.238, w6z -0.579/-1.234, w6s060040 -0.380/-0.179, w6s070060 -0.219/+0.544, w6s060025 -0.445/-0.636, w6s060150 +0.172/+4.215, w6s025060 +0.099/+2.415). Coupled flexible F_c at 8 D (two sets only): delta_thrust -1.0364 / -1.6793 (style 2) and -0.7619 / -1.4768 (style 0), delta_power +0.5537 / -2.0674 and +0.9939 / -1.8623 (T38 README:705-706, REPORT.md section 5.5; those are against the older T38 gaps +2.338 / +3.388 pp, not against the T71 +1.501 / +1.533).

## 5. Stored print of the relative error against (ours - ref)/|ref| (defect `pct`, L192 (c))

| row | ours | ref | stored rel_pct (`zhou.json`, tool) | hand (ours-ref)/|ref| | differs |
|---|---|---|---|---|---|
| rigid_thrust | -3.3156 | -3.6000 | +0.5718 | +0.5718 | no |
| rigid_power | -3.3156 | -3.6000 | +1.7732 | +1.7732 | no |
| flex_thrust | -3.3156 | -3.6000 | +2.3076 | +2.3076 | no |
| flex_power | -3.3156 | -3.6000 | +3.4758 | +3.4758 | no |
| D_thrust | -3.3156 | -3.6000 | -11.5062 | +11.5062 | **YES (sign)** |
| D_power | -3.3156 | -3.6000 | -18.2911 | +18.2911 | **YES (sign)** |
| flap | -3.3156 | -3.6000 | -0.5899 | -0.5899 | no |
| edge | -3.3156 | -3.6000 | +14.0880 | -14.0880 | **YES (sign)** |
| twist_a | -3.3156 | -3.6000 | +4.5454 | -4.5454 | **YES (sign)** |
| twist_b | -3.3156 | -3.6000 | -7.4457 | +7.4457 | **YES (sign)** |
| twist_c | -3.3156 | -3.6000 | -7.8988 | +7.8988 | **YES (sign)** |

The pp gaps of Z5 / Z6 (+1.5008 / +1.5328, ours - Zhou) are unaffected: they are differences, not `pct`; `zhou.json` rel_pct for the D rows is the relative error of the DELTA (-11.51 / -18.29 %), a different quantity that the attribution does not use.

## 6. Rule sensitivity (what each clause decides; the as-ruled class is the answer, the others are NOT alternatives)

| row | as ruled | V1 carriers = BEM loose only | V2 net closure (R4 dropped) | V3 without deck | V4 kind-Z share ignored |
|---|---|---|---|---|---|
| Z5 | NOT ATTRIBUTABLE HERE | PARTLY ATTRIBUTED | ATTRIBUTED | NOT ATTRIBUTABLE HERE | NOT ATTRIBUTABLE HERE |
| Z6 | NOT ATTRIBUTABLE HERE | PARTLY ATTRIBUTED | NOT ATTRIBUTABLE HERE | NOT ATTRIBUTABLE HERE | NOT ATTRIBUTABLE HERE |
| Z8 | NOT ATTRIBUTABLE HERE | PARTLY ATTRIBUTED | NOT ATTRIBUTABLE HERE | PARTLY ATTRIBUTED | NOT ATTRIBUTABLE HERE |

## 7. Cross-check of the driver against the stored splits (T7 table_z.md / REPORT.md:274-279; tolerance 6e-4 pp)

| row | carrier | A (driver) | A (stored) | B (driver) | B (stored) | equal |
|---|---|---|---|---|---|---|
| Z5 | BEM s2 | +1.9345 | +1.9345 | -0.4337 | -0.4337 | True |
| Z5 | BEM s0 | +1.9431 | +1.9431 | -0.4423 | -0.4423 | True |
| Z5 | w8 s2 | +0.8981 | +0.8981 | +0.6028 | +0.6028 | True |
| Z5 | w8 s0 | +1.1812 | +1.1812 | +0.3196 | +0.3196 | True |
| Z5 | w8z s2 | +0.2552 | +0.2552 | +1.2456 | +1.2456 | True |
| Z5 | w8z s0 | +0.4663 | +0.4663 | +1.0345 | +1.0345 | True |
| Z6 | BEM s2 | +0.2109 | +0.2109 | +1.3218 | +1.3218 | True |
| Z6 | BEM s0 | -0.0691 | -0.0691 | +1.6019 | +1.6019 | True |
| Z6 | w8 s2 | +0.7646 | +0.7646 | +0.7682 | +0.7682 | True |
| Z6 | w8 s0 | +0.9247 | +0.9247 | +0.6081 | +0.6081 | True |
| Z6 | w8z s2 | -1.8564 | -1.8564 | +3.3892 | +3.3892 | True |
| Z6 | w8z s0 | -1.9315 | -1.9315 | +3.4643 | +3.4643 | True |

All stored splits reproduced: **True**.

