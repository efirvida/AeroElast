# L5 T94: the Zhou rows (Z1-Z9) entered as ATTRIBUTED / PARTLY ATTRIBUTED / NOT ATTRIBUTABLE HERE

Task T94 of `odd/tasks/l5-two-way.md` (S14, S17). Reasoning on STORED products only: no job, no run, no solver, no rebuild; no tool, test, source, anchor, band, tolerance, registry or store row edited; nothing committed. Arithmetic is login-node, seconds, in one-off scripts in this directory (test-first does not apply to them).

## 0. Order of work (stated so that it can be checked)

1. The stored sources were read (feature document S14 / S17 / L185 / L190 / L193 / L202 / L207 / L208, causal study F and K, T71 README section 10, T86 RESULT, sonata-style0-adoption T7 / L17 / L19, t8 REPORT). The author therefore knew the stored splits and the T86 / C07 tables BEFORE writing the rule. In particular the author knew that the T86 swap sum (-1.5228 pp) is almost equal to the Z5 gap (+1.5008 pp): clause R4 (no netting) was written BECAUSE of that, and a reader should look at it first. Section 6 shows what each clause decides.
2. THIS RULE (section 1) was written, and its sha256 stamped in `rule.sha256`, BEFORE the driver `t94_arith.py` existed and before any row of this directory was computed or classed. The rule block is between the two marker comments below and is not edited afterwards (`rule.sha256` is re-checked at the end: result in section 8).
3. The driver was written and run; its output `t94_arith.out` and `rows_body.md` fill sections 2-7.

<!-- RULE BEGIN -->
## 1. THE RULE (fixed; applies to every row; written before any row of this directory was filled)

**R0 Quantities.** G = ours - Zhou, in the row's own unit (pp of rigid for Z5 / Z6; MN, MW, m, deg otherwise). Every relative value is (ours - ref) / |ref|; where the stored print differs (negative reference, `pct` of `tools/l5tw_t5_core.py`, L192 (c)) the difference is listed in section 4. Ours = the T71 run (N20, ONE mesh, 33091 nodes / 33138 elements, run 11792251, corrected projector, gravity ON, Zhou 0 / 0), Z1-Z6 in CCBlade's integral (NOT the nodal definition), Z7-Z9 as T71 section 10.3 defines them.

**R1 Resolution r of a row** (only figures already stated by an existing document; none invented): Z5, Z6: 0.2 pp (S5 / S6, L185 (1)). Z8: 0.05 m, the spread of Zhou's two codes in Table 4 (T71 README section 2, line 63; the only stated figure for the edge; it is a reading rule of T71, not a measurement resolution, and it is used here as the stated resolution of Z8). Z7: 0.24 m, Z9a-c: 0.17 deg (same source). Z1-Z4: 5 % of Zhou (S5 band; Table 6 has no spread, T71 line 63); used only to decide whether there is a gap to attribute.

**R2 Carriers and the split.** A carrier c is one stored OpenFAST (BeamDyn) mean of the Zhou 0 / 0 configuration (BEM loose DT 0.01, OLAF 8 D w8 = 0.6 / 0.6, OLAF 8 D w8z = Zhou's 0.7 / 0.4; each on blade table style 2 and style 0, i.e. up to six carriers C; tip rows add the stored official-deck blade `deck_flex_bem_g`, tight DT 0.01, gravity on, BEM; each carrier is labelled with its scheme). A_c = ours - OF_c, B_c = OF_c - Zhou, A_c + B_c = G for every c. A_c is the part between our chain and OpenFAST, B_c the part between OpenFAST and Zhou.

**R3 A measured share** is an effect e (signed, the row's unit; ours' = ours + e) obtained by SUBSTITUTING one reference-side quantity into our chain on the N20 field, read from a stored product whose own gates passed, tagged M. Two kinds. (O) the quantity comes from OpenFAST carrier c (T86, sonata-style0 C07 band swaps): the effect acts on A_c, is tied to c and to its blade table, and is not transferred to another carrier. (Z) the quantity is an input published by Zhou (his digitised loads, T38 4.3): the effect acts on G; an input Zhou did NOT publish (our own Mp substituted for his) is not a Zhou input and gives no share. D- and G-tagged numbers never enter a share. S = sum of e that move ours toward the reference.

**R4 Remainders are components and are never netted.** After the shares: for kind (O) the components are R_c = A_c + sum(e_O,c) and B_c; for kind (Z) the component is R_Z = G + sum(e_Z); on a carrier without a share R_c = A_c. A closure of the NET (R_c + B_c = G + S small) by two components of opposite sign, each larger than r, is not an attribution.

**R5 Spread W** = max over C of A_c minus min over C of A_c (= the same range for B_c): how far the OpenFAST reference alone moves the split when the blade table, the wake model or the regularisation set is changed. The 7-point regularisation scan on the rigid twin (T38 15.2) is reported beside it as a second measured range and is not used in the test (it is a rigid twin at 6 D, not a flexible carrier).

**R6 Classes: exactly three, tests in this order, the first one satisfied decides.**
- **V (vacuous).** |G| <= r: there is no resolved gap. The row is entered as ATTRIBUTED marked (V), which claims NO attribution and carries no mechanism.
- **ATTRIBUTED.** Not V; a measured share exists; every component of every carrier that has a share satisfies |component| <= r (R_c, B_c) or |R_Z| <= r; R4 applies.
- **NOT ATTRIBUTABLE HERE.** Not V, not ATTRIBUTED, and on EVERY carrier of C every component with |component| > r either (i) lies between OpenFAST and Zhou (it is B_c; or R_Z has the sign of B_c and |R_Z| <= |B_c|) or (ii) has |component| <= W (the remainder is inside the measured spread of the OpenFAST wake / regularisation set and blade table). The measured share, if any, is printed beside the class.
- **PARTLY ATTRIBUTED.** Not V, not ATTRIBUTED, not NOT ATTRIBUTABLE HERE (so on some carrier some component > r is neither between OpenFAST and Zhou nor inside W), AND the measured share sum|e| >= r. The share and the remainder are printed.
- **Default (d).** The row satisfies none of the above (no measured share and a remainder outside W). The vocabulary has no fourth class; the row is entered as NOT ATTRIBUTABLE HERE marked (d) and is flagged to the parent as a row the three classes do not describe exactly.

**R7 Tags.** M measured (a number read from a stored run / job product); D derived (arithmetic on M numbers, formula given); G guessed or assumed (stated, never used in a share). Every number carries its source `file:line` (JSON: `file:line` of the key in a pretty-printed file, otherwise the key path and the md line that prints it).

**R8 What the classes are not.** No class says which code is right (S13 / S14: neither is truth); no class is a PASS / RED colour; a class is a statement about where in the chain of methods the measured evidence places the gap, and "NOT ATTRIBUTABLE HERE" is a statement about this repository's evidence, not a verdict on the row.
<!-- RULE END -->

## Sections 2-10 were added AFTER the rule was stamped (section 2-7: `rows_body.md`, generated by `t94_arith.py` from stored products; 8-10: written by hand from them)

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


## 8. Reading of each row (what the class says; D unless a source id is given; nothing here is a verdict on the row, S13 / S14)

### 8.0 Summary (as ruled; ids in brackets are the register of section 2; per-carrier numbers are in section 4)

| row | G (ours - Zhou) | class | measured share (kind, source) | unattributed remainder | spread of the OpenFAST reference |
|---|---|---|---|---|---|
| Z1 rigid thrust | +0.0145 MN (+0.57 %) | ATTRIBUTED (V) | none | no resolved gap (r = 5 %) | W 0.059 MN |
| Z2 rigid power | +0.2857 MW (+1.77 %) | ATTRIBUTED (V) | none | no resolved gap | W 1.18 MW |
| Z3 flexible thrust | +0.0508 MN (+2.31 %) | ATTRIBUTED (V) | none | no resolved gap | W 0.063 MN |
| Z4 flexible power | +0.5130 MW (+3.48 %) | ATTRIBUTED (V) | none | no resolved gap | W 0.67 MW |
| **Z5** flex-minus-rigid thrust | **+1.5008 pp** | **NOT ATTRIBUTABLE HERE** | -1.5228 / -1.5239 pp (kind O, BEM-loose carrier, style 2 / 0, T86 / C07: flap + edge + whole twist) = 78.7 / 78.4 % of A | ours side +0.4117 / +0.4192 pp (inside W); OpenFAST-minus-Zhou -0.4337 / -0.4423 pp | W 1.688 pp over the six carriers (blade table alone 0.009; wake / regularisation set alone 1.679 at style 2, 1.477 at style 0); second range 0.751 pp |
| **Z6** flex-minus-rigid power | **+1.5328 pp** | **NOT ATTRIBUTABLE HERE** | -0.7085 / -0.2451 pp (kind O, same swaps): over-closes A (+0.2109 / -0.0691) | ours side -0.4975 / -0.3143 pp (inside W); OpenFAST-minus-Zhou +1.3218 / +1.6019 pp | W 2.856 pp (blade table alone 0.280; set alone 2.621 / 2.856); second range 5.449 pp |
| Z7 tip flap | -0.0818 m (-0.59 %) | ATTRIBUTED (V) | none | no resolved gap (r 0.24 m) | W 1.296 m |
| **Z8** tip edge | **-0.1719 m (-14.09 %)** | **NOT ATTRIBUTABLE HERE** | +0.0860 m (kind Z, Zhou's digitised loads on our shell, T38 4.3) = 50 % of G | -0.0859 m to Zhou (1.7 r); between OpenFAST and Zhou on the six SONATA carriers | W 0.1525 m (six), 0.2616 m (with the official-deck blade); blade table alone 0.079 m; deck against SONATA 0.236 m |
| Z9a tip torsion, production strip | -0.1636 deg (-4.55 %) | ATTRIBUTED (V), 0.006 deg inside r | none | no resolved gap, on the edge of the rule | W 0.171 / 0.487 deg |
| Z9b slab, extrapolated | +0.2680 deg (+7.45 %) | NOT ATTRIBUTABLE HERE (d) | none | ours-minus-OpenFAST +0.37 .. +0.54 deg (six SONATA carriers) | W 0.171 deg (0.487 with the deck) |
| Z9c last slab | +0.2844 deg (+7.90 %) | NOT ATTRIBUTABLE HERE (d) | none | +0.39 .. +0.56 deg | same |

"ATTRIBUTED (V)" is vacuous: the gap is not resolved at the row's stated resolution, so the row carries no attribution and no mechanism; the parent may prefer to print it as "no resolved gap" in the closing table (the three-class vocabulary was kept as asked). Percent values are (ours - Zhou)/|Zhou| by hand; where the stored print differs see section 5.

### 8.1 Z5 (thrust delta; N20 ONE mesh; CCBlade integral, not nodal)

* Ours -11.5427 % [S16], Zhou -13.0435 % [S8], G = +1.5008 pp: ours loses LESS thrust than Zhou's flexible blade; the gap is 7.5 r.
* Split (section 4): BEM loose A / B = +1.9345 / -0.4337 pp (style 2), +1.9431 / -0.4423 (style 0); OLAF 8 D w8 +0.8981 / +0.6028 and +1.1812 / +0.3196; OLAF 8 D w8z (Zhou's regularisation) +0.2552 / +1.2456 and +0.4663 / +1.0345. It reproduces the stored T7 split to 6e-4 pp (section 7). The blade table alone moves it by 0.009 pp; the wake model / regularisation set moves it by 1.68 pp (style 2) and 1.48 pp (style 0).
* Measured: substituting OpenFAST's own deformation (flap, edge, whole twist) into our N20 chain lowers D3 by 1.5228 pp (T86, style 2) / 1.5239 pp (C07, style 0), 78.7 % / 78.4 % of A; most of it is the twist (-1.1156 / -1.5530 pp); the flap swap goes from -0.3731 to +0.0292 pp with the blade table. A share on the BEM-loose carrier only (kind O; not transferred to the OLAF carriers); a static replay of the mean field; additivity of the three swaps was not tested in this configuration (T86 RESULT section 3).
* Why NOT ATTRIBUTABLE: the NET closure |G + S| = 0.022 / 0.023 pp is an ours-side remainder +0.41 pp and an OpenFAST-minus-Zhou part -0.43 pp offsetting each other (R4); neither is below r; the first lies inside W = 1.69 pp, the second is by definition between OpenFAST and Zhou. With Zhou's own regularisation (w8z) the ours-minus-OpenFAST part is only +0.26 / +0.47 pp and the gap sits between OpenFAST and Zhou (+1.25 / +1.03 pp). Which side carries the gap depends on the OpenFAST reference chosen, and no reference in this repository decides it (8 D wake unconverged, two regularisation sets for the flexible coupled runs, seven points on the rigid twin without a plateau, T38 README:660-686).
* S14 reading: a method difference between a linear shell + BEM and nonlinear GEBT + two published fluid codes. What the evidence shows is that the part of the gap against OpenFAST + BEM is mostly the twist difference inboard of 0.875 R (T86 W1 + W2 = -1.4668 pp), and that OpenFAST's own reference moves by 1.5-1.7 pp with its settings, as much as the whole gap. S17: BEM -> OLAF changes OpenFAST's thrust delta by +1.04 pp (w8) and +1.68 pp (w8z) at style 2 (-13.4772 -> -12.4407 / -11.7979), and the twin's delta by 0.751 pp over the seven regularisation points: of the size of the gap and set by the regularisation.

### 8.2 Z6 (power delta; same definition and mesh)

* Ours -6.8471 % [S17], Zhou -8.3799 % [S9], G = +1.5328 pp (7.7 r).
* Split: BEM loose A / B = +0.2109 / +1.3218 (style 2), -0.0691 / +1.6019 (style 0); w8 +0.7646 / +0.7682 and +0.9247 / +0.6081; w8z -1.8564 / +3.3892 and -1.9315 / +3.4643. A changes sign across carriers; the blade table alone moves it by 0.280 pp (BEM) and the wake / regularisation set by 2.62 pp (style 2) / 2.86 pp (style 0), more than the gap itself. Second range: 5.449 pp over the seven regularisation points on the rigid twin.
* Measured share: the same swaps give -0.7085 pp (style 2) and -0.2451 pp (style 0) on D1: more than A at style 2 (A is 0.011 pp above r) and from an A already inside r at style 0, so the share over-closes (R = -0.4975 / -0.3143; T86 did not read the share for power). On the BEM carrier the gap sits in OpenFAST-minus-Zhou (+1.32 / +1.60 pp), the causal study F.2 reading ("not a gap between our chain and OpenFAST's"); with Zhou's regularisation OpenFAST's power delta goes the other way (w8z -4.99 %, A = -1.86 pp).
* Class NOT ATTRIBUTABLE HERE by the same clause as Z5. The style-0 table moved the Z6 split by 0.28 pp (L17): beyond r, inside W.

### 8.3 Z8 (tip edge; N20 ONE mesh; axis read at z 117, BD frame, mean of the four snapshots 54-60 s, gravity ON)

* Ours -1.3919 m [S19], Zhou -1.22 m [S6] (ALM-GEBT -1.27), G = -0.1719 m: ours is 14.09 % LARGER in magnitude toward the leading edge ((ours - Zhou)/|Zhou| = -14.09 %; the stored `pct` prints +14.09, section 5). r = 0.05 m [S10]; the gap is 3.4 r. Snapshot-phase spread of our axis read 0.0197 m (`logs/l5_twoway/t71/zhou.md:37`), below r.
* OpenFAST (BEM loose, gravity off, SONATA): -1.5100 m (style 2) / -1.4308 m (style 0): A = +0.1181 / +0.0390, B = -0.2900 / -0.2108: OpenFAST with the same kind of blade data is FARTHER from Zhou than ours. OLAF w8 / w8z: -1.5461 / -1.4744 (style 2), -1.4592 / -1.3936 (style 0). Official-deck blade (BEM tight, gravity on): -1.2845 m, B = -0.0645 m; deck against SONATA in the same scheme 0.236 m (T38 README:299). The edge gap is carried by blade data that is not found for Zhou (his frequencies lie between the IEA report 0.642 Hz and the deck 0.695 Hz, causal study F.1 item 8).
* Measured share (kind Z): our shell under Zhou's digitised chord-frame loads gives -1.3059 m [S65]: e_Z = +0.0860 m [S66] (50 % of G); remainder to Zhou R_Z = -0.0859 m (1.7 r). Caveats: (i) the digitised loads integrate to 14.096 MW against Zhou's own Table 6 flexible power 14.76 MW (-4.5 %) and thrust 2.2207 against 2.20 MN (+0.9 %) (T38 README:198), and the edge follows Tp, so an input error of that order is about +-0.06 m on the edge, comparable to r (G: assumes proportionality); (ii) the proxy has gravity off (0.012 m on our edge, T38 README:214); (iii) it is T38's operator, and the proxy closes on its own run to 3.5e-6 (T38 README:191), while T71's axis read is a coupled-run read. The T38 figure 0.131 m (60 %) belongs to the T32 loads and is NOT used.
* Fluid-model term, information only (twin loads on the T32-era field, wakes unconverged, so not a share under R3): BEM -> OLAF on our shell moves the edge by -0.0128 m (guideline 8 D) and +0.0573 m (Zhou's set 8 D) (T38 README:521, 524): at most 33 % of the T71 gap and only in one regularisation set. S17: the fluid model does not explain the edge gap.
* Class NOT ATTRIBUTABLE HERE: R_Z lies between OpenFAST and Zhou on every SONATA carrier (B -0.17 .. -0.33 m, all >= 0.086) and inside W = 0.2616 m on the deck carrier. FRAGILE: restricted to the BEM-loose carriers (V1), or without the deck carrier (V3, by 0.0017 m: A of w8 style 2 is 0.1542 m against W = 0.1525 m), the class would be PARTLY ATTRIBUTED (share 0.086 m). The class therefore rests on the official-deck blade being a legitimate member of the reference spread (it is the stored OpenFAST blade within 5 % of Zhou's edge, T38 README:306) and on the OLAF carriers being admitted.
* S14 reading: GEBT with an unstated blade file against a shell from the windIO v2 yaml, under loads from different fluid codes; half is the loads (within digitisation error), the rest is not attributable here. Reported as unexplained, not as a defect of the shell. Same direction as the coned deck-blade comparison (ours 7.7 % larger, causal study F.1 item 6).

### 8.4 The other rows

* Z1-Z4 (|G| 0.57 / 1.77 / 2.31 / 3.48 % of Zhou, inside the S5 band): class V, no attribution claimed. Zhou's pitch is not stated and +-0.5 deg moves the rigid thrust by about +-3 % (-6.07 % per deg, T71 README:192): a gap of this size cannot be placed finer than one pitch uncertainty. For the record (section 4): rigid OLAF w8 is +0.049 MN / +1.02 MW above Zhou, w8z -0.009 MN / -0.16 MW; the rigid rows are decided by the regularisation (W 1.18 MW), as T38 12.5 says.
* Z7 (-0.0818 m, inside the 0.24 m spread of Zhou's two codes): class V. The OpenFAST flap moves by 0.82 m with the blade table alone (14.4952 -> 13.6756 m at BEM loose; A = -0.717 -> +0.103 m), so the agreement of ours with Zhou is a cancellation of terms of that size (causal study F.1 item 3), not a validation.
* Z9a (-0.1636 deg): class V by 0.006 deg (r = 0.17). T71 10.4 and the T64 verifier: the strip value is not shown as physics (CCBlade end rule halves the last strip, the tip ring is distorted by the cap).
* Z9b / Z9c (+0.268 / +0.284 deg, resolved against r = 0.17): no share exists. The one measured substitution, Zhou's loads on our shell, uses OUR Mp because his is unpublished (our Mp: production tip strip -3.95 deg; Mp = 0: +1.69 deg, T38 README:209), so it is not a Zhou input (R3). Ours-minus-OpenFAST is +0.37 .. +0.54 deg (Z9b) and +0.39 .. +0.56 deg (Z9c) on every SONATA carrier, outside W (0.171 deg without the deck; 0.487 with it, exceeded by 0.01-0.06 deg), and the definitions differ (a slab fit 0.2-0.75 m inboard of the tip against BeamDyn's tip-node rotation, G). The class is the default (d): the three classes have no cell for "nothing measured, remainder on our side". Flagged for the parent. The T38 verdict for the twist, "NOT ATTRIBUTABLE: the twin has none, the twist under his loads depends on his unpublished Mp, the production read carries the T36 panel response" (T38 README:301), points the same way for another reason.

### 8.5 Cells for the closing table (T95 text; the acceptance is the user's)

| row | cell text |
|---|---|
| Z5 | +1.50 pp (ours -11.54 % vs Zhou -13.04 %; CCBlade integral, N20 one mesh). NOT ATTRIBUTABLE HERE: 78 % of the ours-minus-OpenFAST part (+1.93 pp) is carried by OpenFAST's deformation fields (measured swap, BEM-loose carrier); the remainders +0.41 and -0.43 pp offset; the OpenFAST reference moves the split by 1.5-1.7 pp over the measured wake / regularisation sets and by 0.009 pp over the blade table. |
| Z6 | +1.53 pp (-6.85 % vs -8.38 %). NOT ATTRIBUTABLE HERE: on the BEM carrier the gap lies between OpenFAST and Zhou (+1.32 / +1.60 pp), the swap over-closes the ours-side part, and the reference moves the split by 2.6-2.9 pp with the regularisation set. |
| Z8 | -0.172 m (-1.392 vs -1.22 m; 3.4 r). NOT ATTRIBUTABLE HERE: Zhou's loads on our shell carry 0.086 m (50 %, digitised input); the remaining 0.086 m lies between OpenFAST (-1.43 .. -1.55 m with SONATA, -1.28 m with the deck blade) and Zhou; Zhou's blade file is not found. |
| Z1-Z4, Z7, Z9a | no resolved gap (V). |
| Z9b, Z9c | NOT ATTRIBUTABLE HERE (d): nothing measured; Zhou's station, axis and Mp are not found. |

## 9. NOT FOUND, and what a row would need to change class

NOT FOUND (searched in the stored documents named in the task; nothing assumed instead):

* Zhou's averaging window for Tables 4 and 6, and whether Table 4's "Present" row is the fixed or the surge case (T71 README:206; causal study F.1 item 5 and section I). Our 1P edge amplitude is 1.274 m (T71 README:196), so a mean over an unknown window could differ from ours by more than the gap; that his is unaveraged is G (nothing says so).
* Zhou's blade file (source, version, stiffness / mass table; the paper gives frequencies only), pitch, torsion station and reference axis, pitching moment Mp, his own uncertainty beyond the two-code spread of Table 4 (none for Table 6), his gravity vector and azimuth.
* A mesh-convergence statement for any Z row: N20, one run; no N15 / N30 Zhou-configuration run exists (T71 README:202).
* The nodal definition of Z5 / Z6 (nodal tools are coned-only, T71 README:204); AeroDyn per-node output of the Zhou configuration (causal study section I).
* A run-to-run replicate of any OpenFAST case (drift 0.001-0.007 % per revolution is the only noise figure; the OLAF thrust moves 0.24-0.32 % between blade tables, L19); a converged OLAF wake (8 D, two regularisation sets for the flexible coupled runs, DTfvw not varied, T38 README:736); an OpenFAST style-0 reference with gravity on (style 2: edge -1.5091 vs -1.5100 m, `means.json` flex_bem_g_lc vs flex_bem_lc, 0.0009 m).
* Which structural table represents the yaml (style 2 or style 0): open (`odd/tasks/sonata-style0-adoption.md` Q1 / N01; the 2021 pipeline is not obtainable, T91). Both are shown in every split and none is chosen; the choice moves the Z5 split by 0.009 pp and the Z6 split by 0.28 pp and changes no class.
* The digitisation error of Zhou's Figures 10 / 11 beyond the power-integral inconsistency (-4.5 %).

What would change a class (each item is a measurement or a decision; none is run here):

| row | now | to PARTLY ATTRIBUTED | to ATTRIBUTED |
|---|---|---|---|
| Z5 | NOT ATTRIBUTABLE HERE | an OpenFAST reference fixed by a criterion independent of Zhou's value, so that W falls below the ours-side remainder +0.41 pp: a converged OLAF wake and a regularisation that is fixed against something (no plateau in the 7-point scan, T38 README:660-686), or the user's decision that the BEM-loose carrier is the reference (section 6, V1: PARTLY with the 78 % share) | not reachable here: B = -0.43 pp is OpenFAST-minus-Zhou and needs his blade, pitch and code; the +0.41 pp ours-side remainder (loads, aerodynamic response, carrier DT, interactions, T86) would also have to be measured |
| Z6 | NOT ATTRIBUTABLE HERE | the same fixed reference, with W below the ours-side remainder (0.3-0.5 pp) | not reachable here (B = +1.3 .. +1.6 pp) |
| Z8 | NOT ATTRIBUTABLE HERE | a decision on which OpenFAST blades are legitimate references: the SONATA carriers alone (V1) or the deck blade out of the spread (V3) | Zhou's blade stiffness table (or his Table 4 window) and a load reading error below about 1 % of Tp, so that both halves (0.086 m each) fall below 0.05 m; neither exists |
| Z9b / Z9c | NOT ATTRIBUTABLE HERE (d) | a measured share >= 0.17 deg: Zhou's station / axis / Mp, or a box read on the straight mesh (T36: the strip read carries 16-29 % of trailing-edge-panel response, the box 4 %; not run for this mesh), so that our read matches a defined OpenFAST quantity | as for Z5: needs his data |
| Z1-Z4, Z7, Z9a | ATTRIBUTED (V) | a resolved gap appears only if a finer resolution than the stated one is defined (e.g. Zhou's pitch for Z1-Z4); none is invented here | |

## 10. Checks (`<command>: <observed result>`; test-first does not apply to the one-off arithmetic driver, whose output is cross-checked against the stored splits instead)

* `python3 -I logs/l5_twoway/t94/t94_arith.py`: exit 0; every cited md line asserted to hold its numbers (the driver stops otherwise); A + B = G asserted on every carrier of every row; 12 of 12 stored Z5 / Z6 splits reproduced within 6e-4 pp (section 7); the T86 / C07 share sums -1.5228 / -1.5239 pp asserted.
* `ruff check logs/l5_twoway/t94/t94_arith.py`: All checks passed (after `--fix --unsafe-fixes` of four C408 and a loop-variable rename; the output of the driver was compared sorted before / after: identical).
* RULE CHECK: see the last line of this file (sha256 of the rule block against `rule.sha256`).
* `git status --short`: empty, because `logs/` is in `.gitignore` (line 143): the products of this directory are untracked-ignored and a commit needs `git add -f` (not run here). No file outside `logs/l5_twoway/t94/` was written; no tool, test, source, anchor, band, tolerance, registry or store row was touched; no job, run, solver or rebuild.
* Not done: no independent review of this document.
RULE CHECK (2026-12-22T07:59:05-03:00): sha256 of the rule block bec57c7bde9f94401f4347f57c076e66de4ac614f96b6f7854a37fefbd585b23 vs rule.sha256 bec57c7bde9f94401f4347f57c076e66de4ac614f96b6f7854a37fefbd585b23: IDENTICAL
