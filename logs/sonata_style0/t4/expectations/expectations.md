> DECLARED UNCERTAINTY of the adopted style-0 table (odd/tasks/sonata-style0-adoption.md L11): style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from SONATA mesh 300 to 400, +1.95 % from 400 to 500; 600 and 800 do not mesh); eta 0.1 scatters run to run (K 1.26e-5); the net mesh excess in the mass is within 0.5 % at 22 of 26 stations (0.10 +1.65 %, 0.15 -0.62 %, 0.20 +1.21 %, 1.00 -0.89 %) with its stiffness effect unmeasured; the `noadh` table is unscreened; SONATA mesh 400 throughout; mesh evidence only at the stations of L6 and L8. Everything here is ONE load mesh (N20) and ONE SONATA mesh (400): nothing is mesh-converged.

| id | expectation (README section 2) | measured | written line lo .. hi | inside | source / note |
|---|---|---|---|---|---|
| 1a.profiles | adopted BeamDyn whole profiles equal T84's bd_style0.json, max relative difference <= 1e-5 | 1.06484e-06 | 0 .. 1e-05 | inside | d10/d10.json adopted_vs_t84 |
| 1a.terms | every term of the five rows equals T84's to the digits printed there (half a unit of the 4th decimal: 5e-5 m or deg) | 1.41119e-06 | 0 .. 5e-05 | inside | d10/d10.json adopted_vs_t84_terms |
| 1a.closure | closure against the corrected q0: F1 +0.0229 m, E1 +0.0236 m | 4.76668e-05 | 0 .. 5e-05 | inside | d10/d10.json closure.adopted |
| 1b.range | BDlin tip flap adopted / old between 1/1.081 = 0.925 and 1.0 | 0.947605 | 0.925069 .. 1 | inside | d10/d10.json factors_adopted_over_old.t64.flap |
| 1b.order | 'EI_edge rose less than EI_flap, so the edge tip factor should be closer to 1 than the flap one': edge factor minus flap factor >= 0 | -0.00261492 | 0 .. inf | **OUTSIDE** | d10/d10.json factors_adopted_over_old.t64; README 1b already stated that T84's stored numbers contradict this ordering |
| 1c.t51 | t51 flap / edge factors at 0.95 R within +-0.01 of the t64 factors | 3.75424e-05 | 0 .. 0.01 | inside | d10/d10.json factors_adopted_over_old.t51 |
| 2a.control | the old blade reproduces all 15 stored T82 variants (<= 1e-6) | 0 | 0 .. 1e-06 | inside | d15/control.out; failed variants: [] |
| 2b.V0 | adopted V0 = the item-1 adopted BDnl (F1, E1, W3 at 0.95 R) to 1e-6 | 0 | 0 .. 1e-06 | inside | d15/read_adopted/d15.json, d10/d10.json |
| 2c.F1_E1 | each variant's change dF1, dE1 differs from the stored one by <= 0.3 pp | 0.15109 | 0 .. 0.3 | inside | d15/read_adopted/d15.json shift |
| 2c.W3 | each variant's change dW3 differs from the stored one by <= 0.03 deg | 0.0190343 | 0 .. 0.03 | inside | d15/read_adopted/d15.json shift |
| 2d.sentence | T82's sentence (W3 > 0.15 deg => discretisation-limited) stays TRUE, carried by the same variants (O6, G2, G3, G4) | 1 | 1 .. 1 | inside | d15/read_adopted/d15.json shift; class changes (new vs stored, listed not tuned): {'O8': {'E1': ['outside', 'within']}} |
| 3a.deck | the deck columns of the adopted run equal the stored ones (blade-independent) | 0 | 0 .. 1e-06 | inside | d13/read_adopted/d13.json |
| 3a.control | old-blade control: the SONATA cases and the whole report equal the stored ones (<= 1e-12) | 0 | 0 .. 1e-12 | inside | d13/read_old/d13.json |
| 3b.c_rot | BeamDyn SONATA tip-flap increment adopted / old, load case c rotating, 0.9476 +- 0.01 | 0.945504 | 0.9376 .. 0.9576 | inside | d13/read_adopted/d13.json rows_new / rows_stored; all six: {'a/parked': 0.9498, 'a/rot': 0.9533, 'b/parked': 0.9434, 'b/rot': 0.9469, 'c/parked': 0.942, 'c/rot': 0.9455} |
| 3b.all_min | each of the six cases in [0.92, 0.97] (smallest) | 0.942023 | 0.92 .. 0.97 | inside | d13/read_adopted/d13.json |
| 3b.all_max | each of the six cases in [0.92, 0.97] (largest) | 0.95326 | 0.92 .. 0.97 | inside | d13/read_adopted/d13.json |
| 3c.c_rot | shell / SONATA tip flap, c rotating: -7.61 % -> 'about -2.5 %' (no range written) | -2.2885 | - .. - | no range written | d13/read_adopted/d13.json rows_new |
| 3c.c_parked | shell / SONATA tip flap, c parked: -8.14 % -> 'about -3.1 %' (no range written) | -2.48591 | - .. - | no range written | d13/read_adopted/d13.json rows_new |
| 3c.deck_sign | deck / SONATA tip flap, c parked, 'changes sign to about +1.0 %': the sign is the written claim (magnitude has no range) | 1.57611 | 0 .. inf | inside | d13/read_adopted/d13.json rows_new; magnitude +1.58 % against the 'about +1.0 %' |
| 3d.band | band mean shell / SONATA section ratio 1.0976 -> 'about 1.03' (no range written) | 1.02868 | - .. - | no range written | d13/read_adopted/d13.json report.section_ratio |
| 3d.bare | 'bare' term of the split -8.89 pp -> 'about -3 pp' (no range written) | -2.788 | - .. - | no range written | d13/read_adopted/d13.json report.split_c_rot_vs_sonata_pp |
| 3d.centrifugal | centrifugal term within +-0.3 pp of its stored value (+0.526 pp) | 0.197413 | 0.226089 .. 0.826089 | **OUTSIDE** | d13/read_adopted/d13.json, d13/read_old/d13.json report.split_c_rot_vs_sonata_pp |
| 4a.tables | the old table through the reader reproduces the stored T79 tables.md byte for byte (caption line removed) | 1 | 1 .. 1 | inside | d14/tables_old.md, logs/l5_twoway/t79/tables.md |
| 4a.eb | the old table reproduces the stored Euler-Bernoulli tips flap -8.145 %, edge -4.101 % (3 decimals) | 0.000369767 | 0 .. 0.0005 | inside | d14/d14_old.json eb_diag |
| 4b.0.25-0.65 | SONATA / CLT band mean 0.25-0.65 equals T84's printed ratios within +-0.01 | 0.00769256 | 0 .. 0.01 | inside | d14/d14_adopted.json band_over_clt, logs/l5_twoway/t84/RESULT.md; differences (mine minus T84): {'ea': -0.0003, 'edge': 0.0002, 'flap': 0.0001, 'gj': -0.0077}; T84's GJ definition is not stated in its RESULT |
| 4b.0.2-0.85 | SONATA / CLT band mean 0.2-0.85 equals T84's printed ratios within +-0.01 | 0.0204933 | 0 .. 0.01 | **OUTSIDE** | d14/d14_adopted.json band_over_clt, logs/l5_twoway/t84/RESULT.md; differences (mine minus T84): {'ea': -0.0001, 'edge': 0.0004, 'flap': -0.0, 'gj': -0.0205}; T84's GJ definition is not stated in its RESULT |
| 4b.branch | band-mean SONATA flap / CLT 0.25-0.65 lies OUTSIDE the 0.88-0.92 branch (above 0.92) | 0.940074 | 0.92 .. inf | inside | d14/d14_adopted.json band_over_clt |
| 4c.flap | Euler-Bernoulli flap tip shell / SONATA: -8.145 % -> about -3.1 % (range -4 .. -2) | -2.34524 | -4 .. -2 | inside | d14/d14_adopted.json eb_diag (diagonal K[4,4], the definition that reproduces -8.145) |
| 4c.edge | Euler-Bernoulli edge tip shell / SONATA: -4.101 % -> about +1.5 % (range +0.5 .. +2.5) | -0.172507 | 0.5 .. 2.5 | **OUTSIDE** | d14/d14_adopted.json eb_diag (diagonal K[3,3], the definition that reproduces -4.101); the principal-axes variant gives 1.612 % (the old table: -2.823 %, not the stored -4.101) |
| 4d.count | SONATA flap / CLT inside 0.88-0.92 at none of the 9 stations of 0.25-0.65 | 3 | 0 .. 0 | **OUTSIDE** | d14/clt_stations_adopted.json; adopted 3 of 9; the old table 1 of 9 (the README's 'none' was not true of the old table either) |
| 5a.found | no calibrated f exists in the stored T75 products | 0 | 0 .. 0 | inside | d12/d12.json stored_calibration |
| 5b.start | secant start BDlin / shell on the old blade within 0.1 % of the style factor EI_flap x1.081 (0.25-0.65) | 0.00102144 | 0 .. 0.001 | **OUTSIDE** | d12/d12.json arith_adopted |
| 5b.effective | factor the table change delivered at the tip, 1.0553 (4 decimals) | 1.05529 | 1.05525 .. 1.05535 | inside | d12/d12.json arith_adopted |
| 5b.share | share of the swap the old blade needed that the table delivered, 'about 0.69' | 0.68858 | 0.685 .. 0.695 | inside | d12/d12.json arith_adopted; tolerance = half a unit of the written digit, not a README tolerance |
| 5b.needed | factor still needed on the adopted blade, 'about 1.024' | 1.0237 | 1.0235 .. 1.0245 | inside | d12/d12.json arith_adopted; tolerance = half a unit of the written digit, not a README tolerance |
| 6a.ratio_min | band-mean ratio of the five off-diagonal entries between 0.8 and 1.3, same sign (smallest) | 1.02482 | 0.8 .. 1.3 | inside | d6a/couplings.json band |
| 6a.ratio_max | band-mean ratio of the five off-diagonal entries between 0.8 and 1.3 (largest) | 1.09428 | 0.8 .. 1.3 | inside | d6a/couplings.json band |
| 6a.coef | dimensionless coefficient K_ij / sqrt(K_ii K_jj) changes by <= 0.05 absolute | 0.00811598 | 0 .. 0.05 | inside | d6a/couplings.json coef |
| 6b.tip_flap | C04 adopted mean tip flap equals T3's adopted flexible run to 0.01 % | 0 | 0 .. 0.0001 | inside | c04/c04.json means, logs/sonata_style0/t3/reads.json one_dt_flex.t3_new_flex |
| 6b.power_thrust | C04 adopted power / thrust within 0.01 % of that run | 0 | 0 .. 0.0001 | inside | c04/c04.json means, reads.json |
| 6b.old_bytes | the old-blade copy's run.out data lines are byte-identical to the stored run (the pre-set control) | 0 | 1 .. 1 | **OUTSIDE** | c04/c04.json control_old_vs_stored |
