# L5 T92 RESULT (2026-12-22): the resampled-master `cutoff_style` 0 reference ("style 0R") and every S5 row re-read against it

Written after the jobs. Pre-set `README.md`: sha256 `3e74a42d5d319fde4a1afffe3d43f3e5885e0107ad54573a638e3ba0d7d533c6` (= `preset_sha256.txt`; re-checked identical at the end and by every job at its start: `README.md: OK` in the five job logs); `README_addendum1.md`: sha256 `ddff04b6a1163ff852b8848e69010d0b848783e1922c53600a29807168e2d2e8` (written after J1 and before J2-J4; it does not edit the README). HEAD `1446ebed`, branch `feat/windio2-support`.
Nothing committed or pushed. No table, reference, default, anchor, band, tolerance, registry, store row, the feature document or the official yaml (sha256 `af51499e...0978`, same before and after) was changed; the derived yaml (`5f92514a...9324d`) is the one of T90b, unchanged. The stored products read are identical before and after (`manifest_compare.out`: 0 added, 0 removed, 0 changed of 224 files).
Specs covered: **S5** (every row P, R, F, E, D nodal, W re-read against the new reference, D by the attribution rule of L185 (1)), **S6** (mesh band per row, N20 run 11790528 against N30 run 11791945, as stored), **S11** (this feeds the T6 closing table; it closes nothing and decides no adoption). Tags: **[M]** measured by a job of this task, **[S]** stored earlier measurement, **[D]** derived by arithmetic on stored / measured inputs.
Mesh statement for every number: SONATA mesh 400, ONE build per station, no replicate, no mesh-convergence statement (style-0 EI_edge is not converged at eta 0.45-0.50, +1.41 % from mesh 300 to 400 and +1.95 % from 400 to 500, T2; 0.50 is also the station that had to be symmetrised, section 8); OpenFAST q0 = Richardson of four DT (first-order, observed orders 0.58-1.1, not asymptotic for the twist rows); shell = the N20 and N30 fields as stored; nothing is mesh-converged.

## 0. Answer in brief

1. **The chain ran and the 0R reference exists** (SONATA R and C, 27 stations each, J1 COMPLETED; symmetrisation of K at station 0.50 by the parent's rule; OpenFAST flexible and rigid ladders and the control run; BeamDyn standalone). The table-level control CT is **MET** (C against T84's stored style-0 station files: 26 of 27 stations reproducible to 1e-9, eta 0.1 scattered-accepted at K 4.2e-5, no finding), R against T90b's four stations is bitwise. **The OpenFAST-level control CO is NOT MET as the pre-set wrote it** (every one of the 19 reads within 1e-4: max 1.07e-2 at `drift_pct/tip_flap_m`; the nine row-value reads are within 2.9e-6, the failures are window diagnostics, section 3). By the pre-set's own sentence ("the comparison style 0R vs style 0 is VOID unless these hold") the comparison is VOID as written; I do not redefine the control and I report what was measured, with that flag on every table below. Whether the control stands on its row-value reads is the parent's / the user's call.
2. **Table [M]**: against the stored style 0, the 0R table band mean (0.25-0.65) is EI_flap **1.0750**, GJ 1.0499, EI_edge 1.0038, EA 1.0048, mass 1.0061 (predicted 1.0781 / 1.0519 / 1.0036 / 1.0043 / 1.0056); against the T79 thin-wall integral EI_flap **1.0087** (style 0: 0.9401), EI_edge 0.9317, EA 0.9995, GJ 1.0172. At the four T90b stations 0R / integral is 1.0082 / 1.0101 / 1.0059 / 1.0073 (bitwise T90b's build).
3. **Rows [S ours x M reference]: no row changes class** (0 of 14 rows, 0 of 17 lines, at N20; N30 reads identically). F1 stays PASS but changes sign and gets 1.24 pp from the line: **-0.22 % -> +3.76 %** (N20), -0.58 -> +3.39 % (N30); E1 PASS -3.43 -> -0.61 %; P1-P3 and R1-R3 PASS (R unchanged to 0.001 pp); D1 / D2 / D3 nodal stay resolved and move away: gaps -0.4221 -> **-0.4942**, -0.4214 -> -0.4935, +1.2002 -> **+1.2693** pp (the CCBlade diagnostics stay not resolved, +0.150 -> +0.078 pp); W1 / W2 / W3 stay RED (-58.00 -> -59.36, -13.04 -> -14.35, +13.95 -> **+12.27** %).
4. **F1 no longer closes by cancellation** [M, BeamDyn standalone on the 0R blade, N20 loads]: shell - q0 = +0.512 m = linear **+0.209** + nonlinear **+0.2465** + closure +0.057 m (T84's blade: -0.335 + 0.280 + 0.023); the linear term changes sign. [D] Euler-Bernoulli tip of the shell table against SONATA: style 2 -8.145 %, style 0 -2.345 %, **style 0R +2.027 %** (edge +0.007 %): with the resampled masters the shell is the softer one in flap.
5. **Predicted against measured**: classes 17 of 17 hit; table B / A in the band 45 of 45 within the pre-set tolerance (largest 1.38 pp, tolerances 0.5-3 pp); the scaled change of the row references: signs 14 of 14, size hits 5 of 14 rows (F1, W1, W3, R1, R2), **misses 9** (P1, P2, P3, D1, D2, D3, E1, W2, R3), E1 by a factor 11 (section 7).
6. **Deviations from the pre-set / chain** (section 8): the parent-ruled symmetrisation of K at 0.50, the dev-job timeout and its re-run, the control CO, stray files.

## 1. What ran (jobs from `sacct`; `README_addendum1.md` for J1 and the symmetrisation)

| job | script | partition / tasks | content | state | elapsed |
|---|---|---|---|---|---|
| 11795978 | `l5_t92_tables.sbatch` | `sequana_cpu_dev` / 1 | SONATA R then C, 27 stations each (R exit 0 08:58:25, C exit 0 09:01:59; SONATA c067e7a, ANBA4 9204862) | COMPLETED 0:0 | 00:07:01 |
| 11795987 | `l5_t92_of.sbatch` group A | `sequana_cpu_dev` / 7, 00:19:00 | flexible and rigid DT 0.01 / 0.005 / 0.0025 and the control run | **TIMEOUT** | 00:19:12 |
| 11795988 | `l5_t92_of.sbatch` group B | `sequana_cpu` / 2 | flexible and rigid DT 0.00125 (749 s, 821 s) | COMPLETED 0:0 | 00:13:41 |
| 11796001 | `l5_t92_of.sbatch` (the four runs 11795987 did not finish) | `sequana_cpu` / 4, 01:30:00 | flexible DT 0.005 (400 s), 0.0025 (548 s), rigid 0.005 (375 s), 0.0025 (548 s) | COMPLETED 0:0 | 00:09:09 |
| 11796002 | `l5_t92_bd.sbatch` | `sequana_cpu_dev` / 4 | BeamDyn standalone on the 0R blade (T68 chain, field t64) | COMPLETED 0:0 | 00:01:28 |

In 11795987 three runs finished (rigid DT 0.01 941 s, control 1088 s, flexible DT 0.01 1107 s) and four were killed at the limit; on that node the runs took 4-6 times the recorded wall (T3: flexible DT 0.01 about 3 min, here 18 min; the sequana_cpu runs were at the recorded speed). The four killed runs' partial outputs were MOVED (not deleted) to `attempt1_timeout_11795987/` in their run directories and the same script re-submitted for them (section 8). `AssocMaxSubmitJobLimit` refused the 6th submission once (BeamDyn), re-submitted alone after a slot freed. Run directories: `$SCRATCH/l5_twoway/t92/runs` (3.0 GB with the partial outputs, NOT deleted), blades `$SCRATCH/l5_twoway/t92/blades`, job TMPDIRs `$SCRATCH/tmp/t92/job-*`.

## 2. The chain as run (README section 1; settings identical to T1-T3 / T84 except the yaml)

SONATA c067e7a + ANBA4 9204862, `tools/l7n_sonata.py <yaml> <dir> <27 etas> 400 base --cutoff-style 0`, stations 0.0 ... 1.0 (26 deck stations) + 0.555; station 0.55 built directly in both R and C (no interpolation); read-back gate (`cutoff_style` 0, `base`, mesh 400, yaml sha as stamped, 27 stations ok) passed for both directories. Table and blade by `l5tw_t84_gate.build_table` + `l5tw_t3_blade.write_blade` (R after the symmetrisation rule, section 8); decks = the stored q0 decks with only the blade file replaced (all nine: differing files = `[IEA-15-240-RWT_BeamDyn_blade.dat]`, blade sha256 as intended, `decks.json`); rigid blades = the 0R blade x1e3 on the stiffness (G-R0: the construction on the OLD blade reproduces the stored rigid blade file byte for byte); q0 = Richardson `q0_last` of DT 0.01 / 0.005 / 0.0025 / 0.00125 from the last whole revolution means (794 / 1588 / 3175 / 1588 samples, equal to the stored runs'); BeamDyn `l5tw_t84_bd.py run` unchanged.
0R q0 [M, ladder first-order, observed order 1.0-1.1 flexible rows, 0.58 W3]: F1 13.6076 m (+- 6.1e-4), E1 -1.4343 m (+- 1.9e-4), W1 / W2 / W3 -0.971015 / -2.55255 / -3.84993 deg, P1 / P2 / P3 15.2738 MW / 19.2928 MN m / 2.17503 MN, R1 / R2 / R3 15.8842 / 20.0638 / 2.48373, D1 = D2 -3.84206 %, D3 -12.4287 % (uncertainties in `closing_table.md`).

## 3. Controls and gates (each pass / fail as pre-set)

| gate | observed | status |
|---|---|---|
| **CT** table level: C vs T84's 27 stored station files; vs T2 replicate 1; C's blade vs T84's blade (`control.json`) | 26 reproducible (<= 1e-9) + 1 scattered-accepted (eta 0.1: K 4.21e-5, M 9.2e-7), 0 findings, worst 4.2e-5; vs T2 r1 the same (eta 0.1 K 5.0e-5); blade 25 + 1; C's blade sha256 `0047727d...` differs from T2's adopted `18918648...` and T84's `cb24f944...` because of eta 0.1 (replicate scatter, T2) | **MET** |
| **CR** R vs T90b's `tables_B` at 0.25 / 0.40 / 0.50 / 0.60 | bitwise (0.0) | met (not a gate) |
| **CO** run level: DT 0.01 flexible on C's blade vs T84's stored run, all 19 numeric reads within 1e-4 | max **1.07e-2** at `drift_pct/tip_flap_m`; 6 of 19 beyond 1e-4 (drift_pct power 1.1e-3, thrust 8.2e-3, torque 1.2e-3, tip flap 1.07e-2, tip edge 2.8e-3; rel_std_pct torque 1.08e-4); **the nine row-value reads** (power, thrust, torque, tip flap, tip edge, tip rotation, twist 0.6 / 0.8 / 0.95) **within 2.9e-6** (power 2.7e-7, tip flap 6.0e-7, twist 0.6 2.9e-6); control run terminated normally, 794 samples | **NOT MET as written** (the failing reads are `drift_pct` / `rel_std_pct`, the last-vs-previous-revolution drift and the window spread: differences of very small numbers, e.g. drift 0.0037 %). POST HOC reading, labelled as such, not a redefinition: on the row values the chain without resampling reproduces the stored style-0 run to 3e-6, 4 orders below the 2-4 % effects measured below |
| CRD reader: T84's stored flexible ladder read by this code vs T3's stored reads | 0.0 | met |
| G-C1 `l5tw_t84_of.py gate-c1` (reader on the OLD ladders vs `dt_refs5.json`) | max abs diff 0.0, 17 rows | met |
| G-R0 rigid construction on the old blade = stored rigid blade file | byte for byte | met |
| yaml sha256 official / derived, before the decks and after the jobs | `af51499e...` / `5f92514a...` both times | met |
| health: nine runs `OpenFAST terminated normally`; `n_samples` = the stored runs' per DT | 9 of 9; 794 / 1588 / 3175 / 1588 | met |
| manifest of the stored products read (224 files) before / after | identical | met |
| BeamDyn load identity G-A3 | 8.9e-15 / 4.4e-15 (t64), 4.2e-16 / 2.9e-15 (t51) | met |
| README sha256 in each job | `README.md: OK` in the five jobs | met |
| builder guard `SYM_TOL` on the 0R table at 0.50 | **fired** (4.81e-06 > 1e-6); parent's ruling, section 8 | see section 8 |

## 4. The table level [M]: style 0R against style 0, style 2, the deck and the thin-wall integral

Measured B / A = 0R (raw SONATA output; the diagonals are the same after the symmetrisation) over the stored style-0 table (T84), every deck station, diagonal entries (`tables.md` section 1):

| eta | EA | EI_edge | EI_flap | GJ | mass |
|---|---|---|---|---|---|
| 0.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 0.010 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 0.020 | 1.0000 | 1.0001 | 1.0002 | 1.0001 | 1.0000 |
| 0.030 | 1.0003 | 1.0044 | 0.9978 | 1.0012 | 1.0003 |
| 0.040 | 1.0002 | 1.0075 | 0.9946 | 1.0014 | 1.0003 |
| 0.050 | 1.0001 | 1.0105 | 0.9915 | 1.0017 | 1.0001 |
| 0.075 | 0.9997 | 1.0159 | 0.9839 | 1.0021 | 0.9996 |
| 0.100 | 0.9979 | 1.0146 | 0.9773 | 1.0028 | 0.9976 |
| 0.150 | 1.0003 | 1.0017 | 0.9999 | 0.9997 | 1.0003 |
| 0.200 | 0.9968 | 0.9758 | 1.0001 | 1.0000 | 0.9957 |
| 0.250 | 1.0030 | 1.0030 | 1.0160 | 1.0143 | 1.0034 |
| 0.300 | 1.0085 | 1.0057 | 1.0977 | 1.0670 | 1.0112 |
| 0.350 | 1.0038 | 1.0031 | 1.0784 | 1.0451 | 1.0061 |
| 0.400 | 1.0080 | 1.0066 | 1.1062 | 1.0702 | 1.0103 |
| 0.450 | 1.0051 | 1.0034 | 1.0374 | 1.0332 | 1.0051 |
| 0.500 | 1.0077 | 1.0058 | 1.1378 | 1.0924 | 1.0101 |
| 0.550 | 1.0012 | 1.0016 | 1.0629 | 1.0368 | 1.0017 |
| 0.600 | 1.0054 | 1.0050 | 1.1389 | 1.0904 | 1.0069 |
| 0.650 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 0.700 | 1.0000 | 1.0000 | 1.0000 | 0.9999 | 1.0000 |
| 0.750 | 1.0000 | 1.0000 | 1.0000 | 0.9999 | 1.0000 |
| 0.800 | 1.0000 | 1.0001 | 1.0000 | 1.0000 | 1.0000 |
| 0.850 | 1.0000 | 1.0002 | 1.0000 | 1.0001 | 1.0001 |
| 0.900 | 1.0000 | 0.9999 | 1.0000 | 0.9998 | 0.9999 |
| 0.950 | 1.0000 | 0.9998 | 1.0000 | 0.9998 | 0.9999 |
| 1.000 | 1.0001 | 1.0003 | 1.0000 | 1.0008 | 1.0008 |

Predicted (README section 3, band 0.25-0.65 only) against measured, tolerance in pp (3 EI_flap / GJ, 1 EI_edge, 0.5 EA, 0.7 mass); `in` = the four stations the exponent was fitted on, `out` = the five out-of-sample stations:

| quantity | in-sample hits | out-of-sample hits | band mean predicted | band mean measured | difference pp | band-mean hit |
|---|---|---|---|---|---|---|
| EA | 4 / 4 | 5 / 5 | 1.0043 | 1.0048 | +0.04 | yes |
| EI_edge | 4 / 4 | 5 / 5 | 1.0036 | 1.0038 | +0.02 | yes |
| EI_flap | 4 / 4 | 5 / 5 | 1.0781 | 1.0750 | -0.31 | yes |
| GJ | 4 / 4 | 5 / 5 | 1.0519 | 1.0499 | -0.19 | yes |
| mass | 4 / 4 | 5 / 5 | 1.0056 | 1.0061 | +0.05 | yes |

All 45 band entries are hits (largest |difference|: EA 0.31 pp at 0.45, EI_edge 0.22 pp at 0.25, EI_flap 1.23 pp at 0.30, GJ 1.38 pp at 0.35, mass 0.33 pp at 0.55; the per-station list is `tables.md` section 2). Band means of the diagonal ratios (T84's `report`), 0R against the stored tables and the T79 integral, with the README's predictions in the last column:

| report | band | reference | EA | EI_edge | EI_flap | GJ | predicted EI_flap / GJ (README) |
|---|---|---|---|---|---|---|---|
| R_vs_style0 | 0.25_0.65 | table | 1.0048 | 1.0038 | 1.0750 | 1.0499 | 1.0781 / 1.0519 |
| R_vs_style0 | 0.25_0.65 | deck | 1.0749 | 0.9358 | 1.0801 | 0.9978 | 1.0832 / 0.9996 |
| R_vs_style0 | 0.25_0.65 | thin-wall integral | 0.9995 | 0.9317 | 1.0087 | 1.0172 | 1.0116 / 1.0190 |
| R_vs_style0 | 0.20_0.85 | table | 1.0028 | 1.0007 | 1.0482 | 1.0321 | 1.0502 / 1.0333 |
| R_vs_style0 | 0.20_0.85 | deck | 1.0618 | 0.9194 | 1.0660 | 0.9935 | 1.0680 / 0.9947 |
| R_vs_style0 | 0.20_0.85 | thin-wall integral | 1.0007 | 0.9519 | 1.0171 | 1.0730 | 1.0190 / 1.0741 |
| R_vs_style2 | 0.25_0.65 | table | 1.0899 | 1.0583 | 1.1626 | 1.0649 | 1.1660 / 1.0669 |
| R_vs_style2 | 0.25_0.65 | deck | 1.0749 | 0.9358 | 1.0801 | 0.9978 | 1.0832 / 0.9996 |
| R_vs_style2 | 0.25_0.65 | thin-wall integral | 0.9995 | 0.9317 | 1.0087 | 1.0172 | 1.0116 / 1.0190 |
| R_vs_style2 | 0.20_0.85 | table | 1.0737 | 1.0545 | 1.1183 | 1.0461 | 1.1205 / 1.0474 |
| R_vs_style2 | 0.20_0.85 | deck | 1.0618 | 0.9194 | 1.0660 | 0.9935 | 1.0680 / 0.9947 |
| R_vs_style2 | 0.20_0.85 | thin-wall integral | 1.0007 | 0.9519 | 1.0171 | 1.0730 | 1.0190 / 1.0741 |
| style0_vs_style2 | 0.25_0.65 | table | 1.0847 | 1.0543 | 1.0814 | 1.0143 | 1.0814 / 1.0143 |
| style0_vs_style2 | 0.25_0.65 | deck | 1.0698 | 0.9323 | 1.0065 | 0.9512 | 1.0065 / 0.9512 |
| style0_vs_style2 | 0.25_0.65 | thin-wall integral | 0.9947 | 0.9282 | 0.9401 | 0.9698 | 0.9401 / 0.9698 |
| style0_vs_style2 | 0.20_0.85 | table | 1.0706 | 1.0537 | 1.0661 | 1.0136 | 1.0661 / 1.0136 |
| style0_vs_style2 | 0.20_0.85 | deck | 1.0588 | 0.9189 | 1.0188 | 0.9635 | 1.0188 / 0.9635 |
| style0_vs_style2 | 0.20_0.85 | thin-wall integral | 0.9979 | 0.9514 | 0.9730 | 1.0425 | 0.9730 / 1.0425 |

The four T90b stations, 0R and stored style 0 against the thin-wall integral (T79 variant a):

| eta | quantity | style 0 / integral | 0R / integral |
|---|---|---|---|
| 0.25 | EA | 0.9915 | 0.9945 |
| 0.25 | EI_edge | 0.9164 | 0.9191 |
| 0.25 | EI_flap | 0.9923 | 1.0082 |
| 0.25 | GJ | 0.9895 | 1.0036 |
| 0.40 | EA | 0.9933 | 1.0013 |
| 0.40 | EI_edge | 0.9176 | 0.9237 |
| 0.40 | EI_flap | 0.9131 | 1.0101 |
| 0.40 | GJ | 0.9456 | 1.0120 |
| 0.50 | EA | 0.9921 | 0.9998 |
| 0.50 | EI_edge | 0.9450 | 0.9505 |
| 0.50 | EI_flap | 0.8841 | 1.0059 |
| 0.50 | GJ | 0.9374 | 1.0240 |
| 0.60 | EA | 0.9931 | 0.9984 |
| 0.60 | EI_edge | 0.9220 | 0.9267 |
| 0.60 | EI_flap | 0.8844 | 1.0073 |
| 0.60 | GJ | 0.9494 | 1.0352 |

Mass gate (S-1, mean |rel| over 0.20-0.85 against the yaml mass, band 5 %; reported, no clause added): style 0 mean 2.48 % (worst 5.76 % at 0.55), **0R mean 2.71 %, worst 5.94 %** (also at 0.55, the yaml's own `inertia_matrix` sits below its layup there, T84). Euler-Bernoulli drivers [D] on the measured tables (production loads of t64): flap 0 -> 0R **-4.285 %** (predicted -4.566), edge -0.180 % (-0.189), mass band mean +0.610 % (+0.558); 2 -> 0 (calibration step) flap -5.939 %, edge -3.935 %, mass +5.532 %. EB tip of the shell table against SONATA: flap style 2 -8.145 %, style 0 -2.345 %, **0R +2.027 %**; edge -4.101 / -0.173 / +0.007 % ([D], `tables.md` section 7).

## 5. The closing table, three reference columns, N20 and N30 (production configuration; `closing_table.md` / `.json`)

References: style 2 = stored q0 (`dt_refs5.json` [S]); style 0 = OpenFAST q0 of the T84 style-0 blade with the T3 rigid ladder (`logs/sonata_style0/t3/reads.json` [S]); **style 0R = this task's OpenFAST q0 [M]**. Ours = the stored production values of run 11790528 (N20) and run 11791945 (N30) [S], not re-run; the relative difference is `100 (ours / ref - 1)` for every row (for D rows it is printed for completeness only: the class is by the gap in pp, README section 4). Class = README section 4 (5 % band for P, R, F1, E1, W3; attribution at 0.2 pp for D; W1 / W2 diagnostic colours; `mesh-stable` = same class at N20 and N30 and the stored S6 band holds, `mesh-open (S6 outside)` = W2, whose N20 -> N30 change is 5.66 %, outside the 1 % band, for every column alike). **VOID flag of CO (section 3) applies to the 0R and the style-0 comparison.**

| id | row | ours N20 / N30 | q0 style 2 | q0 style 0 | q0 style 0R (+- Richardson) | rel N20 / N30 style 2 | rel N20 / N30 style 0 | rel N20 / N30 style 0R | class style 2 | class style 0 | class style 0R | 0R moved vs style 0 | gap N20 (0R) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | power_MW/flex | +15.2348 / +15.2326 | +15.2548 | +15.2624 | +15.2738 (+- 2e-05) | -0.13 / -0.15 | -0.18 / -0.20 | -0.25 / -0.27 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | -0.038948 |
| P2 | torque_MNm/flex | +19.2436 / +19.2408 | +19.2689 | +19.2784 | +19.2928 (+- 2.5e-05) | -0.13 / -0.15 | -0.18 / -0.20 | -0.26 / -0.27 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | -0.049197 |
| P3 | thrust_MN/flex | +2.22321 / +2.22231 | +2.18146 | +2.17676 | +2.17503 (+- 1.8e-06) | +1.91 / +1.87 | +2.13 / +2.09 | +2.22 / +2.17 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | +0.04818 |
| D1 | delta_power | -4.3363 / -4.34874 | -3.96183 | -3.91418 | -3.84206 (+- 0.0011) | +9.45 / +9.77 | +10.78 / +11.10 | +12.86 / +13.19 | resolved- / mesh-stable | resolved- / mesh-stable | resolved- / mesh-stable | no | -0.49424 |
| D1 (CCBlade diag) | delta_power | -3.76409 / -3.77813 | -3.96183 | -3.91418 | -3.84206 (+- 0.0011) | -4.99 / -4.64 | -3.83 / -3.48 | -2.03 / -1.66 | not resolved / mesh-stable | not resolved / mesh-stable | not resolved / mesh-stable | no | +0.077967 |
| D2 | delta_torque | -4.33554 / -4.34791 | -3.96182 | -3.91418 | -3.84206 (+- 0.0011) | +9.43 / +9.75 | +10.76 / +11.08 | +12.84 / +13.17 | resolved- / mesh-stable | resolved- / mesh-stable | resolved- / mesh-stable | no | -0.49348 |
| D2 (CCBlade diag) | delta_torque | -3.76409 / -3.77813 | -3.96182 | -3.91418 | -3.84206 (+- 0.0011) | -4.99 / -4.64 | -3.83 / -3.48 | -2.03 / -1.66 | not resolved / mesh-stable | not resolved / mesh-stable | not resolved / mesh-stable | no | +0.077964 |
| D3 | delta_thrust | -11.1594 / -11.202 | -12.1715 | -12.3596 | -12.4287 (+- 3.6e-05) | -8.31 / -7.96 | -9.71 / -9.37 | -10.21 / -9.87 | resolved+ / mesh-stable | resolved+ / mesh-stable | resolved+ / mesh-stable | no | +1.2693 |
| D3 (CCBlade diag) | delta_thrust | -10.6771 / -10.7134 | -12.1715 | -12.3596 | -12.4287 (+- 3.6e-05) | -12.28 / -11.98 | -13.61 / -13.32 | -14.09 / -13.80 | resolved+ / mesh-stable | resolved+ / mesh-stable | resolved+ / mesh-stable | no | +1.7516 |
| F1 | tip_flap_m/flex | +14.1195 / +14.069 | +14.9992 | +14.1509 | +13.6076 (+- 0.00061) | -5.86 / -6.20 | -0.22 / -0.58 | +3.76 / +3.39 | RED- / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | +0.51195 |
| E1 | tip_edge_m/flex | -1.42548 / -1.42507 | -1.56022 | -1.47604 | -1.4343 (+- 0.00019) | -8.64 / -8.66 | -3.43 / -3.45 | -0.61 / -0.64 | RED- / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | +0.0088184 |
| W1 | twist_0.6/flex | -0.394635 / -0.396137 | -0.908093 | -0.939519 | -0.971015 (+- 3.7e-05) | -56.54 / -56.38 | -58.00 / -57.84 | -59.36 / -59.20 | diag RED- / mesh-stable | diag RED- / mesh-stable | diag RED- / mesh-stable | no | +0.57638 |
| W2 | twist_0.8/flex | -2.18626 / -2.06921 | -2.40714 | -2.51415 | -2.55255 (+- 6.9e-05) | -9.18 / -14.04 | -13.04 / -17.70 | -14.35 / -18.94 | diag RED- / mesh-open (S6 outside) | diag RED- / mesh-open (S6 outside) | diag RED- / mesh-open (S6 outside) | no | +0.36629 |
| W3 | twist_0.95/flex | -4.32249 / -4.30978 | -3.67061 | -3.79341 | -3.84993 (+- 0.00025) | +17.76 / +17.41 | +13.95 / +13.61 | +12.27 / +11.94 | RED+ / mesh-stable | RED+ / mesh-stable | RED+ / mesh-stable | no | -0.47256 |
| R1 | power_MW/rigid | +15.8307 / +15.8307 | +15.8842 | +15.8842 | +15.8842 (+- 0.00017) | -0.34 / -0.34 | -0.34 / -0.34 | -0.34 / -0.34 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | -0.053449 |
| R2 | torque_MNm/rigid | +19.9963 / +19.9963 | +20.0639 | +20.0639 | +20.0638 (+- 0.00022) | -0.34 / -0.34 | -0.34 / -0.34 | -0.34 / -0.34 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | -0.067514 |
| R3 | thrust_MN/rigid | +2.48896 / +2.48896 | +2.48377 | +2.48375 | +2.48373 (+- 2.9e-06) | +0.21 / +0.21 | +0.21 / +0.21 | +0.21 / +0.21 | PASS / mesh-stable | PASS / mesh-stable | PASS / mesh-stable | no | +0.0052306 |

Rows whose class moved between style 0 and style 0R: **none** (14 rows, 17 lines). Rows whose class moved between style 2 and style 0 (stored, T3): F1 and E1 (RED- -> PASS). The N20 -> N30 change of ours (S6, as stored): P and R inside, D inside (<= 0.043 pp), F1 -0.359 %, E1 +0.029 %, W1 -0.379 %, W3 +0.295 % inside; W2 +5.657 % outside. Classes at N30 equal those at N20 on every row and every column.

### Predicted against measured (class at N20 and the change of the row's reference from style 0 to 0R; hit rule of README section 3)

| id | class predicted | class measured | class hit | change style 0 -> 0R predicted | measured | unit | hit (resolution) | rel N20 predicted | measured |
|---|---|---|---|---|---|---|---|---|---|
| P1 | PASS | PASS | yes | +0.03824 | +0.07473 | % | **MISS** (0.0013) | -0.22 | -0.25 |
| P2 | PASS | PASS | yes | +0.03824 | +0.07473 | % | **MISS** (0.0013) | -0.22 | -0.26 |
| P3 | PASS | PASS | yes | -0.1653 | -0.0795 | % | **MISS** (0.0015) | +2.30 | +2.22 |
| D1 | resolved- | resolved- | yes | +0.03663 | +0.07212 | pp | **MISS** (0.0027) | +11.83 | +12.86 |
| D1 (diag) | not resolved | not resolved | yes | +0.03663 | +0.07212 | pp | **MISS** (0.0027) | -2.93 | -2.03 |
| D2 | resolved- | resolved- | yes | +0.03663 | +0.07212 | pp | **MISS** (0.0027) | +11.81 | +12.84 |
| D2 (diag) | not resolved | not resolved | yes | +0.03663 | +0.07212 | pp | **MISS** (0.0027) | -2.93 | -2.03 |
| D3 | resolved+ | resolved+ | yes | -0.1446 | -0.06913 | pp | **MISS** (0.0013) | -10.75 | -10.21 |
| D3 (diag) | resolved+ | resolved+ | yes | -0.1446 | -0.06913 | pp | **MISS** (0.0013) | -14.61 | -14.09 |
| F1 | PASS | PASS | yes | -4.348 | -3.84 | % | yes (0.011) | +4.31 | +3.76 |
| E1 | PASS | PASS | yes | -0.2592 | -2.828 | % | **MISS** (0.012) | -3.17 | -0.61 |
| W1 | diag RED- | diag RED- | yes | +2.661 | +3.352 | % | yes (0.078) | -59.08 | -59.36 |
| W2 | diag RED- | diag RED- | yes | +3.417 | +1.527 | % | **MISS** (0.027) | -15.92 | -14.35 |
| W3 | RED+ | RED+ | yes | +2.572 | +1.49 | % | yes (0.04) | +11.09 | +12.27 |
| R1 | PASS | PASS | yes | +1.014e-05 | -0.0003528 | % | yes (0.0029) | -0.34 | -0.34 |
| R2 | PASS | PASS | yes | +1.061e-05 | -0.0003474 | % | yes (0.0029) | -0.34 | -0.34 |
| R3 | PASS | PASS | yes | -8.508e-05 | -0.0006522 | % | **MISS** (0.00042) | +0.21 | +0.21 |

## 6. F1 / E1 linear / nonlinear split on the new blade [M, BeamDyn standalone, T68 chain, stored N20 loads; BDlin = load scale 0.01 rescaled, BDnl = scale 1; `terms.json`]

| row | shell [S] | BDlin | BDnl | q0 style 0R [M] | lin = shell - BDlin | nl = BDlin - BDnl | clo = BDnl - q0 | total shell - q0 |
|---|---|---|---|---|---|---|---|---|
| F1 tip flap, 0R blade | 14.1194 | 13.9106 | 13.6642 | 13.6076 | **+0.2088** (+1.53 % of q0) | +0.2465 (+1.81 %) | +0.0566 (+0.42 %) | +0.5119 m (+3.76 %) |
| F1, T84's blade (stored `terms_style0`, q0 style 0 14.1509) | 14.1194 | 14.4540 | 14.1737 | 14.1509 | -0.3346 (-2.23 % of the OLD q0) | +0.2803 | +0.0228 | -0.0314 m |
| E1 tip edge, 0R blade | -1.4255 | -1.3649 | -1.4117 | -1.4343 | -0.0606 | +0.0468 | +0.0226 | +0.0088 m |
| E1, T84's blade | -1.4255 | -1.4092 | -1.4525 | -1.4760 | -0.0162 | +0.0432 | +0.0235 | +0.0505 m |

Reading: on the 0R blade the F1 linear term changes sign (the shell is 1.5 % MORE flexible than BDlin, where against T84's blade it was 2.2 % stiffer), the nonlinear term keeps its size (+0.25 m against +0.28 m) and the closure is small; all three terms now have the same sign, so the +3.76 % is not a cancellation and does not rest on the unattributed linear residual of T84 (Q10): that residual has a sign change of its own. Consistent with the [D] EB shell / SONATA flap of +2.03 %. E1 closes by a cancellation of lin -0.061 and nl +0.047 m. BDlin / BDnl tip flap moved -3.76 % / -3.6 % between T84's blade and the 0R blade, the OpenFAST q0 -3.84 %; BD tip edge moved -3.1 % / -2.8 %, q0 edge -2.83 %, with the diagonal EI_edge up only +0.4 % (section 7, E1). No pre-set band is applied to the terms (README section 4); the W-row terms (rigid-slab read of BeamDyn against the production ring read of the shell) are in `terms.json` and are not read here.

## 7. Misses against the pre-set (all of them)

**Table (README section 3)**: none inside the band (45 of 45 hits; in-sample 20 of 20, out-of-sample 25 of 25; band means within 0.31 pp (EI_flap -0.31, GJ -0.19, EA +0.04, EI_edge +0.02, mass +0.05)). The EB driver ratios: flap predicted -4.566 %, measured -4.285 %; the predicted 0R / integral EI_flap band mean 1.0116 against measured 1.0087 (0.29 pp), GJ 1.0190 against 1.0172. **Outside the band, where the README predicted no change, the table moved** [M, B / A over the stored style 0]: EI_flap 0.9978 / 0.9946 / 0.9915 / 0.9839 / 0.9773 at 0.03 / 0.04 / 0.05 / 0.075 / 0.10 (-0.2 to -2.3 %, the direction the tc ratio 0.9966 ... 0.982 of the circle-airfoil blend gives; not predicted in size), EI_edge +0.44 / +0.75 / +1.05 / +1.59 / +1.46 % at the same stations, and **at 0.20: EI_edge 0.9758 (-2.4 %), EA 0.9968, mass 0.9957** (tc ratio 1.00005 there: not explained by the thickness law; the shape change of the resampled 500 / 360 masters is <= 1.4e-4 chord; the cause is NOT separated, the build at 0.20 is one mesh). Stations 0.0-0.02, 0.15 and 0.65-1.0 moved <= 0.03 % in every entry except EI_edge +0.17 % at 0.15 and GJ / mass +0.08 % at 1.0.

**Rows (README sections 3-4)**: class: 17 of 17 hit (all predicted unchanged against style 0). Reference change (`P.hit`: same sign and within 50 %, or both inside the resolution): sign 14 of 14 right, size hits 5 of 14 rows, **misses 9**:

| row | predicted change | measured | ratio meas / pred | note |
|---|---|---|---|---|
| P1 / P2 (power, torque, %) | +0.0382 | +0.0747 | 1.95 | |
| P3 (thrust, %) | -0.1653 | -0.0795 | 0.48 | |
| D1 / D2 (pp, nodal and diagnostic share the reference) | +0.0366 | +0.0721 | 1.97 | |
| D3 (pp) | -0.1446 | -0.0691 | 0.48 | |
| **E1 (tip edge, %)** | **-0.259** | **-2.828** | **10.9** | the edge EB driver (K[3][3] under `Tp`, -0.18 %) does not carry the edge reference: BeamDyn's own tip edge moved -3 % with EI_edge +0.4 % (section 6), i.e. the edge deflection of the twisted blade follows the flap stiffness; the mechanism (principal-axis rotation / 6x6 couplings) is NOT tested here |
| W2 (twist 0.8 R, %) | +3.417 | +1.527 | 0.45 | W2 is also outside the S6 band |
| R3 (rigid thrust, %) | -8.5e-5 | -6.5e-4 | 7.7 | both of the order of the resolution 4.2e-4 |
Hits: F1 (-4.348 against -3.84 %), W1 (+2.661 / +3.352), W3 (+2.572 / +1.490), R1, R2 (inside the resolution). The class prediction for F1 (PASS, margin 0.69 pp, "a coin flip") held: measured +3.76 % (margin 1.24 pp). The one-datum scaling of the 2 -> 0 step by the flap / mass driver is right in sign everywhere and in size only to a factor of 2 for P, D and the W rows; it is not a quantitative predictor of the references.

## 8. Deviations from the pre-set and from the chain (to be read with every table above)

1. **Symmetrisation of K at station 0.50** (parent's ruling, `README_addendum1.md`, own sha256 above). `l5tw_t3_blade.write_blade` refused the raw 0R table (K at eta 0.5 scaled asymmetry 4.81e-06 > `SYM_TOL` 1e-6; same value in T90b's `tables_B`; C max 4.5e-7). By the ruling a station beyond the guard is replaced by (K + K^T) / 2 in `tools/l5tw_t92_chain.py symmetrise_table`, the guard of `l5tw_t3_blade` is untouched and still runs on the symmetrised table; **only station 0.50 was symmetrised** (R; none in C), six off-diagonal pairs changed, largest K[0][1] by 1.99e-4 and K[1][5] by 1.06e-4 relative, no diagonal entry changes (`products/symmetrise_R.json`); the raw table `products/sonata_style0_R.json` is stored beside `..._R_sym.json`; the 0R blade is built from the symmetrised one. **0.50 is the station whose SONATA mesh is not converged** (style-0 EI_edge +1.41 % from mesh 300 to 400, +1.95 % from 400 to 500). The effect of the symmetrisation on any row is NOT measured (no run with the raw 0.50 matrix exists); bounded only by the size of the changed off-diagonal entries (<= 2e-4 of the entry). Test: RED `tests_red_sym.out` (3 failed, the third with the guard's own error on the real R table), GREEN `tests_green_sym.out`.
2. **J2 timed out on `sequana_cpu_dev`** (README section 1 estimated 8-10 min from T84's job and T3's job A; the node ran the runs 4-6 times slower than recorded); the four unfinished runs were re-run unchanged in `sequana_cpu` (11796001, README plan had no such job). Partial outputs kept under `attempt1_timeout_11795987/`; nothing was read from them. The deck of every run is the one `decks.json` recorded.
3. **Control CO not met as written** (section 3): reported, not redefined.
4. The first `products` call wrote the raw R table before the guard fired; it was moved to `attempt1_blade_guard_failure/` and is byte-identical to the second attempt's. `README_head.md` / `README_tail.md` are assembly parts of `README.md` (the worker could not delete them); they are not part of the pre-set, only `README.md` is hashed.
5. Chain items NOT taken from T1-T3 literally: 0.555 is built (parity) but not used by the table; the R directory is `logs/l5_twoway/t92/sonata/R` (T2 used `logs/sonata_style0/t2/base/rN`).
6. `D` table references of style 0 are T3's mixed reference (T84 flexible ladder, adopted-blade rigid ladder), as in the T3 closing table; the 0R references are both new.

## 9. Reading, and what is NOT shown

* [M x S] Resampling the masters to a common parametrisation (the SONATA 0R blade) makes the style-0 flap stiffness equal the thin-wall integral to 0.9-1.0 % (EI_flap 1.0087 of the integral over 0.25-0.65) and the OpenFAST reference stiffer in flap (F1 q0 -3.84 %); against that reference no S5 row changes class at N20 or N30; the two rows that the style-0 table had turned PASS (F1, E1) stay PASS, F1 on the other side of zero and without cancellation. D1-D3 nodal gaps and W gaps grow slightly (D1 -0.494, D3 +1.269 pp; W1 -59.36, W2 -14.35 %) except W3 (+12.27 %, closer); none of these rows approaches its band or resolution.
* Everything is conditional on CO (section 3) and on the symmetrisation at 0.50 (section 8). Nothing here says whether the 0R table, the style-0 table or the deck represents the yaml in EI_edge (T90b: the edge deficit stays, adhesive trim) or GJ; the production twist estimator, the follower direction, the linear-shell limit and any replacement of a table or reference are the user's decisions.
* NOT DONE: no shell run (N20 / N30 as stored), no coupled run; no replicate or mesh study of the 0R build (one build per station, SONATA mesh 400); no `noadh` 0R table; no control ladder beyond the DT 0.01 run (the style-0 q0 values are T3's stored ones); no BeamDyn standalone on the control blade; the 0.20 and 0.03-0.10 changes of section 7 are not diagnosed; the raw-0.50 (unsymmetrised) blade was not run; no flexible / rigid 107-deck, `loose` / `nosweep` / `ua*` references; no Zhou row (T94).

## 10. Tests, files

* Tools: `tools/l5tw_t92_pred.py`, `tools/l5tw_t92_chain.py`; tests `tools/tests/test_l5tw_t92_pred.py` (20), `tools/tests/test_l5tw_t92_chain.py` (21). RED observed first: `tests_red_pred.out` (collection error `No module named 'l5tw_t92_pred'`), `tests_red_pred2.out` (5 failed), `tests_red_pred3.out` (1 failed), `tests_red_chain.out` (collection error), `tests_red_sym.out` (3 failed), `tests_red_hits.out` (2 failed), `tests_red_ctlreads.out` (1 failed); GREEN: `tests_green_pred{1,2,3}.out`, `tests_green_chain1.out`, `tests_green_sym.out`, `tests_green_hits.out`, `tests_green_ctlreads.out`, final `tests_green_final.out`: **41 passed**; PRESERVE (reused tools untouched): `tests_preserve.out` 126 passed (test_sonata_style0_t2 / t3, test_l5tw_t90_blend, test_l5tw_t84_{bd,gate,of}); `ruff check` on the four files: All checks passed (`ruff_final.out`). `scripts/aeroenv.sh python -m pytest -q -p no:cacheprovider tools/tests/test_l5tw_t92_pred.py tools/tests/test_l5tw_t92_chain.py`.
* Scripts: `scripts/slurm/l5_t92_{tables,of,bd}.sbatch` (never edited while pending or running). Products: `products/`, `sonata/{R,C}/`, `control.json`, `decks.json`, `reads.json`, `bd_R.json`, `terms.json`, `tables.{md,json}`, `closing_table.{md,json}`, `pred/`, `gate_c1.json`, manifests, job logs, `log_entry_proposed.md`.
