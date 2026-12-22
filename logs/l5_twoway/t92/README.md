# L5 T92 (S5 S6 S11): the resampled-master `cutoff_style` 0 reference ("style 0R") and every S5 row re-read against it — PRE-SET

Written 2026-12-22 (time stamp in `preset_time.txt`), HEAD `1446ebed`, branch `feat/windio2-support`, BEFORE any SONATA, OpenFAST or BeamDyn number of this task exists.
**This file is the pre-set. It is never edited afterwards**: its sha256 is in `preset_sha256.txt` and is embedded in `scripts/slurm/l5_t92_{tables,of,bd}.sbatch`, which refuse to run if the file does not match; the result goes to `RESULT.md`
and `log_entry_proposed.md`. Nothing is committed or pushed. No table, reference, default, anchor, band, tolerance, registry, store row or the official yaml (sha256 `af51499e...0978`) is replaced: the style-0R reference stands BESIDE
style 2 (stored q0) and style 0 (`logs/sonata_style0/t3`, `logs/l5_twoway/t84`). Specs S5 S6 S11. The shell runs are NOT repeated (N20 run 11790528 and N30 run 11791945 are read as stored).
Tags in `RESULT.md`: **[M]** measured by a job of this task; **[S]** stored measurement of an earlier unit; **[D]** derived by arithmetic; **[G]** guessed (none is used as a result). Mesh named per number: SONATA mesh 400, ONE build per
station, no replicate, no mesh-convergence statement; shell N20 / N30 as stored; nothing is mesh-converged unless shown.

## 0. What was read and seen before this file was written (so that a hit is not read as a prediction)

* Read: the feature document to `## Log` and L185, L200, L207, L208; `odd/tasks/sonata-style0-adoption.md` to `## Log` (T1-T3); `logs/sonata_style0/t3/{RESULT,README,closing_table}`; `logs/l5_twoway/t84/{README,RESULT}.md`; `logs/l5_twoway/t90/{RESULT,RESULT_b}.md`;
  the tools and sbatch scripts of T84 / T2 / T3 / T90b named below.
* T90b [S] (SONATA c067e7a, mesh 400, one build per station, stations 0.25 / 0.40 / 0.50 / 0.60): with the airfoil masters resampled to a common parametrisation the outline t/c returns to `rthick` (1.0035 / 1.0008 / 0.9993 / 1.0012) and
  EI_flap / thin-wall integral to 1.0082 / 1.0101 / 1.0059 / 1.0073 (stored style 0: 0.992 / 0.913 / 0.884 / 0.884); measured B / A (resampled over stored style 0) of EI_flap 1.0160 / 1.1062 / 1.1378 / 1.1389, EI_edge 1.0030 / 1.0066 / 1.0058 / 1.0050.
  Those four stations are the INPUT of the exponent law of section 3 (their "prediction" below is in-sample); the other five stations of the band are out of sample.
* The style-0 references [S]: F1 q0 14.1509 m, E1 -1.47604 m, W1 / W2 / W3 -0.939519 / -2.51415 / -3.79341 deg, P1 15.2624 MW, D1 -3.91418 %, D3 -12.3596 % (T3 `reads.json`); style 2 [S]: `dt_refs5.json`. The closing-table classes of style 2 and style 0 at N20 are in
  `pred/pred.md` section 6 (stored numbers, no new measurement).
* Arithmetic on stored products was done BEFORE this file (`tools/l5tw_t92_pred.py predict`, tests `tools/tests/test_l5tw_t92_pred.py` RED -> GREEN, `tests_red_pred*.out`, `tests_green_pred*.out`): its outputs `pred/pred.json`, `pred/pred.md`,
  `pred/table_0R_predicted.json` are quoted in section 3 and are the predictions. No SONATA / OpenFAST / BeamDyn run exists for this task.
* The three jobs of the user's own queue seen pending in `sequana_cpu` at the time of writing (11794530, 11794533, 11794552) are not this task's.

## 1. The chain, step by step (T1-T3 of `odd/tasks/sonata-style0-adoption.md`; ONLY the airfoil-master resampling differs)

| step | what | tool and settings (taken from) | where the settings come from |
|---|---|---|---|
| 1 | SONATA stations of the resampled yaml, "R" | `tools/l7n_sonata.py <yaml_R> logs/l5_twoway/t92/sonata/R <27 etas> 400 base --cutoff-style 0` in the `sonata` conda env (SONATA c067e7a, ANBA4 9204862, mesh 400, `base` = SONATA's own TE adhesive, `cutoff_style` 0, deck frame and twist rotation of `beam_struct_eval`) | T84 `l5_t84_tables.sbatch`, T2 `sonata_style0_t2_rep.sbatch` (base part), T1 driver; stamp / read-back of the driver |
| 1b | the same on the OFFICIAL yaml, "C" (the control) | identical command, directory `.../sonata/C`, yaml `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml` | the same |
| 2 | stations | the 26 deck stations 0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0 + 0.555 (T84's 27, kept for parity) | `tools/sonata_style0_t2.py BASE_ETAS` |
| 3 | station 0.55 | built DIRECTLY (style 0 builds it; style 2 failed there and T3 interpolated 0.50 / 0.555: a consequence of the style, T2 Q4). The table builder interpolates only a deck station SONATA did not build and flags it in the table notes; if R fails at 0.55 that is reported and the interpolation is then the flagged exception | T84 RESULT, T2 README section 3 |
| 4 | table and BeamDyn blade file | `tools/l5tw_t92_chain.py products`: `l5tw_t84_gate.build_table` (the T3 / T71 loader) then `l5tw_t3_blade.write_blade` (deck header and key points, only K and M change); on T2's replicate 1 it reproduces T2's adopted blade byte for byte (test) | T84 step 3 setup (gate G-C0), T2 `build_products` |
| 5 | OpenFAST decks | `l5tw_t84_of.copy_deck`: the five input files of the q0 decks `$SCRATCH/l5_twoway/t44/ref_dt{010,005,0025,00125}/{flex,rigid}` with ONLY `IEA-15-240-RWT_BeamDyn_blade.dat` replaced; flexible = the 0R blade, rigid = the 0R blade with every 6x6 stiffness x1e3, mass unchanged (`D.scale_bd_stiffness`; the construction on the old blade reproduces the stored rigid blade file, G-R0); `common` linked to q0's | T84 `cmd_decks`, T3 `case_plan` / `rigid_blade_text` |
| 6 | OpenFAST runs | `$SCRATCH/conda-envs/openfast/bin/openfast run.fst`, one serial process per run, `OMP_NUM_THREADS=1`; nine runs: flexible and rigid ladders at DT 0.01 / 0.005 / 0.0025 / 0.00125 (60 s) and the control run (DT 0.01 flexible on the control blade "C") | T84 `l5_t84_of.sbatch`, T3 `sonata_style0_t3_of.sbatch` |
| 7 | means window and q0 | `l5tw_t84_of.read_runs` -> `l5tw_t44_steady_twin.ref_reads`: means over the LAST WHOLE REVOLUTION of the 60 s run (t in (60 - 7.9365, 60] s; 794 samples at DT 0.01), tip flap / edge (`B1TipTDxr` / `B1TipTDyr`), thrust / torque / power (`RtAeroFxh` / `RtAeroMxh` / `RtAeroPwr`), twist `B1N###_RDzr` at 0.6 / 0.8 / 0.95 R; q0 = Richardson `q0_last` of the four DTs (`richardson_pairs`); the D rows per DT from the flexible and rigid reads, then Richardson | `l5tw_t84_of.q0_table` (T44 / T47 machinery, imported) |
| 8 | BeamDyn standalone on the 0R blade | `tools/l5tw_t84_bd.py run --blade <0R blade>`: T68 chain, field t64 (run 11790528 mean loads), 7.56 rpm, root coned 4 deg, q0's discretisation; BDlin and BDnl; the F1 / E1 terms against each of the three references (`l5tw_t92_chain.terms_for` = `l5tw_t84_bd.terms` with the reference replaced; on T84's stored `bd_style0.json` it reproduces T84's stored terms, test) | T84 `l5_t84_bd.sbatch` |
| 9 | rows | `l5tw_t92_chain.closing`: the production rows of the stored N20 run 11790528 (`coupled.json`) and N30 run 11791945 (`mesh_table.json`, paired by (id, definition), N20 identical to `coupled.json` to 1e-12) against the three references; the shell is NOT re-run | T3 `closing_rows` machinery, T69 `mesh_table.json` |

Yaml R = `$SCRATCH/l5_twoway/t90/IEA-15-240-RWT_resampled.yaml` (T90b `derive_yaml`: every `airfoils[*].coordinates` resampled to 201 points, LE at index 100, cosine distribution; every other key identical), sha256
`5f92514aea2abb45d115bdb648678576f64f29ff08ea6a43551654499fd9324d`, checked before the decks and after the jobs. The derived yaml is reused, not re-derived.
Jobs (`--ntasks=N` only; a job script is never edited while its job is pending or running; `TMPDIR=$SCRATCH/tmp/t92/job-<id>`; one job submitted at a time if `AssocMaxSubmitJobLimit` refuses):

| job | script | partition | tasks | content | recorded cost of the originals |
|---|---|---|---|---|---|
| J1 | `scripts/slurm/l5_t92_tables.sbatch` | `sequana_cpu_dev` | 1, `--time=00:19:00` | SONATA R then C, 27 stations each, sequential | T84 tables 4 min 44 s (27 stations); T90b 4 min 23 s (4 stations x 3 outlines + 2 tables) |
| J2 | `scripts/slurm/l5_t92_of.sbatch` group A | `sequana_cpu_dev` | 7, `--time=00:19:00` | flexible and rigid DT 0.01 / 0.005 / 0.0025 and the control run | T84 job 11794318 (3 flexible runs) 8 min 56 s; T3 rigid 0.0025 run 10 min 08 s |
| J3 | `scripts/slurm/l5_t92_of.sbatch` group B | `sequana_cpu` | 2, `--time=01:30:00` | flexible and rigid DT 0.00125 | T84 11794250 16 min 09 s; T3 11794929 18 min 44 s |
| J4 | `scripts/slurm/l5_t92_bd.sbatch` | `sequana_cpu_dev` | 4, `--time=00:19:00` | BeamDyn standalone on the 0R blade | T84 `bd_run_style0.out` (seconds per case) |

J2-J4 are submitted only after J1 and the table-level control have passed. Why the rigid ladder is run although T3 measured the style-0 mass effect on it as nil (+0.0001 %): the rigid deck reads the blade file (its mass), so the stored rigid runs do not stand by
construction (T3 section 0); it costs CPU, not wall (J3 runs both DT 0.00125 runs in parallel).

## 2. Controls (the comparison style 0R vs style 0 is VOID unless these hold)

* **CT (table level, always run).** C (chain on the official yaml, no resampling) against T84's stored style-0 station files (27) and against T2's replicate 1 (27) by `sonata_style0_t2.compare_dirs` (metric `max|a - b| / max|ref|` of K and of M, two-class rule of T2:
  `reproducible` <= 1e-9, `scattered-accepted` <= 1e-3, `finding` above; T2 measured the adopted table against T84's at eta 0.1 only, K 9.3e-6, and the largest replicate spread 8.1e-5). **MET iff no station is a `finding`** (and the stations beyond 1e-9 are listed; expected: eta 0.1).
  C's blade file is compared byte for byte with T2's adopted blade and T84's. A `finding` voids the comparison; nothing is read as an effect of the resampling and J2-J4 are NOT submitted.
* **CR (R against T90b's build).** R at 0.25 / 0.40 / 0.50 / 0.60 against T90b's station files (same yaml, same driver): expected `reproducible` (T90b C2 reproduced the stored S0 bitwise at these stations). A departure is reported, not a gate.
* **CO (OpenFAST run level, one run).** The DT 0.01 flexible run on C's blade against T84's stored DT 0.01 flexible run (`$SCRATCH/l5_twoway/t84/style0/ref_dt010/flex`): every numeric read within **1e-4 relative** (the blade difference of T3's X1 changed the reads by <= 8e-7; the effect sought here is of order 1e-2). This is the OpenFAST-level control: the
  chain WITHOUT resampling reproduces the stored style-0 q0 run at DT 0.01. **What is NOT repeated**: the other three DT of the control ladder and the control rigid ladder (cost 16-22 min of `sequana_cpu`); the style-0 q0 values are taken from the stored `logs/sonata_style0/t3/reads.json`
  (a table-level control plus one run-level control plus the stored q0, as the task allows), and reader control CRD: this code reading T84's stored flexible ladder reproduces T3's stored per-DT reads to 1e-9.
* Gates of the existing machinery re-evaluated at read time: `l5tw_t84_of gate-c1` (reader on the stored OLD ladders reproduces `dt_refs5.json`, 1e-9); G-R0 (rigid construction on the old blade = the stored rigid blade file); the read-back of both station directories (`cutoff_style` 0, variant `base`, mesh 400, yaml sha256 as stamped, 27 stations `ok`); every run `OpenFAST terminated normally` and
  `n_samples` of the window equal to the stored run's of the same DT; the yaml sha256 (official unchanged; derived as recorded) and the manifest of every stored product read (`tools/l5tw_t92_chain.py manifest`) identical before and after.
* BeamDyn: load identity G-A3 printed by the T68 chain (resultant 1e-9, root moment 5e-3).

## 3. PREDICTIONS (written before any number; method and numbers from `tools/l5tw_t92_pred.py`, stored inputs only)

Method. (i) For every deck station the thickness ratio `tc_B / tc_A` of SONATA's blend of the two neighbouring masters (`l5tw_t90_blend.index_blend`, the numpy statement of SONATA's index blend) on the resampled masters against the original ones. (ii) `B / A = (tc_B / tc_A)^p` per
diagonal entry (EA = K[2][2], EI_edge K[3][3], EI_flap K[4][4], GJ K[5][5], mass M[0][0]), `p` fitted through the origin in logarithms on the four T90b stations, applied to the style-0 table INSIDE 0.25-0.65 only (outside the band the table is left as style 0: the prediction
for the circle-airfoil blend at 0.03-0.10, where the ratio is 0.98-0.997, is not made). (iii) Euler-Bernoulli tip ratios of the predicted table against the style-0 table and of style 0 against style 2, under the production strip loads of the N20 field t64 (`l5tw_t79_eb.tip_deflection`, recipe of `odd/tasks/l5-causal-study.md` J), flap = K[4][4] under `Np`, edge = K[3][3] under `Tp`; mass = the band mean of the mass ratio. (iv) A row's reference change from style 0 to 0R =
the change MEASURED from style 2 to style 0 (stored q0 tables) times the driver ratio (EB flap ratio for P, F, W, D rows; EB edge ratio for E1; mass ratio for rigid rows), "calibrated on the 2 -> 0 step". The calibration is a one-datum scaling and is crude for W1-W3 and D3 (bend-twist coupling, nonlinear terms); that is stated now.
Skill of the EB driver on the calibration step, from the numbers below: EB flap style 2 -> 0 = -5.94 % against the measured q0 tip flap -5.66 %; EB edge -3.94 % against the measured -5.40 %. For F1 the predicted class has a margin of 0.69 pp to the 5 % line, i.e. the same size as the skill error: **the F1 class is a coin flip and is predicted PASS**.
Tolerances of the table predictions (pre-set, T90b's): B / A per station within 3 pp (EI_flap, GJ), 1 pp (EI_edge), 0.5 pp (EA), 0.7 pp (mass). Hit rule for a row's predicted reference change (`P.hit`): same sign and the measured change within 50 % of the predicted size, or both inside the resolution (twice the stored Richardson uncertainty of the style-0 row, unit of the row).


### 1 thickness ratio tc_B / tc_A of the blend at every deck station

| eta | tc_B / tc_A |
|---|---|
| 0.000 | 0.99997 |
| 0.010 | 0.99997 |
| 0.020 | 0.99997 |
| 0.030 | 0.99666 |
| 0.040 | 0.99348 |
| 0.050 | 0.99054 |
| 0.075 | 0.98472 |
| 0.100 | 0.98202 |
| 0.150 | 0.99987 |
| 0.200 | 1.00005 |
| 0.250 | 1.00692 |
| 0.300 | 1.04565 |
| 0.350 | 1.03690 |
| 0.400 | 1.04557 |
| 0.450 | 1.01476 |
| 0.500 | 1.05568 |
| 0.550 | 1.02923 |
| 0.600 | 1.05709 |
| 0.650 | 1.00015 |
| 0.700 | 1.00008 |
| 0.750 | 1.00003 |
| 0.800 | 1.00058 |
| 0.850 | 1.00058 |
| 0.900 | 1.00058 |
| 0.950 | 1.00058 |
| 1.000 | 1.00058 |

### 2 exponent law B / A = (tc_B / tc_A)^p fitted on the four T90b stations (0.25 / 0.40 / 0.50 / 0.60)

| quantity | p | measured B/A (T90b) | in-sample residual (pp) |
|---|---|---|---|
| EA | 0.136 | 1.0030, 1.0080, 1.0077, 1.0054 | -0.21, -0.19, -0.04, +0.22 |
| EI_edge | 0.113 | 1.0030, 1.0066, 1.0058, 1.0050 | -0.22, -0.16, +0.03, +0.12 |
| EI_flap | 2.337 | 1.0160, 1.1062, 1.1378, 1.1389 | +0.03, +0.36, -0.27, -0.03 |
| GJ | 1.579 | 1.0143, 1.0702, 1.0924, 1.0904 | -0.34, +0.27, -0.30, +0.12 |
| mass | 0.175 | 1.0034, 1.0103, 1.0101, 1.0069 | -0.22, -0.24, -0.06, +0.28 |

### 3 predicted B / A in the band 0.25-0.65 (the five stations 0.30 / 0.35 / 0.45 / 0.55 / 0.65 are out of sample) and the band mean

| quantity | 0.250 | 0.300 | 0.350 | 0.400 | 0.450 | 0.500 | 0.550 | 0.600 | 0.650 | band mean |
|---|---|---|---|---|---|---|---|---|---|---|
| EA | 1.0009 | 1.0061 | 1.0049 | 1.0061 | 1.0020 | 1.0074 | 1.0039 | 1.0076 | 1.0000 | 1.0043 |
| EI_edge | 1.0008 | 1.0051 | 1.0041 | 1.0050 | 1.0017 | 1.0061 | 1.0033 | 1.0063 | 1.0000 | 1.0036 |
| EI_flap | 1.0163 | 1.1100 | 1.0884 | 1.1098 | 1.0348 | 1.1350 | 1.0697 | 1.1386 | 1.0004 | 1.0781 |
| GJ | 1.0110 | 1.0730 | 1.0589 | 1.0729 | 1.0234 | 1.0893 | 1.0465 | 1.0916 | 1.0002 | 1.0519 |
| mass | 1.0012 | 1.0078 | 1.0064 | 1.0078 | 1.0026 | 1.0095 | 1.0051 | 1.0098 | 1.0000 | 1.0056 |

### 4 Euler-Bernoulli drivers (production strip loads, N20 field t64) and the calibration

| driver | value |
|---|---|
| flap_2to0 | -0.05939 |
| flap_0to0R | -0.04566 |
| edge_2to0 | -0.03935 |
| edge_0to0R | -0.00189 |
| mass_2to0 | +0.05532 |
| mass_0to0R | +0.00558 |

### 5 predicted references (change from style 0 to 0R = the measured style 2 -> style 0 change scaled by the driver ratio)

| key | unit | calibration step 2 -> 0 | predicted change 0 -> 0R | q0 style 0 | q0 0R predicted | resolution |
|---|---|---|---|---|---|---|
| power_MW/flex | % | +0.0497 | +0.0382 | 15.2624 | 15.2682 | 0.00129 |
| power_MW/rigid | % | +0.0001 | +0.0000 | 15.8842 | 15.8842 | 0.00285 |
| thrust_MN/flex | % | -0.2151 | -0.1653 | 2.17676 | 2.17316 | 0.0015 |
| thrust_MN/rigid | % | -0.0008 | -0.0001 | 2.48375 | 2.48375 | 0.000424 |
| torque_MNm/flex | % | +0.0497 | +0.0382 | 19.2784 | 19.2858 | 0.00129 |
| torque_MNm/rigid | % | +0.0001 | +0.0000 | 20.0639 | 20.0639 | 0.00286 |
| tip_flap_m/flex | % | -5.6557 | -4.3480 | 14.1509 | 13.5356 | 0.011 |
| tip_flap_m/rigid | % | -5.5770 | -0.5622 | 0.0199004 | 0.0197886 | 0.000105 |
| tip_edge_m/flex | % | -5.3950 | -0.2592 | -1.47604 | -1.47222 | 0.0119 |
| tip_edge_m/rigid | % | -5.9734 | -0.6022 | -0.00169407 | -0.00168387 | 0.022 |
| twist_0.6/flex | % | +3.4607 | +2.6605 | -0.939519 | -0.964515 | 0.0777 |
| twist_0.8/flex | % | +4.4453 | +3.4175 | -2.51415 | -2.60007 | 0.0266 |
| twist_0.95/flex | % | +3.3457 | +2.5721 | -3.79341 | -3.89098 | 0.0395 |
| tip_rot_deg/flex | % | +3.3121 | +2.5463 | -4.1258 | -4.23085 | 0.0194 |
| delta_power | pp | +0.0476 | +0.0366 | -3.91418 | -3.87755 | 0.00266 |
| delta_thrust | pp | -0.1881 | -0.1446 | -12.3596 | -12.5042 | 0.00128 |
| delta_torque | pp | +0.0476 | +0.0366 | -3.91418 | -3.87755 | 0.00265 |

### 5b band means of the diagonal ratios (T84's `report`): predicted 0R vs style 0 / style 2, and the stored style 0 vs style 2; vs the deck and vs the T79 thin-wall integral

| report | band | reference | EA | EI_edge | EI_flap | GJ |
|---|---|---|---|---|---|---|
| pred_vs_style0 | 0.25_0.65 | table | 1.0043 | 1.0036 | 1.0781 | 1.0519 |
| pred_vs_style0 | 0.25_0.65 | deck | 1.0744 | 0.9357 | 1.0832 | 0.9996 |
| pred_vs_style0 | 0.25_0.65 | thin-wall integral | 0.9990 | 0.9315 | 1.0116 | 1.0190 |
| pred_vs_style0 | 0.20_0.85 | table | 1.0028 | 1.0023 | 1.0502 | 1.0333 |
| pred_vs_style0 | 0.20_0.85 | deck | 1.0618 | 0.9211 | 1.0680 | 0.9947 |
| pred_vs_style0 | 0.20_0.85 | thin-wall integral | 1.0007 | 0.9536 | 1.0190 | 1.0741 |
| pred_vs_style2 | 0.25_0.65 | table | 1.0894 | 1.0581 | 1.1660 | 1.0669 |
| pred_vs_style2 | 0.25_0.65 | deck | 1.0744 | 0.9357 | 1.0832 | 0.9996 |
| pred_vs_style2 | 0.25_0.65 | thin-wall integral | 0.9990 | 0.9315 | 1.0116 | 1.0190 |
| pred_vs_style2 | 0.20_0.85 | table | 1.0736 | 1.0562 | 1.1205 | 1.0474 |
| pred_vs_style2 | 0.20_0.85 | deck | 1.0618 | 0.9211 | 1.0680 | 0.9947 |
| pred_vs_style2 | 0.20_0.85 | thin-wall integral | 1.0007 | 0.9536 | 1.0190 | 1.0741 |
| style0_vs_style2 | 0.25_0.65 | table | 1.0847 | 1.0543 | 1.0814 | 1.0143 |
| style0_vs_style2 | 0.25_0.65 | deck | 1.0698 | 0.9323 | 1.0065 | 0.9512 |
| style0_vs_style2 | 0.25_0.65 | thin-wall integral | 0.9947 | 0.9282 | 0.9401 | 0.9698 |
| style0_vs_style2 | 0.20_0.85 | table | 1.0706 | 1.0537 | 1.0661 | 1.0136 |
| style0_vs_style2 | 0.20_0.85 | deck | 1.0588 | 0.9189 | 1.0188 | 0.9635 |
| style0_vs_style2 | 0.20_0.85 | thin-wall integral | 0.9979 | 0.9514 | 0.9730 | 1.0425 |

### 6 predicted rows (production run, class under the reading rule)

| id | definition | S6 N20 vs N30 | style 2: rel N20 / N30 (%): class | style 0: rel N20 / N30: class | 0R predicted: rel N20 / N30: class |
|---|---|---|---|---|---|
| P1 | T64 table de | inside | -0.13 / -0.15: PASS / mesh-stable | -0.18 / -0.20: PASS / mesh-stable | -0.22 / -0.23: PASS / mesh-stable (gap N20 -0.03338) |
| P2 | T64 table de | inside | -0.13 / -0.15: PASS / mesh-stable | -0.18 / -0.20: PASS / mesh-stable | -0.22 / -0.23: PASS / mesh-stable (gap N20 -0.04216) |
| P3 | T64 table de | inside | +1.91 / +1.87: PASS / mesh-stable | +2.13 / +2.09: PASS / mesh-stable | +2.30 / +2.26: PASS / mesh-stable (gap N20 +0.05005) |
| D1 | nodal at X+U | inside | +9.45 / +9.77: resolved- / mesh-stable | +10.78 / +11.10: resolved- / mesh-stable | +11.83 / +12.15: resolved- / mesh-stable (gap N20 -0.4587) |
| D1 | CCBlade inte | inside | -4.99 / -4.64: not resolved / mesh-stable | -3.83 / -3.48: not resolved / mesh-stable | -2.93 / -2.56: not resolved / mesh-stable (gap N20 +0.1135) |
| D2 | nodal at X+U | inside | +9.43 / +9.75: resolved- / mesh-stable | +10.76 / +11.08: resolved- / mesh-stable | +11.81 / +12.13: resolved- / mesh-stable (gap N20 -0.458) |
| D2 | CCBlade inte | inside | -4.99 / -4.64: not resolved / mesh-stable | -3.83 / -3.48: not resolved / mesh-stable | -2.93 / -2.56: not resolved / mesh-stable (gap N20 +0.1135) |
| D3 | nodal at X+U | inside | -8.31 / -7.96: resolved+ / mesh-stable | -9.71 / -9.37: resolved+ / mesh-stable | -10.75 / -10.41: resolved+ / mesh-stable (gap N20 +1.345) |
| D3 | CCBlade inte | inside | -12.28 / -11.98: resolved+ / mesh-stable | -13.61 / -13.32: resolved+ / mesh-stable | -14.61 / -14.32: resolved+ / mesh-stable (gap N20 +1.827) |
| F1 | T64 table de | inside | -5.86 / -6.20: RED- / mesh-stable | -0.22 / -0.58: PASS / mesh-stable | +4.31 / +3.94: PASS / mesh-stable (gap N20 +0.5839) |
| E1 | T64 table de | inside | -8.64 / -8.66: RED- / mesh-stable | -3.43 / -3.45: PASS / mesh-stable | -3.17 / -3.20: PASS / mesh-stable (gap N20 +0.04674) |
| W1 | T64 table de | inside | -56.54 / -56.38: diag RED- / mesh-stable | -58.00 / -57.84: diag RED- / mesh-stable | -59.08 / -58.93: diag RED- / mesh-stable (gap N20 +0.5699) |
| W2 | T64 table de | OUTSIDE | -9.18 / -14.04: diag RED- / mesh-open (S6 outside) | -13.04 / -17.70: diag RED- / mesh-open (S6 outside) | -15.92 / -20.42: diag RED- / mesh-open (S6 outside) (gap N20 +0.4138) |
| W3 | T64 table de | inside | +17.76 / +17.41: RED+ / mesh-stable | +13.95 / +13.61: RED+ / mesh-stable | +11.09 / +10.76: RED+ / mesh-stable (gap N20 -0.4315) |
| R1 | T64 table de | inside | -0.34 / -0.34: PASS / mesh-stable | -0.34 / -0.34: PASS / mesh-stable | -0.34 / -0.34: PASS / mesh-stable (gap N20 -0.05351) |
| R2 | T64 table de | inside | -0.34 / -0.34: PASS / mesh-stable | -0.34 / -0.34: PASS / mesh-stable | -0.34 / -0.34: PASS / mesh-stable (gap N20 -0.06759) |
| R3 | T64 table de | inside | +0.21 / +0.21: PASS / mesh-stable | +0.21 / +0.21: PASS / mesh-stable | +0.21 / +0.21: PASS / mesh-stable (gap N20 +0.005217) |

## 4. Reading rule per row (fixed now; `tools/l5tw_t92_pred.row_class`, the same function reads predicted and measured rows; the S5 band, the S6 band and the 0.2 pp resolution are not touched)

| rows | rule | class |
|---|---|---|
| P1-P3 (flexible power, torque, thrust), R1-R3 (rigid), F1 (tip flap), E1 (tip edge), W3 (tip twist = the 0.95 R production-estimator row, L137) | relative difference `100 (ours / ref - 1)`, band 5 % (S5), unchanged | `PASS` or `RED+` / `RED-` (sign of the relative difference) |
| D1-D3 nodal (flexible minus rigid, % of rigid; user decisions L169 / L176 / L185 (1)) | attribution, not a band: the gap `ours - ref` in pp, resolved above 0.2 pp; the CCBlade-integral rows are diagnostics read by the same rule | `resolved+` / `resolved-` / `not resolved` |
| W1, W2 (twist 0.6 / 0.8 R) | not S5-judged rows: the colour of the 5 % band is printed as a diagnostic | `diag PASS` / `diag RED+` / `diag RED-` |
| every row | S6 mesh band as STORED in `mesh_table.json` (`|q(N20) - q(N30)| <= 1 %` for quantities, `<= 0.2 pp` for deltas; a property of OUR runs, the same for every reference column); the class is read at N20 AND at N30 | label `<class> / mesh-stable` (same class at both meshes and the S6 band holds) or `<class> / mesh-open (...)` (S6 outside, or the class differs at N30) |

* A row MOVED when its N20 class against 0R differs from its class against style 0. A row that turns RED (or leaves PASS) against the corrected reference is the deliverable and is reported as such; nothing is tuned and no band, reference or yaml is changed to avoid it.
* Mesh statement: nothing in the table is mesh-converged; N20 and N30 are two points of the shell field as stored (W2 is already outside the S6 band); SONATA is one build per station at mesh 400; the declared uncertainty of the style-0 reference is carried by reference (EI_edge not mesh-converged at eta 0.45-0.50, +1.41 % from mesh 300 to 400 and
  +1.95 % from 400 to 500; eta 0.1 scatter K 1.26e-5; mass mesh excess within 0.5 % at 22 of 26 stations, +1.65 % at 0.10, +1.21 % at 0.20; `noadh` unscreened) and it applies equally to 0R.
* Predicted against measured: class hit/miss at N20 per row (`P.row_class`), change hit/miss per row (`P.hit`), table B / A hit/miss per quantity and station (tolerances of section 3), band means reported with their difference; every miss is listed in `RESULT.md`.
* Table side (RESULT): the style-0R table against style 0, style 2, the deck and the T79 thin-wall integral at the four T90b stations and as band means (0.25-0.65 and 0.20-0.85), by the functions of `tools/l5tw_t84_gate.report` (the same that built T84's table), plus the mass gate (S-1 mean |rel| over 0.20-0.85 against the yaml mass, 5 %): reported, no new gate and no new clause.
* F1 / E1 linear / nonlinear split: `BD` terms of step 8, lin = shell - BDlin, nl = BDlin - BDnl, clo = BDnl - q0 on each of the three references, with T84's stored split on T84's blade beside. If the 0R F1 linear term moves toward zero while the nonlinear term stays, the F1 reading changes class by the same rule; no pre-set band for the terms is introduced (T84's +-2 % / +-4 % lines are not re-applied).
* Rows read from the stored products only; the stored `ours` of run 11790528 is the one T3 used (G: `ours_rows` raises if `mesh_table.json`'s N20 differs from `coupled.json`).

## 5. Stop rules and what is NOT done (stated now)

* Any failed gate or control ends that step with its blocker and exact output; a station SONATA cannot build is reported, not retried with other settings; a run that does not terminate normally is reported and nothing is read from it; no gate is relaxed after the numbers are seen; `status: partial` rather than a repaired result.
* If CT is VOID, J2-J4 are not submitted and `RESULT.md` records that the comparison cannot be made.
* NOT done: no shell run (the N20 / N30 fields are as stored); no coupled run; no mesh-convergence or replicate of the 0R build (one build per station, mesh 400); no `noadh` variant, SONATA mesh 300 / 500, `loose` / `nosweep` / `ua*` references or the 107 `fc143a7d` decks; no BeamDyn standalone on the control blade (T84's stored one stands for it); no
  re-derivation of q0 for style 0 (taken from T3's stored reads); whether any table, reference or yaml is replaced by 0R, the production twist estimator, the follower direction and what is accepted as the linear-shell limit are the user's.
* Reusable code: `tools/l5tw_t92_pred.py`, `tools/l5tw_t92_chain.py`, tests `tools/tests/test_l5tw_t92_{pred,chain}.py` (RED observed before the implementation: `tests_red_pred.out`, `tests_red_pred2.out`, `tests_red_pred3.out`, `tests_red_chain.out`).
