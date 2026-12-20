# L5 T84 RESULT: is the SONATA spar-cap area / `cutoff_style` the cause of the linear flap term of row F1?

Written 2026-12-20 after step 3(b). `README.md` of this directory (pre-set sections 0-8; sha256 before the results addendum was appended: `ec8cd550891d48a463a8d697b47ee933b36fc8d0ff60f441a1bae400a7cae1e5`) is not edited; only an addendum is appended.
Tree HEAD `c9b97f12` (the tools / scripts of this unit are untracked). Nothing is committed or pushed. No table, deck, anchor or reference of L3 or of the S5 closing table is replaced by this unit; no band or rule was changed to obtain a reading.
Steps 1, 2 and 3(a) were computed in the previous session (products listed per number below); this session re-ran the five tool test files, step 3(b), and only READ the stored products of steps 1-3(a) to write this file (`result_numbers.py` does the arithmetic of section 4 from stored json).

## 0. Gates (every one, pass / fail)

| gate | what | result | file |
|---|---|---|---|
| tools tests | `scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t84_*.py -q` | **PASS**, 47 passed in 28.5 s (bd 13, cap 16, gate 10, of 5, sonata 3), exit 0 | `tests_all_step1.out` |
| G-E1 | SONATA restored (c067e7a, ANBA4 9204862); `test_beam_0.py` | **PASS**, 1 passed | `gate_E1_pytest.out` |
| G-E2 | control style 2 reproduces L19's CarbonUD at 0.50 / 0.80 within 0.5 % | **PASS**: 0.14643 / 0.05709 m2 vs 0.1464 / 0.0571 | `sonata_areas_style2.json` |
| G-A area part | style 0 CarbonUD within 1 % of the yaml A_off at the 5 stations | **PASS**: -0.01 / +0.09 / -0.20 / -0.27 / -0.44 % (table in 1) | `sonata_areas_style0.json`, `cap_yaml.json` |
| G-A mass part, L3 mean rule | mean abs rel error of SONATA M11 against the yaml mass, eta 0.20-0.85, band 5 % | **PASS**: 2.48 % (14 stations) | `step2_report.json` `mass_gate` |
| G-A mass part, per-station clause | "no station beyond 5 %" | **FAIL**: eta 0.55 +5.76 % (0.76 pp over). **Declared post-hoc item**: this clause was the worker's addition to the gate set of the handoff; the parent ruled it after seeing the number (README section 8); the old table fails it too (-6.5 % at 0.30, mean 2.91 %); step 3 therefore ran. Reported as failed, not as passed | `step2_report.json` `mass_gate`, `mass_gate_old` |
| G-C0 | the builder on the OLD table reproduces the T3 blade byte for byte | **PASS** (sha256 7fd81ce3..., recorded in README section 8; not re-run this session) | `README.md` 8 |
| G-B1 | the T84 BeamDyn tool on the OLD blade reproduces `bd_t64.json` of T68 | **PASS**, max rel 0.0 (limit 1e-6) | `terms_old/terms.md` last line, `bd_old.json` |
| G-B2 (printed by the tool as G-A3) | load identity | **PASS**: t64 force 8.9e-15, moment 4.4e-15 (limits 1e-9, 5e-3) | `bd_run_style0.out` |
| G-C2 | OpenFAST decks: only the blade file differs from q0's in all four DT decks | **PASS** (`tools/l5tw_t84_of.py decks`) | `of_decks.out` |
| G-C1 | the reader on the STORED OLD flex + rigid runs reproduces `dt_refs5.json` `q0_last` | **PASS**: max abs diff 0.0, 17 rows, limit 1e-9 (run BEFORE the corrected numbers were read) | `gate_c1.json`, `gate_c1.out` |
| OpenFAST runs | four DT, all `OpenFAST terminated normally` | **PASS** (jobs in section 5) | `job-t84_of_{a,b}-*.out` |

## 1. Steps 1-2: the fact and the corrected table (mesh 400 for every SONATA mesh; yaml `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml`, sha256 af51499e...)

CarbonUD area (both caps), m2. yaml = A_off of step 1 (`cap_yaml.json`); SONATA by cell sum per MatID (`sonata_areas_style{2,0}.json`, job 11793510):

| eta | yaml A_off | SONATA style 2 (default, the L5 reference) | | SONATA style 0 | |
|---|---|---|---|---|---|
| 0.25 | 0.15114 | 0.13872 | -8.22 % | 0.15112 | -0.01 % |
| 0.40 | 0.17400 | 0.15769 | -9.38 % | 0.17416 | +0.09 % |
| 0.50 | 0.16093 | 0.14643 | -9.01 % | 0.16060 | -0.20 % |
| 0.60 | 0.14498 | 0.13301 | -8.26 % | 0.14458 | -0.27 % |
| 0.80 | 0.05929 | 0.05709 | -3.71 % | 0.05903 | -0.44 % |

Cause (README 7, source of the pinned SONATA read): the layer-end construction `cutoff_style` (default 2, round, `cutoff_depth = 1.2 t`) of `Blade(...)`; `tools/l7n_sonata.py:48-49` never passes it, so every L3 / L5 SONATA table was built with style 2. A parameter of the call our driver makes, not an edit of SONATA: route R1. Style 0 (step) was run; no sweep of styles.
Corrected table (27 stations, station 0.55 built directly, job 11793515, `sonata_style0_table.json`), diagonal ratios (`step2_report.json`; means over eta 0.25-0.65 / 0.20-0.85):

| ratio | EA | EI_edge | EI_flap | GJ |
|---|---|---|---|---|
| new / old SONATA, 0.25-0.65 | 1.085 | 1.054 | 1.081 | 1.014 |
| new / old SONATA, 0.20-0.85 | 1.071 | 1.054 | 1.066 | 1.014 |
| new / T79 thin-wall integral, 0.25-0.65 | 0.995 | 0.928 | 0.940 | 0.970 |
| new / T79 thin-wall integral, 0.20-0.85 | 0.998 | 0.951 | 0.973 | 1.043 |


## 2. Step 3(a): same-load terms, BeamDyn standalone (field `t64` = `logs/l5_twoway/t64/long/means.npz`, run 11790528, **mesh N20**, 7.56 rpm, root coned 4 deg, q0 discretisation V0; shell twin = the stored profiles, not re-run). Files `terms_{old,style0}/terms.{md,json}`, `bd_{old,style0}.json`. Ruler: metres / OLD q0 (F1 14.9990 m, E1 -1.5602 m)

| row | blade | shell [m] | BDlin | BDnl | lin = shell-BDlin | % q0 old | nl = BDlin-BDnl | % q0 old |
|---|---|---|---|---|---|---|---|---|
| F1 flap | old (T68) | +14.1194 | +15.2532 | +14.9218 | -1.1338 | **-7.56** | +0.3314 | +2.21 |
| F1 flap | style 0 | +14.1194 | +14.4540 | +14.1737 | -0.3346 | **-2.23** | +0.2803 | +1.87 |
| E1 edge | old (T68) | -1.4255 | -1.4913 | -1.5289 | +0.0658 | -4.22 | +0.0376 | -2.41 |
| E1 edge | style 0 | -1.4255 | -1.4092 | -1.4525 | -0.0162 | +1.04 | +0.0432 | -2.77 |

Other rulers: F1 linear in % of the corrected BDlin: -2.31. W1-W3 (reported, no pre-set line; `terms_style0/terms.md`): linear term of `RDzr` at 0.6 / 0.8 / 0.95 R changes +0.223 -> +0.263, -0.375 -> -0.253, -1.734 -> -1.596 deg.

## 3. Step 3(b): OpenFAST q0 on the corrected blade (`of_style0/table.md`, `of_style0/q0_table.json`, `result_numbers.json`)

Decks: the four q0 flexible decks (`$SCRATCH/l5_twoway/t44/ref_dt{010,005,0025,00125}/flex`), only `IEA-15-240-RWT_BeamDyn_blade.dat` replaced by `IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat`; rigid runs = the stored q0 rigid runs; same binary (`$SCRATCH/conda-envs/openfast/bin/openfast`), same Richardson (`richardson_pairs`). Copies live under `$SCRATCH/l5_twoway/t84/style0/`.
Ladder (DT 0.01 .. 0.00125), tip flap: 14.18009, 14.16519, 14.1577, 14.15413 m, q0_last 14.15089 m, observed order 1.07, uncertainty 0.00078. Tip edge -1.4811 ... -1.47663, q0_last -1.47604, order 1.04. Twist rows: observed orders 0.20 (0.6 R), 0.57 (0.8 R), 0.29 (0.95 R): the ladder is not in the asymptotic regime for the twist rows (as the ladder for them is discretisation-limited, T82; not mixed here).

S5 rows, our N20 values as STORED in `logs/l5_twoway/t68/coupled.json` (not re-read from runs), relative difference % to q0, old q0 -> corrected q0 (band 5 %, `l5tw_t5_core.verdict`):

| row | q0 old | q0 corrected | production (11790528) | box_skin (11791379) | follower (11791380) | both (11791401) |
|---|---|---|---|---|---|---|
| P1 power | 15.2548 | 15.2624 | -0.13 PASS -> -0.18 PASS | +1.07 -> +1.02 PASS | -0.03 -> -0.08 PASS | +1.20 -> +1.15 PASS |
| P3 thrust | 2.18146 | 2.17676 | +1.91 -> +2.13 PASS | +4.25 -> +4.48 PASS | +1.89 -> +2.11 PASS | +4.20 -> +4.43 PASS |
| D1 nodal (reported) | -3.96183 | -3.91409 | +9.45 RED -> +10.79 RED | -18.86 -> -17.87 RED | -39.33 -> -38.60 RED | -74.46 -> -74.15 RED |
| D3 nodal (reported) | -12.17148 | -12.36035 | -8.31 RED -> -9.72 RED | -25.58 -> -26.71 RED | -12.06 -> -13.41 RED | -28.74 -> -29.83 RED |
| **F1 tip flap [m]** | 14.99921 | 14.15089 (-5.66 %) | **-5.86 RED -> -0.22 PASS** | -1.09 PASS -> +4.84 PASS | -7.82 RED -> -2.29 PASS | -3.51 PASS -> +2.28 PASS |
| **E1 tip edge [m]** | -1.56022 | -1.47604 (-5.40 %) | **-8.64 RED -> -3.43 PASS** | -5.70 RED -> -0.33 PASS | -7.94 RED -> -2.69 PASS | -5.01 RED -> +0.41 PASS |
| W1 twist 0.6 R [deg] | -0.90809 | -0.93952 | -56.54 RED -> -58.00 RED | -51.14 -> -52.78 RED | -54.88 -> -56.39 RED | -49.38 -> -51.07 RED |
| W2 twist 0.8 R | -2.40714 | -2.51415 | -9.18 RED -> -13.04 RED | -24.69 -> -27.89 RED | -8.17 -> -12.08 RED | -23.47 -> -26.72 RED |
| W3 twist 0.95 R | -3.67061 | -3.79341 | +17.76 RED -> +13.95 RED | -11.07 -> -13.95 RED | +18.04 -> +14.22 RED | -9.99 -> -12.90 RED |

(D2 equals D1 to 1e-5; the CCBlade-integral diagnostics of D1-D3 are in `of_style0/table.md`.) Reading of the rows: with the corrected blade F1 and E1 become PASS in all four of our configurations (box_skin F1 +4.84 is 0.16 pp from the 5 % line); D1-D3 stay RED in the nodal definition, W1-W3 stay RED, and W1 / W2 move away from OpenFAST, W3 toward it. Those verdicts are readings beside q0; q0 is not replaced.

Gap decomposition of F1 / E1 against the CORRECTED q0 (same loads, `result_numbers.json`; ruler = % of the OLD q0 value):

| row | lin | nl | BDnl - q0_corrected | total shell - q0_corrected |
|---|---|---|---|---|
| F1 | -0.3346 m (-2.23 %) | +0.2803 m (+1.87 %) | +0.0229 m (+0.15 %) | -0.0314 m (-0.21 %) |
| E1 | -0.0162 m (+1.04 %) | +0.0432 m (-2.77 %) | +0.0236 m (-1.51 %) | +0.0506 m (-3.24 %) |
| F1, old blade (T68 7.2) | -1.1338 m (-7.56 %) | +0.3314 m (+2.21 %) | -0.0772 m (-0.51 %) | -0.8796 m |

The F1 total closes to -0.21 % through a partial cancellation of a -2.23 % linear and a +1.87 % nonlinear term, not through a vanished linear term.

## 4. The pre-set section-4 rules, applied literally (all measured at the N20 field t64, 7.56 rpm; values from section 2)

1. **F1 linear term within +-2 %**: measured -2.23 % (ruler q0 old) and -2.31 % (ruler BDlin corrected). The rulers agree on the class. **NOT within +-2 %**; 0.23 pp beyond the line. It lies **between 2 and 4 %**: README rule 2 reads that as "partly the cause, not the cause alone" (no further reading). The pre-set sentence "falls ... to within +-2 %" is therefore not met; "beyond +-4 %: the cap area is not the cause" is not triggered. The term fell by 5.33 pp (from -7.56 to -2.23), about 70 % of its old value.
2. **"E1's linear term moves by less than the flap one"**: |dE1lin| = 5.26 pp (-4.22 -> +1.04), |dF1lin| = 5.33 pp: the condition is **met, by a margin of 0.07 pp**. That margin is not leaned on: E1's linear term moved almost as much as F1's (and changed sign), so the condition does not discriminate between a flap-specific cause and a general stiffening (the corrected table raises EI_edge by 5.4 % and EI_flap by 8.1 % in the 0.25-0.65 mean, section 1).
3. **Nonlinear terms within 0.3 pp of their stored values**, same ruler (metres / old q0): F1 +1.87 vs +2.21 = -0.34 pp, **outside** the band; E1 -2.77 vs -2.41 = -0.36 pp, **outside** the band. Sign check (the README writes "+2.4 % E1" in the verbatim pre-set and "2.41" in the operational definition 4): in this ruler E1's nonlinear term is (+0.0432 m) / (-1.5602 m) = -2.77 %, and the stored one (T68 7.2: +0.038 m, written "-2.41 %") is -2.41 %; both have the same sign, so the comparison is -2.77 against -2.41 (0.36 pp). Read with the unsigned "+2.4" of the pre-set text, the difference would be 5.2 pp: also outside. Outside the pre-set band under either reading; the E1 nonlinear term moved in the sense of a larger magnitude.
4. **Overall literal reading**: the hypothesis "the cap-area deficit is the cause of the linear flap term" is **not confirmed as pre-set**: condition F1 within +-2 % fails (-2.23 %), the nonlinear-stability condition fails for both rows, only the E1 comparison passes (0.07 pp). By README rule 2 the F1 linear term is in the intermediate class: the cap area (cutoff_style) explains most of the term (-7.56 -> -2.23 %) and not all of it; a residual -0.335 m (-2.23 %) of linear difference between our shell and BeamDyn on the same loads remains with the corrected blade. No attribution of that residual is made here.

Changes after 3(b): the F1 / E1 rows against OpenFAST with the corrected blade are those of section 3 (F1 production -0.22 %, E1 production -3.43 %, both PASS; the stored q0-based verdicts were RED). They are readings against a corrected reference BESIDE q0, not a replacement.

## 5. Runs and jobs

| what | where | id | state | elapsed |
|---|---|---|---|---|
| SONATA areas, style 2 and 0 (previous session) | `sequana_cpu_dev` | 11793510 | COMPLETED 0:0 (sacct) | 4 min 03 s |
| SONATA 27-station table, style 0 (previous session) | `sequana_cpu_dev` | 11793515 | COMPLETED 0:0 (sacct) | 4 min 44 s |
| BeamDyn standalone old + style 0 (previous session) | run directly, `bd_run_{old,style0}.out` | - | - | 4 s per blade |
| OpenFAST DT 0.01 / 0.005 / 0.0025 (one serial process each, `--ntasks=3`) | `sequana_cpu_dev` | 11794318 | COMPLETED 0:0 | 8 min 56 s |
| OpenFAST DT 0.00125 (`--ntasks=1`) | `sequana_cpu` | 11794250 | COMPLETED 0:0 | 16 min 09 s |

Script `scripts/slurm/l5_t84_of.sbatch` (new, `--ntasks` only, `TMPDIR=$SCRATCH/tmp/l5_t84/job-<id>`, `ulimit -t 3000` against q0's 1800 as a kill switch only, never edited while a job was pending). The submission of 11794318 was refused with `AssocMaxSubmitJobLimit` on every attempt for about 17 minutes (about 25 attempts; the slots were taken by the t85 chain of another task); resubmitted one job at a time, no script edited.

## 6. Not done / not decided (for the user)

* Whether the style-0 SONATA table becomes the reference blade: user decision. Not replaced: `logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat`, `logs/l3v2/p7n71/sections/sonata_yaml.json`, `dt_refs5.json`, the S5 closing table, the L3 anchors; `tools/l7n_sonata.py` is not modified (it still omits `cutoff_style`).
* The residual linear F1 term (-2.23 %) is not attributed.
* The mass per-station clause (declared post-hoc, section 0).
* Everything is one mesh (N20); the style-0 table is the same SONATA 6x6 mesh (400) everywhere; no N30 run of the corrected-blade comparison exists. All numbers of sections 2-4 compare quantities measured on the same N20 field and the same SONATA mesh configuration; mesh convergence of the SONATA sections for the corrected blade is not shown by this unit.
* `anbax_BAR00.txt`: written by SONATA's `beam_struct_eval` (`utl/beam_struct_eval.py:202`, a relative path, `np.savetxt('anbax_BAR00.txt', ...)`) into the working directory of job 11793515 (content = station eta 1.0, the last one; file mtime 21:39:13 = the end of that job). Moved to `logs/l5_twoway/t84/anbax_BAR00.txt`. The tool `tools/l5tw_t84_sonata.py tables` would write it again to the cwd of any rerun; not changed (the table step is not rerun and a chdir inside `cmd_tables` would change the path context of a function that produced stored results without a re-run to check it).
