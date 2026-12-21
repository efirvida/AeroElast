# sonata-style0-adoption T4 (S1, S3): RESULT — the L5 structure-side studies that read the style-2 blade, on the adopted style-0 blade, beside the stored numbers

2026-12-21, branch `feat/windio2-support`. Written by the worker that RESUMED T4 after an interruption; the first worker's products are verified here (section 1), not redone. Nothing committed, staged or pushed; no SLURM job submitted by this worker; no stored product, feature document, store row, anchor or known-red registry touched. Pre-set: `README.md` (sha256 `049473e2...`, sealed) and `README_c10_c11_c05.md` (sha256 `21f0202c...`, the three runs not yet made, written before any of them).

**Caption of every style-0 number (L11, printed by the tool in every table it writes):** the adopted table has EI_edge NOT mesh-converged at eta 0.45-0.50 (+1.41 % from SONATA mesh 300 to 400, +1.95 % from 400 to 500; 600 and 800 do not mesh); eta 0.1 scatters run to run (K 1.26e-5); the net mesh excess in the mass is within 0.5 % at 22 of 26 stations (0.10 +1.65 %, 0.15 -0.62 %, 0.20 +1.21 %, 1.00 -0.89 %), its stiffness effect unmeasured; `noadh` unscreened; SONATA mesh 400 throughout. **One load mesh (N20) and one SONATA mesh (400) in everything below: nothing is mesh-converged. Style 0 and style 2 are compared only where both come from the same load field, discretisation and N20 mesh (same-configuration rule, Physics discipline 9).**

## 0. Summary

* **S covered.** S1: every T4 dependent (D10, D12-D17, C04, C05, C08-C11) is accounted for as re-measured, derived by labelled arithmetic (D), pending with its sbatch, or not done with a reason (sections 2, 5, 6). S3: each run was preceded by its pre-set diagnosis and gate (`README.md` section 1, the addendum for the rest); no sweep; the three runs that remain are pre-stated with what each outcome would count as, and the one not recommended is flagged.
* **Re-measured and complete:** D10 (BeamDyn, fields `t64` and `t51`), D13, D15 (jobs 11794977 COMPLETED 0:0 1:48; every control PASSED, max 0.0), C04 (job 11794986 COMPLETED 0:0 3:20). Read on stored products: D14, D12, the couplings (N09 / Q8). 41 pre-set expectations checked mechanically: 30 inside, 7 OUTSIDE, 4 with no written range (section 3).
* **The measured shift is the stiffening of section 4, uniformly:** BeamDyn tip scale adopted / old 0.9476 (flap), 0.9450 (edge) on `t64`, and the same to 4e-5 on `t51`; D13 shell / SONATA tip flap -7.61 % -> -2.29 % (c, rotating), D10 F1 linear term -7.56 % -> -2.23 % of the old q0; the T79 SONATA / CLT flap ratio 0.869 -> 0.940. The couplings move by 2-9 % (band means 1.02-1.09), so the D16 cross-applications are expected diagonal-driven (6a held).
* **C04 control FAILED its pre-set byte-for-byte rule** (cause: the stored run is a 2026-12-06 login-node run; the floor is the 4th-digit rounding of the output format). The adopted C04 run is identical to T3's adopted flexible run in all 1436 common channels. Reported as a failed control, not as gate-passed (section 4).
* **Not reproduced as pre-set, reported as findings:** 1b edge-factor ordering (README already flagged), 3d centrifugal term (+0.197 pp against +0.526 +- 0.3), 4b GJ over CLT at 0.20-0.85 (1.0225 against T84's printed 1.043), 4c edge Euler-Bernoulli tip (-0.17 % against +0.5 .. +2.5), 4d station count (3 of 9 inside 0.88-0.92, README: none), 5b secant start (0.1021 % against 0.1 %), 6b old-copy byte identity.
* **Pending (sbatch written, not submitted):** C10, C11 (two jobs each) and C05 (one job, flagged optional): section 6.

## 1. What was on disk, and its completeness (verified, not redone)

| product | what | check | state |
|---|---|---|---|
| `job-s0t4_bd-11794977.out`, `d10/`, `d13/`, `d15/` | items 1-3 | `sacct` COMPLETED 0:0 1:48; log ends `rc 0`; all three controls PASS before their adopted run; 19 json products of `logs/sonata_style0/t4` parse; `d10/bd_*.json`, `d13/bd_m5_*.json`, `d15/bd_variants_*.json` have both tags | complete |
| `d10/d10.json`, `d13/read_*/`, `d15/read_*/`, `d14/`, `d12/`, `d6a/` | readings | all present, both old and adopted where the item has a control | complete |
| `job-s0t4_of-11794986.out`, `c04/c04.json`, `c04/c04_decks.json` | item 6b | COMPLETED 0:0 3:20; both logs `OpenFAST terminated normally`, 6001 data lines each; the decks differ only in the blade file (`c04_decks.json`) | complete, but the first reading (`c04.json`) carries a defect: its `ad_loads_adopted_vs_stored` figures (Fn 1.158 ...) are a relative difference divided by single-line values that are 0 for many channels, not a measure; its `control_old_vs_stored.max_rel` 3.3e+282 is the same artefact. Not used below; replaced by `c04/read2/` |
| `checksums_before.json` | manifest of the stored products | `checksums_after.json` made now: 884 files, `{'added': 0, 'removed': 0, 'changed': 0, 'identical': True}` (`checksums_compare.out`) | stored products unchanged |

**Added by this worker:** `tools/sonata_style0_t4.py` (`runout_common`, `profile_shift`, `check_expectations`, `expectations` command, `c04-read` rewritten to use them) and 7 tests; `expectations/` (all 41 checks, `expectations.md`); `c04/read2/` (corrected C04 read: channel-wise control, T3 control, AeroDyn profile shifts), `c04/read2/cmd_physical_floor.out`; `c05/` (decks for C05 built on the login node); `README_c10_c11_c05.md` + sha; `scripts/slurm/sonata_style0_t4_{c10,c11,c05}.sbatch`; this file, `log_entry_proposed.md`, `checksums_after.json`.

## 2. Per D-item: style 0 beside style 2 (mesh / configuration of each number in its row)

Fields: `t64` = run 11790528 means (N20 shell, 7.56 rpm, root coned 4 deg), BeamDyn at q0's discretisation (trapezoidal order 10, refine 2); the shell twin is the stored one; SONATA mesh 400. State: **M** re-measured by BeamDyn / OpenFAST here, **R** recomputed on stored products at the login node, **D** arithmetic on stored numbers (never quoted as a measurement), **P** pending, **N** not done.

| item | quantity (metric; reference) | style 2 (stored) | style 0 (adopted) | state |
|---|---|---|---|---|
| D10 | F1 tip flap, BDlin (m); T68 chain, `t64` | 15.2532 | 14.4540 (x0.94761); T84 blade same to 1.1e-6 | M |
| D10 | F1 terms: lin = shell - BDlin / nl = BDlin - BDnl (m; % of old q0 14.9990) | -1.1338 (-7.56 %) / +0.3314 (+2.21 %) | -0.3346 (-2.23 %) / +0.2803 (+1.87 %) | M |
| D10 | F1 closure BDnl - q0 (m); old q0 stored OpenFAST / T84's corrected q0 | -0.0772 | +0.0229 | M (q0 stored) |
| D10 | E1 tip edge BDlin (m); lin / nl terms | -1.4913; +0.0658 / +0.0376 | -1.4092 (x0.94499); -0.0162 / +0.0432 | M |
| D10 | twist at 0.6 / 0.8 / 0.95 R BDlin (deg); lin term | -0.661 / -2.031 / -3.369; +0.223 / -0.375 / -1.734 | -0.701 / -2.153 / -3.507; +0.263 / -0.253 / -1.596 | M |
| D10 | `t51` field BDlin factor adopted / old (flap, edge at 0.95 R) | - | 0.94667, 0.94599 (`t64`: 0.94663, 0.94598) | M |
| D12 | calibrated f of T75 | none stored (4 json scanned, no `calibration/f`; job FAILED "negative scale") | none exists | M (read) |
| D12 | secant start BDlin / shell tip flap; factor still needed (D, NOT T75's f) | 1.0803 | 1.0237; the table delivered 1.0553 at the tip = 0.689 of the swap the old blade needed; style factor EI_flap 1.0814 (0.25-0.65) / 1.0661 (0.20-0.85) | D |
| D13 | shell / SONATA tip flap, load c rotating / parked (%); T76 | -7.61 / -8.14 | -2.29 / -2.49 | M |
| D13 | deck / SONATA tip flap, c parked / rotating (%) | -4.31 / -4.14 | +1.58 / +1.38 (sign changes) | M |
| D13 | band mean (0.20-0.85) shell / SONATA section ratio; SONATA / deck | 1.0976; 0.9557 | 1.0287; 1.0180 | M |
| D13 | split of the c rotating gap, pp: bare / weighting / response / centrifugal / total | -8.89 / +0.53 / +0.22 / +0.53 / -7.61 | -2.79 / +0.18 / +0.12 / +0.20 / -2.29 | M |
| D14 | SONATA / T79 CLT band 0.25-0.65: edge, flap, GJ(sc), EA | 0.880, 0.869, 0.950, 0.917 | 0.928, 0.940, 0.962, 0.995 | R |
| D14 | the same, band 0.20-0.85 | 0.903, 0.914, 1.010, 0.933 | 0.951, 0.973, 1.0225, 0.998 | R |
| D14 | Euler-Bernoulli tip shell / SONATA, flap; edge (%; diagonal K[4,4], K[3,3]) | -8.145; -4.101 | -2.345; -0.173 (principal axes: -8.440 / -2.823 -> -2.719 / +1.612) | R |
| D14 | SONATA flap / CLT inside 0.88-0.92, stations of 0.25-0.65 | 1 of 9 | 3 of 9 (0.40, 0.50, 0.60) | R |
| D15 | V0 F1 / E1 / W3 at 0.95 R (m, m, deg) = item-1 BDnl | +14.92177 / -1.52888 / -3.81700 | +14.17374 / -1.45248 / -3.94300 | M |
| D15 | change of each of 14 variants against V0 vs the stored | stored table | largest difference of a change: 0.151 pp (F1, G1dt01), 0.019 deg (W3, O6); one class change (O8 E1 outside -> within, change +0.493 % on the 0.5 % line); T82's sentence TRUE, carried by O6, G2, G3, G4 as before | M |
| D16 couplings (N09, Q8) | band-mean ratio style 0 / style 2 of K[0,5], K[1,5], K[2,3], K[2,4], K[3,4]; 0.25-0.65 | - | 1.094, 1.045, 1.040, 1.053, 1.025 (0.20-0.85: 1.088, 1.044, 1.033, 1.050, 1.038); station ranges 0.899-1.321 (K[0,5]) ... 1.014-1.102; dimensionless coefficient K_ij / sqrt(K_ii K_jj) changes <= 0.0081 absolute; diagonals EA 1.085, EI_edge 1.054, EI_flap 1.081, GJ 1.014 | D |
| D16 C04 | OpenFAST flexible DT 0.01 with AeroDyn outputs: mean tip flap / edge (m), tip twist (deg), power / thrust / torque (MW, MN, MN m); last revolution, 794 samples | 15.0353 / -1.5665, -3.9947, 15.3109 / 2.18433 / 19.3399 (the stored run) | 14.1803 / -1.4811, -4.1273, 15.3081 / 2.17902 / 19.3362 (= T3's adopted run, all digits) | M, control FAILED (section 4) |
| D16 C04 | AeroDyn spanwise mean loads, adopted vs old run: `max|d| / max|ref|` per profile | - | Fn 0.66 %, Ft 1.8 %, Fx 0.67 %, Fy 0.19 %, Mm 0.024 %, Cl 0.76 %, Cd 0.0087 %, Cm 0.22 %, Theta 0.72 %, Curve 7.7 %; tip-node mean Fn +34.04 -> -5.39 N/m | M |
| D16 C10 (T5f), C11 (T2) | BeamDyn SONATA on other load fields; shell columns | `cross_n20.json`, `t2_N20_base_bd.json` | **P** (4 jobs, sbatch ready, section 6) | P |
| D16 T5d, T14, T15, T17, T22-T24, T27, T28 | cross-applications | - | no recorded duration (N10) or frozen source not all verified; T5d is the same chain as C10 | N |
| D17 | T47 re-base, T30 / T31 splits | - | not costed; 107 rigid `fc143a7d` decks (N07); the q0 re-base is replaced beside by T84 / T3 | N |
| C05 | OpenFAST DT 0.00125 + AeroDyn Mm, T52 H-E1a closure terms | job 11788372, 22 min | **P**, optional, not recommended alone (section 6) | P |

D10 pre-set rules of T84 README 4 on the adopted blade, reported not re-decided: F1 linear -2.23 % is between 2 % and 4 % ("partly the cause, not alone"); nonlinear F1 +1.87 % and E1 -2.77 % moved 0.34 and 0.36 pp against the stored +2.21 / -2.41 (the 0.3 pp band of Q10: outside, unattributed). The five adopted rows equal T84's to <= 1.4e-6 m / deg: the adopted blade reproduces T84's BeamDyn numbers, as `README.md` 1a stated.

## 3. The 41 pre-set expectations, mechanically (`expectations/expectations.md`; `inside` is the written line, `OUTSIDE` a finding)

OUTSIDE, each with both numbers: **1b.order** edge factor 0.94499 is not closer to 1 than flap 0.94761 (README already recorded that T84's numbers contradict the ordering; unexplained); **3d.centrifugal** +0.197 pp against the stored +0.526 pp +- 0.3 (line 0.226-0.826, missed by 0.029 pp); **4b.0.2-0.85** SONATA / CLT GJ 1.0225 against T84's printed 1.043 (difference 0.0205 > 0.01; T84's RESULT does not state its GJ definition; T5's SONATA / CLT with the T79 definition gives 1.023, the same as here; the other seven entries of both bands agree to <= 0.008); **4c.edge** -0.173 % against +0.5 .. +2.5 % (the README's "-4.101 -> about +1.5" came from the principal-axes number, +1.612, which is not the definition that reproduces -4.101 on the old table: -2.823); **4d.count** 3 of 9 inside 0.88-0.92 against "none" (the old table has 1 of 9, so the README's "none" was not true of it either); **5b.start** 0.1021 % against the 0.1 % written (0.002 pp over); **6b.old_bytes** old copy not byte-identical to the stored run.
INSIDE the written line: 1a (profiles 1.06e-6 <= 1e-5; terms 1.4e-6; closure), 1b range (0.9476 in [0.925, 1]), 1c (t51 vs t64 3.8e-5), 2a (15 stored variants reproduced, 0.0), 2b (0.0), 2c (0.151 pp <= 0.3; 0.019 deg <= 0.03), 2d (sentence TRUE, same variants), 3a (deck columns 0.0 over 1650 leaves; old control 0.0), 3b (c rotating 0.9455 in 0.9476 +- 0.01; the six cases 0.9420-0.9533 in [0.92, 0.97]), 3c sign (+1.58 %), 4a (old table reproduces `tables.md` byte for byte and the stored EB tips to 4e-4), 4b 0.25-0.65 (GJ 0.0077 off), 4b branch (0.940 > 0.92), 4c flap (-2.345 in [-4, -2]), 5a (no calibrated f), 5b effective / share / needed (1.0553, 0.689, 1.0237; tolerances = half a unit of the written digit, not a README tolerance), 6a (ratios 1.025-1.094 in [0.8, 1.3], coefficient change 0.0081 <= 0.05), 6b flap / power / thrust equal T3's adopted run to 0.0.
NO RANGE WRITTEN (numbers reported, no band invented): 3c c rotating -2.29 % ("about -2.5"), c parked -2.49 % ("about -3.1"); 3d band mean 1.0287 ("about 1.03"), bare -2.79 pp ("about -3"). Station-level note on 6a: K[0,5] ratios reach 1.32 at 0.50 and exceed the 0.8-1.3 band-mean window at single stations; the README wrote the window for band means.

## 4. Controls and gates

| gate | result |
|---|---|
| G-T tools tests `scripts/aeroenv.sh python -m pytest tools/tests/test_sonata_style0_t4.py -q` | RED (6 new tests failed, `tests_red2.out`; 7th added later, failed) then **49 passed** (`tests_green4.out`); `ruff check` clean |
| G-S README hash in every sbatch | items 1-3 and C04 jobs: `README.md: OK` in both logs; the three new sbatches check the addendum hash |
| control item 1 (D10), 2 (D15), 3 (D13) | PASS: whole profiles 0.0 (G-A3 8.9e-15), 15 stored variants 0.0, T76 R2 0.0 and the whole `report_m5.json` 0.0; deck columns 0.0 |
| control C04 (pre-set: old copy byte-identical to the stored `of_flex/run.out`) | **FAILED**: 4798 of 6001 data lines differ; 230 984 of 10 717 786 tokens (2.2 %); means 1.6e-6 (tip edge); on the 8 physical channels 158 of 48 008 tokens, largest range-scaled difference 6.5e-4 (`B1TipTDxr`, one unit of its 4th digit); ConvError (a solver-residual channel) alone reaches 0.63 of its own range. The stored run was written on 2026-12-06 on the login node; the copy ran on a compute node. Under the README rule the adopted C04 read is withdrawn as gate-passed and reported as failed-with-floor. Not diagnosed further: which compute differs (CPU, math library) was not established |
| C04 same-machine control (not pre-set; found by this worker) | the adopted run equals T3's adopted flexible `run.out` in all 1436 common channels, 8 617 436 tokens, 0 differ (350 extra AeroDyn channels): the OutList change does not move the solution; both ran on compute nodes. Not a substitute for the pre-set control; it supports that the C04 adopted numbers are the T3 ones with the AeroDyn channels added |
| G-H every run terminates normally | BeamDyn items: `rc 0`; both OpenFAST runs `terminated normally`, exit 0, wall 198 / 200 s |
| G-M manifest | 884 files identical before / after |

## 5. Not done, with the reason

* **D12** T75's calibrated f: none was ever stored and the BeamDyn job FAILED before the calibration (negative scale in `rescaled_total`); not re-run (user instruction); only the D arithmetic above.
* **D16 T5d, T14, T15, T17, T22-T24, T27, T28**: durations not recorded (N10) or sources not all verified present; T5d's chain is the C10 chain on the unconed run. Their expected shift, if C10 reads A, is the D10 factor on the structure side only (D, not measured); the BDnl and closure parts are NOT ESTIMABLE.
* **D17** T47 re-base, T30 / T31 splits: not costed, 107 rigid decks of which the BeamDyn-reading ones are not tabulated (N07); the q0 re-base itself is T84 / T3.
* **C05 closure terms** of T52 H-E1a: need T52's cross runs too (not in the C list).
* The shell side of every study, N30 fields, instrument replays, `noadh`; the T3 / T84 OpenFAST ladders are not touched.

## 6. Pending runs (nothing submitted; one at a time, `AssocMaxSubmitJobLimit` refuses extra; pre-state, readings and gates in `README_c10_c11_c05.md`)

```
sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=s0t4_c10_old scripts/slurm/sonata_style0_t4_c10.sbatch old      # C10 control, ~9.5 min recorded
sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=s0t4_c10_ad  scripts/slurm/sonata_style0_t4_c10.sbatch adopted  # only if the control passes
sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=s0t4_c11_old scripts/slurm/sonata_style0_t4_c11.sbatch old      # C11 control, ~8.6 min recorded
sbatch --partition=sequana_cpu_dev --ntasks=8 --time=00:19:00 --job-name=s0t4_c11_ad  scripts/slurm/sonata_style0_t4_c11.sbatch adopted  # only if the control passes
sbatch --partition=sequana_cpu --ntasks=2 --time=00:45:00 --job-name=s0t4_c05 scripts/slurm/sonata_style0_t4_c05.sbatch old/flex adopted/flex   # C05, ~22 min recorded; OPTIONAL
```
C10 asks whether D10's `t64` BeamDyn factor (0.9476 / 0.9450) holds on the T5f coned loads and on AeroDyn's (reading A in [0.92, 0.97] and within 0.02 of D10's; B outside, listed; C control fails). C11 asks the same at the one-way gate's rated loads. C05 is NOT recommended alone: without T52's cross runs it yields node loads whose use is not scoped. Readers after the runs: `c10-read`, `c11-read` (commands in the addendum).

## 7. Not verified

* Why the C04 control differs from the stored run (machine, library): not established; only its size and that the floor is output-format limited.
* The sbatch scripts of C10 / C11 / C05 were syntax-checked (`bash -n`) and their inputs and snapshots confirmed present; they were not run. The venv's extension may differ from the one the original T5f / T2 jobs loaded; the controls are what would show it.
* The `t51` field factors are BeamDyn-only; the shell side of the T52 / T53 decompositions was not re-run.
* D-labelled rows are arithmetic and are not measurements.
