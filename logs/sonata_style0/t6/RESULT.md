# sonata-style0-adoption T6 (S1, S3): RESULT — cross-model C3 of IEA-15 / IEA-22 / IEA-3.4 under SONATA `cutoff_style` 0 beside style 2, and the spar-cap area deficit (N04)

2026-12-21, branch `feat/windio2-support`. Pre-set: `README.md` (sha256 `dfd31411cd9d0eefb888b109d700d8f7b233b81dcc24b3e23e541810f347c296`, `README.sha256`, embedded in the six job scripts; `sha256sum -c` OK; not edited). Tool `tools/sonata_style0_t6.py` + `tools/tests/test_sonata_style0_t6.py` (46 passed, ruff clean: `green_final.out`; RED in `red.out`). Intermediate notes: `PART1.md` (login reads), `PART2.md` (N03, IEA-15, N04), `PART3.md` (IEA-22 / IEA-3.4). Nothing adopted; no band, anchor, registry, store row, document or existing tool touched. **Every IEA-15 style-0 number carries the L11 uncertainty (README section 2, `t2/RESULT.md` 4, 6, 7). Every IEA-22 / IEA-3.4 style-0 number carries: SONATA mesh 400, no mesh-convergence, replicate or mass-screen evidence at style 0 (Q7).**

## 0. Verdict in one paragraph
N03 PASS (stored IEA-22 / IEA-3.4 style-2 sets are what this SONATA builds, bitwise at 3 + 3 stations); every control of every BeamDyn job PASS at 0.0. **C3 (5 %, one variant suffices) under style 0: IEA-15 passes (as under style 2), IEA-22 fails on LC2 (as under style 2), IEA-3.4 fails on LC2 (as under style 2) and now also on LC3.** The style-2 LC2 failures do NOT change class and the gaps grow: IEA-22 +7.49 -> +10.68 %, IEA-3.4 +29.79 -> +31.82 % (the beam tips fell 2.88 % and 1.54 %; the README arithmetic said +2.4 % and +23.4 % were needed to repair them). IEA-3.4 LC3 turns from a SON-w-only pass (+5.94 / +2.23) into a failure under both variants (+9.46 / +5.78 %). IEA-22 LC1 flips sign (stiffer -> softer). IEA-15 LC1 / LC3 / LC4 move toward the beams (-5.93 -> -4.00, -4.82 -> -0.40, -9.11 -> -3.68 %) and LC2 moves from +0.16 to +4.87 % (0.13 pp inside the band for SON-a). The spar-cap area deficit under style 2 is 2.9-9.4 % on all three blades and within 0.62 % under style 0; lost area / t^2 is 1.5-2.0 (style 2) and ~0 (style 0). S1: the cross-model dependents D27 / A17-A19 re-measured at the deck stations (A20 not). S3: README, gates and reading map pre-set, six jobs, no sweep.

## 1. Configuration actually built
SONATA c067e7a + ANBA4 9204862 (printed by each job), mesh 400, `--cutoff-style` explicit and read back; yaml sha256 IEA-15 af51499e..., IEA-22 6b844389..., IEA-3.4 533658ea... (derived width_m yaml); station sets: IEA-15 T2 replicate 1 (0.55 direct; style 2 interpolates it), IEA-22 34 stations (30 deck + 4 extras; 0.034483 and 0.032 fail in both styles, interpolated alike between 0.030 and 0.036), IEA-3.4 21 stations (all ok, none interpolated). Shell stored: gmsh chord-scaled N20 AR 1 (IEA-15 38485 nodes, IEA-22 50075, IEA-3.4 29426). BeamDyn: OpenFAST v5, p20 modal, p60 static, scales 1e-4 / 2e-4, `tools/l3xm_t2_run.py` unmodified.

## 2. Jobs (`sacct` as reported by the parent)
| job | id | content | elapsed |
|---|---|---|---|
| s0t6_n03 | 11795182 | N03 style-2 control builds | 2:15 |
| s0t6_bd15 | 11795184 | IEA-15 BeamDyn, 5 tasks | 6:04 |
| s0t6_areas | 11795188 | cell areas, 3 blades x 2 styles x 5 stations | 4:33 |
| s0t6_son | 11795205 | style-0 sets IEA-22 + IEA-3.4, 4 processes | 8:58 |
| s0t6_bd22 | 11795210 | IEA-22 BeamDyn | 4:29 |
| s0t6_bd34 | 11795216 | IEA-3.4 BeamDyn | 4:27 |
All COMPLETED 0:0; every BeamDyn task rc 0. Durations all inside the README estimates (2:15 vs 1.5; 6:04 vs 6.5; 4:33 vs 3; 8:58 vs 9; 4:29 vs 4; 4:27 vs 6.5).

## 3. Gates and controls
N03 (`n03_iea22.json`, `n03_iea34.json`): K, M max rel 0.0 at all six stations: reproducible, PASS. Style-0 read-back (`gates_*`): ok both blades, both variants; failed stations IEA-22 {0.034483, 0.032} in base and noadh (as style 2), IEA-3.4 none; reproducible / scattered classes NOT ESTIMABLE (single builds). Per BeamDyn job (`c3_<blade>.json`): style-2 control vs stored `report_bd` adh / noadh PASS 0.0 (all three blades); deck control vs the stored deck column 0.0 on 9 quantities (IEA-15 also vs the recorded constants; IEA-3.4 modes / mass have no recorded constant). IEA-15 area control vs T84: 10 of 10 values PASS 0.0.

## 4. C3, three blades side by side: shell (stored N20) vs BD+SONATA, % (SON-a / SON-w)
| quantity | IEA-15 s2 | IEA-15 s0 | IEA-22 s2 | IEA-22 s0 | IEA-3.4 s2 | IEA-3.4 s0 |
|---|---|---|---|---|---|---|
| mass | +1.94 / +2.26 | -0.30 / +0.00 | +1.11 / +1.36 | -0.47 / -0.25 | +1.22 / +1.96 | -1.09 / -0.38 |
| 1F | +3.09 / +3.06 | +1.77 / +1.76 | +0.01 / -0.21 | -1.33 / -1.52 | -4.29 / -4.88 | -4.42 / -4.99 |
| 1E | +0.68 / +0.85 | +0.61 / +0.79 | -1.95 / -1.98 | -1.69 / -1.73 | -3.60 / -3.03 | -3.35 / -2.83 |
| 2F | -0.66 / -0.14 | -1.13 / -0.58 | +0.29 / +0.00 | -0.17 / -0.42 | -2.13 / -2.84 | -1.82 / -2.52 |
| 2E | -1.08 / -0.51 | -1.73 / -1.10 | -1.42 / -1.46 | -1.30 / -1.33 | -4.22 / -3.55 | -4.32 / -3.69 |
| LC2 | +0.16 / -0.13 | +4.87 / +4.55 | **+7.49 / +7.49** | **+10.68 / +10.67** | **+29.79 / +29.74** | **+31.82 / +31.78** |
| LC3 | -4.82 / -6.25 | -0.40 / -1.87 | -3.50 / -4.05 | -1.76 / -2.25 | +5.94 / +2.23 | **+9.46 / +5.78** |
| LC1 (sign) | -5.93 / -5.62 | -4.00 / -3.72 | -0.96 / -0.50 | +1.22 / +1.64 | +7.33 / +8.65 | +7.22 / +8.50 |
| LC4 (sign) | -9.11 / -9.31 | -3.68 / -3.90 | -4.56 / -4.57 | -0.84 / -0.85 | +4.35 / +4.32 | +7.26 / +7.23 |
| C3 (5 %, one variant) | pass | pass | fail LC2 | fail LC2 | fail LC2 | fail LC2, LC3 |
| stricter both-variant | fails LC3 | none | LC2 | LC2 | LC2, LC3 | LC2, LC3 |
Reading by README section 3: IEA-15 outcome (a), the both-variant LC3 failure disappears; IEA-22 LC2 and IEA-3.4 LC2 outcome (a) with the gap growing; IEA-3.4 LC3 outcome (c); IEA-22 LC1 outcome (d). IEA-3.4 torsion not compared. No preference between the tables is expressed (S2).

## 5. IEA-15 derived (D, inventory) vs measured style 0 (no tolerance written: no pass / fail)
LC1 D -0.7..+0.3 vs -4.00 / -3.72 (3.30 / 3.02 pp below); LC3 D +0.3..+0.7 vs -0.40 / -1.87 (0.70 / 2.17 pp below); LC4 D -4.1..-3.1 vs -3.68 / -3.90 (inside); LC2 NE vs +4.87 / +4.55 (not estimable; the three-term decomposition was not run). The D arithmetic ignored mass and couplings; the inventory's LC3 upper bound +0.7 is not reproduced from its own ratios (+0.44, +0.29). BeamDyn style-0 tips vs the deck (report_bd): LC1 -0.79 / -1.08, LC2 -1.38 / -1.08, LC3 +12.38 / +14.06, LC4 -1.60 / -1.38 %.

## 6. N04: spar-cap (CarbonUD / carbon_uniax / ud cap layers) area vs the yaml A_off, mesh 400
| blade, eta | style 2 | style 0 | lost/t^2 s2 / s0 |
|---|---|---|---|
| IEA-15 0.25 .40 .50 .60 .80 | -8.22 -9.38 -9.01 -8.26 -3.70 % | -0.01 +0.09 -0.20 -0.28 -0.43 % | 1.73 1.71 1.76 1.79 1.99 / 0.00 -0.02 0.04 0.06 0.23 |
| IEA-22 0.25 .40 | -6.22 -6.04 % (material reading; layers NOT IDENTIFIED) | -0.41 +0.53 % (material; NOT IDENTIFIED) | 1.48 1.56 / 0.10 -0.14 |
| IEA-22 0.50 | style-2 build FAILED, no value | +0.15 % | - / -0.04 |
| IEA-22 0.60 .80 | -4.86 -2.86 % | +0.02 -0.30 % | 1.71 1.95 / -0.01 0.20 |
| IEA-3.4 0.25 .40 .50 .60 .80 (layers) | -5.50 -5.52 -4.71 -4.37 -3.52 % | +0.03 +0.10 +0.62 +0.14 -0.23 % | 1.67 1.70 1.53 1.68 1.86 / -0.01 -0.03 -0.20 -0.05 0.12 |
IEA-3.4's material reading of `ud` includes the LE / TE reinforcements (+0.3..+3.4 % style 2, +4.8..+9.0 % style 0) and is not the cap deficit. No tolerance for IEA-22 / IEA-3.4: no pass / fail. yaml sensitivities <= 1.1 % of A_off. `lost/t^2` consistent with the L19 t^2 statement (rise at 0.80), nothing more claimed.

## 7. Deviations, post-hoc items, not done
* **Not done:** the refined sets A20 (`logs/l3xm/t24/sonata`, `t9`, `iea34/t16`) and everything reading them (T24 LC2 chain on 141 / 115 stations, T19 `son40`): `tools/l3xm_t24_lc2.py`, `l3xm_t19_bd.py`, `l3xm_t13_ei_sonata.py` hard-wire the style-2 directories, not edited; ~~the IEA-15 / IEA-22 LC2 three-term chain (T13) not run (it also lacks an IEA-3.4 `ei_sonata/result.json`);~~ **[CORRECTION 2026-12-21: the struck statement was false. `logs/l3xm/iea34/N20/ei_sonata/result.json` exists (my first `ls` was cut by `head`) and `SONATA_BLADES` of `l3xm_t13_ei_sonata.py` has an `iea34` entry; the driver is not hard-wired in a way that blocks style 0 (two dictionaries set at run time). The T13 chain WAS run at style 0 for all three blades: section 9 and `PART4.md`.]** The statement above that `l3xm_t13_ei_sonata.py` hard-wires the style-2 directories is likewise corrected: it applies to `l3xm_t24_lc2.py` and `l3xm_t19_bd.py` only (T19's `report` by inline paths). style-0 mesh convergence / reproducibility of IEA-22 / IEA-3.4 (Q7).
* **Left unapplied:** the IEA-22 per-cap thickness rule (SS and PS caps differ by 4 % at eta 0.25 / 0.40; the pre-set rule compares both with the SS thickness within 2 %, so the layer reading is "not identified" there; the material reading, valid because `carbon_uniax` is used only by the caps, stands). A rule comparing each cap with its own thickness is a post-hoc proposal for the parent.
* **Missing:** IEA-22 eta 0.50 style-2 area (SONATA `InsertKnots` failure, not retried).
* **Disclosed:** `area_control` was added to the tool after the README hash and before the jobs (the README already promised the control); the same-named stations: README's caveat "style 0 builds a station style 2 interpolates" did not materialise for IEA-22; a mistaken `chmod +x scripts/slurm/*.sbatch` (PART1) was restored with `chmod 644` (git diff --summary empty); scratch `$SCRATCH/tmp/sonata_style0/t6/` (login_prep, job TMPDIRs) is for the parent to remove. SONATA's `IndexError ... Node` log lines appear in stored and new runs alike.
* **Checksums:** the 879-file manifest of what the unit reads: before vs after (`checksums_after3.json`): every stored product identical; **one file differs, `odd/tasks/sonata-style0-adoption.md`, edited by the parent (L15, commit f2de3150, mtime 17:04), not by this unit**.

## 8. Spec coverage
S1: T6's row done except A20 and the LC2 decomposition (listed above). S3: diagnosis (N03, controls, gates) preceded each run; the reading map was fixed before the data; six jobs, no sweep, no retry. S2 untouched: numbers and references only.

## 9. Addendum 2026-12-21 (after the A20 scope): the T13 chain at style 0, and the A20 decision
* **T13 chain run at style 0, login, zero jobs** (`README_t13.md` pre-set and hashed; `PART4.md`): the style-2 control PASS exact (max rel 0.0) on the three blades, the style-0 input gates ok, G-S and G-C3 0.0. IEA-15 LC2 "NE" is replaced by **+4.87 % = +10.15 x -0.83 x -4.00 (SON-a), +4.55 % (SON-w)** against the style-2 +0.16 % = +10.15 x -5.47 x -3.81: the style-0 net is not a compensation in the L21 sense. IEA-22 LC2 +7.49 -> +10.68 % (+8.61 x +3.73 x -1.75), IEA-3.4 LC2 +29.79 -> +31.82 % (+8.11 x +35.84 x -10.24); the shell side (FE / EB_shell) is identical in both styles, the change sits in the EB-stiffness factor; the beam-model residual moves <= 0.2 pp. No C3 verdict changes (the chain's product equals the C3 shell / BD to 0.0). Caption: IEA-15 carries L11, IEA-22 / IEA-3.4 carry Q7.
* **A20 refined sets: NOT DONE, by parent decision** (`A20_SCOPE.md`): the outcome map (IEA-22 would have to cross +5 % with a style shift about twice the one measured at the deck stations; IEA-3.4 would have to come inside 5 % while its deck-station beam moved the wrong way; expected outcome: added numbers, not a verdict) does not justify 3-5 jobs and 23-40 min; trigger: the user's L51 decision on whether the converged, consistent reference becomes C3's (then the minimal IEA-22 form first). No `t9` rebuild, no T19 variants. Not driven: `l3xm_t24_lc2.py` (needs `OUT`, `SETS`, `SONATA_BASE`, `SON_RECORDED`, `shell_s1` set at run time and the chunk builds), `l3xm_t19_bd.py` (`report` hard-wires stored paths).
* Checksums, tests: section 10.

## 10. Tests and checksums of the addendum
`scripts/aeroenv.sh python -m pytest tools/tests/test_sonata_style0_t6.py -q -p no:cacheprovider`: 57 passed (RED before the wrapper: 11 failed, `red_t13.out`; `green_t13.out`); `ruff check tools/sonata_style0_t6.py tools/tests/test_sonata_style0_t6.py`: All checks passed. Checksum manifest of what the addendum reads (1824 files, the T6 style-0 roots included; `checksums_before_t13.json` taken after `README_t13.md` was hashed, before any wrapper run) vs `checksums_after_t13.json`: **identical** (`checksums_compare_t13.out`). New outputs only under `t13/`, `t13_*.json`, `cmd_t13_*.out`, `PART4.md`, `A20_SCOPE.md`, `README_t13.md`; `README.md` untouched.
