# sonata-style0-adoption T3 RESULT: the L5 S5 rows against the OpenFAST reference of the adopted style-0 blade, beside the old table

Written 2026-12-21 after the jobs. `README.md` of this directory (pre-set; sha256 `5dce73275d748eb03d905f54d31719328b49cafba686fba03ee08738b8e238ca` in `README.sha256`, checked by both jobs at start: `README.md: OK`) was not edited. Tree HEAD `9ff75b4e`; the tool, tests and sbatch of this unit are untracked; nothing is committed or pushed; `odd/tasks/`, `src/`, `crates/`, `tests/` and the existing tools were not touched; stored products unchanged (G-M below). Specs covered: **S1** (the T3 part: the L5 rows re-measured against the style-0 reference, both tables reported) and **S3** (every run preceded by its stated reason and gates, README sections 0-2; nine runs, no sweep).
Full table: `closing_table.md` / `closing_table.json`; raw reads: `reads.json`. The old S5 table and the old references are untouched.

## 0. Answer to the first point (Q6, from the decks, before any run)

**A rigid run reads the blade structural file**: `run.fst` `CompElast 2`, `BDBldFile = BeamDyn.dat`, `BeamDyn.dat:78` `BldFile` = the blade file, which for the rigid twin is the SONATA blade with every 6x6 stiffness x1e3 and the mass matrices unchanged (md5 `adae092f...` vs `aa5da1fb...` for the flexible one; identical in the four `ref_dt*` rigid decks and `t3/rigid`). The stored rigid runs carry the OLD blade's mass, so they do not stand by construction and C02 was run. **Measured effect of the style-0 mass on the rigid reference: nil at the row level** (new vs old q0: power +0.0001 %, torque +0.0001 %, thrust -0.0008 %; R1-R3 relative differences move 0.00 / 0.00 / +0.001 pp; the delta references move -0.00009 / -0.00009 / +0.00074 pp, against Richardson uncertainties 0.0013 / 0.0013 / 0.0006 pp and the S5 resolution 0.2 pp). The rigid tip deflections do move (not S5 rows): tip flap 0.02108 -> 0.01990 m (-5.6 %), tip edge -0.001802 -> -0.001694 m (-6.0 %).

## 1. Gates (every one)

| gate | result | file |
|---|---|---|
| G-T tools tests `scripts/aeroenv.sh python -m pytest tools/tests/test_sonata_style0_t3.py -q` | RED first (`ModuleNotFoundError`, `tests_red.out`), then **PASS, 23 passed** (final, after adding the E1 note test), `ruff check` clean | `tests_red.out`, `tests_green1.out` (22), `tests_green_final.out` (23) |
| G-R0 rigid construction on the OLD blade = stored rigid blade file | **PASS** (byte for byte) | `decks.json` |
| G-D decks: only the blade differs; intended blade sha256; X1 vs T84's deck only the blade, K1 nothing | **PASS** (all 9 cases) | `decks.json` |
| G-T0 `l5tw_t3_run.py decks` with the OLD blade reproduces the stored t3 inputs and `common/` | **PASS** | `decks.json` |
| G-RD reader on the stored OLD t3 runs reproduces the stored C03 values of `coupled.json` (limit 1e-6) | **PASS**: 0.0 on P1-P3, D1-D3, F1, E1, W1-W3; R1-R3 1.2e-8 / 1.2e-8 / 3.2e-8 (the 4-digit rigid files) | `gate_readers.json` |
| G-C1 `tools/l5tw_t84_of.py gate-c1` (existing, as is) | **PASS**, max abs diff 0.0, 17 rows | `gate_c1.json` |
| G-K0 rigid control (stored deck unchanged, DT 0.01) vs the stored run | **PASS**, max rel 0.0 on 19 reads; run.out data lines byte-identical (header only differs by date) | `reads.json` gates |
| G-K1 flexible control (T84's blade, DT 0.01) vs T84's stored run | **PASS**, max rel 0.0 on 19 reads; data byte-identical | `reads.json` gates |
| G-Q flexible rows of the new q0 table = T84's stored q0 (1e-9) | **PASS**, 0.0 on all 9 flexible keys | `reads.json` gates |
| G-H health | **PASS**: 9 of 9 runs `OpenFAST terminated normally`; n_samples one whole revolution (794 at DT 0.01, 1588 at DT_Out 0.005, 3175 at 0.0025 as the stored ladder) | `reads.json` health |
| G-M manifest of the stored products read (475 files) before / after | **identical** (0 added, 0 removed, 0 changed) | `checksums_{before,after}.json`, `checksums_compare.out` |
| G-S README hash in the sbatch | **PASS** in both jobs | job logs |

Because K0 and K1 reproduce stored runs bit for bit, any difference from a stored run below is signal of the changed blade, not run-to-run noise.

## 2. Jobs and runs (`sacct`, `sacct.out`)

| job | partition / tasks | runs | state | elapsed |
|---|---|---|---|---|
| 11794931 (`s0t3_a`) | `sequana_cpu_dev`, `--ntasks=7`, `--time=00:19:00` | rig_dt010 (175 s), rig_dt005 (326 s), t3_flex (199 s), t3_rigid (174 s), x1_flex_dt010 (201 s), k0_rigid_dt010 (174 s), k1_flex_dt010 (199 s) | COMPLETED 0:0 | 5 min 29 s |
| 11794929 (`s0t3_b`) | `sequana_cpu`, `--ntasks=2`, `--time=01:30:00` | rig_dt0025 (562 s), rig_dt00125 (1124 s) | COMPLETED 0:0 | 18 min 44 s |

C02 (rigid ladder) cost 4 runs = 2:55 + 5:26 + 9:22 + 18:44 of wall (recorded originals 2:41 / 5:12 / 10:08 / 21:41 = 39:42 sequential), C03 (two DT 0.01 references) 3:19 and 2:54 inside job A. Submissions were accepted at the first attempt (no `AssocMaxSubmitJobLimit`); no script was edited. Run directories: `$SCRATCH/tmp/sonata_style0/t3/{runs,gates,blades}` (1.7 GB, NOT deleted: the parent removes them or keeps them for T4); job TMPDIRs `$SCRATCH/tmp/sonata_style0/t3/job-{11794929,11794931}` (created, empty).

## 3. The S5 closing table beside the old one (production configuration, N20)

Old ref = stored q0 (`dt_refs5.json`); style-0 ref = OpenFAST q0 on the style-0 blade; ours = the stored production values of run 11790528 (`coupled.json`), NOT re-read; band 5 %, unchanged. **Origin of the new reference: "T84" = T84's flexible ladder on T84's blade (T84's number, G-Q identical); "new" = the rigid ladder of this unit on the adopted blade; "mixed" = T84 flexible + new rigid.**

| id | row | old ref | style-0 ref (+- unc) | origin | ours | rel old -> new | verdict old -> new |
|---|---|---|---|---|---|---|---|
| P1 | mean power MW | 15.2548 | 15.2624 (1e-4) | T84 | 15.2348 | -0.13 -> -0.18 % | PASS -> PASS |
| P2 | mean torque MN m | 19.2689 | 19.2784 (1e-4) | T84 | 19.2436 | -0.13 -> -0.18 % | PASS -> PASS |
| P3 | mean thrust MN | 2.18146 | 2.17676 (2e-5) | T84 | 2.22321 | +1.91 -> +2.13 % | PASS -> PASS |
| R1 | rigid power MW | 15.8842 | 15.8842 (2e-4) | **new** | 15.8307 | -0.337 -> -0.337 % | PASS -> PASS |
| R2 | rigid torque MN m | 20.0639 | 20.0639 (3e-4) | **new** | 19.9963 | -0.337 -> -0.337 % | PASS -> PASS |
| R3 | rigid thrust MN | 2.48377 | 2.48375 (5e-6) | **new** | 2.48896 | +0.209 -> +0.210 % | PASS -> PASS |
| D1 | flex-minus-rigid power, % (nodal) | -3.96183 | -3.91418 (1.3e-3) | mixed | -4.3363 | +9.45 -> +10.78 % | RED -> RED |
| D1 diag | CCBlade integral | -3.96183 | -3.91418 | mixed | -3.76409 | -4.99 -> -3.83 % | PASS -> PASS |
| D2 | torque delta, % (nodal) | -3.96182 | -3.91418 (1.3e-3) | mixed | -4.33554 | +9.43 -> +10.76 % | RED -> RED |
| D2 diag | CCBlade integral | -3.96182 | -3.91418 | mixed | -3.76409 | -4.99 -> -3.83 % | PASS -> PASS |
| D3 | thrust delta, % (nodal) | -12.1715 | -12.3596 (6e-4) | mixed | -11.1594 | -8.31 -> -9.71 % | RED -> RED |
| D3 diag | CCBlade integral | -12.1715 | -12.3596 | mixed | -10.6771 | -12.28 -> -13.61 % | RED -> RED |
| **F1** | tip flap m | 14.9992 | 14.1509 (8e-4) | T84 | 14.1195 | -5.86 -> **-0.22 %** | **RED -> PASS** |
| **E1** | tip edge m | -1.56022 | -1.47604 (9e-5) | T84 | -1.42548 | -8.64 -> **-3.43 %** | **RED -> PASS** |
| W1 | twist 0.6 R deg | -0.908093 | -0.939519 (4e-4) | T84 | -0.394635 | -56.54 -> -58.00 % | RED -> RED |
| W2 | twist 0.8 R deg | -2.40714 | -2.51415 (3e-4) | T84 | -2.18626 | -9.18 -> -13.04 % | RED -> RED |
| W3 | twist 0.95 R deg | -3.67061 | -3.79341 (8e-4) | T84 | -4.32249 | +17.76 -> +13.95 % | RED -> RED |

Caption (printed in `closing_table.md` too): the reference blade carries the declared uncertainty of T2: EI_edge is not mesh-converged at eta 0.45-0.50 (about +2 % from SONATA mesh 400 to 500), the eta 0.1 section scatters run to run (K 1.26e-5), the net mesh excess in the mass is within 0.5 % at 22 of 26 stations (eta 0.10 +1.65 %, 0.20 +1.21 %). **Everything is one mesh: the N20 shell field and SONATA mesh 400; nothing in the table is mesh-converged.** The W rows are not in the asymptotic regime in DT (observed orders 0.20 / 0.57 / 0.29, T84).

Other three configurations (`closing_table.md` section 3): verdict changes only RED -> PASS at F1 follower (-2.29 %) and E1 in box_skin (-0.33 %), follower (-2.69 %) and both (+0.41 %); F1 box_skin / both stay PASS (box_skin +4.84 %, **0.164 pp from the 5 % line**); every D, W row stays RED in all four, R and P stay PASS.

## 4. Which rows changed verdict, and why

Two rows, F1 and E1, RED -> PASS. **Ours did not change** (stored run); only the reference moved: the style-0 blade is stiffer (EI_flap +8 %, EI_edge +5 % in the 0.25-0.65 mean, T84), so OpenFAST's own tip flap / edge fall by 5.66 % / 5.40 % (the q0 shift column of `closing_table.md`: -5.656 % / -5.395 %), and the relative difference moves +5.64 pp (F1) / +5.21 pp (E1). The gap of the shell to the reference decomposes (T84, T84's blade, BeamDyn standalone on the same N20 loads; **not re-run on the adopted blade**): F1 `-0.0314 m = linear -0.335 m + nonlinear +0.280 m + closure +0.023 m` (the old blade: -1.134 + 0.331 - 0.077 = -0.880 m, T84 RESULT section 3): **F1 closes by cancellation of a linear -0.335 m term (-2.23 % of the old q0, the residual beyond the +-2 % line that T84 left unattributed) and a nonlinear +0.280 m term; the linear term has not vanished.** E1: `+0.0506 m = linear -0.016 + nonlinear +0.043 + closure +0.024 m` (no large linear term to cancel; E1's nonlinear term is the largest).

Rows that stay RED, with the gap (ours - reference): D1 -0.422 pp, D2 -0.421 pp, D3 +1.200 pp (nodal; by the S5 text rule all three are "resolved", gap > 0.2 pp, and RED by the old table's band reading); W1 +0.545 deg, W2 +0.328 deg, W3 -0.529 deg. The CCBlade-integral diagnostics of D1 / D2 (+0.150 pp, within the 0.2 pp "not resolved" line, as before at +0.198 pp) stay PASS; D3's stays RED (+1.683 pp). R, P rows move <= 0.22 pp of relative difference, verdict unchanged. W1 / W2 move away from OpenFAST (-56.54 -> -58.00, -9.18 -> -13.04 %), W3 toward it (+17.76 -> +13.95 %), as T84 found. **No verdict moves in D1-D3, W1-W3, P1-P3, R1-R3.** Where the D references moved: from the flexible run (T84's blade) +0.0477 / +0.0477 / -0.1889 pp, from the rigid mass -0.0001 / -0.0001 / +0.0007 pp (exactly additive, `closing_table.md` section 2).

## 5. Per row: T84's number or newly measured, and the adopted-vs-T84 blade difference (measured from X1)

* **T84's numbers** (flexible ladder on T84's blade, identical by G-Q): P1-P3, F1, E1, W1-W3 (references and their uncertainties); D1-D3 references are T84's flexible ladder against the NEW rigid ladder (mixed: they differ from T84's own D rows by the rigid-mass term above, D1 +10.79 -> +10.78 %, D3 -9.72 -> -9.71 %). **Newly measured here**: R1-R3 (rigid ladder), the DT 0.01 references of C03, and the X1 / K0 / K1 runs.
* **The adopted blade differs from T84's only at eta 0.1 (K 9.3e-6, M 1.0e-6; eta 0.2 by 5e-14). Measured, not assumed zero** (X1, flexible DT 0.01, adopted blade, 7-digit deck, vs T84's stored run of the same deck; K1 shows the machinery reproduces bit for bit): power +3.5e-6 %, torque +4.6e-6 %, thrust +1.6e-6 %, tip flap -5.2e-5 %, tip edge -8.0e-5 %, twist 0.6 / 0.8 / 0.95 R +3.3e-5 / +5.3e-6 / +1.5e-5 %, delta references <= 4.4e-6 pp. Nonzero (the files differ from line 3 of the data), and applied to every q0 as an ESTIMATE (it assumes the relative effect at q0 equals the one at DT 0.01) it changes **no verdict**: the smallest margin to the band over the four configurations is 0.164 pp (F1 box_skin), eight orders above the effect. Label: D-labelled estimate, not a measurement on the adopted blade's ladder (no flexible ladder was run on it).

## 6. The stored-reference columns (C03, DT 0.01, 4-digit decks; resolution about 0.03 %, rigid 0.02 %)

Reads on the adopted blade beside the old stored values (`closing_table.md` section 5): P1-P3 -0.50 -> -0.48, -0.50 -> -0.48, +1.78 -> +2.03 %; F1 -6.09 -> -0.43 % (RED -> PASS), E1 -9.00 -> -3.75 % (RED -> PASS); every other row keeps its verdict (D1 +59.07 -> +58.04 %, D3 -5.27 -> -6.96 % RED; W RED; R1-R3 unchanged 15.74 / 19.88 / 2.476, the rigid DT 0.01 values at 4 digits are blade-independent to the format). The same two rows move in the stored reference as in q0.

## 7. D11: the T74 budget recomputed on the corrected references (a read; `closing_table.md` section 6, `closing_table.json` `budget`)

`u_row` of every row is a property of our run and is kept; the gap and the reference's uncertainty are the new ones; resolution `gap / sqrt(u_row^2 + u_ref^2)` against 2. **No row of the four configurations changes class** (resolved -> resolved everywhere; the smallest |ratio| over the 68 rows is 12.1, E1 box_skin (was 221), then E1 both 15.3, F1 production 23.9 (gap -0.0314 m against u_row 0.00106 m and u_ref 0.00078 m, was -745); production E1 123 (was 324), W1 1447, W2 877, W3 680, D1 -243, D3 +1813). The S5 0.2 pp rule: D1-D3 nodal are "resolved" before and after; the D1 / D2 CCBlade diagnostics are "not resolved" before (+0.198) and after (+0.150). The new reference uncertainties are: deltas 0.0013 / 0.0006 / 0.0013 pp (were 0.0011 / 0.0005 / 0.0011), W rows 3.6e-4 / 3.3e-4 / 7.5e-4 deg (were 8e-6 / 3e-5 / 6e-7 deg; the T84 twist ladders are not in the asymptotic regime, observed orders 0.20 / 0.57 / 0.29, so these uncertainties are the difference of two extrapolations, not a convergence statement).

## 8. Reading, stated plainly

* The style-0 reference turns the two flexible tip rows (F1, E1) from RED to PASS in the production configuration (and E1 in every configuration, F1 in the follower one); it changes no other verdict; D1-D3 (nodal) and W1-W3 stay RED, with the same signs and gaps of the same size as against the old q0 (T84 saw the same).
* F1 closes at -0.22 % **by cancellation** of the linear (-0.335 m) and nonlinear (+0.280 m) terms (the residual linear term of 2.23 % beyond the +-2 % line stays unattributed); and F1 box_skin sits 0.164 pp inside the band. A PASS here is a reading against a reference that carries the declared uncertainty (EI_edge about +2 % at eta 0.45-0.50, mass mesh excess 1-2 % at eta 0.10 / 0.20) on ONE mesh (N20 field, SONATA mesh 400); it is not a mesh-converged closure and does not settle whether the style-0 table becomes the reference blade.
* Nothing in this unit decides the production twist estimator, the follower direction, the linear-shell limit or the adoption of the style-0 table (user's).

## 9. Not done / limits

* No flexible ladder on the adopted blade (T84's D01-D06 stand as T84's; the adopted-vs-T84 effect is measured at DT 0.01 only and applied as an estimate). No BeamDyn standalone on the adopted blade (the terms of section 4 are T84's; T4 holds D10). No re-measurement of our shell field, no N30. The `loose` (ModCoupling 1) and `nosweep` / `ua*` references of T44 and the 107 `fc143a7d` rigid decks (N07) are not re-run; whether those decks run BeamDyn stays untabulated.
* Additions beyond the task line, each with its reason (README section 1): X1 (the q0 difference of the blade replicate had to be measured, C03 at 4 digits cannot resolve it), K0 and K1 (controls: a re-run reproduces a stored run), the per-configuration colours, the D-rule line and the D11 table.
* The tool (`tools/sonata_style0_t3.py`) was extended AFTER the jobs only to add `e1_note` (test first, 23 tests) and a label; `table` was re-run with `--overwrite` (derived product; the first rendering differed only by that note and label).
* Stray file: `logs/sonata_style0/t3/README.sha256.tmp` (the first, unstamped hash line; the tooling forbids deleting it; `README.sha256` is the record).
* Scratch left: `$SCRATCH/tmp/sonata_style0/t3` (1.7 GB, run directories and `gates/t3_oldblade`).
