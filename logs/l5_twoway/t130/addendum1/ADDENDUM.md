# L5 T130 ADDENDUM 1: the three findings and the unexercised item of the independent verification (L291), 2026-12-26

`RESULT.md`, `README.md`, `result.json` and `tables.md` of `logs/l5_twoway/t130/` are NOT edited (they stay as verified; sha256 at the end). This file stands beside them.
Rule: `logs/l5_twoway/t93/RULE.md`, UNCHANGED, sha256 `93411299...0449ae` = `rule.sha256` (checked by the tool at every start and by the job).
No band, class, rule or tolerance is defined here; every threshold is RULE 2's eps of the row as `result.json` stores it. Nothing is committed. The declaration of a
formulation limit is the user's; nothing here declares one.

**Every number below**: gmsh chord-scaled mesher with the corrected trailing-edge fill (f7f18809); N20 = run `cut_n20-11800099`, N30 = run `cut_n30-11800097`; section twist read
by the runs with `flat_cut`; reference OpenFAST BeamDyn style 0R; D1 / D2 torque and power, D3 thrust in the NODAL definition (resultants at X + U), except the twin terms of D3
(F-nl, I-read, U-inst, U-rest, channel effects), which are in AeroDyn's channels; pp of rigid; W2 in deg, mesh sense. N20 terms against the N20 gap, N30 terms against the N30 gap.
Two meshes are a difference, not a convergence proof.

Products (all under `logs/l5_twoway/t130/addendum1/`): `readings.md` / `readings.json` (RULE 5 clause by clause), `predictions.json`, `residual.md` / `residual.json`,
`rerun_n30/n30/{field.json, replay.json, shell.log}`, `rerun_compare.json`, `rerun_n30.sbatch`, `rerun_n30_shell.py`, `job-t130a1_shell-11800926.out`, `tests_green.out`.
Tool `tools/l5tw_t130_addendum.py` (imports `tools/l5tw_t130_terms.py`, edits nothing), test `tests/tools/test_l5tw_t130_addendum.py`.

## 1. Finding 1: the two readings, side by side

Reading D = RULE 5 with every tier-M term (the driver as written). Reading S = RULE 3 taken literally ("the pair is never counted as carrying the gap"): a tier-M member of a
cancelling pair enters neither c nor i*. Clause 4a's "none is F" is read on all the pieces of the gap, as the rule words it. Each cell is the FIRST clause that holds; the
conditions that fail are named. Full condition tables: `readings.md`.

| row | reading | N20 | N30 |
|---|---|---|---|
| W2 (g +0.5923 / +0.6120 deg, eps 0.0572) | D | **PARTLY** (clause 3): c = F-nl +0.3613 = 61 % of g; abs(g - c) 0.2309 | **PARTLY** (clause 3): c = +0.3533 = 58 %; abs(g - c) 0.2587 |
| | S | **no clause fits** | **no clause fits** |
| D1 = D2 (g -0.2985 / -0.2804 pp; D2 -0.2977 / -0.2796; eps 0.2) | D | **OPEN DEFECT (implementation)**, the driver label only (clause 2): i* = abs(I-dir) 1.9257, c_same 0 | the same: i* 1.9267 |
| | S | **NOT DECIDABLE FROM STORED DATA** (clause 4b) | the same |
| D3 WITHOUT the twins (g +1.6358 / +1.6732 pp, eps 0.2) | D and S | **NOT DECIDABLE FROM STORED DATA** (4b): c = F-aero +0.0104, abs(g - c) 1.6254; U-def +2.1109 undivided | the same: c +0.0161, abs(g - c) 1.6571; U-def +2.1442 |
| D3 WITH the V-a / V-b twins | D | **PARTLY** (clause 3): c = F-aero + F-nl = +1.8686 = 1.142 of g; **abs(g - c) 0.2328 > 0.2** | **PARTLY** (clause 3): c = +1.8266 = 1.092 of g; **abs(g - c) 0.1534 <= 0.2** |
| | S | **NOT DECIDABLE FROM STORED DATA** (4b): c = F-aero +0.0104 | the same: c +0.0161 |

**W2.** Terms N20 / N30: I-read -0.1174 / -0.0894, U-lin +0.3710 / +0.3965, F-nl +0.3613 / +0.3533, U-clo -0.0227 / -0.0483.
* Reading D: clause 1 fails on three conditions (abs(g - c) 0.2309 / 0.2587 against eps 0.0572; hidden non-F terms I-read and U-lin; cancelling pairs); clause 2 fails (no I term has
  the sign of g: i* = 0); clause 3 holds (c_same +0.3613 / +0.3533 > eps): PARTLY, remainder +0.2309 / +0.2587 deg not attributed.
* Reading S: I-read is above eps on both meshes (0.1174 / 0.0894 against 0.0572) and opposite in sign to U-lin and to F-nl: two cancelling pairs, (I-read, U-lin) and (I-read, F-nl).
  With the three members not counted c = 0 and i* = 0, so clause 1 fails (sign, closeness, pair), clause 2 fails (i* = 0), clause 3 fails (c_same = 0), clause 4a fails on "none is F"
  (F-nl is a piece of the gap), clause 4b fails (every piece is measured at tier M; the sum residual is 0). **No clause fits.** The string "OPEN DEFECT (remainder)" that
  `classify(strict=True)` stores for this row in `result.json` is the artefact RESULT.md section 3 statement 2 already names; it is not a class.

**D1 = D2.** Terms N20 / N30: I-hand +0.0220 / +0.0224, I-dir -1.9257 / -1.9267, F-ax +0.4089 / +0.4098 (guard failed), U +0.7599 / +0.7655, U-def +0.4363 / +0.4486.
* Reading D: clause 1 fails (c = F-ax has the sign opposite to g, so c_same = 0; abs(g - c) 0.7075 / 0.6902; hidden I-dir, U, U-def; pairs); clause 2 holds as written, because I-dir is
  a tier-M I term of the sign of g above eps and 1.9257 / 1.9267 >= 0. This is the by-name label the parent withdrew as a conclusion in L213; nothing here reinstates it.
* Reading S (the literal class): I-dir pairs with F-ax, with U and with U-def (each above 0.2 pp and of the opposite sign), so none of the four is counted: c = 0, i* = 0 (I-hand is
  below eps and of the wrong sign). Clauses 1, 2, 3 fail; 4a fails (U and U-def are not divided by a stored measurement; F-ax is F; an F candidate is named); 4b holds:
  **NOT DECIDABLE FROM STORED DATA** (L291 words this "CANNOT DECIDE"). With F-ax treated as missing (U = +1.1689 / +1.1753) both readings return the same two classes.

**D3 without the twins** (terms I-hand -0.0079 / -0.0078, I-dir -0.4776 / -0.4793, F-aero +0.0104 / +0.0161, U-def +2.1109 / +2.1442): clause 1 fails (abs(g - c) 1.6254 / 1.6571),
clause 2 fails (i* = 0: I-dir has the opposite sign), clause 3 fails (c_same 0.0104 / 0.0161 <= 0.2), 4a fails (U-def undivided; F-aero is F), 4b holds, in both readings.
This is the reading that ignores the twins T93 named as the deciding measurement and T130 ran (jobs 11800877); it is given because L290's task line gave it alone.

**D3 with the twins** (terms as above without U-def, plus F-nl +1.8582 / +1.8105, I-read -1.8516 / -1.5727, U-inst -0.1731 / -0.1731, U-rest +2.2775 / +2.0796):
* Reading D: clause 1, N20: fails on THREE conditions: abs(g - c) = 0.2328 > 0.2; hidden non-F terms (I-dir, I-read, U-rest); cancelling pairs. Clause 1, **N30: sign(c) = sign(g)
  holds, abs(g - c) = 0.1534 <= 0.2 HOLDS, every F term is tier M holds; it fails on exactly TWO conditions: the hidden non-F terms (I-dir -0.4793, I-read -1.5727, U-rest +2.0796)
  and the cancelling pairs** ((I-dir, F-nl), (I-dir, U-rest), (F-nl, I-read), (I-read, U-rest)). Clause 2 fails on both meshes (no I term has the sign of g). Clause 3 holds:
  PARTLY, share 1.142 / 1.092 of g, remainder g - c_same = -0.2328 / -0.1534 pp. The closeness at N30 is the sum F-aero + F-nl landing near g; F-nl is a member of a pair there
  (pair net I-read + F-nl = +0.0066 at N20, +0.2377 at N30).
* Reading S: I-dir, F-nl, I-read and U-rest are all pair members and are not counted; c = F-aero +0.0104 / +0.0161. Clause 1 fails (abs(g - c) 1.6254 / 1.6571; pairs), 2 fails, 3 fails,
  4a fails (U-rest +2.2775 / +2.0796 is above eps and not divided; F pieces exist), 4b holds: NOT DECIDABLE FROM STORED DATA.

Neither reading makes any row FORMULATION LIMIT on either mesh. No class differs between N20 and N30 in either reading; what differs is which conditions of clause 1 fail for D3
with the twins (three at N20, two at N30). Which reading is the class of record is not decided here.

## 2. Finding 2: RULE 5 clause 4b, the ONE missing measurement of each row, written before anybody runs it. NOT RUN.

### 2.1 D3 (clause 4b in Reading S with the twins; the piece: U-rest +2.2775 / +2.0796 pp, N20 / N30, AeroDyn's channels)

* **The measurement**: one more fixed-geometry OpenFAST twin per mesh, **V-c** = our field (N20 / N30 mean field, `flat_cut`) with the twist channel replaced by the BeamDyn LINEAR
  twist of the 0R blade under that field's own loads (the `t64_all_lin` profile of `t130/<tag>/bd_R.json`, the BDlin of the W rows, mapped to the AeroDyn nodes as V-b's increment
  is); flap, edge, axial ours. It reads U-lin of D3 = D3(V-a) - D3(V-c): the linear section difference (box_skin read - BDlin) in AeroDyn's frame, the term T93b's own closing
  note names as not separated ("a twin run with BeamDyn LINEAR's twist would test the linear-section reading").
* **Prediction** (arithmetic on stored twin effects, `predictions.json`; additivity of twist increments in AeroDyn's frame, measured to 0.002 / 0.003 pp on the channels and
  0.020 / 0.016 pp on V-ab): dD3(V-c) = effect(twist) - effect(V-b) - s4, where s4 is the step from the BeamDyn nonlinear twist to the reference twist of the twins.
  With s4 = 0: **dD3(V-c) = -0.538 (N20) / -0.619 (N30) pp; U-lin(D3) = +2.390 / +2.192 pp; what is left of U-rest = -0.112 / -0.113 pp.**
  s4 is not zero by construction: it holds the W closure (U-clo) and the style-2 residual of section 3, whose whole worth is estimated at -0.30 to -0.34 pp. With that estimate
  as s4: dD3(V-c) = -0.23 to -0.20 / -0.31 to -0.28, U-lin(D3) = +2.05 to +2.09 / +1.85 to +1.89, left of U-rest = +0.19 to +0.23 on both meshes.
  **Predicted: U-lin(D3) between +2.05 and +2.39 pp (N20) and between +1.85 and +2.19 pp (N30), the same sign as g and larger than g; the rest of U-rest between -0.11 and +0.23 pp.
  The prediction does not say on which side of 0.2 pp the rest falls.** Assumed and named: the flap and edge increments of V-b carry nothing (the whole flap and edge channel swaps
  are worth +0.023 / +0.024 and +0.009 / +0.009 pp).
* **What it can and cannot decide under the rule as written**: U-lin is kind U by name (RULE 3: "the linear section difference (shell comparator read - BDlin)"), so no outcome
  adds to c. Reading D stays PARTLY (clause 3 does not depend on it) and clause 1 stays blocked by the hidden terms and the pairs. Reading S: if the rest of U-rest and U-inst
  (-0.173) are both within 0.2 pp, every piece is measured and the ground of 4b is gone, and then no clause fits (4a asks that none of the pieces is F); if the rest exceeds 0.2 pp,
  4b stays. It cannot make the row a FORMULATION LIMIT.
* **Cost**: one `sequana_cpu_dev` job with 2 tasks (one twin per mesh), 262 s of wall per twin as measured (job 11800877: 18 twins in parallel, 5 min 07 s elapsed), about 6 min;
  the deck step and `analyze` on the login node, seconds; about 0.23 GB of scratch (18 twins hold 2.1 GB). No coupled run, no shell solve. It needs one more variant in the deck
  step of `tools/l5tw_t130_terms.py` (not written). The same two runs give the same term for D1 at no cost (D1: U-rest +1.003 / +0.883 pp, not classed by T93b).

### 2.2 D1 = D2, Reading S (clause 4b; the piece: U = follower - AeroDyn - F-ax = +0.7599 / +0.7655 pp, N20 / N30, nodal)

* **The measurement**: the static replay of the SAME mean field of each run (N20 / N30, `flat_cut`, 24 azimuths, nodal at X + U, flexible and rigid in the same option state) in
  the four option states of T107: dead, follower direction, moment axis, both (`bem.deformed_load_direction`, `bem.deformed_moment_axis`; the snapshot 137b3dff carries both keys).
  It gives the term RULE 3 names and no stored product of T130 holds: **I-mp** ("Tp direction / Mp axis (partial follower), whenever a value exists") = D1(follower direction) -
  D1(direction + axis), and with it U = [D1(direction + axis) - AeroDyn on the same field] - F-ax. T130's replay ran the direction key alone (RESULT.md section 6).
* **Prediction** (`predictions.json`): the axis step of D1 is carried from T107's replay (-0.561 pp on its own field, -0.567 on the predecessor field; N20 only, pre-fix mesher,
  ring read: tier D for these fields), the same on both meshes; the axis step of D3 is 0.0 (T107 measured 2e-14). **I-mp = +0.56 pp; U falls from +0.760 / +0.766 to +0.199 (N20) /
  +0.205 (N30) pp: at the resolution; the prediction does not say on which side of 0.2 pp it falls.** D3's terms do not move.
* **What it can and cannot decide under the rule as written**: I-mp would be a tier-M I term of the sign opposite to g and above eps, a further pair partner of I-dir. Reading D
  stays OPEN DEFECT (implementation) by clause 2 (i* is I-dir, unchanged). Reading S: 4b stays while any piece above 0.2 pp is not divided, and U-def (+0.4363 / +0.4486) is such a
  piece for D1 whatever U does (the twins divide it only down to U-rest +1.003 / +0.883, see 2.1); if U lands within 0.2 pp, U stops being a ground of 4b. Not covered by this
  measurement: F-ax in follower mode and F-ax with a passing strip-identity guard (RESULT.md section 6).
* **Cost**: one `sequana_cpu_dev` job, 2 processes (one per mesh), no OpenFAST, no coupled run. Wall from the timings of job 11800926 (N30, this addendum): mesh build 234 s,
  one `flat_cut` participant 215 s, 22 s per replay cell, 8 cells: about 10.5 min for N30, less for N20; T107's own replay took 232 s on N20. `tools/l5tw_t107_replay.py` takes
  `--run` / `--means` / `--out`; its gates carry references of the pre-fix field and were not checked against a T126 field.
* **T129 is NOT this measurement.** T129 (jobs 11800866 / 11800867, in flight; not read here) is a COUPLED run with both keys on. (a) RULE 4.1 defines every bracket of the D rows
  on our mean field ("ours dead - ours follower (same field)"): T129 produces another field and therefore another row value and another gap, not a division of the piece U of the
  T126 rows. T107 measured that the field moves with the keys: its dead cell sat +0.299 (D1) / +0.390 (D3) pp above the predecessor field's, and the coupled axis shift was
  -0.303 pp against the replay's -0.567. (b) Both keys are switched together, so the run alone does not separate I-mp from I-dir. What T129 does give is the coupled shift of the
  rows (item 22 of T130's inventory, decision (ii)) and a new mean field on which this same four-state replay could be repeated.

## 3. Finding 3: the unlabelled input, the style-2 twist residual (T93b addendum 2, tier D)

* **Where it enters**: `tools/l5tw_t130_terms.py` `cmd_decks` builds the reference field as `SW.reference_field(SW.REF_FLEX["A"], SW.style2_twist_residual())`. The 0R OpenFAST
  run carries no AeroDyn `Theta`, so the reference twist of the twins is the reconstruction `-RDzr / cos(atan(d flap / dz)) + e_s2(z)`, with
  `e_s2 = (Theta - BlTwist) - (-RDzr / cos(...))` measured on the stored STYLE-2 run and added unchanged to the 0R field. It is in the twist channel of the `twist` and `all` twins
  and in no other deck. Checked on the stored products of both meshes: the `twist` and `all` fields of `fields.json` equal the reference twist with the residual to 0.0 deg; the
  twist of the `flap`, `edge`, `axial` fields equals that of `none` to 0.0; BlTwist(`twist` deck) - BlTwist(`none` deck) equals the field difference to 7e-15 deg and the `all` deck
  carries the same twist as the `twist` deck. The profile is reference-side: identical on N20 and N30.
* **Size per station** (BEM sense, deg, 50 AeroDyn nodes; every node in `residual.md`): maximum **0.0729 at z = 83.6 m** (r/R 0.724); **0.0589 at 0.6 R, 0.0659 at 0.8 R,
  0.0172 at 0.95 R**; rms 0.041; positive from z = 19 m to the tip, within +-0.005 inboard of that (minimum -0.0020 at z = 16.7 m). At z = 28.7 / 43.0 / 57.3 / 71.6 / 86.0 / 100.3 / 114.6 m:
  +0.006 / +0.020 / +0.041 / +0.064 / +0.072 / +0.053 / +0.005. It is 8.2 % (N20) / 8.1 % (N30) of the largest twist change the `twist` twin imposes.
* **Terms it CAN move**, all by the same amount d = [D(`twist` or `all` with the residual) - D(without it)]: the twist-channel effect (D3 -2.396 / -2.430; D1 -0.813 / -0.826) and the
  `all` effect (D3 -2.284 / -2.317) by +d; **U-inst** (D3 -0.173) by +d; **U-rest** (D3 +2.278 / +2.080) by -d; the control C1 (D3 delta_twin -0.217 against 0.2) by +d.
  U-inst + U-rest does not move: the residual shifts the split between the two, not their sum.
* **Bound** (tier D, not a measurement: no twin was run without the residual). A kernel k(z), linear in z, fitted on the two twist-only twins of one mesh (`twist`, V-a) and
  applied to e_s2: **d(D3) = -0.305 pp** from the N20 fit and from the N30 fit; a quadratic kernel on the four twist-only twins gives -0.340. The N20 kernel predicts the N30 twins
  to 0.002 pp (`twist`) and 0.029 pp (V-a), the N30 kernel the N20 twins to 0.002 and 0.036 pp. **The whole residual is worth -0.30 to -0.34 pp of D3 and -0.11 to -0.21 pp of D1**
  (D1 cross-check 0.003 pp on `twist`, 0.09 / 0.11 pp on V-a; D1 is not additive, RESULT.md section 2). A bound that needs no fitted sign of the residual, max(abs(e)) x integral
  of abs(k): 0.52 pp of D3 with the linear kernel (1.37 with the quadratic one). A bound free of a kernel assumption is NOT SHOWN.
  That is the worth of the WHOLE correction. What is uncertain in it is its transfer from the style-2 blade to 0R, which T93b estimated at 10 % (0.007 deg, tier G, not re-derived
  here): 0.03 pp of D3 with these kernels.
* **Consequences, stated and not classed**: with the residual removed altogether, U-rest of D3 would be about +1.94 to +1.97 (N20) / +1.74 to +1.77 (N30), still above 0.2 pp and
  larger than the gap: no clause of section 1 changes. U-inst would be about +0.13 to +0.17. C1 fails by 0.017 pp, which is smaller than the 0.03 pp transfer uncertainty of this
  input: C1's pass or fail is not resolved against it.
* **Terms it CANNOT move**: the gap of any row (coupled run against q0); **F-nl** (V-b - none) and **I-read** (V-a - none) and V-ab, whose fields are built from our field, the
  box_skin read and the BeamDyn standalone increments only; the flap, edge and axial channel effects; I-hand, I-dir, F-ax, U, F-aero, U-def (replay, lever, the `none` twin and q0);
  every W term (the W rows use no twin).

## 4. Unexercised item: the committed `cmd_shell` re-run for N30

* Job **11800926** (`sequana_cpu_dev`, `--ntasks=4`, submitted at the first attempt, COMPLETED 0:0, elapsed 17 min 45 s), script `addendum1/rerun_n30.sbatch` (the equivalent of
  `scripts/slurm/l5_t130_read.sbatch` STEP=shell TAGS=n30 with the outputs redirected by `addendum1/rerun_n30_shell.py`: `OUT` -> `addendum1/rerun_n30`). The job log prints the tool's
  sha256 `1a634d46...` (the committed revision; the stored N30 products came from `86828c30...`), the snapshot 137b3dff with its SHA256 list checked, the import proof from the
  snapshot, no mesher override in the environment, mesh parameters `chord_divisions: 30`, 70681 nodes. TMPDIR `$SCRATCH/tmp/l5_t130/job-11800926`.
* The stored `logs/l5_twoway/t130/n30/field.json` and `replay.json` were not written (mtime 10:45 before and after).
* **Comparison with the stored products** (`rerun_compare.json`): `field.json`, 533 numbers, **largest relative difference 3.2e-13** (box_skin profile, strip 13; largest absolute
  4.7e-13 deg); `replay.json`, 149 numbers, **largest relative difference 1.5e-14** (D1 follower; largest absolute 1.5e-8 N m on a torque of 2.0e7); no structural or non-numeric
  difference. The fallback WARNING lines are identical (`flat_cut`: strip 0; box_skin: strips 0-3, 48-52). The N30 shell products do not depend on the later edit of `cmd_shell`,
  to round-off. With L291's N20 re-run (3e-13) both meshes are now exercised with the committed tool.

## 5. Checks, deviations, NOT SHOWN

* Tests: `tests/tools/test_l5tw_t130_addendum.py`, 10 passed; with `test_l5tw_t130_terms.py` 41 passed (`tests_green.out`). They were written AFTER the tool: no RED was observed
  for them. One of them holds the stored rows to the classes of section 1 and to the driver's stored output for every case except W2 Reading S (the named artefact). ruff clean.
* `scripts/check.sh quick` (smoke gate, says nothing about physics; chosen because only a tool and its test were added): 75 passed, 1 xfailed, OK (`logs/check/quick-20261226T132307.log`).
* The clause tables of `readings.md` reproduce L291's hand values: W2 abs(g - F) 0.231 / 0.259, D3 N30 abs(g - c) 0.153, the residual 0.073 maximum and 0.066 at 0.8 R.
* Scratch: nothing added beyond 8 kB; group usage 1.861 T of 2 T. The T129 / T131 jobs and products were not touched and their results were not read.
* NOT SHOWN: which of Reading D and Reading S is the class of record; the two measurements of section 2 (not run; their predictions are arithmetic on stored numbers, tier D);
  the worth of the style-2 residual by a measurement (no twin without it), a kernel-free bound, and its transfer error to 0R beyond T93b's tier-G 10 %; RULE 6 effects, the
  order-dependent flag, mesh convergence of any term, what U-lin and U-rest are, F-ax with a passing guard and in follower mode, the complete follower (T129): as in L290 / L291.
* Independent verification of this addendum: none.

sha256 of the files this addendum leaves as they were: `RESULT.md` f5c8dbb8..., `README.md` dfd1749b..., `result.json` 3a210f76..., `tables.md` e684e949... (no difference against HEAD).
