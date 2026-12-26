# L5 T130 ADDENDUM 2: the two measurements named under RULE 5 clause 4b, run and set against their written predictions (2026-12-26)

Predictions: `logs/l5_twoway/t130/addendum1/ADDENDUM.md` section 2, sha256 `0b47cca6...cf1de`, hashed at 13:26:56 (`addendum1/preset_sha256.txt`; equal to the blob of commit
4fc39977), not edited since (sha256 re-checked after the job: the same). Method and judging criteria: `addendum2/README.md`, sha256 `3ea746fb...4cc`, hashed at 13:30:13
(`preset_sha256.txt`), the second before the submission; the job log prints both hashes and the tool's (`e9876354...`, unchanged since).
Rule: `logs/l5_twoway/t93/RULE.md` UNCHANGED (sha256 `93411299...0449ae`, checked by the tool and by the job). No band, class, rule or tolerance is defined here. Nothing is
committed. `RESULT.md`, `README.md`, `result.json`, `tables.md` and `addendum1/` are not edited. The declaration of a formulation limit is the user's.

**Every number below**: corrected mesher (f7f18809); N20 = run `cut_n20-11800099`, N30 = run `cut_n30-11800097`; mean field `logs/l5_twoway/t128/cut_n{20,30}/long/means.npz`;
section twist read by the runs with `flat_cut`; code = the frozen T126 snapshot 137b3dff (import proof in the job log); reference OpenFAST BeamDyn style 0R; pp of rigid.
D1 / D2 (torque, power) and the replay terms in the NODAL definition (resultants at X + U); the twin terms of D3 (F-nl, I-read, U-inst, U-lin, U-rest) in AeroDyn's channels.
N20 terms against the N20 gap, N30 against the N30 gap. Two meshes are a difference, not a convergence proof.

## 1. Job

**11800930**, `sequana_cpu_dev`, `--ntasks=6`, `scripts/slurm/l5_t130_add2.sbatch`, submitted at the first attempt (no `AssocMaxSubmitJobLimit` refusal), **COMPLETED 0:0**, elapsed
8 min 47 s: two replay processes and four OpenFAST twins in parallel, all six rc 0. TMPDIR `$SCRATCH/tmp/l5_t130/job-11800930`. OpenFAST runs in `$SCRATCH/l5_twoway/t130_add2/`
(476 MB; group usage 1.862 T of 2 T); nothing under `$SCRATCH/l5_twoway/t130/` was written. The T129 / T131 jobs and products were not touched or read.

## 2. (a) D3: the twin V-c (twist replaced by the BeamDyn-linear twist)

**What the twist is.** `sense x rdzr`, with `rdzr` the TOTAL rotation profile (deg, mesh sense, 51 BeamDyn nodes) of the case **`t64_all_lin`** of
**`logs/l5_twoway/t130/<tag>/bd_R.json`** (job 11800875; sha256 in `<tag>/decks_vc.json`): BeamDyn standalone, LINEAR (the 1 % load case scaled back), blade
`logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat`, **under the mean nodal loads of that mesh's own T126 field** (`t128/cut_<tag>/long/means.npz`; the
label "t64" of the unchanged tools means that field). It is the profile whose station values are the BDlin of the W rows, mapped to the 50 AeroDyn nodes by `l5tw_t4_shape.shape_at`
as V-b's increment is; `sense` = -1; root 0. Flap, edge, axial are ours. No style-2 residual is in it. Deck variant: `tools/l5tw_t130_addendum.py vc-decks` (`bdlin_twist`, then
`l5tw_t93_swap.build_deck` unedited). V-c differs from `none` in the AeroDyn blade file only.

**Controls and gates.** The rebuilt `none` deck is byte-equal to the stored one (six files, both meshes) and its re-run returns the stored D1 and D3 of `t130/<tag>/twins.json`
with difference **0.0** on both meshes. The four gates of `l5tw_t130_terms.cmd_analyze` pass on the four runs (imposed Theta 0.0003 deg, net lag -0.002, window 794 samples).
The stored V-b twist equals ours + sense x (BDnl - BDlin) to 0.0 deg.

| N20 / N30, AeroDyn's channels, pp | measured | written prediction | verdict |
|---|---|---|---|
| D3(V-c) | -10.4216 / -10.5643 (D3(none) -10.3178 / -10.2845) | | |
| dD3(V-c) = D3(V-c) - D3(none) | -0.104 / -0.280 | -0.538 / -0.619 for s4 = 0 (a point, not judged) | off by +0.434 / +0.339 |
| **U-lin(D3) = D3(V-a) - D3(V-c)**, the D3 share of the linear section difference | **+1.955 / +1.853** | [+2.05, +2.39] / [+1.85, +2.19] | **N20 MISS, 0.095 below the range; N30 HIT** (0.003 above its lower end) |
| **U-rest left = U-rest - U-lin(D3)** (U-rest +2.277 / +2.080) | **+0.322 / +0.227** | [-0.11, +0.23] on both | **N20 MISS, 0.092 above the range; N30 HIT** (0.003 below its upper end) |
| side of 0.2 pp of the U-rest left | **above / above** | not predicted | |

* U-lin(D3) is 86 % (N20) / 89 % (N30) of U-rest and 1.20 / 1.11 of the gap (+1.636 / +1.673). What V-a, V-b and V-c together leave of the deformation term is +0.322 / +0.227 pp:
  above the resolution on both meshes, by 0.122 at N20 and by 0.027 at N30.
* The step the prediction called s4 (from BeamDyn nonlinear's twist to the reference twist of the twins), as the arithmetic of addendum 1 returns it
  (effect(twist) - effect(V-b) - dD3(V-c)): **-0.434 (N20) / -0.340 (N30) pp**. Addendum 1 bracketed it between 0 and the estimated worth of the style-2 residual (-0.30 to -0.34);
  N30 lands on the end of that bracket, N20 0.09 beyond it. **The cause of the N20 miss is NOT SHOWN**: s4 also holds the W closure and whatever the flap and edge increments
  of V-b carry, and no run here separates them; the same reference twist gives a step 0.095 pp different on the two meshes.
* D1 from the same two runs, LISTED, NOT CLASSED (T93b did not class D1 with the twin split): dD1(V-c) +0.487 / +0.391; U-lin(D1) = D1(V-a) - D1(V-c) = +0.909 / +0.838;
  U-rest(D1) +1.003 / +0.883 leaves +0.095 / +0.045.

## 3. (b) D1 = D2: the four-state static replay (`tools/l5tw_t107_replay.py` `run_replay`, unedited)

Case keys as built: `twist_estimator: flat_cut`, `deformed_load_direction` and `deformed_moment_axis` absent (set by the replay per state); rigid twin in the same option state.

| D1 nodal, pp (D3 nodal beside) | N20 | N30 |
|---|---|---|
| dead | -4.1625 (D3 -10.7850) | -4.1449 (D3 -10.7477) |
| follower direction | -2.2368 (D3 -10.3074) | -2.2181 (D3 -10.2684) |
| moment axis alone | -4.1558 (D3 as dead) | -4.1380 (D3 as dead) |
| direction + moment axis | -2.8080 (D3 as direction) | -2.7892 (D3 as direction) |
| steps: direction / axis on top of direction / axis alone | +1.9257 / -0.5712 / +0.0068 | +1.9267 / -0.5711 / +0.0069 |

**Control.** The dead and follower cells return the stored `t130/<tag>/replay.json` to 1.7e-13 pp (D1) and 2.3e-14 pp (D3).
T107's own gates (references of the pre-fix N20 field; stored, NOT gates of this addendum): G-dir, G-dir-D3, G-axis, G-thrust, G-rigid-moment pass on both meshes; G-off-T103
(identity with T103's stored cells) fails, as it must on another field. Rigid torque with the axis: +0.1707 % on both meshes.

| N20 / N30, nodal, pp | measured | written prediction (points) | difference | verdict against the 0.2 pp of the D rows |
|---|---|---|---|---|
| **I-mp = D1(direction) - D1(direction + axis)** | **+0.5712 / +0.5711** | +0.56 / +0.56 | +0.011 / +0.011 | **HIT / HIT** |
| **U left = U - I-mp** (U +0.7599 / +0.7655, F-ax as recorded) | **+0.1888 / +0.1944** | +0.199 / +0.205 | -0.010 / -0.011 | **HIT / HIT** |
| axis step of D3 | 0.0 / 0.0 | 0.0 | 0.0 | as predicted |
| side of 0.2 pp of the U left | **within / within** (by 0.011 / 0.006) | not predicted | | |

* The U left is inside the resolution by 0.011 (N20) and 0.006 (N30) pp. It rests on F-ax as recorded (+0.4089 / +0.4098): the lever of T128, measured in dead mode, whose
  strip-identity guard fails on both meshes (RESULT.md section 5). With F-ax treated as missing the follower remainder is +0.598 / +0.604 pp, above the resolution.
* The axis alone moves D1 by +0.007 pp; on top of the direction it moves it by -0.571: the two keys are not additive on D1 (0.578 pp of interaction). The decomposition used is
  the one written in addendum 1 (direction first, then the axis); the other order is in the table and is not used.

## 4. The two-reading table re-issued with the measured terms (RULE 5 as written; conditions in `readings2.md`)

Reading D = RULE 5 with every tier-M term; Reading S = RULE 3 literally (a tier-M member of a cancelling pair counted neither in c nor in i*); 4a's "none is F" read on all the
pieces. Each cell is the first clause that holds. New terms: D3: U-rest -> U-lin (kind U by name, tier M) + U-rest'; D1 = D2: U -> I-mp (kind I by name, tier M) + U'.
Every decomposition still sums to its gap (residual 0.0).

| row | reading | N20 | N30 | against addendum 1 |
|---|---|---|---|---|
| W2 (g +0.5923 / +0.6120 deg, eps 0.0572) | D | **PARTLY** (clause 3) | **PARTLY** (clause 3) | no new term; unchanged |
| | S | **no clause fits** | **no clause fits** | unchanged: still no clause fits |
| D1 = D2 (g -0.2985 / -0.2804 pp; eps 0.2), I-mp measured | D | **OPEN DEFECT (implementation)**, driver label only (clause 2): i* = abs(I-dir) 1.9257 | the same: i* 1.9267 | class unchanged |
| | S | **NOT DECIDABLE FROM STORED DATA** (4b) | the same | class unchanged |
| D3 without the twins (g +1.6358 / +1.6732 pp) | D and S | **NOT DECIDABLE FROM STORED DATA** (4b) | the same | no new term; unchanged |
| D3 with the twins and V-c | D | **PARTLY** (clause 3): c +1.8686 = 1.142 of g; abs(g - c) 0.2328 > 0.2 | **PARTLY** (clause 3): c +1.8266 = 1.092 of g; abs(g - c) 0.1534 <= 0.2 | class unchanged |
| | S | **NOT DECIDABLE FROM STORED DATA** (4b): U-rest' +0.3221 | the same: U-rest' +0.2270 | class unchanged |

**No class changes, in either reading, on either mesh. No row is FORMULATION LIMIT.** What the measured terms change inside the clauses:

* **D3 with the twins and V-c** (terms N20 / N30: I-hand -0.0079 / -0.0078, I-dir -0.4776 / -0.4793, F-aero +0.0104 / +0.0161, F-nl +1.8582 / +1.8105, I-read -1.8516 / -1.5727,
  U-inst -0.1731 / -0.1731, **U-lin +1.9554 / +1.8525, U-rest' +0.3221 / +0.2270**).
  Reading D: c is unchanged (U-lin is not F), so clause 3 holds as before; clause 1 fails at N20 on three conditions (abs(g - c) 0.2328; hidden non-F terms; pairs) and at N30 on
  two (hidden non-F terms; pairs; abs(g - c) 0.1534 <= 0.2 still holds). The hidden non-F terms are now I-dir, I-read, U-lin and U-rest'; U-lin joins the cancelling pairs
  (with I-dir and with I-read; six pairs in all).
  Reading S: I-dir, F-nl, I-read, U-lin and U-rest' are pair members and not counted; c = F-aero. Clauses 1, 2, 3 fail as before; 4a fails ("every piece measured": U-rest' is
  above 0.2 pp on both meshes; "none is F"); **4b still holds, on a piece that is now +0.322 / +0.227 pp instead of +2.277 / +2.080.** Addendum 1 wrote both outcomes: "if the rest
  exceeds 0.2 pp, 4b stays". It exceeds it, by 0.122 (N20) and 0.027 (N30) pp.
* **D1 = D2, I-mp measured** (terms N20 / N30: I-hand +0.0220 / +0.0224, I-dir -1.9257 / -1.9267, F-ax +0.4089 / +0.4098 (guard failed), **I-mp +0.5712 / +0.5711,
  U' +0.1888 / +0.1944**, U-def +0.4363 / +0.4486).
  Reading D: clause 2 holds as before (i* = abs(I-dir); I-mp has the sign opposite to g and does not enter i*). I-mp is a new hidden non-F term and a new pair partner of I-dir;
  U' is no longer above eps, so it is neither hidden nor a pair member. The label stays the by-name label the parent withdrew in L213.
  Reading S: pairs (I-dir, F-ax), (I-dir, I-mp), (I-dir, U-def); c = 0, i* = 0; clauses 1, 2, 3 fail; 4a fails; **4b still holds, now on U-def alone** (+0.4363 / +0.4486,
  not divided by reading; U' stopped being a ground of 4b), as addendum 1 wrote.
  With F-ax missing: U' = +0.5977 / +0.6042, above eps, hidden and a pair partner of I-dir; the same two classes.
* **W2**: neither measurement touches it; Reading S still fits no clause (4a fails on "none is F", 4b because every piece is measured).

## 5. Checks, deviations

* Tests: `tests/tools/test_l5tw_t130_addendum.py`, 16 passed (6 new for this addendum: the V-c twist, the two judging functions, the divided term lists, the Reading S outcome
  with every piece measured, the predictions of the tool against the text of the hashed ADDENDUM.md); with `test_l5tw_t130_terms.py` 47 passed (`tests_green.out`). The six new
  tests were written while the job ran, after the code: no RED was observed. ruff clean. `scripts/check.sh quick` (smoke gate, says nothing about physics; chosen because only a tool, its test and an sbatch changed): 75 passed, 1 xfailed, OK (`logs/check/quick-20261226T133933.log`).
* The decks were built before the pre-set was hashed (a deck is an input; their checks are quoted in the pre-set). No number of a run existed then.
* The verdict rule for (b) (HIT iff within the 0.2 pp of the D rows) was written in the pre-set of this addendum, not in addendum 1, which wrote points without a band.
* `judge_range` reports N30's two HITs with margins of 0.003 pp to the ends of the written ranges; the ranges were written to two decimals.

## 6. NOT SHOWN

* The cause of the N20 miss of (a), and why the step s4 differs by 0.095 pp between the meshes.
* What U-lin IS (the linear section difference between the shell's box_skin read and BeamDyn linear is now measured in D3 units, +1.955 / +1.853 pp; its origin is not: T96 / T98 /
  T101 were not repeated), and what the +0.322 / +0.227 pp left of U-rest is (closure, axial, instrument, non-additivity are not separated).
* For D1 = D2: U-def divided by reading; F-ax in follower mode and with a passing guard (the U left sits inside the resolution by 0.006 - 0.011 pp and depends on it); the other
  order of the two keys as a decomposition; the coupled effect of the complete follower (T129, not read).
* Which of Reading D and Reading S is the class of record. Mesh convergence of any term. RULE 6 effects and the order-dependent flag. A measured worth of the style-2 residual.
* Independent verification of this addendum: none.
