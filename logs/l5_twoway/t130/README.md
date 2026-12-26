# L5 T130 README: the term study of T93 repeated on the T126 fields (written 2026-12-26 BEFORE any new number is read)

Task T130 of `odd/tasks/l5-two-way.md` (S5 S12 S13 S14 S21; user decision L285 (2): "Repetir estudios de terminos" before any formulation limit is declared).
The rule is T93's `logs/l5_twoway/t93/RULE.md`, UNCHANGED: sha256 `93411299107422d187b2c6364cd79a4d0f62fd201d73315aedcdd4e99f0449ae`
checked against `rule.sha256` on 2026-12-26 (match); the tool checks it again at every start and stops if it differs.
No band, class, reference or tolerance is defined here. The declaration of a formulation limit is the user's.

## 0. What I had read before writing this file

The T128 table (`logs/l5_twoway/t128/table.md`: gaps D1 / D2 nodal -0.2985 / -0.2804 and -0.2977 / -0.2796 pp, D3 nodal +1.636 / +1.673 pp,
W1 +0.584 / +0.585 deg, W2 +0.5923 / +0.612 deg, W3 -0.3786 / -0.3643 deg, N20 / N30), L213, L216, L283, L285, S21, the T93 rule and its drivers,
the tools named below, and the head of `logs/l5_twoway/t128/cut_n{20,30}/nodal/table.json` (the coupled-run lever split as fractions of CCBlade's
torque: offset 0.00303 / 0.00297; its pp effect on D1 / D2 was NOT read). I had NOT read or computed: any box_skin read, any BeamDyn number,
any replay, any AeroDyn twin on a T126 field, or any class.

## 1. Rows, meshes, definitions (stated for every number below)

* Rows: D1, D2, D3 in the NODAL definition (torque / thrust resultants at X + U, flexible and rigid in the same definition, pp of rigid);
  W1, W2 (section twist at r/R 0.6 / 0.8, deg, mesh sense). W3 (0.95 R) is LISTED with its terms and NOT CLASSED (L274). The CCBlade-integral
  D rows are diagnostics, not classed (RULE 1).
* Ours: `$SCRATCH/l5_twoway/t126/cut_n20-11800099` (N20, 33091 nodes) and `cut_n30-11800097` (N30, 70681 nodes); gmsh chord-scaled mesher with
  the corrected trailing-edge fill (f7f18809); code = the frozen snapshot `$SCRATCH/tmp/l5_t126/snap` (137b3dff); twist estimator `flat_cut`
  (production, L281). Mean field of each run = `logs/l5_twoway/t128/cut_n{20,30}/long/means.npz` (four snapshots 54 / 56 / 58 / 60 s, T128).
* Reference: OpenFAST BeamDyn style 0R (column A of RULE 1), q0 and its uncertainty from `logs/l5_twoway/t128/result.json`. Column B (style 0)
  and style 2 are NOT carried: the T128 table has no such column.
* N20 terms go against N20 gaps, N30 terms against N30 gaps; no term of one mesh enters the sum of the other.
* The row of RULE 1 / 4.2 says "production ring read"; the production read is now `flat_cut` (L281). I-read is therefore
  (production `flat_cut` read - box_skin read). This is the row definition of the accepted table, not a change of the rule.

## 2. Inventory of the terms of T93 (source in T93; whether the product exists for the T126 runs; what T130 does)

| # | term (RULE section) | T93 source product (pre-fix mesher, ring read, N20) | exists for T126 N20 / N30? | T130 |
|---|---|---|---|---|
| 1 | gap g of every row (1) | `t92/closing_table.json` (run 11790528; N30 11791945 beside) | yes / yes: `t128/result.json` | read, not recomputed |
| 2 | eps of D rows 0.2 pp (2) | L185 (1) | n/a | unchanged |
| 3 | eps of W rows: f, T82 floor of the BeamDyn reference (2) | `t82/table.json` (style-2 blade, reference side, no shell mesh in it) | reference-side, mesh-independent | carried as T93 carried it (style 2 -> 0R bridge NOT shown, verifier finding L213 (l) 4) |
| 4 | eps of W rows: s = abs(N20 - N30) of the production row (2) | `t92/closing_table.json` | yes: `t128/result.json` (`flat_cut`) | read |
| 5 | eps of W rows: u, Richardson uncertainty of the 0R column (2) | `t92/closing_table.json` | reference-side: `t128/result.json` `q0_uncertainty` | read |
| 6 | W: I-read = production read - box_skin read (4.2) | `t83/result.json` station values, field t64 (N20), t69 (N30) | NO / NO | RE-MEASURED: the participant of the run's own case built from the snapshot with `bem.twist_estimator: box_skin`, on the mean field, same strips, station read `at_rR`; closure control: the same participant with `flat_cut` against the T128 row (shown if > 1e-3 deg, RULE 4.2) |
| 7 | W: U-lin = box_skin read - BDlin (4.2) | `t92/terms.json` `style0R` (BeamDyn standalone, 0R blade, loads of field t64, job 11796002) | NO / NO | RE-MEASURED: BeamDyn standalone linear / nonlinear on the 0R blade under the mean nodal loads of EACH T126 field (T84 / T68 / T53 recipe unchanged, field pointed at the T128 means). Not pure post-processing: a static of the reference beam under stored loads, about 2 min, no coupled run |
| 8 | W: F-nl = BDlin - BDnl (4.2) | as 7 | NO / NO | as 7 |
| 9 | W: U-clo = BDnl - q0 (4.2) | as 7 + q0 | NO / NO | as 7 |
| 10 | W beside: rigid-slab comparator (4.2) | `t92/terms.json` `shell` (T68 shell twin `var_n20o.npz`) | NO / NO | NOT re-measured, NOT carried (a beside convention; the sum is the same g) |
| 11 | W beside: box_skin read AS the row | `t83/result.json` | NO / NO | follows from 6 - 9; shown beside, not the row definition |
| 12 | D: I-hand = coupled run - static replay of its own mean field (4.1) | `t80/t80b.json` `ours.dead.mp` (replay job 11793488) | NO / NO | RE-MEASURED: `l5tw_t80_reverse_swap.run_replay` on the T126 mean field, snapshot participant, 24 azimuths |
| 13 | D: I-dir = ours dead - ours follower, same field (4.1) | as 12 (`bem.deformed_load_direction`, the T58 key: direction only, not T107's moment axis) | NO / NO | as 12 |
| 14 | D1: F-ax = nodal lever (4.1) | `t68/README.md` "lever +0.4025" (T65 on run 11790528, dead mode) | yes / yes: `t128/cut_n*/nodal/table.json` `lever` (T65 on the T126 runs, dead mode) | read |
| 15 | D: AeroDyn on OUR mean field (4.1) | `t80/rebuild.json` (OpenFAST v5 fixed-geometry twin, ModCoupling 1, DT 0.01, jobs 11793467 / 11793475) | NO / NO | RE-MEASURED: the T80 twin on the geometry the snapshot participant hands the BEM for the T126 mean field (`fed_channels`); the rigid twin is T80's stored one (reference geometry, no shell mesh in it). Not pure post-processing: an OpenFAST fixed-geometry run of about 5 min per twin, no coupled run |
| 16 | D1: U = (follower - AeroDyn) - F-ax; D3: F-aero = follower - AeroDyn; U-def = AeroDyn - q0 (4.1) | 12 - 15 | NO / NO | follow from 12 - 15 |
| 17 | D3 measured split of U-def (T93b: none, flap, edge, twist, axial, all, V-a, V-b, V-ab) | `t93/b/result.json` (job 11796043) | NO / NO | RE-MEASURED: the nine twins of T93b per mesh (`l5tw_t93_swap` functions, inputs 6, 7, 15 of the SAME mesh); V-a = twist with the `flat_cut` read replaced by the box_skin read; V-b = + (BDnl - BDlin) on flap, edge, twist (axial excluded, addendum 3 of T93b) |
| 18 | T93b control all_s0 / column B | `t93/b/result.json` | NO / NO | NOT re-measured, NOT carried (style 0 is not a column of T128) |
| 19 | D: channel split of U-def by our chain (tier D): S_c from the T73 band swaps | `t73/table.json`, `t68/instrument_reading.json` (style-2 fields, pre-fix N20) | NO / NO | PRE-FIX VALUE, NOT RE-MEASURED, NOT USED: tier D never enters a class (RULE 5); using it here would set pre-fix sensitivities against T126 gaps |
| 20 | D: order O2 (ours at the reference field, T68 V5 / V5f) | `t68/instrument_reading.json`, style 2 only | NO / NO | PRE-FIX VALUE, NOT RE-MEASURED: the "order-dependent" flag of RULE 4.1 is NOT COMPUTABLE on T126 |
| 21 | RULE 6 effects: whole-row band swaps (T73), T86, T27 | pre-fix, style-2 fields | NO / NO | PRE-FIX VALUE, NOT RE-MEASURED. What T130 measures instead, in AeroDyn's frame: the channel effects of 17 on D1 and D3 |
| 22 | Decision (ii): coupled follower shifts | `t68/coupled.json` (runs 11791380 ...) | NO / NO (T129 open) | NOT carried |

Labels kept by the unchanged tools: the BeamDyn json names its cases `t64_all_lin` / `t64_all_nl`; in T130 products that label means
"the T126 field of that mesh" (the tool points `l5tw_t68_bd.FIELD_T64` at the T128 means). `t51_*` cases in the same json are T53's control field,
not a T126 number.

## 3. Method

1. `tools/l5tw_t130_terms.py` (new) imports the existing tools and edits none: `l5tw_t80_reverse_swap` (fed field, replay, deck, rebuild),
   `l5tw_t93_swap` (variant fields, deck, effects, D3 terms, `classify` = RULE 5 with Reading D and Reading S), `l5tw_t84_bd` / `l5tw_t68_bd` /
   `l5tw_t53_bd` (BeamDyn standalone), `l5tw_t58_axial` (node match). Output paths of those modules are redirected to
   `logs/l5_twoway/t130/<n20|n30>/` and `$SCRATCH/l5_twoway/t130/<n20|n30>/`; nothing under t80, t83, t92, t93, t126, t128 is written.
2. Steps (compute-node steps through `scripts/slurm/l5_t130_read.sbatch`, `--ntasks` only, `sequana_cpu_dev`, TMPDIR `$SCRATCH/tmp/l5_t130/`;
   aeroelast imported from the snapshot, proved, exit 5 otherwise):
   `shell` (per mesh: participant with `flat_cut`, `box_skin`, `ring` on one mesh build: fed field, box_skin and ring profiles, replay) ->
   `bd` (per mesh: BeamDyn lin / nl) -> `decks` (login) -> `of` (nine OpenFAST twins per mesh) -> `analyze` -> `table` (login).
3. Decomposition and class: RULE 4.1 / 4.2 / 5 as T93's driver applies them. W rows: `classify(g, eps, terms, all_pieces_M_split=True,
   f_candidates=[])`. D1 / D3 by reading: `classify(g, 0.2, terms, all_pieces_M_split=False, f_candidates=[...])`. D3 with the measured split:
   `l5tw_t93_swap.reading` (Reading D and Reading S, both carried as L213 / L216 carry them). D2 is classed with D1 (one analysis, RULE 1); its
   own gap is shown. `classify` is imported from `tools/l5tw_t93_swap.py`; the test proves it returns what `t93_terms.py`'s own `classify` returns.
4. Gates that stop a step or are shown (no new tolerance: each is the one of the tool it comes from): snapshot import proof; RULE sha256;
   closure of the `flat_cut` station read against the T128 row (RULE 4.2, 1e-3 deg, shown); T68 G-A3 load identity of the BeamDyn rows;
   T80 rebuild gate, imposed-Theta check, net lag gate, window (T93b's four gates); T93b control C1 (`all` against q0 and its own carrier,
   0.2 pp); every decomposition sums to g within 1e-9 by construction or the residual is shown (RULE 8 (i)).
5. The mapping of RULE classes to L216's words (PARTLY EXPLAINED / NOT EXPLAINED) was T95's judgement, not a rule of T93; T130 issues the RULE
   classes (both readings) and leaves the wording of the closing table to the parent.

## 4. Known before the numbers (pre-fix values, so that no hit is read as a discovery; none is a prediction band)

L213, N20, ring read, pre-fix mesher, column 0R: D1 I-dir -1.895, F-ax +0.402, follower remainder +0.716, U-def +0.261, I-hand +0.021 pp
(class by the driver OPEN DEFECT (implementation), label withdrawn by the parent). D3 by reading: I-dir -0.480, F-aero -0.058, U-def +1.815
(NOT DECIDABLE, order-dependent); T93b: F-nl +1.851, I-read -1.887, U-inst -0.173, U-rest +2.025 (Reading D PARTLY, Reading S NOT DECIDABLE).
W1 +0.576 = read +0.094 + lin +0.267 + nl +0.209 + clo +0.007 (PARTLY, eps 0.0225). W2 +0.366 = -0.299 + 0.331 + 0.358 - 0.024 (PARTLY, eps 0.129).
W3 -0.473 = -0.994 + 0.247 + 0.427 - 0.153. Expected a priori, stated here: the BeamDyn terms move little (the loads moved by less than 1 %);
the read term moves most, because the row is now the flat cut and not the ring.

## 5. Scratch

Group quota at the start: 1.855 T of 2 T. Eighteen OpenFAST twins write about 125 MB each (about 2.3 GB under `$SCRATCH/l5_twoway/t130/`).
Nothing is deleted by this task.
