# L5 T130 RESULT: the term study of T93 repeated on the T126 fields (2026-12-26)

Rule: `logs/l5_twoway/t93/RULE.md`, UNCHANGED; sha256 `93411299...0449ae` = `rule.sha256` (checked before use, by every tool start and by every job).
No band, class, reference or tolerance was defined or widened. No coupled run was submitted. Nothing is committed.
The declaration of a formulation limit is the user's; nothing here declares one.

**Every number below**: gmsh chord-scaled mesher with the corrected trailing-edge fill (f7f18809); N20 = run `cut_n20-11800099` (33091 nodes),
N30 = run `cut_n30-11800097` (70681 nodes); the runs read the section twist with `flat_cut`; mean field = the four snapshots 54 / 56 / 58 / 60 s
(`logs/l5_twoway/t128/cut_n*/long/means.npz`); reference OpenFAST BeamDyn style 0R; D rows in the NODAL definition (resultants at X + U) unless
"AeroDyn's channels" is written. N20 terms are set against the N20 gap and N30 terms against the N30 gap. Two meshes are a difference, not a
convergence proof. Full tables: `tables.md`; machine-readable: `result.json`; method and inventory written before the numbers: `README.md`.

## 1. Inventory (term, source product, re-measured on T126, N20, N30)

| term | source product in T93 (pre-fix, ring, N20) | re-measured on T126? | N20 | N30 |
|---|---|---|---|---|
| gap g | `t92/closing_table.json` | read from `t128/result.json` | yes | yes |
| eps D = 0.2 pp | L185 (1) | unchanged | - | - |
| eps W: floor f of the BeamDyn reference | `t82/table.json` (style-2 blade) | reference-side, carried as T93 carried it (bridge to 0R not shown, L213 (l) 4) | carried | carried |
| eps W: s = abs(N20 - N30) of the row; u | closing table | read from `t128/result.json` (`flat_cut`) | yes | yes |
| W: I-read (production read - box_skin read) | `t83/result.json` | YES, job 11800870: snapshot participant with `box_skin` on the mean field | yes | yes |
| W: U-lin, F-nl, U-clo (BeamDyn linear / nonlinear, 0R blade, that field's loads) | `t92/terms.json` (job 11796002) | YES, job 11800875 (BeamDyn standalone, 9 s per mesh; not pure post-processing) | yes | yes |
| D: I-hand, I-dir (static replay dead / follower) | `t80/t80b.json` (job 11793488) | YES, job 11800870 | yes | yes |
| D1 / D2: F-ax (nodal lever) | `t68/README.md` +0.4025 (T65) | already stored by T128 (`cut_n*/nodal/table.json`); its strip-identity guard FAILS on both meshes (section 5) | read, flagged | read, flagged |
| D: AeroDyn on our field; U; F-aero; U-def | `t80/rebuild.json` | YES, job 11800877 (OpenFAST fixed-geometry twin, 262 s; not pure post-processing); rigid twin = T80's stored one | yes | yes |
| D3 measured split (T93b: channels, V-a, V-b, V-ab) | `t93/b/result.json` (job 11796043) | YES, job 11800877, nine twins per mesh | yes | yes |
| W beside: rigid-slab comparator | `t92/terms.json` `shell` (T68 shell twin) | NO: not re-measured, not carried | - | - |
| column B (style 0), `all_s0` | T84 products | NO: not a column of T128, not carried | - | - |
| D: chain-derived channel split (tier D, S_c of the T73 band swaps) | `t73/table.json`, `t68/instrument_reading.json` | NO: PRE-FIX VALUE, NOT RE-MEASURED, NOT USED (tier D enters no class) | - | - |
| D: order O2 and the "order-dependent" flag | T68 V5 / V5f, style 2 | NO: PRE-FIX VALUE, NOT RE-MEASURED; the flag is NOT COMPUTABLE on T126 | - | - |
| RULE 6 effects: whole-row band swaps (T73), T86, T27 | pre-fix, style-2 fields | NO: PRE-FIX VALUE, NOT RE-MEASURED (section 4) | - | - |
| coupled follower shifts (decision ii) | `t68/coupled.json` | NO (T129 open) | - | - |

## 2. Split per row, with the residual (sum - g = 0 to round-off in every decomposition)

W rows, deg, mesh sense; percentages are of g.

| row | g N20 / N30 | I-read (`flat_cut` - box_skin) | U-lin (box_skin - BDlin) | F-nl (BDlin - BDnl) | U-clo (BDnl - q0) | eps | g - F share |
|---|---|---|---|---|---|---|---|
| W1 (0.6 R) | +0.5840 / +0.5850 | +0.0947 / +0.0936 (16 %) | +0.2697 / +0.2773 (46 / 47 %) | +0.2109 / +0.2078 (36 %) | +0.0087 / +0.0063 | 0.0225 | +0.3731 / +0.3772 |
| W2 (0.8 R) | +0.5923 / +0.6120 | -0.1174 / -0.0894 (-20 / -15 %) | +0.3710 / +0.3965 (63 / 65 %) | +0.3613 / +0.3533 (61 / 58 %) | -0.0227 / -0.0483 | 0.0572 | +0.2309 / +0.2587 |
| W3 (0.95 R), LISTED, NOT CLASSED (L274) | -0.3786 / -0.3643 | -1.0007 / -0.9413 | +0.3428 / +0.3333 | +0.4291 / +0.4145 | -0.1498 / -0.1707 | 0.2015 | not classed |

Row-definition closure (the `flat_cut` read of the mean field minus the T128 row): +0.0004 / +0.0008 / +0.0011 deg (W1 / W2 / W3; RULE 4.2 asks
to show it above 1e-3: W3 only).

D rows by reading (RULE 4.1, order O1), pp of rigid.

| row | g N20 / N30 | I-hand | I-dir (dead - follower) | F-ax (lever) | U (follower - AeroDyn - F-ax) | F-aero | U-def (AeroDyn on our field - q0) |
|---|---|---|---|---|---|---|---|
| D1 nodal | -0.2985 / -0.2804 | +0.0220 / +0.0224 | -1.9257 / -1.9267 | +0.4089 / +0.4098 (guard failed) | +0.7599 / +0.7655 | - | +0.4363 / +0.4486 |
| D2 nodal | -0.2977 / -0.2796 | +0.0228 / +0.0232 | as D1 | as D1 | as D1 | - | as D1 |
| D3 nodal | +1.6358 / +1.6732 | -0.0079 / -0.0078 | -0.4776 / -0.4793 | - | - | +0.0104 / +0.0161 | +2.1109 / +2.1442 |

D3 with the measured split of the twins (T93b's term table; AeroDyn's channels for the twin terms), pp:
I-hand -0.008 / -0.008, I-dir -0.478 / -0.479, F-aero +0.010 / +0.016, **F-nl (V-b) +1.858 / +1.811, I-read (V-a) -1.852 / -1.573**,
U-inst -0.173 / -0.173, **U-rest +2.278 / +2.080**; pair net (I-read + F-nl) **+0.007 (N20) / +0.238 (N30)**.

Twin effects on D3 (variant minus none, AeroDyn's channels): flap +0.023 / +0.024, edge +0.009 / +0.009, **twist -2.396 / -2.430**, axial
+0.083 / +0.082, all -2.284 / -2.317 (channel sum minus all +0.002 / +0.003; V-ab minus (V-a + V-b) +0.020 / +0.016). On D1: flap +0.074 / +0.074,
edge +0.011 / +0.011, twist -0.813 / -0.826, axial +0.096 / +0.096, all -0.638 / -0.650, V-a +1.396 / +1.229, V-b -1.031 / -0.996
(V-ab minus (V-a + V-b) +0.133 / +0.106: not additive on D1).

## 3. Sub-status per row and mesh under T93's rule (RULE 5; Reading D = the driver as written, Reading S = RULE 3 literally, as L213 / L216 carry them)

| row | N20 | N30 | basis |
|---|---|---|---|
| W1 | **PARTLY** (D and S) | **PARTLY** (D and S) | F-nl is 36 % of g on both meshes; g - F = +0.373 / +0.377 deg (17 x eps) not attributed: U-lin 46 / 47 %, I-read 16 %; no cancelling pair |
| W2 | **PARTLY** (D); Reading S: no clause fits as written | **PARTLY** (D); Reading S: no clause fits as written | F-nl is 61 / 58 % of g; g - F = +0.231 / +0.259 deg (4.0 / 4.5 x eps) not attributed; I-read is negative and above eps: cancelling pairs (I-read, U-lin) and (I-read, F-nl) |
| W3 | NOT CLASSED (L274) | NOT CLASSED (L274) | terms listed only; what RULE 5 would return is in `tables.md`, labelled "NOT a class" |
| D1 = D2 | driver label **OPEN DEFECT (implementation)** (D); **NOT DECIDABLE FROM STORED DATA** (S) | the same | I-dir -1.926 / -1.927 pp = 6.5 / 6.9 x the gap, against +1.627 / +1.646 pp of the other terms; the same class with F-ax as recorded and with F-ax treated as missing |
| D3 by reading | **NOT DECIDABLE FROM STORED DATA** (D and S) | the same | the gap is U-def, undivided by reading; I-dir has the opposite sign |
| D3 with the twin split | **PARTLY** (D: c_same +1.869 = 1.14 of g); **NOT DECIDABLE FROM STORED DATA** (S) | **PARTLY** (D: c_same +1.827 = 1.09 of g); **NOT DECIDABLE** (S) | F-nl and I-read are a cancelling pair, each 8 - 9 x the resolution; U-rest +2.278 / +2.080 pp is larger than the gap |

No row is FORMULATION LIMIT on either mesh. No classed row changes class between N20 and N30.

Three statements about these labels, so that none is read for more than it is:
1. "OPEN DEFECT (implementation)" for D1 = D2 is the driver's by-name label that the parent withdrew as a conclusion in L213 (l) 2 / PARENT'S
   READING; the rule reproduces it mechanically here and nothing in T130 reinstates it. The gap is the net of -1.926 against +1.627 pp.
2. Reading S for W1, W2 and D1 = D2 was NOT COMPUTED in any source of L216; it is computed here with `l5tw_t93_swap.classify(strict=True)`. For W2
   that function returns "OPEN DEFECT (remainder)", because once the pair members are removed no F term is left in its list; RULE 5 clause 4a
   requires that "none is F" of the pieces, and F-nl exists, so that output is an artefact of the function and is NOT issued as a class.
3. The words of L216 (PARTLY EXPLAINED / NOT EXPLAINED) were T95's mapping, not a rule of T93. Under the mapping T95 used, W1 stays PARTLY EXPLAINED.
   For W2 the T93 class is PARTLY, as it was in L213 when T95 worded it NOT EXPLAINED (cancellation and mesh dependence); the wording is the parent's.

## 4. What changed against L213 / L216 (pre-fix mesher, ring read, N20 only)

* **Classes: none changed** (W1 PARTLY, W2 PARTLY, D1 = D2 driver label, D3 NOT DECIDABLE by reading and PARTLY / NOT DECIDABLE with the twins).
  New: every term now exists at N30 (L213 (l) 6 said none did), and Reading S exists for W1 and D1 = D2.
* **W1 did not move**: g +0.576 -> +0.584 / +0.585; read +0.094 -> +0.095 / +0.094; linear +0.267 -> +0.270 / +0.277; nonlinearity +0.209 ->
  +0.211 / +0.208; closure +0.007 -> +0.009 / +0.006. `flat_cut` and ring read the same at 0.6 R (-0.3866 against -0.3870 on the N20 mean field).
* **W2 moved, and its pre-fix closure by cancellation is gone**: g +0.366 -> +0.592 / +0.612. The read term shrank (-0.299 -> -0.117 / -0.089),
  the linear term grew (+0.331 -> +0.371 / +0.397), the nonlinearity did not move (+0.358 -> +0.361 / +0.353). Read + linear was +0.032 (so the
  nonlinearity looked like 98 % of the gap); it is now +0.254 / +0.307, and the nonlinearity is 61 / 58 % of the gap. eps fell from 0.129 to 0.057
  because the N20 - N30 step of the row fell from 0.117 to 0.020 deg; the read term is above the new eps and would have been below the old one.
* **W3 (listed)**: `flat_cut` - box_skin is -1.001 / -0.941 deg, against ring - box_skin -0.994 / -0.928 pre-fix: at 0.95 R the flat cut carries
  the same content the ring read carried (on the N20 mean field `flat_cut` -4.2275, ring -4.2147, box_skin -3.2279).
* **D1 = D2**: g -0.494 -> -0.299 / -0.280. I-dir -1.895 -> -1.926 / -1.927; F-ax +0.4025 -> +0.409 / +0.410; U +0.716 -> +0.760 / +0.766;
  **U-def +0.261 -> +0.436 / +0.449** (the term that moved); I-hand +0.021 -> +0.022.
* **D3**: g +1.269 -> +1.636 / +1.673. I-dir -0.480 -> -0.478 / -0.479; F-aero -0.058 -> +0.010 / +0.016; **U-def +1.815 -> +2.111 / +2.144**.
  Twin split: twist channel -2.081 -> -2.396 / -2.430 (105 % of the twin-internal deformation term on both meshes, as pre-fix); F-nl +1.851 ->
  +1.858 / +1.811; I-read -1.887 -> -1.852 / -1.573; U-rest +2.025 -> +2.278 / +2.080. The gap still sits in the twist channel; flap, edge and
  axial are each below 0.1 pp.
* **New, N30 only**: the pair F-nl / I-read no longer cancels within the resolution (net +0.238 pp against 0.2); at N20 it cancels to +0.007.
  The mesh-sensitive member is I-read: 0.279 pp between N20 and N30, larger than the D resolution, while the D3 row itself differs by 0.037 pp.
  The comparator (box_skin) is what moves: its strips without a junction window read the ring, [0-3, 37, 48-52] at N20 and [0-3, 48-52] at
  N30 (the same lists as T83 pre-fix), and at strip 48 `flat_cut` minus the comparator is -0.666 deg at N20 against -0.023 at N30.
* **RULE 6 effects** (rows PARTLY: W1, W2): the whole-row band swaps of T73 are pre-fix and style-2 and were NOT re-measured, so no per-row
  effect is given. Measured here instead, in AeroDyn's channels, whole span: the twist channel is worth D1 -0.813 / -0.826 and D3 -2.396 / -2.430 pp;
  the BeamDyn nonlinear-minus-linear increment on flap, edge and twist (V-b) is worth D1 -1.031 / -0.996 and D3 -1.858 / -1.811 pp. The effect of
  the nonlinearity on a coupled rated quantity is still NOT MEASURED (no coupled run with a nonlinear structure).

## 5. Controls, failed gates, deviations

* T93b's control C1 FAILS as it did in T93b, by the same 0.017 pp: D3(`all`) minus its own carrier -0.217 (limit 0.2), minus q0 -0.173. The
  `all` twin has no shell channel in it, so the number is identical on both meshes and to T93b's; it is the instrument offset U-inst, not separated.
  For D1 the same two differences are -0.343 / -0.202 (T93b did not gate D1).
* F-ax: T128's strip-identity guard of the lever block FAILS on both meshes (1.119e-06 N20, 1.357e-06 N30, against the recorded 1e-6 and the
  pre-set 1e-9); T128 says of that block "NOT to be read as a result". F-ax is shown as recorded and the rows are also classed with it missing:
  the class is the same.
* All four gates of T93b pass on all 18 twins (rebuild, imposed Theta max 0.0003 deg, net lag -0.002, window). BeamDyn load identity G-A3 passes
  on both fields; its t51 control reproduces the pre-fix job to the printed digits (-3.547217). The replay's rigid nodal torque equals T128's
  rigid twin (19994536.94 N m at N20).
* Deviations from T93's own procedure, all stated in the README before the numbers except the last two: the box_skin read is the snapshot
  participant's own estimator, not the T83 tool's replica (their equality on a T126 field is NOT SHOWN; the fallback strip lists agree with T83's);
  the replay ran with Mp as produced only (the no-Mp cells are not a term of T93); `twist_estimator_effective` does not exist in the snapshot
  137b3dff, the fallbacks are the WARNING lines of `n20/shell.log`, `n30/shell.log`; T93b's term label "I-read: ring read of the panel" is printed
  by the imported function and here means `flat_cut` minus box_skin.
* Tool revisions: the jobs ran earlier revisions of `tools/l5tw_t130_terms.py` (sha256 86828c30... for 11800870, a863e10c... for 11800875 and
  11800877, printed in the job logs); the final file is 1a634d46.... The later edits are a `--replay-only` option (unused), the rendering of the
  control rows and a lint fix; `cmd_shell` was refactored (the replay moved into `_replay`) AFTER job 11800870 and was not re-run. `analyze` and
  `table` were re-run with the final file and `tables.md` / `result.json` regenerate byte-identically.
* Tests: `tests/tools/test_l5tw_t130_terms.py`, 31 passed (`tests_green.out`), among them: the imported `classify` returns the stored class of
  every W and D row of T93's `terms_numbers.json`. The sibling l5tw tool tests live in `tools/tests/`, outside this task's surfaces. ruff clean.
  `scripts/check.sh quick` (smoke gate, says nothing about physics): 75 passed, 1 xfailed, OK (`logs/check/quick-20261226T105704.log`).
* Scratch: `$SCRATCH/l5_twoway/t130/` holds 2.1 GB (18 OpenFAST outputs); group usage 1.858 T of 2 T after the jobs. Nothing deleted.
* Not mine: `scripts/known-red-full.txt` and `scripts/known-skip-full.txt` show as modified (mtime 10:48:43, while only my OpenFAST job was
  running; `logs/check/full-slurm-11800872.log` is another session's). I did not touch them.

## 6. NOT SHOWN

* Mesh convergence of any term: two meshes only. For D3's I-read the two meshes differ by more than the resolution (0.279 pp).
* Whether the box_skin read represents the section rotation (T83 admitted no read; L213 (d) i): unchanged, and the W / D3 read terms rest on it.
* What U-lin is on these fields (46 - 65 % of W1 / W2) and what U-rest is (larger than the D3 gap): no T96 / T98 / T101-type measurement was
  repeated; T130 repeats T93 only.
* The order-dependent flag, the chain-derived channel split, the per-row rated effects of RULE 6, column B: pre-fix products, not re-measured.
* The instrument offset of the twin against the coupled q0 ladder (U-inst, C1 failing by 0.017 pp).
* F-ax in follower mode, and F-ax with a passing guard.
* The follower with the moment axis (T107's complete option): I-dir here is the direction key alone, as in T93. T129 measures the coupled one.
* Independent verification: none of this was reviewed by a second party.

## 7. Proposed log entry (one paragraph, for the parent)

- L286 (2026-12-26, T130: the term study of T93 repeated on the T126 fields; worker; S5 S12 S13 S14 S21; follows L285; `logs/l5_twoway/t130/README.md` (inventory and method, written before the numbers), `RESULT.md`, `tables.md`, `result.json`; new `tools/l5tw_t130_terms.py` (imports the T80 / T93b / T84 / T68 tools, edits none), `tests/tools/test_l5tw_t130_terms.py` (31 passed), `scripts/slurm/l5_t130_read.sbatch`; jobs 11800870 (snapshot participant: fed field, box_skin read, static replay), 11800875 (BeamDyn standalone 0R under each field's loads), 11800877 (18 OpenFAST fixed-geometry twins), all `sequana_cpu_dev`, COMPLETED 0:0; no coupled run; not committed; not independently verified). RULE.md of T93 UNCHANGED (sha256 93411299..., checked). Rows D1 / D2 / D3 nodal, W1, W2 (W3 listed, NOT CLASSED, L274), runs cut_n20-11800099 and cut_n30-11800097, corrected mesher f7f18809, `flat_cut`, against OpenFAST 0R, N20 terms against N20 gaps and N30 against N30. Re-measured on both meshes: every term of RULE 4.1 / 4.2 and the T93b twin split; F-ax read from T128's lever block, whose strip-identity guard fails on both meshes (1.1e-6 / 1.4e-6 against 1e-6; the class does not depend on it). NOT re-measured and not used: the chain-derived channel split, order O2 (the order-dependent flag is not computable), the T73 whole-row effects, column B. SUB-STATUS (N20 / N30, identical on both meshes; no class changed against L213; no row is FORMULATION LIMIT): **W1 PARTLY** (g +0.584 / +0.585 deg = read +0.095 / +0.094, linear +0.270 / +0.277, nonlinearity +0.211 / +0.208 = 36 %, closure +0.009 / +0.006; eps 0.0225); **W2 PARTLY** (g +0.592 / +0.612 = read -0.117 / -0.089, linear +0.371 / +0.397, nonlinearity +0.361 / +0.353 = 61 / 58 %, closure -0.023 / -0.048; eps 0.057; remainder +0.231 / +0.259 deg not attributed; the pre-fix closure by cancellation, read + linear = +0.032, is gone: +0.254 / +0.307); **D1 = D2** driver label OPEN DEFECT (implementation), the label withdrawn in L213, Reading S NOT DECIDABLE (g -0.299 / -0.280 pp = I-dir -1.926 / -1.927 against +1.627 / +1.646: F-ax +0.409 / +0.410, follower remainder +0.760 / +0.766, deformation seen by AeroDyn +0.436 / +0.449, hand-off +0.022); **D3** by reading NOT DECIDABLE (g +1.636 / +1.673 = I-dir -0.478 / -0.479, F-aero +0.010 / +0.016, deformation seen by AeroDyn +2.111 / +2.144), with the twin split Reading D PARTLY / Reading S NOT DECIDABLE (F-nl +1.858 / +1.811, I-read -1.852 / -1.573, U-inst -0.173, U-rest +2.278 / +2.080; twist channel -2.396 / -2.430 pp, flap, edge, axial each below 0.1). W3 listed: read -1.001 / -0.941, linear +0.343 / +0.333, nonlinearity +0.429 / +0.415, closure -0.150 / -0.171 (the flat cut carries at 0.95 R what the ring carried). FINDINGS: (1) with `flat_cut` on the corrected mesher the unattributed linear section term is the largest term of W2 and the nonlinearity no longer carries the row; (2) at N30 the pair F-nl / I-read of D3 does not cancel within the resolution (net +0.238 pp; +0.007 at N20): I-read differs by 0.279 pp between the meshes, through the box_skin comparator (strip 37 and the tip strips fall back to the ring); (3) T93b's control C1 fails by the same 0.017 pp (mesh-independent instrument offset); (4) Reading S for W2 fits no clause of RULE 5 as written (the strict function's "OPEN DEFECT (remainder)" is an artefact, not issued). NOT SHOWN: mesh convergence of any term, what U-lin and U-rest are on these fields (T96 / T98 / T101 not repeated), the rated effect of the nonlinearity, F-ax with a passing guard, the complete follower (T129). UNCHANGED: every band, class, tolerance, anchor, registry, default and reference; the mapping to L216's words and the declaration of a formulation limit stay with the parent and the user.
