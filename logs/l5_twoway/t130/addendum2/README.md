# L5 T130 ADDENDUM 2, PRE-SET (written 2026-12-26 BEFORE the job is submitted and before any number of it exists)

The two measurements addendum 1 named under RULE 5 clause 4b are run, on N20 and N30. Their predictions are those of `logs/l5_twoway/t130/addendum1/ADDENDUM.md` section 2,
hashed in `addendum1/preset_sha256.txt` (sha256 0b47cca6...cf1de, 2026-12-26T13:26:56-03:00, the blob of commit 4fc39977) before this file was written; that file is not edited.
Rule: `logs/l5_twoway/t93/RULE.md` UNCHANGED (sha256 93411299...0449ae). No band, class, rule or tolerance is defined here.
Configuration of every number: corrected mesher (f7f18809), runs `cut_n20-11800099` / `cut_n30-11800097`, mean fields `logs/l5_twoway/t128/cut_n{20,30}/long/means.npz`, section
twist read with `flat_cut`, code = the frozen T126 snapshot `$SCRATCH/tmp/l5_t126/snap` (137b3dff), reference OpenFAST BeamDyn style 0R; each mesh against its own gap.

## 1. (a) D3: the twin V-c

* V-c = the `none` field of that mesh (our mean field on the 50 AeroDyn nodes, as `logs/l5_twoway/t130/<tag>/fields.json` stores it) with ONE channel replaced: the twist.
  The twist is `sense x rdzr`, where `rdzr` is the TOTAL rotation profile (deg, mesh sense, 51 BeamDyn nodes) of the case **`t64_all_lin`** of
  **`logs/l5_twoway/t130/<tag>/bd_R.json`** (job 11800875): BeamDyn standalone, LINEAR (the 1 % load case scaled back, `scale 0.01`), blade
  `logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat`, under the mean nodal loads of THAT mesh's T126 field (`t128/cut_<tag>/long/means.npz`; the
  label "t64" of the unchanged tools means that field). It is the profile whose station values are the BDlin of the W rows. It is mapped to the AeroDyn nodes by
  `l5tw_t4_shape.shape_at`, as V-b's increment is; `sense` = -1 (mesh to BEM); root node 0. Flap, edge and axial are ours. No style-2 residual is in it.
* Decks: `tools/l5tw_t130_addendum.py vc-decks` (`l5tw_t93_swap.build_deck`, unedited) into `$SCRATCH/l5_twoway/t130_add2/<tag>/{Vc,none}`; nothing under `$SCRATCH/l5_twoway/t130/`
  is written. Built before this file was hashed (a deck is an input): the six files of the rebuilt `none` deck are byte-equal to the stored `none` deck on both meshes; V-c differs
  from `none` in the AeroDyn blade file only; the stored V-b twist equals ours + sense x (BDnl - BDlin) to 0.0 deg, so V-c plus V-b's twist increment is BeamDyn nonlinear's twist
  in the same convention. V-c's twist read back at the stations (linear interpolation on the AeroDyn nodes) against the BDlin of the W rows: N20 -0.7506 / -2.2138 / -3.5741 against
  -0.7515 / -2.2139 / -3.5706 deg; N30 -0.7561 / -2.2475 / -3.6098 against -0.7570 / -2.2476 / -3.6061 (0.6 / 0.8 / 0.95 R).
* Control: `none` is run again in the new directory. It must return the stored D3(none) / D1(none) of `t130/<tag>/twins.json`; the difference is reported, with no band
  (OpenFAST from byte-equal decks).
* Gates: the four gates of `l5tw_t130_terms.cmd_analyze`, unchanged (rebuild, imposed Theta 0.005 deg, net lag, window).
* Read: dD3(V-c) = D3(V-c) - D3(none, stored); **U-lin(D3) = D3(V-a, stored) - D3(V-c)**; **U-rest left = U-rest (stored) - U-lin(D3)**. D rows of the twins in AeroDyn's channels.
* Against the prediction (written ranges, no tolerance): U-lin(D3) in [+2.05, +2.39] (N20), [+1.85, +2.19] (N30); U-rest left in [-0.11, +0.23] (both meshes). HIT = inside the
  written range; MISS = outside, with the distance to the nearest end. Beside it: dD3(V-c) against the point written for s4 = 0 (-0.538 / -0.619), as a difference, not judged.
  The side of 0.2 pp on which abs(U-rest left) falls is reported; the prediction did not say it.
* D1 from the same runs: listed, not classed (T93b did not class D1 with the twin split).

## 2. (b) D1 = D2: the four-state static replay

* `tools/l5tw_t107_replay.py` `run_replay`, unedited, called by `tools/l5tw_t130_addendum.py replay4`: the participant of the run's own case from the snapshot (import proof),
  the mean field at 24 azimuths, nodal resultants at X + U, flexible and rigid twin in the SAME option state, states dead / follow (`bem.deformed_load_direction`) / axis
  (`bem.deformed_moment_axis`) / full (both). The gates that tool prints are T107's, with references of the pre-fix N20 field: stored, NOT gates of this addendum.
* Control: the dead and follow cells must return the D1 / D3 of the stored `t130/<tag>/replay.json` (job 11800870; re-run 11800926 for N30); the difference is reported.
* Read: **I-mp = D1(follow) - D1(full)** (kind I by name, RULE 3); **U left = U (stored) - I-mp**, U (stored) = +0.7599 (N20) / +0.7655 (N30), F-ax as recorded.
* Against the prediction: addendum 1 wrote POINTS and no band: I-mp +0.56 pp on both meshes, U left +0.199 (N20) / +0.205 (N30), axis step of D3 0.0. The difference is the result.
  The verdict HIT / MISS is given against the one resolution that exists for these rows, RULE 2's 0.2 pp of the D rows: HIT iff abs(measured - predicted) <= 0.2 pp. Nothing else
  is used. The side of 0.2 pp on which U left falls is reported; the prediction did not say it.

## 3. The re-issued two-reading table

The term lists of `result.json` with the measured terms inserted, the sum unchanged, RULE 5 clause by clause with the same function as addendum 1 (`clauses`):
* D3 with the twins: U-rest -> U-lin (kind U, tier M) + U-rest' (= U-rest - U-lin). "Every piece measured" is `l5tw_t93_swap.reading`'s own statement on the divided list:
  abs(U-rest') <= 0.2 and abs(U-inst) <= 0.2.
* D1 = D2: U -> I-mp (kind I, tier M) + U' (= U - I-mp), with F-ax as recorded and with F-ax missing. U-def stays undivided by reading, so "every piece measured" stays false,
  as `l5tw_t130_terms.build_tag` states it.
* W2 and D3 without the twins get no new term and are re-issued unchanged.
A class that changes names the clause that now holds; "no clause fits" is written where none does. A miss is the result; its cause is NOT SHOWN unless a run here measures it.

## 4. Job

One job, `scripts/slurm/l5_t130_add2.sbatch`, `sequana_cpu_dev`, `--ntasks=6`: two replay processes (N20, N30) and four OpenFAST twins (V-c and `none` per mesh) in parallel.
Expected wall: N30 replay about 10.5 min (mesh 234 s, participant 215 s, 8 cells of 22 s), OpenFAST 262 s per twin. Scratch: about 0.48 GB (group usage 1.861 T of 2 T).
TMPDIR `$SCRATCH/tmp/l5_t130/job-<id>`. If `AssocMaxSubmitJobLimit` refuses: retry after 10 minutes, at most 6 times, then NOT RUN. T129 / T131 are not touched or read.
