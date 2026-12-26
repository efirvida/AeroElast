# L5 T133 RESULT: the linear twist difference shell against BeamDyn linear, by load component (2026-12-26)

Pre-set `README.md` sha256 `fc361ee7...857920`, hashed 19:52:22 before the first submission (19:56; first job started 20:01:19); not edited
since (every job checks it). Addendum 1 `d8c19b74...b7a3` (20:25:35, after the N20 tables, before its job) and addendum 2 `777bf2ca...d3c7`
(20:37:33, no job) are POST HOC and labelled so. No band, class, tolerance, row, reference or anchor was defined or changed; no coupled run;
nothing committed; no existing tool, sbatch, pre-set or product of t93 / t126 / t128 - t132 or the odd document was edited.
NOT independently verified.

**Every number**: corrected mesher f7f18809; N20 = `cut_n20-11800099`, N30 = `cut_n30-11800097`; mean field and mean nodal loads
`logs/l5_twoway/t128/cut_n*/long/means.npz`; code = snapshot 137b3dff (import proved in every job log); deg, mesh sense, N20 / N30; shell read
`box_skin` unless `flat_cut` is named; BeamDyn linear standalone on the 0R blade, `RDzr`. Each mesh against its own numbers; two meshes are
a difference, not a convergence proof. Full tables `tables.md`, machine-readable `result.json`.

## 0. Headline

**The flap force (F, the projector's `Np` with its aerodynamic-centre arm) carries the linear twist difference: d_F = +0.355 / +0.354 deg at
0.6 R and +0.617 / +0.608 deg at 0.8 R, i.e. 1.33 / 1.29 and 1.68 / 1.55 of the sum.** The pitching moment carries a NEGATIVE part
(-0.084 / -0.077 and -0.274 / -0.243 deg), the sign and about the size that L3's softer torsion predicts. Edge force, spanwise force,
hand-off remainder and centrifugal load carry less than 0.04 deg each at these stations. Expressed as a shift of F's line of action the
difference is of the size of the shear-centre offset inside SONATA's 6x6, but **the shift is NOT DETERMINED** (three fits disagree by a
factor 2 to 10) and **moving BeamDyn's shear centre onto the reference axis does NOT reproduce the difference** (it overshoots, and the
fraction it would need falls from 0.88 at 0.6 R to 0.21 at 0.95 R). The mechanism is narrowed to "how the section answers a transverse
force", not named.

**Read first (addendum 3, section 11):** the `box_skin` numbers of this headline include an inboard read excess that sits in F (+0.16 /
+0.14 deg at 0.2 R). With `flat_cut` d_F is +0.47 deg at 0.6 R and +0.68 / +0.69 at 0.8 R, zero inboard of 0.3 R; the carrier is the same with
both reads, the sizes differ by 0.06 - 0.12 deg.

## 1. Finding about the task text

T130's "static replay" is a replay of the BEM participant, not a structural solve; its shell twist is the read of the coupled run's mean
displacement. T133 built the structural static (`K_eff u = f`) and set it against that stored mean (G-S2 below): it reproduces it to
1e-4 deg and 0.08 / 0.15 mm of 14.1 m. The mean of the coupled run IS the linear static response to its mean loads, on both meshes.

## 2. Configuration as it ran

* Structure: the SOLID side of the run's own case (`case/solid.yaml` through `FSIRunner._setup_mesh` / `_build_model_config`; the pre-set's
  primary path, no fall-back): GmshBladeMesh, `chord_divisions` 20 / 30, `span_aspect` 1, `web_min_thickness` 0.001, `skin_reference: mid`,
  `h_range` [0.05, 0.25], rcm, coned; 38485 / 83953 nodes, 230526 / 503142 free dofs. No environment override reached the mesher (printed).
* Operator: `K + K_G + K_SP` at 7.56 rpm, reference coordinates, root clamped (`l5tw_t5d_cross.rotating_system`); centrifugal load as the
  component C. BeamDyn: T130's chain unchanged (rotating 7.56 rpm, root coned 4 deg, linear = 1 % load secant about its rotating base).
  Both sides linear about a rotating, centrifugally stiffened state; that is what T130 had and it was not made more alike.
* Split (pre-set section 3): F / E / M = in-section parts (blade frame) of the projector's output for `Np` / `Tp` / `Mp` alone, same call
  arguments as production (`strip_lengths`), mean of 24 azimuths on the mean field, dead direction; A = the span parts; R = stored mean load
  minus the replay; C = centrifugal. F is CCBlade's `Np` (normal to the reference axis), NOT the chord-normal force.
  Blade-frame resultants, N (N20 / N30): F y 744.6 k / 744.9 k; E x 97.2 k / 97.2 k; A z 36.9 k / 36.9 k; R (42, -98) N on both; M zero.
* Reduction to BeamDyn: the existing `l5_oneway_bd_parity.bin_rows` (called by `l5tw_t53_bd.load_rows` in T130's chain): 0.5 m slabs of
  blade-frame z, force resultant and moment of the nodal forces about BeamDyn's reference axis (key points of the deck) at the slab's mean z,
  reference node positions. The transfer moment of F and E is in their own rows; M's rows are the couple (per-slab force up to 146 / 108 N,
  2 % of the largest slab force, zero per strip and in total: the couple's forces span several slabs).
  BeamDyn's key points equal the yaml reference axis within 1.5 mm (y = 0 on both): the reduction axis and the shell's reference axis are
  the same line.

## 3. Jobs

| job | what | state | elapsed |
|---|---|---|---|
| 11801269 | shell, N20 and N30 (submitted at retry 1 after one `AssocMaxSubmitJobLimit` refusal; two earlier direct submissions refused) | **TIMEOUT**: N20 complete (rc 0, 548 s); N30 cut after its loads were written, before the solve | 19:26 |
| 11801300 | N30 shell (solve beside the participant build) + BeamDyn components, both meshes | **FAILED 1:0**: BeamDyn both meshes rc 0; N30 solve done and stored; N30 read stopped by my own reuse check (bitwise node-order comparison; two builds of the same mesh order their nodes differently) | 11:45 |
| 11801302 | N30 shell reads of the stored solve (check by coordinates: same nodes, difference 0.0 m) + addendum-1 BeamDyn, both meshes | COMPLETED 0:0 | 11:44 |

All `sequana_cpu_dev`, `--ntasks` only. Scratch: 92 MB under `$SCRATCH/l5_twoway/t133/`; group 1.875 T of 2 T. The tool changed between
jobs (reuse paths, addendum step); the hash each job ran is in its log. N20's solve ran in-process (11801269), N30's in 11801300 with the
reads in 11801302; the arithmetic is the same function.

## 4. Gates (N20 / N30)

| gate | observed | verdict |
|---|---|---|
| G-0 snapshot import | proved in every job | PASS |
| G-P projector linear in `Np` / `Tp` / `Mp` | 5.3e-16 / 5.5e-16 | PASS |
| G-L nodal components sum to the stored load | 5.2e-16 / 5.6e-16 | PASS |
| G-L2 component rows sum to the total rows | 1.1e-15 / 1.6e-15 (re-keyed from the stored rows; the job PRINTED 0.94 / 0.90 because its slab key `round(z / slab)` merged neighbours: a defect of the print, fixed and tested) | PASS |
| G-A3 load identity of the total rows (T68) | 6e-15, 7e-15 / 8e-15, 5e-15 | PASS |
| G-S0 backward error of the shell solves | <= 2.7e-17 / 5.4e-17 | - |
| G-S1 shell superposition, every strip | 4.2e-12 / 5.1e-12 deg | round-off |
| G-S2 static total against the stored coupled mean, `box_skin` | < 1e-4 deg at every strip; displacement 0.08 / 0.15 mm of 14.13 / 14.12 m; control read of the stored mean 5e-13 deg | residual zero at the resolution |
| G-B1 BeamDyn total against the stored `t64_all_lin` | 0.0 / 0.0 deg (base 0.0) | PASS |
| G-B2 BeamDyn superposition | 5.4e-3 / 5.4e-3 deg (max over the span); at 0.6 / 0.8 R the component sum is 0.003 / 0.004 deg short of the total | BeamDyn's 1 % secant; predicted <= 5e-3: MISS by 4e-4 |
| G-T T130's linear term reproduced | +0.2697 / +0.2773 (0.6 R), +0.3710 / +0.3965 (0.8 R); difference <= 1.5e-13 deg | PASS |

Superposition holds to round-off on the shell and to 0.005 deg in BeamDyn; shares are given of the sum of the components.

## 5. Per-component table (deg; shell `box_skin` / BeamDyn linear / d = shell - BeamDyn; N20 / N30)

| component | 0.6 R shell | 0.6 R BeamDyn | **0.6 R d** | share | 0.8 R shell | 0.8 R BeamDyn | **0.8 R d** | share |
|---|---|---|---|---|---|---|---|---|
| **F** flap force | +0.878 / +0.878 | +0.523 / +0.523 | **+0.355 / +0.354** | **1.33 / 1.29** | +1.443 / +1.431 | +0.826 / +0.823 | **+0.617 / +0.608** | **1.68 / 1.55** |
| E edge force | +0.330 / +0.329 | +0.333 / +0.332 | -0.004 / -0.003 | -0.01 / -0.01 | +0.486 / +0.486 | +0.449 / +0.447 | +0.037 / +0.039 | 0.10 / 0.10 |
| **M** pitching moment | -1.481 / -1.479 | -1.398 / -1.402 | **-0.084 / -0.077** | -0.31 / -0.28 | -3.385 / -3.382 | -3.111 / -3.139 | **-0.274 / -0.243** | -0.75 / -0.62 |
| A spanwise | +0.001 | -0.000 | +0.001 | 0.005 | -0.002 | -0.003 | +0.001 | 0.003 |
| R hand-off | +0.001 | +0.001 | 0.000 | 0.000 | +0.001 | +0.001 | 0.000 | 0.000 |
| C centrifugal | -0.209 / -0.209 | -0.207 / -0.207 | -0.002 / -0.001 | -0.01 / -0.01 | -0.386 / -0.385 | -0.372 / -0.372 | -0.014 / -0.013 | -0.04 / -0.03 |
| sum of the components | | | +0.267 / +0.275 | 1 | | | +0.367 / +0.393 | 1 |
| total solve = T130's term | -0.482 / -0.480 | -0.752 / -0.757 | +0.270 / +0.277 | | -1.843 / -1.851 | -2.214 / -2.248 | +0.371 / +0.397 | |

0.95 R (information; W3 is not classed, and the outermost strips are fall-back strips of `box_skin`): d_F +0.479 / +0.494, d_M -0.156 /
-0.183, d_E +0.044 / +0.048, d_C -0.030 / -0.031, total +0.343 / +0.333.
Profile of d_F along the span (r/R 0.2 ... 0.95): +0.16 / +0.14, +0.10, +0.13, +0.21, +0.35, +0.56 / +0.55, +0.62 / +0.61, +0.46, +0.47 /
+0.48: it grows from 0.3 R to 0.8 R and FALLS by 0.16 deg between 0.8 and 0.9 R. d_M: 0, -0.03, -0.05, -0.04, -0.08, -0.16 / -0.14, -0.27 /
-0.24, -0.24 / -0.25, -0.16 / -0.19.
With the production read `flat_cut` beside (d against the same BeamDyn): F +0.474 / +0.470 and +0.695 / +0.709; M -0.120 / -0.112 and
-0.476 / -0.439; total +0.365 / +0.371 and +0.254 / +0.308 at 0.6 / 0.8 R: the carrier is the same with either read.

What the table says:
* The shell's twist is the small sum of two large opposite parts: the moment twists it nose-down by 1.5 / 3.4 deg at 0.6 / 0.8 R, the flap
  force nose-up by 0.9 / 1.4 deg. Under the SAME flap-force rows BeamDyn twists nose-up by only 0.52 / 0.83 deg: the shell answers F with
  1.68 / 1.75 times BeamDyn's twist (N30 1.68 / 1.74).
* Under the pure couple M the shell twists 6.0 / 8.8 % MORE than BeamDyn at 0.6 / 0.8 R (N30 5.5 / 7.7 %; 3 - 4 % at 0.95 R): the shell is
  torsionally softer by that amount on the T126 meshes, the direction L3 measured (S-7 / S-1, band mean GJ ratio 0.938, pre-fix mesher) and
  the sign T132's M3 had for the torsion part. This is a same-mesh, same-load number of the torsion response, new here; it is not a section
  GJ and it includes how the couple is put into the skin.
* T132's "linear, not torsion stiffness" is therefore, to within the small E and C parts, the flap-force part: d_F +0.355 / +0.354 deg at
  0.6 R and +0.617 / +0.608 at 0.8 R, against T132's +0.250 / +0.257 and +0.588 / +0.617 (obtained there with an L3 ratio from another mesher).

## 6. Step 4: the shift of F's line of action that would null d_F in BeamDyn linear. NOT DETERMINED

BeamDyn's own response to a uniform torque per band (four bands, job 11801300; ten 0.1 R bands, job 11801302), `G t = d_F` by least squares,
shift = required torque per unit span / F's force per unit span, + = F's line of action moved toward the leading edge (mesh +x; the trailing
edge is toward mesh -x, BeamDyn +y). m (% of the band's mean chord), N20 / N30:

| fit | B1, 0.5 - 0.7 R | B2, 0.7 - 0.9 R | fit residual, max deg | reading |
|---|---|---|---|---|
| pre-set: four bands, all 51 points | +0.309 / +0.260 (8.2 / 6.9 %) | +0.010 / +0.027 (0.4 / 1.0 %) | 0.204 / 0.149 | poor: the root points, where the shell profile is an end value, drive it |
| A1b (post hoc): four bands, r/R 0.15 - 0.92 | +0.143 / +0.150 (3.8 / 4.0 %) | +0.131 / +0.111 (4.7 / 4.0 %) | 0.158 / 0.137 (0.023 / 0.005 at 0.6 / 0.8 R) | not determined by the written size (0.03 deg) |
| A1 (post hoc): ten bands, r/R 0.15 - 0.92 | meaningless (band torques of 1e5 - 1e6 N m / m, alternating) | +0.067 / +0.052 (2.4 / 1.9 %) | 0.041 / 0.011 | ill-conditioned (condition number 2.9e6 / 2.4e6 against 50 for four bands); A1's residual rule calls N30 "determined", which the condition number contradicts: the rule was insufficient and no value is taken from this fit |

So F's line of action would have to move toward the leading edge by 0.14 - 0.31 m (3.8 - 8.2 % chord) in 0.5 - 0.7 R and by 0.01 - 0.13 m
(0.4 - 4.7 %) in 0.7 - 0.9 R, depending on the fit: the sign is stable, the size is not. A band-wise constant shift does not describe a
difference that grows to 0.8 R and falls beyond it.

Known offsets in the chain (band means B1 / B2; BeamDyn section frame, y toward the trailing edge; initial twist +1.9 .. -2.1 deg there):
* shear centre inside the 0R 6x6, from its reference point (= BeamDyn's reference axis = the yaml reference axis): `y_sc` -0.119 / -0.173 m,
  i.e. 0.12 / 0.17 m toward the LEADING edge (`x_sc` +0.035 / +0.038 m); from `S = K^-1`, `y_sc = S[5,0] / S[5,5]`. Root - 0.5 R: -0.006 m.
* F's line of action as applied (the projector's aerodynamic-centre arm, read back from the rows): 0.151 / 0.171 m toward the leading edge
  (0.29 m inboard of 0.5 R). In BeamDyn, outboard of 0.5 R, F therefore acts within 0.03 m of the 6x6's shear centre.
* reduction axis against the shell's reference axis: 0 (1.5 mm).
* The 0R 6x6 holds NO bend-twist and NO extension-twist compliance (V1 and V4 below change nothing to the printed digits): its only torsion
  coupling is that shear-centre offset.

The required shift has the size of the 6x6's shear-centre offset (0.8 - 2.6 times it in B1, 0.06 - 0.8 times in B2) and the sign of moving
that shear centre back toward the reference axis. It is NAMED as the candidate; it is NOT the cause by the run made for it:

**A2 (post hoc, job 11801302): BeamDyn with the shear centre of every station moved onto the reference axis (V2: `S[5,0] = S[5,1] = 0`, direct
flexibilities untouched; control V0 exact, 0.0 deg).** BeamDyn's twist under F becomes +0.927 / +0.929 (0.6 R), +2.156 / +2.167 (0.8 R),
+3.521 / +3.519 (0.95 R) against the shell's +0.878, +1.443 / +1.431, +1.770 / +1.768: it OVERSHOOTS; d_F left = -0.050 / -0.052, -0.712 /
-0.737, -1.751 deg. No variant reproduces d_F (rule of addendum 1: within 20 % at 0.6 and 0.8 R on both meshes). The fraction of that
shear-centre move which d_F amounts to is 0.88 / 0.87 at 0.6 R, 0.46 / 0.45 at 0.8 R, 0.22 at 0.95 R: not one position. And the centrifugal
component contradicts a shear-centre reading: V2 moves BeamDyn's rotating base by +0.042 / +0.120 / +0.163 deg while the shell's C differs
from BeamDyn's unmoved base by only -0.002 / -0.014 / -0.030 deg (fractions -0.03 / -0.12 / -0.18, the opposite sign to F's).
Under M the variants change BeamDyn by < 0.001 deg.

## 7. Predictions

HIT: P1 (C is not the carrier: |d_C| 0.002 / 0.014 <= 0.10); P2 sign statement, d_M at 0.8 R (-0.274 / -0.243 in [-0.30, +0.03]) and M's
share at 0.8 R (-0.75 / -0.62 in [-0.8, +0.1]); P3 (F carries it: share 1.33 / 1.29 in [0.6, 1.6] at 0.6 R, 1.68 / 1.55 in [0.7, 1.9] at
0.8 R; point values 1.0 and 1.3 were low); P4 (E, A, R small); P5 G-P, G-L, G-B1, G-S1, G-S2; P6 for F, E, A, R, C; addendum 1 (a) V0 exact,
(b) V2 moves F more than V1 and nose-up, (d) M unchanged; addendum 2: the residual falls and B1 stays positive.
MISS: P2 d_M at 0.6 R (-0.084 / -0.077 outside [-0.06, +0.06]: the torsion effect is larger inboard than M3's L3 ratio gave); P5 G-B2
(5.4e-3 against 5e-3); P6 for M at 0.8 R (0.031 between the meshes against 0.03); P7 on N20 (B1 8.2 % above 8 %, B2 0.4 % below 0.5 %; N30
inside) and in substance: the shift is not a determined number; addendum 1 (c) (V2 moves BeamDyn's F twist by +1.33 / +1.34 deg at 0.8 R,
predicted +0.3 to +1.0). Not predicted and found: the 6x6 has no bend-twist term at all; d_F falls outboard of 0.8 R; the ten-band fit is
ill-conditioned.

## 8. What it means for L3 (candidates by name; none shown)

The linear difference lives in how each model answers a TRANSVERSE (flap) force with twist: 0.35 / 0.62 deg at 0.6 / 0.8 R, against an
opposite 0.08 / 0.27 deg from torsion stiffness. BeamDyn's answer comes from one thing only, the position of the 6x6's shear centre relative
to the point where the force is put (plus the geometry of the pre-bent axis); the shell's answer contains whatever a real thin-walled
composite section does under shear and bending (its own shear centre, bend-twist coupling of the lay-up and of the swept / tapered
geometry, the load path of nodal forces spread over the skin ring). The size of the difference is that of moving the shear centre by a few
per cent of chord, which is also the size of the offset SONATA reports; a section-level comparison shell against SONATA of the shear-centre
position and of the bend-twist terms (which the 0R table sets to zero) is the L3 measurement that would name it.

## 9. NOT SHOWN

* The mechanism. "Carried by F" is a property of this split (the projector's `Np` with its arm), not a cause.
* The shell's own shear centre, bend-twist coupling or load-path effect: none was measured; which model is right is not addressed.
* The required shift as a number: three fits give 0.14 - 0.31 m (B1) and 0.01 - 0.13 m (B2).
* That the shear-centre offset of the 6x6 is the cause: the one run made for it (V2) overshoots and C contradicts it. Band-wise shear-centre
  moves were not run.
* Why d_F falls outboard of 0.8 R; whether the 0.95 R numbers are a read (fall-back strips of `box_skin` were not listed by this tool).
* Why the 0R 6x6 has zero bend-twist compliance (a property of the SONATA build / cut-off style, not examined).
* Mesh convergence (two meshes; d_M differs by 0.031 deg at 0.8 R, d_F by 0.009).
* Anything about the read term, the nonlinearity, D3's budget or any class: untouched. The D3 worth of d_F and d_M (pp) was not computed
  (no AeroDyn twin was run).
* Independent verification of this task.

## 10. Files

`README.md`, `README_addendum1.md`, `README_addendum2.md` and their hash files; `tables.md`, `result.json`, `table.log`; per mesh
`n20/`, `n30/`: `shell.json` (split, reads per component), `solve.json` (N30), `bd.json` (rows, increments, unit-torque bands), `bd2.json`
(ten bands, variants), job step logs; `job-*.out`; `submit*.log`; `tests_red.out`, `tests_red2.out`, `tests_green.out` (13 passed),
`ruff.out` (check and format clean); `final_sha256.txt`. Tool `tools/l5tw_t133_split.py`, tests `tools/tests/test_l5tw_t133_split.py`,
`scripts/slurm/l5_t133_run.sbatch` (edited once between jobs, with no job pending or running). Scratch: `$SCRATCH/l5_twoway/t133/` (loads,
displacement fields, BeamDyn cases and the variant blade files), 92 MB.

## 11. ADDENDUM 3 (after the parent's note from the verification of T132; no job; `README_addendum3.md` hashed 20:49:35): both reads, equal weight

Tables: `tables_both_reads.md` (every component, both reads, r/R 0.1 ... 0.95, both meshes), `both_reads.json`. Values here are read on
BeamDyn's quadrature points, so they differ from the strip-interpolated station values of section 5 by up to 0.04 deg at 0.8 R with
`flat_cut` (+0.219 / +0.269 here against +0.254 / +0.308 there); the verifier's +0.365 / +0.371 and +0.254 / +0.308 are the station values and
are reproduced by section 5.

**Note (2) could not be used as a prediction**: M had been read before the note arrived. The pre-set's own P2 had written the same sign
(from T132's M3) and it HIT; the note's box ratios under a tip torque (1.05 / 1.15) stand beside this task's 1.06 / 1.09 (N20) under M.

**The verifier's inboard `box_skin` error is confirmed, and it sits in ONE component, F.** d against BeamDyn linear, deg, N20 / N30:

| r/R | F, `box_skin` | F, `flat_cut` | M, `box_skin` | M, `flat_cut` | total, `box_skin` | total, `flat_cut` |
|---|---|---|---|---|---|---|
| 0.15 | +0.098 / +0.078 | +0.021 / +0.021 | +0.007 | -0.008 | +0.121 / +0.100 | +0.011 / +0.012 |
| 0.2 | +0.162 / +0.141 | +0.010 / +0.011 | +0.002 / +0.003 | -0.022 | +0.185 / +0.163 | -0.022 / -0.022 |
| 0.3 | +0.104 / +0.105 | +0.004 / +0.006 | -0.032 / -0.033 | -0.055 / -0.056 | +0.045 / +0.044 | -0.085 / -0.084 |
| 0.4 | +0.132 / +0.131 | +0.160 / +0.163 | -0.047 / -0.045 | -0.074 / -0.075 | +0.052 / +0.052 | +0.063 / +0.065 |
| 0.5 | +0.208 / +0.210 | +0.285 / +0.285 | -0.042 / -0.042 | -0.076 / -0.076 | +0.133 / +0.136 | +0.190 / +0.192 |
| 0.6 | +0.355 / +0.354 | +0.473 / +0.470 | -0.085 / -0.078 | -0.122 / -0.113 | +0.268 / +0.276 | +0.362 / +0.369 |
| 0.7 | +0.563 / +0.551 | +0.636 / +0.643 | -0.156 / -0.136 | -0.226 / -0.204 | +0.424 / +0.435 | +0.437 / +0.469 |
| 0.8 | +0.617 / +0.606 | +0.679 / +0.691 | -0.270 / -0.242 | -0.495 / -0.461 | +0.375 / +0.396 | +0.219 / +0.269 |
| 0.9 | +0.455 / +0.457 | +0.386 / +0.449 | -0.243 / -0.252 | -1.135 / -1.163 | +0.244 / +0.240 | -0.680 / -0.639 |
| 0.95 | +0.470 / +0.484 | +0.248 / +0.269 | -0.161 / -0.189 | -0.964 / -0.938 | +0.327 / +0.316 | -0.680 / -0.638 |

Per component, grows along the span or already present inboard (offset = d(0.2 R), growth = d(x) - d(0.2 R); rule of addendum 3):
* **F: distributed, with both reads.** `flat_cut`: zero inboard (+0.01 at 0.2 and 0.3 R), then +0.16, +0.29, +0.47, +0.64, +0.68 from 0.4 to
  0.8 R, falling to +0.39 / +0.45 at 0.9 R. `box_skin`: an inboard offset of +0.16 / +0.14 at 0.2 R (shell F reads +0.17 / +0.15 there where
  `flat_cut` reads +0.02 and BeamDyn +0.01), which is 46 / 40 % of d_F at 0.6 R and 26 / 23 % at 0.8 R; the growth beyond it is +0.19 / +0.21
  to 0.6 R and +0.46 / +0.47 to 0.8 R. The inboard `box_skin` excess is local: box - cut is +0.15 / +0.13 at 0.2 R, +0.10 at 0.3 R, -0.03 at
  0.4 R, -0.12 at 0.6 R. A section rotation is a local read, so subtracting the 0.2 R value outboard is itself an assumption; both are shown.
* **M: distributed, with both reads**, zero inboard (|d| <= 0.022 at 0.2 R), negative and growing: -0.08 / -0.27 (`box_skin`) and -0.12 /
  -0.50 / -0.46 (`flat_cut`) at 0.6 / 0.8 R. Outboard of 0.8 R `flat_cut` runs away (-1.1 deg at 0.9 R, box - cut +0.9 deg): the read T132
  found to follow the trailing panel, here shown to be excited by M.
* **E**: small at 0.6 R; +0.04 (`box_skin`) / +0.05 - +0.06 (`flat_cut`) at 0.8 R, distributed. **C**: |d| <= 0.024 with either read.
  **A, R**: below 0.002.
* **Total**: with `box_skin` the 0.6 R term (+0.268 / +0.276) is by the rule an INBOARD OFFSET (+0.185 / +0.163 at 0.2 R, growth only +0.083 /
  +0.112): the verifier's finding, reproduced. With `flat_cut` the total is distributed (-0.022 at 0.2 R; +0.362 / +0.369 at 0.6 R).

**What changes in the conclusion, and what does not.** The carrier does not change: with `flat_cut` F carries +0.47 at 0.6 R (1.32 / 1.28 of
the sum) and +0.68 / +0.69 at 0.8 R (3.2 / 2.6 of a sum made small by M's -0.50 / -0.46), M the opposite sign; and with `flat_cut` d_F has
no inboard offset at all, so the flap-force difference is a distributed property of 0.3 - 0.8 R, not a read or root artefact. What changes:
(i) the SIZE of T130's `box_skin` term at 0.6 R is two-thirds inboard read excess, and the `box_skin` numbers of sections 5 and 6 carry it
inside d_F; the shift fits of section 6 were made on the `box_skin` profile and inherit it (one more reason they are not determined);
(ii) `box_skin` is not a clean beam-equivalent read inboard of 0.35 R under a flap force; (iii) the two reads disagree on d_F by 0.06 - 0.12
deg at 0.6 - 0.8 R and on d_M by 0.04 - 0.22 deg, so each component's difference is known to about that, not to the digits printed.
NOT SHOWN, added: why `box_skin` reads +0.15 deg under F at 0.2 R; the section-6 fits redone on `flat_cut`; which read is the right
comparator for a beam twist in 0.3 - 0.8 R.
