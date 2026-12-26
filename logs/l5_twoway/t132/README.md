# L5 T132 PRE-SET: closing the attribution of row D3 (written 2026-12-26 BEFORE any new number; hashed in `preset_sha256.txt`; never edited afterwards)

Task T132 of `odd/tasks/l5-two-way.md` (S5 S12 S13 S14 S24; L302). Rule: `logs/l5_twoway/t93/RULE.md` UNCHANGED (sha256 `93411299...0449ae`,
checked 2026-12-26 19:11). No band, class, rule or tolerance is defined here; the only resolution used is RULE 2's 0.2 pp of the D rows. Corrections
go to a hashed addendum written before the number they concern. The declaration of a formulation limit is the user's.

## 0. What existed when this file was written

Read: the T130 / T132 task lines, S24, L290 - L302 as named, `logs/l5_twoway/t130/` (README, RESULT, addenda 1 and 2), the T130 tools and sbatch,
`logs/l5_twoway/t93/RULE.md`, `docs/validation_closures.md` section S-7, `odd/tasks/l3-v2-closure.md` L133 / L135, `logs/sonata_style0/t5/` (D18),
`logs/l5_twoway/t123/RESULT.md` section 5 and the three `nl_*.json` of T123.
Computed (arithmetic on STORED products only, `tools/l5tw_t132_d3.py predict` -> `predictions.json`, hashed with this file): the linear and
quadratic response fits of sections 2 and 4. NOT computed, not read, not run: any of the five new twist profiles in OpenFAST, any chord-line
rotation, any BeamDyn run with a changed K(6,6), any nonlinear shell solve. No job of T132 had been submitted.
Tests of the tool's arithmetic (`tools/tests/test_l5tw_t132_d3.py`, 23 tests: order combinatorics, chord-line read on a synthetic rigid motion and on
a synthetic panel-only rotation, K(6,6) scaling, kernels) were written BEFORE the code and observed failing first (`tests_red.out`: collection
error, the module did not exist); they pass on the pure functions as of this file.

## 1. Configuration of every number

Corrected mesher f7f18809; N20 = run `$SCRATCH/l5_twoway/t126/cut_n20-11800099`, N30 = `cut_n30-11800097`; mean field
`logs/l5_twoway/t128/cut_n{20,30}/long/means.npz` (snapshots 54 / 56 / 58 / 60 s); production read `flat_cut`; code = frozen snapshot
`$SCRATCH/tmp/l5_t126/snap` (137b3dff, import proved in every job); reference OpenFAST BeamDyn style 0R (blade table
`logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat`). Each mesh against its own gap; no number of one mesh enters a
comparison of the other. Row D3 (and D1 for information): gap in the NODAL definition (ours -10.7929 / -10.7555, q0 -12.4287; gap +1.6358 /
+1.6732 pp, N20 / N30). Every twin value is AeroDyn's CHANNEL thrust / torque of a fixed-geometry OpenFAST run, pp of the stored rigid twin (T80's).
L301 found the channel is like-for-like with the nodal gap for D3 (channel = force-only to 1e-6 pp; thrust has no lever and no moment) and is NOT
for D1 (channel and force-only differ by 0.550 pp): D1 numbers below are information, never subtracted from the nodal D1 gap.
Style-2 residual (L293, L301): NO new twin uses the reference twist of the `twist` / `all` twins; every new profile is built from BeamDyn standalone
profiles and shell reads only, so the residual enters no member of any difference of T132. The stored `twist` twin is used once, in the FIT of the
prediction of section 2 (labelled there), never in a result.

## 2. M1, order dependence of the three twist terms

**States (twist on the 50 AeroDyn nodes, BEM sense, deg; flap / edge / axial = ours, the stored `none` field of that mesh, in every twin):**
* T_bdnl = sense x PCHIP(`l5tw_t4_shape.shape_at`) of the TOTAL `rdzr` profile of case `t64_all_nl` of `logs/l5_twoway/t130/<tag>/bd_R.json`
  (BeamDyn standalone nonlinear, 0R blade, that mesh's mean nodal loads), root 0: the mapping V-c used for the linear case.
* T_bdlin = the stored V-c twist (`t130/addendum2/<tag>/fields_vc.json`), T_box = the stored V-a twist, T_cut = the stored `none` twist
  (`t130/<tag>/fields.json`).
* Increments: N = T_bdlin - T_bdnl (the nonlinearity removed), L = T_box - T_bdlin (linear section difference), R = T_cut - T_box (read).
  The eight profiles are T_bdnl + any subset of {N, L, R}.
* Stored twins that ARE one of the eight: {N} = V-c (job 11800930), {N, L} = V-a, {N, L, R} = `none` (job 11800877). NOT reused: V-b and V-ab carry
  the BeamDyn nonlinear increment on flap and edge as well as on twist, so they are not members of the set on our fixed flap / edge field; their
  pure-twist counterparts {L, R} and {L} are run new, and the difference to V-b / V-ab is reported (the worth of the flap / edge increment).
* New twins, five per mesh: `p0` = {} (T_bdnl), `pL`, `pR`, `pNR`, `pLR`. Decks by `l5tw_t93_swap.build_deck` (unedited), as T130.

**Definitions.** D(S) = D3 (D1) of the twin with profile S. Value of term t at S (S a subset of the other two) = D(S + t) - D(S): four values per
term (S = 0, each other term alone, both), which are all the values the term takes over the six orders. Spread = max - min of the four. Order mean
= mean over the six orders (weights 2 : 1 : 1 : 2). Pure interactions = Moebius terms of D over the subset lattice (three pairs, one triple).
T130's values are: N at S = {L, R} approximately (V-b, with flap / edge), L at S = {N} (V-c), R at S = {N, L} (V-a).
Closure outside the three terms: D(`p0`) - q0 = our flap / edge / axial field with BeamDyn nonlinear's twist under our loads, against the coupled
reference (loads-and-closure, instrument, flap / edge / axial differences; not divided here).

**Predictions (source: `predictions.json`; D3 first, N20 / N30).**
* If AeroDyn's response were linear in the twist profile (T130's linear kernel a0 + a1 x, fitted on V-a and V-c): spread 0 for every term.
  That kernel misses the stored `twist` twin by 0.103 / 0.067 pp, so the response is not exactly linear.
* Size the quadratic model suggests (D - D(none) = int [(a0 + a1 x) dtheta + b0 (theta^2 - theta_none^2)] dz, least squares on the five stored
  twist twins V-a, V-c, `twist` (carries the style-2 residual), V-b, V-ab (carry flap / edge increments); fit residuals <= 0.038 pp): spreads
  N 0.019 / 0.046, L 0.018 / 0.041, R 0.018 / 0.037 pp; pairs N+L -0.010 / -0.025, N+R +0.009 / +0.021, L+R +0.008 / +0.016; triple 0 by
  construction of the model. Stored direct evidence of one pair: D(V-ab) - D(V-a) - D(V-b) + D(none) = +0.020 / +0.016 pp.
* **Written prediction, D3: the spread of each of the three terms lies in [0, 0.10] pp on both meshes, i.e. below the 0.2 pp resolution: the term
  values are order-independent at the resolution.** Order means predicted (points; judged HIT iff within 0.2 pp, the D resolution, nothing else):
  N +1.87 / +1.83, L +2.02 / +1.92, R -1.88 / -1.60. D3(`p0`) predicted -12.33 / -12.42, i.e. closure D(`p0`) - q0 = +0.10 / +0.00 pp (points).
* **D1 (information, channel): spread of each term in [0.2, 0.5] pp** (quadratic model: N 0.41 / 0.39, L 0.39 / 0.35, R 0.38 / 0.32; stored pair
  +0.133 / +0.106): D1's terms are predicted order-DEPENDENT at the resolution.

**What the result may say.** Spread of every D3 term <= 0.2 pp: the three values are unique at the resolution and the order mean is the value of
record of T132. Otherwise the spread is the result and each term is a range. **May not say:** which term "carries" the gap (RULE 3: cancelling
pairs stay pairs whatever the order), anything about the cause of a term, or anything about mesh convergence (two meshes).

## 3. M4, the read term against a third read: the chord line

**Definition (`chord_line_operator`, tested on a rigid motion and on a panel-only rotation).** Per strip k: the cut of the SKIN elements of the
coupling mesh (`fsi_participant.skin_corner_rows`: no web, no tip cap) by the plane X . span = `_strip_centres[k]` of the snapshot participant, the
same plane and the same crossing rule as `flat_cut` (edge crossings, displacement linearly interpolated along the element edge). The two END POINTS
are fixed on the REFERENCE cut: the cut points with the smallest and the largest coordinate along the principal axis of the wall-length weighted
covariance of the cut points (mode `principal`: the leading-edge and trailing-edge ends; on a flatback section the trailing end is one corner of
the flat back). Beside it, mode `farthest` (the two cut points farthest apart). Rotation = span . (c x (u_B - u_A)) / |c|^2, c = B - A: the
linearised rotation of the line about the span, the sense of the shell's rotation about +span = the sense of `flat_cut` / `box_skin` (mesh sense,
nose-down negative). Rigid bending: the cut plane is perpendicular to the span, so a rigid motion reads theta . span exactly and no bending table
is removed, exactly as for `flat_cut` (`box_skin` removes it with the centroid-line table because its rings are tilted). A strip without a cut
(strip 0) takes the stored `flat_cut` value and is listed.
**Field:** `means.npz` U of each mesh, matched to the participant nodes by `l5tw_t58_axial.match_nodes`. **Compared with:** the stored `flat_cut`
and `box_skin` strip profiles of the SAME field (`t130/<tag>/field.json`), along the span and at 0.6 / 0.8 / 0.95 R (`np.interp` on `ref_r`, the row
definition). **Control:** `affine_cut_rotation` (this tool's own evaluation of the flat-cut functional on the same cut) against the stored
`flat_cut` profile; reported, expected <= 1e-6 deg on every strip with a cut.
**"Within the mesh difference"** (the task's criterion, no tolerance of mine): at a station, |chord - `flat_cut`| against
max(|chord N20 - chord N30|, |`flat_cut` N20 - `flat_cut` N30|). Beside it, for information, RULE 2's eps of the W row (0.0225 / 0.0572 deg; W3
0.2015, not classed).
**D3 effect:** (i) the linear kernel of that mesh (fitted on V-a, V-c) applied to sense x PCHIP(chord - `flat_cut`); (ii) one twin `pC` per mesh =
`none` with the twist replaced by ours + sense x (chord - `flat_cut`) on the strips (the construction of V-a), D3(`pC`) - D3(`none`).

**Prediction (reasoning, no number existed).** `flat_cut` is a wall-length weighted affine fit over the WHOLE cut: the thin trailing panels
enter with their length, the stiff box with its own. `box_skin` leaves the panels out. The chord line uses two points only, and one of them is the
tip of the trailing panel, so it takes the panel's rotation times its lever share undiluted (the synthetic test: a panel-only rotation psi behind a
hinge at 0.6 c reads 0.4 psi on the chord line and less on the affine fit). Therefore:
* P4a: (chord - box) has the sign of (`flat_cut` - box) at 0.6, 0.8 and 0.95 R on both meshes (stored: +0.095 / +0.094, -0.117 / -0.089,
  -1.001 / -0.941 deg) and is LARGER in magnitude: ratio (chord - box) / (`flat_cut` - box) > 1 at the three stations.
* P4b: the chord line is nearer to `flat_cut` than to `box_skin` at 0.8 and 0.95 R.
* P4c: the production read is NOT the chord-line rotation to within the mesh difference at 0.95 R (the chord line exceeds it); at 0.6 R I do not
  predict the side.
* D3 effect of the chord-line twist (kernel): same sign as the read term's own (R is -1.85 / -1.57 pp), i.e. negative, size not predicted.
**May say:** whether the read term is "the chord line of a deformable section rotates more than its box" (P4a and P4b hold and chord ~ `flat_cut`)
or "the flat cut reads something that is neither the box nor the chord line". **May not say:** which of the three reads is the aerodynamic twist
(a modelling statement), nor that the trailing-panel deflection of a linear shell is physical (T123: it is not, outboard).

## 4. M3, the linear term against an independent L3 number

**The L3 numbers found (stated with mesh and reference).**
* S-7 global, as its test reads it (`tests/validation/blade/v2/test_v2_iea15mw_s7_torsion.py`; `odd/tasks/l3-v2-closure.md` L133): twist ratio
  shell / beam **1.176426** (shell twists 17.6 % MORE: softer), tip torque 1000 N m, band 0.2 - 0.85 z_tip, gmsh chord-scaled N20, 38485 nodes,
  reference the upstream BeamDyn DECK K66 integral; documented red (bound 5 %). Against BeamDyn on the SONATA style-0 table (own adhesive) the same
  reading is 1.176426 / 0.9949 = **1.1825** (L135 (d), label D), i.e. a stiffness ratio shell / beam of **0.8457**. L133's own reading: "the
  17.64 % is not a stiffness gap", it is the S-1 GJ deficit accumulated from the root (8.2 of the 17.6 pp from z < 0.2 z_tip).
* S-1 sectional, per station: GJ shell / SONATA style 0 (`logs/sonata_style0/t5/d18.json`, `pairs["shell/s0"]`; shell N20 38485 nodes, SONATA mesh
  400): band 0.20 - 0.85 mean **0.938**; 0.25 - 0.65 1.009; per station 0.35 / 0.29 / 0.23 / 0.21 / 0.19 / 0.12 / 0.17 / 0.46 / 0.64 at eta
  0.01 ... 0.20, 0.91 - 1.08 at 0.25 - 0.60, 0.925 / 0.850 / 0.805 / 0.827 / 0.932 at 0.65 - 0.85, 1.54 / 0.76 at 0.90 / 0.95. L133 (ii): the S-7
  reading is this profile integrated (ratio 1.0019).
* `docs/validation_closures.md` (S-7, 2026-10-10: 1.0390 at es 0.125) is the OLD element-size mesher and the old load / estimator; not used.
* **Comparability:** same blade input (windIO v2 yaml), same mesher family and N (N20; no L3 number exists at N30), but measured 2026-11-30 /
  12-21 BEFORE the trailing-edge fill correction f7f18809, against SONATA style 0, not the 0R table (0 and 0R agree to <= 0.03 % from eta 0.65 to
  the tip, T92; inboard they differ). It is NOT the same mesh configuration as the T126 fields. **M3 is therefore an order-of-magnitude
  consistency check, labelled as such in every sentence that uses it**; at N30 it applies an N20 ratio and says so.

**Measurement.** BeamDyn standalone, the T130 chain unchanged (`l5tw_t84_bd.cmd_run` with `l5tw_t68_bd.FIELD_T64` pointed at that mesh's
`means.npz`; case `t64_all_lin`), on a copy of the 0R blade file in which ONLY K(6,6) of every station (the torsion diagonal in BeamDyn's order
Fx Fy Fz Mx My Mz; the task text calls it K44) is multiplied by the ratio (`scale_k66`; tested: every other byte unchanged). Variants:
**A (primary)** the S-1 station ratios at all 26 stations (the table has the same 26 eta); **Ab** the same inside 0.20 - 0.85 and 1 outside (the
band S-1 / S-7 assert); **B** uniform 0.8457 (the S-7 global number against style 0). Control: the unscaled file through the same call must
return the stored `t64_all_lin` profile (difference reported). Read: d theta = `rdzr`(scaled) - `rdzr`(stored linear) at 0.6 / 0.8 R (and 0.95,
listed), against the measured linear term box_skin - BDlin = +0.270 / +0.277 (W1), +0.371 / +0.396 (W2) deg. D3: variant A by one twin per mesh,
`pA` = `none` with twist = sense x PCHIP(`rdzr` scaled), D3(`pA`) - D3(V-c), against +1.955 / +1.853 pp; Ab and B through the linear kernel.
Fraction reproduced = d theta / (box - BDlin) and dD3 / linear term.

**Prediction** (torsion-only estimate: d theta(z) = int_0^z theta_lin'(s) (1 / ratio - 1) ds on the stored linear profile, which treats the whole
twist as torsion; kernel for D3; `predictions.json`), N20 / N30:
| variant | d theta 0.6 R | d theta 0.8 R | fraction of the linear term 0.6 / 0.8 R | dD3 (pp) | fraction of the D3 linear term |
|---|---|---|---|---|---|
| A | +0.014 / +0.014 | -0.213 / -0.217 | +0.05 / +0.05 ; -0.57 / -0.55 | -0.76 / -0.79 | -0.39 / -0.43 |
| Ab | +0.016 / +0.016 | -0.211 / -0.215 | +0.06 / +0.06 ; -0.57 / -0.54 | -0.89 / -0.92 | -0.45 / -0.50 |
| B | -0.137 / -0.138 | -0.404 / -0.410 | -0.51 / -0.50 ; -1.09 / -1.03 | -2.25 / -2.32 | -1.15 / -1.25 |
**Written prediction (A): d theta at 0.6 R in [-0.05, +0.05] deg; at 0.8 R in [-0.32, -0.11] deg; D3 fraction in [-0.65, -0.20]** (the ranges are
+-50 % of the estimate, my guess of what the neglected bend-twist coupling can do). In words: **the L3 torsion-stiffness difference has the WRONG
SIGN to be the linear term outboard: the shell is torsionally SOFTER than the beam table in L3 (it would twist more), while the linear term says
the shell twists LESS than BeamDyn linear. The fraction of the linear term that L3's torsion stiffness reproduces is predicted <= 0.05 at 0.6 R and
negative at 0.8 R and in D3.** If so, the whole linear term (and more: linear term minus the torsion part) is "linear, not torsion stiffness".
**May not say:** what that remainder is (bend-twist coupling, shear centre, load path are names, not measurements here).

## 5. M2, geometric nonlinearity on our shell: NOT RUN, decided here on stored evidence

The task allows at most one `sequana_cpu_dev` job (19 min) and only "if it fits". It does not fit, on the stored record of the same solver on the
same blade (T123, `logs/l5_twoway/t123/nl_N20_S20_F1_{L0,L1}{,_cf}.json`, job 11799398, 2 h 50 min; gmsh N20 with a 1 mm floor, pre-fix mesher):
`StaticNonlinearSolver` (TL Newton, load control) accepted its FIRST load step, lambda = 0.025, after 488 - 740 s, and stopped after eight
halvings at lambda = 0.0381 - 0.0428 (3.8 - 4.3 % of the rated aero load), with more than 99.7 % of the out-of-balance force within 1 m of
z = 95.2 m in the trailing panel, in all four cases (T8 / T9, L13 - L16: the same barrier at lambda 0.04 - 0.05 on N8). One 19-minute job on N20
would hold the mesh build, the linear solve and at most one accepted step at 2.5 % of the load; BeamDyn's nonlinear-minus-linear twist (+0.211 /
+0.361 deg at 0.6 / 0.8 R at FULL load) is not comparable with a state at 2.5 %. Further, the solver scales one load vector by lambda: the
rotating prestress "as the linear replay has it" (K_G of the full centrifugal state plus K_SP, constant while the aero load rises) cannot be given
to it without a `src/` change (T123 RESULT section 5, last bullet), which is outside this task's surfaces. **Prediction, should anybody run it:
it stops below 5 % of the load in the trailing panel near z 95 m.** What the stored record does give, labelled as another mesh configuration
(N20 with floor, pre-fix): up to 4.2 % of the load the BOX rotation stays within 1.6 % of linear, while the ring-read twist at z 95.5 m / 0.95 R
is 1.15 - 1.30 times linear. The nonlinearity term of D3 therefore stays BeamDyn's.

## 6. Closing statement (what RESULT.md will contain, fixed here)

* D3 budget per mesh: gap = I-hand + I-dir + F-aero (stored, T130) + [N + L + R] (M1: value at T130's order, the four values, spread, order mean)
  + closure D(`p0`) - q0. Each term with its anchor: N: BeamDyn nonlinear minus linear (reference-side; ours NOT SHOWN, M2); L: M3; R: M4.
* Fractions of the gap: (a) linear torsion stiffness tied to L3 = the D3 effect of variant A (twin), labelled order-of-magnitude; (b) geometric
  nonlinearity = N (BeamDyn's); (c) section deformability = R; (d) load direction (I-dir), instrument, engine (F-aero, I-hand) and the closure;
  (e) unattributed = L minus (a) ("linear, not torsion stiffness") and what the closure holds. Fractions are of the gap of that mesh and need not
  lie in [0, 1]; they sum to 1.
* RULE 5 applied as written, Reading D and Reading S (`l5tw_t130_addendum.clauses`, unedited), to the final term list, in which U-lin (kind U by
  name) is divided into the torsion part (kind U: "the linear section difference" stays U by RULE 3 whatever its origin) and the rest, and
  U-rest' becomes the closure. Expected, written now: no class changes (Reading D PARTLY; Reading S NOT DECIDABLE or no clause fits); no row
  becomes FORMULATION LIMIT, because cancelling pairs remain. If a class changes, the clause that now holds is named.
* A plain list NOT SHOWN.

## 7. Jobs, controls, scratch

* Jobs (`scripts/slurm/l5_t132_run.sbatch`, `sequana_cpu_dev`, `--ntasks=N` only, 19 min, TMPDIR `$SCRATCH/tmp/l5_t132/job-<id>`; snapshot import
  proof, RULE hash and this file's hash printed): J1 = the ten M1 twins (STEP=of); J2 = STEP=shell (M4, one `flat_cut` participant per mesh) and
  STEP=bd (M3, BeamDyn 9 s per variant); J3 = the four twins `pA`, `pC` (after J2). A refused submission (`Job violates accounting/QOS policy`):
  wait 5 minutes, at most 8 retries per job, then the step is reported NOT RUN.
* Gates of every twin: the four of `l5tw_t130_terms.cmd_analyze`, unchanged (rebuild, imposed Theta 0.005 deg, net lag, window >= 700).
  Control of the analysis: the stored V-a run of T130 read by this tool must return the stored D1 / D3 (difference reported).
* Scratch: group usage 1.871 T of 2 T at the start. Fourteen twins x about 125 MB = about 1.8 GB under `$SCRATCH/l5_twoway/t132/` (< 3 GB); no
  restart / checkpoint file is written by these decks; if one appears it is deleted. Nothing of another task is deleted.
* Not touched: every existing tool, sbatch, pre-set, `logs/l5_twoway/t93 | t126 | t128 | t129 | t130 | t131`, the odd document. No commit.
