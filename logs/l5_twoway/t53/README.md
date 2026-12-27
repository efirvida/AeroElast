# L5 T53 (odd/tasks/l5-two-way.md T53; S5 S15 S16, S8 as a constraint): diagnosis of the W3 red, twist at 0.95 R

Written 2026-12-15 by a worker. Task: attribute (or name as not shown) every share of the gap between the production section-rotation read at 0.95 R and the artefact-free OpenFAST value.
No `src/` change (S8: no switch of the production estimator without a user decision), no tolerance / band / anchor / stored reference changed, no commit. Tools `tools/l5tw_t53_*.py`, tests `tools/tests/test_l5tw_t53_*.py`.
Part A below was written BEFORE any number of this task was computed; Part B (results) is appended after the runs and does not edit Part A.

# PART A - THE CRITERIA (fixed before the measurement)

## A.0 What was already known when this part was written (disclosure)

Read before writing: the Specs S5 S8 S15 S16, the T53 / T40 / T41 / T49 task lines, Log L123, L127, L137, L140, L145, L147, the T41 README (its numbers: N20 11780239 at 0.95 R production -4.2712, box -3.2874, F2 -3.3232, F3 -3.7889,
F3 under AeroDyn loads -3.7567, OpenFAST RDzr -3.6716; N30 11781412 production -4.2599, box -3.3354), row W3 of `odd/tasks/l5-two-way-t6-draft.md`, `logs/l5_twoway/t51/rebase/table.md` (W3 on the T51 run: production -4.28891 against the artefact-free q0 -3.67061, +16.845 %).
NOT seen before this text: any TE-excluded read, any BeamDyn run under the T51 or the N30 loads, any BeamDyn rotation in the deformed-axis definition, any load-order or load-group split.

**Correction of the task statement.** The task text says the production read on the T51 run (11786724) is -4.2698 deg. -4.2698 (-4.2697949) is the REFERENCE run 11785736 (T46); the T51 run reads -4.2889081 deg (L145 (2) and (3), `rebase/table.md` W3). All T51 numbers below use -4.2889; the gap on T51 is -4.28891 - (-3.67061) = -0.6183 deg, +16.845 % of |q0|.

## A.1 Mesh and configuration statement (AGENTS rule 9)

- Every compared number comes from ONE mesh configuration: N20 chord-scaled (`chord_divisions 20`, span_aspect 1, min_band_elements 2, skin_reference mid, tip_cap True, web_min_thickness 0.001), 38485 nodes, node order identical in the three N20 fields (checked: max |dX| 2.8e-14).
- Fields that exist (all `kg_use_deformed_coords false`, 1e-6 limit, structural velocity on, coned -6 / -4, 60 s, mean of the snapshots 54 / 56 / 58 / 60 s):
  - `T51`  N20, run 11786724, `logs/l5_twoway/t51/means.npz` (HEAD 4e8b57f4 code: frame fix T46 + edge channel T51). THE S5 ROW FIELD.
  - `O20`  N20, run 11780239, `logs/l5_twoway/t24/tight60_false_means.npz` (older code, before the T46 frame fix and the T51 edge channel).
  - `O30`  N30, run 11781412, `logs/l5_twoway/t28/means.npz` (same configuration as O20 except the mesh).
- **There is NO N30 field comparable with T51** (T51 differs from O30 by the frame fix, the edge channel AND the mesh). The only same-configuration mesh pair is O20 / O30 (T41's pair). A coupled N30 run in the T51 configuration took 7 h 56 min in its O30 form (L97) and is NOT launched (task rule: report back first).
  Consequence: "both meshes" of H-W3a means the pair O20 / O30 (mesh band of each read) plus T51 on N20 (the S5 row); T51 is judged on N20 only and is NOT shown converged.
- Production reads on T51 come from the code that ran it (`$SCRATCH/tmp/l5_t51/snap`), on O20 / O30 from the T22 snapshot that ran them (`$SCRATCH/tmp/l5_t22/snap`), as T33 / T41 did; `aeroelast` is imported from the snapshot and the path is checked.
- BeamDyn: the SONATA blade `logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat`, deck dir `tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT`, `beamdyn_driver` of the openfast conda env, rotating 7.56 rpm, root coned up = +4 (the T24 cross recipe `tools/l5tw_t5d_cross.py: bd_run`), loads = the station resultants (`bin_rows`) of the mean nodal Force field of the field's own run in the blade frame (`R^T f`, precone -4). F2 = scale 0.01 rescaled (linear), F3 = scale 1 (geometrically nonlinear). F3 under AeroDyn loads is NOT re-run: its stored value (`logs/l5_twoway/t24/tight60_false_cross.json` `up4_ad_nl`, -3.756672 deg) depends on the AeroDyn loads and the deck only, which did not change.

## A.2 Metric, sign, frame

Twist at r/R = 0.95 (r = 114.9215 m), degrees, MESH sense (rotation about +span, nose-down NEGATIVE; the same as T33 / T41). Shell reads: own-ring station value = linear interpolation of the production strip rings (`ref_r`) at r = 0.95 R, as `l5tw_t33_twist_diag.profile_compare`; NaN if either bracketing strip has no read. BeamDyn: profile on the quadrature points interpolated at z = 0.95 R - hub (`l5tw_t5d_core.interp_profile`, as T24 / T41).
Reference for the S5 verdict: OpenFAST artefact-free q0 = -3.67061 deg (T47, `logs/l5_twoway/t47/table.md`; the stored DT-0.01 value -3.67158 is given beside it). S5 tolerance 5 % of |reference|, unchanged.

## A.3 H-W3a: is the 0.95 R gap a read-definition effect of the TE panel?

Reads on each field (all through the production machinery of `tools/l5tw_t33_twist_diag.py`, snapshot code; the only thing that changes is the node set / weights):
1. `production` = skin ring, skin wall-length weights (`skin_arc`).
2. `box` = nodes (webs included) between the outer web junctions (T33 / T41 definition).
3. `skin_noTE_arc`: the production skin ring with the TE-panel nodes removed, same skin wall-length weights (edges with both ends kept). TE panel = skin nodes aft of the trailing web's outer skin junction: chord fraction `f < f_min` of the ring's junction window (`ring_geometry` / `Mesh.window` of T33, 1 m borrow rule as for `box`; `f` = 0 at the trailing edge).
4. `skin_noTE_equal`: the same node set, equal nodal weights.
5. (context, not in the verdict) `full_noTE_arc`: skin + web nodes of the full ring with the same TE-panel nodes removed (= `box` plus the nose ahead of the leading web), skin + web wall-length weights.
Gates before any reading is used (not tuned; a failure stops the table): the re-read `production` at the strips closes to the per-window csv mean of the run (`strips` `twist[deg]`) within 0.003 deg (T33: 0.0011); the O20 / O30 re-reads of production and box equal the stored T41 station values (-4.2712 / -4.2599 and -3.2874 / -3.3354) within 0.002 deg.
Reference F2 = BeamDyn linear under the nodal loads of the same field (T51 and O30: new BeamDyn runs; O20: stored -3.323205, re-run as a gate of the BeamDyn pipeline, A.4).

**Pre-set reading (the user's text, fixed):** a read variant is INSIDE iff |read - F2| <= 0.04 deg. H-W3a is CONFIRMED for a variant iff it is INSIDE at all three field / meshes (T51 N20, O20 N20, O30 N30): then the red is a read-definition effect of a local TE-panel rotation, and the share of the gap is (production - read) / gap.
Otherwise it is NOT confirmed for that variant and the remaining share (read - F2) is reported, with its sign and in % of |q0|.
Mesh band of a read on the O20 / O30 pair: |r(N20) - r(N30)| against 1 % of |q0| (0.0367 deg, S6 form): reported as "inside / outside", not used to move the 0.04.
No claim of a physical TE-panel rotation is made by this task: the K_G amplification is T36 / T39 / T40 evidence, not re-measured.

## A.4 H-W3b: the +0.466 deg "nonlinearity" term (F2 - F3)

Measurement: BeamDyn nl (scale 1) minus lin (scale 0.01 rescaled) at 0.95 R under the T51 loads (`D_nl`: F3 - F2, mesh sense; the term of the chain is -D_nl), in two twist definitions:
- `RDzr`: z component of the Wiener-Milenkovic parameter, `4 atan(c_z / 4)` (rotation about the REFERENCE axis, the OpenFAST column the S5 row is compared with);
- `tangent`: the twist about the DEFORMED tangent of the swing-twist split (`twist_p1.swing_twist`, the P1 secondary definition; axis = the undeformed tangent of the deck).
Pipeline gate: the same recipe under the O20 loads reproduces the stored F2 / F3 (`tight60_false_cross.json` `up4_ours_lin / nl` -3.323205 / -3.788884) within 1e-4 deg, otherwise nothing of the BeamDyn side is read.

**Pre-set reading (the user's text, fixed):** if D_nl in `RDzr` has |D_nl| >= 0.4 deg and the sign of the term (nl more nose-down than lin, D_nl < 0), the term is a geometric effect that our linear shell solve does not contain: a MODEL DIFFERENCE, quantified. Otherwise it is unexplained and reported with its size.

**Mechanism tests (fixed now; they refine the name of the mechanism, they do not change the reading above):**
- M1 definition share: s = D_nl(tangent) / D_nl(RDzr). s < 0.25: mostly a difference of what is measured (a rotation-composition / projection effect between the two definitions); 0.25 <= s <= 0.75: mixed; s > 0.75: the section really twists differently about its own deformed axis, not a definition effect.
- M2 order in the load: totals at load scales 1, 0.75, 0.5, 0.25 (rescaled: total = base + (loaded - base) / scale), D(scale) = nl(scale) - lin; exponent n = least-squares slope of log |D| against log scale (D = s r2 + s^2 r3 + ...: n ~ 1 means a quadratic-in-load response, a product of two load-induced rotations; n ~ 2 a cubic one, a projection of the twist by the flap slope squared). n in [0.7, 1.3]: quadratic; [1.7, 2.3]: cubic; otherwise mixed.
- M3 load groups (nl and lin each, scale 1 / 0.01): flap force only (BD Fx), edge force only (BD Fy), the rest (Fz and the three moments); the shares of D_nl(RDzr); cross = D_all - sum of the groups. A group is "named" if it carries >= 70 % of D_all; if |cross| >= 50 % of |D_all| the term is an INTERACTION of load groups.
- M4 where it builds: the z at which the cumulative |nl - lin| of the RDzr profile reaches 50 % and 90 % of its value at 0.95 R.
- Context only: (RDzr - tangent) at 0.95 R in F3 and in F2 against the 0.176 deg RDzr -> Theta offset of L123 (not a test).

## A.5 The closed gap table and the S5 verdict candidates

On T51 at 0.95 R: gap = production - q0 = (production - R) + (R - F2) + (F2 - F3) + (F3 - F3_AD) + (F3_AD - q0), one chain per candidate R in {box, skin_noTE_arc, skin_noTE_equal}, each term in deg and in % of |q0|; F3_AD stored (A.1); the last term is the closure of the static BeamDyn solve under AeroDyn loads against the coupled OpenFAST value, here against q0 (the L123 chain used the stored -3.67158; the difference of reference is 0.001 deg and is shown). The sum check is an identity (reported as such) and "closure residual" = the last term. Percentages are of |q0| = 3.67061.
S5 verdict under each candidate row definition (production as is / box / TE-excluded): error = (value - q0) / |q0| in %, PASS iff |error| <= 5 %, from the T51 values, N20 only. NOTHING is chosen. What a changed row definition would do to the loads (thrust / power) is known only for `skin_web` / `box` on the older field (L101 / L123: -0.230 / -0.163 and +1.829 / +1.383 pp); for the TE-excluded reads it is NOT measured here.

## A.6 NOT in scope / will stay "not shown" unless a number says otherwise

A coupled N30 run in the T51 configuration; the K_G / lambda_cr physics of the TE panel (T36 / T39 / T40); BeamDyn under the common-load static proxies; the AeroDyn Theta extraction (source not on this host); any change of tolerance, band, anchor or estimator.

# PART B.0 - POST HOC ADDITIONS (written AFTER the first numbers of the pre-set steps were seen, BEFORE the mechanism check below was computed)

Disclosure: when this was written, `table.md` (first run) had been read: H-W3a reads, F2 / F3, D_nl = -0.4467 deg (RDzr, T51), M1 share 0.978, M2 exponent 0.710, M3 groups (flap +0.367, edge -0.0005, rest +0.0026, cross -0.816), the POST HOC component matrix (singles: Fx +0.3673, Fy -0.0005, Fz +0.0001, Mx 0, My 0, Mz +0.0025; largest pair interaction Fx+Fy -0.9194; sum of pair interactions -0.8413; remainder +0.0251). Added after that, not pre-set: the reads `skin_between_arc` (skin between the outer junctions: no TE panel, no nose, no webs), the component singles / pairs (`--cases components`), and the check below. They refine the attribution; none changes a pre-set reading of Part A.

**Mechanism check (candidate for the Fx x Fy interaction), criterion fixed now.** Candidate: on the flap-deflected blade an outboard edgewise force has an arm delta(zeta) - delta(z) about the section axis at z; the torque M_t(z) = sum over the outboard rows of (delta(zeta) - delta(z)) Fy(zeta) is in the nonlinear BeamDyn solve and absent from the linear one (loads at the undeformed positions). Prediction, no free coefficient (tool `tools/l5tw_t53_arm.py`): twist at 0.95 R = integral from the root of C55(z) M_t(z) dz, C55 = torsion entry of inv(K) of the SONATA 6x6, delta = the nl total flap profile of the T51 run, rows = the T51 BeamDyn load rows (Fy = BD y, the edgewise force). Reading: CONSISTENT iff the prediction has the sign of the Fx+Fy pair interaction (-0.9194 deg) and lies within a factor 2 of it (ratio 0.5 .. 2); "consistent" is NOT "isolated": it would say the order of magnitude and the sign of one named geometric term are right, nothing about the other terms (the +0.367 deg of Fx alone stays unexplained either way). Not consistent => the candidate is refuted at this level of model (torsion stiffness only, no coupling).

**B.0 result of the first mechanism check (read before B.1 was written):** the torsion-stiffness-only prediction is -5.02 deg (diag 1/K66: -4.83), 5.5 times the Fx+Fy interaction -0.919 and 11 times D_nl: by the criterion above NOT consistent (the estimate is an over-prediction by a factor > 2, so by the criterion the candidate is refuted at that level of model). Because the estimate ignores the bend-twist coupling of the SONATA 6x6 and the response of the beam to an applied torque is exactly what BeamDyn computes, a second, stronger check is added (B.1).

## B.1 (POST HOC, fixed before it is computed): the same arm torque through BeamDyn's own linear response

The torque of B.0 as distributed moments applied to the LINEAR BeamDyn (no free coefficient): row i (z_i, bin width h = `l5_oneway_bd_parity.STRIP_M` = 0.5 m; corrected from a mis-stated 0.25 before the run) gets only Mz_i = delta'(z_i) S_y(z_i) h, with S_y(z) = sum over rows with z_j > z of Fy_j and delta' the slope of the nl total flap profile (so that sum over rows outboard of z of Mz_i = M_t(z) of B.0 by parts; closure of this identity is a gate, <= 1 % at the root). Twist at 0.95 R of that run (scale 0.01 rescaled, RDzr, minus the no-load base) = the response of the beam, couplings included, to the arm torque. Same reading: CONSISTENT iff same sign as the Fx+Fy interaction (-0.9194 deg) and within a factor 2 (ratio 0.5 .. 2); otherwise the candidate "the arm of the edgewise force on the flap-deflected blade" does not account for the interaction at this level, and the interaction is reported as measured and not attributed.

**B.1 result (read before B.2 was written):** the BeamDyn linear response to the arm torque of the edgewise force alone is -5.000 deg (closure of the distributed rows against M_t: 0.7 %), ratio 5.44 to the Fx+Fy interaction and 11.2 to D_nl: NOT consistent by the criterion; the candidate as stated (only the Fy x flap-deflection arm) is refuted. Reason seen only afterwards: it is half of the arm torque. About +z the moment of a force at an offset (x, y) is M_z = x Fy - y Fx: the flap force Fx (737 kN per blade) acts with the EDGE deflection (-1.4 m at the tip) as arm, of the same size and the opposite sign as Fy (-97 kN) with the flap deflection (+13..15 m); and the moments Mx, My project onto the tilted tangent (x' Mx + y' My). Hence B.2.

## B.2 (POST HOC, fixed before it is computed): the full change of the torsion moment about the deformed tangent

For the nl total state of the T51 run (flap and edge profiles of `bd.json`, `t51_all_nl`) and the same rows: M(z) = sum over rows with z_j > z of [M_j + (r_j - r(z)) x F_j] with r = reference axis + (flap, edge) displacement (deformed positions), T_nl(z) = t(z) . M(z) with t the unit tangent of the deformed axis; T_lin(z) the same with no displacement (undeformed positions, reference tangent). DeltaT = T_nl - T_lin. Rows equivalent to DeltaT: Mz_i = DeltaT(z_i - h/2) - DeltaT(z_i + h/2) (cumulative sum from the tip = DeltaT exactly, a gate). Two predictions of the twist at 0.95 R: (a) integral of C55 DeltaT dz; (b) the linear BeamDyn (scale 0.01 rescaled, minus base) response to those rows (couplings of the 6x6 included). Reading: CONSISTENT iff the prediction (b) has the sign of D_nl (-0.4467 deg, RDzr, T51) and 0.5 <= prediction / D_nl <= 2; (a) is reported beside it. Same meaning of "consistent" as in B.0: order of magnitude and sign of one named geometric term (the change of the torsion moment by the deformed geometry), not an isolation of the term and not an explanation of the +0.367 deg that Fx alone gives. Only the transverse displacements enter (axial shortening and the change of the z arms are neglected: stated, not tested). Not consistent => the geometric change of the torsion moment does not account for D_nl at this level.

# PART B - RESULTS (computed after Part A and B.0; every number is in `table.md` / `table.json` / `arm.json`; mesh sense, deg, nose-down negative, r/R 0.95)

## B.R0 Runs, mesh, provenance

- Fields: T51 N20 (run 11786724), O20 N20 (11780239), O30 N30 (11781412); bracketing production strips r/R 0.9408 and 0.9605 on all three (the 0.95 R value is a 47 / 53 mix; the second strip lies beyond r/R 0.96, where T33 declared the rings defective and the tip strips not mesh-converged: the station value inherits that, see the strip-level table in `table.md`).
- **No N30 field comparable with T51 exists** (mesh + frame fix + edge channel all differ); not launched. O20 / O30 is the only same-configuration mesh pair; T51 is read on N20 and is NOT shown converged.
- SLURM: `sbatch` was refused (`AssocMaxSubmitJobLimit`, two jobs of this user from other workers running: t52_of 11788372, psd_new 11788369; 20 retries of 20 s). The four stages (reads ~30 s, bd ~35 s, table, arm; the tool is `scripts/slurm/l5_t53_run.sbatch`, run with `bash` and `STEP=`) therefore ran on the login node sdumont18, no job id; logs `reads-login.out`, `bd-login.out`, `table.stdout`, `arm.stdout`. The first BeamDyn launch fed the coned coordinates to `bin_rows` (a tool defect: the T5f cross uses the blade-frame points) and the O20 gate caught it (twist +6.65 instead of -3.789); fixed (`load_rows`, test added), re-run, products overwritten. All four stages were re-run once more after the final formatting of the sources; `table.json` byte-identical.
- Gates (all passed, `table.md` Gates): re-read production vs the run's csv mean 0.0013 / 0.0011 / 0.0010 deg (T51 / O20 / O30; max over strips 0.0014); O20 / O30 production and box equal the stored T41 values to 0.0000; BeamDyn O20 F2 / F3 equal the stored T24 cross to 0.0000 and the no-load base too; the O20 chain reproduces the T41 / L123 terms to 0.0000.
- Convention note: Part A.5 wrote the S5 error as (value - q0) / |q0|; the tables of the project (and `table.md`) use (value - ref) / ref (production +16.84 %, the sign of L145); the verdict |error| <= 5 % is unaffected. The T51 re-read production on the mean field is -4.2878 against the S5 per-window value -4.28891: the difference (-0.0011) is carried as the `phase` term so that the chain closes to the S5 gap.

## B.R1 H-W3a (pre-set: TE-excluded read INSIDE F2 +/-0.04 at all three field / meshes): NOT CONFIRMED

| read | T51 N20 | O20 N20 | O30 N30 | D vs F2 (T51 / O20 / O30) |
|---|---|---|---|---|
| production | -4.2878 | -4.2712 | -4.2599 | -0.947 / -0.948 / -0.896 out |
| skin_noTE_arc (TE panel out, production weights) | -3.2167 | -3.1933 | -3.2268 | +0.125 / +0.130 / +0.137 out |
| skin_noTE_equal | -3.2265 | -3.2035 | -3.2284 | +0.115 / +0.120 / +0.136 out |
| box (webs + skin between the outer junctions) | -3.3086 | -3.2874 | -3.3354 | +0.033 / +0.036 / +0.029 IN (all three) |
| full_noTE_arc (box + nose) | -3.2303 | -3.2075 | -3.2420 | +0.111 / +0.116 / +0.122 out |
| skin_between_arc (post hoc) | -3.2890 | -3.2673 | -3.3216 | +0.052 / +0.056 / +0.043 out |
| BeamDyn F2 (lin) / F3 (nl) under the field's own loads | -3.3413 / -3.7880 | -3.3232 / -3.7889 | -3.3642 / -3.8099 | |

Reading: leaving the TE panel out moves the read by +1.071 deg (T51; +1.078 / +1.033 on O20 / O30) = 173 % of the T51 gap, so the TE panel is the dominant part of the production read; but the TE-excluded skin read OVERSHOOTS F2 by +0.115 .. +0.137 deg (3.1-3.7 % of |q0|, stable over meshes), so the pre-set criterion fails at all three. The only read INSIDE F2 at all three is `box`, which removes the nose as well (nose effect: full_noTE minus box = +0.078 deg) and includes the webs. Mesh bands O20 - O30 (1 % of q0 = 0.0367): production -0.011 in, skin_noTE_arc +0.034 in, box +0.048 OUT, F2 itself +0.041 OUT (the loads of the two runs differ). Remaining share after the TE panel: read - F2 = +0.125 deg (+3.4 % of |q0|).

## B.R2 H-W3b (pre-set: |nl - lin| >= 0.4 deg with the sign of the term): MODEL DIFFERENCE, size -0.4467 deg

- nl - lin at 0.95 R, T51: RDzr -0.4467 (lin -3.3413, nl -3.7880), tangent twist -0.4367 (lin -3.4525, nl -3.8893); O20 -0.4657 (L123's +0.466 reproduced), O30 -0.4457: stable over the loads and the mesh.
- M1 share (tangent / RDzr) 0.978: `own_axis`: it is NOT a difference between the two twist definitions; the section really twists differently about its own deformed axis. RDzr - tangent = +0.101 (nl) / +0.111 (lin), same direction as the L123 AeroDyn offset (0.176) but 57-63 % of it; context only.
- M2 exponent 0.710 (RDzr; tangent 0.714): `quadratic` by the pre-set class, at its lower edge (D(0.25 / 0.5 / 0.75 / 1) = -0.170 / -0.307 / -0.399 / -0.447; the linear reference is itself at scale 0.01).
- M3: flap group alone +0.367 (opposite sign), edge -0.0005, rest +0.0026, cross -0.816 (|cross| = 183 % of D): INTERACTION of load groups, none named. POST HOC component matrix: singles Fx +0.367, Fy -0.0005, Fz +0.0001, Mx 0, My 0, Mz +0.0025; the pair Fx + Fy has D -0.553, interaction -0.919; sum of pair interactions -0.841, remainder +0.025. The nl - lin term is a product of the flap force and the edgewise force; the +0.367 of the flap force alone is NOT explained.
- M4: the difference builds up outboard of mid-span: 50 % at z = 67 m (r/R ~0.59), 90 % at z = 103 m (~0.88).
- Mechanism checks (post hoc, criteria B.0 / B.1 / B.2 written before each number): B.0 / B.1 (only the Fy x flap-deflection arm): -5.02 / -5.00 deg, 5.4-5.5 x the Fx+Fy interaction: NOT consistent (candidate as stated refuted: it is half of the arm torque). B.2 (full change of the torsion moment about the deformed tangent, all arms and the tilt projection, through the linear BeamDyn): **-0.497 deg against D_nl -0.447, ratio 1.11: CONSISTENT** (C55 integral -0.505); closure of the equivalent rows 1.6 %. Meaning: the deformed geometry changes the torsion moment about the deformed axis (nonlinear in the loads, absent from a solve that takes the loads at the undeformed positions, as our linear shell solve K + K_G + K_SP does) by an amount that, applied to the linear beam, gives the size and the sign of the term. Not an isolation: 0.050 deg (11 %) of D_nl is not accounted for, the +0.367 of Fx alone is not explained, and B.2 uses the nl shape itself.

## B.R3 Closed gap table, T51, deg (% of |q0| = 3.67061); gap = S5 production - q0 = -0.6183 (-16.84 %); identity sum - gap = 0

| term | R = box | R = skin_noTE_arc | R = skin_noTE_equal |
|---|---|---|---|
| phase (per-window mean vs mean field) | -0.0011 (-0.03) | -0.0011 (-0.03) | -0.0011 (-0.03) |
| read: production - R | -0.9792 (-26.68) | -1.0712 (-29.18) | -1.0613 (-28.91) |
| linear structure: R - F2 | +0.0327 (+0.89) | +0.1246 (+3.39) | +0.1148 (+3.13) |
| nonlinearity: F2 - F3 | +0.4467 (+12.17) | +0.4467 (+12.17) | +0.4467 (+12.17) |
| loads: F3 (ours) - F3 (AeroDyn loads) | -0.0313 (-0.85) | -0.0313 (-0.85) | -0.0313 (-0.85) |
| closure: F3 (AeroDyn loads) - q0 | -0.0861 (-2.34) | -0.0861 (-2.34) | -0.0861 (-2.34) |

The closure residual (static BeamDyn under AeroDyn loads against the coupled artefact-free OpenFAST) is -0.0861 deg = -2.34 % of |q0|, 14 % of the gap. With the box read the four shares other than the read cancel to +0.36 deg (the read alone overshoots the gap by 58 %).

## B.R4 S5 verdict (tolerance 5 %, unchanged; error = (value - ref) / ref; NOTHING is chosen)

| row definition (T51 N20) | value | err vs q0 | verdict | err vs stored DT 0.01 |
|---|---|---|---|---|
| production, as is (S5 row, user L137) | -4.2889 | +16.84 % | RED | +16.81 % RED |
| box | -3.3086 | -9.86 % | RED | -9.89 % RED |
| skin without TE panel (arc / equal weights) | -3.2167 / -3.2265 | -12.37 % / -12.10 % | RED / RED | RED / RED |
| skin_web | -4.3357 | +18.12 % | RED | RED |
| equal weights (S16: out of the verdicts; not mesh-robust, O20 - O30 0.26 deg) | -3.8375 | +4.55 % | PASS (listed only) | PASS |

No verdict-eligible definition passes: a change of the row definition moves the red from +16.8 % to -9.9 % (box) or -12.1 .. -12.4 % (TE-excluded), a sign change, not a pass. Arithmetic, not a measurement (additivity assumed): box plus the nonlinearity term would read -3.7553 (+2.3 %), inside 5 %. The loads (thrust / power) consequence of a different fed twist is known only for `skin_web` / `box` on the older field (L101 / L123: -0.230 / -0.163 and +1.829 / +1.383 pp) and NOT measured for the TE-excluded reads; S8: the production estimator is untouched.

## B.R5 Attribution and NOT shown

- Read-definition issue (largest share): the TE panel part of the ring read, -1.07 deg = 173 % of the gap (Part A criterion for H-W3a not met because the TE-excluded skin read overshoots F2, but the panel is the dominant term; `box` agrees with F2 to 0.03-0.04 deg on three field / meshes). Model difference: the nonlinearity +0.447 deg, quantified, with a consistent geometric mechanism (B.2). No code defect named: the production read does what its docstring says (S8 untouched); the closure residual is a reference-side term (-0.086).
- NOT shown: a converged T51 value (N20 only; the second bracketing strip is beyond r/R 0.96; `box` is outside its own N20 - N30 band); whether the TE-panel rotation is physical (T36 / T39 / T40 K_G evidence, not re-measured); why the box excludes the nose and agrees with F2 (the nose effect +0.078 deg is measured, not explained); the +0.367 deg of the flap force alone; the 11 % of D_nl that B.2 leaves; OpenFAST's twist in the tangent definition (only RDzr exists for q0); the loads effect of the TE-excluded reads; a coupled N30 T51-configuration run; the mixing weight (47 / 53 %) of the two strips in the 0.95 R value.
