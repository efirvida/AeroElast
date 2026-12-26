# L5 T132 RESULT: the attribution of row D3 on the T126 fields (2026-12-26)

Pre-set: `README.md`, sha256 `941f5b77...cfb2e0`, hashed 19:13:01 (`preset_sha256.txt`, with `predictions.json`), before the first job
(11801172, 19:14:02); not edited since (re-checked after the last job: OK; every job checks it and prints it). No addendum was needed.
Rule: `logs/l5_twoway/t93/RULE.md` UNCHANGED (sha256 `93411299...0449ae`, checked by every job and by `table`). No band, class, rule or
tolerance was defined or widened. No coupled run. Nothing committed. The declaration of a formulation limit is the user's.

**Every number**: corrected mesher f7f18809; N20 = `cut_n20-11800099` (33091 coupling nodes), N30 = `cut_n30-11800097` (70681); mean field
`logs/l5_twoway/t128/cut_n*/long/means.npz`; production read `flat_cut`; snapshot 137b3dff (import proved in every job); reference OpenFAST BeamDyn
0R. The D3 gap is NODAL (+1.6358 / +1.6732 pp); every twin value is AeroDyn's CHANNEL thrust, pp of the stored rigid twin, like-for-like with the
nodal gap for D3 (L301) and NOT for D1 (D1 is information only). Each mesh against its own gap. Two meshes are a difference, not a convergence
proof. Full tables `tables.md`; machine-readable `result.json`.

## 1. Jobs

| job | what | state | elapsed |
|---|---|---|---|
| 11801172 | M1: ten twins (`p0 pL pR pNR pLR` x two meshes) | COMPLETED 0:0 | 8 min 42 s |
| 11801187 | M4 shell read (two meshes) + M3 BeamDyn (ctl, A, Ab, B x two meshes); submitted at retry 2 (`submit_sb.log`: two refusals, `AssocMaxSubmitJobLimit`) | COMPLETED 0:0 | 9 min 25 s |
| 11801207 | M3 twin `pA` and M4 twin `pC`, two meshes | COMPLETED 0:0 | 4 min 44 s |

All `sequana_cpu_dev`, `--ntasks` only. The four gates of T130's analysis pass on all 14 twins. Control: the stored V-a run of T130 re-read by this
tool returns the stored D1 / D3 with difference 0.0 on both meshes. Scratch: 1.7 GB under `$SCRATCH/l5_twoway/t132/`; no checkpoint file exists;
group usage 1.873 T of 2 T.

## 2. M1: order dependence. PREDICTION HIT: the three D3 terms are order-independent at the resolution

Value of each term = D3(S + term) - D3(S) for the four subsets S of the other two (all values it takes over the six orders), pp.
N = nonlinearity removed (BDlin - BDnl twist), L = linear section difference (`box_skin` - BDlin), R = read (`flat_cut` - `box_skin`).
Stored members reused: {N} = V-c, {N, L} = V-a, {N, L, R} = `none`; five new twins per mesh.

| term | mesh | at 0 | with one other | with the other | with both | spread | order mean | written range of the spread |
|---|---|---|---|---|---|---|---|---|
| N | N20 | +1.884 | +1.853 (L) | +1.903 (R) | +1.874 | **0.049** | +1.878 | [0, 0.10] HIT |
| N | N30 | +1.838 | +1.810 (L) | +1.854 (R) | +1.826 | **0.044** | +1.832 | HIT |
| L | N20 | +1.986 | +1.955 (N) | +2.001 (R) | +1.973 | **0.046** | +1.979 | HIT |
| L | N30 | +1.881 | +1.853 (N) | +1.892 (R) | +1.864 | **0.040** | +1.873 | HIT |
| R | N20 | -1.888 | -1.869 (N) | -1.872 (L) | -1.852 | **0.036** | -1.870 | HIT |
| R | N30 | -1.600 | -1.585 (N) | -1.589 (L) | -1.573 | **0.027** | -1.587 | HIT |

* Every spread is <= 0.049 pp, a quarter of the 0.2 pp resolution: **the values are unique at the resolution; the order mean is the value of
  record of T132.** T130's values (N +1.858 / +1.811 with V-b, L +1.955 / +1.853, R -1.852 / -1.573) lie within 0.03 pp of the order means.
* Pure interactions (N20 / N30): N x L -0.031 / -0.029, N x R +0.019 / +0.015, L x R +0.015 / +0.011, triple +0.002 / +0.001 pp. The quadratic
  model had suggested -0.010 / -0.025, +0.009 / +0.021, +0.008 / +0.016: right order of size, N x L low by 0.02 at N20.
* Order means against the written points: N +0.008 / +0.002, L -0.041 / -0.047, R +0.010 / +0.013 pp off: HIT (0.2 pp).
* Closure outside the three terms, D3(`p0`) - q0 (our flap / edge / axial field with BeamDyn nonlinear's twist under our loads, against the
  coupled reference): **+0.123 / +0.026 pp**, within the resolution on both meshes (predicted +0.10 / +0.00: HIT).
* The flap / edge increment that V-b and V-ab carried is worth +0.016 / +0.016 (V-b - `pLR`) and +0.015 / +0.015 pp (V-ab - `pL`).
* D1 (information, AeroDyn channel, not like-for-like with the nodal D1 gap): spreads N 0.276 / 0.238, L 0.253 / 0.207, R 0.238 / 0.178 pp:
  **D1's twist terms ARE order-dependent at the resolution** (written range [0.2, 0.5]: five HIT, R at N30 a MISS by 0.022 below).

## 3. M3: the linear term against L3's torsion stiffness. PREDICTION HIT: L3's difference has the WRONG SIGN

**The L3 number.** S-7 (`tests/validation/blade/v2/test_v2_iea15mw_s7_torsion.py`, `odd/tasks/l3-v2-closure.md` L133 / L135): twist ratio shell /
beam 1.176426 against the upstream deck, 1.1825 against BeamDyn on SONATA style 0 (stiffness ratio 0.8457), gmsh chord-scaled N20, 38485 nodes,
documented red; L133 shows it is the S-1 sectional GJ deficit integrated from the root. The per-station profile behind it: GJ shell / SONATA style 0
of `logs/sonata_style0/t5/d18.json` (band 0.20 - 0.85 mean 0.938; 0.12 - 0.64 inboard of eta 0.20; 0.91 - 1.08 at 0.25 - 0.60; 0.80 - 0.93 at
0.65 - 0.85). Same blade input, same mesher family, N20 only, measured BEFORE the trailing-edge fill correction and against style 0, not 0R:
**not the same mesh configuration; everything in this section is an order-of-magnitude consistency check**, and at N30 it applies an N20 ratio.

BeamDyn standalone LINEAR, the T130 chain, each mesh's own loads, ONLY K(6,6) scaled (every other entry verified equal; the unscaled control
returns the stored profile to 0.0 deg; load identity G-A3 passes). Twist change against the stored linear profile, deg, mesh sense, N20 / N30:

| variant | 0.6 R | 0.8 R | fraction of the linear term (+0.270 / +0.277; +0.371 / +0.396) | D3 effect, pp | fraction of the D3 linear term (+1.955 / +1.853) |
|---|---|---|---|---|---|
| **A** station ratios, all stations (primary) | +0.020 / +0.020 | -0.217 / -0.221 | +0.08 / +0.07 ; -0.58 / -0.56 | **twin -0.803 / -0.822** (kernel -0.853 / -0.891) | **-0.41 / -0.44** |
| Ab the same inside 0.20 - 0.85 only | +0.019 / +0.019 | -0.211 / -0.214 | +0.07 / +0.07 ; -0.57 / -0.54 | kernel -0.994 / -1.033 | -0.51 / -0.56 |
| B uniform 0.8457 (the S-7 global number) | -0.142 / -0.143 | -0.424 / -0.430 | -0.53 / -0.51 ; -1.14 / -1.09 | kernel -2.359 / -2.437 | -1.21 / -1.32 |

* Written ranges for A: 0.6 R [-0.05, +0.05] HIT; 0.8 R [-0.32, -0.11] HIT; D3 fraction [-0.65, -0.20] HIT (both meshes). The torsion-only
  estimate (+0.014, -0.213 / -0.217) is within 0.006 deg of BeamDyn's answer: with this table a K(6,6) change acts as pure torsion.
* **The fraction of the linear term that L3's torsion-stiffness difference reproduces is 7 - 8 % at 0.6 R and NEGATIVE at 0.8 R (-0.57) and in D3
  (-0.41 / -0.44).** L3 says the shell is torsionally SOFTER than the beam table outboard and at the root; a softer section twists MORE, while the
  measured linear term says the shell (`box_skin` read) twists LESS than BeamDyn linear by 0.27 - 0.40 deg.
* **Named, not explained: "linear, not torsion stiffness" = L - (torsion part) = +2.783 / +2.694 pp of D3** (order-mean L +1.979 / +1.873 minus
  the twin's -0.803 / -0.822), i.e. +0.250 / +0.257 deg at 0.6 R and +0.588 / +0.617 deg at 0.8 R. Bend-twist coupling, shear-centre position,
  load path and the read are candidates by name only; none was measured here.

## 4. M4: the read term against the chord line. PREDICTION MISSED outboard: the production read is NOT the chord-line rotation

Chord line = the line through the two end points (principal axis of the cut; the `farthest` pair gives the same rotation to within 0.0015 deg on every strip) of the skin cut
at the strip centre, same plane and edge interpolation as `flat_cut`; rotation about the span, mesh sense. Control: this tool's own evaluation of
the flat-cut functional on the same cut and field equals the stored `flat_cut` profile to 3.0e-12 / 2.2e-12 deg (52 strips; strip 0 has no cut
and takes the stored value). Deg, N20 / N30:

| r/R | chord line | `flat_cut` | `box_skin` | chord - box | cut - box | chord - cut | mesh difference | read = chord line within it? |
|---|---|---|---|---|---|---|---|---|
| 0.6 | -0.3565 / -0.3511 | -0.3866 / -0.3856 | -0.4817 / -0.4797 | +0.125 / +0.129 | +0.095 / +0.094 | +0.030 / +0.035 | 0.005 | no / no |
| 0.8 | -0.6395 / -0.4135 | -1.9595 / -1.9397 | -1.8429 / -1.8511 | +1.203 / +1.438 | -0.117 / -0.089 | +1.320 / +1.526 | 0.226 | no / no |
| 0.95 | +0.4447 / +0.5918 | -4.2275 / -4.2131 | -3.2279 / -3.2729 | +3.673 / +3.865 | -1.000 / -0.940 | +4.672 / +4.805 | 0.147 | no / no |

* P4a (chord - box has the sign of cut - box and is larger): **HIT at 0.6 R** (ratio 1.32 / 1.37), **MISS at 0.8 and 0.95 R** (ratio -10 / -16
  and -3.7 / -4.1: the opposite sign). P4b (chord nearer to `flat_cut` at 0.8 and 0.95 R): **MISS** (it is nearer to the box, and far from both).
  P4c (not the chord line within the mesh difference at 0.95 R): HIT, but for the opposite reason to the one written.
* Along the span, chord - `flat_cut`: +0.03 to +0.2 deg from 0.13 R to 0.70 R, +0.5 at 0.76 R, **+2.9 / +3.2 at 0.82 R, +6.6 / +7.4 at 0.88 R,
  +4.0 / +4.2 at 0.94 R**. Outboard of about 0.76 R the chord line of the linear shell's deformed section rotates nose-UP relative to the section
  while the box and the flat cut rotate nose-down: one of its two points is the tip of the thin trailing panel, whose deflection in the linear
  shell is the one T123 found to be a linear extrapolation beyond the panel's buckling load (z > 95 m is r/R > 0.82).
* D3 effect of feeding the chord-line twist instead of `flat_cut`: **twin `pC` +12.17 / +13.22 pp** (kernel +13.33 / +14.95): D3 would be +1.85 /
  +2.94 pp, a flexible rotor with MORE thrust than the rigid one. The chord line of this shell field is not a usable aerodynamic twist outboard.
* **What this says of the read term.** It is NOT "the chord line of a deformable section rotates more than its box". Inboard of 0.7 R the three
  reads order as chord > `flat_cut` > box by 0.03 - 0.13 deg, consistent with the flat cut being a diluted chord line. Outboard, where the read
  term of D3 is made (cut - box -0.12 at 0.8 R, -1.0 at 0.95 R), the flat cut moves AWAY from the chord line: it reads a wall-length average of
  trailing-panel deformation that the box does not contain and that the two end points do not represent. The read term has no third read behind
  it; it stays a property of the estimator on a field whose trailing panels are outside the linear shell's validity.
* Mesh: the chord line differs by 0.226 deg at 0.8 R and 0.147 deg at 0.95 R between N20 and N30 (`flat_cut` 0.020 / 0.014): not converged.

## 5. M2: NOT RUN (decided in the pre-set, section 5, on stored evidence)

`StaticNonlinearSolver` on this blade (T123, job 11799398, N20 with floor, pre-fix mesher) took 488 - 740 s for its first load step (2.5 % of the
rated aero load) and stopped at 3.8 - 4.3 % with > 99.7 % of the residual in the trailing panel at z 95.2 m; it cannot hold the rotating prestress
constant without a `src/` change. A 19-minute job cannot reach a state comparable with BeamDyn's full-load nonlinear minus linear (+0.211 / +0.361
deg). No job was spent. The nonlinearity of D3 is BeamDyn's; on our shell it is NOT SHOWN.

## 6. The D3 budget (pp; N, L, R = order means; sum - gap = 0 to round-off)

| term | anchor | spread over orders | N20 | N30 |
|---|---|---|---|---|
| gap (nodal, ours - 0R) | T128 | - | **+1.636** | **+1.673** |
| (b) geometric nonlinearity N | BeamDyn nonlinear - linear under our loads; ours not shown (M2) | 0.049 / 0.044 | +1.878 (1.15 of the gap) | +1.832 (1.09) |
| (c) section deformability, read R | NONE: the chord line contradicts it outboard (M4) | 0.036 / 0.027 | -1.870 (-1.14) | -1.587 (-0.95) |
| linear section difference L, of which | | 0.046 / 0.040 | +1.979 (1.21) | +1.873 (1.12) |
| (a) linear torsion stiffness tied to L3 (variant A twin; order-of-magnitude check, N20 pre-fix ratio) | S-7 / S-1 GJ profile | not measured | -0.803 (-0.49) | -0.822 (-0.49) |
| (e) linear, not torsion stiffness | none | - | +2.783 (1.70) | +2.694 (1.61) |
| (d) load direction I-dir | T130 replay | - | -0.478 (-0.29) | -0.479 (-0.29) |
| (d) instrument U-inst (stored `all` twin - q0; carries the style-2 residual, L293) | T130 | - | -0.173 (-0.11) | -0.173 (-0.10) |
| (d) engine F-aero + hand-off I-hand | T130 | - | +0.002 | +0.008 |
| (e) closure D3(`p0`) - q0, less U-inst | none | - | +0.297 (0.18) | +0.199 (0.12) |

The closure as measured is +0.123 / +0.026 pp (within 0.2); its split into U-inst and a rest uses a stored term that carries the style-2
residual, so only the sum is free of it. Read: the gap is the NET of N (+1.9), L (+1.9 to +2.0), R (-1.6 to -1.9) and the load direction (-0.5).
Each of N, L, R is now a unique number (M1). L3's torsion stiffness explains none of L (it goes the other way), and R has no independent read.

## 7. RULE 5 as written, final term list (I-hand, I-dir, F-aero, F-nl = N, I-read = R, U-lin-GJ, U-lin-rest, U-clo)

| reading | N20 | N30 | against T130 addendum 2 |
|---|---|---|---|
| D (every tier-M term) | **PARTLY** (clause 3): c = F-aero + F-nl = +1.889 = 1.15 of g; abs(g - c) 0.253 > 0.2 | **PARTLY** (clause 3): c +1.848 = 1.10 of g; abs(g - c) 0.175 <= 0.2 | class unchanged |
| S (RULE 3 literally) | **no clause fits** | **no clause fits** | CHANGED from NOT DECIDABLE (4b) |

* Reading D: clause 1 fails at N20 on closeness, hidden non-F terms and pairs; at N30 on hidden non-F terms and pairs only. Six cancelling pairs
  on both meshes: (I-dir, F-nl), (I-dir, U-lin-rest), (F-nl, I-read), (F-nl, U-lin-GJ), (I-read, U-lin-rest), (U-lin-GJ, U-lin-rest).
* Reading S: every large term is a pair member; c = F-aero +0.010 / +0.016. Clauses 1, 2, 3 fail; 4a fails on "none is F"; **4b no longer
  holds: the piece it rested on (U-rest' +0.322 / +0.227) is now the closure +0.123 / +0.026, within 0.2 pp, so every piece is measured.** The
  pre-set wrote "NOT DECIDABLE or no clause fits"; it is the second. No row is FORMULATION LIMIT; cancelling pairs remain whatever the order.

## 8. Predictions

HIT: M1 D3 spreads (six of six), order means, closure; M1 D1 spreads (five of six; R at N30 0.178 against [0.2, 0.5]); M3 variant A at 0.6 R,
0.8 R and the D3 fraction, both meshes, and its sign statement; M4 P4a at 0.6 R; M4 P4c. MISS: M4 P4a at 0.8 and 0.95 R, M4 P4b, the sign of the
chord-line D3 effect (written negative, measured +12 / +13 pp). M2's prediction was not tested.

## 9. NOT SHOWN

* What the linear term IS: +2.7 pp of D3 are "linear, not torsion stiffness" by subtraction; no measurement here names the mechanism.
* That the M3 ratio holds on the corrected mesher, at N30, or against the 0R table (N20, pre-fix, style 0): order of magnitude only.
* An independent anchor for the read term; which read is the aerodynamic twist of a deformable section; the chord line on a field whose
  trailing panels are physical (nonlinear or stiffened panels).
* Geometric nonlinearity on our own shell (M2 not run); its effect in a coupled run.
* The order dependence of M3's torsion part and of anything outside N, L, R; the split of the closure free of the style-2 residual.
* Mesh convergence of any term (two meshes; R differs by 0.28 pp between them, the chord line by 0.23 deg at 0.8 R).
* The class of record under RULE 3; D1's attribution (its twist terms are order-dependent in the channel, which is not its nodal definition).
* Independent verification: none of this was reviewed by a second party.

## 10. Method notes

Tool `tools/l5tw_t132_d3.py` (imports the T130 / T93 / T80 / T84 tools, edits none); tests `tools/tests/test_l5tw_t132_d3.py`, 23 passed
(`tests_green.out`), written before the code and observed failing first (`tests_red.out`: collection error, no module). ruff check and
`ruff format --check` clean. Tool revisions: job 11801172 ran sha256 33b1420e..., jobs 11801187 / 11801207 d2c47ebd...; the final file is
48c49485... (the `table` step added, then `ruff format`); `analyze` and `table` were re-run with the final file. An early `analyze` on the
unfinished job 11801172 printed partial-window values; they were overwritten and are not used. `scripts/check.sh quick` (smoke gate, says nothing
about physics): OK (`check_quick.out`, `logs/check/quick-20261226T194126.log`).
