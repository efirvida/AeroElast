# L5 T135b (odd/tasks/l5-two-way.md T135, S27, L309, L310): PRE-SET of the fixed-field split of the box feed, N20 and N30

**FIXED-FIELD ESTIMATE.** No structural feedback: the flap / edge / axial field is the stored mean field of the T126 `cut` runs and only the twist
profile handed to AeroDyn changes. The coupled whole-span `box_skin` runs of T135 are the parent's (`$SCRATCH/l5_twoway/t135/`, not touched here).
**Status.** Written before any twin of this task exists; never edited after its hash is taken. Corrections go to a hashed addendum written before
the number they concern. No band, class, rule or tolerance is defined or widened. Nothing is committed. The choice of estimator is the user's (L281).

## 1. Question

L309: outboard of about 0.7 R the production read `flat_cut` contains a trailing-panel deflection computed in linear theory outside its validity,
while the box stays rigid. How much does D3 move if the BEM is fed the box rotation outboard only, and how much of the whole-span read term
(T132: `box_skin` instead of `flat_cut` moves D3 by +1.87 / +1.59 pp order mean; +1.852 / +1.573 pp as the direct stored twin difference
`Va` - `none`) is made outboard of 0.7 R and how much inboard.

## 2. Configuration (every number of this task)

Corrected mesher f7f18809; N20 = `cut_n20-11800099` (33091 coupling nodes), N30 = `cut_n30-11800097` (70681); mean field
`logs/l5_twoway/t128/cut_n*/long/means.npz` as stored by T130 (`logs/l5_twoway/t130/n*/field.json`, `fields.json`); snapshot 137b3dff; reference
OpenFAST BeamDyn 0R; no style-2 residual. Mesh the runs were built on: `GmshBladeMesh` chord-scaled, `chord_divisions` 20 / 30, `span_aspect` 1,
`skin_reference=mid`, `tip_cap=True`, `web_min_thickness=0.001`, no environment override (as T135's pre-set). Each mesh against its own numbers.
Two meshes are a difference, not a convergence proof.

Twins: the deck of T132's `none` twin (`tools/l5tw_t93_swap.build_deck` on the stored base field) with ONLY the elastic twist on the 50 AeroDyn
nodes replaced (`BlTwist` = reference twist + elastic twist; every other file byte-equal to the stored `none` deck: checked and listed).
D rows: AeroDyn's CHANNELS (`RtAeroFxh`, `RtAeroPwr`), last whole revolution, percent of the stored rigid twin (`$SCRATCH/l5_twoway/t80/rigid`).
**D3 in this channel is like-for-like with the nodal gap; D1 is not (L301): D1 is information only.** P3 / P1 here = the twin's channel thrust and
power in absolute value (not the nodal P rows of T128): listed with their shift, not classed.

Stored twins reused, not re-run (checked numerically before this file was written):
* all-`flat_cut` = T130's `none` (T132's {N, L, R}); its twist equals the strips' production read mapped to the AeroDyn nodes to 0.0 deg.
* all-`box_skin` = T130's `Va` (T132's {N, L}); its twist equals `tw_ad_box_skin` of `field.json` mapped to the AeroDyn nodes to < 3e-17 deg.
  D3 (N20 / N30): `none` -10.3178 / -10.2845, `Va` -8.4662 / -8.7118; D1: -3.4057 / -3.3935, -2.0094 / -2.1641.

## 3. The hybrid profiles (tool `tools/l5tw_t135b_hybrid.py`, functions `cut_weight`, `hybrid`; tests written first, seen failing: `tests_red.out`)

x = r/R = (z + 3.97) / 120.97 on the AeroDyn nodes (z = span coordinate, 0 .. 117 m). With w(x) = 1 for x <= s - 0.05, 0 for x >= s + 0.05 and
linear between (s = switch radius; w = 0.5 at s):

| twin | profile | s | blend |
|---|---|---|---|
| H06 | box + w (cut - box): `flat_cut` inboard, `box_skin` outboard | 0.60 | 0.55 - 0.65 R |
| H07 | the same | 0.70 | 0.65 - 0.75 R |
| H08 | the same | 0.80 | 0.75 - 0.85 R |
| I07 | cut + w (box - cut): `box_skin` inboard, `flat_cut` outboard (the reverse) | 0.70 | 0.65 - 0.75 R |
| H07s, I07s | H07 and I07 without blend: w = 1 for x <= 0.70, else 0 (sensitivity; run after the four above, if the queue admits a second job) | 0.70 | none |

By construction (H - cut) + (I - cut) = box - cut on every node, blended or not: the additivity check below tests the linearity of AeroDyn's
response to the twist, not the bookkeeping. The AeroDyn node spacing is 0.0197 R: five nodes lie inside a 0.10 R blend.

## 4. What is reported

Per mesh and twin: D3, D1, channel thrust and power; shift against the `flat_cut` twin (`none`); for D3 the gap to OpenFAST 0R the shift would
give if added to the accepted nodal gap (+1.636 / +1.673 pp, T128): implied gap = gap + shift. Additivity: shift(H07) + shift(I07) against the
whole-span shift `Va` - `none` of the same mesh; residual = sum - whole. The statement: "of the read term's D3 effect, X pp comes from the span
outboard of 0.7 R (X = shift of H07) and Y pp from inboard (Y = shift of I07)", with the residual beside it.

From stored products only (no job; `profiles.json`, already computed, part of this pre-set): the two reads and their difference along the span,
and the mean of (box - cut) weighted by trapezoid span weight x thrust per unit span of the rigid twin (node channel `Fxp`, last revolution,
mean of the three blades), over the AeroDyn nodes with x <= 0.7 (34 nodes) and x > 0.7 (16 nodes). Deg, MESH sense (BEM sense = -mesh sense):

| r/R | N20 `flat_cut` | N20 `box_skin` | N20 box - cut | N30 `flat_cut` | N30 `box_skin` | N30 box - cut |
|---|---|---|---|---|---|---|
| 0.1 | +0.0047 | -0.0041 | -0.0088 | +0.0047 | -0.0138 | -0.0186 |
| 0.2 | -0.0243 | +0.1874 | +0.2117 | -0.0234 | +0.1595 | +0.1830 |
| 0.3 | -0.1355 | -0.0047 | +0.1308 | -0.1342 | -0.0057 | +0.1286 |
| 0.4 | -0.1225 | -0.1315 | -0.0090 | -0.1201 | -0.1317 | -0.0116 |
| 0.5 | -0.2197 | -0.2749 | -0.0552 | -0.2178 | -0.2713 | -0.0535 |
| 0.6 | -0.3866 | -0.4817 | -0.0951 | -0.3856 | -0.4797 | -0.0940 |
| 0.7 | -0.8945 | -0.9060 | -0.0115 | -0.8811 | -0.9139 | -0.0328 |
| 0.8 | -1.9595 | -1.8429 | +0.1166 | -1.9397 | -1.8511 | +0.0886 |
| 0.9 | -3.8325 | -2.8973 | +0.9352 | -3.8269 | -2.9372 | +0.8897 |
| 0.95 | -4.2275 | -3.2279 | +0.9996 | -4.2131 | -3.2729 | +0.9403 |
| 1.0 | -3.8570 | -3.8754 | -0.0184 | -3.8340 | -3.8533 | -0.0193 |

Thrust-weighted mean of box - cut (N20 / N30): inboard of 0.7 R -0.015 / -0.018 deg, outboard +0.476 / +0.412 deg, whole span +0.230 / +0.196
deg; the span outboard of 0.7 R carries 0.498 of the rigid twin's thrust weight. Strip profiles (53 strips) interpolated at the stations; 0.6,
0.8, 0.95 R equal T132's table.

## 5. Predictions, written before any twin (file `predictions.json`, hashed with this file)

Instrument: T132's linear kernel, effect = int (a0 + a1 x) dtheta dz, fitted by `l5tw_t132_d3.fit_linear_kernel` on the stored `Va` and `Vc`
twins against `none` (two equations, two unknowns; D3: a0, a1 = +0.02133, -0.15101 (N20), +0.02402, -0.15693 (N30) pp / (deg m), equal to
T132's `predictions.json` to 0.0), applied to (profile - `flat_cut` profile) on the AeroDyn nodes.

| twin | D3 shift N20 | D3 shift N30 | implied D3 gap N20 | implied D3 gap N30 | D1 shift N20 / N30 (information, not judged) |
|---|---|---|---|---|---|
| H06 | +1.894 | +1.621 | +3.530 | +3.294 | +1.786 / +1.607 |
| **H07** | **+1.948** | **+1.683** | +3.584 | +3.356 | +1.800 / +1.626 |
| H08 | +1.884 | +1.636 | +3.520 | +3.309 | +1.751 / +1.586 |
| **I07** | **-0.097** | **-0.110** | +1.539 | +1.563 | -0.404 / -0.396 |
| H07s | +1.953 | +1.685 | +3.589 | +3.358 | +1.802 / +1.626 |
| I07s | -0.102 | -0.112 | +1.534 | +1.561 | -0.406 / -0.397 |
| whole-span box (`Va`, stored, measured) | +1.852 | +1.573 | +3.488 | +3.246 | +1.396 / +1.229 |

* **HIT / MISS**: a D3 shift within 0.2 pp of the written value, per mesh and twin (the resolution of the D rows, L185 (1); no new tolerance).
  D1 is not judged.
* **Additivity**: predicted residual shift(H07) + shift(I07) - (`Va` - `none`) = 0.00 pp on both meshes (the kernel is linear and `Va` is in its
  fit, so it cannot say otherwise); T132 measured pure interactions of whole-span twist terms <= 0.031 pp, so the expected size is a few
  hundredths. HIT within 0.2 pp; the measured residual is reported to 0.001 pp either way. The same for H07s + I07s.
* **Blend sensitivity**: H07s - H07 predicted +0.005 / +0.002 pp: the split is predicted not to depend on the blend at the resolution.
* **In words**: the whole of the read term's D3 effect is predicted to be made outboard of 0.7 R (+1.95 / +1.68 pp, slightly MORE than the
  whole-span +1.85 / +1.57), the inboard span contributing -0.10 / -0.11 pp; the implied gap with the box fed outboard only is about +3.6 /
  +3.4 pp, and with the box fed inboard only about +1.5 / +1.6 pp (unchanged at the resolution). Moving the switch from 0.6 to 0.8 R is
  predicted to change the shift by less than 0.07 pp.
* **Known weakness of the instrument, stated before the runs**: the kernel has two parameters and was fitted on two whole-span profile
  differences; it is largest at the tip, where a real blade's thrust response falls to zero (tip loss), and 0.62 / 0.60 of the node sum of |box - cut|
  lies outboard of 0.85 R. It missed the stored `twist` twin by +0.103 / +0.067 pp. Because `Va` - `none` is reproduced exactly, an over-prediction
  of H07 would appear as an equal under-prediction of I07 if the response is additive. A MISS is reported with its size; its cause is NOT SHOWN
  unless measured.

## 6. Gates and controls, before any reading

* The four gates of T130's analysis, unchanged, on every twin (`G-B4'` rebuild, `G-field` imposed twist within 0.005 deg, `lag_net`, window
  >= 700 samples), by the same functions as `l5tw_t132_d3._twin`. A twin that fails one is listed and none of its rows is read.
* Controls: the stored `none` and `Va` runs re-read by this tool return the stored D1 / D3 (difference reported); every deck file other than
  the AeroDyn blade file byte-equal to the stored `none` deck; each written profile equals `flat_cut` / `box_skin` exactly outside its blend.
* Each job checks this file's hash and T93's `RULE.md` hash and refuses to run otherwise.

## 7. Jobs and scratch

`scripts/slurm/l5_t135b_run.sbatch`, `sequana_cpu_dev`, 19 min, `--ntasks` only, one task per twin; TMPDIR under `$SCRATCH/tmp/l5_t135b/`; run
directories `$SCRATCH/l5_twoway/t135b/` (about 119 MB per twin: the `run.out`). Job 1: H06 H07 H08 I07 on both meshes (8 tasks, about 0.95 GB).
Its `run.out` files are gzipped after analysis (to re-read: gunzip) before job 2 (H07s, I07s on both meshes) is submitted, so that the task
stays under 1 GB. Checkpoint and `.outb` files are deleted by the run step. A refused submission is retried after 5 minutes, at most 8 times per
job; then the step is reported as not run.

## 8. What the result may and may not say

May: on the fixed field, how much of the D3 effect of replacing `flat_cut` by `box_skin` is made on each side of 0.7 R (and of 0.6 / 0.8 R), per
mesh, in AeroDyn's channel. Not: what a coupled run with a hybrid estimator would give (the twist changes the loads and the loads the field); that
a row nearer to OpenFAST is more correct; which estimator is production; anything about convergence from two meshes.

## 9. Disclosure on the tool

At the hash, `tools/l5tw_t135b_hybrid.py` contains the pure arithmetic, `predict` and `profiles` (its sha256 is recorded in
`tool_at_preset.txt`). The deck, run, analysis and table commands are appended AFTER the hash; the functions that define the profiles and the
predictions are not changed afterwards (a change would be an addendum).
