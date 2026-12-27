> **STATUS UPDATE 2026-12-27 (T142; added at the top, nothing below this block was changed).**
> The line below "Independent verification: none of these numbers was verified by a second reader" (line 113 before this block) is superseded: T135b was independently verified,
> PASS (L316 of `odd/tasks/l5-two-way.md`: the 12 twins differ only in `BlTwist`; shifts and additivity reproduce; "all of the read term's D3 effect is made outboard of
> 0.7 / 0.8 R" holds as a net statement). What L316 lists as NOT SHOWN stays not shown. No number of this file moved.

# L5 T135b RESULT: the split of the box feed between the span inboard and outboard of 0.7 R (2026-12-26)

**FIXED-FIELD ESTIMATE.** Fixed-geometry OpenFAST / AeroDyn twins on the stored mean field of the T126 `cut` runs; only the twist profile handed
to AeroDyn changes. No structural feedback. The coupled whole-span `box_skin` runs (T135) are the parent's and are not read here.

Pre-set: `README.md`, sha256 `00673933...6a309c`, hashed 2026-12-26T23:13:09 (`preset_sha256.txt`, with `predictions.json`, `profiles.json`,
`tool_at_preset.txt`), before the first deck was built (23:14) and the first job submitted (11801342, 23:14:46); not edited since (re-checked after
the last job: OK; every job checks it). No addendum. No band, class, rule or tolerance defined or widened. Nothing committed.

**Every number**: corrected mesher f7f18809; N20 = `cut_n20-11800099`, N30 = `cut_n30-11800097`; mean field
`logs/l5_twoway/t128/cut_n*/long/means.npz` through the stored T130 products; snapshot 137b3dff; 0R reference twist, no style-2 residual;
reference OpenFAST BeamDyn 0R. D3 / D1 = AeroDyn's CHANNEL, pp of the stored rigid twin (thrust 2.4838 MN, power 15.8840 MW). **D3 in this
channel is like-for-like with the nodal gap; D1 is not (L301) and is information only.** Thrust / power columns are the twin's channel values
(what the twin gives for P3 / P1), not the nodal P rows of T128. Each mesh against its own numbers; two meshes are a difference, not a
convergence proof. Tables: `tables.md`; machine-readable: `result.json`, `profiles.json`, `n*/twins.json`, `n*/decks.json`.

## 1. Jobs

| job | what | state | elapsed |
|---|---|---|---|
| 11801342 | H06 H07 H08 I07, two meshes (8 tasks) | COMPLETED 0:0 | 7 min 00 s |
| 11801353 | H07s I07s (unblended step), two meshes (4 tasks) | COMPLETED 0:0 | 4 min 39 s |

`sequana_cpu_dev`, `--ntasks` only, both accepted at the first submission. The four gates of T130's analysis pass on all 12 twins. Controls: the
stored `none` and `Va` runs re-read by this tool return the stored D1 / D3 with difference 0.0 on both meshes; in every deck all files other than
the AeroDyn blade file are byte-equal to the stored `none` deck; every profile equals its two reads exactly (0.0 deg) outside the blend (5
AeroDyn nodes inside each 0.10 R blend, 0 for the step). Scratch: 462 MB under `$SCRATCH/l5_twoway/t135b/` (each `run.out` gzipped after
analysis, 125 -> 40 MB: gunzip to re-read, or `analyze --reread`); no checkpoint or `.outb` file exists; group usage 1.876 T of 2 T.

Reused, not re-run: all-`flat_cut` = T130's `none`; **all-`box_skin` = T130's `Va`, which is the {N, L} member of T132's naming** (its twist
equals the stored `box_skin` strip read mapped to the AeroDyn nodes to < 3e-17 deg).

## 2. The table (N20 / N30)

Blend: weight of the inboard read 1 below s - 0.05, 0 above s + 0.05, linear between (s = 0.60 / 0.70 / 0.80 R); `s` suffix = no blend (step at
0.70 R). Shift = twin - `flat_cut` twin. Implied gap = accepted nodal D3 gap (+1.636 / +1.673 pp, T128) + shift.

| twin (inboard read -> outboard read) | D3, pp | D3 shift | implied D3 gap to 0R | predicted shift | verdict | D1, pp | D1 shift | thrust MN (shift %) | power MW (shift %) |
|---|---|---|---|---|---|---|---|---|---|
| `none` (cut -> cut), stored | -10.3178 / -10.2845 | 0 | +1.636 / +1.673 | - | - | -3.4057 / -3.3935 | 0 | 2.2275 / 2.2284 | 15.3431 / 15.3450 |
| H06 (cut -> box at 0.6 R) | -8.4382 / -8.6817 | +1.880 / +1.603 | +3.516 / +3.276 | +1.894 / +1.621 | HIT / HIT | -2.0050 / -2.1594 | +1.401 / +1.234 | 2.2742 (+2.096) / 2.2682 (+1.787) | 15.5656 (+1.450) / 15.5410 (+1.277) |
| **H07 (cut -> box at 0.7 R)** | -8.3815 / -8.6178 | **+1.936 / +1.667** | **+3.572 / +3.340** | +1.948 / +1.683 | HIT / HIT | -1.9918 / -2.1441 | +1.414 / +1.249 | 2.2756 (+2.159) / 2.2698 (+1.858) | 15.5677 (+1.464) / 15.5435 (+1.293) |
| H08 (cut -> box at 0.8 R) | -8.4485 / -8.6653 | +1.869 / +1.619 | +3.505 / +3.292 | +1.884 / +1.636 | HIT / HIT | -2.0209 / -2.1664 | +1.385 / +1.227 | 2.2740 (+2.084) / 2.2686 (+1.805) | 15.5630 (+1.434) / 15.5399 (+1.270) |
| **I07 (box -> cut at 0.7 R)** | -10.4024 / -10.3786 | **-0.085 / -0.094** | **+1.551 / +1.579** | -0.097 / -0.110 | HIT / HIT | -3.4234 / -3.4134 | -0.018 / -0.020 | 2.2254 (-0.094) / 2.2260 (-0.105) | 15.3403 (-0.018) / 15.3419 (-0.021) |
| H07s (step) | -8.3761 / -8.6156 | +1.942 / +1.669 | +3.578 / +3.342 | +1.953 / +1.685 | HIT / HIT | -1.9903 / -2.1436 | +1.415 / +1.250 | 2.2758 (+2.165) / 2.2698 (+1.860) | 15.5679 (+1.465) / 15.5436 (+1.294) |
| I07s (step) | -10.4078 / -10.3807 | -0.090 / -0.096 | +1.546 / +1.577 | -0.102 / -0.112 | HIT / HIT | -3.4249 / -3.4139 | -0.019 / -0.020 | 2.2253 (-0.100) / 2.2260 (-0.107) | 15.3400 (-0.020) / 15.3418 (-0.021) |
| `Va` (box -> box), stored | -8.4662 / -8.7118 | +1.852 / +1.573 | +3.488 / +3.246 | - | - | -2.0094 / -2.1641 | +1.396 / +1.229 | 2.2735 (+2.065) / 2.2674 (+1.753) | 15.5649 (+1.446) / 15.5403 (+1.273) |

* **Predictions (D3 shift by T132's linear kernel): 12 of 12 HIT**, largest miss 0.018 pp (H06, N30) against the 0.2 pp resolution; the sign of
  the miss is the one the pre-set named as possible (H over-predicted, I under-predicted by the same amount), at a hundredth of a pp.
* Blend sensitivity, step minus blend at 0.7 R: +0.0054 / +0.0022 pp (H), -0.0054 / -0.0022 pp (I); kernel +0.0051 / +0.0021: HIT. The split
  does not depend on the blend at the resolution.
* Switch radius: H07 - H06 = +0.057 / +0.064 pp (box instead of cut in 0.6 - 0.7 R lowers the shift), H08 - H07 = -0.067 / -0.048 pp; all three
  within 0.07 pp of each other: **the effect is made outboard of 0.8 R** (+1.869 / +1.619 pp with the switch at 0.8 R).
* D1 (information, channel not like-for-like): the outboard feed carries the whole D1 shift too (+1.414 / +1.249 of +1.396 / +1.229); inboard
  -0.018 / -0.020. The kernel's D1 values (I07 -0.40, H07 +1.80 / +1.63) are wrong by 0.38 - 0.39 pp: T132's linear kernel does not describe
  D1 (not judged, written as information in the pre-set; consistent with T132 finding D1's twist terms order-dependent).

## 3. Additivity

| pair | row | shift(H) + shift(I) | whole-span `Va` - `none` | residual, pp |
|---|---|---|---|---|
| H07 + I07 | D3 | +1.8516 / +1.5728 | +1.8516 / +1.5727 | **-0.00002 / +0.00001** |
| H07 + I07 | D1 | +1.396 / +1.229 | +1.396 / +1.229 | -0.00003 / +0.00007 |
| H07s + I07s | D3 | +1.8516 / +1.5727 | the same | -0.00002 / -0.00001 |

Predicted 0.00 pp: HIT. Against T132's order mean of the read term (+1.870 / +1.587, the figure quoted in the task) the sum differs by -0.018 /
-0.014 pp, which is the order dependence T132 already measured (the direct stored difference `Va` - `none` is the same-base number).
**What this does and does not test.** The residual is 1e-5 pp, far below the "few hundredths" written in the pre-set, because the two profiles
change the twist on (almost) disjoint sets of nodes and AeroDyn's BEM is strip-wise: the split is exact by construction of the aerodynamic
model, not evidence that the thrust is linear in the twist. In a coupled run the spans are NOT independent (the loads change the field).

## 4. The statement (fixed field, AeroDyn channel, N20 / N30)

**Of the read term's D3 effect (+1.852 / +1.573 pp, `box_skin` instead of `flat_cut` over the whole span), +1.936 / +1.667 pp comes from the span
outboard of 0.7 R and -0.085 / -0.094 pp from inboard (residual 0.00002 pp).** Feeding the box outboard of 0.7 R only would put the D3 gap to
OpenFAST 0R at about +3.57 / +3.34 pp (from +1.636 / +1.673), slightly FARTHER than the whole-span box (+3.49 / +3.25); feeding the box inboard
only leaves it at +1.55 / +1.58 pp, unchanged at the 0.2 pp resolution. The inboard difference between the reads (box +0.13 to +0.21 deg above
cut at 0.2 - 0.3 R, -0.05 to -0.10 deg at 0.5 - 0.6 R) is worth less than 0.1 pp of D3.

## 5. The two reads along the span (stored mean fields only, no job; `profiles.json`)

Deg, MESH sense (BEM sense = -mesh sense), strip profiles (53 strips) interpolated at the stations; N20 / N30:

| r/R | `flat_cut` | `box_skin` | box - cut |
|---|---|---|---|
| 0.1 | +0.0047 / +0.0047 | -0.0041 / -0.0138 | -0.0088 / -0.0186 |
| 0.2 | -0.0243 / -0.0234 | +0.1874 / +0.1595 | +0.2117 / +0.1830 |
| 0.3 | -0.1355 / -0.1342 | -0.0047 / -0.0057 | +0.1308 / +0.1286 |
| 0.4 | -0.1225 / -0.1201 | -0.1315 / -0.1317 | -0.0090 / -0.0116 |
| 0.5 | -0.2197 / -0.2178 | -0.2749 / -0.2713 | -0.0552 / -0.0535 |
| 0.6 | -0.3866 / -0.3856 | -0.4817 / -0.4797 | -0.0951 / -0.0940 |
| 0.7 | -0.8945 / -0.8811 | -0.9060 / -0.9139 | -0.0115 / -0.0328 |
| 0.8 | -1.9595 / -1.9397 | -1.8429 / -1.8511 | +0.1166 / +0.0886 |
| 0.9 | -3.8325 / -3.8269 | -2.8973 / -2.9372 | +0.9352 / +0.8897 |
| 0.95 | -4.2275 / -4.2131 | -3.2279 / -3.2729 | +0.9996 / +0.9403 |
| 1.0 | -3.8570 / -3.8340 | -3.8754 / -3.8533 | -0.0184 / -0.0193 |

Mean of (box - cut) weighted by trapezoid span weight x thrust per unit span of the rigid twin (node channel `Fxp`, last revolution, three-blade
mean), on the 50 AeroDyn nodes: **inboard of 0.7 R (34 nodes) -0.015 / -0.018 deg; outboard (16 nodes) +0.476 / +0.412 deg**; whole span +0.230 /
+0.196 deg. The span outboard of 0.7 R carries 0.498 of that thrust weight. 0.6, 0.8 and 0.95 R equal T132's table.

## 6. NOT SHOWN

* What a COUPLED run with a hybrid estimator gives: no such estimator exists; with feedback the twist changes the loads and the loads the field.
  Whether the coupled whole-span box runs confirm the fixed-field +1.85 / +1.57 pp is the parent's T135, not read here.
* That the box rotation is the right aerodynamic twist outboard of 0.7 R, or that a gap farther from or nearer to OpenFAST is more correct; the
  read term still has no third read behind it (T132 M4).
* Any linearity of the thrust in the twist: the additivity here is strip independence (section 3).
* The nodal D1 / D2 effect: D1 is given in AeroDyn's channel only, not like-for-like with the nodal gap (L301); no implied D1 gap is formed.
* Mesh convergence: N20 and N30 differ by 0.27 pp in the outboard term (+1.936 against +1.667), the same difference as T132's read term (0.28 pp).
* The split at radii other than 0.6 / 0.7 / 0.8 R; a blend other than +-0.05 R or a step (only at 0.7 R).
* Independent verification: none of these numbers was verified by a second reader.
