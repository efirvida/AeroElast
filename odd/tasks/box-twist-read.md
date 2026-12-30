# box-twist-read: a section rotation for the BEM that follows the load-carrying box up to the tip

> Sections 1 - 6 were written before any displacement field was read with the new estimator. **The definition of section 4 failed for the part without webs**
> (criterion C4b) and was replaced after seeing the fields: sections 7 and 8 hold the result and the definition that is implemented.

Branch `fix/boxread`. Origin: `dynamic-and-nonlinear-validation.md` L73 (user decision S21: use what is physically most real or
consistent; closeness to OpenFAST is not an argument). This work adds an **opt-in** value, `bem.twist_estimator: box_cut`. The default
(`flat_cut`) and the values `ring` and `box_skin` do not change. No coupled run is launched here.

## 1. What the BEM needs

The BEM looks up polars of the **undeformed** airfoil at an angle of attack. The matching structural input is the rotation of the section
as a rigid body. A deflection of the trailing panel changes the shape of the airfoil: it belongs to the polars, not to the angle.
`flat_cut` fits the whole skin, so it books part of that deflection as rotation; outboard of 0.7 R the deflection itself comes from linear
theory far above the buckling load of the panel (L73, L309). The part of the section that carries flap bending and most of the torsion, and
that keeps its shape, is the box: two spar caps and two webs. Its rotation is the best available measure of the rigid rotation.

## 2. Facts checked on the blade (before the choice; geometry only, no displacement was read)

windIO file `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml` and the N20 shell mesh of run 11800099:

- **The caps reach the tip.** `Spar_Cap_SS` / `Spar_Cap_PS` (CarbonUD): thickness 11.7 mm at eta 0.898, 3.9 mm at 0.959, 2.2 mm at 0.980,
  1.0 mm at 1.0. In the mesh carbon elements run from z -0.02 to 117.0 m; at z 113 / 115 / 116.8 m carbon is 3.4 of 6.4, 2.0 of 5.0 and 1.1 of 4.1 mm.
- **The webs do not.** All web layers have zero thickness from eta 0.959: they end at z 112.24 m. At the root they start at z 9.5 m from one
  line (separation zero) and are 0.7 m apart from about z 11.7 m on.
- The webs are planes at -0.35 / +0.35 m from the reference axis (`plane_intersection.offset`, eta 0.1 - 0.975). The junctions in the mesh follow the explicit
  arcs: 0.30 - 0.40 m inboard, 0.346 - 0.355 m outboard of z 90 m.
- Cap half-width in the mesh: 0.45 m to z 105, 0.386 at the web end, 0.29 at 114.6, 0.39 at 116.0, 0.26 at 116.8 m. The declared `width` gives 0.21 m at 116.0 m:
  the mesher uses the explicit arcs, which are linear in the arc fraction, and between the last two stations the two do not agree.

## 3. Options for the part without webs

| option | for | against |
|---|---|---|
| (a) edges of the spar caps | the caps are the part of the box that continues: the most direct material statement | the coupling mesh holds no laminate data (sets `SECi` only), so the edges must come from the blade file; its two descriptions (`width`, arcs) differ by a factor of almost 2 at z 116 m; where webs exist the caps are 0.1 m wider than the box, so (a) either changes the definition there or switches at the web end |
| (b) chord fractions of the web junctions, held beyond the web end | geometry of the mesh alone; equal to the junctions at the web end, so continuous; shrinks with the section, so it never takes in the trailing panel | no material meaning by itself: it must be shown that the held window lies on the caps |
| (b') web planes held in metres | the literal continuation of the webs | at z > 116.7 m the section is narrower than the window and the read becomes the whole skin, trailing panel included |
| (c) last box rotation plus the section's own twist rate | no support needed | not a measurement: the rate beyond the webs must be read from some part of the section, which is the original question; if held constant it is an extrapolation over 4.8 m, where the loads still act |

**Choice: (b), checked against (a).** It is one definition along the span, needs no second data source, and its window can be compared with
the carbon elements of the mesh. If the window were not on the caps (criterion C7) the choice would be wrong and (a) would be needed.

## 4. Definition

At strip `k` the skin is cut by the plane perpendicular to the span at the strip centre (the support of `flat_cut`). Of the cut contour only the
parts between the outer web junctions are kept, on the upper and on the lower surface, each with its own junction points. The parts are **clipped**
at the junctions: a wall segment that crosses the edge is shortened, not dropped, and its new end carries the displacement interpolated on the segment.
The rotation is the antisymmetric part of the wall-length-weighted affine fit of the in-plane displacement, as in `flat_cut`.

- Why the antisymmetric part: it is the rotation of the polar decomposition for small strain. A stretch, or a shear of the box into a lozenge (equal and
  opposite rotation of caps and webs), does not enter it.
- Why a cut and not the ring nodes (`box_skin`): on a plane perpendicular to the span no bending can be read as twist, so no correction table is needed;
  clipping makes the read a continuous function of the height, where nodes entering or leaving a window make it jump.
- Window with webs: the four points where the plane crosses the junction lines of the outer webs (edges shared by a skin and a web element).
- Window without webs: the four **chord fractions** at the nearest full box section, applied to the chordwise extent of the local cut. A full box section has
  four junction points and lies outboard of the first height where the web separation reaches 0.9 of its median; this leaves out the root part where the webs
  start from one line. (Amended before any displacement field was read: the first text asked for 0.9 of the median at every height, which on a blade whose webs
  approach each other towards the tip would stop the box early; the synthetic test blade showed it. On the IEA blade, webs 0.7 m apart throughout, both give the same.
  Webs that meet in a point at their outer end are not covered.)
- Chordwise direction: `normal x span` of the participant, the normal of the web planes.
- A strip whose cut does not exist (strip 0: the plane only touches the root ring, as for `flat_cut`) reads the ring and is listed. Nothing else may fall back.

## 5. Limits, stated before measuring

1. Beyond z 112.24 m there is no closed box. The read is the common rotation of the two cap strips and the skin between them. It is the stiffest part of the section, not a box.
2. Clipping inside an element lets the panel beyond the edge act through the interpolation of that element (C3 bounds it).
3. The caps of the box can deform too. The affine fit removes stretch and shear, not a local bulge.
4. The rotation is still that of a geometrically linear shell. This read removes the panel from the twist; it does not make the twist nonlinear (L72).
5. If the panel deflection is taken out of the twist, its aerodynamic effect is left out altogether until the polars carry it.
6. Inboard of z 11.7 m the section is a thick tube (laminate about 100 mm at the root); the window there is a continuation, not a box.

## 6. Acceptance criteria (fixed before any displacement field was read with `box_cut`)

| | criterion | bound and its basis |
|---|---|---|
| C1 | a rigid motion is recovered at every strip, tip included, on a prebent, pretwisted, tapered synthetic blade and on the N20 and N30 meshes | 1e-12 rad synthetic, 1e-10 rad real (round-off; coordinates of 120 m) |
| C2 | strips that do not read the box | exactly strip 0 on N20 and N30; none at the tip |
| C3 | trailing panel rotated by phi about the aft junction line, the rest at rest | synthetic, edges on mesh lines: 1e-12 rad; real meshes, every strip: 2 % of phi (element c/20 against a window of about 0.36 c) |
| C4a | smooth imposed twist (quadratic, 5 deg at the tip): error of the read at every strip | 0.01 deg (linear interpolation between node rows of at most 0.25 m; the largest term is the taper of the last 0.6 m) |
| C4b | stored production field, height swept across the web end: change per 1 cm | 0.01 deg; no step at z 112.24 m |
| C5 | `flat_cut`, `ring`, `box_skin` | bit-identical twist of all 53 strips before and after, N20 and N30; existing tests unchanged |
| C6 | N20 against N30 on the stored fields | 0.05 deg for strips up to z 95.5 m: the band and the limit T125 established for the box on the cut with the production load (L273). Further out the difference is reported, not accepted as converged |
| C7 | share of the clipped contour that lies on carbon elements, strips beyond the webs | at least 85 % |

The difference to `flat_cut`, `box_skin` or OpenFAST is **not** a criterion.
The stored fields come from runs whose BEM was fed by `flat_cut`: reading them again is not the coupled answer, and N20 minus N30 contains the difference of
the two solutions as well as that of the reads. The same difference is given for `flat_cut`.

Question on `box_skin` at 0.2 R (+0.15 deg, L305), to be split with the same data: (i) `box_skin` minus `box_cut` isolates the ring path (tilt, node window);
(ii) `box_cut` minus `flat_cut` is the choice of the support; (iii) the two halves of the antisymmetric part (slope of the caps, relative slide of the caps) show whether the box shears.

## 7. Result of the first definition: rejected beyond the webs

Mean fields of the coupled runs `cut_n20-11800099` and `cut_n30-11800097`; elastic twist in the BEM sense, deg. Files: `logs/box_twist_read/` (`table.md`, `twist.png`,
`reads_*.json`), tool `tools/boxread_eval.py`.

| z (m) | box window cut there, N20 / N30 | slope of the caps / slide of the caps, N20 | |
|---|---|---|---|
| 109.8 | 3.05 / 3.08 | 2.51 / 3.60 | webs still there |
| 112.2 | 3.41 / 3.48 | 3.24 / 3.59 | web end |
| 114.6 | **7.59 / 7.59** | **13.0 / 2.2** | no webs |
| 116.4 | 4.24 / 4.22 | 4.6 / 3.9 | |
| 117.0 | 3.77 / 3.74 | 3.75 / 3.79 | closed by the tip cap |

- C4b fails: 0.027 deg per cm against 0.01. C7 passed (at least 88 % of the window on carbon) and was the wrong test: lying on the caps is not keeping the shape. Without webs the two caps lean by more than 10 deg
  as thin plates, while their relative slide stays near 2 deg. A rigid section would give the same value twice.
- It is not the window: cap edges (option a) give 7.81 at z 114.6 m and web planes held in metres (option b') 7.77. It is not the mesh: N20 and N30 agree to 0.05 deg.
- It is not torsion: the stored nodal loads and the GJ of the SONATA beam give a beam about 0.1 deg between z 110 m and the tip.
- The whole skin does not escape it: at z 114.6 m its slope and slide are 8.4 and -0.6 deg; `flat_cut` reads their mean, 3.9.

So **between the web end and the tip cap no local read is a section rotation** in this linear shell. Whether the real blade leans like this is not known: the plates are 4 - 6 mm thick, and linear theory is suspect for them as for the trailing panel.

## 8. Implemented definition (chosen after section 7, on the kinematics above, not on any comparison with OpenFAST)

- Up to the last box section: section 4 unchanged. The last box section is one local chord inboard of the web end (z 110.25 m): the disturbance of an end decays over about the largest
  dimension of the section (Saint-Venant). That height is 0.4 m inside the part where the web laminate tapers (from eta 0.9388, z 109.84 m); the effect is about 0.02 deg. Moving it from 109.0 to 111.5 m changes the read there from 3.04 to 3.15 deg (N20).
- From there to the tip: a straight line in the span coordinate between that section and the section closed by the tip cap, read with the held chord fractions. The cap keeps that section in shape:
  slope and slide differ there by 0.02 deg (N20 and N30), against 11 deg at z 114.6 m.
- It is still one fixed linear functional per strip, exact for a rigid motion, with no ring fallback at the tip. It needs the element set `TipCapEls` and raises without it.

Compared with option (c), last rotation plus a twist rate: the line takes the rate from two measured sections, so it returns an imposed smooth twist; a constant value would not (error up to 0.6 deg for the field of C4a).

**Limits of this definition.** (1) Strips 47 - 52 are interpolated, not measured. The line rises 0.70 deg over the last 6.8 m, where a beam would gain about 0.1 deg: the capped tip section really turns by that
amount in the linear shell, carried by the soft part without webs. A beam-like answer at the tip would be about 3.2 deg instead of 3.8; the difference is the uncertainty of the outer 6 %
of the span. (2) The rate of twist changes at z 110.25 m (0.02 to 0.10 deg/m); the value does not jump. (3) The box is not rigid either: slope and slide differ by about 1.1 deg at z 110 m, 0.28 at 100 m, 0.01 at 93 m
and 0.7 at 19 m. The read is the mean, which removes a uniform shear of the box but not a local bend of the caps. (4) The rule asks for two webs, a tip cap and webs longer than one chord.

New criterion, written with this definition and therefore **not** a pre-set one: C8, a distortion between the last box section and the tip section does not change the read (synthetic, 1e-12 rad).

## 9. Results against the criteria

| | result | |
|---|---|---|
| C1 | synthetic below 1e-12 rad; 4e-16 rad (N20), 7e-16 rad (N30), all strips | pass |
| C2 | strip 0 only, both meshes | pass |
| C3 | synthetic 0; N20 2.03 % at strip 3 (z 7.2 m), below 1.3 % elsewhere; N30 0.98 % | **N20 strip 3 misses the 2 % bound**; it lies inboard of the webs, in the thick root tube, where the read is 0.003 deg. `flat_cut` takes 18 - 25 % |
| C4a | 0.004 deg on both meshes. On the synthetic blade, whose outer part is 27 % of the span instead of 6 %, the straight line is 0.09 deg from the quadratic field; that test compares with the line | pass on the real meshes |
| C4b | 0.001 deg per cm | pass with the new definition, fail with the first |
| C5 | see section 11 | |
| C6 | N30 - N20 up to z 95.5 m: 0.023 deg (`flat_cut` 0.021) | pass |
| C6, outside its range | beyond z 95.5 m: 0.041 deg (`flat_cut` 0.060) | reported, no convergence claimed: two meshes, two coupled solutions |
| C7 | 88 % or more | pass, and shown to be the wrong test (section 7) |
| C8 | below 1e-12 rad | pass |

Twist per strip near the tip (deg, N20 / N30):

| strip | z (m) | `flat_cut` | `box_skin` | `box_cut` |
|---|---|---|---|---|
| 45 | 107.44 | 3.850 / 3.835 | 2.999 / 3.035 | 2.997 / 3.033 |
| 46 | 109.83 | 3.957 / 3.897 | 3.055 / 3.085 | 3.052 / 3.083 |
| 47 | 112.22 | 4.536 / 4.574 | 3.425 / 3.487 | 3.272 / 3.285 |
| 48 | 114.61 | 3.897 / 3.908 | 3.231 / 3.886 | 3.519 / 3.514 |
| 49 | 115.24 | 3.519 / 3.507 | 3.604 / 3.470 | 3.585 / 3.575 |
| 50 | 115.82 | 3.339 / 3.322 | 3.376 / 3.285 | 3.646 / 3.631 |
| 51 | 116.41 | 3.504 / 3.458 | 3.523 / 3.452 | 3.706 / 3.687 |
| 52 | 116.99 | 3.857 / 3.834 | 3.875 / 3.853 | 3.767 / 3.743 |

The figure shows the sawtooth of `box_skin` and the peak of `flat_cut` at the web end (4.5 deg, then 3.3); `box_cut` has neither.

## 10. The `box_skin` excess at 0.2 R (L305)

Here the mean total field is read; L305 split it by load component, which the stored fields do not allow. At 0.2 R (BEM sense) `flat_cut` +0.024 / +0.023, `box_skin` -0.187 / -0.160, `box_cut` -0.164 / -0.164 deg (N20 / N30).

- The node-ring path of `box_skin` is not the main cause: the clean cut with the same box keeps nearly all of the difference. It does add a mesh error of up to 0.04 deg (strip 8: -0.201 on N20, -0.152 on N30,
  against -0.165 / -0.166 with `box_cut`).
- The rest, about 0.19 deg, is the choice of the support. The section does not keep its shape there: at z 19 m the caps slope by -0.51 deg and slide by +0.18; the whole skin gives -0.24 and +0.26.
  The box is 0.7 m wide in a chord of 5.6 m and 2.6 m high, so its slope comes from a short piece of cap and any local bend of the caps counts fully.
- Reading: distortion of the section entering the mean, no coding defect found. **Open**: which mechanism bends the caps under the flap force, and which of the two reads is nearer to a rigid rotation inboard of 0.3 R.
  The argument for the box holds outboard of about 0.7 R in this form: the box distorts much less than the whole skin. Difference of slope and slide, box against skin (deg, N20 / N30): z 95.5 m 0.06 / 0.03 against 3.1 / 3.3;
  z 105 m 0.57 / 0.57 against 5.2 / 5.5; z 109.8 m 1.09 / 0.94 against 2.5 / 2.4. It is **not** shown inboard of 0.3 R. Half of the box difference, 0.3 deg at 105 m and 0.5 deg at 110 m, is the scale of what
  "the rotation of the box" leaves undefined there.

## 11. State of the checks

Code tested: commit 27aedbcd (`src/` and `tests/` have not changed since).

- C5: the twist of all 53 strips is bit-identical (`array_equal`) before (74897168) and after for `flat_cut`, `ring` and `box_skin`, N20 and N30.
- `tests/validation/bem/test_twist_estimator_box_cut.py`: 17 passed.
- `tests/validation/bem` and `tests/bem` without the T53 file (job 11803774): 485 passed, 4 failed, 1 xfailed. The four are in `scripts/known-red-full.txt`: three of `test_force_projection_load_frame.py`, one of `test_wall_flow_activation.py`.
- T53 `box_skin` test, box kinematics, ring estimator tests, `test_bem_fsi_deformed_geometry.py` and eight tool test files (job 11803775): 232 passed, 1 failed, 4 skipped, 2 xfailed. The failure is the registered
  `test_elastic_twist_matches_the_nodal_section_rotation`; the skips are T115 tests whose stored fields are not in this worktree.
- `scripts/check.sh quick`: 75 passed, 1 xfailed.
- Not run: the full suite; any coupled run. The note on `twist_estimator` in `AGENTS.md` does not mention `box_cut` yet (to do at the merge).

## 12. Runs needed before any decision on the default (none was launched)

1. `box_cut` on N20 and N30: the T126 cases `t126_cut_n20` / `t126_cut_n30` with the single line `twist_estimator: box_cut`, 60 s, dead load. The partners exist (T126 `flat_cut`, T135 `box_skin`), so no other run is needed for the table.
2. Launch form of `scripts/slurm/l5_t135_run.sbatch`: `--nodes=1 --ntasks=8`, `--time=10:00:00` (N20) and `14:00:00` (N30), first a smoke run (`SMOKE=true MAXT=0.4`). That script is tied to its own task: it needs a copy with the new case names,
   the estimator name, a hashed pre-set and an expected case diff.
3. Code: to keep the estimator as the only difference from the partners, a frozen snapshot of commit 137b3dff plus the `box_cut` change, with the extension md5 8d1ae33a.... **Not ready**: `git apply --check` of the change on 137b3dff
   fails in `config.py` and `fsi_participant.py` (the code around it changed since), so it needs a manual port. The alternative, HEAD for `box_cut`, needs new `flat_cut` partners from HEAD too and doubles the cost.
4. Cost, from the partners (elapsed): N20 4 h 16 min and 4 h 31 min, N30 7 h 00 min and 6 h 57 min. About 11.5 h of run time in all, 8 tasks, 1.3 GB of scratch per run.
5. Write before launching: health gates of T135, the prediction (inboard of z 110 m the read equals `box_skin` within 0.04 deg on this field except at strip 4, where the webs start, 0.10 / 0.13 deg on N20 / N30, and at strip 37 on N20, where `box_skin` reads the ring, 0.06 deg; so D1 - D3 and F1 should land near the T135 values; the tip strips differ by up to 0.4 deg but carry little load), and that a
   row nearer to OpenFAST is not a reason to choose.
6. Not answered by these runs: the nonlinear deflection of the panel and of the caps beyond the webs, and the inboard question of section 10.
