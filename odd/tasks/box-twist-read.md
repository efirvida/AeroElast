# box-twist-read: a section rotation for the BEM that follows the load-carrying box up to the tip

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
