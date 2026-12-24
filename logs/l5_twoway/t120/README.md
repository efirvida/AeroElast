# L5 T120 PRE-SET (odd/tasks/l5-two-way.md T120, opened L256; S5 S6): is T119's mesh spread of the ring twist read in the READ or in the section rotation?

Written 2026-12-24 BEFORE the tool, the ring extraction and any number of this unit. Hash in `preset_sha256.txt`, time in `preset_time.txt`; the tool refuses to run on a mismatch. Never edited afterwards: a change is `README_addendumN.md` with its own hash.

**NOT BLIND.** Seen: all of T119 (`RESULT.md`, its tables of the ring and box increments per mesh, its verdicts), the strip radii and ring heights of N20_S20 (ring mean z minus requested height between -0.03 and +0.23 m), the source of the production read. Not seen: any ring rotation other than at the production strips, any smoothed / windowed read, any fit residual, the stored `slab` values.

**Hypothesis H (T119 RESULT section 5):** the spread of the ring read at 0.8 R / 0.95 R between meshes comes from the read (which nodes the one ring of a strip contains on each mesh, where that ring sits, local panel deformation entering its affine fit), not from the section rotation of the structure.

**No new solve.** Fields: T119's stored `fields/<mesh>_base_<K|Keff>.npz` of the seven meshes (static, clamped root, one common load). Not stored: node lists of the rings. They are REBUILT, by the production participant on each mesh (job, T119's `cfg_with_sizing` and the production `_build_mesh` / `build_from_config`; no shell assembly, no factorisation), and exported: coordinates, span direction, the production ring label of every coupling node, the strip rings, the skin wall edges, the box nodes of every ring (the participant's own `_init_twist_estimator` run on the list of all rings).

**Boundary.** No change to `src/`, `crates/`, a band, default, anchor, registry, existing tool, test, pre-set. No estimator is proposed for production: that is the user's open decision. Every alternative read is labelled NOT THE PRODUCTION READ.

## 1. Quantity, families, band (T119's, unchanged)

Twist increment from eta 0.25 at 0.6 / 0.8 / 0.95 R by T119's `twist_summary` (linear between the two strips that bracket a radius), fed with a value per strip. Every read below supplies its value AT THE MEAN SPAN COORDINATE OF THE PRODUCTION STRIP RING and goes through the same `twist_summary`: only the read changes. Families: chordwise N15 / N20 / N30 / N40 at S30; spanwise S15 / S20 / S25 / S30 at N20. Operators K and K_eff. Band = T119's `band`: max(1 % of the finest value, 0.01 deg).

**Spread** of a read in a cell (radius, operator, family) = max - min over the LAST THREE levels, the ones T119's verdict uses. The all-four-level spread is reported beside it and does not judge (N15 / S15 may carry an honest discretisation error). A cell whose strip-ring spread is within the band has NOTHING TO EXPLAIN and gets no verdict. From T119's table that is already known to be every 0.6 R cell and the cell K / chordwise / 0.95 R; the other seven cells of 0.8 and 0.95 R are testable (K / spanwise / 0.95 R barely: 0.041 against 0.039 deg).

## 2. The measures and what each outcome means

**M1, smooth profile of the same estimator (candidate a).** The production estimator (`ring_section_rotation`, skin wall-length weights, the production bending / tangent table built on the strip rings) on EVERY ring of the mesh; then a local quadratic least-squares fit of rotation against ring mean z, tricube kernel of half-width W = 2.39 m (one strip spacing), each ring also weighted by its spacing; evaluated at the strip ring's z. Fewer than 7 rings in the window: no value. The strip value is then exactly smooth part + ring residual.
* SUPPORTS H: spread(smooth) <= band AND <= 0.5 x spread(strip).
* REFUTES H: spread(smooth) > band AND > 0.5 x spread(strip).
* otherwise UNDECIDED.
* Sensitivity W / 2 and 2 W, reported. If either gives the opposite label (SUPPORTS against REFUTES), M1 is UNDECIDED (window dependent).
* Reason: if the spread is sampling of a rough read, the smooth profiles agree and only the samples scatter; if the structure's twist differs between meshes, the smooth profiles differ too. Averaging cannot remove a difference that is smooth over 2.4 m.

**M2, roughness on one mesh (candidate b).** Per mesh the rms of the ring residuals about the smooth profile over the rings within W of each strip that enters the quantity, combined with the interpolation weights in quadrature: sigma of the quantity from picking a ring. Pooled over the last three levels (rms). Expected range of three independent draws 1.693 sigma. rho = spread(strip) / (1.693 sigma).
* 1/3 <= rho <= 3: CONSISTENT (the roughness has the size of the spread). rho > 3: TOO SMALL (the roughness cannot make the spread; blocks SUPPORTED). rho < 1/3: LARGER THAN NEEDED (does not block, does not support).
* Reported, not judged: lag-1 autocorrelation of the residuals (adjacent rings are not independent draws), and the correlation of the residual profiles between meshes at equal z (a mesh-common roughness would be a property of the structure).

**M4, a rotation that does not use rings (candidate d).** One least-squares fit over ALL skin nodes within 1.195 m of the strip ring's z (a window one strip spacing long), each in-plane displacement component on [1, s, s^2, x', y', s x', s y'], s = span coordinate minus the ring's, x', y' relative to a quadratic centroid line of the window, node weight = skin tributary length x ring spacing; rotation = half the antisymmetric part of the x', y' coefficients. The bending slope is a fitted term here (the window is long, so it is well conditioned, unlike the single ring). **W-skin** = all skin nodes; **W-box** = only the box nodes (between the outer web junctions) of the rings that have them.
* Label of M4 = the rule of M1 applied to W-skin. W-box gets its own label by the same rule; if W-skin and W-box contradict (SUPPORTS against REFUTES) M4 is UNDECIDED. A missing W-box value does not block.
* Limits stated now: W-skin does not depend on ring membership but still averages panel deformation; M1 and W-skin see the same nodes and are not independent evidence about a panel deformation that persists over the window. W-box is the one that leaves nose and trailing panels out.

**M3, attribution only (candidate c); it can neither support nor refute H.** Over the rings with z in 60 - 112 m, per mesh and operator, Spearman correlation of |ring residual of the rotation| with (i) the rms non-affine in-plane residual of the ring's fit divided by the ring's radius of gyration, minus its own local-quadratic smooth, absolute value (local panel deformation); (ii) |skin perimeter of the ring minus its smooth| (rings that miss or repeat walls); (iii) the z extent of the ring minus its smooth, absolute value (steps / helical rings). Median over the meshes with N >= 20: >= 0.5 ASSOCIATED, <= 0.2 NOT ASSOCIATED, else WEAK. Correlation is not cause; three candidates are tested, all three are reported.

## 3. Verdicts

Cell: **SUPPORTED** iff M1 SUPPORTS, M4 SUPPORTS and M2 is not TOO SMALL. **REFUTED** iff M1 REFUTES and M4 REFUTES. Otherwise **UNDECIDED**, with the measures that disagree. If a cell is REFUTED while W-box alone is within the band this is said: it would mean a persistent panel deformation in the ring read, not ring sampling.
Radius: SUPPORTED iff every testable cell (operator x family) is SUPPORTED; REFUTED iff every testable cell is REFUTED; no testable cell: NOTHING TO EXPLAIN; otherwise UNDECIDED (mixed), cells listed. 0.95 R is read between strips 46 and 47, and strip 47 sits at the webs' free end (z 112.2 m), where the section rotation itself may not be smooth on the scale of W: a failure there is reported as it falls and not re-windowed.

**Mesh convergence of the alternative reads.** T119's `verdict` (unchanged criterion) on M1, W-skin and W-box per radius, operator and family, combined as T119 (worst family), with the values per mesh; and the number of strips CONVERGED / within band. A read whose spread is small is not thereby converged, nor accurate: a windowed read can be mesh-insensitive and biased; no independent reference is used here.

**Whole profile.** Over the strips with z in 30 - 108 m, per operator and family: number of strips with spread within the band for strip ring, M1, W-skin, W-box, and the median spread. No verdict.

## 4. Gates (any failure withholds every verdict)

* G-hash: T119's field files match the sha256 stored in their json.
* G-coords: rebuilt coupling coordinates equal the stored X to 1e-6 m, one to one.
* G-rings: every production strip ring is exactly one ring of the exported full list.
* **G-repro: this unit's estimator reproduces T119's `ring_strip_deg` and `box_strip_deg` at the 53 production strips to 1e-9 deg, same NaN pattern, all 14 fields.** Nothing else is believed before it.
* G-rigid: on every mesh's real geometry, a rigid rotation (1 deg about the span plus 5 deg of flap bending, linearised) is read by the ring estimator, W-skin and W-box to 1e-6 deg at every strip with a value, z 5 - 112 m.
* G-smooth: the local quadratic reproduces a quadratic profile on the real ring positions to 1e-9 deg.

## 5. Fixed statements

SUPPORTED says that at fixed loads the mesh-to-mesh scatter is made by taking one ring; it does not say the twist gap to OpenFAST is a read error, that another estimator should be production, or that the coupled runs are converged. REFUTED says the section rotation (as far as these reads see it) moves with the mesh. No W / D row, class, band or default changes.
