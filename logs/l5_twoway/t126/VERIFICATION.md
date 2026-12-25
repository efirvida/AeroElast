# L5 T126: independent verification (read-only)

Own code: `v1.py`/`v2.py` (sectional csv), `v3.py`/`v3b.py` (OpenFAST run.out), `v4.py` (nodal fields, flat cut), `v5.py` (nodal loads, root failures), logs `v*.log`, all in this folder.
No tool of the repository was used for a number. No SLURM job was submitted. Nothing in the repository was changed.
Rejected attempts: the first `v4.py` cut normal to global z (the stored mesh carries the 4 deg precone) and crashed; the run used here cuts normal to the coned span.

## Blocking findings
None.

## Findings that change wording
1. **"not measurably what the BEM does" (L279) is too strong.** The load response is small but resolved: cut against ring, same mesh, last revolution:
   | | N20 | N30 |
   |---|---|---|
   | thrust, CCBlade integral (bem_report) | -0.117 % | -0.038 % |
   | torque, CCBlade integral | -0.045 % | -0.017 % |
   | thrust, nodal (3 x Aero Thrust, rotor_performance) | -0.124 % | -0.040 % |
   | torque, nodal at X+U | -0.044 % | -0.017 % |
   | tip flap | -0.41 % (-58 mm) | -0.09 % (-13 mm) |
   Revolution-to-revolution drift is <= 1.1e-5 relative, so the N20 changes are > 100 times the drift. In pp of the rigid value (nodal thrust): -0.11 / -0.04. Correct wording: "the change of the read dominates at W2; the load response is small (<= 0.13 % in thrust and torque, 0.4 % in tip flap)".
2. **The load term mixes in the sampling offset** (-0.0008 at W2, -0.0004 at W1): fed is a revolution mean, flat cut(F) a mean of 4 snapshots. On the same 4 snapshots it is -0.0065 / -0.0012 (W2, N20 / N30) and -0.0030 / -0.0008 (W1), against the tool's -0.0073 / -0.0020 and -0.0035 / -0.0013.
3. **"recorded, none" (gates.json) is not "no failures".** `bem_root_failures.csv` holds 442 / 415 / 448 / 421 rows (ring_n20, cut_n20, ring_n30, cut_n30), 40 / 41 / 39 / 39 of them on converged iterations, the last of these at t = 0.49 s. Inside 54 - 60 s: one row, ring_n20, t = 58.95 s, iteration 2, not converged. The gate as pre-set (no CONVERGED failure in 54 - 60 s) passes. The status should read "none converged in the read window".
4. **The pre-set asks for items RESULT.md does not print**: the relative difference (100 gap / q0) and the `diag` colour of W1 / W2 (README 1). Mine: W1 -60.4 / -60.3 % (ring), -60.1 / -60.2 % (cut); W2 -21.4 / -25.9 % (ring), -23.2 / -24.0 % (cut): all far outside 5 %. The information rows D1 - D3, E1, F1, P, R are missing too (L279 says so).

## V1 CONFIRMED
Definition written from README 1: csv twist minus the twin's reference twist, over twist_mesh_to_bem = -1, mean over the last revolution, linear between strip reference radii (0.8 R = 96.776 m lies between strips 38 and 39; 0.6 R between 28 and 29). N20 and N30 twins are identical in radii and twist.
| | ring N20 | ring N30 | d | cut N20 | cut N30 | d |
|---|---|---|---|---|---|---|
| W1 mine = tool | -0.3843 | -0.3857 | 0.0014 | -0.3870 | -0.3860 | 0.0010 |
| W2 mine = tool | -2.0064 | -1.8903 | 0.1161 | -1.9603 | -1.9405 | 0.0198 |
Windows (every window, last 2 / 3 / 3.9 revolutions, each of the two previous revolutions, last window alone): W1 d 0.0010 - 0.0016; ring W2 0.1161 - 0.1164; cut W2 0.0197 - 0.0198. Instantaneous d in the last revolution: ring W2 0.115 - 0.117, cut W2 0.019 - 0.020. Reading at the deformed radii: ring W2 0.129, cut W2 0.020. **No label flips.**
The ring W2 mesh change comes from one strip: strip 39 (r 97.09 m) +0.136 deg; its neighbours 38 and 40: -0.013 and +0.0005.

## V2 CONFIRMED
* Stationary: last against previous revolution, 0.8 R twist <= 2.8e-5 deg, tip flap <= 1.6e-4 m, thrust and torque <= 1.0e-5 relative, all four runs. It is a PERIODIC state: within a revolution 0.8 R twist moves 0.23 deg and tip flap 0.26 m peak to peak; the rows are revolution means.
* sacct COMPLETED 0:0 for 11800096 - 11800099; logs "fluid exit 0, solid exit 0"; t = 60.00, 6000 windows; at most one unconverged window per run, none in the last 800.
* Case diffs hold only the chord_divisions and twist_estimator lines. Estimator line "52 of 53 strips", fallback [0], in both cut runs; none in the ring runs.
* Stronger than the log line: my flat cut of each cut run's own field equals its fed csv twist to 1.7e-5 (N20) and 8.9e-5 deg (N30) on strips 1 - 52. The cut runs did feed the flat cut.

## V3 CONFIRMED, with a definition spread
* Source: `logs/l5_twoway/t92/closing_table.json` q0.style0R = Richardson limit (`t92/reads.json`) of `$SCRATCH/l5_twoway/t92/runs/flex_dt{010,005,0025,00125}/flex/run.out`, channel B1N###_RDzr. From the raw finest run I get -0.9711 / -2.5527 / -3.8502 (0.6 / 0.8 / 0.95 R) = the stored finest values.
* Radius: z = 0.8 x 120.97 - 3.97 = 92.806 m on both sides (HubRad 3.97, TipRad 120.97). Same wind 10.59 m/s, 7.56 rpm, cone -4, tilt -6, gravity 0 on both sides.
* Node positions come from a csv of another deck (bfs16); my positions from this deck's 26 stations differ by <= 0.077 m, which moves the reference by 0.0034 / 0.0047 deg (W1 / W2). Negligible, but 70 - 90 times the stored uncertainty.
* Sign: same sense. OpenFAST -2.55 and ours -1.9 .. -2.0 are both nose-down; both raise the BEM twist.
* Definition: NOT identical. Ours: antisymmetric in-plane part of a linear-shell section fit about the straight span axis. Reference: z component of BeamDyn's finite rotation in the blade root frame, with 11.9 deg of flap rotation at 0.8 R. Same OpenFAST field, other definitions:
  | read of the same OpenFAST rotation (my node positions) | 0.6 R | 0.8 R |
  |---|---|---|
  | RDzr as in the closing table | -0.968 | -2.548 |
  | antisymmetric in-plane part (nearest to ours) | -0.965 | -2.527 |
  | in-plane x axis / y axis | -0.919 / -1.018 | -2.478 / -2.631 |
  | about the undeformed local tangent | -1.008 | -2.622 |
  Gap over these definitions, flat cut: W2 about +0.52 to +0.69, W1 about +0.53 to +0.63 deg. The sign and the finding stand; the second decimal of "+0.59 .. +0.61" is definition-dependent. AeroDyn's own Theta - BlTwist is a further 0.13 deg more nose-down than RDzr at 0.8 R (L123, older run, quoted, not recomputed).
* The reference structure matters as much: stored q0 at W2 is -2.407 (style 2), -2.514 (style 0), -2.553 (0R); with style 2 the flat-cut gap is about +0.45 deg. Always name 0R.

## V4 CONFIRMED (numbers); wording corrected, see findings 1 and 2
Import proof: `$SCRATCH/tmp/l5_t126/snap/src/aeroelast/solvers/bem/section_contour.py` (sha256 ad3455d4...). Skin found by my own topology split (33138 / 70756 elements, 33091 / 70681 nodes = the coupling mesh). ring(F) = the ring run's own csv twist at 54 / 56 / 58 / 60 s, no participant.
| | N20 | N30 |
|---|---|---|
| flat cut(F) - ring(F), W2 | +0.0526 | -0.0490 |
| the same, W1 | +0.0004 | +0.0005 |
My own cut code equals the library operator to 6e-13 deg on strips 30 - 52 (`v4.py`) and to 6e-14 deg on strips 1 - 29, which include the W1 strips 28 and 29 (`v6.py`), all four runs.

## V5 CONFIRMED
* README.md sha256 0a7e109d... = the rev 1 line; the same bytes are in commit 137b3dff (10:19:00); each job log prints that hash at its start. Rev 0 sections 1 - 7 unchanged in rev 1.
* Order: rev 1 10:04:00, reading tool 10:18:09, commit 10:19:00, production submit 10:28:47, starts 10:28:59 (N20) and 11:27:22 (N30). The tool is byte-identical to the committed one.
* Rule in code = rule in text: band 0.05 on unrounded |N30 - N20|, limits twice the upper static figure, W3 never labelled.
* What this cannot show: file and commit times are set by the user's own machine; the hash in the SLURM logs is the strongest evidence. The 0.4 s smoke run (10:19 - 10:28) preceded production, after the hash. The README discloses that the pre-fix N20 / N30 values (d 0.0015 and 0.117) were known, so the two ring "hits" carry little predictive weight; the flat-cut hit follows from T125's statics.

## V6 Limits a reader could miss
1. Two meshes: |N30 - N20| is a difference, not an error bound. Static T125 / L274 gives 0.04 deg for the flat cut at 0.8 R over more meshes; use that, not 0.020.
2. 0.8 R (z 92.81 m) is 0.7 m inside the static convergence limit of z 93.5 m (L274), and the row interpolates with strip 39, which is outside it. The cut d reaches 0.06 deg at strip 46 (r/R 0.94).
3. Strip interpolation: a cut exactly at 0.8 R gives -1.9452 / -1.9294 (d 0.016), 0.010 - 0.014 deg from the strip value. The 16.4 mm height offset moves W2 by -0.0047 / -0.0032 deg. Neither changes a label.
4. Strip 0 reads the ring in the cut runs; it does not bracket W1 or W2.
5. The mesh statement covers W1 / W2 only. D1 - D3, E1, F1, P, R have no read here. As information, tip flap changes by -0.37 % (ring) and -0.05 % (cut) from N20 to N30.
6. "Not a mesh artefact of the read" is not "not a model or geometry artefact". Ring W2 at N20 moved from -2.186 (closing table) to -2.006 with the corrected mesher and code revision; the trailing-edge rule U / X is worth 0.08 deg (L272, L274). The cause of the +0.6 deg (stiffness, linear kinematics, loads) is not addressed.
7. Each code carries its own loads: the gap is a coupled difference, not a same-load structural one.
8. RESULT.md still says "T116 is open"; L278 closed it with no effect on these meshes (quoted, not checked).

## Bottom line
(a) YES: W1 (both reads) and flat_cut W2 hold between N20 and N30 within 0.05 deg in the coupled runs (0.001 and 0.020), for any averaging window tried.
(b) YES: ring W2 does not (0.116).
(c) YES, worded as: "with the flat cut the W2 gap to OpenFAST 0R (RDzr) is +0.59 / +0.61 deg at N20 / N30, about 0.5 to 0.7 deg over reasonable twist definitions; the mesh dependence of the read (0.02 coupled, 0.04 static) is far too small to explain it". Not to be stated: that it is free of model or geometry effects, or that the BEM does not respond to the estimator.
