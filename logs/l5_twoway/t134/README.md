# L5 T134 PRE-SET (odd/tasks/l5-two-way.md T134, S26, L307): section kinematics against beam kinematics (U2) and the shell's direct shear centre (U1)

Written before any number of this task. Hash and time in `preset_sha256.txt`. Corrections go to hashed addenda written before the
number they concern. This task defines no band, class or tolerance and changes no row.

## 0. Configuration (the one of T133, nothing rebuilt differently)

* Meshes: corrected mesher f7f18809, N20 = `$SCRATCH/l5_twoway/t126/cut_n20-11800099`, N30 = `cut_n30-11800097`
  (GmshBladeMesh, `chord_divisions` 20 / 30, `span_aspect` 1, `skin_reference: mid`, coned -4 deg; 38485 / 83953 nodes).
  Code for every solve: snapshot `$SCRATCH/tmp/l5_t126/snap` (137b3dff), import proved in the job log.
* Shell mean field and mean loads: `logs/l5_twoway/t128/cut_n*/long/means.npz` (X, U, F on every node, rotor frame).
  Coupling (skin) node set and the load split F / E / M / A / R: `$SCRATCH/l5_twoway/t133/n*/loads.npz`.
* Connectivity for the section cuts: `results/60/fields.vtu` of each run (points matched to `means.npz` X by coordinates, 1e-6 m).
  Skin elements = elements with all corners in the coupling node set and not "web by topology" (an element with two edges shared by
  three elements is a one-element-high web). Check, hard: the skin cut at every station is ONE closed loop (every cut point shared by
  exactly two cut elements); a station that fails is reported as not read.
* BeamDyn linear, 0R blade: T133's stored runs `$SCRATCH/l5_twoway/t133/n*/bd/up4_noload` (rotating base) and `up4_total` (1 % of the
  mean load rows), `bd_driver.out` re-read; linear total = base + (loaded - base) / 0.01 on the translations `TD?r` and on the rotation
  VECTOR (Wiener-Milenkovic parameters converted to rotation vectors first). No new BeamDyn run in U2.
* Frame of every number: BLADE frame, mesh convention (`l5tw_t5d_core.to_blade_frame_*`, precone -4 about the hub): x chordwise, + toward
  the LEADING edge; y flapwise (BeamDyn x); z along the span from the root. BeamDyn components are mapped by `twist_p1.MESH_TO_BD`
  (`v_mesh = v_bd @ MESH_TO_BD`). Rotation about z, deg, mesh sense. Reference axis = BeamDyn key points (= yaml axis within 1.5 mm, L305).
* Stations: `z = (r/R) 120.97 - 3.97` m. Chord: the strips table of `loads.npz`, interpolated in r.

## 1. U2 definitions (post-processing only, done BEFORE U1)

* Section cut at a station: the plane z = const of the blade frame through the skin elements; cut point on an element edge a -> b at
  `X_a + t (X_b - X_a)` with displacement `(1 - t) U_a + t U_b` (the construction of `section_contour.flat_cut_rotation_operator`);
  weight of a cut point = half the length of each cut segment it ends (tributary skin length). The cut is ordered as a loop.
* Points: BOX CORNERS = the four cut points on junction edges (skin edges shared by three elements, i.e. skin / web junction lines),
  two per web, suction (larger y) and pressure side; with more than two webs cut, the outer two. BOX = all cut points between the outer
  junctions on either side (both caps), corners included. LE = cut point of largest chordwise coordinate along the chord direction
  (direction from the TE point to the farthest cut point); TE = cut point of smallest; TE1, TE2 = the cut points one and two cut
  segments from TE along the loop, on each side (suction, pressure), reported as the pair mean and both values in the json.
* Beam kinematics at a point P: foot of P on BeamDyn's reference axis (the point `a(s)` with `(P - a) . t = 0`, cubic spline of the 51
  output points); `u_beam(P) = u_axis(s) + theta(s) x (P - a(s))`, linear, the rotation vector as above.
* (i) `d = u_shell(P) - u_beam(P)` at the four box corners: reported as mean vector and maximum norm [mm], and as the rigid in-plane
  motion fitted to `d` on the BOX points (weighted): translation at the reference axis (dx, dy) [mm], rotation about z [deg], and the
  rotation as "mm at one chord" is not used; the equivalent rotation of a displacement `e` is `e / chord` [deg].
* (ii) DISTORTION: weighted least-squares fit of one rigid in-plane motion `(a_x, a_y, theta_z)` to the shell's own displacement on (A)
  all skin cut points, (B) the box points only; the residual vector per point is the distortion by definition (no beam in it).
  Reported per station: residual norm [mm] and `residual / chord` [deg] at the box corners (max of four), LE, TE, TE1, TE2, for fit A
  and fit B (fit B's residual at non-box points = the motion of those points relative to the rigid box), and the weighted rms over the
  support. Out-of-plane: the residual of the plane fit of `u_z` (warping) is listed beside, not interpreted.
* Dispersion of the reads: on the SAME cut, the rotation of fit A (rigid, all skin), of fit B (rigid, box), and the antisymmetric part
  of the weighted affine fit on all cut points (the `flat_cut` definition) and on the box points. Stored reads of the mean field:
  `logs/l5_twoway/t130/n*/field.json` (`ring`, `flat_cut`, `box_skin`, per strip, interpolated in r). Split, at 0.6 / 0.8 / 0.95 R:
  `box_skin - flat_cut (stored)` = `[affine box - affine all on my cut]` (same cut, two supports: nonzero only if the section distorts)
  + remainder (support of the read: node ring against flat cut, strip interpolation). Share accounted = first term / stored spread.
  Control C-U2a: my affine-all rotation on the cut against the stored `flat_cut` interpolated to the station (expected within 0.02 deg
  inboard of 0.8 R; the stored value is a strip-centre value interpolated, so this is a control of the cut, not a tolerance).
  Control C-U2b: the same tool on a synthetic field (tests): rigid motion recovered to round-off, a known distortion recovered.
  Control C-U2c: T133's static total field (`u_fields.npz`) in place of the coupled mean: (i) and (ii) change by < 0.2 mm (L305: 0.08 / 0.15 mm).

## 2. U2 predictions (source: the spread between the stored reads, table of the mean field, deg, N20 / N30)

box_skin - flat_cut: 0.2 R +0.21 / +0.18; 0.3 R +0.13; 0.4 R -0.01; 0.5 R -0.055; 0.6 R -0.095; 0.7 R -0.01 / -0.03; 0.8 R +0.12 / +0.09;
0.9 R +0.94 / +0.89; 0.95 R +1.00 / +0.94. ring - flat_cut: <= 0.002 to 0.7 R; -0.05 / +0.05 at 0.8 R; +0.013 at 0.9 / 0.95 R.
If the spread is distortion (the box rotating relative to the rest of the contour), the residual of fit A far from the centroid is
about `|spread| x 0.4 chord`: 2.5 mm at 0.6 R, 2 mm at 0.8 R, 14 mm at 0.9 and 0.95 R, 5 - 8 mm at 0.2 - 0.3 R, < 1 mm at 0.4 and 0.7 R.

* P-U2-1: fit A residual, maximum over TE / TE1 / TE2, both meshes: 0.6 R in [1.2, 5] mm; 0.8 R in [1, 4] mm; 0.95 R in [7, 27] mm.
* P-U2-2: at 0.4 and 0.7 R the same quantity is < 1.5 mm.
* P-U2-3: fit B residual at the box corners <= 1 mm at every station from 0.3 to 0.7 R (the box itself moves rigidly there).
* P-U2-4: the distortion term `affine box - affine all` on my cut has the sign of the stored spread at 0.6, 0.8, 0.95 R and accounts
  for 0.5 to 1.5 of it at 0.6 and 0.95 R; at 0.8 R (stored spread 0.1 deg, ring and cut already 0.05 deg apart) no share is predicted.
* P-U2-5: (i) at the box corners, as a fitted rotation, equals the linear twist difference of T133 with the `box_skin` read within
  0.05 deg at 0.4 - 0.8 R (+0.05, +0.13, +0.27, +0.42 / +0.44, +0.38 / +0.40 deg at 0.4 ... 0.8 R): the displacement comparison says
  the same thing as the twist read where the box is rigid.
* P-U2-6: (i) translation at the axis: flap (dy) of the size L3 knows (the shell deflects within 5 % of BeamDyn linear: |dy| < 5 % of
  the local flap deflection); no prediction for dx.

## 3. U1 definitions (short jobs)

* Operator: `K_eff = K + K_G + K_SP` at 7.56 rpm, root clamped, exactly T133's (`l5tw_t5d_cross.rotating_system`): the rotating
  prestress IS in it. Control: the parked `K` alone (same assembler, `asm._rust.assemble_k()`, same free dofs) at 0.5 and 0.8 R.
* Stations 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9 R; N20 and N30. Unit loads in the blade frame: (a) force +y (flap) of 1 N, (b) torque +z
  of 1 N m; responses are per unit load, linear.
* Introduction R (rigid-section): on the cut of section 1 at the station; cut-point forces `w_i` x (rigid pattern), i.e. the
  work-conjugate of the weighted rigid fit: for the force `f_i = w_i e_y / sum(w)` (line of action through the weighted centroid of
  the cut), for the torque `f_i = w_i e_z x (P_i - c) / sum(w_i |P_i - c|^2)` in plane; each cut-point force goes to the two end nodes
  of its edge as `(1 - t, t)`, which conserves force and moment exactly. Verified in the job: resultant force, moment about the
  reference axis, to round-off.
* Introduction S (skin, aerodynamic shape): the nodal forces the production projector applied on the strip that contains the station:
  component F (`Np`) and component M (`Mp`) of `loads.npz`, restricted to the nodes whose load belongs to that strip (membership by
  the span band between the mid-points of the strip centres; verified: band resultant against `Np L_applied` of the strips table and
  the band's M force resultant ~ 0), in-section parts, rescaled to unit flap force / unit torque about z. Its line of action
  `x_applied = M_z(about the reference axis at the station) / F_y` is reported.
* Read: rotation about z of the rigid in-plane fit, (B) box points and (A) all skin points, on the cut at the station `z_st`; and, for
  both introductions, on the cut at `z_in` = 0.25 m inboard of the innermost loaded node of the S band (a section that carries the
  whole load outboard of it). R is read at both cuts, S at both cuts.
* Shear centre: `x_sc = x_applied - theta_F / theta_T`, x from the reference axis at the read cut, + toward the leading edge (L306's
  convention): a force through `x_sc` leaves the section untwisted. `x_sc(R)`: both from R. `x_sc(S)`: `theta_F` from S's force with
  S's `x_applied`, `theta_T` from S's couple; the mixed value (S force, R torque) is listed beside.
* WHAT THE METHOD MEASURES (stated before the number): on a cantilever the twist at the read section integrates the torque over the
  whole inboard span, so `x_sc` is the compliance-weighted mean (weight 1 / GJ) of the shear-centre line inboard of the read section,
  in blade-frame x, not the local section value. Therefore the comparator is (1) the SAME procedure on BeamDyn linear (below), and (2)
  the 0R 6x6 value treated the same way: `X_sc(z) = int_0^z (x_sc / GJ_eff) dz' / int_0^z (1 / GJ_eff) dz'` with the local
  `x_sc = -y_sc(BeamDyn) = -S[5,0] / S[5,5]`, `GJ_eff = 1 / S[5,5]`, the initial twist of the section frame neglected (<= 5 deg, <= 0.004 m);
  the LOCAL 6x6 value is listed beside. Band-local values from increments between consecutive read stations (load at 0.9 R,
  `x_applied - d theta_F / d theta_T`) are a declared secondary, same three sources.
* BeamDyn control: T133's chain (0R blade, rotating 7.56 rpm, root coned, order 10, 1 % secant about the rotating base), one point
  force (BeamDyn +x = flap) and one point couple (+z) of 5000 N / 5000 N m at the first GLL node at or outboard of each station (the
  driver snaps rows to GLL nodes; a load on a node is not moved), read `RDzr` at `z_st` (cubic spline of the 51 points). Applied on the
  reference axis: `x_applied = 0`. Control error of the method := BeamDyn's value minus `X_sc(z)` of the 6x6 at the same station.

## 4. U1 reading rule and predictions

Reading rule: `x_sc(R)` against the beam's (BeamDyn control, same method) = a section-property difference (belongs to L3);
`x_sc(S) - x_sc(R)` = the effect of introducing the load on a deformable skin (a beam cannot have it); if both are within the method's
own control error of the beam's value, the direct measurement does NOT confirm the effective shift of L306, and that is the result.
Source of the predictions: L306's effective shear-centre table (shell minus BeamDyn, m, + toward the leading edge): 0.3 - 0.5 R -0.03 to
-0.12; 0.5 - 0.7 R -0.05 to -0.07; 0.7 - 0.9 R -0.05 to +0.08 (not shown there).

* P-U1-1: BeamDyn control minus `X_sc(z)` of the 6x6: |.| <= 0.02 m at every station (the 0.02 - 0.05 m L306 saw is the cumulative
  weighting, which `X_sc` now carries).
* P-U1-2: band-local (0.5 - 0.7 R), box read, read at `z_in`: `x_sc(R, shell) - x_sc(BeamDyn)` in [-0.10, -0.02] m on both meshes:
  the shift of L306 is mostly a section property.
* P-U1-3: `|x_sc(S) - x_sc(R)|` read at `z_in`, box read, <= 0.03 m at 0.4 - 0.7 R; read at `z_st` (inside the loaded band) it is larger
  than at `z_in` (local distortion under the skin load), no size predicted.
* P-U1-4: the parked `K` control moves `x_sc(R)` by <= 0.01 m at 0.5 and 0.8 R.
* P-U1-5: box read and all-skin read of `x_sc(R)` agree within 0.02 m at 0.3 - 0.7 R and not outboard of 0.8 R.
* P-U1-6: N20 against N30: `x_sc(R)` within 0.01 m at 0.3 - 0.7 R.

## 5. What the result may and may not say

MAY: where the shell section moves as a rigid body and to how many mm; how far the shell's displacements at the box are from beam
kinematics and whether that is an axis translation, a section rotation or neither; whether the shell's shear-centre line (as a
compliance-weighted mean) differs from the 0R beam's with a rigid-section load, and whether the skin introduction adds to it.
MAY NOT: say which model is right; give a local section shear centre (the method is cumulative; the band increments are the nearest
thing); say anything about the nonlinear term, the read term of D3's budget, any class or row; prove mesh convergence (two meshes);
attribute a difference to SONATA's 6x6 terms individually. Outboard of 0.7 R every statement is conditional on which support is read,
and is reported per support.
