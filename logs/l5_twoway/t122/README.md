# L5 T122 PRE-SET (odd/tasks/l5-two-way.md T122, L263): why the outboard twist does not converge with the mesh

Written BEFORE any mesh, solve, eigenvalue or field of this unit. Hash in `preset_sha256.txt`, time in `preset_time.txt`; the drivers refuse to run on a mismatch. Later changes go to `README_addendumN.md` with their own hash.
An ENGINEERING diagnosis (L262): what is the cause, how big, how sure. The thresholds below sort answers into words; none is a pass band.

## 1. Already seen (NOT BLIND)
* All of T119, T120, T121 (products and RESULT files).
* Found while preparing this plan, from older units (other load / mesh builds; quoted as prior evidence, not as results of this unit):
  * T36 `table.md`: K_eff, coupled-run meshes: with the strip loads put on the spar caps only, the N20 -> N30 step of the ring twist at 0.8 R falls from +0.122 to +0.023 deg, at 0.95 R from 0.014 to 0.002 deg. Area-weighted loads change little. K_eff has 1 negative pivot at N40, z 112 - 112.5 m.
  * T39 / T40: K_G is built from the CENTRIFUGAL static state only: spanwise tension plus shear in the trailing panel at z 92 - 96 m (confirmed by CalculiX); buckling factor of the TE panel mode (z 95.3 m, end of the yaml's foam core) 1.545 / 1.490 / 1.415 (N20 / N30 / N40), CalculiX 1.337 on N20; web free end (z 112 - 113 m) 1.310 / 1.227 / 0.598.
  * T119's own table says that the N20_S20 / N30_S30 difference at 0.8 R exists under K alone (0.134 deg) as much as under K_eff (0.122 deg), and that the box read differs by 0.007 deg (K).
  * `run_bem_fsi.py:193`: `bem.wall_flow_realisation` is off by default; run 11797715 prints it as False.
* Expectation, so that a surprise is visible: bending rotations of thin unsupported skin panels under the nodal aero load; local modes at the TE panel and the web end; `min_band_elements` helps little; the warning is the default path.

## 2. Common set-up
Meshes N20_S20 and N30_S30 (chordwise c / N, spanwise c / S), T119's `base` build: `min_band_elements` 2, `min_band_fraction` 1.0, web taper NOT floored, no tip cap (the coupled runs have a 1 mm web floor and a tip cap: difference declared). Load: T119's common load (`common_load`). Operators K (aero load) and K_eff = K + K_G + K_SP (aero + centrifugal). Static, linear, clamped root.
Twist = increment from eta 0.25 at 0.6 / 0.8 / 0.95 R, `ring` (production read) and `box` (`box_skin`).
The solve is one MUMPS LDL^T per operator (T36's `Solver`: it also gives the number of negative pivots) instead of T119's LU, so that several right-hand sides share a factorisation.
Control G-ctl: with `min_band_elements` 2 the ring and box strip reads must reproduce T119's stored ones to 1e-6 deg (same NaN pattern). G-BE: backward error <= 1e-12. G-conserve: strip load resultants as T119. A failure is reported and withholds the affected numbers.
Regions: per 1 m slab of the blade axis, chord frame of T36 (`section_frame`): `te` behind the trailing web, `cap` between the outer web junctions, `le` ahead, `web`, and `noweb` where the slab has no two webs.

## 3. Checks and what each outcome means

**(1) Rotations.** Nodes with a rotation dof above 0.5 rad. Normal = area-weighted mean of the attached element normals; a node whose attached normals differ by more than 30 deg is an EDGE node (split undefined, counted apart). Drilling = component along the normal, bending = the rest.
* DRILLING problem: more than half of the non-edge nodes have more than half of |theta|^2 along the normal. BENDING: more than half have it in the tangent plane.
* Coupled to the displacement: the tangent rotation implied by the translations, `grad(w) x n` of a least-squares plane fit over the node's element ring, against the nodal one: regression slope 0.8 - 1.2 and median relative mismatch below 0.3 = REAL panel slope; mismatch above 0.7 = DECOUPLED (spurious); in between = partly.
* Size: panel deflection relative to the box (rigid in-plane fit on the cap nodes of the ring) over the local thickness. Linear plate theory holds up to about 0.5 - 1 thickness (beyond it, membrane stretching carries load that a linear shell does not have): a ratio far above 1 says the local value is a linear extrapolation, whatever the mesh.
* The rotation dofs do not enter the twist read (it uses translations only); a decoupled group would therefore not explain the twist by itself.

**(2) Local instability.** Lowest 40 pairs of `K_eff x = mu K x` (SLEPc; K is positive definite), negative pivots of K and K_eff, location (region, z) of each mode, and the principal membrane prestress where the mode lives. mu is the remaining fraction of stiffness in that shape: the K response along the mode is multiplied by 1 / mu; buckling factor of the prestress about 1 / (1 - mu).
* mu <= 0: INDEFINITE (the static answer there has no physical meaning). 0 < mu < 0.2: NEAR-CRITICAL (more than x5). 0.2 - 0.5: strongly amplified (x2 - x5). Above 0.5: not an issue.
* Does it cause the twist scatter? The modes are orthogonal in both operators, so each mode's share of the solution is exact: `a = x.f / mu`. The twist is read again with the modes of mu < 0.5 removed. If the N20 / N30 difference under K_eff falls below half, the amplified modes ARE a main cause at that radius; if it changes by less than a quarter, they are NOT; in between, partly.
* If the same difference exists under K (at least half of it), pre-stress instability cannot be the primary cause at that radius, only an amplifier.

**(3) Elements across the thin panels.** Both meshes with `min_band_elements` 3 and 4 through the builder's keyword and the participant's configuration. A mesh rejected by the quality gate is reported and not solved. `min_band_fraction` stays 1.0, so only bands at least c / N wide get the floor. Realised element count across the TE panel at z 92 - 96 m reported, because the floor may not touch a wide panel.
* N20 / N30 difference at 0.8 R below half of the 2-element one: under-resolved bands are a main cause; changed by less than a quarter: not the cause; in between: partly. The change with `min_band_elements` at fixed N is reported as one more measure of the scatter.

**(4) Projector warning.** By reading code, configurations and logs only.

**(5) Control added by this plan: load on the caps only.** Same strips, same strip force and moment, minimum-norm over the cap nodes only (T36's variant `c`, rebuilt on these meshes and this load), `min_band_elements` 2, K and K_eff. It is a DIAGNOSTIC load, not a proposal. If the N20 / N30 difference at 0.8 R falls below half, the scatter needs the aerodynamic load to sit on the flexible skin panels, i.e. it is the panels' local response read as twist; if not, it is in the section rotation or the read's own node choice.

**Split of the difference.** ring = box + (ring - box): how much of the N20 / N30 difference is in each part, for all configurations.

## 4. Limits fixed now
Two sizings, one load, static, linear. No finer mesh, no nonlinear solve, no coupled run. Nothing here changes a class, band, default, estimator or `src/`.
