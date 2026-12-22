# L5 T103 (odd/tasks/l5-two-way.md T93 -> T103, S5 S12 S13): D1 = D2 as a budget in ONE definition, reasoned from the definitions first

PRE-SET, part 1 of 2. Written 2026-12-22 BEFORE any number of this task was computed, read or run: the only things read before this file are the sources named
below (OpenFAST v5.0.0 source and docs under `$SCRATCH/build/openfast-v5.0.0/`, our `src/` and `tools/`), the spec (`odd/tasks/l5-two-way.md` S5 S12 S13 and L151 L152 L168
L169 L176 L185 L196 L199 L213) and the stored products named in the task text. This file is never edited after its sha256 is taken (`preset_sha256.txt`); the predictions
(arithmetic on stored products, section 6) are written in `README_addendum1.md`, hashed before any replay, any job and any OpenFAST twin of this task.
Mesh: every shell number of this task is the N20 chord-scaled merged mesh, run 11790528, ONE mesh (AGENTS physics discipline 9); N30 (run 11791945) enters only through
stored gap values. Nothing is mesh-converged. Not independently reviewed.

Quantity: the rows D1 = D2 (flexible-minus-rigid power = torque delta, pp of the rigid value, rotor, S5 / L169 b). Gap g = ours - OpenFAST q0 style 0R:
-0.49424 pp (D1), -0.49348 pp (D2) at N20, -0.50668 / -0.50585 at N30 (`logs/l5_twoway/t95/CLOSING_TABLE.md`, `logs/l5_twoway/t93/TERMS.md` section 1).

## 1. The two definitions, symbol by symbol (every path:line opened in this session)

Frame of OpenFAST's output: the rotor-plane system `p` (x along the shaft, downwind; y tangential; z radial in the rotor plane; blade k's own azimuth removed). Torque
about the shaft = x component. Notation: `b` = precone (-4 deg), `kappa` = the node's cant (`Curve`) = the rotation of its section about the coned y axis, relative
to the coned (not pitched) root system (positive downwind; rigid tip -5.74 deg, flexible twin tip +12.42 deg, `logs/l5_twoway/t80/rebuild.json` `orientation_deg`),
`theta = b + kappa` = the angle of the node's axis from the rotor plane (positive downwind).

### 1.1 OpenFAST / AeroDyn (BEM_Mod 1, the deck of every q0 and of the T80 / T93b twins)

| step | what AeroDyn does | source |
|---|---|---|
| strip coefficients | BEM_Mod 1 (`BEMMod_2D`): `Cx = Cl cos(phi) + Cd sin(phi)`, `Cy` from `Transform_ClCd_to_CxCy`, **`Cz = 0`, `Cmx = Cmy = 0`, `Cmz = Cm`** | `BEMT.f90:1394-1404`, `BEMT_Types.f90:45-46` |
| dimensional load per unit length | `force(1) = Cx q c`, `force(2) = -Cy q c`, `force(3) = Cz q c (= 0)`; `moment(3) = Cm q c^2` (`q = 1/2 rho Vrel^2`) | `AeroDyn.f90:4097-4128` |
| frame of that load | `BladeLoad%Force = matmul(force, orientationAnnulus)` i.e. the annulus-frame vector rotated to global | `AeroDyn.f90:4130-4132` |
| the annulus frame | `Calculate_MeshOrientation_NoSweepPitchTwist`: rotation of the node section relative to the non-pitched root, Euler angles `theta(1)` (toe) and `theta(3)` (twist+pitch) **set to zero**, only `theta(2) = kappa` kept: `orientationAnnulus = Euler(0, kappa, 0) * orientation_nopitch`. Doc: "the `x_w` axis (out of plane) is normal to the deflected blade, including precurve and out-of-plane deflection; `z_w` is tangent to the deflected blade; `y_w` is orthogonal to the pitch axis, neglecting presweep and in-plane deflection" | `AeroDyn.f90:3839-3890`, `docs/source/user/aerodyn/coordsys.rst:230-285` |
| consequence | **`Np` is normal to the deformed axis in the flap plane (follows `kappa`); `Tp` is along the root-frame tangential `y` and never follows; the edge slope (toe) and the twist do not rotate the load; the pitching moment is about `z_a`, the axis rotated by `kappa` (its shaft component is `Mp sin(theta)`)** | the three rows above |
| element weights | `Lump_Line2_to_Point`: per element `F1 = (L/6)(2 f1 + f2)`, `F2 = (L/6)(f1 + 2 f2)`, `L` = `2 det_jac`, **`det_jac = 0.5 |Position(n2) - Position(n1)|` from the REFERENCE node positions** fixed at `MeshCommit` (`Position` is the reference, the displacement is separate); distributed moment lumped the same way, plus `pCrossf` terms that cancel in the sum | `ModMesh_Mapping.f90:5019-5151`, `ModMesh.f90:2220-2233` |
| transfer to the hub | `Transfer_Loads_Point_to_Point`: `M_hub = sum (p_i^def - p_hub^def) x F_i + sum M_i`, with `p^def = Position + TranslationDisp` of the source mesh: **arms are the DEFORMED node positions; weights are the REFERENCE lengths** | `ModMesh_Mapping.f90:3026-3106` (cross product at 3085-3092) |
| rotor outputs | per blade `Transfer_Line2_to_Point` to the hub point, summed over blades; `RtAeroFxh = (R_hub force)(1)`, `RtAeroMxh = (R_hub moment)(1)`, `RtAeroPwr = omega RtAeroMxh` | `AeroDyn_IO.f90:322-362` |
| node positions in a coupled run | the AD blade-motion mesh is BeamDyn's motion mapped line-to-line (`BDED -> AD`), i.e. the geometrically NONLINEAR displacement (second-order span shortening included) | `FAST_Mapping.f90:640-650` |
| the T80 / T93b twins | the same chain with the geometry imposed through the blade file: reference positions = our handed geometry (`BlSpn += axial`, `BlCrvAC += flap`, `BlSwpAC += edge`), BeamDyn stiff; so `L` and the arms are those of the handed geometry | `logs/l5_twoway/t80/README.md` 1.2, `AeroDyn.f90:1319-1337` |

Written as a formula, per blade (nodes `j`, per-length loads `f_j`, `m_j` in `p`; `F_j`, `M_j` the lumped values):
`Q_AD = sum_j [ y_j F_{z,j} - z_j F_{y,j} + M_{x,j} ]`, `T_AD = sum_j F_{x,j}`, with `F_p = (Np cos(theta), -Tp, -Np sin(theta)) L`, `M_x = Mp sin(theta)` (sign of `Mp`: AeroDyn's `Cm`,
nose-up positive; to be fixed by a gate, not assumed).

### 1.2 Ours (production, dead load direction; the replay of T65 / T68 / T80b is the same chain)

| step | what we do | source |
|---|---|---|
| strip coefficients | CCBlade `Np`, `Tp` per unit length along the blade; `Mp = q c^2 Cm` about the aerodynamic centre | `engine.py:488-496`, `engine.py:575-583` |
| length | CCBlade's own trapezoid path weights `L_k = (ds_{k-1,k} + ds_{k,k+1})/2` on `[Rhub, r_1..r_n, Rtip]`, `ds = sqrt(dprecurve^2 + dpresweep^2 + dr^2)`, hub / tip nodes carry no load, on the arrays the BEM was handed (the DEFORMED geometry); precone does not enter | `force_projection.py:484-556`, `fsi_participant.py:1856-1865`, called at `:1963` |
| strip force | `F_strip = Np L n_k + Tp L t_hat`; `n_k = cos(a_k) n0 - sin(a_k) span`, **`a_k` = the REFERENCE prebend cone angle** in production (`prebend_cone=None`), the DEFORMED one (`ccblade_prebend_cone` on the handed `r`, prebend) when `bem.deformed_load_direction: true`; `t_hat` = the rotor tangential, constant | `force_projection.py:1315-1328`, `:1431-1440`, `fsi_participant.py:1941-1953`, `:1407` |
| strip moment | `M_ac = Mp L (-sign_k) span_dir` about the **constant reference span axis** (the coned blade axis, no prebend slope, no deflection); `M_strip = M_ac - ac_offset x F_strip`, `ac_offset = centroid - ac_point` fixed at construction | `force_projection.py:1453-1460`, `:1175` |
| nodal realisation | `realise_section_load` (minimum-norm force-and-couple, Bredt-Batho flows for the span moment) puts `F_strip`, `M_strip` on the strip's REFERENCE nodes | `force_projection.py:1473`, `:1678` |
| resultant (what D1-D3 are in our table, L169 b) | `nodal_resultants(X, U, F)`: torque about the rotor axis `Q = Qt + Qr`, `Qt = sum z' F_x` (tangential force times radius), `Qr = - sum x' F_z` (radial force times tangential offset), at the SHELL positions `X + U` (linear displacement), thrust `= sum F_y`; no separate moment term (`Mp` is inside the nodal forces as a couple) | `tools/l5tw_t65_nodal.py:66-70`, `tools/l5tw_t64_ladder.py:53-61` |
| rotor | 3 x the single-blade mean over 24 azimuths (replay) or the run's last revolution; `power = omega torque` | `tools/l5tw_t65_nodal.py:73-77` |
| positions in a coupled run | the linear shell's `X + U`: first-order axial displacement (outward at the tip, +0.896 m by slab fit) and NO second-order shortening; the BEM is handed `r_def` = first-order span displacement minus the shortening (tip -0.481 m) | `fsi_participant.py:1085-1100` (`_compute_deformed_geometry`), `:1258` (`_span_shortening`), `logs/l5_twoway/t80/README.md` 1.1 |

## 2. Every place the two differ, and what the definitions alone say about each

| # | difference | ours | OpenFAST (BEM_Mod 1) | what the definitions say |
|---|---|---|---|---|
| 1 | direction of `Np` | reference prebend normal (production); deformed flap-plane normal with the key | normal to the deformed flap-plane axis (`kappa`) | the key is the same rule as AeroDyn's, to first order (`ccblade_prebend_cone` is the slope of the handed prebend / `r`; AeroDyn's `kappa` is the slope of BeamDyn's section). A projector omission by default (`force_projection.py:1319`, `fsi_participant.py:1407`), not a formulation limit of a linear shell: the BEM already returns `Np` normal to the deformed axis and the projector discards the direction |
| 2 | direction of `Tp` | rotor tangential | root-frame tangential `y` (annulus `y_a = y`) | **identical**: contribution 0. The notes of L199 / L213 ("`Tp` stays on the reference frame" as a shortfall) do not apply to BEM_Mod 1: AeroDyn does not rotate it either (`AeroDyn.f90:3880-3889`). Under BEM_Mod 2 (3D) it would differ; no deck of this task uses it |
| 3 | edge-plane slope (toe) and section twist rotating the load | no | no (`theta(1) = theta(3) = 0`) | **identical**: contribution 0. T58's decision "flap plane only" (L158 (1)) is exactly AeroDyn's BEM_Mod 1 rule |
| 4 | axis of the pitching moment | constant coned span axis (`sin(b)`) | `z_a` rotated by `kappa` (`sin(b + kappa)`) | differs. At rigid it already differs through the REFERENCE prebend slope (tip `kappa = -5.74 deg`), at flexible through the deflection slope too (+12.4 deg): the shaft component of `Mp` changes sign between the states. A projector property (the axis could follow, `force_projection.py:1453-1459`), not a formulation limit |
| 5 | the moment itself | `Mp` of CCBlade's polars (`include_pitching_moment`), as force couples on the nodes | `Cm` of AeroDyn's polars (UA_Mod 3 active), as distributed moment | same structure; magnitudes are an aerodynamic-model difference, measured only through the loads at identical geometry |
| 6 | lengths (weights) | CCBlade trapezoid path lengths of the DEFORMED handed geometry, end nodes carry no load | consistent lumping with the REFERENCE element lengths (undeformed in a coupled run, the imposed geometry in a twin) | differ in rule; the same inextensible curve gives the same sum; to be quantified by the stored path lengths (`rebuild.json` geometry) |
| 7 | arms (positions the loads are applied at) | linear shell `X + U` (no second-order shortening; AC offset fixed at reference) | BeamDyn nonlinear positions (deformed `Position + TranslationDisp`) | differs by the second-order span shortening, `Qt` through `Tp z`, and by the nodal realisation of the section; formulation property of a linear shell (the lever block of T65, +0.4025 pp dead, shortening part +0.361) |
| 8 | torque axis and extraction | rotor axis through the hub centre, thrust `F_y` | hub x axis, thrust `F_x` | same axis (gate A of T63 / T65: nodal torque = the run's csv `Aero Torque` to 8e-8); contribution 0 |
| 9 | the root axial force | `+36.42 kN` (dead; run 11786724, T57) | `-83.65 kN` (R0, T52) | **not a sign error**: the same quantity `F_root,ax = sum_k F_k . span_hat = -sum_k Np_k L_k sin(theta_k)` (positive toward the tip), with `theta_k` the direction the load is applied along. Dead: `theta` is the reference (upwind, `b + kappa_ref` < 0) so the component is positive; AeroDyn: `theta` is the deformed one (tip +8 deg) so it is negative. The T58 key moves it to `-80.38 kN` (L158 (3)). Resolved by definition 1; the numbers of section 6 reproduce it from stored profiles |

Items that are NOT differences by the definitions (the notes carried by T93 / L213 say otherwise for 2 and 3): `Tp`, toe, twist rotation of the load. Items that ARE
and are untouched by any key today: 4 (moment axis), 6 (weights, quantified only), 7 (arms).

## 3. The consistent definition (what "the same on both codes" means here) and the gap decomposition

Definition C = AeroDyn's: per-length loads `(Np, Tp, Mp)` of a code are turned into `p`-system loads by section 1.1 (normal along `kappa` of the code's axis, tangential `y`,
moment about `z_a`), lumped with `Lump_Line2_to_Point` on the node grid, moved to the hub with the deformed positions of the code's own axis (the geometry the BEM / AeroDyn
was handed), torque = x component. Applying C to OUR loads on OUR handed geometry and to AeroDyn's OWN node loads on the same grid is the comparison "the same definition on both codes".

Telescoping identity (exact, no term chosen): with `N0` = our nodal replay (dead, `X + U`, the table's definition), `C_ours` = definition C on our loads, `AD_f` = the T80 twin
(AeroDyn on our field, own channels, `-3.5811`), `q0` = the style-0R reference (`-3.8421` = `-3.5811 - 0.2610`):
`g = (run - replay of its mean field) + (N0 - C_ours) + (C_ours - AD_f) + (AD_f - q0)` = I-hand `+0.0211` + definition terms + aerodynamic residual at identical geometry + deformation seen by AeroDyn `+0.2610`.
The first and last are stored; the middle two are what this task measures. The "definition terms" are not physics terms of the difference between the codes: they are what our table's
definition adds to the same loads; by the consistent definition they are removed together, not offset against each other.

## 4. Decision rule (pre-set)

Let `g_C = C_ours(coupled-equivalent) - q0` be the gap of the row in definition C (replay field, plus the stored I-hand `+0.0211`).
- **EXPLAINED**: `|g_C| <= 0.2 pp` AND every term of the telescoping above that exceeds 0.2 pp is a measured term of one sign convention with no cancelling pair counted (a pair is two terms of opposite sign each above 0.2 pp whose sum is below 0.2 pp; if one is present the row is not EXPLAINED by it).
- **PARTLY**: `|g_C| > 0.2 pp` but the definition terms measured on the same replay close the gap of N0 to within 0.2 pp of `C_ours - q0` (i.e. the definition is accounted, the remainder is aerodynamic residual or deformation, each named with its size).
- **NOT EXPLAINED**, with the blocking item named: otherwise, or if a gate fails.
Class per difference (separately): DEFECT OF THE PROJECTOR (it could follow the deformed section and does not), FORMULATION PROPERTY OF A LINEAR SHELL (cannot be removed inside the projector), NOT A DIFFERENCE.
Resolution 0.2 pp (L185 (1)); a term below 0.2 pp is reported, never counted as carrying the gap.

## 5. Plan (what is computed, in this order; nothing else without a new pre-set)

1. `tools/l5tw_t103_def.py` (pure functions, tests first, RED reported): definition C on a node grid; AeroDyn's `p`-system load from `(Np, Tp, Mp, kappa)`; gate functions. Tests: `tools/tests/test_l5tw_t103_def.py`.
2. Predictions from stored products (section 6 of `README_addendum1.md`): ours' coupled-run strip loads of the last revolution (`bem_fsi_results/*/bem_sectional.csv`, `Mp_mean_*` of `t80b_replay.json`), the AeroDyn twin geometry / `Curve` / lengths (`rebuild.json`), the handed field (`field.json`).
3. Replay of the stored N20 mean field (`logs/l5_twoway/t64/long/means.npz`, T80b recipe, snapshot `snap60`, import proof printed, 24 azimuths): ours dead and follower nodal resultants at `X + U` (gate against `t80b.json`), the strip loads and handed geometry; the AeroDyn twin loads of `$SCRATCH/l5_twoway/t80/{flex,rigid}/run.out` (stored).
4. A job only if the pre-set needs an OpenFAST twin (decided in `README_addendum1.md`); NO coupled run is designed to be launched; the design of the one the result would need is written, not submitted.
5. `RESULT.md`, `log_entry_proposed.md`.

## 6. What this cannot show (declared before the numbers)

- Anything about N30 beyond the stored gaps; any mesh convergence.
- The shell's own nonlinear response; AeroDyn's polars / unsteady model against CCBlade's (the aerodynamic residual is a net of the whole aero difference, not split).
- Whether the real OpenFAST flexible run (q0) positions equal the twin's imposed ones: q0's deformation is the `AD_f - q0 = +0.2610` term, taken as stored.
- Any change of `src/`, defaults, bands, anchors, registry, store rows: none is made or proposed as made here; a production change is described and its blast radius named, not applied.
