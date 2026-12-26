# L5 T133 PRE-SET: the linear twist difference shell against BeamDyn linear, split by load component (written 2026-12-26 BEFORE any new number)

Task T133 of `odd/tasks/l5-two-way.md` (S5 S12 S24, opened in L303). This file is hashed (`preset_sha256.txt`, with the time) before the first
job is submitted. It names a mechanism for L3; it changes no row, band, class, tolerance, reference or anchor. Nothing is committed.

## 0. What I had read before writing this file (stored numbers only; no new number exists)

* L290, L301, L302, L303; `logs/l5_twoway/t132/RESULT.md`; `logs/l5_twoway/t130/README.md`; the tools named in section 2.
* Stored totals (deg, mesh sense, N20 / N30; `t130/<tag>/field.json`, `bd_R.json`): shell `box_skin` on the coupled run's mean field
  -0.4817 / -0.4797 (0.6 R), -1.8429 / -1.8511 (0.8 R), -3.2279 / -3.2729 (0.95 R); `flat_cut` -0.3866 / -0.3856, -1.9595 / -1.9397,
  -4.2275 / -4.2131; BeamDyn linear (case `t64_all_lin`, 0R blade) -0.7515 / -0.7570, -2.2139 / -2.2476, -3.5706 / -3.6061; BeamDyn rotating
  base without load (0R) -0.2074, -0.3723, -0.4545. Difference `box_skin` - BDlin: +0.270 / +0.277 (0.6 R), +0.371 / +0.397 (0.8 R),
  +0.343 / +0.333 (0.95 R).
* T53's stored BeamDyn component runs (`logs/l5_twoway/t53/bd.json`; OLD SONATA blade, field t51, pre-fix mesher, N20: NOT this configuration,
  an order-of-size source only), increments over the base, deg at 0.6 / 0.8 / 0.95 R: row column Fx (flap force put ON the reference axis)
  -0.101 / -0.797 / -1.591; Fy (edge force on the axis) +0.346 / +0.466 / +0.501; Fz, Mx, My within 0.01; Mz (every transfer moment plus the
  aerodynamic moment) -0.693 / -1.313 / -1.793.
* T112's withheld shell numbers (K only, pre-fix mesher; `logs/l5_twoway/t112/RESULT.md` section 3, superseded on the torque frame): not used.
* I had NOT computed or read: any shell static solve on a T126 mesh, any per-component twist of the shell, any BeamDyn component run on the 0R
  blade or on a T126 field, any shear-centre position from the 0R 6x6, any required shift.

## 1. Finding about the task text, stated before the work

T130's "static replay" (`tools/l5tw_t130_terms.py` `cmd_shell` -> `l5tw_t80_reverse_swap.run_replay`) is a replay of the BEM PARTICIPANT on the
mean field (loads at 24 azimuths); it solves no structure. The shell twist of T130's linear term is the `box_skin` read of the MEAN DISPLACEMENT
FIELD OF THE COUPLED RUN (`logs/l5_twoway/t128/cut_n*/long/means.npz`, `U`, four snapshots 54 - 60 s), not of a static solve. A per-component
shell response therefore needs a structural static solve that T130 did not have. T133 builds it (section 3) and gates it against the stored
mean field (G-S2). If that gate shows a residual, the residual is a number of this task and is carried as its own line, never spread.

## 2. Configuration (every number below)

* Meshes: N20 = `$SCRATCH/l5_twoway/t126/cut_n20-11800099`, N30 = `cut_n30-11800097`; corrected mesher f7f18809; code = frozen snapshot
  `$SCRATCH/tmp/l5_t126/snap` (137b3dff; import proved in every job log, exit 5 otherwise). Mean field and mean nodal loads: `means.npz` of T128
  (`X`, `U`, `F`; rotor frame of the coned mesh: x edge / tangential, y rotor axis = flap, z span before the cone; cone -4 deg about (0, 0, -3.97)).
* Structure: the mesh and the section properties are built by the SOLID side of the run's own case (`case/solid.yaml` through
  `aeroelast.solvers.fsi.runner.FSIRunner._setup_mesh` / `_build_model_config`: GmshBladeMesh, `chord_divisions` 20 / 30, `span_aspect` 1,
  `web_min_thickness` 0.001, `skin_reference: mid`, rcm renumbering, coned), `MeshAssembler` of the snapshot. Environment overrides that reach
  the mesher are printed in the job log. If that path cannot be driven without preCICE, the fall-back is T98's `build_shell_run` (test-support
  builder with the run's stored node coordinates, NO web floor) and RESULT.md says which one ran.
* Shell operator and prestress / rotation treatment: `K_eff = K + K_G + K_SP` at 7.56 rpm about y through (0, 0, -3.97), reference coordinates,
  `K_G` from the static centrifugal prestress (`tools/l5_oneway_bd_parity.rotating_keff` through `l5tw_t5d_cross.rotating_system`, the recipe of
  T98 / T112 / T125), root clamped; the centrifugal load `f_cf = omega^2 m rho_perp` at the reference position is a LOAD COMPONENT (C). No
  gravity (the case has none), no Coriolis / Euler term (zero for a steady mean in the rotating frame), no damping. Direct factorisation, once.
* BeamDyn: the standalone chain T130 used, unchanged (`l5tw_t53_bd.bd_run_full`: 0R blade
  `logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat`, rotating 7.56 rpm, root coned up 4 deg, QuasiStaticInit;
  LINEAR = load scale 0.01, response `(loaded - base) / 0.01`, `base` = the rotating state without load rows). So on BOTH sides the response is
  linear about the rotating, centrifugally stiffened state: the shell with the linearised `K_G + K_SP`, BeamDyn with its own nonlinear rotating
  base. That is the treatment T130 had; it is not made more alike here.
* Reads. Shell: per strip, `l5tw_t80_reverse_swap.fed_channels(part, u)["tw_ad"] / sense` of the snapshot participant of the run's own
  `case/fluid.yaml` with `bem.twist_estimator: box_skin` (the beam-equivalent read, the comparator) and `flat_cut` (production, beside);
  station value = linear interpolation at `r = x R` on the strips' `ref_r` (R = 120.97 m), as T130's `station_read`. BeamDyn: `RDzr` (rotation
  about the reference axis, deg) at `z = x R - 3.97` (`l5tw_t53_bd.stations`). Same sign on both sides as T130 took it (`box_skin` - BDlin).
  Profile differences are formed on BeamDyn's 51 quadrature points, the shell profile interpolated to `r = z + 3.97`.

## 3. Step 1: the load split (the definition; sums exactly to T130's total)

Total = the mean nodal force field `F` of `means.npz` (aerodynamic, on the skin coupling nodes) plus, on the shell, `f_cf`.
BeamDyn's total of T130 = the rows of `F` plus its rotating base.

1. The snapshot participant (`flat_cut`, the run's case) evaluates the mean field as T130's replay does: `part._compute_forces(up0)` at 24
   azimuths of 15 deg, dead load direction (the case's). The call of `part._projector.project(bem_result, **kwargs)` is intercepted; with the
   SAME `kwargs` (strip lengths, axes) the projector is called three more times on a copy of `bem_result` in which only `Np`, only `Tp`, only
   `Mp` is kept (the other two zero arrays). The azimuth means are `g_N`, `g_T`, `g_M` (coupling nodes, rotor frame).
   Gate G-P: per azimuth `g_N + g_T + g_M` equals the unmodified projection (relative L2 <= 1e-12; the projector must be linear in its loads).
   As applied by the projector: `Np` rides the normal of the reference (pre-bent, coned) axis, `Tp` the rotor tangent, both acting at the
   aerodynamic centre of the strip (the aerodynamic-centre arm is part of the force component); `Mp` is a pure couple about the coned span axis.
2. Remainder `r = F - (g_N + g_T + g_M)`: the coupled run's mean of four snapshots against the replay of its mean field (T130's hand-off
   I-hand, +0.02 pp of D1). It is a component of its own, never spread.
3. Each field is rotated to the BLADE frame (cone removed, `l5tw_t5d_core.to_blade_frame_vectors`, precone -4) and cut into its in-section
   part (x, y) and its span part (z):
   * **(F)** flapwise force = in-section part of `g_N` (the force normal to the rotor plane / to the reference axis; at these twists within
     a few degrees of the chord normal: it is CCBlade's `Np`, not the chord-normal force, and is named as such);
   * **(E)** edgewise force = in-section part of `g_T`;
   * **(M)** aerodynamic pitching moment as applied = in-section part of `g_M`;
   * **(A)** spanwise = the span parts of `g_N + g_T + g_M + r`;
   * **(R)** hand-off remainder = in-section part of `r`;
   * **(C)** centrifugal: `f_cf` on the shell; BeamDyn's rotating base (no rows). Gravity is absent on both sides.
   Identity G-L (tested): F + E + M + A + R = `F` of `means.npz` node by node to round-off (<= 1e-12 of the largest nodal force).
4. The SAME component is handed to BeamDyn by the EXISTING reduction, unchanged: `tools/l5_oneway_bd_parity.bin_rows(Xb, fb, kp_bd)` called
   from `l5tw_t53_bd.load_rows`. It bins the blade-frame nodes in 0.5 m slabs of z, and per slab hands BeamDyn the force resultant and the
   MOMENT OF THE NODAL FORCES ABOUT THE POINT OF BeamDyn's REFERENCE AXIS at the slab's mean z (`ref_axis_mesh(kp_bd, z)`: the key points
   `kp_xr, kp_yr, kp_zr` of the deck `IEA-15-240-RWT_BeamDyn.dat`, linear in z), mapped by `MESH_TO_BD` ((x, y, z) -> (y, -x, z)), at
   `eta` = arc-length fraction. The nodes are the REFERENCE positions (dead reduction). So the transfer moment of F and of E about BeamDyn's
   axis is inside the rows of F and of E, and the rows of M hold the applied couple only (their force columns are zero to round-off: shown).
   The reduction is linear in the nodal field, so the rows of the components sum to the rows of the total exactly (G-L2, shown).

## 4. Step 2: solves and gates (each gate is a residual that is SHOWN; none defines a class)

Shell, per mesh: one factorisation of `K_eff`; right-hand sides F, E, M, A, R, C and the total (aero + C). BeamDyn, per mesh: base (= C), the
five aerodynamic components and the total, each at load scale 0.01; four unit-torque band runs (section 6).

| gate | definition | limit (source) |
|---|---|---|
| G-0 | `aeroelast`, `_aeroelast`, the projector imported from the snapshot | exit 5 otherwise (T130) |
| G-P | projector linear: `g_N + g_T + g_M` = unmodified projection, per azimuth, relative L2 | 1e-12 (round-off) |
| G-L | nodal components sum to `F` | 1e-12 relative (round-off; tested) |
| G-L2 | BeamDyn rows of the components sum to the rows of the total; force columns of M | shown (round-off expected) |
| G-A3 | T68's load identity of the total rows | T68's own limits 1e-9 / 5e-3, unchanged |
| G-S0 | backward error of every shell solve (`l5tw_t112.backward_error`) | shown |
| G-S1 | shell superposition: read of the total solve minus the sum of the component reads, `box_skin` and `flat_cut`, every strip | shown; expected <= 1e-6 deg (the estimators are not exactly linear in `u`; the solves are) |
| G-S2 | this static total against the STORED total: my read of the stored mean `U` equals `t130/<tag>/field.json` (control, <= 1e-9 deg), and static total minus stored mean-field read, `box_skin`, at 0.6 / 0.8 / 0.95 R and max over strips | SHOWN, no limit exists. It is the first time this shell static is set against these coupled means. Carried as the line "static - coupled mean" in every table |
| G-B1 | BeamDyn control: my total run equals the stored `t64_all_lin` profile of `t130/<tag>/bd_R.json` | <= 1e-6 deg expected (same chain, same rows); shown |
| G-B2 | BeamDyn superposition: sum of the component increments + base against the total, every quadrature point | shown; BeamDyn's "linear" is a 1 % secant, so the residual measures that; expected <= 0.005 deg |
| G-T | the total difference reproduces T130's linear term: `box_skin`(stored mean field) - BDlin(total) = +0.270 / +0.277 at 0.6 R and +0.371 / +0.397 at 0.8 R | <= 1e-3 deg (RULE 4.2's shown-closure size) |

The difference of record per component is `d_c = shell_c - BeamDyn_c` (deg, `box_skin`), and
`sum_c d_c = [static total - BDlin total] = T130's linear term - (stored mean-field read - static total)`. The second bracket is G-S2's
residual; the share of a component is `d_c / sum_c d_c` and, beside it, `d_c / (T130's term)`; the two differ by G-S2's residual and both
are printed. If |G-S2| exceeds 0.03 deg at 0.6 R or 0.8 R (a tenth of the term), the shares are reported with that stated in the headline and
no component is said to "carry" more than the table shows.

## 5. Predictions (written before any number; HIT / MISS is judged on both meshes separately)

Source of the sizes: T53's stored BeamDyn components (old blade, old field: order of size), T132's M3 (K(6,6) scaled by the L3 shell / beam
ratio moved BeamDyn's twist by +0.020 at 0.6 R and -0.217 / -0.221 deg at 0.8 R under ALL loads), the stored totals of section 0.

* **P1, C (centrifugal) is not the carrier.** BeamDyn's base is -0.207 / -0.372 deg at 0.6 / 0.8 R. Prediction: the shell's twist under C is
  nose-down too and `|d_C| <= 0.10 deg` at both stations. Basis weak (no stored shell number on this mesh): if it misses, C is a carrier and
  the reading is tension-twist / prestress treatment (section 7).
* **P2, M carries a NEGATIVE or negligible part.** T132's M3 says the L3 torsion-stiffness difference alone makes the shell twist MORE under a
  torque outboard (-0.22 deg at 0.8 R for the whole torque, about 0 at 0.6 R). M is the only component that is a pure torque with no force.
  If the torsion stiffness were all that distinguishes the two models under M: `d_M` in [-0.30, +0.03] deg at 0.8 R and in [-0.06, +0.06] at
  0.6 R. For M to carry the positive term (+0.37 / +0.40 at 0.8 R) the shell would have to be torsionally STIFFER than BeamDyn's table by
  roughly `0.37 / |BeamDyn twist under M|`, the opposite of what L3 measured. Predicted share of M at 0.8 R: in [-0.8, +0.1].
* **P3, F carries the term.** With P1, P2 and E, A, R small, F must carry it: predicted share of F (of `sum_c d_c`) in [0.7, 1.9] at 0.8 R
  (point 1.3) and in [0.6, 1.6] at 0.6 R (point 1.0); `d_F` positive on both meshes at both stations. Order of size from T53: the flap force put
  on BeamDyn's axis alone gives -0.80 deg at 0.8 R, so a chordwise offset of a few per cent of that lever is enough.
* **P4, E, A, R are small**: `|d_E| <= 0.08`, `|d_A| <= 0.03`, `|d_R| <= 0.01` deg at 0.6 and 0.8 R. (E's BeamDyn twist is about +0.35 to
  +0.47 deg in T53, so a 20 % relative difference would already break P4: E is the second candidate.)
* **P5, gates**: G-P, G-L, G-B1 pass at the stated sizes; G-B2 <= 0.005 deg; G-S1 <= 1e-6 deg; G-S2: `|static - coupled mean| <= 0.02 deg`
  at 0.6 and 0.8 R, `box_skin` (basis: the mean of a steady linear system is its static response; the four-snapshot mean is not a full
  revolution mean, hence not zero).
* **P6, mesh**: no component's `d_c` differs between N20 and N30 by more than 0.03 deg at 0.6 / 0.8 R (the term itself differs by 0.007 /
  0.026). Two meshes are a difference, not a convergence proof.
* **P7, the shift (section 6)**: if F carries it, the required chordwise shift of F's line of action in 0.5 - 0.9 R is between 0.5 % and
  8 % of the local chord (0.01 - 0.25 m), toward the side that makes BeamDyn twist LESS nose-down. No prediction of which known offset it
  equals.

What each outcome would mean (names of candidates, not conclusions): carried by **F** -> bend-twist coupling of the section or the offset
between the line of action of the force and the shear centre (shell's shear centre against the one inside the 6x6, or the axis the reduction
uses); by **M** -> torsion stiffness (contradicting L3's sign) or how the couple is introduced into the skin; by **E** -> the same two
candidates in the edge direction (edge-twist coupling, flapwise offset of the shear centre); by **A** or **C** -> tension-twist / trapeze
effect or the prestress treatment (linearised `K_G` against BeamDyn's nonlinear rotating base); by **R** -> the hand-off, not the structure.

## 6. Step 4: the required shift of the carrying component's line of action

* BeamDyn's own response to a distributed torque: four runs per mesh, rows with ONLY `Mz` (BeamDyn frame, column 6), uniform 1 N m per m of
  blade-frame z over one band of `r/R`: B0 [root, 0.5), B1 [0.5, 0.7), B2 [0.7, 0.9), B3 [0.9, 1]; applied at 30 N m / m (the size of the 1 %
  aerodynamic moment), response divided by the amplitude: `G_b(z)` [deg per (N m / m)].
* Required torque per unit span per band: `t_b` minimising `sum_j (sum_b t_b G_b(z_j) + d_c(z_j))^2` over BeamDyn's quadrature points
  (the torque that, ADDED to BeamDyn's loads, makes its twist equal the shell's under that component: BeamDyn_c + sum t_b G_b = shell_c means
  `sum t_b G_b = d_c`; the tool solves `G t = d_c` by least squares and reports the fit residual per station). B0 and B3 are solved with the
  two requested bands so that the inboard and tip parts of the difference are not pushed into B1 / B2; only B1 and B2 are reported as results.
* Shift = required torque per unit span / force per unit span (the task's formula): `s_b = t_b / p_b`, `p_b` = the component's force rows
  summed over the band / band length (BeamDyn frame). For a flap force `Fx_bd` the moment about z of a force displaced by `dy_bd` is
  `-dy_bd Fx_bd`, so `dy_bd = -t_b / p_b`; in the mesh frame `dx_mesh = -dy_bd` (edge axis, about the chord direction outboard). Reported in
  metres, in % of the local chord (strip chord of `means.npz`), and as "toward LE" / "toward TE" (the trailing edge is the end of the skin
  section farther from the reference axis; printed by the job). For an edge force the shift is flapwise and is reported as such.
* Compared with (all stated in the BeamDyn frame at the station, then in the mesh frame):
  (i) the shear centre inside the 0R 6x6: with `S = K^-1` of a station, `x_sc = -S[5,1] / S[5,5]`, `y_sc = S[5,0] / S[5,5]` (0-based; the
  point where a transverse force produces no twist rate), measured FROM THE 6x6's REFERENCE POINT, which is BeamDyn's reference axis (the key
  points) in the section frame of the blade file; whether that frame carries the structural twist is read from the deck (`initial_twist`
  column) and stated; (ii) the tension centre from the same `S` (information); (iii) the axis the nodal-load reduction uses (BeamDyn's key
  points, section 3.4) against the shell's own reference axis (windIO reference axis of the yaml, about which the mesh is built): the offset
  between the two lines per band; (iv) the aerodynamic-centre arm the projector applies.
* If the required shift has the size of one of those offsets (within a factor 1.5 and the same sign) it is NAMED; it is called the cause only
  if a BeamDyn run with that offset changed reproduces `d_c` (one short job; run only if it is one). Otherwise: "required shift, no match".

## 7. What the result may and may not say

MAY: which load component carries the linear twist difference, with its share, on each mesh; the size of the line-of-action shift that
would null it in BeamDyn linear; whether that size matches a known offset. MAY NOT: change D3, W1, W2 or any class; call the mechanism
"shown" from a share alone; say anything about the read term, the nonlinearity or mesh convergence; transfer a number of one mesh to the
other. A component split is a property of the SPLIT (section 3): the projector's `Np` / `Tp` / `Mp`, not the chord-normal force.

## 8. Jobs and scratch

`scripts/slurm/l5_t133_run.sbatch`, `sequana_cpu_dev`, `--ntasks` only, 19 min, TMPDIR `$SCRATCH/tmp/l5_t133/job-<id>`. `STEPS=shell`
(one job per mesh: participant, split, loads written first, then the factorisation and the reads) and `STEPS=bd` (BeamDyn, after the loads
exist). Submit refusals: wait 5 min, at most 8 retries per job, then the step is reported NOT RUN. New scratch: displacement fields and BeamDyn
case folders under `$SCRATCH/l5_twoway/t133/`, expected < 0.5 GB (group at 1.873 T of 2 T before the task). Tests of the tool's arithmetic
(`tools/tests/test_l5tw_t133_split.py`) are written and seen failing before the tool exists.
