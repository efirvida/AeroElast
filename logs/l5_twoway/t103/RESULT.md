# L5 T103 RESULT (2026-12-22; odd/tasks/l5-two-way.md T93 -> T103; S5 S12 S13): D1 = D2 as a budget in ONE definition

**Specs covered:** S5 (D rows by attribution, gap in pp of rigid with its cause, 0.2 pp resolution, nodal definition at the deformed positions), S12 (is the difference the numerical methods or our implementation: answered per difference below), S13 (no percentage band on the flexible-minus-rigid delta: none applied).
Not independently reviewed. No change to `src/`, `crates/`, existing tools or tests, defaults, anchors, bands, registry or store rows; no commit; no coupled run; no OpenFAST / AeroDyn twin and no SLURM job (the pre-set did not need one). Mesh: **N20 chord-scaled merged mesh, run 11790528, one mesh** for every shell number; the N30 replay
(run 11791945 field) is a second mesh of the ours-side terms only. Nothing is mesh-converged. Pre-set files (hashes in `*_sha256.txt`): `README.md` (16:40:08), `README_addendum1.md` (16:45:17), `README_addendum2.md` (16:57:30, after the first pass of the table), `README_addendum3.md` (17:01:38, before the N30 table). Tags: **[M]** measured on the replay or read from a stored twin / run,
**[D]** derived by arithmetic from [M] values, **[G]** prediction or guess.

## 1. Answer

**Class: PARTLY** (README section 4). The row D1 = D2 (gap -0.494 pp at N20, -0.507 at N30 in the table's mixed definition) is, in ONE definition (AeroDyn's, applied to both codes), a gap of **+0.425 pp (own radial grid; +0.385 on the AeroDyn grid), the sign reversed**, and it is a sum of
three terms of the same sign with no cancelling pair: the deformation AeroDyn sees on q0's own field against our field **+0.261** [M, stored T93], the aerodynamic residual of the two BEMs at identical geometry **+0.06 .. +0.10** [M, not split], the hand-off of the coupled run against the replay of its own mean field **+0.021** [M, stored]
(and -0.001 of rebuild). Not EXPLAINED because |g_C| = 0.39-0.43 pp exceeds 0.2 pp, the largest term (+0.261, the structural field) is a stored term this task does not move, and the aerodynamic residual is a net that cannot be split here. What the task settles is the other half: the **-0.494 pp of the table is not a physical gap**. It is
the net of four definition terms that this task measured one by one on the same replay: arm **-0.399**, direction of `Np` **+1.881**, axis of `Mp` **-0.562** (own grid; +0.040 radial discretisation on the AeroDyn grid), total **+0.920**; removing all of them together moves the replay's D1 from -4.357 to **-3.438** (full follower in definition C, own grid) and the gap to q0 from -0.494 to +0.425 [M, D].

| | D1 = D2 (pp) |
|---|---|
| table's definition, replay of the mean field (N0) | -4.3574 [M] |
| definition C on ours, full follower (direction + axis + handed arms), own grid / AeroDyn grid | **-3.4379 / -3.4783** [M] |
| AeroDyn on OUR field in the same definition C (T80 twin loads; own grid / its own grid) | -3.4994 / -3.5821 [M] (its own channel -3.5811) |
| q0, style 0R | -3.8421 [M, stored] |
| gap in definition C | **+0.425 / +0.385** [D] |

## 2. The definitions side by side

README section 1 holds them with `path:line` (OpenFAST v5.0.0 source opened, not recalled). In one paragraph: AeroDyn BEM_Mod 1 computes `Cx`, `Cy` only (`Cz = Cmx = Cmy = 0`, `BEMT.f90:1394-1404`), forms `force = (Cx q c, -Cy q c, 0)`, `moment = (0, 0, Cm q c^2)` (`AeroDyn.f90:4097-4128`) in the annulus frame, which is the node's section rotated by its **cant only**
(`theta(1) = theta(3) = 0`, `AeroDyn.f90:3839-3890`; doc `coordsys.rst:230-285`: x normal to the deflected blade, z tangent to it); lumps with the REFERENCE element lengths (`ModMesh.f90:2233`, `Lump_Line2_to_Point`), and moves the lumped loads to the hub with the DEFORMED node positions (`Transfer_Loads_Point_to_Point`, `ModMesh_Mapping.f90:3026-3106`);
`RtAeroMxh` is the shaft component (`AeroDyn_IO.f90:322-362`). We apply `Np` along the reference prebend normal (or the deformed one with the key), `Tp` along the rotor tangential, `Mp` about the constant coned span axis, with CCBlade's path weights, and read the nodal forces at the shell's `X + U` (README 1.2).

## 3. Per difference: predicted [G] against replayed [M]

| # | difference | pre-set prediction | replay / data | class |
|---|---|---|---|---|
| 1 | direction of `Np` (reference normal -> deformed flap-plane normal) | +1.843 +-0.10 | C-family step **+1.881**; nodal follower - dead of the same replay +1.895 (G-dir 0.014 pp, PASS) | **defect of the projector** (omission): the BEM returns `Np` normal to the deformed axis and `project()` discards it by default (`force_projection.py:1315-1328`, `fsi_participant.py:1407`); the key exists, default off |
| 2 | direction of `Tp` | 0 | 0: AeroDyn's node loads satisfy `Fz = -Fx tan(theta)` with no radial `Tp` (6e-8 flexible, 2e-8 rigid, G-D1 PASS) | **not a difference** (BEM_Mod 1): the notes of L199 / L213 that "`Tp` stays on the reference frame" as a shortfall do not apply |
| 3 | toe (edge slope), twist rotating the load | 0 | same data (G-D1) | **not a difference**: T58's "flap plane only" IS AeroDyn's rule |
| 4 | axis of `Mp` (constant `sin(b)` -> `sin(b + kappa)`) | -0.556 +-0.10 | **-0.562**; moment shares of the torque: rigid 0.2883 % (axis b, stored 0.2884) / 0.4596 % (axis kappa, AeroDyn 0.4552); flexible follower -0.1156 % (AeroDyn -0.1117) | **defect of the projector** (omission, `force_projection.py:1453-1459`); also the origin of the rigid moment-share difference left open by L199 (g): +0.288 vs +0.455 % is the prebend slope of the reference, not the polars |
| 5 | the moment `Mp` itself | same structure | magnitudes agree to 1 % (rigid) and 0.004 % of the torque (flexible) once the axis is the same | not a difference of definition |
| 6 | weights | -0.007 (|.| <= 0.03) | not measured on its own; the radial discretisation of the same loads (ours' strips and trapezoid against AeroDyn's nodes and consistent lumping) moves D by **-0.040** (ours) and **+0.083** (AeroDyn's loads on our grid): G-grid 0.040 pp, FAILED against 0.03 | not a difference of definition; a discretisation sensitivity of 0.04-0.08 pp that every comparison between the codes carries |
| 7 | arm: shell `X + U` (no second-order shortening) -> handed positions | -0.4025 (stored dead lever) | dead **-0.399**, follower **-0.413**; direction x arm interaction 0.014 pp | **formulation property of a linear shell** (the nodal definition reads positions the linear kinematics cannot produce: shortening, tip -0.48 handed against +0.90 linear); not removable inside the projector |
| 7b | AC line: shell applies the load at the AC point, CCBlade's geometry has presweep 0 (`st.sweep` = 0 at every strip), AeroDyn's deck line is the AC line | (not in the pre-set; found after the first pass, addendum 2) | AeroDyn's deck line = `-x_AC` of the shell to 0.06 m (r > 38 m; limit 0.005 m FAILED) and up to 0.40 m inboard; the cells differ by 0.0003 pp between the two lines | not a difference that moves D (checked), but it is what made the first-pass C cells wrong by 0.34 pp in the direction step |
| 8 | torque axis and extraction | 0 | G-N0: nodal at `X` = strip wrench at the AC points to 2e-16 | not a difference |
| 9 | root axial force sign | +36.07 / -80.30 kN (+-3) | **+36.62 / -81.32 kN** (stored +36.42 dead, -80.38 follower static, OpenFAST -83.65) | **not a sign error**: `-sum Np w sin(kappa)` along the coned root axis, `kappa` of the reference blade (upwind prebend, negative) in production and of the deformed one (+12.4 deg tip) in AeroDyn. The remaining 2.3 kN to OpenFAST's -83.65 is the field difference, not tried |

## 4. The budget (generated by `render.py` from `table_n20.json`; own grid is primary because G-grid failed, addendum 2 section 3 item 4)

### Gates (N20)

| gate | value | reference | error | limit | result |
|---|---|---|---|---|---|
| G-R dead D1 | -4.3574 | -4.3574 | 1.22e-13 | 0.001 (abs) | PASS |
| G-R follower D1 | -2.46265 | -2.46265 | 7.77e-14 | 0.001 (abs) | PASS |
| G-R dead D3 | -11.1513 | -11.1513 | 8.88e-14 | 0.001 (abs) | PASS |
| G-R follower D3 | -10.6714 | -10.6714 | 1.1e-13 | 0.001 (abs) | PASS |
| G-N0 flex/dead torque | 6.39982e+06 | 6.39982e+06 | 2.22e-16 | 0.001 (rel) | PASS |
| G-N0 flex/follow torque | 6.42109e+06 | 6.42109e+06 | 0 | 0.001 (rel) | PASS |
| G-N0 rigid/dead torque | 6.66485e+06 | 6.66485e+06 | 2.22e-16 | 0.001 (rel) | PASS |
| G-M0 rigid (Mp term, N m / blade) | 19163.8 | 19163.8 | 9.71e-14 | 0.01 (rel) | PASS |
| G-M0 flexible (Mp term, N m / blade) | 19041.1 | 16828.7 | 0.131 | 0.03 (rel) | **FAILED** |
| G-dir (pp) | 1.88086 | 1.89475 | 0.0139 | 0.15 (abs) | PASS |
| G-grid (pp) | -3.47834 | -3.43793 | 0.0404 | 0.03 (abs) | **FAILED** |
| G-AD (pp) | -3.5821 | -3.5821 | 4.44e-14 | 0.01 (abs) | PASS |
| G-AD channel vs rebuilt (pp) | -3.5821 | -3.58109 | 0.00101 | 0.05 (abs) | PASS |
| G-D1 (AeroDyn node loads: Fz + Fx tan theta, relative) | flex 6.36e-08 / rigid 2.37e-08 | 0 | | 2e-3 | PASS |
| G-same (BEM loads equal in both modes) | {'rigid': 0.0, 'flex': 0.0} | 0 | | | PASS |

AC line (post hoc, addendum 2): {"max|x_AC - st.sweep| (the first-pass gate: BEM presweep line)": 0.5206886718899597, "st.sweep nonzero strips": 0, "max|y_deck + x_AC| for r > 38 m": 0.0611794876939452, "max|y_deck + x_AC| for r <= 38 m": 0.4027747284013874, "limit_m (addendum 2, r > 38 m)": 0.005}

### Cells (D1 = D2, pp of rigid, N20 mean field of run 11790528; one mesh)

| cell | definition | D1 = D2 | D3 |
|---|---|---|---|
| N0 | nodal at X+U, dead (the table's definition, replay) | -4.3574 | -11.1513 |
| N1 | nodal at X+U, follower | -2.4626 | -10.6714 |
| N(X) | nodal at the reference positions, dead / follower | -3.9765 / -3.6574 | |
| C0 | C: dead direction, axis b, handed arms (own strips, CCBlade weights) | -4.7563 | -11.1513 |
| C1 | C: follower direction, axis b | -2.8755 | -10.6714 |
| C2 | C: follower direction, axis kappa (the FULL follower of definition C) | -3.4379 | -10.6714 |
| C3 | C2 on the AeroDyn node grid (loads resampled, consistent lumping) | -3.4783 | -10.5922 |
| AD(C) | AeroDyn's own node loads through definition C (AeroDyn grid) | -3.5821 | -10.6135 |
| AD_B | AeroDyn's loads resampled to our strips, our weights | -3.4994 | -10.5210 |
| CCBlade integral | sum Tp L z (T65's diagnostic) | -3.7619 | |

### Budget on the own grid (primary; G-grid failed) and on the AeroDyn grid (sensitivity), D1 = D2, pp

| term | own grid | AeroDyn grid | kind |
|---|---|---|---|
| N0 -> C0: arm (shell X+U -> handed positions; dead) | -0.3989 | -0.3989 | formulation (linear shell) |
| C0 -> C1: direction of Np | +1.8809 | +1.8809 | projector omission |
| C1 -> C2: axis of Mp | -0.5625 | -0.5625 | projector omission |
| C2 -> C3: radial discretisation of ours (own strips -> AeroDyn nodes) | 0 | -0.0404 | not a difference (grid) |
| sum of the definition terms | +0.9195 | +0.8791 | |
| ours(C) - AeroDyn(C), loads differ (aerodynamic model, not split) | +0.0614 (C2 - AD_B) | +0.1038 (C3 - AD) | aerodynamic model |
| AeroDyn's own loads: radial discretisation of OUR grid minus its own (AD_B - AD) | +0.0827 | 0 | not a difference (grid) |
| AD(C) -> AD channel (rebuild miss) | -0.0010 | -0.0010 | instrument |
| deformation seen by AeroDyn (stored, T93) | +0.2610 | +0.2610 | structure (twist channel, T93b) |
| I-hand (stored) | +0.0211 | +0.0211 | coupled run vs replay |
| **g in definition C** (ours - q0) | **+0.4253** | **+0.3848** | |
| g in the table's definition (stored) | -0.4942 | | |

Interactions: direction x arm +0.0139 pp (arm term dead -0.3989, follower -0.4128); direction x axis +0.0032 pp. Lever block N(X+U) - N(X): dead -0.3809, follower +1.1947.
Cancelling pairs (README section 4): in the definition-C budget []; in the nodal budget [['N0 -> C0', 'U-def', -0.3989133262672926, 0.261]].
AC-line variants of the own-grid cells (D1, pp): {"axis/C0": -4.7821, "axis/C1": -3.2249, "axis/C2": -3.7851, "deck/C0": -4.7561, "deck/C1": -2.8757, "deck/C2": -3.4381}.
Root axial force (kN, one blade): {"dead (a_ref)": 36.62474591365942, "follower (a_def)": -81.31858739310837, "stored: dead (T57), follower static (T58), OpenFAST R0": [36.42, -80.38, -83.65]}. Moment shares (% of the torque): {"rigid/dead/axis_b": 0.2883, "rigid/follow/axis_kappa": 0.4596, "flex/dead/axis_b": 0.3008, "flex/follow/axis_kappa": -0.1156}.

### N30 beside (ours-side terms only; no AeroDyn twin exists on that field) [M]

Terms N30 against N20: arm -0.3984 / -0.3989, direction +1.8668 / +1.8809, axis -0.5604 / -0.5625 (every term within 0.015 pp, predicted within 0.15); gates G-N0 PASS (4 cells), G-dir PASS (0.014), G-same PASS; G-R, G-M0 not available at N30 (no stored N30 replay, not claimed). Full follower in definition C, own grid: **-3.4615** (N20 -3.4379); `C2(N30) - q0 = +0.381`; the N30 hand-off
(run minus replay) is +0.021 from the stored N30 gap (-0.5067) and the replay (-4.3695 against run -4.3488) [D], so `g_C(N30) = +0.401` against N20 +0.425: the mesh step of the row in definition C is **-0.024 pp**, inside the S6 0.2 pp band, and the sign and size agree with the table's -0.0124 step. Root axial force N30 +36.58 / -80.74 kN.
Prediction (addendum 3) `+0.42 +- 0.15`: hit. N30 root-search failures, N30 convergence of the terms beyond one refinement: NOT SHOWN.

## 5. Gates, misses, deviations (all of them)

* Pass: G-same, G-R (D1, D3, dead and follower, 1e-13 pp), G-N0 (nodal at `X` = strip wrench at the AC points, 2e-16), G-M0 rigid (1e-13), G-dir (0.014 pp against 0.15), G-AD (4e-14), G-D1 (6e-8), the CCBlade-integral check (replay -3.7619 against the stored -3.7641, 0.002 pp).
* **FAILED as pre-set**: G-M0 flexible (13.1 % against 3 %; the 2 212 N m per blade it moves = 0.035 pp is the arm of the realised couple at `X + U`; read through, declared in addendum 2); **G-grid** (0.0404 pp against 0.03, after the tool fix; first run 0.61 pp, see below); G-AC' (largest disagreement between the shell's AC line and the deck's for r > 38 m is 0.061 m against a 0.005 m limit; the deck / AC variants of the cells differ by 0.0003 pp).
* **The first pass failed four gates** (G-dir, G-grid, G-M0 flexible, G-AC) and its own-grid numbers were not read (addendum 2). Cause of G-dir: the C cells put the radial force at `y = handed sweep` (0 + edge) while the shell and AeroDyn apply it on the AC line; corrected, G-dir 0.014. Cause of the second G-grid failure (0.61 pp): **a defect of my table tool** (both states resampled to the flexible twin's node span); fixed, 0.040 pp; the defective output is kept.
* Misses of the pre-set predictions: P5 (weights) was not measurable separately and is carried inside the 0.040 pp grid term (band 0.03 missed by 0.010); P7 (follower arm term -0.36 .. -0.40) measured -0.413, 0.013 outside the stated range and far inside the contradiction line (-0.70); G-AC' as above; the first `pre_arith` anchored D on a rigid strip load from the run's first window and gave nonsense (+5.4 pp), replaced by the anchor on the stored nodal replay (disclosed in addendum 1).
  README item 9 gave the angle of the root axial force as `theta`; the frame of that force is the coned root axis, so the angle is `kappa` (addendum 1 correction; the sign conclusion stands). Everything else predicted hit: P1, P4, P6, P8, P9 (-3.479 against -3.478 AeroDyn grid), P10 (+0.102 against +0.104), P11 (+0.384 against +0.385; +0.425 own grid).
* Carried, not re-measured: `I-hand +0.0211` and `U-def +0.2610` (T93 TERMS 2.1; `U-def` is T80's twin minus the coupled q0 ladder and contains the T80 instrument offset, G-T80b failed as pre-set, not measured).

## 6. Defect of the projector, or formulation property of a linear shell (S12)

| difference | pp | statement | evidence |
|---|---|---|---|
| direction of `Np` | +1.881 | **implementation (projector omission)**: the BEM already returns `Np` normal to the deformed axis; the projector rides it on the reference normal. Not a limit of the linear shell: the key exists and reproduces AeroDyn's rule | G-dir, G-D1, stored coupled follower run 11791380 |
| axis of `Mp` | -0.562 | **implementation (projector omission)**: constant coned axis, AeroDyn rotates it by the cant; it also explains the rigid moment-share difference | moment shares to 1 %, `force_projection.py:1453-1459` |
| arm (shell `X + U`) | -0.399 / -0.413 | **formulation property of a linear shell**: no second-order shortening in the node positions | T65 lever +0.4025, this replay -0.399 |
| `Tp` direction, toe, twist, weights, torque axis | 0 / 0.04-0.08 grid | not differences | G-D1, G-N0, G-grid |
| remainder in definition C | +0.425 | **not an implementation difference of the load chain**: the deformation AeroDyn sees (+0.261, the structural field: BeamDyn nonlinear against the linear shell, the twist channel of T93b), the aerodynamic residual at identical geometry (+0.06 .. +0.10), the hand-off (+0.021) | T93, T93b; NOT split further here |

## 7. What a production change would be, and its blast radius (NOT made)

1. Follower direction as the default (`bem.deformed_load_direction: true`, default false in `BEMConfig`, guard needs `deformed_precurve: true`): changes the loads of every coupled case that uses the default (the ~66 case YAMLs inherit it), thrust +0.5 % and torque +0.3 % static; pins `tests/validation/bem/test_deformed_load_direction.py` (11) and the three known-red `test_force_projection_load_frame.py` ids; stored coupled evidence: run 11791380 (N20, HEALTHY, nodal D1 -2.4034, 0.06 pp from the replay).
2. Moment axis following the section: `force_projection.py:1453-1459` (`M_ac` along `cos(a) span + sin(a) n0` with the same `a_k` as the normal), which also changes the REFERENCE rigid moment (rigid torque +0.17 % in the nodal definition: R rows and every rigid anchor read in that definition), and gives the shell a transverse moment component through `realise_section_load`
   (`force_projection.py:1473`, `:1678`); pins the projector wrench tests (`test_force_projection*.py`, `test_production_load_conservation.py`, `test_thin_walled_tube_projection.py`); it is a post-processing of the same BEM loads for the D cells (-0.562 pp) but a change of what the shell receives, so a coupled run is its acceptance.
3. The table definition (tools only): `l5tw_t65_nodal.nodal_resultants` -> definition C (arms from the handed positions, AeroDyn's lumping); changes every D1-D3 number of `CLOSING_TABLE.md`; no `src`.
**Coupled run, designed and NOT submitted:** N20 case of run 11790528 + direction key + the axis change (needs 2), 60 s, `sequana_cpu_bigmem --nodes=1 --ntasks=8` (the documented exception), about 5.5 h, not restart-safe; pre-set reading: D1 in definition C within 0.06 pp of this replay's `-3.438` (the adaptation seen for the direction alone was 0.059 pp), health criteria of T51. No decision of the closing table needs it today.

## 8. Consequence for D3 and for Z6

* **D3** (thrust): arms and the moment axis do not enter the thrust; the only definition term is the direction, **+0.480 pp** (C0 -11.1513 -> C1 -10.6714) [M]. In definition C the D3 gap to q0 (-12.4287) is **+1.749** (own grid; the table's is +1.269): I-hand -0.008 + ours - AeroDyn in definition C **-0.150** (both on our grid; -0.058 own grid against AeroDyn's own grid, T93's F-aero; +0.021 both on AeroDyn's grid: the sign of this small term is not stable against the radial discretisation) + AeroDyn's grid effect +0.092 + deformation seen by AeroDyn **+1.815**. So the definition moves D3 **away** from q0 and the whole remaining gap is the structural field (the twist channel, T93b), as T93 said; D1 and D3 now have the SAME sign of gap (ours loses less than OpenFAST), which the mixed definition hid for D1.
* **Z6** (the Zhou power delta, CCBlade integral on the BEM carrier, T71 run 11792251): the CCBlade integral differs from definition C on this field by **+0.324 pp** [M, replay: C2 -3.438 against -3.762]; Z6's reference is an OpenFAST own-channel value, so the Z6 gap carries a definition offset of that order. It is not transferable (other case, other field, not replayed): Z6 stays NOT ATTRIBUTABLE HERE (L214 (3)); the statement is that the offset exists and its size on the N20 production field.

## 9. NOT SHOWN

* The split of the aerodynamic residual (+0.06 .. +0.10; polars, UA_Mod 3, tip / hub loss, BEMT against CCBlade): it needs an AeroDyn twin with one switch each (about 15 min of `sequana_cpu_dev` per case): named, not run.
* Any AeroDyn twin on the N30 field; the aerodynamic / deformation split at N30; I-hand at N30 except from the stored gap.
* Whether q0's real node positions (BeamDyn nonlinear) equal the twin's imposed ones (the +0.261 is taken as stored, with the T80 instrument offset inside it).
* The axis and arm terms as nodal forces of a modified projector (they are strip-level formulas gated against the nodal replay at `X` to 2e-16 and for the direction to 0.014 pp; the flexible moment-term gate failed by 0.035 pp of D).
* The AC line inboard of 38 m (shell against deck, up to 0.40 m): whose line is right; no effect on D (0.0003 pp).
* Mesh convergence of any term beyond N20 -> N30; the shell's own geometric nonlinearity; independent review of any of this.

## 10. Files and commands (from `/scratch/leahk/eduardo.donestevez/fem-shell`)

New: `tools/l5tw_t103_def.py`, `tools/l5tw_t103_budget.py`, `tools/l5tw_t103_replay.py`, `tools/l5tw_t103_table.py`, `tools/tests/test_l5tw_t103_{def,budget}.py`, `scripts/slurm/l5_t103_replay.sbatch`, `logs/l5_twoway/t103/**` (git-ignored: `git add -f`).
Test-first: RED `tests_red.out`, `tests_red_budget.out` (collection error: module absent) -> GREEN 15 + 5 passed, `tests_green*.out`; `scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t103_def.py tools/tests/test_l5tw_t103_budget.py tools/tests/test_l5tw_t80_reverse_swap.py -q -p no:cacheprovider`: 66 passed (the T80 tool's 46 still pass); `ruff check` on the six files: clean. The replay and table drivers are one-off arithmetic over tested functions.
Runs: `bash scripts/slurm/l5_t103_replay.sbatch` (login node, 207 s N20; N30 with `RUN= SNAP= MEANS= OUT=` 464 s; import proofs printed from `snap60` / `$SCRATCH/tmp/l5_t69/snap`), `scripts/aeroenv.sh python tools/l5tw_t103_table.py --replay logs/l5_twoway/t103/replay_n20.json --out logs/l5_twoway/t103/table_n20.json --stored` (N30: no `--stored`), `scripts/aeroenv.sh python logs/l5_twoway/t103/render.py`.
Kept: `table_n20_pass1.*` (first pass, four gates failed), `table_n20_pass2_gridbug.*` (tool defect), `pre_arith.*`. Scratch outside the tree: none created (TMPDIR of the login jobs `$SCRATCH/tmp/l5_t103/job-login*`, empty or small, not removed); `/tmp/t103_prev.json`, `/tmp/result_*.md` not removed.

## 11. State on resume (after a model-quota stop, 2026-12-22)

Re-read from disk before finishing: the four hashes in `*_sha256.txt` match `README.md`, `README_addendum{1,2,3}.md` (pre-set untouched). `sacct -u $USER -S today` lists no T103 job: both replays ran on the login node and completed (`replay rc 0`, `job-replay_n20-login.out`, `job-replay_n30-login.out`); nothing was resubmitted. The "gridbug" pass (`table_n20_pass2_gridbug.*`) is the table tool's defect (both states resampled to the flexible twin's node span, G-grid 0.61 pp): fixed in `tools/l5tw_t103_table.py`, declared in addendum 3 section 1 and RESULT section 5; `table_n20.json` is the fixed output and was reproduced byte-identically on resume.
Checks on resume: `scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t103_def.py tools/tests/test_l5tw_t103_budget.py tools/tests/test_l5tw_t80_reverse_swap.py -q -p no:cacheprovider`: 66 passed; `scripts/aeroenv.sh ruff check` on the six t103 files: All checks passed; `bash -n scripts/slurm/l5_t103_replay.sbatch`: ok; `tools/l5tw_t103_table.py --replay replay_n20.json --stored` against the stored `table_n20.json`: identical (`cmp`).
