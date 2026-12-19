# L5 T80 (odd/tasks/l5-two-way.md T78 -> T80, S5 S11; spec `odd/tasks/l5-causal-study.md` section H.2 test 2, with sections 0 item 3, C.5, I, J): the reverse swap, AeroDyn on OUR mean deformed geometry

Opened 2026-12-19, user approval of T78 test 1-4 ("Pruebas 1 a 4 (recomendado)"). No coupled shell run, no Rust rebuild, no edit of the feature document or the study, no commit. This README sections 1-3 are written BEFORE
any OpenFAST number of this task exists and are never edited afterwards; everything measured is appended below the line `RESULT` (section 4 onward), with its date. A gate that fails is reported as failed and the numbers
it guards are then not read.

What had been SEEN before this text (inputs, not outcomes): the geometry job 11793458 (section 1.1, the field and its identity gate G-T80a) and the deck diffs of section 1.3. No `RtAero*` value, no node load, no D of the twins
had been computed or opened; the two runs had not been started.

## 1. Configuration actually built (physics discipline 9: the mesh, the run and the definition are named before use)

### 1.1 Ours: which field, which mesh

* Run 11790528 (T64: the N20 production run, `bem.deformed_precurve` and `bem.deformed_presweep` on, structural velocity on, follower load direction OFF, `kg_use_deformed_coords: false`, 60 s, HEALTHY), mesh = the merged gmsh
  chord-scaled **N20**, ONE mesh, nothing mesh-converged (AGENTS physics discipline 9; L189 (f)). Mean field = `logs/l5_twoway/t64/long/means.npz` (`U` of the four mean-state snapshots 54 / 56 / 58 / 60 s), the very field the T65 / T68 replay (V0) used.
* Participant: built from the run's own `case/fluid.yaml` on the src snapshot `snap60` (`HEAD fa9f6513 + uncommitted T64 working tree`; import proof printed, exit 5 otherwise), job **11793458** (`sequana_cpu_dev`, `--ntasks=2`,
  COMPLETED, 246 s), tool `tools/l5tw_t80_reverse_swap.py field`, script `scripts/slurm/l5_t80_field.sbatch`, product `logs/l5_twoway/t80/field.json`.
* The field is what the production participant HANDS THE BEM for that mean displacement, per strip (53 strips), as increments over the reference (`fed_channels`): `axial = r_def - r_ref` (the deformed POINT of the axis,
  `_compute_deformed_geometry`: first-order span displacement minus the second-order shortening); `flap` = fed prebend minus reference prebend (`_compute_deformed_prebend`, + downwind, the `BlCrvAC` sense); `edge` = fed presweep minus
  reference sweep (`_compute_deformed_presweep`, + toward the trailing edge, the `BlSwpAC` sense, T42 / T45); `tw_ad` = fed twist minus reference twist, degrees, BEM sense = AeroDyn `Theta - BlTwist` sense (T30 / T31).
  Tip strip (z = 117.0 m): flap **+14.0904 m**, edge **-1.4242 m**, axial **-0.4808 m**, twist **+3.9983 deg** (BEM sense; mesh sense -3.9983, `_twist_mesh_to_bem` = -1). The twist is the PRODUCTION ring read (skin wall-length weights,
  `bem.twist_estimator: ring`), irregular outboard of 93 m (`tw_ad` 1.7 -> 3.1 -> 2.9 -> 4.6 -> 3.35 deg between z 90.7, 95.5, 97.9, 112.2, 114.6 m: the TE-panel zone, W2 / W3 of T68): it is imposed as it is, not smoothed.
* **Gate G-T80a (field identity), PASS**: the fed twist (mesh sense) at r/R 0.4 .. 0.95 equals the stored production-ring profile of the same means (`logs/l5_twoway/t68/profiles.json`) to 6.3e-14 deg (limit 0.005 deg, the G-B0a limit).
* What this swap is NOT: the shell's own node positions `X + U` are not imposed (the linear shell's axial tip displacement is outward, +0.896 m by slab fit, L180; the BEM receives the second-order-shortened `r_def`, tip -0.481 m). AeroDyn gets the
  geometry OUR BEM gets, so any lever offset between the shell's nodal definition (T65, L176 (e)) and AeroDyn's node positions is a difference of definition, not of geometry, and is read as such.

### 1.2 OpenFAST: deck, options, how the field is imposed

* Binary: `$SCRATCH/conda-envs/openfast/bin/openfast` (v5.0.0, single precision, the T31 / T44 binary; `T31.OPENFAST`).
* Base deck = the T31 rigid twin machinery (`tools/l5tw_t31_openfast_twin.py`): L3 rigid deck (`t3/rigid`: BeamDyn blade stiffness x 1000, ElastoDyn rotor 7.56 rpm fixed, tilt -6, precone -4, HubRad 3.97, no gravity, no servo, tower off),
  `AeroDyn15.dat` of T5d (UA_Mod 3, DBEMT 0, Wake_Mod 1 BEMT, BEM_Mod 1, Skew_Mod 1, TipLoss / HubLoss on, AoA34 true, steady 10.59 m/s InflowWind), `InterpOrder 2`, `NumCrctn 0`, `RhoInf 1`, `OutFmt ES14.6E3`, 60 s.
* Field imposition (T4 / T31 recipe, `T31.ad_blade_text` / `T31.bd_main_text`, flap, radius, `ad` twist, edge sign +1; the same file functions as the T31 twins r1 / r3): AeroDyn blade file `BlSpn += axial`, `BlCrvAC += flap`,
  `BlSwpAC += edge`, `BlCrvAng` from the slope of the new polyline (incremental), `BlTwist += tw_ad`; BeamDyn key points `kp_xr += flap`, `kp_yr += edge`, `kp_zr += axial` at the BeamDyn key heights. The 53 strip profiles go to the 50 AeroDyn nodes
  by PCHIP clamped at the ends (`strips_to_ad_field` = T31's `S.shape_at`). **flex** = this field; **rigid** = the same code path with a zero field (equal to `t3/common` blade file to 2e-15 and to the file of T31 `r0` exactly; AeroDyn / ElastoDyn / BeamDyn-blade / run.fst
  differ from T31 `r0` only in the lines of section 1.3). The reference blade file keeps its own reference sweep (-0.43 .. +0.09 m), as the q0 references do (T44 section 7 / S6: ours carries it too through `st.sweep` since L147).
* **DT artefact (T44)**: tight-coupled BeamDyn OpenFAST runs carry a spurious AeroDyn inflow `epsilon = Omega GammaPrime` proportional to DT (T44 sections 14-17); it is absent with loose coupling. Both twins therefore run **`ModCoupling 1` at `DT 0.01`**
  (T44 section 1b / 19: the loose-coupled T3 references reproduce the Richardson q0 to 0.001 pp, D1 -3.9612 against -3.9618, D3 -12.1726 against -12.1715). Pre-set check on the twins themselves: the lag ratio lambda of T44 (median over r/R >= 0.3 of
  `(STVz / -STVy) / (Omega DT / 2)`, nodal outputs of blade 1) must be < 0.05 in absolute value in BOTH twins (T44 section 18 item 2 rule (b): `vanishes`); if it does not, the D values are an artefact-carrying reading and are not read.
* Node outputs (AeroDyn 15 nodal block, all 3 blades, `BldNd_BladesOut 3`): the T31 list (Vrel, Alpha, Vindx, Vindy, Cn, Ct, Fn, Ft, Fx, Fy, TnInd, AxInd, Mm, Cl, Cd, Cm, Theta, Phi, Curve) plus `Fxp Fyp Fzp Mxp Myp Mzp Toe STVx STVy STVz`
  (loads and moments per unit length in the rotor-plane `p` system, node orientation `Theta` / `Curve` / `Toe`, node velocity). `TStart 44.0` (output only: the last two whole revolutions, 44.13 .. 60 s). The window of every mean is the last whole
  revolution `(60 - 7.9365, 60]` (794 samples at 0.01 s), the window of T3 / T44 / T65.
* **Positions are not an AeroDyn node output** (v5.0.0: the nodal list `BldNd_*` of `AeroDyn_AllBldNdOuts_IO.f90` has orientation angles `Theta`, `Curve`, `Toe`, `Chi` and loads, no `Xi / Yi / Zi`; T68 section 2.0 and the study's NOT FOUND item 2 said the same). The node positions used by the
  rebuild are AeroDyn's REFERENCE positions, which it builds from the blade file (`AeroDyn.f90:1319-1337`: root + `(BlCrvAC, BlSwpAC, BlSpn)`), i.e. exactly the imposed geometry; BeamDyn's residual displacement (stiffness x 1000: flap tip about 1.5 cm) is NOT
  added and enters the NOT SHOWN list.
* Cost: one OpenFAST run per case (T38 twins: 100-130 CPU-s; here more output), both cases in one `sequana_cpu_dev` job `scripts/slurm/l5_t80_run.sbatch`, `--ntasks=2` only.

### 1.3 Decks built (V1 check, before any run; `logs/l5_twoway/t80/decks.json`, `$SCRATCH/l5_twoway/t80/{flex,rigid}/`)

Against T31 `r0` (the rigid null twin): `run.fst` differs in `ModCoupling` 3 -> 1 and `TStart` 0.0 -> 44.0 (two lines); `AeroDyn15.dat` differs in `BldNd_BladesOut` 1 -> 3 and the ten added channel names (11 lines); `ElastoDyn.dat` and
`IEA-15-240-RWT_BeamDyn_blade.dat` identical; the rigid blade file identical to `r0`'s. flex AeroDyn blade tip: `BlSpn` 116.519, `BlCrvAC` +10.0917 (= -3.9987 prebend + 14.0904), `BlSwpAC` -1.4833, `BlCrvAng` 12.40 deg, `BlTwist` 2.756 deg.

## 2. Definitions of what is computed

* **D1 / D2 / D3** = 100 (flexible / rigid - 1) of power / torque / thrust, flexible and rigid in the SAME definition (S5, L168 / L169 b), pp of rigid. D1 = D2 (power = Omega torque, `RtAeroPwr`).
* **Primary (the one the pre-set reading is applied to): D from OpenFAST's own channels** `RtAeroPwr`, `RtAeroMxh`, `RtAeroFxh`, rotor, last-revolution window means. This is the definition of q0 and of the stored references (T47), the
  quantity in which the -1.10 pp residual of C.5 was measured (V5 -5.0607 against q0 -3.9618), and the one H.2 test 2 predicts ("D1(AeroDyn on our field) = ours(V0) + 1.10"). Reason for the choice: the prediction adds the residual to V0, and the residual
  is a difference between our nodal definition and OpenFAST's own, so the like-for-like quantity is OpenFAST's own.
* **Secondary: D rebuilt by hand in OUR nodal definition** (T65: the force resultant at the node positions, no moments; `torque = sum (y F_z - z F_y)` about the shaft, `thrust = sum F_x`, node loads lumped as AeroDyn does, the three blades summed per sample then
  window-averaged). The same reading rule is applied to it as information; the verdict (section 3.4) stands on the primary and the secondary is reported next to it. If the two fall in different branches, that is reported as such.
* **Rebuild (gate quantity)**: from the node outputs of the SAME run, the lumping of `ModMesh_Mapping.f90` (`Lump_Line2_to_Point`, lines 5110-5111, then `Transfer_Loads_Point_to_Point`): element length = distance between consecutive REFERENCE node positions in the
  `p` system (`ModMesh.f90:2233`, `det_jac = L / 2`; NOT the span step `BlSpn` difference, which T68 section 3.5 used and which ignores the flap slope), nodal force `F1 = L (2 f1 + f2) / 6`, `F2 = L (f1 + 2 f2) / 6` (same for the distributed moment),
  moment about the hub `sum (p_i - p_hub) x F_i + sum M_i` (the +- `pCrossf` terms cancel), thrust = x component of the force sum, torque = x component of the moment sum (hub orientation x = shaft). Positions in the `p` system: `x = crv cos(b) + zb sin(b)`,
  `y = swp`, `z = -crv sin(b) + zb cos(b)`, `zb = BlSpn + HubRad`, `b` = PreCone (-4 deg). Loads `Fxp Fyp Fzp` / `Mxp Myp Mzp` = `y%BladeLoad` projected on the `p` system (blade k's own azimuth offset removed), per unit length.
  Rotor = the three blades summed per sample (no blade-phase assumption).

## 3. PRE-SET (written before any run; verbatim spec, then the numbers it fixes)

### 3.1 The spec, verbatim (`odd/tasks/l5-causal-study.md`, H.2 table, row 2; the table header is `| # | test | hypotheses separated | predicted outcome (numbers / signs written beforehand) | cost | stop rule |`)

| 2 | **AeroDyn on OUR mean geometry** (reverse swap) with node-output channels: OpenFAST fixed-geometry twin (T31 / T38 tooling) fed our mean deformation field, flex and rigid; output AeroDyn node loads, positions, Theta; rebuild RtAero by hand | H-E (definition) vs H-G (aero response) vs hand-off artefact, D1 / D2 / D3, Z6 | if the -1.10 pp residual is aero / definition: D1(AeroDyn on our field) = ours(V0) + 1.10 = **-3.26 +- 0.25** and D3 = ours - 0.09 = **-11.25 +- 0.2**; if it is a hand-off artefact: D1 within 0.2 of **-4.36**; reconstruction of its own RtAeroMxh from its own nodes to <= 0.05 pp (the gate G-B4 failed at 0.4-0.6) | OpenFAST minutes on the login node (T38 twins: 100-130 CPU-s each), no coupled run of ours | if D1 lands within 0.25 of -3.26: attribute to aero response / definition, stop coupled runs for D1 / D2; if within 0.2 of -4.36: audit the instrument, not the chain; else report unresolved |

### 3.2 The numbers that spec fixes (arithmetic from stored products, nothing chosen from a T80 result)

* Our V0 (T68 section 3.4, replay of the same mean field, nodal definition, rotor, 24 azimuths): D1 = D2 **-4.3574**, D3 **-11.1513**. The residual to q0: D1 **-1.0988**, D3 **+0.0943** (V5 - q0). q0 (OpenFAST, own channels, Richardson of DT 0.005 / 0.0025 / 0.00125,
  `carrier_fo` of T68): D1 = D2 **-3.9618**, D3 **-12.1715**; loose-coupled DT 0.01 control (T44 1b): -3.9612 / -12.1726. T65's own run values (nodal): D1 -4.3363, D2 -4.3355, D3 -11.1594.
* Windows as written (no band is edited): **aero / definition branch** D1 in [-3.51, -3.01] (-3.26 +- 0.25; arithmetic basis -4.3574 + 1.0988 = -3.2586) and D3 in [-11.45, -11.05] (-11.25 +- 0.2; basis -11.1513 - 0.0943 = -11.2456);
  **hand-off artefact branch** D1 in [-4.56, -4.16] (within 0.2 of -4.36); **otherwise unresolved**. The two D1 windows do not overlap. Boundaries are inclusive after rounding to 9 digits (`classify_reading`, tested).
* Stop rule as written: D1 within 0.25 of -3.26 -> attribute the -1.10 pp to aero response / definition and stop coupled runs for D1 / D2; within 0.2 of -4.36 -> audit the instrument (the hand-off of OpenFAST's field into our chain), not the chain; else unresolved.
  D3 is reported next to the branch (it is the second prediction of the aero branch) but the stop rule reads D1, as written.

### 3.3 Gates (all pre-set; a failed gate is reported as failed and the numbers it guards are not read)

* **G-B4' (the gate named in the task; G-B4 of T68 section 3.5 failed at 0.4-0.6 pp)**: OpenFAST's own `RtAeroMxh` and `RtAeroFxh` of each twin rebuilt from its own node outputs as in section 2 (full rebuild: forces and distributed moments):
  (i) D2 and D3 of the rebuild within **0.05 pp** of the channels' own D2 and D3, AND (ii) each of the four rebuilt values (flex / rigid x torque / thrust) within **0.05 %** of its channel. (ii) is an addition of mine to the spec's single "0.05 pp": it is stricter,
  it keeps a cancelling common error in flex and rigid from passing, and it is declared here so that it cannot be read as chosen after the fact. If G-B4' fails, the by-hand D (secondary) is NOT read; the primary (channels, which do not depend on the rebuild)
  is still reported but the instrument's own definition is then not independently reproduced, which is said.
* **G-T80a** field identity: PASS (section 1.1).
* **G-T80b artefact absent**: lambda < 0.05 in absolute value in both twins (section 1.2).
* **G-T80c control**: the rigid twin's channel means (thrust, torque, power) within **0.01 %** of T44's loose-coupled rigid reference `$SCRATCH/l5_twoway/t44/ref_loose010/rigid/run.out` (same deck and coupling; the twin differs only in outputs): a build check; a failure says the twin differs from q0's rigid, not that the field does.
* **Health (V3 of T44)**: each channel's relative std and last-vs-previous-revolution drift <= 0.02 % (`T44.steady_ok`); reported, a violation is said and the value is read with that caveat (the primary D is a difference of two steady means).
* If G-T80b or G-T80c fails the primary D is reported but not read against the windows.

### 3.4 Reading rule, in order

1. Gates of 3.3. 2. D1 (primary) against the windows of 3.2: branch AERO_OR_DEFINITION / HANDOFF_ARTEFACT / UNRESOLVED. 3. D3 (primary) in or out of [-11.45, -11.05]. 4. The secondary (by-hand nodal) D1 / D3 through the same function, reported as information.
5. The definition spread D(primary) - D(secondary), reported in pp (it is the part of the -1.10 pp that is OpenFAST's definition against ours, on AeroDyn's own loads). Nothing is concluded beyond: "within the window / outside", with the numbers.

### 3.5 What this test cannot show (declared before the numbers)

N20, one mesh; the geometry is the participant's hand-off for a MEAN field held fixed (no dynamic content, no centrifugal / gravity state beyond what is in the mean displacement); AeroDyn's node positions are the reference positions (no BeamDyn residual displacement);
UA_Mod 3 / BEM_Mod 1 as q0; the tight-coupling artefact is removed by loose coupling, not extrapolated; the twin's rigid has the reference sweep, our BEM's rigid has it through `st.sweep` (not re-verified here); no comparison of spanwise loads (that is T68 B4, not
this test); "aero / definition" does not separate the two: it says the -1.10 pp is NOT produced by our hand-off of OpenFAST's field into our chain.

------------------------------------------------------------------------------------------------------------------------------------
RESULT (appended; section 3 and above are not edited)
------------------------------------------------------------------------------------------------------------------------------------

### 4.1 ADDENDUM 1 (2026-12-19 20:3x; written after the first run attempt, BEFORE any `RtAero*` value, node load or D of either twin was read; sections 1-3 untouched)

* The first run job (11793467, `sequana_cpu_dev`) ended with the flexible twin FATAL at BeamDyn input validation (`kp_zr / kp_yr / kp_xr on first key point must be 0`, `flex/run.log`): the root strip of the field carries 0.0004 m of flap, which `strips_to_ad_field`
  handed to the first BeamDyn key point. The rigid twin ran to the end (4:35). No output of either run was opened.
* Change (tool, test first: RED `tests_red3.out`, 1 failed 30 passed; GREEN `tests_green.out`, 31 passed): `strips_to_ad_field` sets the root node (z = 0) to 0 in every channel, the clamp (BeamDyn requires it). Effect on the imposed field: the node at z = 0 takes 0 instead of
  0.0004 m flap, -0.0000 m edge, 0.0000 m axial, 0 deg twist (all <= 0.4 mm); every other node unchanged. Section 1.2's "PCHIP clamped at the ends" reads, from here on, "...and the root node pinned to 0".
* Both decks rebuilt (`decks.json`) and BOTH cases rerun in one job (11793475), because the rigid deck files were rewritten (same bytes: the zero field) while the first job was running; one deck state, one job, for both runs. The first rigid output is not used.

### 4.2 Runs (2026-12-19)

* Job **11793475** (`sequana_cpu_dev`, `--ntasks=2`, `scripts/slurm/l5_t80_run.sbatch`, COMPLETED 0:0, 04:36, started 20:32, ended 20:37): `flex` and `rigid`, "OpenFAST terminated normally", 60 s, DT 0.01, ModCoupling 1, `run.out` 124 623 235 bytes each
  (`$SCRATCH/l5_twoway/t80/{flex,rigid}/run.out`, `run.log`). Output window = the last whole revolution (794 samples, t = 52.07 .. 60.00 s). The first attempt (job 11793467) is section 4.1.
* Reads: `tools/l5tw_t80_reverse_swap.py rebuild` on the login node (8 s), product `logs/l5_twoway/t80/rebuild.json`, printed summaries `rebuild_run2.out` .. `rebuild_run4.out` (run 1 `rebuild_run1.out` is the KeyError below).
* History of the read tool, all reported: (a) `rebuild_run1.out`: `KeyError 'B1N001Fxp'`: the AeroDyn node columns are named `AB<b>N<nnn><chan>` (A prefix), fixed in `node_channel` and its test (the test was changed together with the code; the RED here is the KeyError on the real file, not a separate pytest run);
  (b) the gate G-T80b as pre-set FAILED (section 4.3); the post-hoc kinematic statistic of section 5.2 and the imposed-twist check of 5.1 were added AFTER seeing it (tests RED `tests_red4.out` 3 failed, `tests_red5.out` 1 failed; GREEN `tests_green.out` 35 passed); the rebuild numbers did not change between run 2 and run 4 (same values).

### 4.3 Gates, exactly as pre-set (section 3.3)

| gate | value | limit | result |
|---|---|---|---|
| **G-B4'** (i) D2 / D3 of the full rebuild against the channels' own | D2 **-0.0010 pp**, D3 **+1.1e-6 pp** | 0.05 pp | **PASS** |
| **G-B4'** (ii) each rebuilt value against its channel (flex torque / thrust, rigid torque / thrust) | **-0.00043 % / +3.0e-6 % / +0.00062 % / +1.8e-6 %** | 0.05 % | **PASS** |
| G-T80a field identity | 6.3e-14 deg | 0.005 deg | PASS (section 1.1) |
| **G-T80b** artefact absent, lambda of T44 as pre-set (raw) | flex **-2.717**, rigid **-0.467** | < 0.05 in absolute value | **FAILED (both)** |
| G-T80c control: rigid twin against T44 `ref_loose010/rigid` (thrust / torque / power) | 0.0 % / 0.0 % / 0.0 % (to the printed digits) | 0.01 % | PASS |
| health (T44 V3), relative std / last-vs-previous-revolution drift of `RtAeroFxh`, `RtAeroMxh` | flex 0.0056 % / 3e-6 %, 0.0031 % / 4e-5 %; rigid 0.0068 % / -5e-5 %, 0.0083 % / -3e-5 % | 0.02 % | PASS |

* **G-B4' passes at 6e-4 %** (T68 failed at 0.4-0.6 pp with the span-step weights): the rebuild of OpenFAST's own `RtAeroMxh` / `RtAeroFxh` from its own node outputs is reproduced when the element length is the distance between the reference node positions
  (section 2) and the distributed pitching moment is included. The reconstruction is therefore independently reproduced and the by-hand D (secondary) is read.
* **G-T80b FAILED as written.** By section 3.3 the primary D is therefore REPORTED but NOT READ against the windows of 3.2. The diagnosis (by definition, section 5.2) follows; it does not erase the failure.

### 4.4 Values (rotor, last-revolution window means; flexible twin = AeroDyn on OUR mean field of run 11790528, N20; rigid twin = reference geometry; both ModCoupling 1, DT 0.01)

| | thrust MN | torque MN m | power MW |
|---|---|---|---|
| flex, OpenFAST channels (`RtAeroFxh`, `RtAeroMxh`, `RtAeroPwr`) | 2.220199 | 19.345184 | 15.315222 |
| rigid, channels | 2.483818 | 20.063682 | 15.884043 |
| flex, rebuilt full (forces + distributed moment) | 2.220199 | 19.345101 | |
| rigid, rebuilt full | 2.483818 | 20.063806 | |
| flex, rebuilt forces only (OUR nodal definition) | 2.220199 | 19.366725 | |
| rigid, rebuilt forces only | 2.483818 | 19.972885 | |

The distributed aerodynamic moment adds +0.455 % to the rigid torque and -0.112 % to the flexible one (`torque_full / torque_force - 1`).

### 4.5 D (flexible minus rigid, pp of rigid; power = Omega torque, so D1 = D2)

| definition | D1 = D2 | D3 |
|---|---|---|
| **PRIMARY**: OpenFAST's own channels, AeroDyn on OUR field (this task) | **-3.5811** | **-10.6135** |
| rebuilt full (the gate quantity) | -3.5821 | -10.6135 |
| **SECONDARY**: rebuilt by hand, forces only at the node positions (OUR nodal definition) | **-3.0349** | **-10.6135** |
| definition spread (primary - secondary) | -0.5462 | 0 (thrust has no moment term) |

Stored numbers for the same rows (N20, run 11790528 unless stated; nodal definition for ours; sources in section 3.2): ours V0 (replay of the same field through our BEM, T68 3.4) D1 = D2 -4.3574, D3 -11.1513; T65's own run values D1 -4.3363, D2 -4.3355, D3 -11.1594;
ours V0 without the nodal lever offset (L176 e, D2) -4.7380; V5 (OpenFAST's deformation through our chain) -5.0607 / -12.0772; q0 (OpenFAST on its own deformation, own channels) -3.9618 / -12.1715; loose-coupled DT 0.01 control -3.9612 / -12.1726;
our chain with the load direction following the deformed blade (V0f, post hoc of T68 3.4, N20, same field) D1 -2.4626, D3 -10.6714.

### 4.6 The pre-set reading (section 3.4)

* Gate G-T80b failed -> **the pre-set reading is NOT issued** (section 3.3): the primary D is not classified under the stop rule. Nothing in the study's stop rule ("stop coupled runs for D1 / D2", "audit the instrument") is triggered by this task as it stands.
* For information, `classify_reading` on the numbers (what the rule would say, if G-T80b were not failed): **primary** D1 -3.5811 -> **UNRESOLVED** (0.321 from -3.26, limit 0.25; 0.779 from -4.36, limit 0.2); D3 -10.6135, 0.637 from -11.25: **outside** the aero window [-11.45, -11.05].
  **Secondary** D1 -3.0349 -> **AERO_OR_DEFINITION** (0.225 from -3.26); D3 -10.6135: outside the window. The two definitions fall in different branches (as section 3.4 item 4 said it would be reported).

## 5. Post-hoc analysis (written after the numbers of section 4 were seen; labelled POST HOC; nothing in sections 1-3 or 4.3 is changed)

### 5.1 The imposed field reached AeroDyn (information, no gate)

AeroDyn's own node twist `Theta` of the flexible twin minus the rigid twin's equals the imposed `tw_ad` to **0.00029 deg** at the worst node (`field_imposed_Theta`); the node cone angle `Curve` at the tip is 12.417 deg flexible against -5.741 deg rigid
(imposed `BlCrvAng` tip 12.40 / -5.77 deg), `Toe` <= 0.002 deg in both.

### 5.2 Why G-T80b failed, by definition, and the artefact statistic net of the kinematics of the node's position

* The pre-set statistic is T44's `lambda = median over r/R >= 0.3 of (STVz / -STVy) / (Omega DT / 2)`. T44 measured it on SWEEP-FREE twins (`nosweep_ch`: it zeroed the reference sweep column for exactly this reason, T44 S5 / S6). A node at sweep offset `y` moving rigidly with the rotor has,
  in the annulus frame (cone `c`), `STVy = -Omega z` and `STVz = Omega y cos(c)` (velocity `Omega x p = Omega (0, -z, y)` in the `p` system), so the ratio is `y cos(c) / z / (Omega DT / 2)` WITHOUT any time-step artefact. These twins carry a reference sweep of -0.43 .. +0.09 m and the flexible one a further edge
  displacement of up to -1.42 m: the pre-set statistic was ill-posed for them (my omission when pre-setting it; it is not a physical failure, but it is a failure of the pre-set as written and is reported as one).
* POST HOC statistic, `artefact_check_kinematic` (tested): `lambda_net = median(lambda_node - kinematic_node)`. Measured **flex: raw -2.7170, kinematic -2.7155, net -0.0022; rigid: raw -0.4672, kinematic -0.4646, net -0.0026** (limit 0.05; T44's loose-coupled sweep-free twin: -0.003; tight coupling: 0.99).
  The raw ratio is the rigid-body sweep kinematics to 0.002-0.003 in both twins; the half-step artefact (`epsilon = Omega GammaPrime`, tight coupling) is absent at the level T44 measured for loose coupling. This statistic was introduced after G-T80b failed and its limit (0.05, T44's own) is unchanged; whether it replaces G-T80b is the parent's / the user's decision.
* Conditional reading (if the post-hoc statistic is accepted as the artefact gate): section 4.6's "for information" classification stands: **primary UNRESOLVED**, secondary AERO_OR_DEFINITION, D3 outside the window in both.

### 5.3 Arithmetic on the numbers of 4.4 / 4.5 and the stored ones (differences, no mechanism asserted)

| AeroDyn on OUR field minus | D1 = D2 (pp) | D3 (pp) |
|---|---|---|
| our BEM chain on the same field (V0, nodal), against the PRIMARY (channels) | +0.776 | +0.538 |
| our BEM chain on the same field (V0, nodal), against the SECONDARY (forces only) | +1.322 | +0.538 |
| OpenFAST on its own deformation (q0, own channels), against the PRIMARY | +0.381 | +1.558 |
| our chain with the follower load direction (V0f, post hoc of T68 3.4), against the SECONDARY (D1) / thrust (D3) | -0.572 (-3.0349 vs -2.4626) | +0.058 (-10.6135 vs -10.6714) |

* Same swap of deformation, ours -> OpenFAST's: our chain moves D3 by -0.926 pp (V0 -> V5), AeroDyn by -1.558 pp (this task -> q0): AeroDyn's thrust delta is 1.68 times as sensitive to the deformation as ours on this pair. D1: -0.703 (ours, nodal) against -0.381 (AeroDyn, own channels; definitions differ by the 0.55 pp spread).
* D3 is the same in every definition (thrust has no lever and no moment): AeroDyn on our field gives -10.6135 against ours -11.1513 on the same geometry, i.e. the thrust delta is less negative by 0.54 pp in AeroDyn; the stored follower-load-direction replay of our chain (V0f, T68 3.4 post hoc) gives -10.6714, 0.06 pp from AeroDyn's.
  This is an observation of coincidence between two stored/measured numbers, not a shown mechanism (the load direction of AeroDyn's node forces is normal to the deformed blade; production's is fixed).
* The 0.546 pp spread between OpenFAST's own D1 and the forces-only D1 is the distributed aerodynamic moment: AeroDyn's `RtAeroMxh` includes it, our nodal definition (T65 `nodal_resultants`: `torque = sum z' F_x - sum x' F_z`, forces only) does not. It is of the size of the -1.10 pp residual's half; it is a property of the definition, measured here on AeroDyn's own loads.
* The secondary D1 sits against V0 with the shell's nodal lever offset (+0.4025 pp, the shell's linear node positions lack the second-order shortening, L176 (e)) while AeroDyn's node positions here carry it (they are the BEM's `r_def`): the secondary-against-V0 difference (+1.322) contains that offset; against V0 without it (-4.7380) it would be +1.703.

## 6. NOT SHOWN

1. That G-T80b (pre-set) is satisfied: it is not; only the post-hoc net statistic is (section 5.2).
2. AeroDyn node positions as an OpenFAST OUTPUT (v5.0.0 has none); BeamDyn's residual displacement (stiffness x 1000) is not in the rebuilt positions (the rebuild nevertheless closes to 6e-4 %, which bounds its effect on torque and thrust).
3. That the -1.10 pp residual is "aero response" or "definition" separately: D1 primary against secondary spread (0.546 pp) is the moment term only; the remaining +1.32 pp between AeroDyn's forces and our nodal forces on the same geometry is not split (load direction, polars, tip / hub loss, UA, BEM_Mod 1 against CCBlade, the shell lever offset all remain candidates).
4. Any statement about OpenFAST fed OpenFAST's own deformation in the forces-only definition: its node outputs were not stored (T68 3.5); q0 exists only in OpenFAST's own definition.
5. Mesh convergence: N20 only; the field is one mean field (four snapshots) held fixed; the twin has no dynamics.
6. That our BEM's rigid carries the same reference sweep as the twin (not re-verified, section 3.5).
7. Independent verification and native review of the tool `tools/l5tw_t80_reverse_swap.py` and of these numbers: none.

## 7. Files, commands (all from `/scratch/leahk/eduardo.donestevez/fem-shell`)

* Tool `tools/l5tw_t80_reverse_swap.py`; tests `tools/tests/test_l5tw_t80_reverse_swap.py` (35 passed: `scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t80_reverse_swap.py -q -p no:cacheprovider`, TMPDIR `$SCRATCH/tmp/l5_t80`); scripts `scripts/slurm/l5_t80_field.sbatch`, `scripts/slurm/l5_t80_run.sbatch`.
* Products: `field.json`, `decks.json`, `rebuild.json`, `rebuild_run{1..4}.out`, `tests_{red,red2,red3,red4,red5,green}.out`, job logs `job-l5t80_{field,run,run2}-<jobid>.out`; scratch `$SCRATCH/l5_twoway/t80/{flex,rigid}/` (about 125 MB each of `run.out`), `$SCRATCH/tmp/l5_t80/` (small scripts and logs).
* Order: `sbatch scripts/slurm/l5_t80_field.sbatch` (11793458) -> `scripts/aeroenv.sh python tools/l5tw_t80_reverse_swap.py decks` -> `sbatch scripts/slurm/l5_t80_run.sbatch` (11793467 failed on flex, 11793475 both) -> `scripts/aeroenv.sh python tools/l5tw_t80_reverse_swap.py rebuild`.
