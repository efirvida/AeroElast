# L5 T58 (S5, S11; odd/tasks/l5-two-way.md T58): opt-in follower load direction of the BEM-FSI force projection (`bem.deformed_load_direction`)

Written 2026-12-16 BEFORE the key exists and BEFORE any number of it is measured. Sections 1-6 are the pre-set text; section 7 (results) is appended after the measurements and the pre-set text is not changed afterwards.
User decision (L152, verbatim option): "Abrir tarea: cargas seguidoras (Recomendado)" -- "Primero medir la resultante axial del run T51 para confirmar; después implementar, opt-in, solo la rotación de la dirección de carga con la pendiente deformada (sin reconstruir el proyector), verificar convergencia y repetir el acoplado N20. L5 sigue abierto hasta leerlo."
Step 1 (measure the axial resultant of T51) is T57 / L153: +36.42 kN against OpenFAST -83.65 kN (the code reading is confirmed on the number; T57's own slab gates G3 / G3b failed and its verdict was withheld; the parent used the resultant).

## 0. What was read before this text (disclosure)

`odd/tasks/l5-two-way.md`: header, Specs S1-S19 (S5, S7, S11 bind), the T57 / T58 / T59 lines, L151, L152, L153. `logs/l5_twoway/t52/README.md` 4.5-4.8, `logs/l5_twoway/t57axial/README.md` (whole). `src/aeroelast/solvers/bem/force_projection.py` (`_strip_load_normal`, `_strip_prebend_cone`, `ccblade_prebend_cone`, `project`),
`src/aeroelast/solvers/bem/fsi_participant.py` (`_compute_deformed_prebend`, `_compute_deformed_presweep`, `_rebuild_bem_solver`, `_compute_forces` and its comment on why the projector is not rebuilt: 39 of 500 windows against 500 of 500, `odd/tasks/coupled-divergence.md` #19),
`src/aeroelast/solvers/bem/engine.py` (the CCBlade hand-off), CCBlade's own `defineCurvature` (`.sources/build/ccblade/ccblade/src/bem.f90:166-207`).
NOT seen before this text: any load, resultant or health number produced with the key (it did not exist).

## 1. Mesh and run configuration (AGENTS rule 9)

Every coupled number of this task is on the N20 chord-scaled mesh of run 11786724 (T51): `GmshBladeMesh`, windIO v2 `IEA-15-240-RWT.yaml`, `skin_reference mid`, `chord_divisions 20`, `span_aspect 1.0`, `h_range [0.05, 0.25]`, `web_min_thickness 0.001`, `min_band_elements` code default 2,
coupling node set `allOuterShellNods` (33091 coupling nodes; 38485 nodes in the solid `fields.vtu`), `bem: precone -4, cone_structure true, hub_radius 3.97, tilt -6, shear 0, structural_velocity on, deformed_twist / radius / precurve / presweep true`, rotor 7.56 rpm, dt 0.01 s, coupling limit 1e-6, gravity off.
Convergence evidence of the follower-load effect with the mesh: none (N20 only, as T51 / T57). The numbers are reference-vs-new on the same mesh, not a convergence claim. The reference of the coupled comparison is run 11786724 itself, never a different mesh.

## 2. The angle (precise definition)

Frame. The projector's frame is the coned blade frame: `span = _span_dir` and `n0 = _rotor_normal_dir` are the span and the downwind normal of the structure ALREADY coned by the fixed precone (`bem.cone_structure`); `Tp` rides `_rotor_tangential_dir` (edge). CCBlade's `(r, precurve)` are the two coordinates of the axis in that same coned frame
(`x_az = -r sin(precone) + precurve cos(precone)`, `bem.f90:187`: the precone is a rotation of the segment vector, carried by `span`/`n0`; only the part from `precurve` is left to compute).
Angle. `a_k = ccblade_prebend_cone(r, prebend, hub_radius, tip_radius)[k]`: the prebend part of CCBlade's cone angle at strip `k`, the mean of the two adjacent secant angles `atan2(d prebend, d r)` of the path `[Rhub, r_1 .. r_n, Rtip]`, positive toward the downwind normal `n0`.
Today (`_strip_prebend_cone`) it is evaluated ONCE on the reference blade, `n_k = cos(a_k) n0 - sin(a_k) span`.
With `bem.deformed_load_direction: true`, per BEM call it is evaluated on the arrays the rebuilt BEM was handed: `a_k^def = ccblade_prebend_cone(deformed_aero.r, deformed_aero.prebend, deformed_aero.hub_radius, deformed_aero.tip_radius)[k]`, where `deformed_aero.prebend` = reference prebend + strip-mean `u . n0` (the deformed precurve) and `deformed_aero.r` the deformed radii (axial shortening included),
i.e. exactly the `r, precurve, Rhub, Rtip, precurveTip` CCBlade holds (CCBlade's cone is built from those only). The load normal of strip `k` is then `n_k^def = cos(a_k^def) n0 - sin(a_k^def) span`.
No double counting: `a_k^def` REPLACES `a_k` (the reference prebend slope is inside `a_k^def` because the fed prebend is reference + displacement; the displacement is not added to `a_k` on top), and the fixed precone is not in the angle at all (it is in `span`/`n0`). At zero displacement `a_k^def = a_k` exactly (same function, same arrays); that branch of `_compute_forces` does not even call it.
Only the load normal rotates: `Tp` stays on the rotor tangential, the strip grid, weights, widths, aerodynamic-centre arm and pitching-moment axis are the reference ones (projector not rebuilt). The AC-lever couple `-ac_offset x F_strip` follows the force by construction (it is computed from the strip force) -- stated, not a second rotation.
FLAP PLANE ONLY, and this is a deviation from the task text, with its reason: the task names "the edge-plane slope from the deformed presweep when that channel is on". CCBlade's cone angle (`defineCurvature`) is built from `x_az, z_az` only; `presweep` (`y_az`) never enters it, so `Np` normal "to the deformed blade as CCBlade computed it" is a flap-plane statement, and `Tp` is in-plane by CCBlade's definition.
The T52 static test H4d (flap AND edge rotation) moved the applied Fy 1.3 % away from OpenFAST while H4e (flap plane only) reproduced all three applied force components within 0.63 %. The edge-plane rotation is therefore NOT implemented; it would be a separate, evidence-led key.
The key needs `deformed_precurve: true` (else the BEM was not given the deformed curve and there is nothing for the load to follow): construction raises `ValueError` otherwise. `_strip_structural_velocity` keeps resolving the structural velocity on the reference load normal (unchanged; not part of this key).

## 3. Tests (test-first; observed RED then GREEN; `tests/validation/bem/test_deformed_load_direction.py`)

(1) rigid body: a blade rigidly rotated about the root in the flap plane by `b` (the first-order field + the participant's shortening, as `test_deformed_precurve.py`) gets `a^def - a_ref = b` to `O(b^3)` (tolerance `2 b^3`) and the strip's applied force direction rotated by that angle; the key-off direction misses it by `b`.
(2) closed form: a prescribed parabolic flap deflection `u(z) = c z^2` on a straight blade: `a_k^def = atan(2 c z_k / (1 - ...))` against the secant slope CCBlade forms; the interior-strip tolerance is the secant-vs-tangent difference `O(c^2 dz^2)` written in the test.
(3) key off or absent: bit-identical (`assert_array_equal`) forces to the unchanged call, and the projector is called with the one-argument signature of HEAD.
(4) signs in CCBlade's own frame (T45 precedent): the strip's net `Np` force is perpendicular to the tangent that CCBlade's own `definecurvature` returns for the DEFORMED rotor the rebuilt BEM holds (sign flipped to the shell's, as `test_load_frame_local_tangent.py`); a downwind deflection turns the load toward the ROOT (axial component negative toward the tip).
Plus: `deformed_load_direction` without `deformed_precurve` raises; the key exists in `BEMConfig` with default `False`.
PRESERVE: SHA-256 differential of participant records (Np, Tp, thrust, torque, power and the projected nodal forces) of the working tree with the key absent and `false` against a `git archive HEAD` copy in a `mktemp -d` directory (`tools/l5tw_t58_preserve.py`), as T50 / T54 did; and the existing suites `tests/validation/bem/`, `tests/bem`.

## 4. Independent check against the reference: the root axial resultant on the stored time-mean deformed state of run 11786724

Tool `tools/l5tw_t58_axial.py` (reuses `tools/l5tw_t57_axial.py` and T52's `bin_rows` / `row_resultants` chain: same frame, Fxr flap, Fyr edge, Fzr axial toward the tip, kN, one blade, aerodynamic loads only).
State: the four-snapshot (54 / 56 / 58 / 60 s) mean displacement `U` in the rotor frame of run 11786724 (the T51 read; `means.npz` bookkeeping as T57 G0). Production participant built from the run's own `case/fluid.yaml` (as `tools/l5tw_t5_rigid.py` builds it), the stored coupling nodes matched to the participant's nodes by reference coordinate (abort if any match is farther than 1e-9 m).
Loads: `BEMFSIParticipant._compute_forces(U)` at each of the four snapshot azimuths (the angle of `rotor_performance.csv` at the snapshot time), key off and key on, arithmetic mean of the four force fields (as the stored mean cancels harmonics 1-3). Structural velocity is not passed (the stored `VEL` field is not the strip-mean the run used at that sub-iteration): stated; it enters key off and key on equally.
Gate G-off (bookkeeping, a precondition of the reading): the key-off offline resultant against T57's stored one (738.12, -96.72, +36.42 kN): Fxr and Fyr within 1 %, Fzr within 3 kN; if it fails, the reading below is WITHHELD and the offline state is reported as not representative.
**Pre-set reading** (the user's, copied): with the key on, the root axial resultant Fzr within 10 kN of OpenFAST's -83.6 kN (-93.6 .. -73.6 kN) AND Fxr, Fyr each within 1 % of the key-off values => MET. Otherwise the miss is reported, nothing is tuned.
Prediction on file (T57 6.1, one pass, not a measurement of a follower run): -79.1 kN. The three components (key off / key on / OpenFAST `RootApplied` R0 724.01, -98.50, -83.65) are printed side by side.
Note: the Fxr criterion is against key off, not against OpenFAST (the T52 H4e follower rows had Fxr within 0.17 % of OpenFAST while production's is +1.9 % above it, a separate gap).

## 5. Inherited open item (L153): the per-slab scatter of the applied load direction (14 of 211 slabs, up to 2.09 deg at z = 113.24)

T57 binned the nodal forces per 0.5 m slab; the projector applies force per STRIP (strip width about 2.4 m, rings grouped whole into the strip of their mean span). Strip-level check (same tool, stored `F_AERO` four-snapshot mean, strip membership = the participant projector's `_strips[k].node_indices` on the matched nodes): per strip, resultant of the nodal forces in the BD frame, `alpha_k = atan2(-Fz, Fx)`, against `a_k` (`_strip_prebend_cone`).
Pre-set reading: if `max_k |alpha_k - a_k| <= 0.05 deg` over the strips whose flap force is >= 5 % of the largest, the slab scatter is EXPLAINED as binning (the projector conserves the strip force and its direction exactly; slabs cut the strips' nodes, and the minimum-norm / wall-flow couple distribution puts opposite-sense force on neighbouring slabs of one strip, which cancels in the strip sum); if larger, it is reported UNEXPLAINED with the strip numbers.
Supporting evidence of the same reading, offline (no stored data): the projector's own output for the key-off state, binned per slab and per strip, reproducing a slab scatter of the order seen and none at strip level.

## 6. Convergence (the reason the old attempt was abandoned): short coupled N20 run with the key on

Generator `scripts/slurm/l5_t24_tight.sbatch` with a new variable `FOLLOW` (`true` writes `deformed_load_direction: true` on the line after `deformed_presweep`/`deformed_precurve`; unset or `false` writes nothing, case files byte-identical to T51's: checked by DRY generation and `cmp`). T51 recipe unchanged (`WF=false SV=true KGU=false CONVLIM=1e-6 N=20 CONE=true`), `MAXT=10` (10 s = 1000 windows), snapshot = a copy of the working tree `src` (not a commit: the parent commits later) with the T34 `.so` (md5 8d1ae33a; `crates/` unchanged).
Reference span: windows 1..1000 (t <= 10 s) of run 11786724 (`precice-Solid-iterations.log`, `bem_fsi_results/bem_report.csv`), read by `tools/l5tw_t58_health.py` (the iteration-log parse and non-finite count of `logs/l5_twoway/t28/health_early.py`; the growth measure of `logs/l5_twoway/t22/health.py`: max |U| over the last 5 s / over the previous 5 s, computed on the SAME span for both runs: on a 10 s run from rest it is a start-up number, not the 60 s steady one, so only the comparison is read).
Reported: converged windows / total (a window converged = the iteration count below the 30 cap and the convergence flag 1), preCICE coupling iterations per window (mean, max, windows at the cap) against the same windows of the reference, non-finite cells and nan/inf log lines, the growth measure for both.
**Pre-set**: all windows converged AND mean iterations per window <= 1.5 x the reference's mean over the same windows AND zero non-finite values => HEALTHY. Anything else => reported as measured, the T59 long run is NOT submitted. A job that ends other than COMPLETED 0:0 is not read as healthy.
If and only if healthy: T59 is PREPARED (sbatch, README with its own pre-set reading modelled on `logs/l5_twoway/t51/README.md` section 2 with reference run 11786724, read script) and the exact one-line submit command is reported for the parent to run after committing; the writer does not submit it.

### 6.1 Disclosure written before any iteration log of the key-on run was opened (job 11788981 was running)

Reading the reference's own iteration log (`precice-Solid-iterations.log` of run 11786724, needed to define the span) showed, BEFORE the key-on run was read: over the 6000 windows the reference has ONE window that hit the cap (window 44, 30 iterations, `Convergence` 0), and the other 5999 converged; mean iterations per window 5.79 over 60 s and **6.417 over windows 1..1000** (max 30, that window 44).
The pre-set of section 6 is NOT changed: a key-on window that does not converge counts against "all windows converged" whether or not the reference had one at the same place. The read prints, for information next to the strict verdict, which windows of the key-on run did not converge and whether window 44 is among them; the strict verdict is the one of section 6. The iteration comparison uses the reference mean 6.417 over the same 1000 windows (threshold 1.5 x 6.417 = 9.63).
Also noted for the axial reading (section 4): the tool's band is OpenFAST's stored -83.65 kN +- 10 kN (-93.65 .. -73.65 kN), the "-83.6" of the text being the same number rounded.

## 7. Results (appended after the measurements)

Written 2026-12-16 after the measurements; the pre-set text above is unchanged except the appended 6.1 (written before the key-on run's iteration log was opened).

### 7.1 What was implemented (Python only; `crates/` untouched)

Key `bem.deformed_load_direction` (default `false`; `BEMConfig` field; refused with `ValueError` at construction without `deformed_precurve: true`). `ForceProjector.project(bem_result, prebend_cone=None)` and `_strip_load_normal(k, prebend_cone=None)` take the per-strip angle; `BEMFSIParticipant._compute_deformed_load_cone(deformed_aero)` =
`ccblade_prebend_cone(deformed_aero.r, deformed_aero.prebend, deformed_aero.hub_radius, deformed_aero.tip_radius)` (section 2); `_compute_forces` passes it only with the key on (the key-off call is the one-argument call of HEAD). Generator variable `FOLLOW` in `scripts/slurm/l5_t24_tight.sbatch` (default off, nothing written). Evidence: `case_diff_vs_t51.txt`: with `FOLLOW` unset the three case files of the T51 recipe are byte-identical to run 11786724's; `FOLLOW=true` adds exactly one `fluid.yaml` line.

### 7.2 Tests (test-first)

- RED, `tests/validation/bem/test_deformed_load_direction.py` before any code: `11 failed` (missing key, `follower_load_direction_enabled`, `prebend_cone` argument, `_compute_deformed_load_cone`). GREEN: `11 passed` after the code (one tolerance fixed after its first run: the rigid-body participant test measured a residual of 1.7e-5 rad at b = 0.02, 0.043 b^2, so the bound is `0.1 b^2`, stated in the test with its reason; the key-off test compares against the same `rpm` conversion `_compute_forces` makes). The signs are pinned against CCBlade's own `definecurvature` on the deformed rotor (T45 precedent) and a downwind deflection turns the load toward the root.
- `tools/tests/test_l5tw_t58_axial.py`: RED = collection error (module absent), GREEN 10 passed (one test edge corrected, OpenFAST's stored -83.65 vs the rounded -83.6). `tools/tests/test_l5tw_t58_health.py`: 3 passed; NO RED run was observed for this file (module and tests were written in one step) -- stated, not claimed.
- PRESERVE: `tools/l5tw_t58_preserve.py`: 24 records (key absent and false, precurve on and off, three displacement fields, two azimuths; SHA-256 of Np, Tp, thrust, torque, power and the projected nodal forces) on `git archive HEAD src` (scratch copy) against the working tree: **24 of 24 identical** (`preserve_head.json`, `preserve_tree.json`; absent and false equal each other, and 10 distinct digests prove the records are not constant). The HEAD src equals 7735daa5's (`git diff --stat 7735daa5 c227ad32 -- src` empty).

### 7.3 Axial resultant on the stored time-mean state (job 11789012, `axial.json`, README section 4 applied as written)

Participant of run 11786724's `case/fluid.yaml` (33091 coupling nodes matched to the 38485 stored nodes, max distance < 1e-9 m), four-snapshot mean `U`, four azimuths, structural velocity not passed. Root resultant, kN, time mean (frame of section 4):

| | Fxr | Fyr | Fzr |
|---|---|---|---|
| T51 stored (T57) | 738.12 | -96.72 | +36.42 |
| offline key off | 738.127 | -96.694 | +36.417 |
| **offline key on** | **733.952** | **-96.694** | **-80.381** |
| OpenFAST `RootApplied` R0 | 724.01 | -98.50 | -83.65 |

G-off PASS (key-off offline against stored: Fxr +1.6e-5, Fyr -2.3e-4 relative, Fzr +0.001 kN). **Reading: MET.** Fzr(on) = -80.38 kN is 3.27 kN from OpenFAST's -83.65 kN (band 10 kN); Fxr -0.566 % and Fyr 0.000 % of the key-off values (limit 1 %). T57's one-pass prediction was -79.12 kN; measured -80.38. This is a static evaluation on the state reached WITHOUT follower loads (a follower run deflects further); its remaining distance to OpenFAST's Fxr (+1.4 % above) is untouched by this key.
Information, not a reading: the same offline evaluation moves thrust +0.54 % and torque +0.33 % (key on against key off).

### 7.4 The slab scatter of L153: EXPLAINED as binning (pre-set reading of section 5)

Strip level, stored four-snapshot mean `F_AERO` on the projector's own 53 strips (47 judged, flap force >= 5 % of the largest): max |alpha_k - a_k| = **1.4e-7 deg** (limit 0.05): the strip force is applied exactly along the reference load normal. The same slab binning as T57 reproduced offline from the projector's key-off output: max 2.0916 deg, 14 slabs over 0.15 deg (T57 on the stored loads: 2.09 deg, 14 slabs; stored recomputed here 2.0918 deg), and strip level of the offline output 5.5e-14 deg.
So the 14 / 211 slabs are a property of cutting strips (median width 2.39 m) into 0.5 m slabs: each strip's resultant has direction a_k to round-off, the force distribution inside a strip (minimum-norm / wall-flow realisation of the force and of the couple `M_ac - ac_offset x F`) puts different shares on neighbouring slabs, and the sum over the strip cancels. NOT isolated: which term of the distribution (couple vs the min-norm force field) produces the slab-level share; that was attributed by size in T57, and this check shows the strip level is exact, not which distribution term.

### 7.5 Short coupled run (job 11788981, `health.json`; section 6 applied as written)

Run `$SCRATCH/l5_twoway/t58/n20_sv_tight10_follow_kgu_false-11788981`, COMPLETED 0:0, 1:02:47, partition sequana_cpu `--nodes=1 --ntasks=8`, code = a copy of the working tree `src` on c227ad32 (snapshot taken before a docstring-only edit of `force_projection.py`), T34 `.so` md5 8d1ae33a, in-job proof OK (imports from the snapshot, key reaches the config). N20 mesh lines identical to T51's (mesher printed by the job). Case = T51's with the one line, `max-time 10`.
Against windows 1..1000 of run 11786724:

| | key on (new) | reference | |
|---|---|---|---|
| windows | 1000 | 1000 | |
| converged (flag 1, below the 30 cap) | **998 / 1000** | 999 / 1000 | |
| windows at the cap | 2 (windows 30 and 42) | 1 (window 44) | |
| coupling iterations per window, mean | 6.313 | 6.417 | ratio 0.984 (limit 1.5) |
| max iterations | 30 | 30 | |
| non-finite cells / nan-inf log lines | 0 / 0 | 0 / 0 | |
| max-U growth, last 5 s over previous 5 s of the 10 s span | 0.99980 | 1.00098 | start-up span: only the comparison is read |

Windows 46..1000 all converged in both runs (the three cap hits are in the first 45 windows, the start-up transient from rest); after window 100 the mean is 5.88 against 6.01, max 10 in both.
**Verdict under the pre-set rule: NOT HEALTHY** -- the pre-set required ALL windows converged; two did not (the reference itself has one, window 44, section 6.1). Iterations, NaN and growth would pass. As pre-set, the long run is NOT prepared or submitted by this task: `scripts/slurm/l5_t58_run.sbatch` and the `FOLLOW` generator variable make a T59 wrapper a copy with `MAXT=60`; the decision whether 998 / 1000 with all misses in the start-up transient is acceptable is the parent's / user's, not taken here.
Information, not a reading (10 s, not settled): at window 1000 tip flap 13.658 m against 13.928 m of the reference (-0.270 m, -1.9 %; the T52 4.8 static-twin estimate was -0.27 m), tip edge (|Tip Disp X|) 1.4125 against 1.4008 m (+0.8 %), thrust -0.012 %, torque +0.14 % (max over the 1000 windows of |d|: tip flap 2.0 %, thrust 0.6 %, torque 8.4 % during the start-up).

### 7.6 NOT shown

The coupled 60 s result with the key on (T59 not run); mesh convergence of any number (N20 only); the effect on E1 tip edge, flex-minus-rigid deltas and S5 verdicts; the structural-velocity direction (still the reference normal); the edge-plane slope (not implemented, section 2); the fixed point of the follower deflection (axial check uses the state without follower loads); a repeat of the short run to see whether the cap hits at windows 30 / 42 move (one run only); the isolated term of the slab-level distribution (7.4).

### 7.7 Checks run on the working tree

- `tests/validation/bem` + `tests/bem` (job 11789005, sequana_cpu `--ntasks=4`, COMPLETED 49:03; the first attempt, job 11788980 on sequana_cpu_dev, hit its 19 min limit and left no output): 350 tests collected (job 11789075); **4 failed, every one named in `scripts/known-red-full.txt`**: `test_force_projection_load_frame.py::{test_normal_load_rides_the_rotor_plane_normal, test_tangential_load_rides_the_rotor_plane_tangential, test_load_direction_does_not_follow_the_section_twist}` (lines 43-45) and `test_wall_flow_activation.py::test_without_the_property_map_every_strip_falls_back` (line 37). The job's own `grep -v PASSED` removed the final `N passed` summary line from its log, so the passed / skipped split of the other 346 is NOT counted; no other failure line exists in the log.
- `scripts/check.sh quick` (job 11789055): `pytest: 75 passed, 1 xfailed`, `mesh-size OK`, exit 0 (its ruff step reports issues in 17 changed files of the shared tree; `ruff check` on this task's src / test / tool files alone: All checks passed, after fixing 3 lint findings in `tools/l5tw_t58_axial.py` -- two unused variables and a `zip` without `strict` -- made after the axial job ran, behaviour unchanged, its 10 tests re-run). T58 tool tests 13 passed.
- Not run: the full suite (`scripts/check.sh full`), as the table of AGENTS.md asks only for the quick gate plus the matching reference tests for a change of this kind; the 60 s coupled run (T59).

## PARENT'S DECISION on the short-run health (2026-12-16; recorded as a decision, NOT as a pass of the pre-set reading of section 6)

The pre-set rule of section 6 ("all windows converged") is FAILED by the key-on run (998 / 1000) and equally by the reference run 11786724 over the same span (999 / 1000, window 44): the rule asked for more than the reference delivers. The unconverged windows of both runs are in the start-up transient (windows 30 and 42 against 44, all before window 46), the iterations per window are lower with the key on (mean 6.313 against 6.417), the NaN count is 0 and the growth measure is 0.9998 against 1.0010. On that basis the parent authorized the long run (T59, `logs/l5_twoway/t59/`); the T59 reading is gated by its own health check (the T51 one, `logs/l5_twoway/t59/README.md` section 2 (iv)), not by this one. The verdict "NOT HEALTHY" of 7.5 stands as the outcome of the pre-set rule as written.
