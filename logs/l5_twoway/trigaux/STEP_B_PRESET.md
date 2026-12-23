# T118 / T114 Step B pre-set: our shell + CCBlade (N20 and N30, coupled) at the Trigaux point, rows TG1-TG7 against the paper AND against our OpenFAST 0R

**STATUS: DRAFT until the hash line exists, then FROZEN.** The sha256 and the time are in `logs/l5_twoway/trigaux/step_b/preset_sha256.txt` and `preset_time.txt` (convention of `logs/l5_twoway/t107/` and `step_a/`). Written 2026-12-23 BEFORE any number of OUR shell at this operating point exists:
no coupled run, no smoke, no rigid-twin evaluation of ours has run (section 2 lists what did run, honestly). After the hash this file is never edited; a post-freeze code fix or a clarification is an addendum (`STEP_B_STATUS.md`) and never moves a rule, band, gate, case or reference.
Specs: S20 (user L249: "Sí, N20 y N30"; "Implementar el vector inclinado"; "Entran en la aceptación de L5"; "Paper y OpenFAST 0R, ambos"), S5, S6 (`odd/tasks/l5-two-way.md`). Tasks T117 (done in this unit), T118.
Source of the references: Trigaux, Chatelain, Winckelmans (2024), Wind Energy Science 9, 1765-1789, doi 10.5194/wes-9-1765-2024 (draft `logs/l5_twoway/trigaux/README.md`, NOT edited) and our OpenFAST v5.0.0 of Step A (`STEP_A_PRESET.md`, `STEP_A_RESULT.md`, frozen, NOT edited) plus the 0R rigid twin of this unit (section 3).
Mesh statement (AGENTS physics discipline 9, stated before any number): every shell number is the gmsh chord-scaled mesh `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=N span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001` (params `h_range [0.05, 0.25]`, `coupling_node_set allOuterShellNods`) at N = 20 and N = 30, the generator of the production runs; no environment variable reaches the mesher (`core/mesh`, `cli/run_bem_fsi` read no `os.environ`; the job prints `env | grep -E '^(V2_BLADE|GMSH|IEA15|MESH)'`). Convergence evidence for a quantity at THIS point is the N20-N30 pair under the S6 band (section 6); N30 itself is not shown converged. The rated-point N20-N30 closeness is NOT evidence here.

## 0. Tags

| tag | meaning |
|---|---|
| **[P]** | A fact from the paper as extracted by the read-only explorer (draft README). **UNVERIFIED: nobody working on this unit has opened the paper.** Every digit and sign could be wrong. |
| **[P, arith]** | Arithmetic on [P] numbers only. |
| **[R path]** | Read from the repository, a stored run or a stored product, or a command run by the writer. |
| **[A]** | ASSUMED: carries no weight until shown; listed in section 11. |
| **[G]** | A prediction written before the number exists, with its basis (section 10). |

## 1. Operating point and configuration (every key of the run, from files)

**Point [P]:** U = 9 m/s uniform steady, rotor speed 6.45 rpm prescribed (TSR 9.079 at the deck rotor radius 120.97 m [R Step A]), tilt -6 deg (deck sign: negative = nose up), cone 4 deg (precone -4, deck sign), prebend 4 m (from the official yaml: the production mesh carries it), pitch 0, gravity on, no tower.

**The production case** is the `case/` of run 11790528 (T64; the L5 closing-table N20 run) [R `$SCRATCH/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528/case`, sha256 `fluid.yaml 22d6541a...`, `solid.yaml 0db4c782...`, `precice-config.xml 0e6ffe9b...`]. Its keys, which Step B keeps (no variant is added):
* BEM (`fluid.yaml`): `deformed_twist true`, `deformed_radius true`, `deformed_precurve true`, `deformed_presweep true`, **`deformed_load_direction` and `deformed_moment_axis` ABSENT (the follower keys are OFF)**, `wall_flow_realisation false`, `include_pitching_moment true`, `twist_estimator` ABSENT = **`ring` (the production default, skin wall-length weights; `box_skin` is NOT used)**, `cone_structure true`, `precone -4.0`, `tilt -6.0`, `pitch 0.0`, `yaw 0.0`, `hub_radius 3.97` (the deck; the paper's 3 m is Step A's `hub3` bracket, -0.088 m flap, +0.053 deg torsion, +0.245 pp delta CT [R STEP_A_RESULT section 5]), `n_blades 3`, `air_density 1.225`, `neuralfoil_model large`, structural velocity on (key absent = on), polars as the production case (NeuralFoil / Viterna keys unchanged).
* Solid (`solid.yaml`): `LinearDynamicFSIRotor` (alias of the corotational rotor solver), Newmark beta 0.25 gamma 0.5, Rayleigh damping zeta 0.03 on modes 1-2, `include_geometric_stiffness true`, `include_spin_softening true`, centrifugal / Coriolis / Euler on, `kg_use_deformed_coords false`, `kg_update_interval 0`, `omega_ramp_time 0`, `force_ramp_time 0` (impulsive start), `rotation_axis [0, 1, 0]`, `rotation_center [0, 0, -3.97]`, root clamped, `web_min_thickness 0.001`, dt 0.01 s, max-time 60 s, coupling limit 1e-6 on Displacement and Force.
* The twist estimator and the follower keys are open decisions of the user (AGENTS "L5 two-way state"); this unit does not decide them: the production configuration is what the L5 closing table measured.

**The lines that change (the whole diff against the production case; `step_b/expected_case_diff_n20.txt`, `_n30.txt`; the job refuses a case that differs by any other line, exit 6):**

| file | key | production (rated) | Step B |
|---|---|---|---|
| fluid.yaml | `bem.wind_speed` | 10.59 | **9.0** |
| fluid.yaml | `bem.omega.initial` | 0.7916813487046279 (7.56 rpm) | **0.6754424205218056 (6.45 rpm)** |
| solid.yaml | `solver.rotor.omega` | 0.7916813487046279 | **0.6754424205218056** |
| solid.yaml | `solver.rotor.gravity` | `[0.0, 0.0, 0.0]` | **`[0.0, 1.0254242246556806, -9.756259793562762]`** (T117: `logs/l5_twoway/t117/DERIVATION.md`; magnitude 9.81, shaft component +g sin 6 deg downwind, in-plane g cos 6 deg) |
| solid.yaml | `performance.flow_velocity` | 10.59 | **9.0** (post-processing only) |
| solid.yaml | `output.write_interval` | 2.0 | **2.33** (a quarter of T_rev = 60 / 6.45 = 9.302 s; see section 7: with 2.0 s the four-to-five snapshots sit 0.215 rev apart and leave 7 % of the 1P gravity content in the mean field; 2.33 s leaves 0.2 %) |
| both | `mesh ... chord_divisions` | 20 | N20: 20 (unchanged); **N30: 30** (only these two lines differ between the two cases) |

`precice-config.xml` is byte for byte the production file. No `src/` or `crates/` change (DERIVATION section 1). The code the job runs: a frozen snapshot of `src/aeroelast` taken at git HEAD `205ed275` (identical to the snapshot of run 11796547: `diff -rq` empty; HEAD moved to `2116a5f4` during this unit by documentation and tool commits of another unit: `git diff 205ed275 HEAD -- src crates` is empty, so the snapshot is also HEAD's `src`) with the T34 `.so` (md5 `8d1ae33ad5c32e2b6310420b5b270fb6`, crates unchanged), as in the production runs.

## 2. What was done before this freeze

1. T117: `tools/l5tw_t117_gravity.py` + `tools/tests/test_l5tw_t117_gravity.py` (26 tests, RED then GREEN, a sign mutant fails 10), `DERIVATION.md`, `strip_measured.out` (a clamped-strip beam check through the package's own static solve, 1e-6 relative). No coupled run.
2. The OpenFAST 0R rigid twin (`tools/l5tw_t118_ref0r.py`, `scripts/slurm/l5_t118_ref0r.sbatch`, job 11797569, `sequana_cpu_dev`, COMPLETED 0:0, 8:39 min): a REFERENCE-SIDE number, run before the freeze because this file quotes it (section 3). OpenFAST only; nothing of our shell.
3. The case builder `tools/l5tw_t118_cases.py` + tests (11, RED not captured separately: written with the tool; sensitivity shown by a mutant), the three case directories (`cases/l5_twoway_rated/t118_n20`, `t118_n30`, `t118_n20_smoke_ctl`: configuration, no number), the sbatch `scripts/slurm/l5_t118_run.sbatch`, the snapshot `$SCRATCH/tmp/l5_t118/snap`.
4. **Not yet run:** any smoke, any coupled run, any rigid twin of ours, the reading tool `tools/l5tw_t118_read.py` (written after this freeze, rehearsed on a stored RATED run only, section 12). The draft README and `odd/tasks/l5-two-way.md` are not edited by this unit.
5. A login-node dry run of the sbatch (`DRYONLY=true`: import proof, case diff, the mesher's printed arguments; no solver, no number) may precede the freeze; its log is `step_b/dry_prefreeze_*.out`.

## 3. References: BOTH, per row (the user's decision S20)

**Paper BEM column [P]** (Table 1 as read by the explorer; UNVERIFIED): rigid CT 0.804, rigid CP 0.488, flexible CT 0.732, flexible CP 0.479, tip flap 11.76 m, tip edge -1.02 m, tip torsion -2.83 deg (positive nose-up in the paper). Deltas [P, arith]: CT 100 (0.732 / 0.804 - 1) = **-8.9552 %**, CP 100 (0.479 / 0.488 - 1) = **-1.8443 %**. Context only (never the reference): ALM 0.822 / 0.532 / 0.743 / 0.503 / 11.92 / -1.02 / -2.82, OLAF 0.836 / 0.544 / 0.765 / 0.517 / 12.27 / -1.08 / -2.80 (rigid CT / CP, flexible CT / CP, flap, edge, torsion).

**OpenFAST 0R (our OpenFAST v5.0.0, double precision, loose coupling DT 0.01 s, TMax 120 s, last four rotations 82.79-120 s, Step A nominal deck with the L5 q0 blade table (SONATA style 0R)).** The flexible case is Step A's `table0r_flex`; the rigid twin is `table0r_rigid` (the 0R table with every BeamDyn stiffness x1e3), run in this unit (job 11797569), because Step A's 0R case had no rigid twin of its own (its pre-set treated the table swap as structural-only and used the nominal rigid twin). Measured now (`step_b/ref0r.json`, `ref0r.md`; gates G1 complete, G2 settled (largest drift 6.6e-5 against tolerances 0.04-0.12), G3 rigid residual 0.0141 m all PASS): **the 0R rigid twin equals the nominal rigid twin to 1.3e-5 (thrust), 3.0e-6 (power), 1.1e-5 (CT), 1.1e-6 (CP)**: the rigid aerodynamics do not depend on the blade table, so Step A's pairing is confirmed by measurement.

| row | quantity | OpenFAST 0R pair | OpenFAST nominal deck blade (Step A, context) | paper BEM [P] |
|---|---|---:|---:|---:|
| TG1 | tip flap [m] (BeamDyn `B1TipTDxr`) | **11.1211** | 11.8742 | 11.76 |
| TG2 | tip edge [m] (`B1TipTDyr`) | **-1.1101** | -1.0123 | -1.02 |
| TG3 | tip torsion [deg] (`B1TipRDzr` rotation about z_r; negative = nose down) | **-3.1868** | -2.8316 | -2.83 |
| TG4 | delta CT, VERDICT definition N1 (ratio of OpenFAST's own `RtAeroCt`, area follows the blade) [pp of rigid] | **-9.6498** | -9.2347 | -8.9552 |
| TG4 | delta CT, DIAGNOSTIC definition (dimensional shaft thrust ratio, `RtAeroFxh`) | -8.7033 | -8.3123 | -8.9552 |
| TG5 | delta CP, VERDICT definition N1 (`RtAeroCp`) | **-2.1364** | -1.9477 | -1.8443 |
| TG5 | delta CP, DIAGNOSTIC definition (dimensional power ratio, `RtAeroPwr`) | -1.1113 | -0.9513 | -1.8443 |
| TG6 | rigid CT, N1 (`RtAeroCt` of the rigid twin) | **0.805477** | 0.805486 | 0.804 |
| TG7 | rigid CP, N1 (`RtAeroCp`) | **0.487385** | 0.487385 | 0.488 |

Flexible 0R CT / CP (information): 0.72775 / 0.47697. The paper's deltas are the ratio of its tabulated coefficients (the only form it gives), so the N1 column is the like-for-like OpenFAST number for it; whether the paper normalised like OpenFAST is **NOT SHOWN** (Step A: "consistent with, not shown"; all six candidate normalisations reproduce the four absolute values within 5 %).

## 4. The rows TG1-TG7: definitions, sign mappings, what stays ASSUMED

Mean over the **last four whole revolutions** of the run, `(60 - 4 T_rev, 60] = (22.79, 60] s`, `T_rev = 60 / 6.45 = 9.30233 s` (the paper averages four rotations [P]). "Nodal" = the nodal resultant of the stored forces at the deformed positions X + U, flexible and rigid alike (S5, user decision L169 b; `l5tw_t65_nodal.nodal_resultants`).

* **TG1 tip flap [m]** = the F1 read: the reference-axis point at z = 117 m of the deformed blade, in the BLADE frame (the coned frame: `l5tw_t5f_core.blade_frame_fields` with cone -4 about the hub), flap = displacement along the blade-frame +Y (downwind), from the mean field of the **eight** solid snapshots at the last eight multiples of 2.33 s (41.94 ... 58.25 s; every snapshot written by `output.write_interval 2.33`), `l5tw_t5f_report.common_ours`'s profile read (`l5tw_t5d_defs.ours_profiles`, `extrapolate_to 117`). It is the BeamDyn `TDxr` analogue of F1 (`CLOSING_TABLE.md:63`; F1 and E1 were compared with `B1TipTDxr` / `TDyr` at rated).
* **TG2 tip edge [m]** = the E1 read of the same mean field: positive towards the trailing edge (mesh -X; the blade moves toward +X = the leading edge), so the expected sign is negative. `TDyr` analogue.
* **TG3 tip torsion [deg]** = the **production ring read at the OUTERMOST strip** (the strip read of `l5tw_t5_report.run_means`: `elastic_twist_mesh_deg(twist_def, twist_ref, sense)` on `bem_sectional.csv`, skin wall-length weights, last strip), mean over the same four revolutions, every 4th window; row sign negative = nose-down (the closing table's W rows and OpenFAST's `RDzr` carry negative values for nose-down twist; `odd/tasks/rated-twist-sign-convention.md`). DIAGNOSTIC beside it, never the verdict: the same read at r/R 0.95 (the S5 tip-twist row W3, L137) and 0.8. **Decided now:** the outermost strip, not 0.95 R, is the verdict station because the reference (paper, OpenFAST) is the BeamDyn TIP node; it sits in the region of the declared W3 limitation (trailing-edge panel, not mesh-converged over N20 / N30 / N40 [R CLOSING_TABLE.md:73]), which is why the mesh gate of section 6 applies to it with full force. The rigid-slab read is excluded (user decision S16).
* **TG4 delta CT and TG5 delta CP, verdict definition N1** (decided now, from Step A's diagnostic [R STEP_A_RESULT section 6]): `delta = 100 ((F_flex / F_rigid) (A_rigid / A_flex) - 1)` with F the nodal shaft-axis thrust (CT) or `omega x` nodal torque (CP) of the rotor (3 x one blade), and `A = pi r_max^2`, `r_max` = the largest in-plane distance from the rotor axis (the line through (0, 0, -3.97) along +Y) over the coupling-mesh nodes of the deformed mean field (flexible: the eight snapshots' X + U mean; rigid: the undeformed coned mesh X). This is OpenFAST's `RtArea` rule (`AeroDyn_IO.f90`, Step A section 7) applied to the nodes we have; density and the disk velocity cancel in the ratio. **Diagnostic definition (never the verdict):** the dimensional ratio `100 (F_flex / F_rigid - 1)` (the D1-D3 definition of the closing table). The CCBlade-integral delta is a third diagnostic line. The decomposition `N1 = dimensional + area term` is printed so the area term (OUR axial tip displacement is outward, OpenFAST's inward, L180: a linear-shell formulation property) is visible: a RESOLVED GAP in N1 with a NOT RESOLVED dimensional delta is the area term.
* **TG6 rigid CT, TG7 rigid CP** = our rigid twin (`l5tw_t5_rigid` record + the nodal rigid ladder, the case's own `fluid.yaml`, zero displacement, 24 azimuths): nodal thrust / `omega x` nodal torque over `0.5 rho A_rigid V^2` and `0.5 rho A_rigid V^3`, `rho = 1.225`, `V = U cos(6 deg)` (= OpenFAST's `RtVAvgxh`, 8.9507 m/s [R Step A]), N1-type. The paper's normalisation is NOT STATED and not pinned (Step A); the verdict is N1 for both references, and the six candidates of Step A section 7 are printed beside (their spread of 2-3 % is half the band: a stated limitation, not a pass criterion).

**Sign / frame proof for OUR reads (the counterpart of Step A's G4).** (a) The read functions are tested on synthetic fields with closed-form answers (a rigid cone and a pure +Y displacement give flap = the displacement and edge 0; a +X displacement gives edge = minus it; the cone is removed from the flap). (b) The same functions, on the stored rated field of run 11790528 (`logs/l5_twoway/t64/long/means.npz`), give the stored closing-table F1 / E1 values and signs (F1 > 0, E1 < 0, the rows compared with `TDxr` / `TDyr` at rated); this is the rehearsal of section 12 and proves the code path is the one already mapped to OpenFAST's channels. (c) At run time: tip flap > 0 and thrust > 0 (x_r downwind), torsion sign consistent with thrust loss (flexible thrust below rigid: nose-down de-loading, `rated-twist-sign-convention.md`). **Stays ASSUMED:** that the paper's flap / edge / torsion are OpenFAST's `TDxr` / `TDyr` / `RDzr` (the paper's words give the signs only; its numbers and Step A's OpenFAST numbers have the same signs and agree within 1 %, which is consistent but not a proof), that our axis-point read equals BeamDyn's tip-node displacement (same z = 117 reference-axis point, F1's mapping), and that the outermost-strip ring read is the BeamDyn tip rotation about z_r (a TE-panel-affected estimator at the very tip).

## 5. Bands and verdict rules (fixed now)

Per row, per reference r in {OpenFAST 0R, paper}; gap = ours - reference (signed). **Absolute rows (TG1, TG2, TG3, TG6, TG7):** `PASS` iff `|gap| <= band_r`, else `RED`.

| row | band vs OpenFAST 0R (5 % of its value, S5) | band vs paper: 5 % only (shown beside) | band vs paper: Step A floor-widened (the draft's formula `max(5 %, floor)`; the verdict vs the paper) |
|---|---:|---:|---:|
| TG1 flap | 0.5561 m | 0.5880 m | **1.8783 m** |
| TG2 edge | 0.0555 m | 0.0510 m | **0.3107 m** |
| TG3 torsion | 0.1593 deg | 0.1415 deg | **0.4093 deg** |
| TG6 rigid CT | 0.04027 | 0.0402 | **0.09734** |
| TG7 rigid CP | 0.02437 | 0.0244 | **0.0244** (the floor 0.00805 is below 5 %) |

(The floors are Step A's `max(|OF nominal - paper|, bracket range)` [R STEP_A_RESULT section 1]: they exist because the paper does not state its pitch, density, tower, blade file; they do NOT apply to the OpenFAST 0R reference, which runs at pitch 0 with every input stated. A floor larger than the 5 % band makes the paper column a weak test: both columns are reported and the weakness is stated in the read, not hidden.)

**Delta rows (TG4, TG5): no percentage band (S13, L185 (1)):** the gap in pp of rigid is reported with its cause; `NOT RESOLVED` iff `|gap| <= res_r`, else `RESOLVED GAP` (sign and size). `res` vs OpenFAST 0R = **0.2 pp** (S6 / L185). vs paper: **0.2 pp for CT and 0.21 pp for CP** (the paper's own rounding floor: 0.13 pp CT, 0.21 pp CP [P, arith]; the larger of it and 0.2), shown beside the floor-widened resolution **1.970 pp (CT) / 5.239 pp (CP)** (Step A's floor computed for the N1 definition from the stored bracket: `ref0r.json` `step_a_n1_floors`; pitch +-1 deg dominates). The verdict is N1; the dimensional diagnostic is classed by the same rules and printed beside. **The row class in the L5 acceptance:** absolute rows `PASS` iff PASS against BOTH references, else `RED` (naming which); delta rows `NOT RESOLVED` iff not resolved against both, else `RESOLVED GAP` (naming which and the cause status EXPLAINED / PARTLY / NOT EXPLAINED of the closing table; the read does NOT attribute: it reports the decomposition of section 4).

## 6. Mesh gate (S6, AGENTS rule 9)

A row has a verdict only if `|q(N20) - q(N30)| <= 1 %` of q(N30) (absolute rows) or `<= 0.2 pp` (delta rows). Otherwise the row is **NOT CONVERGED for this quantity: no verdict**; both values are reported and nothing is read from them. The verdict, when it exists, is on the **N30** value (the finer mesh); N20 is shown beside. Nothing else is claimed about convergence. The N20 and N30 cases differ only in the two `chord_divisions` lines (section 1).

## 7. Run length, averaging window, and the snapshot cadence

**Length: 60 s (the production length), shown from settling evidence, not assumed.** Four whole revolutions need 37.21 s, so the averaging window starts at 22.79 s and the revolution before it (13.49-22.79 s) is the drift reference. Evidence (stored, rated point, NOT this point): the production N20 run 11790528 (7.56 rpm, T_rev 7.94 s) has tip-flap revolution means 11.97 (rev 1, the start-up), 13.5360, 13.5366, 13.5366, 13.5366, 13.5366, 13.5365 m: revolution-to-revolution drift 5.4e-4 m (4.0e-5 relative) at rev 2-3, 3.5e-5 m (2.6e-6) at rev 3-4, <= 1.2e-4 m afterwards [R `step_b/settling_evidence_11790528.out`]: settled by the 2nd revolution, decay about a factor 16 per 7.9 s (time constant about 2.9 s, structural zeta 0.03 plus aerodynamic damping, a property of seconds, not of revolutions). At 6.45 rpm two revolutions end at 18.6 s and the window starts at 22.79 s, 4.2 s later (1.4 time constants of margin beyond rev 2); the extra gravity 1P and the lower rotor speed do not change that damping argument [A]. OpenFAST's own Step A evidence (drift 3.7e-5 in absolute terms, last four against previous four rotations of a 120 s run) is for a BeamDyn blade that starts from a quasi-static state and is not a statement about our impulsive start. **If the gate G-H (section 8) fails on drift, no row is read and a longer run (90 s, new job, same pre-set) is the only response; the run is not restart-safe.**

**Snapshot cadence (reading requirement, stated with the reason).** The mean-field reads (TG1, TG2, the areas of TG4-TG7) average solid snapshots. With gravity at 1P, the snapshot mean is unbiased only if the snapshot phases cancel the first harmonic. At `write_interval 2.0` (T5f's choice at 7.56 rpm: 0.252 rev apart) 6.45 rpm gives 0.215 rev apart and a 5-snapshot residual of 7.3 % of the 1P amplitude (about +-0.09 m on edge: 1.8 bands). At 2.33 s the phase step is 1.5738 rad against pi/2 = 1.5708 (0.0030 rad) and the 4- or 8-snapshot mean leaves 0.2 % of the 1P amplitude [arith]. Gate G-S (section 8) measures the residual on the per-window tip displacement instead of trusting the arithmetic.

## 8. Gates (as T107's, with the Step B additions); a failed gate is evidence and the rows it guards are not read as results

* **G-H health first** (`tools/l5tw_t61_health.py` against run 11790528): 6000 windows, converged >= 5997, mean preCICE iterations <= 1.5 x run 11790528's, NaN 0, growth <= 1.001, **last-revolution drift <= 1e-4** (tip flap and thrust, last revolution against the previous one). NOT HEALTHY: nothing is read.
* **G-R root failures** (`bem_fsi_results/bem_root_failures.csv`, CCBlade root-search failures; L179): header only = "recorded, none"; no file or the status `not observable` = UNKNOWN, never zero (reported as such; not a pass).
* **G-P provenance** (S10): P1 `proof.out` carries `T118 PROOF OK` and `case_diff_check.txt` says the yamls equal the recorded diff and the precice file is the production file; P2 `case/*` of the run equal the committed `cases/l5_twoway_rated/t118_n{20,30}` (sha256 in `snapshot_sha256.txt` and the run's `provenance_job-<id>/run_case_sha256.txt`); P3 the job log shows the preset hash check passed and the snapshot `.so` md5; P4 the rotor speed is 6.45 rpm and the wind 9 m/s as run: `Speed [RPM]` of `results/rotor_performance.csv` 6.45 to 1e-9 and its `TSR` column equal to `omega x Deformed Radius / 9.0` to 1e-6 (the TSR carries both inputs); P5 gravity is active: the `Gravity Torque [Nm]` series of that csv is finite, not identically zero, and its harmonic content is once per revolution; P6 the snapshots written are the multiples of 2.33 s up to 58.25 s.
* **G-S sampling** (per row): `|snapshot-mean - four-revolution-mean|` of the per-window tip displacement (`bem_report.csv`, `Tip Disp X / Y`) over the SAME eight snapshot times is <= 0.1 of the row's 5 % band (flap 0.056 m, edge 0.0056 m); otherwise TG1 / TG2 carry no verdict (the quarter-turn cadence did not cancel the 1P content).
* **G-N nodal identities** (T65's, at the new point): the nodal resultants of the stored forces at X + U equal the run's own `Aero Torque` / `Aero Thrust` at the snapshot times (T63 gate G1': torque 5e-4, thrust 1e-6); the nodal rigid twin equals CCBlade's rigid integral within T63's gate N bound; no stored rigid record exists at this point, so T65's gate R (stored twin) is replaced by: the rigid twin of the participant (24 azimuths) equals the azimuth mean of `BEMSolver` evaluated directly (same inputs), 1e-9.
* **G-X rigid-twin keys:** the rigid twin is built from the run's own `case/fluid.yaml` (follower keys off: the production configuration).
* **Smoke gates** (section 9).

## 9. The smoke (before the coupled runs; `sequana_cpu_dev`, 0.4 s = 40 windows, `SMOKE=true MAXT=0.4`, two cases)

Cases: A = `t118_n20` (tilted gravity), B = `t118_n20_smoke_ctl` (identical except `gravity [0.0, 0.0, -9.81]`, T32's vector). Gates (no TG row is read from a smoke; the smoke numbers are start-up transients and are never quoted as results):
* **S1** both start and exit 0 (solver and BEM), `proof.out` OK for each, case diff OK.
* **S2** gravity active with the derived vector: the job's `T118 PROOF gravity [...]` line equals `tilted_gravity(-6, [0,1,0], [0,0,1])` bitwise (A) / the T32 vector (B), and `Gravity Torque [Nm]` of `rotor_performance.csv` is finite and non-zero in A and B, with `|tau_g(A)| / |tau_g(B)|` at the last window within `[0.99, 1.00]` (the in-plane component carries cos 6 deg = 0.9945; the structure's response moves it by far less than 0.5 %).
* **S3** rpm and wind as requested: P4 above.
* **S4** CCBlade converges: `bem_root_failures.csv` header only, over the 40 windows.
* **S5 sign differential (the only coupled-loop evidence on the sign of the shaft component):** `Tip Disp Y [m]` (`bem_report.csv`, the flap direction) of A minus that of B at the last window (t = 0.40 s) is **positive**. [G] prediction: **+0.05 to +0.45 m** (static equivalent of g sin 6 deg on this blade 0.1-0.4 m, [R OpenFAST parked check `chk_tilt` +0.163 m, deck blade] times the dynamic factor 1 - cos(2 pi f t) = 0.74 at the first flap frequency 0.52 Hz and t = 0.4 s). **The sign is refuted** (DERIVATION section 3) if the difference is <= 0; a magnitude above 1.0 m or below 0.02 m (a factor of 2-5 outside the prediction) is reported as unexplained and blocks the submission until the parent decides.
* **S6** no NaN, iterations per window finite; the first window's `tau_aero` is finite.

A smoke gate that fails blocks the coupled submissions; the fix (if it is a script fix) is an addendum, the smoke is re-run, and nothing in sections 1-8 moves.

## 10. Predictions [G] (NOT blind: Step A and the rated rows are known; each states its basis and what contradicts it)

Known before this freeze: OpenFAST 0R at this point (section 3); the rated-point rows of run 11790528 against the style-0R q0: tip flap ours +14.12 vs +13.61 m (+3.7 %), tip edge -1.425 vs -1.434 m (-0.6 %) [R CLOSING_TABLE.md:63-64], 0.95 R twist -4.33 vs -3.85 deg (+12.5 %, RED), D1 = D2 nodal -4.336 vs -3.842 pp (gap -0.49 pp), D3 nodal -11.15 vs -12.43 (gap +1.28 pp, production keys) [R T107 README section 3 and 5]; the stored nonlinear BeamDyn term +0.2465 m on the rated flap [R CLOSING_TABLE.md:87]. The **parent's stated expectation** (L249 note) is that **TG3 is outside 5 %**. Transplants of rated ratios to a different load level are guesses and are labelled so.

| row | prediction | basis | contradicted if |
|---|---|---|---|
| TG1 flap | 11.53 m (vs 0R +3.7 %, vs paper -2.0 %); PASS vs 0R | the rated ratio ours / q0 = 1.037 applied to 11.1211 | `|TG1 - 11.53| > 0.30 m` (the rated ratio is not transferable), or RED vs 0R |
| TG2 edge | -1.10 m; PASS vs 0R (|gap| <= 0.0555) | the rated ratio 0.994 applied to -1.1101; gravity's 1P averages out | `|TG2 + 1.10| > 0.06 m` |
| TG3 torsion | **RED vs 0R and vs the paper**: outermost-strip read about -3.6 .. -4.2 deg (gap to 0R -0.4 .. -1.0 deg, to the paper -0.8 .. -1.4) | the parent's expectation; the rated 0.95 R ratio 1.125 applied to -3.1868 gives -3.59 at 0.95 R; the tip strip has the TE-panel mode on top (W3 limitation) | TG3 PASS vs 0R (|gap| <= 0.159 deg), or the mesh gate fails (then no verdict, not a contradiction of the size) |
| TG4 delta CT (dimensional diagnostic) | gap to 0R about **+1.3 pp** (ours less negative than -8.70), `|gap| in [0.6, 2.0]` | rated D3 production gap +1.28 pp | `|gap| < 0.2` or `> 2.5` |
| TG5 delta CP (dimensional diagnostic) | gap to 0R about **-0.5 pp**, `|gap| in [0.1, 1.2]` | rated D1 = D2 gap -0.49 pp | `|gap| > 1.5` |
| TG4 / TG5 (N1 verdict) | RESOLVED GAP against 0R (|gap| > 0.2 pp), the dimensional gap shifted by the area term of OUR axial tip displacement (outward, L180) | A_rigid / A_flex: ours differs from OpenFAST's +1.02 % by the outward axial displacement (several tenths of a percent of area) | N1 NOT RESOLVED against 0R |
| TG6 / TG7 rigid CT / CP | PASS vs 0R and vs paper, within 2 % of 0.805477 / 0.487385 | rated R1-R3 (rigid CCBlade vs OpenFAST) PASS; the area and V normalisation is OpenFAST's | RED vs 0R |
| mesh gate | TG1, TG2, TG6, TG7 and both deltas inside the S6 band; **TG3 not** | rated: flap, edge, means, deltas inside; twist outside (W3 limitation) | a flap / edge row outside 1 % |
| health | HEALTHY, 6000 windows, drift <= 1e-4 | rated runs 11790528 / 11796547 | NOT HEALTHY: nothing read; 90 s run |

## 11. What each outcome means, and what stays ASSUMED

* **PASS vs both** (absolute row): our shell reproduces both a published BeamDyn + BEM number and our own OpenFAST 0R at this point within 5 % (the paper's within its floor-widened band): evidence for the structure + coupled loop at a second operating point, one mesh pair. Not a statement about the paper's inputs.
* **PASS vs 0R, RED vs paper:** our shell agrees with the OpenFAST that uses OUR blade table, not with the paper's blade: the difference is the table (deck vs yaml-faithful 0R: 0.36 deg of torsion, 0.75 m of flap [R Step A bracket]) or an unstated paper input, not the shell.
* **RED vs 0R:** a finding against the shell or the coupled loop, with the measured term (nonlinearity, the TE panel, the axial convention) naming the cause or "NOT EXPLAINED"; never widened.
* **NOT CONVERGED:** no verdict for that row; the N20 and N30 values are reported.
* **Delta rows:** N1 RESOLVED GAP with the dimensional delta NOT RESOLVED = the area term (a formulation property of the linear shell, L180); the dimensional delta RESOLVED = a difference in the nodal loads; the CCBlade-integral delta separates a projector / arm term (the nodal minus CCBlade split of T65) from the aerodynamics.
* **ASSUMED (nothing here shows them):** A1 the paper numbers (unverified read) and its frame, tip node, torsion sign and cone / tilt sign; A2 our axis-point read ≡ the BeamDyn tip node and our outermost-strip read ≡ the BeamDyn tip rotation; A3 the paper's CT / CP normalisation is OpenFAST's (N1); A4 the sign and the phase origin of the tilted gravity vector in the Rust loop (DERIVATION sections 2-4, smoke S5 is the only coupled evidence); A5 magnitude 9.81 vs OpenFAST's 9.80665 (0.03 %); A6 hub radius 3.97 against the paper's 3 m and pitch 0 / density 1.225 / UA / tower as Step A's nominal (Step A bracketed them in OpenFAST only); A7 the axis-node `r_max` equals the surface-node `r_max` of our mesh to 3e-4 in area (0.03 pp on the deltas); A8 settled at 60 s (section 7); A9 K_G does not carry the gravity modulation (`kg_use_deformed_coords false`, T32 limit 5; size not measured); A10 linear shell vs BeamDyn nonlinear: the stored nonlinear flap term at rated is +0.2465 m, at this point unmeasured; A11 OpenFAST v5.0.0 against the paper's v3.5.0, DT and coupling mode (Step A).

## 12. Jobs, the reading procedure (prepared after this freeze, before the runs finish), and the rules

* **Order:** freeze -> smoke A and B (`sequana_cpu_dev`) -> if S1-S6 pass: submit N20 and N30 (`--nodes=1 --ntasks=8`, the documented exception for coupled runs; `sequana_cpu` or `sequana_cpu_bigmem`, whichever has fewer of the user's running jobs at submission; `--time` 12 h / 14 h; not restart-safe: a requeue starts at t = 0; never edit `scripts/slurm/l5_t118_run.sbatch` while a job is pending or running; `AssocMaxSubmitJobLimit` is retried one job at a time) -> the rigid twins (cheap, `sequana_cpu_dev`) -> reading on the login node. Job ids: `step_b/jobids.txt`.
* **Reading (`tools/l5tw_t118_read.py`, written after the freeze, test-first, rehearsed ONLY on a stored rated run, never on a Step B product):** subcommands `rigid` (compute node: the participant of the case's own yaml, nodal rigid ladder + `l5tw_t5_rigid` record), `gates` (login: G-H, G-R, G-P, G-S, P4-P6), `rows` (login: TG1-TG7 for a run with the references and bands of sections 3 and 5, the decomposition of section 4), `compare` (login: the mesh gate and the verdict table, N20 / N30). Its constants are the numbers of sections 3-6 (a test pins them). It changes no existing tool; it imports `l5tw_t5f_core`, `l5tw_t5f_report`, `l5tw_t5_core`, `l5tw_t65_nodal`, `l5tw_t64_ladder`, `l5tw_t61_health`, `l5tw_t114_trigaux_stepa` (unchanged).
* **Rules:** no band, default, anchor, registry, store row, `src/`, `crates/`, AGENTS.md or skill is changed; no tolerance is loosened after a value; the draft README and `odd/tasks/l5-two-way.md` are not edited by this unit; other units' jobs are not ours.

## 13. Files at the freeze (sha256)

```
7bb237ac70efc1e35094510ff5fb9ff00bbd8fd812faeb84e85c867338c4aa71  tools/l5tw_t117_gravity.py
1e907a8a8ea40edba79f4aa6fa2690078f0e7c8c3ce32c67715e1944cf347793  tools/tests/test_l5tw_t117_gravity.py
a09447a1a50dcc5311f5dae8c6b21f70936c6c6e0b30006c4da9e9bc4a0980d8  tools/l5tw_t118_cases.py
c46157657c9c340719beab870d13b685f04308639fcfb653a58eaa4e4e602a21  tools/tests/test_l5tw_t118_cases.py
07f302787bc184c503ef54a3fe91d7452885fcb9cce9d717551b764184b79061  tools/l5tw_t118_ref0r.py
257972d40501eb2c33655ebd47af0c656796a72c1149a5a0356952ae78b737be  tools/tests/test_l5tw_t118_ref0r.py
cca0f8d5afa0f4177e13a5dd4adfe8cf53c87cc0245967ba490c8ad20b0c77f6  scripts/slurm/l5_t118_run.sbatch
62dd136fc8bbbfc48e6d4812166ed0a5838383b78916fc3980d6f1a0d244bd75  scripts/slurm/l5_t118_ref0r.sbatch
a42806f7a265106993f45eb8ffa365131bfed6a415bb2d4aa36dd83bdfa619e3  cases/l5_twoway_rated/t118_n20/fluid.yaml
8173d78ed925c9e4e75030cf9f7cbbec3bf56394d6b64fb6d7c0d307efb7e5cf  cases/l5_twoway_rated/t118_n20/solid.yaml
0e6ffe9bf8fa4f4a8cd98c25b4210db597e24833320d0c5ed90bdd2b55377495  cases/l5_twoway_rated/t118_n20/precice-config.xml
3c5617bbe04a4f79d8d93445635cba988fe2d312bda5cb83beb441e1cfb4773d  cases/l5_twoway_rated/t118_n30/fluid.yaml
43ee9724e5aa4eed2de7dd0f5280c5b9fc93c1ee590b63a1dc6ea59e7b50344c  cases/l5_twoway_rated/t118_n30/solid.yaml
0e6ffe9bf8fa4f4a8cd98c25b4210db597e24833320d0c5ed90bdd2b55377495  cases/l5_twoway_rated/t118_n30/precice-config.xml
a42806f7a265106993f45eb8ffa365131bfed6a415bb2d4aa36dd83bdfa619e3  cases/l5_twoway_rated/t118_n20_smoke_ctl/fluid.yaml
c843294f44d6437a5164b987d573238f7d9ee22727a165cc479b2cc61f4b246a  cases/l5_twoway_rated/t118_n20_smoke_ctl/solid.yaml
0e6ffe9bf8fa4f4a8cd98c25b4210db597e24833320d0c5ed90bdd2b55377495  cases/l5_twoway_rated/t118_n20_smoke_ctl/precice-config.xml
64745155c8eb81da90425d1a41de056d1cd834eb2d494e4018fcf6a9c994270a  logs/l5_twoway/trigaux/step_b/expected_case_diff_n20.txt
89ce2889622a1f7b8ca500bb15dc9eb3b8bb3017c56a7c8e4f0077a2dccebfa5  logs/l5_twoway/trigaux/step_b/expected_case_diff_n30.txt
6aa48e1f85857f3dc0b4f6c34b33b875d7f79de62785f7c2216f6895922be4aa  logs/l5_twoway/trigaux/step_b/expected_case_diff_smoke_ctl.txt
69734072ddd2e0e184281a986fd46d33f04b42a62d8125548a553d58fa495704  logs/l5_twoway/trigaux/step_b/snapshot_sha256.txt
4fd9702b43f9d80dfaa52b87832197e00e6504351da2235a933aa1c251f2ba81  logs/l5_twoway/trigaux/step_b/ref0r.json
00b0d50230e77c40a47d56df10c18db819fb9f6c2a51ee1a3aa6bd21ceaa29be  logs/l5_twoway/trigaux/step_b/ref0r.md
b0d93d6e6adb8b145f09b1c32aa146219cdf86971cd44969c868d7a9de2ccdf1  logs/l5_twoway/trigaux/step_b/ref0r_deck_manifest.json
ff16911808a7530b86e24deb18b6fb3e07e178391e3f3089a98b25f02e31881b  logs/l5_twoway/t117/DERIVATION.md
001d059dadf3854c5b428eaa9ac28d23f48afa0ca00795509ffffcd7dd85b664  logs/l5_twoway/trigaux/README.md
0088a3433c1cd9bcb2d8f464e5ee6120aa2bc6e4661ba6ec72a4c898426c5f70  logs/l5_twoway/trigaux/STEP_A_PRESET.md
d3505b3c4dc71105329087408ffa7718f4cb2cdd00106bb1323fd6e76ea4fec0  logs/l5_twoway/trigaux/STEP_A_RESULT.md
0bce1e0a603658679bed91d1e34552269c81abec1accd693c654e56589ec7aa7  tools/l5_twoway_openfast_deck.py
54f2bd33e42bc89a97548194ad2c0fa0cb96528fb9726b1da94c7f0c4657ec0a  tools/l5tw_t38_fluid_term.py
eca86cc2d981a25e236bcfeef6fbcd8cac8d488850311c4688b8a1b2e0bc0b80  tools/l5tw_t114_trigaux_stepa.py
22d6541a351ec140c97beeccdc203f56aeb96af1b4c4367455c99e85cfb57337  production case (run 11790528) fluid.yaml
0db4c7823e5dd579ff9c2f146c0ebf99840b693db08dfca8737b4a85c25729ee  production case (run 11790528) solid.yaml
0e6ffe9bf8fa4f4a8cd98c25b4210db597e24833320d0c5ed90bdd2b55377495  production case (run 11790528) precice-config.xml
9dc5e7f188ee9f805356ac40d35179c96a1a08dfa693cfd99fcf6dec336d7271  OpenFAST 0R rigid twin deck table0r_rigid/run.fst
4c9435aed9f4cd7de06fc9cf770d79f61b3283ef459012ec24653a6909341bdc  OpenFAST 0R rigid twin deck table0r_rigid/ElastoDyn.dat
af4a6610b3351bf926d759117f4661912566fa9d20e42b21d45071ea5c7b9cda  OpenFAST 0R rigid twin deck table0r_rigid/AeroDyn15.dat
72725a0fe77eec8d502b3bc8780a0d8c1b43edb46cf966015888bda6d6d9f7a9  OpenFAST 0R rigid twin deck table0r_rigid/BeamDyn.dat
ca9d8d72faa4dc61acf0c40c6d71649289262cb385bad5023e4a3fad4260b899  OpenFAST 0R rigid twin deck table0r_rigid/InflowFile.dat
8657df2503fcec9727bf1648ec359c3709a2aceedfe6a6f9324b292d345ffbe2  OpenFAST 0R rigid twin deck table0r_rigid/IEA-15-240-RWT_BeamDyn_blade.dat
cb5989c74d4a38dfcb65cb0da2c1e18acc9f0ce96f76d0ea4c639fae0fb20087  /scratch/leahk/eduardo.donestevez/openfast-5.0.0-dp/bin/openfast (OpenFAST-v5.0.0, double precision, GCC 14.2.0)
snapshot $SCRATCH/tmp/l5_t118/snap: COMMIT `HEAD 205ed2750cf0cce17c461b7367f4ea2d4a27b728`; src digest eb9c45b150619338d70791fcf4a658335ad20d843b5dd3a2f9473e79ef8e58c0 (sha256 of the sha256 list of src/aeroelast/**/*.py); .so md5 8d1ae33ad5c32e2b6310420b5b270fb6; tools / cases listed in step_b/snapshot_sha256.txt
git HEAD at the freeze: 2116a5f4ee877006028fa1439a7731340c29dea6 (the tools, tests, cases and sbatch of this unit are untracked: the bytes above are the record)
```
