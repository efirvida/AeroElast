# Dynamic coupled case and nonlinear static of the real blade

Follows the closure of L5 (`l5-two-way.md` L317, L331, L332). L5 stays closed whatever these studies give.

## Specs
- S1 (user, 2026-12-28, verbatim): "haz eso", on the two studies proposed: (1) a dynamic coupled case against OpenFAST; (2) the nonlinear static of the real blade.
- S2 (standing, `l5-two-way.md` S33): the agent decides with its own recommendations while the physics is not degraded; every measurement is checked.
- S3 (user, 2026-12-28, verbatim): "cuando este todo dejalo todo bien documentado teniendo en cuenta que es una documentacion para usuarios y desarrolladores no para agentes de IA. La documentacion debe ser tanto tectnica como nivel de usuario, y amena para el lector, completamente en ingles, dejando las opciones con mejores resultados por defecto en el codigo y la documentacion de todas las configuraciones y opciones y especificaciones tecnicas. Debe incluir tambien el informe de las validaciones hechas con sus configuraciones resultados, tablas y graficos, en formato markdown para que quien lo revise en github interesandose por el codigo pueda confiar en el. En lo que se ha hecho para validarlo y en como se usa. siempre usando lenguaje tecnico pero ameno para un usuario lector con conocimiento de los metodos implementados. No usas lenguajes o estructuras hechas para agentes de IA"
- S4 (user, 2026-12-28, verbatim): "cuando generes los graficos revisalos visualmente analizalos para corroborar que explican lo que quieres explicar si es necesario mejoralos, si vez algo que no te cuadra diferencias inexplicables revisa los resultados relanza los recrea los graficos, o sea qu elos graficos te sirvan tambien de herramienta de diagnostico [...] En conclusion luego de graficar mira los graficos con mirada critica hacia el grafico y hacia sus resultados"

## Tasks
| id | what | state | where |
|---|---|---|---|
| D1 | pre-set, decks, cases, reader (10 tests) | done, 806599dc | `logs/dyn_shear/PRESET.md`, `ADDENDUM_1.md`, `tools/dynshear_*.py` |
| D2 | OpenFAST, 10 runs | job 11802577 | `$SCRATCH/dyn_shear/of` |
| D3 | coupled shear runs N20 / N30 | done (11802573, 11802574) | `$SCRATCH/dyn_shear/n20-11802573`, `n30-11802574` |
| D4 | gate G1: rigid BEM azimuth sweep against rigid OpenFAST | not started | |
| D5 | verdict S1 - S3, sensitivities | done (L14, L19): S1 passes by compensation, S2 and S3 FAIL on both meshes | `logs/dyn_shear/coupled_n{20,30}.txt` |
| N1 | march tool with pseudo-time fallback (4 tests), pre-set | done, b940a02b | `logs/nl_blade/PRESET.md`, `tools/nlblade_march.py` |
| N2 | N20 march, corrected mesh, centrifugal load first | ended: snap of the trailing panel at 86.2 % of the centrifugal load, not retried (L18, chapter 8) | `$SCRATCH/nl_blade/n20` |
| N3 | reads N1 - N5 (box, flat_cut, panel, axis) | not measurable on that path; waits N5b | |
| N4 | N30 | only if N5b reaches s = 1 | |
| N5b | N20, both loads in proportion (user's go-ahead 2026-12-29) | tool and 2 tests done (bb0edfdf); submitted 2026-12-29: 11803105 (dev, 20 min) then 11803106 (long, 8 h, resumes it) | `logs/nl_blade/PRESET_2.md`, `$SCRATCH/nl_blade/n20_together` |
| X1 | every difference of the report explained and classified: physics, implementation, or limit of a compared model (user's criterion, 2026-12-29) | L22 | table in L22 |
| M1 | inventories: options, existing documentation | done | L3 |
| M2 | defaults in the code = the options with the best validated results; decisions in "M2 decisions" below | done, reviewed by the parent; long tests on SLURM | `src/aeroelast`, 147 case files pinned |
| M3 | installation guide and theory chapters | done, reviewed by the parent | `docs/getting-started/`, `docs/theory/` |
| M7 | defects found while the theory was checked against the code (list in L4) | done, 5d545642; (d) in Rust pending | `src/aeroelast/solvers/fsi/rotor.py` |
| M5 | user guide with two examples that run, configuration (250 defaults checked by script) and command reference | done, reviewed by the parent | `docs/user-guide/`, `docs/reference/`, `examples/` |
| M8 | defects found by running the documented features (L11): 13 confirmed and fixed, 4 more found on the way; PLANE refused, SHELL everywhere | done, reviewed by the parent (L13) | `src/aeroelast`, `tests/software/` |
| M6 | README, documentation index, developer guide, changelog, citation file; 21 records moved to `docs/records/` | done, reviewed by the parent; paths in `AGENTS.md` and in test comments still name the old place | |
| M4 | validation report: elements to rigid aerodynamics and analytic cases written, 21 figures read critically; coupled, shear and nonlinear chapters | done | `docs/validation-report/` |
| E1 | why the quadrilateral shell is stiffer than published on coarse curved meshes | done (L9, L10) | `logs/quad_element/` |
| E2 | the 2025 membrane field in the quadrilateral, measured before / after on branch `element/membrane-2025` (9b97a548) | done, NOT adopted (L12); the user may decide otherwise | worktree `fem-shell-membrane`, `logs/membrane_2025/` there |

## M2 decisions (2026-12-28, S2 S3)
Method options become the validated value; case data never gets a silent default.
1. `bem.deformed_precurve`: false -> true (the flap channel; every validated two-way run has it on).
2. `bem.cone_structure`: false -> true, both participants (no effect at precone 0; with precone, a BEM coned and a structure not coned is an inconsistent model).
3. Fluid-side `skin_reference` of the gmsh blade mesh: `oml` -> `mid`, the solid side's default (two meshes of one interface must be the same surface).
4. `web_min_thickness`: none -> 0.001 m for meshes built from a case YAML; the `GmshBladeMesh` class default stays off (every structural anchor builds through it).
   Only if the three windIO v2 blades of the repository build with it; otherwise report and leave it.
5. `elements.family`: SHELL when the generator is a blade or rotor mesh, PLANE otherwise.
6. `bem.wind_speed`: 45 m/s silently -> required, with a clear error.
7. `NonlinearStatic` from YAML fails when `continuation_steps` is omitted (the runner passes None): fix.
8. Keys that are parsed and read by nothing (`solver_type`, `atol`, `rtol`, `stol`, `max_it`, `continuation`, `diagnostics_every`, `debug_interface`): a WARNING when a case sets one.
9. `chord_divisions` stays mandatory (a blade mesh is never built without a stated size); templates carry 20, the converged value.
Tracked case files without these keys are pinned to the old values, so that a stored case keeps its physics.

## Log
- L1 (2026-12-28) Explorers: our BEM is quasi-steady and evaluated at the instantaneous azimuth; wind and pitch are constant, so shear is the only periodic case with no
  source change. T56 and T123 (nonlinear, stopped at z 95.2 m) predate the mesher fix f7f18809. Smoke of the march on the login node: a backtracking on |R| took tiny
  steps and was removed.
- L2 (2026-12-28) G1 read: rigid 1P increment agrees with quasi-steady AeroDyn (torque +0.66 % / -0.12 deg, thrust +1.61 % / -0.11 deg) and fails in phase against the
  pre-set UA_Mod 3 reference (5.60 / 4.35 deg, limit 2.9). Attribution runs declared in ADDENDUM_2 before any coupled result. G3 passes (0.14 %, 0.12 deg at most).
- L3 (2026-12-28) Inventories read. No publishable figure exists (dead links; the old plot inputs are the invalid mirrored-twist campaign); no runnable example ships; README
  states L5 open. Layout: `docs/getting-started`, `docs/user-guide`, `docs/reference`, `docs/theory`, `docs/developer`, `docs/validation-report`.
- L4 (2026-12-28) Defects found by checking the theory against the code, confirmed by the parent in the source: (a) `rotor_performance.csv` Cp / Cq / Ct divide ONE blade's load by the
  whole disc; (b) `moment_of_inertia: auto` uses the diagonal of the consistent mass, not the lumped row sum (45 % of the exact value on a plate, worker's number); (c) `TableOmega` /
  `FunctionOmega` are silently frozen at omega(0) by `_map_omega_provider`; (d) `include_spin_softening: false` also removes Coriolis (`apply_ksp`, Rust). None touches a validated case (constant omega,
  all terms on, coefficients not used). Reported and NOT confirmed: the torque-driven speed update is first order (`rotor_physics.rs:841`); `Makefile.fedora` / `.wsl` pin preCICE 3.3.0 against a
  binding that needs 3.4. (d) is fixed in Rust only when no job loads the installed extension; until then a warning. Sign error of row N1 of the nonlinear pre-set corrected before any loaded state
  (`logs/nl_blade/ADDENDUM_1.md`).
- L5 (2026-12-28, S4) First figure read critically (`logs/dyn_shear/fig/rigid.png`): the uniform-wind panels showed another phase and almost twice the amplitude in our blade torque. The difference
  is a pure cosine of the azimuth (0.349 MN m at -0.1 deg) and disappears with AeroDyn's Skew_Mod 0 (ours +0.4 %, -0.3 deg): `logs/dyn_shear/SKEW.md`. The reason given in PRESET.md for comparing
  increments is now measured, not assumed.
- L6 (2026-12-28) OpenFAST flexible, UA_Mod 0, mu x 6 read (`logs/dyn_shear/flex_openfast.txt`, `fig/flex_openfast.png`): periodic (drift 1e-4 or less), no self-excitation. Unsteady airfoil aerodynamics
  delays the shear increment by 5.19 deg (torque), 4.28 (thrust), 2.54 (tip flap), 3.25 (edge) and lowers its amplitude by 2.1 - 2.9 %. EXPECTATION stated before the coupled run is read: against the
  pre-set reference ours should lead by about those angles; against the quasi-steady deck it should pass if structure and coupling are right. Figure read: the edge motion of the lightly damped deck still
  rings until about 45 s, so the edge row is taken from the last two turns only, as pre-set.
- L7 (2026-12-28) M7 done and committed (5d545642). Nonlinear march at 65 % of the centrifugal load, where the old mesh failed between 66 and 75 %.
- L8 (2026-12-28, S4) Report figures read by the worker and by the parent. New: E1 (hidden because the tests use 16 elements per side only). Dismissed: the "9 % lower Cn near stall" was a comparison of
  two directions (`test_bem_openfast_parity.py`, fixed: chord-normal on both sides); the soft torsion at 8 - 25 % of the span is real shell behaviour (CalculiX on the same mesh gives the same points, three
  meshes agree), not an extraction artefact, as the parent first suspected the text claimed; the edgewise drift of the rotating beam is the reference's missing shear.
- L9 (2026-12-28) E1 cause found (worker; figure read by the parent): the drill-membrane strain of Ko, Bathe & Zhang 2025 Eq. 18 (`b_drill_membrane_2025`, `mitc4.rs:1206`) uses the facet normal; on a curved mesh the
  nodal bending rotation has a component along it and is charged at membrane stiffness. With the term off the roof gives 0.945 / 0.973 / 0.989, the published MITC4 curve (0.943 / 0.973 / 0.989). Effect on the N20
  blade with the term x 0.1: deflections <= +0.21 %, twist <= +0.30 %, first 8 frequencies <= -0.10 %: no conclusion of L3 - L5 depends on it. The term cannot be removed (flat one-element-deep cantilever 0.997 -> 0.666).
  A bare factor 0.1 is NOT adopted: a correction with a physical basis is being tried first. Any change is in Rust, needs a rebuild and the re-measure of the L1 - L3 anchors, and is the user's decision.
- L10 (2026-12-28) L9 corrected: the drill term leaking bending accounts for about a fifth of the roof loss. The main cause is the membrane field: the code uses Eq. 27 of the 2017 paper; the 2025 paper (whose drill term the
  code has) uses an improved one, Eq. 24b. With 24b and no drill the port reproduces published MITC4+ (1.049 / 1.006 / 0.997 / 0.996 against 1.048 / 1.005 / 0.997 / 0.996); with 24b and the drill as coded
  0.958 / 0.979 / 0.990. N20 blade: tip deflection <= +0.21 %, twist <= 0.03 %, first 12 frequencies <= 0.08 %. UNEXPLAINED: in the paper the drill lowers the roof error slightly, in our code it raises it;
  the variant with the nodal director behaves like the paper but strains under rigid rotation (7e-3).
- L11 (2026-12-28) Defects found by the writer of the user guide (worker's evidence, not yet confirmed one by one). SILENT WRONG RESULTS: `LinearDynamic` ignores the case loads; a restart with the default
  `save_deformed_mesh: true` counts the deformation twice (thrust +25 %); `dirichlet.components` ignored; non-zero prescribed displacements ignored; `bem.n_blades` and the aerodynamic use of `bem.hub_radius`
  ignored (the blade file decides); misspelled keys ignored in most blocks of the structure file. CRASHES: `BEMStandalone` after its CSV, `compute_stresses` / `compute_strains`, `write_results` on static
  results, `to_dict` without material, `BoxSurfaceMesh` after another mesh. The validated cases use none of these paths: they do not restart, clamp every DOF of the root, state the same hub radius and blade
  number as the blade file, and carry only known keys.
- L12 (2026-12-28) E2 read, figure examined by the parent. Not adopted: curved coarse meshes improve (roof N=4 0.772 -> 0.958), but the present element IS the published MITC4/D on flat distorted meshes (within 0.06 %) and the
  revised one misses the published MITC4+/D by up to 4 %, loses 7.5 % on a trapezoidal cantilever and is 41 % too soft on a mirrored distorted roof at N=4. The paper's Eq. (B.2) as printed fails the patch test (1.8e-3). Blade
  N20: <= 0.21 %. Asking the authors would settle it. The report states this for the reader (chapter 1).
- L13 (2026-12-28) M8 done. The BEM output, twist, thrust and torque of the validated case and the rotor K, M, K_G are bit-identical to before (worker's check on one shared mesh, at rest and in one bent state). `family: PLANE`
  failed for every case and was the default of non-blade meshes: now refused, SHELL is the only family. OPEN, reported and not fixed: Rust double free in `static_linear.rs` when CG and GMRES both fail; the
  modal solver on some flat rectangular meshes finds a singular matrix (free rotation about the normal); `coupling.restart_max_time_gap` never reaches the solver; two misplaced keys in `parked_v50/solid_v50.yaml`; the
  coupling node order differs between processes. The long tests of M2 (11802636) run on a tree that changed under them: a full suite is needed at the end.
- L14 (2026-12-28) COUPLED SHEAR, N20, against the pre-set reference (OpenFAST, UA_Mod 3), once-per-revolution increment due to shear: S1 blade torque -2.58 % / +0.69 deg PASS; S2 blade thrust +14.21 % / -2.25 deg
  FAIL; S3 flap at 115.4 m +24.56 % / -5.84 deg FAIL; edge (diagnostic) +4.63 % / -6.06 deg. Against UA_Mod 0: torque -4.45 % / -4.63 deg, thrust +12.07 % / -6.71, flap +21.50 % / -7.98: ALL FAIL. THE EXPECTATION OF L6
  WAS WRONG: the gap is not unsteady aerodynamics. S1 passes by compensation (OpenFAST's unsteady delay against our extra lag); do not quote it alone. Runs periodic (drift <= 1.4e-6 shear, 3e-4 uniform); figure read.
  Verdict needs N30 (G4). Files: `logs/dyn_shear/coupled_n20.{txt,json}`, `fig/coupled_n20.png`, `fig/twist_n20.png`, `twist_to_load.txt`.
  CAUSE, partly shown: our section twists 0.20 / 0.26 deg nose-UP with the load at 0.6 / 0.8 R, OpenFAST's 0.006 / 0.047 the other way. The STATIC shell responses of T133 (flap and edge loads scaled by the 1P / mean ratios of
  thrust and torque, 0.115 and 0.245) give 0.20 / 0.30: it is the static bend-twist of the linear shell, not a dynamic defect; the same two limits as L5 (3.2 B, 3.3 C1), and an oscillating load meets them undiluted by the
  pitching moment. NOT CLOSED: twist plus flap velocity, linearised in our BEM, leave 45 % of the thrust gap and 79 % of the torque gap unexplained (geometry feedback not included; the flap shape is assumed).
  Consequence: the size of C1 on our own shell (task N2) now decides the dynamic result too. Root-search failures: one strip, a few windows, also inside the read window (t = 58.3 s): size not measured.
- L15 (2026-12-28) Long tests after the default change (11802636): 1265 passed, 6 failed, all registered. The tree changed during the run (L13), so a full suite on the final tree is still due. The documentation worker (M6) was cut by a
  usage limit with its moves staged and is resumed.
- L16 (2026-12-28) NONLINEAR MARCH, diagnosis at 85 - 90 % of the centrifugal load (`logs/nl_blade/diagnose.py`, job 11802766): the tangent has NO negative pivot, so the blade is not unstable there; Newton overshoots a soft
  trailing panel at z 94 - 95 m (steps of 4 mm where the skin is 2 - 3 mm thick) and falls into a two-cycle. Same place as T56 / T123, on the CORRECTED mesh: the defective strip was not the only cause (the pre-set suggested it).
  Remedy: energy line search and an extrapolated start (3 more tests); no change of the equations or of the convergence criterion. Job 11802771 resumes from 85 %.
- L17 (2026-12-28) Chapter 6 (coupled rotor at rated wind) written and its four figures read by the worker and the parent. To remember: THREE SONATA builds of the reference blade exist; against the first (default ply cut) our tip would
  fail (flap -5.3 %, edge -8.2 %); the choice of the third rests on fidelity to the blade file but was made after the results against the other two were known, and the chapter says so. The near-zero tip edge error is a zero crossing
  (4 - 5 % at 0.5 - 0.7 R). The sign of the torque change difference depends on the definition (nodal -0.30, BEM integral +0.28 points).
- L18 (2026-12-29) NONLINEAR STATIC, N20: THE PATH HAS A LIMIT POINT AT 86.2 % OF THE CENTRIFUGAL LOAD (no aerodynamic load yet). Along the converged states the trailing panel at z 94 - 95 m moves faster and faster (5 -> 88 mm per
  unit of load) and 1/rate^2 falls on a straight line that reaches zero at 0.862 (three nodes: 0.8620, 0.8620, 0.8624), the signature of a snap (`logs/nl_blade/panel_path.py`, `.png`). L16 is CORRECTED: "not unstable, only a
  numerical two-cycle" was wrong; the tangent is positive definite because every state is below the limit. The tangent itself is right (matches central differences to 3e-9, symmetric; `tangent_check.py`, job 11802868): no element
  defect. The targets 0.8625 and above had no nearby equilibrium. The panel motion is 5 - 9 mm on a 2 - 3 mm skin. Single mesh: whether the limit load is converged is NOT SHOWN. A pure centrifugal state is not a state
  of the running rotor: the aerodynamic load acts at the same time. Last attempt, bounded: job 11802872 looks for the state beyond the snap by energy minimisation (8 h). If it fails, the result is the limit point.
- L19 (2026-12-29) SHEAR VERDICT. N30 read (figure too): torque -2.51 % / +0.69 deg, thrust +14.31 % / -2.25, flap at 115.4 m +24.85 % / -5.83, edge +4.99 % / -6.07 (diagnostic). N20 against N30: 0.24 % and 0.01 deg at most on
  the verdict rows, so G4 PASSES and the gap is not the mesh. S1 PASS (by compensation, L14), S2 FAIL, S3 FAIL against the pre-set reference; all three fail against UA_Mod 0. The coupled model is NOT validated for periodic loads.
- L20 (2026-12-29) Chapter 7 (wind shear) written; figures read by the worker and the parent. L14 REFINED: with the pitching moment (2.3 % oscillation) the static estimate is 0.16 / 0.21 deg against 0.20 / 0.26 in the coupled run (0.20 / 0.30
  without it); a LINEAR beam would also twist nose-up (0.11 / 0.13), so more than half of the twist gap seems to be geometric nonlinearity (inference, not run). Gate G2 is not met by one series: the edge deflection of the lightly damped
  unsteady reference drifts 8.1 % (uniform) and 1.8 % (shear); edge is a diagnostic and the damped deck gives the same reading.
- L21 (2026-12-29) HANDOFF; the session was closed by the user while two jobs run. Read L14, L18 - L20 and this entry.
  1. Full suite: job 11802883, tree dffb5ce9, 6623 tests, log `logs/check/full-slurm-11802883.log`. Compare every failure with `scripts/known-red-full.txt` (22 entries); a new one is investigated. A "now-runs" list means nothing if the
     run was cut (11802876 was: wrong conftest, fixed). NEW-SKIP / now-passes entries: re-record only after reading them. The es 0.125 modal test needs 87 GB and about 1 h.
  2. Nonlinear static beyond the snap: job 11802872, `logs/nl_blade/march-11802872.out`, states in `$SCRATCH/nl_blade/n20`, budget 26000 s. If it reaches mu = lam = 1: rows N1 - N5 of `logs/nl_blade/PRESET.md` + ADDENDUM_1. If not: do
     not retry; the result is the snap at 0.862 of the centrifugal load on one mesh (L18).
  3. Then: chapter `docs/validation-report/08-nonlinear-blade.md` (announced as in preparation in the report README; figure from `logs/nl_blade/panel_path.py`), and `docs/theory/limits.md` section 1 with the outcome.
  4. Final check: links, `extract_data.py --check`, old document paths in `AGENTS.md` (15 lines, `docs/X.md` -> `docs/records/X.md`) and its registry count, `.pi` skill, `validation_matrix.py check`.
  5. PUSH ONLY WITH THE USER'S WORD. Everything is on `feat/windio2-support`, local. `element/membrane-2025` (not adopted) is local too.
  Open with the user: how to go on towards the tower passage (thesis on mean values with declared limits, or a geometrically nonlinear coupled shell first); the membrane field (recommended: leave it).
- L22 (2026-12-29) USER'S CRITERION (verbatim): "recuerda q es una validacion codigo-vs-codigo entonces lo que no odemos es dejar ninguna diferencia sin explicacion, pero las que tenemos pudieran ser o fisicas o de
  implementacion o limites de modelos que comparamos"; literature allowed as evidence. LEDGER:

  | difference | cause | class | evidence |
  |---|---|---|---|
  | shear: thrust +12 / +14 %, flap +22 / +25 %, torque phase | linear structure: sections twist nose-up, then more load, then more flap motion | limit of our model | `logs/beam_increment/` (one beam, linear +0.110 / +0.134 deg, nonlinear +0.008 / -0.027, OpenFAST -0.006 / -0.047; pre-set bb0edfdf); `logs/dyn_shear/replay.txt` (our BEM under OpenFAST's motion +3.5 % -0.5 deg / +0.4 % -0.2 deg; under ours it returns our run); `flap_from_load.txt`. Replaces the 45 % / 79 % left over of chapter 7 |
  | rigid rotor: total thrust -0.5 .. -0.7 % with equal section forces | CCBlade moves a station that sits on the tip radius and drops part of the last interval; full interval +0.1 .. +0.2 % | implementation of the integration rule (CCBlade), station layout | `logs/dyn_shear/tip_station.txt` |
  | Zhou: tip edge +14.5 % | blade sections: OpenFAST alone spans -1.28 .. -1.51 m over four sets; same sections as the shell -1.39 against our -1.40 | input data of the paper, not stated | T110 `report.json` |
  | Zhou: change of thrust +1.8 points | as the first row: OpenFAST -13.2 .. -13.5 with every set | limit of our model | T110 |
  | Zhou: change of power +1.7 points | OPEN. Not our structure (OpenFAST -6.6 .. -7.1, ours -6.7); OpenFAST's vortex wake moves it 0.6 towards or 2.1 away (T38 15.3) | side of the paper | T110, T38 |
  | roof, coarse meshes | membrane field (four fifths), drilling term (one fifth; its sign against the paper OPEN) | implementation choice | L9, L10, L12 |
  | material: 1.57 % of the skin elements of N20 off by > 5 % (limit 1 %) | all lie in the trailing-edge strip (first and last twentieth of the contour) at z > 80 m, consistent with the deliberate fill of f7f18809 (not matched element by element); 0.25 % of the area against 0.47 % on es 0.25, mass +0.012 %: the test counts elements and N20 has more small ones there | deliberate | `logs/material_n20/` |
  | shell against linear beam, twist under flapwise load | taper: at 0.6 R A_K +0.20 deg of G_K 0.235 deg (K only, T115, independently verified, L250 / L251 of `l5-two-way.md`); 0.8 / 0.95 R withheld there; no independent 3-D model of the real blade. My first text of this row said "estimate, not shown": wrong | limit of the reference beam | `logs/l5_twoway/t115/` |
  | jumps of the mass curve near 25 % and 32 % of the span (chapter 3) | the reading bins whole rows of elements; assigned against windIO mass of every 0.5 m slice, z 20 - 50 m, within 0.31 % (N20) and 0.17 % (es 0.25) | post-processing | `logs/material_n20/rows*` |
  | 2nd edgewise mode of the 22 MW blade at rated speed, -1.22 % against CalculiX (limit 1 %) | OPEN; parked it agrees within 0.06 % | - | chapter 3 |
  | twist peak at 0.98 - 0.99 R | OPEN; outside the usable range of the read | - | chapter 7 |

  Suite: 11803070 (9 known red, 55 passed, gate OK) and 11803074 (tools/tests 3847 passed, 8 skipped, 0 failed) read.
- L23 (2026-12-29) USER'S HYPOTHESIS (verbatim): "si esta testado completamente y con buenos resultados el solver de elementos finitos y los elementos shell,los problemas en el aerogenerador solo pueden estar en:"
  "el modelo, el mallador, el acomplamiento, las herramientas de postprocesamiento". Checked against the ledger. MODEL: yes, the main cause (linear structure; beam reference without taper coupling). MESHER: material right
  slice by slice; CalculiX does not test it (same mesh); the panel at z 95 m is where the file itself has a skin of 2 - 3 mm. COUPLING: cleared in shear by the replay (one mesh, one wind speed). POST-PROCESSING: the mass
  jumps; and the twist read, which is also an input of the BEM (`flat_cut` against `box_skin`: about 2 points of the change of thrust). Not covered by the premise: the solver and elements are validated in the linear range only.
- L24 (2026-12-29) TRAILING-EDGE ADHESIVE, asked by the user ("que dice el modelo fisico? y esa sera la respuesta"). The published windIO file (byte-identical to upstream master, blob 64d7f0e4) defines the material
  (line 1087) and NO layer uses it; NREL/TP-5000-75698 (text read) does not contain the word; SONATA `converter_WT.py` adds it outboard of eta 0.2, so the BeamDyn references of L5 (0R included, `t92/README.md`) have it.
  Consequence: the shell stays as the file (S5 of `l3-v2-closure.md`, standing decision of the user); no adhesive run is launched. GJ over deck at eta 0.8: 0.957 with, 0.815 without (L31 there).
- L25 (2026-12-29) STALE BLADE NUMBERS IN CHAPTER 3, FOUND AND CORRECTED. Trigger: job 11803072 printed 1T -5.49 / 3E -5.55 / 4F -7.17 % where the report had -7.07 / -5.05 / "not identified". Causes: group 23 of the
  store dates from 2026-10-28 (windIO 1.x file and the deleted mesher); groups 38 / 39 / 40 from 2026-11-30, before f7f18809 (trailing-edge fill). Against us: mid-span EI_flap 4.97 -> 5.23 % (pass -> FAIL, already in
  known-red), 4F now identified (MAC 0.957) and FAIL, tip force edgewise against SONATA default -4.82 -> -6.07 % (FAIL; full cap passes). In favour: tip force flapwise 3.42 -> 1.58, edgewise 11.93 -> 10.46, 1T 7.07 -> 5.49.
  Report now reads `logs/blade_current/residuals.txt` (jobs 11803069 - 72) through `current_blade()`; the STORE IS UNTOUCHED (rule: `--write` only when `same`): re-recording 23 / 38 / 39 / 40 and 11 is a user decision.
  Still from the mesh before the fix, and said so in the text: span curves, layup-against-shell table, three-blade comparison, effect-on-rotor table. Unchanged today: S-7 ratio 1.1761 (report 1.1764), groups 3 and 18
  identical, group 11 rotor totals within 0.002 points.
- L26 (2026-12-29) COMBINED MARCH: 11803105 reached no state (25 % step of the aerodynamic load too large for the minimiser from zero); 11803106 cancelled by me after 22 s. Small first steps and Newton first (cff7fbfa),
  note in `logs/nl_blade/PRESET_2_note.md`. Ids of the new jobs: `$SCRATCH/tmp/nl_together.ids`.
- L27 (2026-12-29) USER DECISION ("si" to recording today's measurements of groups 23, 38, 39, 40 and 11, no tolerance touched): STORE UPDATED. 23 / 38 / 39 / 40 read from the logs of jobs 11803069 - 72 through the tool's
  own `regression --write` (prints taken from the logs, revision eda52081; src, crates and tests identical from there to HEAD); 11 re-run (51 s). Rows compared with HEAD: identical apart from `measured`. `check`: 412 rows,
  0 errors. The report reads the store again. Prose of `contract.yaml` that quotes the old numbers was not rewritten. March: 11803147 (dev) running, 11803148 (long, 8 h) after it.
- L28 (2026-12-29) MESH SERIES, job 11803073: 1 passed (64 min). Shell against CalculiX, worst of 8 modes 2.44 / 0.94 / 0.98 % at 0.25 / 0.177 / 0.125 m, first seven at most 0.45 %. The report table (13.98 / 8.26 / 5.23 / 0.93 at
  0.5 / 0.35 / 0.25 / 0.125) was the October series of the deleted mesher: replaced, source `logs/blade_current/mesh_series.txt`. STORE group 5 still holds that October series (13.98 % FAIL): not in the user's
  authorisation of L27, not written. With this the full-suite coverage is the union of 11802883 and the reruns 11803069 - 74; the new skip of 11803071 (`test_full_cached_mesh_has_what_v1_consumers_read`) passes when run again.
- L29 (2026-12-29) USER DECISION ("si" to recording group 5): store group 5 now 0.0507 % (bound 1 %) and 0.9843 % (bound 5 %), job 11803073, no tolerance touched. MARCH 11803147: first converged state of the combined
  path, mu = lam = 0.02, tip 0.31 m flapwise, seven tangents.
- L30 (2026-12-29) MATERIAL N30 (job 11803164, the output lost earlier, repeated): 798 of 70722 skin elements differ > 5 % (1.13 %, 0.25 % of the area), all in the last strip at the trailing edge, z > 80 m; mass +0.011 %.
  Same picture as N20 and element size 0.25: the deliberate trailing-edge fill, no assignment error. MARCH 11803148 stalls at mu = lam = 0.05 (Newton residual down to 8e-3, then growing); weakest mode of the 0.02 state
  under calculation (11803165, `logs/nl_blade/smallest_eigenvalue_together.py`). User preference: single-node jobs go to `sequana_cpu` first.
- L31 (2026-12-29) 11803165 READ, AND MY FIRST READING OF IT WITHDRAWN: smallest eigenvalue 0.0087 at mu = lam = 0.02 against K_T(0), six modes clustered at z 104 - 105 m, 0 negative pivots. I told the user "0.9 % of the
  stiffness left": wrong. In the K0 metric lambda falls as (deflection / thickness)^-2 without loss of stability (lambda mu^2 = 0.0019 constant from mu 0.25 to 0.8 on the centrifugal path; only its collapse after 0.85 is the
  limit point; advisor). `critical_if_linear` in `smallest_eigenvalue_together.json` means nothing for the same reason. Test that decides: modes with the lumped-mass metric at 0 and at 0.02, and the spanwise strain of the
  panel (`logs/nl_blade/panel_modes.py`, job 11803168). Skin there: 2.2 mm triax + 1 mm coating, no core (windIO). No resubmission with other steps before that is read.
- L32 (2026-12-29) PANEL MODES WITH THE MASS METRIC (11803168, `logs/nl_blade/panel_modes_mass_metric.json`), states 0 / 0.02 / 0.035 of both loads, 0 negative pivots in all three. Global modes unmoved (0.518 / 0.684 / 1.481 Hz).
  Panel modes at z 100 - 104 m: about 4.3 -> 3.8 -> 3.6 Hz (tracked by place only; they mix with 1T at 3.85 Hz): slow softening, no approach to zero up to 0.035. Spanwise strain there -28 to +31e-6 at 0.035, compression
  on one side of the section only. NOT a proof that there is no snap between 0.035 and 0.05: on the centrifugal path the collapse came in the last 5 % before the limit, and at 0.05 the Newton residual grows by a constant
  factor 1.85, as along an unstable direction. State 0.035 converged (tip 0.542 m, proportional to the load). Deciding run: pseudo-time from 0.035 (`--robust`, own folder), beside 11803148.
- S5 (user, 2026-12-29, verbatim): "recuerda que la validacion que tenemos es solo comparaciones codivo - codigo que no podemos verificar realmente la realidad porque no tenemos ensayos de laboratorio o elementos teoricos para este modelo." Applied: the
  report README opens with what each kind of comparison can and cannot show and defines "validated"; README likewise; "real blade" is not said of a reference design.
- S6 (user, 2026-12-29, verbatim): "entonces lo que puedes hacer es buscar en la literatura cintifica existentes otros arbitros para comparar o explicar lo que estamos obteniendo. O sa me explico estamos comparando codigos numericos con metodos numericos en el mismo modelo fisico, pero cada modelo numerico y codigo tiene sus limitaciones. lo que no podemos aceptar son errores de implementacion de nuestro codigo o de implementacion del modelo. Pero si podemos aceptar diferencias explicables entre los modelos existentes ya que por definicio deben dar resultados diferentes aunque cercanos, pero si representar el fenomeno fisico. ejemplo muy burdo pero ilustrativo un codigo no puede dar una flexion positiva y otro flexion negativa, eviedentemente eso seria un herror que uno de los dos no esta modelando bien la fisica del problema, y esos son los casos inaceptables"
- S7 (user, 2026-12-29, verbatim, correcting an earlier message that called the 5 % arbitrary): "la verdad ese 5% no fue arbitrario fue el margen que le di a nuestra implementacion de codigo contra modelos teoricos, en ese caso si era inaceptable tener una diferencia mayor que el 5% en problemas simples o de literatura para problemas ya convergidos. para el modelo del aerogenerador es solo una reverencia digamos que visual para mantener algun criterio de cercania pero no es estricto". Written into the report README, README and chapters 7 and 9. No verdict changed.
- S8 (user, 2026-12-29, verbatim): "recuerda siempre releer los articulos los codigos y los resultados antes de ponerlos en el informe para no usar datos viejos, desactualizados o mal calculados"; "siempre qu encuentres errores quiere decir que luego de corregirlos pueden haber mas entonces debes iterar varias veces".
- L33 (2026-12-29) COMBINED PATH CLOSED, LITERATURE CHAPTER WRITTEN. (a) Both loads together: limit 4.88 % from the speed of three nodes and from the stiffness of the panel's own pattern (0.001282 at 4.8125 %, 0.000684 at 4.8594 %; the smallest
  eigenvalue alone mixes two places, 104 m and 95 m). Prediction for the state 4.8711 %: about 4.2e-4 at z 95 m (job 11803365, running). March 11803184 (pseudo-time at 5 %) found no state beyond; no further march. (b) Chapter 9
  (`docs/validation-report/09-other-studies.md`). Gözcü, Barlas, Dou 2023 (WES 8, 109), this same blade: linear tip axial +0.84 m, HAWC2 -0.41 m, linear torsion out of phase. Our two sign-opposed quantities are therefore a limit of linear theory, and
  by S6 the linear shell must not be used for them. (c) First pass of re-reading found three errors of mine in the draft (Tavares: middle-surface shells also 5 - 10 % soft; torsion range of beams incomplete; Trigaux's cause omitted), the second one
  more (overstated induction claim). (d) NEW ARBITER: IEA Task 47 case V2.2 (this rotor, 7.5 m/s, about 11 codes with torsion): OpenFAST / BeamDyn has nearly the smallest twist of all. Pre-set `logs/task47/PRESET.md` (hash in `PRESET.sha256`),
  OpenFAST job 11803382, smoke of the shell case 11803375; the shell runs are submitted only after OpenFAST meets the published BeamDyn curves. The earlier Trigaux comparison (T118) is not quoted in the report: older mesher and twist read.
- S9 (user, 2026-12-29, verbatim): "otra cosa es que lo importante de este codigo es el modelo estructural, puede que una diferencia con otros modelos la explique modelo con un modelo de fluido mas completo que el nuestro." To apply: every open or explained difference gets a side, structure or fluid, by a measurement that changes only one of them; "a better fluid model" is a hypothesis until such a measurement exists.
- L34 (2026-12-29) S9 TESTED: FLUID OR STRUCTURE. Task 47 V2.2, same structure with another fluid (figures 4.8, 4.9; structures from table 4.2): twist at 110 m BeamDyn BEM / OLAF -1.64 / -1.64, HAWC2 BEM / near wake -2.32 / -2.32, HAWC2 / EllipSys3D
  -2.32 / -2.16; all BEM codes with torsion -1.64 to -2.61. Edge at 118 m BEM / OLAF 0.69 / 0.76 m (read twice, two scripts). Reading: twist and thrust change are structure; the change of power against Zhou may be fluid, not shown (T38 OLAF test moves
  either way with the vortex smoothing); the edge row against Zhou is not explained by a vortex wake (wrong direction). Limits: one steady wind speed; EllipSys3D's structure is "multi-body" in table 4.2, not proven identical to HAWC2's.
- L35 (2026-12-29) TWO RESULTS. (a) Job 11803365, state 4.8711 %: panel stiffness 4.395e-4 at z 94.85 m; predicted 4.16e-4 (4.2e-4 in L33); the square still reaches zero at 4.88 %. Chapter 8 and its figure updated. (b) Task 47 OpenFAST gate MET
  (job 11803382, `logs/task47/gate.json`): our OpenFAST is within 0.116 deg of the IWES BeamDyn curve and 0.195 deg of the NREL one between 60 and 118 m (limit 0.3). Weight changes the tip twist by 0.003 deg. The shell runs wait only for the smoke 11803375.
- L36 (2026-12-29) Task 47 smoke 11803375 clean: 40 of 40 windows converged, root-search failures only in intermediate sub-iterations (20 rows, none converged; the Zhou runs show the same). Shell runs submitted: N20 11803391, N30 11803392
  (`scripts/slurm/task47_shell.sbatch`, 60 s). To read when they end: health check, rigid twin (`tools/l5tw_t5_rigid.py`), then `logs/task47/PRESET.md`.
- L37 (2026-12-29) INDEPENDENT FACT CHECK OF CHAPTER 9 (pass 3), about 130 claims, 12 groups of problems; all checked against the sources by me and corrected. The important ones: (a) Gözcü 2023 publishes the axial sign (same blade) but NOT our twist reversal in
  shear: theirs is under oscillating edgewise weight, mean torsion of equal sign; our evidence for the twist is `logs/beam_increment`. This corrects L33 (b) and what the user was told. (b) Task 47 section 3.4.2: in shear, BEM load amplitudes up to 20 % above
  FVW and CFD (2.3 MW turbine): our reference OpenFAST shares our BEM, so S9 has support there. (c) Antunes under pure torsion and Zhang's 4.30 Hz are against us and were missing. (d) `logs/beam_increment/run.py` ran four threads over a shared driver writer and
  spoiled `minus_half`; now serial: half step -0.0271 at 0.8 R against -0.0269, the quoted values stand. (e) Axial tip movement on the CURRENT runs (`logs/tip_axial`): N20 +0.792, N30 +0.795 m, OpenFAST 0R -0.419 m (L180: +0.896 / -0.609, older runs).
  The watchpoint log is in fixed axes; undo the rotation before reading it. Pass 4 requested.
- L38 (2026-12-29) PASS 4 (independent, second full read of chapter 9): NOT CLEAN, corrected. The main one: nonlinearity reverses the twist of the BEAM but is only a half to two thirds of the shell's difference (chapter 7); with it the shell would still turn
  +0.05 to +0.10 deg nose-up, the rest attributed to taper and only partly shown. So the second sign-opposed quantity is NOT fully explained: open item. Also the report README still carried two withdrawn statements. Pass 5: only the edited passages.
- L39 (2026-12-29) PASS 5 (independent, edited passages): three contradictions between documents (repository README, chapter 7 "wrong way", rigid blades of Task 47 V1.4 / V1.5 not said) and three wordings, corrected. The literature tables were clean. Pass 6: consistency of the twist statement over all documents.
- L40 (2026-12-29) PASS 6 (own, consistency and the one value the reader could not trace): L116 value confirmed (+0.0573 / -0.0128 m of 0.194 m). Reading `logs/l5_twoway/t38/README.md` section 4.3 for it showed a result of ours missing from the report: Zhou's published
  loads (digitised) on our shell move the tip edge -1.4368 -> -1.3059 m, 60 % of the gap to -1.22 (upper estimate: their power is 14.10 MW against 14.76 stated; older mesher). So the edge row is blade data AND / OR loads, not separated; chapters 6, 9 and the README
  corrected. Supports S9 for the comparison with Zhou, does not prove the fluid (loads also depend on pitch and airfoils).
- L41 (2026-12-29) PASS 7 (independent, last commit): twist statements clean everywhere; the new edgewise statement lacked its conditions (pitching moment ours: -1.4114 m with none; older mesh, N20, no weight; loads include the deformation of Zhou's blade). Added in chapters 6 and 9; L40 "upper estimate" is withdrawn: probably high for the power, unbounded for the moment.
- L42 (2026-12-29) PASS 8 (independent, last commit): one sentence (vortex wake on the edge deflection, limit true only towards Zhou; `proxy.json`: +0.057 to -0.211 m of 0.194) corrected and checked over the 14 load sets by me. Everything else clean.
- L43 (2026-12-29) 16 studies of chapter 9 entered in `docs/validation/references.yaml` (bibliographic data from Crossref / DataCite, what was read stated per entry; zhang2023 NOT read); three older citation sites that had moved are corrected.
- S10 (user, 2026-12-30, verbatim, on the options for the trailing-edge adhesive: 1 remove it from the beam reference, 2 tie the two faces of our shell, 3 solid adhesive in CalculiX): "y si hacemos las 3 en paralelo y comparamos resultados?". Taken as the go-ahead for 2 and 3 as a SENSITIVITY study; the production shell stays as the file (S5 of `l3-v2-closure.md`).
- L44 (2026-12-30) ZHANG 2023 READ (PDF supplied by the user); HYPOTHESIS REJECTED. Its table 4 / figure 7 list no unidirectional edge glass. Pre-set `logs/zhang2023/PRESET.md`, job 11803416: replacing the three `glass_uni` layers by foam moves our 1E
  0.684 -> 0.405 Hz (N20 0.4058, N30 0.4052) against 0.547, and 1F 0.518 -> 0.540 against 0.465. The distance to 1E is unchanged (+0.137 -> -0.142 Hz): class NOT. The omission is a fact of the text, not the explanation. No conclusion is drawn from its frequencies, torsion included.
- L45 (2026-12-30) TRAILING-EDGE STATES, design (S10). CORRECTION: SONATA `noadh` deletes the adhesive cells after the plies were trimmed there, so it is an OPEN edge with missing material, not "the blade as the file"; our shell is closed on one shared line of nodes. L31 (one station, "four methods agree at 0.80") is qualified
  by L117, L118, L127. Three states x three families, pre-set `logs/te_states/PRESET.md`, job 11803440 (solid sections, softened SONATA). Literature found: Maes et al. (WES 2024): shell 19.5 % more compliant in torsion than a solid, 17 % when the solid drops what the shell cannot represent; Camarena et al. (2024 preprint).
- S11 (user, 2026-12-30, verbatim): "tambien puedes seguir buscando mas referencias a ver si alguna habla del adhesivo" and "esos articulos estudia descargalos para nuestra carpeta de articulos, analizalos detalladamente analiza sus referencias para ver si puedes encontrar mas cosas valiosas".
- L46 (2026-12-30) LITERATURE ON THE BOND LINE AND TORSION. Ten open PDFs stored in `.sources/papers/` (ignored by git): Maes 2024 (+ author reply), Zahle 2024 (IEA 22 MW), Noever-Castelos 2022, Willberg 2021, Antunes 2024, Werthen 2024, Peeters 2018 (two), Lekou 2015. NOT obtained: Camarena 2024 preprint (site returns 403; read as extracted
  text), Haselbach et al. ECCM21 2024 (DTU 12.6 m, 403; abstract only), Berring / Branner ICCM16 2007 (abstracts only), Maes thesis (403), Tavares 2022 (extracted text). MEASURED torsion: Willberg, 20 m blade, shell with solid glue and offset nodes, test -> model: LC2 z 14 m -4.32 -> -5.08 deg, LC3 z 17.7 m -7.42 -> -11.78 deg;
  Noever-Castelos, 20 m blade, same kind of model, first torsion frequency -5.62 % (free) and -11.76 % (rig). CAUTION: Maes (19.5 %) and these two put the shell nodes on the OUTER surface, a known torsion error by itself; ours is on the mid surface. The closest published figure for a mid-surface shell is Tavares: 11 to 19 % more twist than the solid, with glue included and part of it due to extra
  thickness in that solid. Hence "19.5 % there, 18 % here" is NOT a like-for-like agreement.
- S12 (user, 2026-12-30, verbatim): "ya los descargue y adicione polymers-14-03937.pdf q me parecio interesante". All four missing papers are now held (Haselbach ECCM21 2024, twice and identical; Branner ICCM16 2007 part II; Maes thesis 2021; Camarena 2024 preprint).
- L47 (2026-12-30) TESTED BLADES IN TORSION, read. Branner (section of a full-scale blade, MSC Nastran, linear, webs glued): twist deviation from the TEST: outer-surface shell 32 %, MID-surface shell 10-12 % (the authors suspect their rigid links), shell + solid 1-4 % outboard, 5-9 % inboard. Haselbach (DTU 12.6 m, pure torsion, figure 10, read by eye): test and
  solids about 3.3 deg at the tip, beam 3.5, outer-surface shells 3.7-3.8 (12 to 15 % more); flap deflection right in all; its beams carry no edge adhesive. Maes thesis: four small glass beams tested; beam with one web (D3): shells +13.3 % torsional compliance over the solid, +10.1 % over the test; it is a FLAT-FLANGED small beam without trailing edge, so
  the edge glue cannot be the only cause of a soft shell. Moraras 2022 (polymers): 1:10 blade in torsion, strains and stresses, no torsional stiffness against a model: little use here.
  CANDIDATE BENCHMARK (first with experiment): the Maes beams D1, D2, D3, D5: dimensions, tested ply properties, lay-ups, measured compliances and Abaqus / BECAS / VABS values are printed. Not started; to be decided.
- L48 (2026-12-30) TE STATES, partial (job 11803440 still running). SONATA soft glue / glued GJ: 0.873, 0.842, 0.843, 0.875, 0.944, 0.985, 0.992, 0.990 at 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95: prediction 2 (within 3 %) FAILS inboard of 0.8. Solid B / C: 0.983 at z 93.6 m, 0.990 at 105.3 m; C2 / C 1.028 at 105.3 m; A / C 0.929 at 105.3 m.
- S13 (user, 2026-12-30, verbatim): "borrala tu si quieres. entonces puedes seguir buscando referencias, pero ya estamos sobr euna pista buena, q el modelo representa q los modelos shell son mas blandos y ya eso parece ser un hecho probado ya que muchos autores llegan a la misma conclusion." The duplicate Haselbach file was deleted after `cmp` (identical).
- L49 (2026-12-30) SEARCH FOR SUPPORT AND FOR COUNTEREXAMPLES. "Shells are softer in torsion" is frequent, NOT universal.
  For, mid surface: Tavares 2022 (43 m): solid about 10 % stiffer than the mid-surface shell, outer-surface shell 30 % softer than the solid; about 5 % remains with the improved solid; raising the drilling stiffness repairs the OUTER-surface shell and makes the mid-surface one worse (default best). Branner: 10-12 % off the test.
  Against: Camarena, "A critical verification of beam and shell models" (OSTI 2566659, 100 m blade, core and faces resolved by solids, edge adhesive as solids in the shell model): outer-surface shell twist 24 % too LOW (stiffer), beam 5.6 % too high; shell twist still depends on its mesh. Blasques 2015 (DTU 10 MW, outer-surface shell against BECAS sections meshed from the shell):
  first torsion equal within 0.04 %. Isotropic box of Bitsche 2015: mid-surface shell twist 0.995, offset nodes 1.069: the mid-surface shell element itself is right; the cause must be looked for in what the model leaves out (joints, edge bond, thickness steps, through-thickness geometry), not in the element.
  OURS against our own solids (T72, closed edge, GJ_eff): shell / solid 0.960, 0.952, 0.939, 0.881 at z 55, 70, 85, 100 m: 4 to 12 % softer, the size of the mid-surface literature. Remaining te_states cases resubmitted (sequana_cpu, after 11803440).
