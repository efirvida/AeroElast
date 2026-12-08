# fsi-analytic-ladder

Verify the production rotor FSI stepper and the two-way coupling flow on problems with a closed-form or tabulated solution, simpler
than the blade, so flow errors are separated from model errors. The known blade problems (l5-two-way T16) run in parallel (S5). Resume: this file, then `mem_search "fsi-analytic-ladder"`.

## Specs

- S1 (user) "ya probaste validar con un problema que tenga solucion teorica mas simple que la pala?"
- S2 (user) "una busqueda bibliografica tal vez te podria dar un ejemplo que pueda validar el solver y el flujo FSI, asi se descarta
  los errores de modelo de los errores de flujo FSI, lueo focarnos en el modelo"
- S3 (parent proposal, approved by the user with "vamos asi") Three cases, in this order, on the production stepper
  (`run_rotor_fsi_solver` path) and the production coupling flow:
  1. integrator and mass: clamped beam, free vibration and step load; reference Euler-Bernoulli (frequency; dynamic peak = 2 x static);
  2. rotating frame, K_G and K_SP: uniform rotating beam; reference Wright, Smith, Thresher, Wang 1982 (J. Appl. Mech., exact
     Frobenius frequencies, tabulated), flap modes 1-3 vs Omega;
  3. two-way loop: straight uniform clamped wing under strip theory, torsional divergence; reference Hodges and Pierce (static
     aeroelasticity): GJ theta'' + q c e a (alpha0 + theta) = 0, clamped root, free tip; q_D = pi^2 GJ / (4 l^2 e c a); the twist
     distribution and its amplification at several q below q_D. The tip expression theta(l) = alpha0 (1/cos(lambda l) - 1),
     lambda^2 = q c e a / GJ, was derived by the parent and must be checked against the book before it is used as a reference.
- S4 (same approval) "El primero sirve de test RED para el fix de masa en Rust." The mass defect is l5-two-way L40
  (crates/aeroelast-py/src/fsi.rs:648-653; same positional pattern at fsi.rs:186, 376, 1107, not audited).
- S5 (user, L2; replaces the approved pause) "y tambien puedes hacerlo en paralelo, mientras resuelves los problemas onocidos de la
  pala, puedes implementar los ejemlos teoricos". The blade's known problems (l5-two-way T16 web-end floor) run in parallel with
  this ladder; no blade TRANSIENT number is read as evidence before T2 closes.
- S6 (AGENTS.md physics discipline, binding here) every number has a metric, an independent reference and a tolerance written
  before the run; convergence trend, not a single mesh; no band is widened to pass; null and negative results are reported.

## Tasks

- T0 | S3 | explorer | done (L3) | map: how to drive the production stepper on a simple mesh without a blade, which mesh and
  reference helpers exist, whether the BEM can run pure strip theory or a synthetic aero participant is needed | -
- T1 | S3.1 S4 S6 | worker (with T2, one unit) | pending | case 1 on the stepper as the FSI bindings build it: preCICE-free entry
  sharing the bindings' reduction + mass construction; closed box cantilever (analytic_beam_helpers.build_box); free-vibration
  period and step-load peak; references parked_reference / Timoshenko and the stepper-vs-own-modal period with the Newmark
  average-acceleration elongation; RED on the current mass | -
- T2 | S4 | worker (with T1) | pending | fix the stepper mass in Rust at the four positional sites (one shared function, row sum
  by reduced row index), cargo tests; NO maturin rebuild into the shared environment by the worker (parent rebuilds when no blade
  job runs), then case 1 GREEN, differential check, full-suite measurement | -
- T3 | S3.2 S6 | TBD (needs the T1 entry) | pending | case 2: rotating uniform box, free vibration on the stepper with K_G + K_SP vs
  rotating_beam_ritz / Wright et al. 1982 (the modal-level check already exists: test_analytic_beam_closed_section.py) | -
- T4 | S3.3 S6 | TBD | pending | case 3: strip-theory torsional divergence through the production coupling flow (synthetic aero at
  the BEMFSIParticipant._compute_forces seam, production ForceProjector, _section_rotation and the preCICE two-process loop),
  amplification curve vs the closed form | -
- T5 | S2 S5 | parent | pending | verdict per case, what it clears or implicates (flow vs model), hand back to l5-two-way | -

## Log

- L1 (2026-12-08) User: "ya probaste validar con un problema que tenga solucion teorica mas simple que la pala?" Parent: no test of
  the rotor stepper against a theoretical solution exists; tests that touch run_rotor_fsi_solver are wiring/smoke tests (grep of
  tests/, names and docstrings only). User: "una busqueda bibliografica tal vez te podria dar un ejemplo que pueda validar el
  solver y el flujo FSI, asi se descarta los errores de modelo de los errores de flujo FSI, lueo focarnos en el modelo". Parent:
  literature search (Wright et al. 1982 doi 10.1115/1.3161966; Hodges and Pierce static aeroelasticity doi
  10.1017/cbo9780511809170.004; optional Kane, Ryan, Banerjee 1987 spin-up doi 10.2514/3.20195, numerical reference, deferred;
  pyBModes uses the Wright tables via Bir 2009 Table 3a at 0.5 %), proposal S3-S5. User: "vamos asi".
  Declared limits of the ladder: case 3 needs pure strip theory (no induction, no tip loss) - if the BEM cannot be configured so, a
  synthetic aero participant on the same projection/read path validates the FSI flow, not the BEM engine (closed rigid in L4); the
  isotropic wing has no bend-twist coupling, which is 96 % of the blade's 0.6 R twist gap (l5-two-way L34): that stays a model
  question.
- L2 (2026-12-08) User: "y tambien puedes hacerlo en paralelo, mientras resuelves los problemas onocidos de la pala, puedes
  implementar los ejemlos teoricos". S5 rewritten; l5-two-way T16 opened for the web-end floor.
- L3 (2026-12-08, T0 explorer map; read, not run) (a) Every FSI pyfunction needs a live preCICE participant
  (rotor_fsi.rs:759); no dummy fluid participant and no preCICE-free entry exist; the tests that call run_rotor_fsi_solver assert
  only pytest.raises (tests/validation/rotor/test_rotor_rust_parity.py:797-1070). (b) The positional mass block is identical at
  fsi.rs:186-190 (run_fsi_solver, LinearDynamicFSISolver), 375-379 (run_stress_stiffened_fsi_solver), 648-652 (run_rotor_fsi_solver,
  production) and 1106-1110 (inertial rotor); it is correct only for a diagonal COO of n_free ordered entries, which the comment at
  fsi.rs:182 and linear_dynamic.py:189 assume ("Python always passes M already row-sum lumped"); rotor.py:1483-1488 passes the
  consistent M (comment: lumped mass diverged) through _petsc_to_coo (linear_dynamic.py:151-161, CSR row-major). Which callers pass
  a lumped M is NOT settled for the other three sites. (c) Helpers: tests/validation/benchmarks/analytic_beam_helpers.py (build_box,
  parked_reference, timoshenko_reference, rotating_beam_ritz, static_rigidities); Bredt GJ in tests/test_box_torsion_bending_benchmark.py;
  the modal Southwell check exists (test_analytic_beam_closed_section.py, K_flap 0.19 %, K_lag 0.60 %, ~551 s on SLURM). (d) BEM:
  CCBlade is built without tiploss/hubloss/wakerotation flags (engine.py:244-300), pure strip theory is not configurable; narrowest
  seam for a synthetic aero law is BEMFSIParticipant._compute_forces (fsi_participant.py:1350-1435); two OS processes via preCICE.
  Parent decisions: the mass fix is a row sum by reduced row index (the documented intent, and what m_lumped_full at fsi.rs:664-669
  already does); case 1 gets a preCICE-free pyfunction that shares the reduction + mass + stepper construction with the FSI
  bindings, so the test exercises the production construction, not a copy; the full preCICE loop is exercised by case 3.
