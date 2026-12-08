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
- T1 | S3.1 S4 S6 | worker (with T2, one unit) | done (L4, ca7ff689; L7 on the installed extension) | case 1 on the stepper as the FSI bindings build it: preCICE-free entry
  sharing the bindings' reduction + mass construction; closed box cantilever (analytic_beam_helpers.build_box); free-vibration
  period and step-load peak; references parked_reference / Timoshenko and the stepper-vs-own-modal period with the Newmark
  average-acceleration elongation; RED on the current mass | -
- T2 | S4 | worker (with T1) | fix done, rebuilt (L7); full-suite measurement pending (11777459 timed out, resubmitted) | fix the stepper mass in Rust at the four positional sites (one shared function, row sum
  by reduced row index), cargo tests; NO maturin rebuild into the shared environment by the worker (parent rebuilds when no blade
  job runs), then case 1 GREEN, differential check, full-suite measurement | -
- T3 | S3.2 S6 | worker (worktree ../fem-shell-ladder) | done (L5, 39cc799b; merged bcfb7d45, L7) | case 2: rotating uniform box, free vibration on the stepper with K_G + K_SP vs
  rotating_beam_ritz / Wright et al. 1982 (the modal-level check already exists: test_analytic_beam_closed_section.py) | -
- T4 | S3.3 S6 | worker (worktree ../fem-shell-ladder) | done (L6, d9368bdb; merged bcfb7d45, L7): every run inside its declared band | case 3: strip-theory torsional divergence through the production coupling flow (synthetic aero at
  the BEMFSIParticipant._compute_forces seam, production ForceProjector, _section_rotation and the preCICE two-process loop),
  amplification curve vs the closed form | -
- T5 | S2 S5 | parent | verdict written (L7); the suite measurement is the only open item | verdict per case, what it clears or implicates (flow vs model), hand back to l5-two-way | -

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
- L4 (2026-12-08, T1/T2 worker; commit ca7ff689; cargo job 11777352; private builds $SCRATCH/tmp/ladder/ext/{red,green}).
  Callers' M per site: fsi.rs:186 run_fsi_solver (linear_dynamic.py:921) CONSISTENT, the "already lumped" comment was stale;
  :376 stress-stiffened CONSISTENT; :648 production rotor CONSISTENT; :1107 inertial rotor diagonal (assemble_mass_matrix_lumped),
  unchanged by the fix (pinned on the real assembler output). So three solvers integrated with the positional mass, not one.
  Fix: setup.rs lump_reduced_mass_diag (row sum of |M| by reduced row index), reduce_system and build_newmark_stepper shared by the
  four bindings and by the new preCICE-free run_newmark_reduced_response. Cargo RED: m_diag [4.0, 0.25, 1.0] vs row sums
  [5.5, 4.25, 2.75]; free vibration max error 2.86 vs 1e-8. GREEN: petsc:: 128/128.
  Case 1, box 40x2 (328 nodes, MITC3, clamped root), tolerances written before the run. RED on the positional mass: stepper mass
  261 / 233 / 233 kg vs 12 960 kg (-98 %), zero and 1e-16..1e-20 translational entries (the dynamic tests stop on the worker's
  zero-mass guard, not on a measured period). GREEN: total mass 12 960 kg in x, y, z (1e-10); period elongation N=32 3.2252e-3 vs
  (omega dt)^2/12 3.2335e-3 (0.26 %, tol 1 %), N=64 8.0397e-4 vs 8.0448e-4 (0.064 %), ratio 4.0116 vs 4.0194 (tol 3 %); tip
  history vs exact recursion 4e-9; step load peak/static 1.9532 (2 +- 0.061 from the modal content, c1 0.970), mean over whole
  periods 1.000025 (1 +- 1.8e-4). Mass-independent checks (would not go RED on the old mass): the step peak ratio and (b) below.
  FINDING (b): the discrete first flap frequency vs Timoshenko is +19.99 % at (40,2), +5.43 % at (80,4), +1.44 % at (160,8),
  observed order 1.92; the 2 % bound holds only at (160,8). Lumped and consistent frequencies agree to 0.01 %, so it is the
  stiffness-side discretisation of the box (MITC3), not the mass. The integrator checks compare against the discrete model's own
  frequency and are not affected; case 2 and case 3 must run on a mesh where (b) is converged.
  Rotational lumped entries: positive, 3.16e-3..1.05e-2 kg m^2, no row sum <= 0 before abs. Not touched, to audit:
  solvers.rs:658 compute_rayleigh_auto pairs K's rows with M's values (correct only if K and M share the COO pattern).
  Consequence: after the rebuild every transient of LinearDynamicFSISolver, StressStiffenedFSISolver and the production rotor
  solver moves; earlier transients from them are not comparable.
- L5 (2026-12-08, T3 worker; commit 39cc799b on feat/fsi-analytic-ladder; private build $SCRATCH/tmp/ladder/ext/c2; cargo jobs
  11777468/9, slow mesh study 11777479). Production operator: K_eff = K + K_G + K_SP + a0 M + a1 (C + G_cor)
  (dynamic_newmark.rs:827-855); Coriolis is on the left-hand side only (compute_coriolis_force is never called by the loop); loads:
  centrifugal at X0, Euler, gravity, aero. run_newmark_reduced_response now installs the rotating operator through the same code
  as the rotor binding (install_rotating_operator); parked default bitwise identical to T1 (9 arrays).
  Uniform isotropic box, rotation axis through the clamped root. (a) stepper vs the discrete rotating model, mesh (40,2), speed
  ratio k = 0, 0.4, 0.8, 1.2, flap and lag: period elongation 0.9974 (N=32) and 0.9994 (N=64) of (omega dt)^2/12 (tol 1 %); tip
  history vs exact recursion <= 2.3e-8 (1e-6). (b) Southwell coefficient vs rotating_beam_ritz, meshes (40,2) (80,4) (160,8)
  (240,12): flap 1.18856 / 1.18902 / 1.18888 / 1.18881 vs 1.19103 (0.17-0.21 %, bound 3 %); lag 0.18822 / 0.18785 / 0.18749 /
  0.18738 vs 0.18847 (0.13-0.58 %); absolute rotating frequency flap 17.0 / 4.57 / 1.19 / 0.55 %, lag 17.3 / 4.67 / 1.24 / 0.59 %
  (bound 2 %: inside only from (160,8); reference = Timoshenko parked + EB-Ritz increment, a mixed reference). (c) axis/mode sum
  rule K(y) - K(x) = 0.9985 / 0.9993 vs 1 (2 %). Coriolis shift of the lag frequency -2.4e-4 / -9.7e-4 / -2.2e-3 at k 0.4 / 0.8 /
  1.2, equal to the gyroscopic eigenvalue to 3e-9 (the worker's prior of < 1e-3 was wrong; the reference was added after seeing
  it; Wright neglects the term). RED shown: without K_G flap K = -0.0008 and lag -1.0; without K_SP lag K = 1.188 (+530 %).
  FINDINGS: (1) K_SP and G_cor use the full-space row-sum mass, the stepper the reduced row sum; they differ by up to 18.75 % on
  the first free ring next to the clamp; effect on the frequency 6e-8 here. (2) include_ksp = false silently drops G_cor
  (rotor_fsi.rs:508). Not run: the preCICE loop, Omega > 1.2 omega0, the centrifugal/Euler/gravity loads (operator-only test).
- L6 (2026-12-08, T4 worker; commit d9368bdb; jobs 11777508 one-way, 11777510 two-way batch, 11777528 K_G on; tables
  logs/ladder/case3/summary.md). Closed form derived and verified by substitution (sympy, in the test): theta = alpha0 [cos(lz) +
  tan(ll) sin(lz) - 1], tip alpha0 (1/cos(ll) - 1), q_D = pi^2 GJ / (4 l^2 e c a); e < 0: alpha0 [cosh(mz) - tanh(ml) sinh(mz) -
  1]. Published statement fetched: Wikipedia "Aeroelasticity", Divergence, citing Hodges and Pierce 2002; the book itself was NOT
  read. Wing: build_box chord 1.0, depth 0.5, wall 0.01, span 30 m, mesh (160,8) MITC4 5152 nodes, 20 strips; GJ/Bredt 0.9942 /
  0.9964 / 0.9974 / 0.9976 on (40,2) (80,4) (160,8) (240,16); reference uses the model's measured GJ and e.
  Production code exercised unchanged: BEMFSIParticipant.run, _compute_forces, _compute_deformed_geometry, _section_rotation,
  ForceProjector.project, the production rotor solid solver and the two-process preCICE loop. Replaced: BEMSolver (synthetic strip
  law); faked: a programmatic BladeAero, the end-strip covered-span fraction; the solid needs _blade_properties set because the
  isotropic YAML path builds no Rust mesh (rotor.py:1435). Runs at omega = 0 with K_G/K_SP off (K_G on gives the same tip twist,
  11777528): the rotor terms are NOT exercised by this case.
  Load conservation (force and moment, per strip and total, min-norm and wall-flow, e = +-0.25): < 1e-9.
  Two-process results, tip twist vs closed form (band declared before the two-process runs = one-way budget 2 % times the
  closed-form sensitivity): one-way q/q_D 0.4 +0.33 % (2 %); two-way 0.2 +0.60 % (2.5 %), 0.4 +1.04 % (3.4 %), 0.6 +1.88 %
  (5.0 %), 0.8 +4.37 % (10 %); e = -0.25 at 0.6 -0.11 % (2 %), twist reverses sign as theory says; estimator at 0.6: equal weights
  -0.58 %, wall-flow load introduction -2.14 %. Amplification theta_tw / theta_ow 1.2606 / 1.6983 / 2.5848 / 5.3312 vs 1.2572 /
  1.6864 / 2.5455 / 5.1247. Every two-process run equals the preCICE-free static fixed point to <= 1.5e-8.
  Reading: the feedback, the preCICE iteration and the stepper are not implicated (two-process = static fixed point); the
  deviation is already in the one-way run, i.e. projection and twist read: min-norm load introduction (+1.3 % twist over wall-flow,
  not converged in chord), strip load placement, skin vs equal weights (2.5 points on the 0.6 tip); an effective stiffness error
  of +0.48 to +0.87 %, amplified by the feedback near divergence.
  Caveats: the 1 % estimator allowance in the one-way budget was fixed after the worker had seen the preCICE-free static numbers
  (the two-process runs came after); the first window of every two-way run hits the 30-iteration cap (not investigated); one
  mesh for the two-process runs; isotropic box, no bend-twist coupling. Stale statement found: the code uses skin arc weights
  (section_weights_mode = skin_arc) when the mesh has elements, while AGENTS.md says production keeps equal nodal weights.
- L7 (2026-12-08, parent) Merge bcfb7d45 (feat/fsi-analytic-ladder into feat/windio2-support), extension rebuilt
  (logs/check/maturin-ladder-merge.log). On the installed extension: tests/validation/fsi_analytic -m "not slow": 76 passed, 3
  deselected (slow mesh study, measured on SLURM 11777479 on the private build), 290 s (logs/check/ladder-cases-installed.log).
  Full suite 11777459 (revision 5346fa07, mass fix in): TIMEOUT at 240 min, 74 %, no summary: not a measurement; resubmitted with
  a longer limit on the merged tree.
  VERDICT (T5). Case 1: the integrator with the corrected mass reproduces the discrete model to the Newmark elongation and the
  step-load response; the defect it exposed (three solvers integrating with ~2 % or less of the mass) is fixed. Case 2: the
  rotating operator (K_G, K_SP, Coriolis) reproduces the rotating-beam reference (Southwell 0.13-0.58 %). Case 3: the production
  two-way flow reproduces the strip-theory divergence closed form inside the declared bands; the two-process loop equals the
  static fixed point to 1.5e-8, so feedback, iteration and stepper are cleared; the residual (+0.5 to +0.9 % effective stiffness)
  sits in the load introduction and the twist read, and is visible one-way.
  What this clears for l5-two-way: a flow error of the order of the blade reds is not there on a model with a known answer.
  What it does not clear: the rotating terms inside the preCICE loop (case 3 ran at omega = 0; case 2 is operator-level), the
  centrifugal/Euler/gravity loads, bend-twist coupled sections, the blade's own ring topology and wall-flow projection on a real
  airfoil section, and the first-window 30-iteration cap. The blade reds are therefore to be treated as model questions, with the
  twist-read weights and the load introduction (min-norm vs wall-flow: 1.3 % twist on a box) as the two flow-side sensitivities to
  carry into the L5 verdict table.
