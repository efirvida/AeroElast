# L5 T24 / S5: what makes run A (11778983) differ from B, C, D

Diagnostic only (nothing fixed, nothing in `src/ crates/ tests/ tools/ scripts/` touched, run directories and snapshots read only).
Scripts and raw outputs next to this file: `div_timing.py/.out`, `div_mesh.py/.out`, `div_row1.py/.out`, `div_series.py/.out`,
`div_kick.py/.out`, `div_state.py/.out`, `div_channels.py/.out`, `div_repeat.py/.out`, `l5_t20_run_aafef9e4.sbatch` (copy of
`git show aafef9e4:scripts/slurm/l5_t20_run.sbatch`, used for the A replicates). Command for every script:
`scripts/aeroenv.sh python -I logs/l5_twoway/t24/<script>.py`.

Runs (all N20, gmsh chord-scaled, `chord_divisions=20`, `tip_cap=True`, `web_min_thickness=0.001`, 38 485 nodes / 39 667 elements,
dt 0.01 s, `sequana_cpu`, 8 tasks):

| id | job | node | snapshot | key `kg_use_deformed_coords` | length |
|---|---|---|---|---|---|
| A | 11778983 | sdumont6049 | T20 (`l5_t20/snap`) | true | 60 s |
| B | 11779467 | sdumont6147 | T22 (`l5_t22/snap`) | false | 60 s |
| C | 11779716 | sdumont6147 | T22 | false | 7 s |
| D | 11779762 | sdumont6262 | T22 | true | 7 s |
| R1 | 11779809 | sdumont6102 | T20, A's sbatch (aafef9e4), A's command line | true | 5 s |
| R2 | 11779810 | sdumont6132 | T20, same | true | 5 s |
| R3 | 11779832 | sdumont[6264-6265] | T22, current sbatch (3c1ac252) | true | 5 s |
| R4 | 11779833 | sdumont6049 | T22, same | true | 5 s |

## Result in one paragraph

**A is not a different system.** Nothing that defines the case differs (mesh, inputs, code, environment, preCICE settings are identical
or numerically equivalent, see the table). What differs is the *key*: with `kg_use_deformed_coords: true` (A, D, R1-R4; 6 of 6) the
IQN coupling goes through a burst at windows 22-24 (10 / 16-20 / 9-12 iterations, QR2 filter deleting 8-10 columns) that
**never** appears with the key false (B, C: 6 / 6 / 6 iterations, 0 of 2). The burst is deterministic (A and D are bit-identical
in the printed digits through windows 1-3, and A, R1, R2, D, R3, R4 all show it at the same windows) and is seeded by the 5e-8
relative geometry change in the step-1 K_G (1.1e-7 in the first-window displacement, `div_row1.out`). What the burst leaves
behind in the settled state is **not reproducible run to run**: the tip-Y offset against B at windows 301-400 over the six key-true runs
is D -5e-5, R4 +3.5e-4, R1 +1.0e-3, A +1.9e-3, R2 +2.2e-3, R3 +2.3e-3 (relative); the two key-false runs sit at 0 and -1e-4. D, the
single run that was taken as the "T22-snapshot twin of A" in L72, is the one key-true run at the bottom of that spread. So L72's reading
("before any rebuild the key has NO effect; the difference belongs to the T20-snapshot run") is corrected: the snapshot is not
the carrier, and the key does act before the deflection-triggered rebuild, through the window-22 burst. Why a burst of ~1e-4 relative leaves a
persistent (decaying at ~0.1 /s) offset of up to 2e-3 is **not identified** (section "What is not explained").

## Hypothesis table

| # | hypothesis | measurement | numbers | verdict |
|---|---|---|---|---|
| 1 | mesh realization differs | `div_mesh.py`: reference nodes X0 = `points - U` from `results/2/fields.vtu` (the saved points are the deformed configuration X0+U, raw points differ 5e-3 to 1.3e-2 m at t = 2 s because the state differs) of A, B, C, D; fluid side from `bem_sectional.csv` of window 1, preCICE log and the watchpoint | Solid: 38 485 nodes, same node order, max abs diff of X0 against B: A 1.4e-14 m, C 2.8e-14, D 2.8e-14 (round-off of the subtraction; nearest-neighbour matching gives the same distance and is a permutation); connectivity (39 502 quads + 165 triangles) bit-equal; total reference area 1340.5578100406 m^2 in all four; "web_min_thickness 0.001 m: 8 web elements raised, +0.004849 kg" in all four logs; mesh statistics (edge min/mean/max 0.0053/0.1990/0.6304, domain 6.382 x 14.738 x 116.607) equal. Fluid: 33 091 nodes, 53 strips, `distribute_fallbacks=53` in all; window-1 sectional (r, chord, twist, Np, Tp, cl...) max diff against B <= 4e-11 (Re column 7e-9, round-off); first-iteration `||F||` 5.792222e3 N in all; watchpoint tip coordinate (0.0859347, -11.9411599, 114.813542) in all. Per-element thickness arrays and total mass are not stored/printed. | **ruled out** (mesh is the same to round-off; element property arrays not stored, but gmsh + yaml + web-floor mass identical) |
| 2 | different inputs | `diff` of `case/*.yaml`, `case/precice-config.xml`, normalised `solid.log` / `fluid.log` up to step 2 | A vs B: fluid.yaml differs by one line (explicit `structural_velocity: true`), solid.yaml by `send_velocity_to_precice: true` and `kg_use_deformed_coords`; B vs C: only `max-time` 60/7; C vs D: only the key. precice-config.xml A vs B: only the comment line 6; the six `Velocity` lines (data:vector, 2 use-data, read-data Fluid-Mesh, write-data Solid-Mesh, exchange Solid to Fluid) at the same positions, same order; IQN-ILS (initial-relaxation 0.5, max-used-iterations 20, time-windows-reused 0, QR2 filter 1e-2, residual-sum preconditioner), max-iterations 30, relative convergence 1e-4 on Displacement and Force, nearest-neighbor mappings: identical. Logs (normalised): Rayleigh auto eta_k 7.9411e-03 s, eta_m 1.1117e-01 1/s; Newmark beta 0.25 gamma 0.5; omega0 0.7917 rad/s; Fixed 384 / Free 230 526 DOFs; adjacency 314 314 nnz; rotation centre, gravity off, omega ramp 0; `||K_G||_F` 1.994e8 (step 1); 53 strips; same `GmshBladeMesh` line; `Velocity` written (`interface velocity->preCICE ENABLED`) and read (`bem.structural_velocity on`) in all. The blade yaml and polars are read from the working tree at run time (`@REPO@`): `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml` md5 189e8d806927c2d82b3206154d06e7ba, mtime 2026-11-02, last commit 2026-10-30, so unchanged across all runs (polars are inside the yaml); the CCBlade editable install (`.sources/build/ccblade`) last modified 2026-09-08. First-window fingerprints of `rotor_performance.csv` / `structural_report.csv` (rows 1-3, 31 + 18 numeric columns, `div_row1.out`): A vs D bit-identical, B vs C bit-identical, A vs B max 1.1e-7 (Max Displacement), 8.6e-7 (Max Vel): the only difference is the key's K_G seed. | **ruled out** (the only differences are the key and explicit-vs-default velocity keys; the latter share one numeric path, see 4) |
| 3 | environment | sacct, scontrol, srun lscpu, sbatch text, logs, current aeroenv versions | All four: partition `sequana_cpu`, 8 CPUs, one rank per participant (the two participants are plain processes, preCICE logs primary/secondary connected); `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=4`, `PETSC_OPTIONS=-pc_factor_mat_solver_type mumps`, `OMPI_MCA_*`, `RUST_LOG=info` are set by the sbatch (unchanged between aafef9e4 and 3c1ac252); the "unused option mumps" warning appears in all four logs (the fluid process, count 1 each). Nodes 6049, 6147, 6262, 6102, 6132, 6264: Intel Xeon Gold 6252, stepping 7, kernel 4.18.0-477.27.1.el8_8 (lscpu on 6049 / 6147 / 6262 only; 6102, 6132, 6264 are the same Sequana node class by `sinfo`: 2x24 cores, 384 GB; glibc 2.28-225.el8_8.6 read on 6049 and 6262). Frequency governor not compared. A was submitted with `--partition=sequana_cpu_bigmem` and is accounted on `sequana_cpu` (ReqMem 750G vs 62.5G for the others; no numerical path). Versions (now, not logged per run): numpy 2.4.6, scipy 1.17.1, petsc4py/slepc4py 3.25.0, mpi4py 4.1.1, gmsh 4.15.2, precice python 3.3.1 / library 3.4.1 (logged), CCBlade 1.3.1. The venv was touched once in the window: `_aeroelast` and `aeroelast_py` dist-info reinstalled 2026-12-09 21:46:06 (md5 92ae9fdf..., not the snapshot's 204e5b01...), i.e. while B ran, but every log prints `_aeroelast from <snapshot>/src/_aeroelast/__init__.py`, so it is shadowed (PYTHONPATH precedes the venv). The environment of the submitting shell (`--export=ALL`) is not recorded by sacct (`--env-vars`: NONE). | **ruled out as the carrier**: same hardware class and software; the offset is reproduced on three other nodes and on 6049 itself has both a large (A +1.9e-3) and a small (R4 +3.5e-4) value. The submit-shell environment is not testable after the fact, but the replicates submitted now reproduce the spread |
| 4 | the snapshot / code path | `diff -r -x __pycache__` of the two snapshots, file lists, md5 of the .so, sbatch history, import paths in logs | 130 files in each, same list; differing: `COMMIT`, `core/config.py` (`send_velocity_to_precice` default False -> None), `solvers/bem/fsi_participant.py` (docstring, `structural_velocity` default False -> True), `solvers/fsi/rotor.py` (new `resolve_velocity_write_data`, same result when the key is explicit true), `tools/l5tw_t5_cases/precice-config.xml.in` (T22 template carries the six Velocity lines). Non-Python files, data files and the package directory otherwise identical (`diff -rq`). `_aeroelast.cpython-312-x86_64-linux-gnu.so` md5 204e5b01a937683ea9ba9fd379116fb7 in both and in all four `.out` ("snapshot .so md5"). The base class `stress_stiffened_dynamic.py:95` also reads the key but the corotational rotor does not inherit from it (`rotor.py:259` class chain: `LinearDynamicFSISolver`). Both sbatch versions set `PYTHONPATH=$SNAP/src` and `TMPDIR=$SCRATCH/tmp/l5_t20/job-<id>`, `cd` to the repo only for `scripts/aeroenv.sh` and the `@REPO@` yaml path; aafef9e4 vs 3c1ac252 differ only in the default of `SV` and in how the six Velocity lines reach the xml (sed insertion vs template; the generated A xml equals the T22 one apart from the comment line). Imports: all four logs print `aeroelast from <snap>/src/aeroelast/__init__.py` and `_aeroelast from <snap>/src/_aeroelast/__init__.py`; the only other repo-tree path in any log is the CCBlade editable install (`.sources/build`), untouched since 2026-09-08. Direct test of the snapshot: T20-snapshot key-true runs (A, R1, R2) offset +1.9e-3, +1.0e-3, +2.2e-3; T22-snapshot key-true (D, R3, R4) -5e-5, +2.3e-3, +3.5e-4: the two groups overlap. | **ruled out** (the 41-line source diff is confirmed to be the default resolution of the two velocity keys only, 5 files + COMMIT; .so identical; no import from outside the snapshot except CCBlade; and replicates in either snapshot give the same spread) |
| 5 | timing of the departure | `div_timing.py`, `div_row1.py`, `div_kick.py`: bem_report, fluid.log per (window, iteration), precice iterations / convergence logs, 7-digit prints | See "Timing" below. | **the departure starts at the key's 1e-7 seed in window 1 and shows as a coupling-iteration burst at windows 22-24; it is not distinguishable by timing from run-to-run noise at 1e-6, which appears at the same windows in every pair** |
| 6 | targeted: does A's configuration reproduce, and is A's offset specific to its snapshot | 4 replicates of 5 s (R1-R4), `div_repeat.py`, `div_channels.py` | table "Replicates" below | **confirmed: A is one draw from a spread of the key-true family** |

## Timing (hypothesis 5)

* Windows 1-3 (rows of `rotor_performance.csv`, 7 digits): A vs D bit-identical in every column, B vs C bit-identical; A vs B / D
  max 1.1e-7 (Max Displacement), 8.6e-7 (Max Vel). So the first quantity that differs is the structural response, 1e-7, from window 1,
  and it separates the key, not the runs. (The earlier "first fluid.log difference at iteration (1,5)" is the same effect.)
* Run-to-run noise (non-bit-reproducibility) starts later and equally in every pair: first differing 7-digit value in fluid.log
  at (window0, iteration) = (5, 1) for B vs C and A vs D (max_disp), (9, 2) for B vs C in `||F||`; in bem_report.csv (>1e-9): thrust window 17-23, tip Y 11-23 for all
  pairs; > 1e-6: A-B tip Y 22, thrust 21; B-C tip Y 38, thrust 25; B-D tip Y 22, thrust 21; A-D tip Y 23, thrust 24.
* Coupling iteration counts (`precice-Solid-iterations.log`), windows 20-30:
  A `5 5 10 20 9 6 4 6 6 5 5`, D `5 5 10 19 12 11 11 13 6 5 5`, R1 `5 5 10 20 10 6 4 5 6 6 5`, R2 `5 5 10 16 10 9 6 5 5 5 5`,
  R3 `5 5 10 19 8 6 6 6 8 9 8`, R4 `5 5 10 16 10 9 6 5 6 5 5`; B and C `5 5 6 6 6 5 5 5 5 6 6`. Sum of iterations in windows 22-30 (50 for the
  key-false runs): A 71, D 92, R1 72, R2 71, R3 80, R4 72. After window 100 the iteration totals agree (windows 101-662: A 2261, B 2255, C 2249, D 2250),
  so the whole mean-iteration difference (A 4.343, D 4.341 against B 4.276, C 4.275) comes from this burst. In window 23 (fluid window 22) the
  residual history shows the cause: iteration 2 of the key-true runs returns `ResRel(Force)` 3.5-3.6 (A, D) and 2e-2 `ResRel(Displacement)`, against 3.9e-2 and 3.9e-4 for B; the QR2 filter then deletes 10 (A) or 8 (D) columns (`precice-Solid-iterations.log` DeletedQNColumns), 1 at window 22 in both. In window 22 both key-true runs have the same residual sequence to two digits and stall at 5e-4 to 7e-4 in `ResRel(Force)` at iterations 5-7, B converges at iteration 6.
* Tip-Y difference in metres (`div_kick.out`): at the burst itself A-B is only -5e-5 to -8e-5 m (windows 23-29); it grows to
  +3.7e-3 (windows 151-200), +1.4e-2 (201-250), +2.2e-2 (251-300), +3.0e-2 at its peak (351-400, max of 31 mm), and then decays at about 0.12 /s
  (2.2e-2 at 601-650). B-C and B-D grow in the same windows (to 5.9e-3 and 2.0e-3 m) but decay at about 1 /s. The A-B difference has no oscillation
  (max |d| 3.1e-2 against mean 3.0e-2 at 351-400; dominant frequency of the difference 0.16 Hz = lowest bin), i.e. it is a quasi-static amplitude difference,
  the tip X, Y, Z, thrust, torque and Mb offsets are all proportional (`div_channels.out`: tip X +2.4e-3, tip Y +1.9e-3, tip Z +2.1e-3,
  thrust +5.1e-4, torque +9.3e-4, Mb +8.2e-4 relative for A at windows 301-400); at t = 4 s the displacement difference A-B is
  1.8e-3 of ||U||, and what is left after removing the best scalar multiple of U is 0.19 of ||dU|| (`div_state.out`), against B-C 5e-5 and B-D 2e-5 at the same time.
  The oscillation envelope decays at the same rate in all four (-1.1 /s up to window 600, tip Y peak-to-peak 9.37 / 3.18 / 1.07 / 0.33 m per second for A, within 4 % of B).

## Replicates (hypothesis 6): tip-Y offset relative to B, block means, `div_repeat.out` (500 common windows)

| run | key / snapshot / node | w101-200 | w201-300 | w301-400 | w401-500 | thrust w301-400 | torque w301-400 | iteration burst w22-24 |
|---|---|---|---|---|---|---|---|---|
| B | false / T22 / 6147 | 0 | 0 | 0 | 0 | 0 | 0 | none |
| C | false / T22 / 6147 | -3.5e-4 | -2.9e-4 | -9.7e-5 | -3.5e-5 | -6.9e-5 | -1.5e-4 | none |
| D | true / T22 / 6262 | -5.5e-5 | -1.3e-4 | -5.1e-5 | -1.8e-5 | -3.1e-5 | -7.8e-5 | 10, 19, 12 |
| R4 | true / T22 / 6049 | +2.2e-4 | +7.8e-4 | +3.5e-4 | +1.3e-4 | +1.9e-4 | +4.3e-4 | 10, 16, 10 |
| R1 | true / T20 / 6102 | -2.5e-5 | +1.2e-3 | +1.0e-3 | +5.9e-4 | +4.1e-4 | +8.4e-4 | 10, 20, 10 |
| A | true / T20 / 6049 | +1.6e-4 | +1.3e-3 | +1.9e-3 | +1.9e-3 | +5.1e-4 | +9.3e-4 | 10, 20, 9 |
| R2 | true / T20 / 6132 | +1.8e-4 | +2.2e-3 | +2.2e-3 | +1.9e-3 | +7.5e-4 | +1.5e-3 | 10, 16, 10 |
| R3 | true / T22 / 6264 | +1.4e-4 | +2.2e-3 | +2.3e-3 | +2.0e-3 | +7.8e-4 | +1.5e-3 | 10, 19, 8 |

Reading: the spread among key-true runs (-5e-5 ... +2.3e-3 in tip Y, +/-1e-3 sd) is 30 to 50 times the B-C / B-D floor of L71/L72 (4e-5 to 1e-4)
and does not follow snapshot, node or sbatch (6049 gives both +1.9e-3 and +3.5e-4; the T22 snapshot gives -5e-5, +3.5e-4 and +2.3e-3). It follows the key (every key-true
run has the burst and a positive offset except D). Statistical weight: key-false n = 2 only (B and its repeat C), key-true n = 6; iteration burst 6/6 against 0/2 (the C
run has one single 9-iteration window, 40, like A's window 40).

## What this means for the open readings

* L72's "key has no effect before the deflection-triggered rebuild" does not hold at the 1e-3 level: the key acts from window 1 (1e-7), triggers the
  window 22-24 burst, and the pre-rebuild state (windows 301-400) of a key-true run carries an offset of -0.05 to +2.3e-3 (tip Y), -0.03 to +0.8e-3 (thrust), -0.08 to +1.5e-3 (torque), not reproducible between
  runs.
* The pre-rebuild A-vs-B difference of L70 (-1.8e-3 tip Y, -6e-4 thrust) is a member of that spread (mean of the six key-true runs +1.3e-3 tip Y), so it is neither a
  hidden input nor a different system, and it is not "run-to-run noise" in the sense of L71 either (the key-false floor is 4e-5).
* For the T21 decision and the L69 key effect: the settled-state key effect from the single pair A vs B (+0.69 / +0.87 %) carries, at least, this scatter if the early offset
  survives to 60 s (not measured; A-B at 8-60 s `div_state.out`: alpha -6.2e-3 to -6.6e-3 constant from t = 12 s, which includes the rebuild effect). The T23 numbers (run A) are a valid member of the
  key-true family; the scatter measured here is on the pre-rebuild state (windows 301-500): 0.1-0.2 % in tip flap, 0.04-0.15 % in torque, thrust up to 0.08 %, below the 1 % mesh band and the 5 % acceptance; the settled (60 s) scatter was not measured.
* The N20-N30 band comparison (T22) must use runs with the same key; whichever key is used, repeat counts of 1 cannot resolve differences of 1e-3.

## What is not explained

1. **Why a burst of ~1e-4 relative leaves a persistent offset.** The burst itself changes the accepted tip Y by only 5e-5 to 8e-5 m (windows 23-29), but the difference grows by a factor
   of about 300 during windows 100-300 and then decays at 0.12 /s (the Rayleigh rate of the low modes without aerodynamic damping), not at the 1.1 /s of the aeroelastic flap envelope. The
   difference is static-shaped (mostly a multiple of U at 4 s: residual 0.19 of ||dU||). Candidates, not separated by the existing data: (a) a lightly damped, aerodynamically undamped slow component of the coupled response excited by the burst (its shape is not in the saved fields; no modal projection was possible);
   (b) the accepted states of the burst windows carry a convergence-tolerance error (the criterion is 1e-4 relative on the *change between iterations*, `relative-convergence-measure`) that the
   slow component integrates; (c) state not restored between sub-iterations (a path-dependent internal quantity of the Rust loop). (c) is only a suspicion: no evidence in logs or fields, no code read beyond the parent's trace (L70).
2. Whether the key-false family is as tight as B-C-D suggests: n = 2.

## Single next measurement that would discriminate (and its cost)

Re-run the key pair at tightened coupling convergence, case copies only (`relative-convergence-measure limit="1e-4"` -> `1e-6` on both data in `case/precice-config.xml`,
everything else as R3 / B): three 5 s runs on the T22 snapshot (key true twice, key false once; `scripts/slurm/l5_t20_run.sbatch` with the two limits patched by `sed` in a copy of the sbatch kept in this directory),
estimated 35-40 min each on 8 tasks (the 5 s runs above took 22-30 min; a tighter limit adds iterations per window, the factor is a guess), three jobs in parallel. Verdicts:
if the two key-true offsets collapse to the key-false level (|offset| < 1e-4 and no window-22 burst of more than the key-false 6 iterations) the offset is a convergence-tolerance artefact of the IQN loop,
and the production runs need 1e-6 (or a statement of the 2e-3 scatter); if it persists with the same spread the mechanism is in the state/restore path (candidate c) and a restart-level diagnostic is the next step
(compare the converged-window state with a state restored after a deliberately wrong sub-iteration). Extra key-false repeats at 1e-4 (2 more 5 s runs, 25 min each) would settle the second open point.

## Jobs and files

* Analysis / probes: srun lscpu 11779800 (6049), 11779802 (6262), 11779803 (6147); replicates 11779809, 11779810 (A configuration, T20 snapshot), 11779832, 11779833 (T22 snapshot, key true); all COMPLETED, exit 0.
* New run directories (scratch): `$SCRATCH/l5_twoway/t24diag/{n20_sv_Arep1-11779809, n20_sv_Arep2-11779810, n20_sv_kgu1_Drep1-11779832, n20_sv_kgu1_Drep2-11779833}`; sbatch stdout in `logs/l5_twoway/t24/t24-l5t24_{Arep1,Arep2,Drep1,Drep2}-<job>.out`.
* Scratch for the diagnostic: `$SCRATCH/tmp/l5_t24diag/` (normalised log heads `solid_pre_?.txt`, `fluid_pre_?.txt`, the two historical sbatch texts).
* Not written anywhere else; no commit.
* Measurement count note: the brief asked for one further targeted measurement; it was run as four 5 s jobs (two replicates per snapshot) because a single replicate per snapshot could not separate
  snapshot from run-to-run spread (the first pair, R1/R2, already gave +1.0e-3 and +2.2e-3; D alone was the outlier).
