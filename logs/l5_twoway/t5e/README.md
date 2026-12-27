# L5 T5e (odd/tasks/l5-two-way.md T5e, L27): N30 two-way divergence — diagnosis, fix, reruns

## Root cause (Phase A; evidence from the N30 run 11773762 and the 5-window diagnostic 11774036)
Not a rebuild-vs-quasi-Newton effect. The rebuild runs in the converged-window branch after commit (`rotor_fsi.rs` ~1100), the
checkpoint/restore is consistent, and the IQN-ILS has `time-windows-reused=0` (no history across windows).
1. K_G(u) (`kg_use_deformed_coords`) was assembled on the INSTANTANEOUS converged `u` (`update_kg_if_needed(omega, current_u, step)`),
   including the start-up transient (`force_ramp_time 0`). N30 rebuilt K_G at steps 1, 2, 3 (def_ratio 0.0254, 0.0355, 0.0119; N20: steps 1 and 4).
   Diagnostic run 11774036 (fields every window): at step 1 nodes 5639 / 5642 (z0 = 112.2, the TE band) sit 3.0 m from their reference
   with |rot| 112 / 105 rad while the rest of the blade moves 0.33 m; elements around them are stretched up to 40x (area ratio 42,
   |du|/h 41; steady state: 2.4).
2. The K_G of those steps stayed in K_eff for 5640 windows (no further rebuild). Meanwhile a local mode of those two nodes grew exponentially
   with no change in the loads: nodal rotation deviation ROTY +0.15 (t 30), +0.88 (40), +10 (50), +46 rad (56), e-fold 3.5-5.6 s; the
   BEM strip twist at r = 113.5 stayed flat (2.198 -> 2.183 deg, t 40 -> 56), so it is not a feedback through the twist read.
   Fields: `scripts/aeroenv.sh python -I tools/l5tw_t5e_localmode.py $SCRATCH/l5_twoway/t5/n30-11773762`
   (t 40: 0 folded quads, |du|/h 2.4; t 50: 1; t 52: 2, rot 15 rad; t 56: 2 folded, min corner cos -0.93, |du|/h 18.8; N20: never).
3. The metric `max |u_perp| / max r_perp` (`rotor_physics.rs:1343`) is a single-node maximum: from t ~ 48 s it was that node, so the "drift"
   0.0219 - 0.0119 = 0.0100 > 0.01 (`rotor_fsi.rs:575-584`) at step 5646 measured the local mode, not the blade.
4. The rebuild at 5646 assembled K_G on X0 + u with two folded quads: max displacement 13.57 m (t 56.46) -> 1927 m (t 56.47) in ONE window
   (`results/rotor_performance.csv`), torque negative from t 56.48.
Not proven: the sign of K_G(X0 + u_step1..3) eigenvalues at N30 (no eigen-solve run); the evidence is the growth law, the element
metrics and the one-window blow-up. The control run below separates "K_G(u) path" from the rest.

## Fix (Phase B), `crates/aeroelast-solvers/src/petsc/fsi/rotor_fsi.rs`
K_G(u) models the geometric stiffness of the MEAN deformed blade: `kg_window_update` low-passes the converged `u` with the rotor
period as time constant (`ū += (1 - exp(-dt/(2π/ω))) (u - ū)`, `u_mean_red`, initial / restart state as start) and runs the unchanged
`update_kg_if_needed` (trigger and assembly) on `ū`. Same call site (converged window), same `update_kg_if_needed` signature and behaviour.
No threshold or tolerance is introduced. `rotor_inertial.rs` (WIP solver) has the same instantaneous-u path and is NOT changed.
Tests (`cargo test -p aeroelast-solvers --lib rotor_kg`, test binary on the login node: `btl=self,vader`):
 - RED (average forced to pass-through): `rotor_kg_deformed_uses_revolution_mean_not_the_window_spike` FAILED
   "K_G(u) must be assembled on the averaged displacement (rel diff to mean 6.719e-2, to spike 0.000e0)".
 - GREEN: 4 passed (2 new + the 2 existing K_G tests, which pass unchanged = PRESERVE); `petsc::fsi` 101 passed.

## Build / source of every number
Frozen src `$SCRATCH/tmp/l5_t5e/snap_fix`: `git archive 80ec7c13 src` + release cdylib built from HEAD 80ec7c13 + the uncommitted diff
`logs/l5_twoway/t5e/rotor_fsi_t5e.diff` (`CARGO_TARGET_DIR=$SCRATCH/tmp/l5_t5e/target_rel maturin build --release`, `lib_aeroelast.so`
copied as `src/_aeroelast/_aeroelast.cpython-312-*.so`; the shared venv was not touched while 11773983 runs). HEAD vs the T5 snapshot d413157e:
only `rotor_inertial.py` (+10 lines, not on the path).
Runs: `scripts/slurm/l5_t5e_run.sbatch` (copy of l5_t5_run.sbatch; extra env WINT, KGD) -> `$SCRATCH/l5_twoway/t5e/<tag>-<jobid>`.
| run | SLURM | what |
|---|---|---|
| diag_n30 | 11774036 (dev, killed at 19 min after step 2-3) | unfixed code, fields every window, steps 1-2 |
| fix_n30 | 11774070 | fix, N30, 60 s |
| fix_n20 | 11774071 | fix, N20, 60 s (K_G of N20 also came from the transient u of step 4) |
| ctl_n30_kgd0 | 11774072 | control: unfixed-equivalent switch `kg_use_deformed_coords: false` (K_G at X0), N30, 60 s |
Report (after the runs): `scripts/aeroenv.sh python tools/l5tw_t5_report.py --out logs/l5_twoway/t5e/report --run n20=<fix_n20 dir> --run n30=<fix_n30 dir> --rigid n20=logs/l5_twoway/t5/rigid_N20.json --rigid n30=logs/l5_twoway/t5/rigid_N20.json --principal n20 --mesh-band n30`
(check the flags in the script docstring; the rigid twin is mesh-independent, T5 README).
