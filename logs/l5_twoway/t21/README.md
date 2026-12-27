# L5 T21 (odd/tasks/l5-two-way.md T21, S9, L47): the K_G(u) rebuild blow-up of the T18 r1 run

Diagnosis only: no change to `src/`, `crates/`, no rebuild, no commit, `odd/tasks/*.md` untouched.
Run under test: `$SCRATCH/l5_twoway/t18/r1-11777903` (N15, coned two-way with all `bem.deformed_*` false, `kg_use_deformed_coords: true`,
dt 0.01, zeta 0.03 -> eta_k 7.9457e-3, eta_m 0.11109 (solid.log:113)); code under test = the frozen snapshot `$SCRATCH/tmp/l5_t17/snap`
(8be48220 src, `.so` built 2026-12-08 11:37 after ca7ff689). The K_G rebuild path in `rotor_fsi.rs` is unchanged between that
snapshot and HEAD (HEAD only adds `install_rotating_operator`, 39cc799b); line numbers below are HEAD.

## Verdict

**Root cause: LIKELY (mechanism shown, exact in-run state reconstructed from a proxy), not "shown" end to end.**
A numerical/model defect, not the coupling and not a stale operator:

1. The K_G(u) rebuild assembles the centrifugal-prestress `K_G` on the geometry `X0 + ū` (`ū` = revolution-mean displacement). On the shell model
   the matrix `A = K + K_G(ū) + K_SP` has a **rotation-dominated (98-99.9 %) local mode in the outboard band z = 112-114 m** (the web-end /
   trailing-edge region of L16/L28/T16) whose `K_G` term is already negative at X0 (Rayleigh terms per unit lumped mass on the first negative
   mode: K +3.2e3, K_G(X0) -1.4e3, K_G(u) -3.3e3, K_SP -0.05) and gets more negative as `ū` grows. On the proxy of the 13.91 s mean state A is
   positive definite up to 1.3x that state (def_ratio 2.64e-2) and has one negative eigenvalue at 1.4x (2.84e-2); on the proxy of the 21.75 s
   state it has **22-29 negative eigenvalues** (29 at the unscaled proxy, 22 when scaled to the logged def_ratio).
2. Once `A` is indefinite the stepper is unstable twice over: the tangent-consistent Rayleigh damping `C = eta_k A + eta_m M`
   (`dynamic_newmark.rs:808-822`, rebuilt from the CURRENT A at every refactorization, :842) is NEGATIVE damping on every mode with
   lambda < -eta_m/eta_k = -14 /s^2, and the Newmark `K_eff = A + a0 M + a1 C` is nearly singular for lambda in about -5e3..-4e4. The proxy 21.75 s state has
   eigenvalues -4.8e3, -1.35e4, -1.57e4, -2.6e4, -3.1e4, ... that give per-step amplification 2.7, 21, 178, 5.2, 4.0 (table below); observed in r1:
   max|v| 5.35 -> 1355 -> 1.7e4 -> 2.8e5 -> 3.5e6 m/s at steps 2175..2179 (x250, x12.5, x16, x12.5).
3. The blow-up starts at the first step after the 4th rebuild (step 2175), **three steps before** the rebuild trigger fires on garbage (2179). The
   per-step rebuilds from 2179 on are a symptom: the trigger metric is a single-node maximum (`rotor_physics.rs:1343`) of the low-pass of an already
   exploding `u`. Coupling, loads and the KSP are normal until the displacement itself explodes.

Why the 4th and not the earlier rebuilds: every rebuild after step 1 in every T18 run is followed by a local acceleration spike
(table 3), but only in r1 does the local band stay excited (rotation 215 rad at node 1407, 49 m at node 1369 vs tip 17 m at t = 20 s; r2 after its
rebuild at 1500: 3.6 -> 29..68 rad at z 113.2 for 13 s, without runaway) and, by inference (not shown which node carries the logged def_ratio), feeds the mean geometry: def_ratio rises 1.0e-2 -> 2.0e-2 -> 3.0e-2 at
steps 450/1391/2175 while the tip flap decays, and the proxy of the 21.75 s state has edge stretches of 66-100x and 380-700 elements with the
normal rotated > 60 deg (vs 3-4x and 212-484 at the 13.91 s state), i.e. the next `K_G(ū)` is assembled on a torn geometry.

**Not shown**: (a) the exact `ū` at steps 1391 and 2175 (the run keeps only 2 s snapshots; the proxy is validated below but is a proxy);
(b) that the local mode is physical (blade-tip panel buckling) or purely a model artefact: the indicators (rotation fraction >= 0.98, `K_G` rotation
block negative at X0, a 2.4 rad nodal rotation in the LINEAR static solution at z 102.4 with a 17 m flap, tension max principal +26 MPa but minor principal
-0.28 MPa median / -1.7 MPa min in z 112-114.2) point to the model, but no physical reference was run; (c) that no-rebuild would not blow up
(the `KGU=false` control of `l5_t18_run.sbatch` was not run: ~4 h of N15).

## 1. Code read (HEAD line numbers)

| item | where | what it does |
|---|---|---|
| per-window call | `rotor_fsi.rs:1172-1176` | after every converged window: `u_red_snapshot = stepper.current_u()` -> `kg_window_update` |
| revolution-mean u | `rotor_fsi.rs:697-727` | `ū += (1 - exp(-dt/(2π/ω)))(u - ū)`, tau 7.94 s, alpha 1.26e-3 per step (L28 fix 589508f9) |
| triggers | `rotor_fsi.rs:578-611` | omega predicate (inert) OR `abs(def_ratio - def_ratio_at_last_rebuild) > 0.01` on `ū`; **no hysteresis, no `recently_rebuilt` guard on the deflection branch** |
| trigger metric | `rotor_physics.rs:1343-1400` | `sqrt(max_i|u_perp,i|² / max_j|r_perp,j|²)`, axis = rotation axis (y here): excludes the flap, includes any single node |
| deformed geometry | `rotor_physics.rs:1283-1310`, `rotor_fsi.rs:634-640` | `X0 + u_trans` (3 translations only; rotations ignored) |
| K_G(u) | `prestress.rs:169-190` | `K u = f_cf` at X0 with linear K, `sigma = compute_prestress_field(u)` at X0, THEN `update_node_coordinates(X0+ū)`, `assemble_geometric_k(sigma)`, restore. sigma (element-local) does not depend on `ū`; only the element geometry does |
| install | `rotor_fsi.rs:664-671` -> `dynamic_newmark.rs:964-973` | `set_initial_geometric_stiffness(kg_red)` writes `kg_base_vals` (runtime `kg_vals` stays 0) and calls `refactorize` |
| refactorization | `dynamic_newmark.rs:827-924` | new `K_eff`, new C from the current A (:842), `KSPSetOperators(new Mat)` (:909): the cached LU is replaced, not reused. **Stale/mixed K_G or KSP reuse: ruled out by code** |
| Rayleigh C | `dynamic_newmark.rs:808-822` | `C = eta_k (K+K_G+K_SP) + eta_m M` per refactorization; negative damping on negative modes |
| stepper mass | `setup.rs:322-356` | lumped diagonal (signed row sum on the free columns): min 8.8e-11 (rotation DOFs), so rotation-dominated modes have enormous mass-normalised amplitudes |

Memory "Found production Rust K_G rebuild drops centrifugal stiffening": `mem_search` is not available to this worker, so it was not read; the
claim was checked directly instead: after every healthy rebuild `||K_G||_F` stays 1.660-1.668e8 (run log) and the proxy's lowest eigenvalue is
11.549 vs 11.573 at X0, i.e. the centrifugal stiffening is retained (ruled out in the current code).

## 2. Run evidence (r1 solid.log, results/structural_report.csv; line numbers of solid.log)

* Rebuilds: step 1 (:157, def 3.9e-8), 450 (:4535, 1.0026e-2), 1391 (:16320, 2.0037e-2), 2175 (:23557, 3.0092e-2, ||K_G|| 1.660e8), then every window 2179..2295
  (:23606 ... :25428, last ||K_G||_F NaN); `KSP did not converge in dynamic solve` :25446.
* First bad step is 2176 (structural_report.csv): max|v| 5.35 -> 1355 m/s, max|a| 258 -> 2.7e5, max|u| 52.4 -> 53.9 -> 93 (2177) -> 1.3e3 (2178). The precice
  Displacement normalisation moves 1.28e3 -> 1.29e3 -> 3.53e3 (2178) -> 4.62e4 (2179) (solid.log:23556-23606): the global norm hides the local start.
* Load and coupling normal: Force normalisation 7.42e3 -> 7.43e3 through window 2178, 2-3 coupling iterations per window, tau_aero 6.457e6 -> 6.461e6 N m (2175-2177);
  tau_aero only moves from 2179 (6.38e6, 4.58e6, -6.9e7) i.e. after the displacement exploded.
* Table 3: next-step spike after every rebuild (max|a| before -> after; max|u| / max|v| from structural_report.csv)

| run (def_ratio at rebuild) | step | max a at s | at s+1 | max v at s | at s+10 |
|---|---|---|---|---|---|
| r1 (1.0e-2) | 450 | 107 | 369 | 13.3 | 7.1 |
| r1 (2.0e-2) | 1391 | 45 | 305 | 1.22 | 14.3 |
| **r1 (3.0e-2)** | **2175** | 258 | **2.7e5** | 5.35 | 7e9 (2185) |
| r2 (2.0e-2) | 1500 | 37 | 265 | 4.8 | 17.8 |
| r0 (1.0e-2) | 623 | 170 | 309 | 12.6 | 5.4 |
| r3, r4, r6a, r6b (1.0e-2) | 624, 632, 572, 565 | 203, 131, 54, 5 | 360, 270, 167, 96 | | |

  Every rebuild kicks the structure locally (x1.8..x20 in max|a|, a force step `(K_G(ū)-K_G(prev)) u`); only the 2175 one is x1000 and exponential.
* The local band: max nodal rotation of the fields snapshots (results/<t>/fields.vtu): r1 t=10 4.3 rad (z 102.5), t=18 184, t=20 215.8 rad at node 1407 (z0 113.1), translation
  of node 1369 (z0 113.2) 49.6 m vs tip node 20 17.2 m, 3.3 m apart in X0; r2 3.6 rad (t=14) -> 28.8 (t=16, z0 113.2) -> 30-68 rad to t=28; r0 stays 1.5-4.5 rad. The
  rotations of the band are bending-type (0.1-0.8 % along the surface normal, i.e. not drilling).
* Max|v| per second, r1: decays 48 -> 14.4 m/s until t=13 s, jumps to 41.5 at 14 s (rebuild 1391 at 13.91 s) and grows to 71.3 at 20 s (+0.09 /s: a mode with |lambda| ~ 0.01
  would do that with eta_m = 0.111; compatible, not proven); r2: same jump after step 1500 (11 -> 46-54 m/s) but it decays to 5 m/s by 29 s.

## 3. Experiments (SLURM sequana_cpu_dev, --ntasks=4, TMPDIR under $SCRATCH/tmp/l5_t21)

Tools: `tools/diag_kg_rebuild.py` (spectral), `tools/diag_kg_rebuild_replay.py` (stepper replay / static), `tools/diag_kg_rebuild_amp.py` (per-step amplification of one
mode), sbatch `scripts/slurm/l5_t21_diag.sbatch`, `scripts/slurm/l5_t21_replay.sbatch` (`+` separates states in `--export`; commas break it). Outputs `diag_{a,b,c}.json`,
`replay_{r1,r2,r3,s1}.json`, `*.out`. The K_G(X0+u) of the tools is `prestress.rs::geometric_k` re-implemented over the PyO3 bindings of the same assembler
(`centrifugal_load`, `compute_prestress_field`, `update_node_coordinates`, `assemble_geometric_k`): **`||K_G(X0)||_F` 1.6702e8 (run log step 1: 1.670e8), relative
difference to the production K_G 8.5e-10** (units and signs of the production function are the ones used).

Jobs: 11778157 (cancelled at submit, wrong `--export`), 11778158 diag a (results complete at 316 s; the process hung at interpreter exit, cancelled; fixed with `os._exit`),
11778167 replay r1 (first force option), 11778173 replay r2, 11778177 diag b, 11778189 diag c, 11778197 replay r3, 11778200 static s1. Commands (repo root):
`sbatch --partition=sequana_cpu_dev --ntasks=4 --time=00:19:00 --job-name=l5t21_<tag> --export=ALL,SNAP=$SCRATCH/tmp/l5_t17/snap,TAG=<tag>,STATES=<...> scripts/slurm/l5_t21_diag.sbatch`
(a: `x0+ubar:4.5+ubar:13.91+raw:12`; b: `ubar:21.75+raw:20+raw:12+ubar:13.91*1.5+ubar:13.91*2.0`; c: `ubar:4.5*2.327+ubar:13.91*1.1+...*1.4+ubar:21.75*0.674`, `EXTRA=--no-eigs`) and
`... scripts/slurm/l5_t21_replay.sbatch` with `T0=12,TSWAP=13.91,TEND=14.5,VARIANTS=none+ubar:13.91+ubar:13.91*0.5` (r2), `T0=20,TSWAP=21.75,TEND=21.95,VARIANTS=none+ubar:21.75*0.674+ubar:21.75,EXTRA=--kg-prev=ubar:13.91` (r3),
`T0=12,TSWAP=13.91,TEND=13.92,VARIANTS=x0+ubar:13.91*0.5+ubar:13.91+ubar:13.91*1.2+ubar:13.91*1.3,EXTRA=--static` (s1).

Displacement states. `raw:<t>` = `u_red` of `results/<t>/state.npz` (the run keeps one per 2 s; **no checkpoint of step 2175 exists; the nearest good one is t = 20 s; t = 22 s is
post-blow-up**). `ubar:<t>` = the production low-pass (tau 7.94 s) of the piecewise-linear history of those snapshots (sample-and-hold after 20 s) — a PROXY of the in-run
`ū` (the 0.54 Hz oscillation is undersampled at 2 s). Validation against the logged rebuild lines: `ubar:13.91` def_ratio 2.027e-2 vs 2.0037e-2 (+1.2 %), ||K_G|| 1.6616e8 vs 1.662e8; `ubar:4.5`
def_ratio 4.31e-3 vs 1.0026e-2 (x2.33 low; scaled `*2.327` gives 1.6682e8 vs 1.668e8); `ubar:21.75` def_ratio 4.46e-2 vs 3.0092e-2 (x1.48 high) but ||K_G|| 1.6599e8 vs 1.660e8 (the scaled `*0.674` gives
1.6650e8). The 21.75 s proxy is therefore the least certain; both scalings are reported.

### 3.1 Spectrum of A = K + K_G(X0+u) + K_SP (inertia by MUMPS LDL^T on the 138 126 free DOFs; eigenvalues of A x = lambda M_lumped x)

| state | job | def_ratio (logged) | ‖K_G‖_F | neg. pivots | max edge stretch | elems stretch>2 / normal rot>60° | max trans [m] / max rot [rad] | ½uᵀ(K_G(u)-K_G(X0))u [J] | lowest lambda |
|---|---|---|---|---|---|---|---|---|---|
| x0 | a | 0 | 1.6702e8 | 0 | 1.00 | 0 / 0 | 0 / 0 | 0 | 11.57, 18.78, 89.43 |
| ubar:4.5 | a | 4.31e-3 (1.0026e-2) | 1.6696e8 | 0 | 1.17 | 0 / 0 | 3.1 / 0.6 | -30 | 11.57, 18.78, 89.39 |
| ubar:4.5 x2.327 | c | 1.0026e-2 | 1.6682e8 | 0 | 1.73 | 0 / 0 | 7.2 / 1.4 | -496 | - |
| ubar:13.91 | a | 2.027e-2 (2.0037e-2) | 1.6616e8 | 0 | 3.03 | 220 / 212 | 15.6 / 2.9 | -6.3e3 | 11.55, 18.76, 88.98 (5th/6th 263/343 vs 327/532 at X0) |
| ubar:13.91 x1.1 / 1.2 / 1.3 | c | 2.23e-2 / 2.43e-2 / 2.64e-2 | 1.660e8 / 1.658e8 / 1.657e8 | 0 / 0 / 0 | 3.3 / 3.6 / 3.8 | 268 / 338 / 389 | 17-20 / 3.2-3.8 | -8.6e3 .. -1.5e4 | - |
| **ubar:13.91 x1.4** | c | 2.84e-2 | 1.6546e8 | **1** | 4.12 | 423 / 431 | 21.8 / 4.1 | -1.9e4 | - |
| ubar:13.91 x1.5 | b | 3.04e-2 | 1.6525e8 | 1 | 4.40 | 477 / 484 | 23.4 / 4.4 | -2.4e4 | -109 |
| ubar:13.91 x2.0 | b | 4.05e-2 | 1.6408e8 | 1 | 5.80 | 706 / 723 | 31.1 / 5.8 | -6.5e4 | -485 |
| raw:12 | a, b | 3.24e-2 | 1.6534e8 | 1 | 4.33 | 439 / 439 | 22.5 / 4.3 | -2.1e4 | -471.5 (top node 1407 z0 113.08, rot fraction 0.981, 78 nodes in z 112.2-114.1) |
| ubar:21.75 x0.674 | c | 3.009e-2 (matched) | 1.6650e8 | **22** | 66.8 | 388 / 380 | 21.8 / 70.7 | +1.2e5 | - |
| ubar:21.75 | b | 4.46e-2 (3.0092e-2) | 1.6599e8 | **29** (22 found: -4.5e6 .. -1.08e3) | 99.0 | 708 / 706 | 32.4 / 104.9 | +2.6e5 | -4.49e6, -4.43e6, ..., -1.57e4, -1.35e4, -4.8e3, -1.1e3 |
| raw:20 | b | 8.3e-2 | 1.6604e8 | **42** (20 found: -9.9e6 .. -5.5e3) | 203.7 | 1050 / 1055 | 49.6 / 215.8 | +1.1e6 | |

Negative modes (b, c): rotation fraction 0.979-0.9997, support 21-83 nodes, **all in z0 112.1-114.1** (skin nodes near the web free end z = 112.24, 3-4 m inboard of the tip at z0 116.4). Rayleigh
terms of the first negative mode per unit lumped mass: ubar:13.91 x1.5 K 3.2e3 / K_G(u) -3.3e3 / K_G(X0) -1.4e3; raw:12 3.6e3 / -4.1e3 / -1.6e3; ubar:21.75 1.2e6 / -5.7e6 / -7.9e4;
raw:20 1.9e6 / -1.2e7 / -8.1e4. So K_G(u) (not K, not K_SP -0.05) is what turns A indefinite. **K_G(X0) is already negative on this mode**; the margin at X0 is 2.2x.

Prestress sign (`diag_c.json`, sigma of `compute_prestress_field`): max principal +26 MPa (tension everywhere centrifugal), but minor principal negative in 21 242 of 23 987 elements
(median -0.18 MPa; -15 MPa min at z < 100; in z 112-114.2: median -0.28 MPa, min -1.74 MPa, 557 of 603 elements; z >= 114.2: -2.0 MPa min).

### 3.2 Newmark amplification of one mode (`tools/diag_kg_rebuild_amp.py`, eta as the run, dt 0.01, c = eta_k lambda + eta_m)

| lambda | -0.01 | -109 | -471 | -1.1e3 | -4.8e3 | -1.35e4 | -1.57e4 | -2.6e4 | -3.1e4 | -4.3e4 | -5.2e5 | +11.57 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| per step | 1.001 | 1.11 | 1.27 | 1.46 | 2.66 | 20.7 | **178** | 5.2 | 4.0 | 2.6 | 1.10 | 0.999 |

The eigenvalues of the 21.75 s proxy include -1.35e4 and -1.57e4 (and -4.8e3, -2.6e4, -3.1e4): the observed first-steps growth (x250, x12.5, x16, x12.5) is of the order the table predicts. A stable
mode (+11.57, flap) decays at -0.1015 /s as in r1 6-20 s.

### 3.3 Replay of the stepper from the saved state (`tools/diag_kg_rebuild_replay.py`)

Stepper rebuilt from `dynamic_newmark.rs` (K_eff = A + a0 M_l + a1 (C+G), C from the current A, lumped M, Coriolis G), start state `(u,v,a)` of `results/<t0>/state.npz`,
force `F_AERO` of `fields.vtu` + the loop's centrifugal load (`rotor_fsi.rs:932-972`) held constant (one-way: the load does not depend on the structure; check below), K_G before the swap = the run's previous
rebuild (proxy), swap to `K_G(X0+ū)` at the rebuild step, same fresh factorisation for each variant.

* **r3, t0 = 20 s, swap at 21.75 s, kg-prev ubar:13.91**: `none` (no swap) stays bounded (max|v| 12 -> 28 -> 70 -> 82 -> 10.6 m/s at +20); **swap to K_G(ubar:21.75 x0.674) -> exponential runaway**:
  max|v| 12 -> 242 -> 519 -> 5.3e3 -> 2.6e4 -> 2.7e5 -> 2.1e6 -> ... -> 1.6e11 (+11 steps), max|u| 18 -> 1.2e3 (+5) -> 6e8; mean ratio 7.6 /step (record 2176..2186: max|v| 5.35 -> 1355 -> 1.7e4 -> 2.8e5 ->
  3.5e6 -> 2e7 -> 4.4e8 -> 7e9, geometric mean 4.7 /step, first three steps x12.5-16); unscaled `ubar:21.75`: x170 /step. The runaway is produced by the operator swap alone.
* **r2, t0 = 12 s, swap at 13.91 s**: `none` no spike (max|a| 61 -> 62); swap to `ubar:13.91` -> max|a| 495 at +1 (record 305) then 280, 110; `x0.5` 316, 155, 90. The spike is reproduced
  (amplitude within x1.6); the subsequent persistent 50 m / 215 rad local state is NOT (max|u| relaxes to 14.8 m by +59 in all variants incl. `none`).
* Fidelity limits (stated, not hidden): the dynamic residual of the snapshot `|f-(M a+(C+G) v+A u)|/|f|` is 0.20 at t = 12 and **0.64 at t = 20**, concentrated at the band nodes 1339/1372/1306 (z0 113.2-113.5,
  3-4e3 N each of |f| 1.5e4), i.e. my K_G(prev) proxy differs from the run's at exactly the local band; the replay pre-swap leg reaches max|u| 17.7 m at step 2175 where the run has 52.4 m. The real operator
  was closer to critical than the proxy (see 3.4).

### 3.4 Static equilibrium A u = f for PD proxies (s1, f = F_AERO(12 s) + centrifugal; no inertia)

| K_G | X0 | ubar:13.91 x0.5 | x1.0 | x1.2 | x1.3 |
|---|---|---|---|---|---|
| tip node 20 flap [m] | 16.89 | 16.90 | 16.93 | 16.94 | 16.95 |
| max rotation, band z 112-114.2 [rad] | 1.94 | 2.16 | 2.47 | 4.06 | **9.85** (node 1440) |
| max translation in band [m] | 16.51 | 16.55 | 16.62 | 16.68 | **17.41** (node 1369, above the tip) |

The tip hardly moves while the local band response diverges hyperbolically as the K_G scale approaches the critical one (between 1.3 and 1.4), at the nodes 1440/1369 that carry the runtime anomaly (1369: 49 m, 1407/1440: 200+ rad).
At x1.0 the amplification is only 1.3x: the in-run excursion of 87x (2.4 -> 215 rad) needs the real `ū` to be within ~1 % of critical or past it (dynamic kick), which the proxy cannot resolve.

## 4. Candidate ratings

| candidate | verdict | evidence |
|---|---|---|
| stale or mixed K_G / KSP reuse with a changed operator | ruled out | `dynamic_newmark.rs:964-973, 827-924` (new Mat, `KSPSetOperators`, C from current A); replay with a fresh factorisation reproduces the runaway |
| K_G rebuild drops the centrifugal stiffening | ruled out (current code) | `||K_G||_F` 1.660-1.668e8 across rebuilds; lowest eigenvalue 11.55 vs 11.57 |
| units | ruled out | `K_G(X0)` reconstruction 1.6702e8 vs 1.670e8 (run) and 8.5e-10 vs production |
| wrong stress sign (K_G sign) | ruled out as the cause of the jump | the same function builds the healthy rebuilds; sigma is tension-dominated (max +26 MPa). The negative K_G term is on a local rotation mode (see physical/numerical) |
| compressive membrane stress from a transient | ruled out | sigma = static centrifugal solve at X0 (`prestress.rs:169-190`), independent of `ū`; only the element geometry carries `ū` |
| rebuild trigger feeding back | ruled out as the cause, shown as the amplifier of the tail | blow-up starts at 2176, first garbage trigger at 2179; `ū` moves ~3 m per step once |u| ~ 2.5e3 m; each later rebuild is built on stretched geometry (||K_G|| 5.7e10 .. NaN) |
| physical buckling-type instability of the deformed state | MODEL-level instability shown (indefinite A, local rotation-dominated mode, critical scale between 1.3 and 1.4 on the 13.91 s proxy); physical for the real blade NOT shown | 3.1, 3.4; rotation fraction >= 0.98, K_G(X0) negative on the mode, 2.4 rad nodal rotation in the linear static solution |
| negative Rayleigh damping / near-singular K_eff on an indefinite A | shown as the amplifier | 3.2; `dynamic_newmark.rs:808-822` |
| load or coupling jump (BEM, preCICE) | ruled out | Force norm 7.42e3-7.43e3 to window 2178, 2-3 iterations, tau_aero unchanged to 2178 |
| lumped-mass stepper (ca7ff689) as an independent cause | not tested | rotation masses 8.8e-11 .. make the band mode huge in rotation, but T18 r1/r2 decay normally for 13 s with the same stepper |
| nature of the 2.4 rad nodal rotations of the LINEAR solution at z 94.6/102.4 (all runs) | not diagnosed | static x0 (s1): 2.41 rad at node 4395 (z0 102.4); present in r0/r1/r2 from t = 2 s |
| no-rebuild control (`KGU=false`) on this setup | not run | `l5_t18_run.sbatch` has the knob; ~4 h N15 |

## 5. What a fix would touch (none made; needs the user)

* `rotor_fsi.rs:563-684` `update_kg_if_needed`: accept/reject the rebuilt K_G by a definiteness check of `K + K_G(ū) + K_SP` (the MUMPS inertia of the gate is ~20 s at N15; cheaper: a Lanczos / local-mode
  indicator for the band) and keep the previous K_G on rejection; add hysteresis (`steps_since_rebuild`) to the deflection branch; the trigger metric `rotor_physics.rs:1343` is a single-node maximum.
* `rotor_fsi.rs:697-727` `kg_window_update`: what is fed to the geometry (the mean `ū` includes the local band: replace by its smooth part, or keep `K_G(X0)` = `kg_use_deformed_coords: false`).
* `dynamic_newmark.rs:808-822, 842`: damping rebuilt from the indefinite A is negative damping (C from `K + K_SP` or a PSD part).
* `prestress.rs:169-190` / the shell `assemble_geometric_k` kernel (aeroelast-core): the rotation block of K_G on the outboard band (negative at X0) and the element-local sigma on a distorted geometry.
* The outboard z 112-114 region itself (web end, 1 mm floor of T16, L16/L28): the same locus has produced the T12/T16/L28 findings.

## 6. Unfinished

* In-run `ū` at 1391 / 2175 is a proxy; to remove it, rerun r1 (or N15 two-way) with `ū` (or a checkpoint of `u,v,a,ū` every 100 steps) written out, or the `KGU=false` control; not done.
* The replay does not reproduce the persistent local state after the 1391 rebuild (operator mismatch at the band, residual 0.64 at t = 20); no replay from a state with the exact previous operator.
* Physical vs model nature of the band mode; the 2.4 rad nodal rotations of the linear solution.
* `mem_search` unavailable here (memory entry not read, see section 1). `tools/__pycache__/diag_kg_rebuild*.pyc` was created by the jobs (git-ignored, outside the allowed surfaces).

## 7. Results of the KGU=false control (2026-12-09, analysis only; run `$SCRATCH/l5_twoway/t21/r1kgu-11778206`)
Run: T18 script, ONEWAY=true, KGU=false (`case/solid.yaml:48 kg_use_deformed_coords: false`, checked), N15 (as T18), dt 0.01, 30 s; COMPLETED 0:0, 53:11 elapsed, 3000 windows, "Simulation completed successfully", no error in solid.log. Reference: T18 r1 `$SCRATCH/l5_twoway/t18/r1-11777903` (same with K_G(u) true: rebuilds at steps 1, 450, 1391, 2175, blow-up at 21.80 s).
Tools: the T18 estimator `logs/l5_twoway/t18/analyze.py` (no new estimator; fit 6 s to end -> `table.md/json`; 6.0-20.3 s on both runs -> `table_t6-20.3.md/json`), plus `t21_stats.py` (bem_report.csv extremes) and `t21_ratio.py` (Max Disp / Tip Disp Mag per step range).
* Bounded through 30 s: max Max Disp 33.73 m (t 0.95 s, the start-up transient), max |tip Y| 33.23 m, last-second tip Y 17.29-18.33 m, no non-finite value; Max Disp / Tip Disp Mag <= 1.0019 at all times after 1 s. T18 r1 reached 18.84 m at 21.60 s and > 1e6 m at 21.84 s.
* K_G rebuilds: ONE line in solid.log, step 1 (K_G(u)=false, def_ratio 0, ||K_G||_F 1.670e8, the same as r1's step-1 rebuild). None after. Follows from the code: with kg_use_deformed_coords off the deflection ratio is forced to 0 and `deflection_significant` requires the flag (rotor_fsi.rs:595-613), and omega is constant (0.7917 rad/s). So the control has no rebuild to be followed by an acceleration spike: the L50 "spike after every rebuild" (x1.8-x20) could not be checked (accelerations are not in the logs; proxy below).
* Proxy for the off-tip local state after a rebuild (Max Disp / Tip Disp Mag, `t21_ratio.py`): T18 r1 <= 1.0037 (steps 10-449), 1.0017 (451-1390, after the step-450 rebuild), up to 2.88 (steps 1392-2170, after the step-1391 rebuild; Max Disp up to 52.3 m with the tip ordinary), then 1977 (2177-2181, the blow-up). r1kgu <= 1.0019 over the whole run.
* Rate and frequency, tip flap: r1kgu 6.0-28.4 s sigma -0.1010 +- 0.0025 /s at 0.540 Hz (halves -0.1079 / -0.0991), against the Rayleigh flap -0.1015 /s at 0.5414 Hz (-0.5 %); mean 17.92 m, half-amplitude 7.90 -> 0.94 m. Over 6.0-20.3 s (T18 r1's last good range): r1kgu -0.1056 +- 0.0034, r1 -0.1073 +- 0.0030, 0.540 Hz both (difference 0.0017, below 1 se): up to the step-2175 rebuild the K_G(u) run and the control are indistinguishable in sigma and f.

Verdict: the blow-up of T18 r1 does not occur when the K_G(u) path (deformed-coordinate K_G and its deflection-triggered rebuild) is off, everything else equal (same snapshot, case, mesh, one-way settings); the run stays bounded 8 s past r1's blow-up time to t 30 s, at the structural decay rate. This is consistent with the L50 mechanism (K_G assembled on X0 + u_mean) and removes the alternatives "the one-way stepper / mass / damping blow up by themselves at about 22 s" and "another deterministic instability of the case at step 2175". Cross-evidence from T19 (t19 README 7.4): s_m1 (two-way, scale -1) showed the same signature after its third rebuild (step 1249, def_ratio 2.0e-2 -> off-tip growth from step 1261 -> rebuilds every step from 1311 -> NaN); s_05 shows a bounded off-tip excess (<= 1.097) after its step-1934 rebuild.
Not proven by this run: (i) it switches off the deformed-coordinate assembly AND the rebuild trigger together, so it cannot separate "K_G built on deformed coordinates" from "any K_G rebuild"; a rebuild at X0 coordinates was not exercised; (ii) the negative-eigenvalue / negative-damping chain of L50 (still a proxy-state result, no checkpoint at 2175); (iii) one run each, no repeat of r1, so the trigger (step 2175, 4th rebuild) is not shown to be deterministic; the s_m1 blow-up came at the 3rd rebuild (def_ratio 2.0e-2) while r1's step-1391 rebuild (also 2.0e-2) did not run away, so the def_ratio level alone does not decide; (iv) kg_use_deformed_coords=false removes the geometric stiffening on the deformed shape; its cost for rated-state numbers was not measured (diagnostic, not a fix candidate); (v) the acceleration spike after rebuilds is not checked (no rebuild in this run).
