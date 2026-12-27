# L5 T17 (odd/tasks/l5-two-way.md T17, L44): T5f/T15 coned two-way re-measured with the stepper mass fix and `web_min_thickness` 0.001

Spec: S5 S6. Submission record; results are added by the parent after the runs. Written 2026-12-08.

## 1. Frozen snapshot (taken 2026-12-08 14:06, main tree clean: `git status --short` empty)
- Revision: **8be4822041970f7985f1479fb192b4fa6c8702c8** (`8be48220`, branch feat/windio2-support; contains ca7ff689 stepper mass fix and b09d8f99 `web_min_thickness`).
- Snapshot dir `$SCRATCH/tmp/l5_t17/snap` = `git archive HEAD src tools/l5tw_t5_cases scripts/aeroenv.sh` + the installed release extension copied beside the tracked
  `src/_aeroelast/__init__.py` shim. `COMMIT` file in that dir. The runs use `PYTHONPATH=$SNAP/src` and the case templates from `$SNAP/tools/l5tw_t5_cases`
  (byte-identical to the tree's and to T15's: `git diff 0c8ffe34 HEAD -- tools/l5tw_t5_cases scripts/aeroenv.sh` empty); later edits or rebuilds of the tree cannot reach them.
- Extension: `/scratch/leahk/eduardo.donestevez/venv/lib/python3.12/site-packages/_aeroelast/_aeroelast.cpython-312-x86_64-linux-gnu.so`, mtime 2026-12-08 11:37 (one minute after ca7ff689, 11:36),
  4 937 969 bytes, **md5 3fa1b65300fa166532e0afedb482e689**; the snapshot copy has the same md5. (T15 snapshot .so: md5 30e32c59475f8bc263a36bde2165e528, 4 888 664 bytes, K_G fix 589508f9, no mass fix.)
- Proof that it carries the mass fix commit: `strings <snap .so> | grep -c run_newmark_reduced_response` = 9 (T15 .so: 0); `hasattr(_aeroelast, "run_newmark_reduced_response")` = True through
  `PYTHONPATH=$SNAP/src` (also printed at the head of every job log). That binding was added by ca7ff689 together with the row-sum `m_diag` fix of the four FSI bindings
  (`git show ca7ff689 --stat`: fsi.rs, lib.rs, dynamic_newmark.rs, setup.rs). It is a symbol proof of the build, not a behavioural test of the row sum.

## 2. Script and case
`scripts/slurm/l5_t17_run.sbatch` = `l5_t15_run.sbatch` with: OUT t17, `--output` and TMPDIR job dir under t17 / `$SCRATCH/tmp/l5_t17`, templates from the snapshot, the extra
`web_min_thickness: $WEBMIN` (default 0.001) inserted after `chord_divisions:` in both generated yamls (tools/ not edited; the generated yaml is patched like the T15c TIPCAP switch),
`GATE_ONLY=true` mode (generate the case, build the meshes through the run path, stop) and the `.so` check. Everything else (cone_structure, deformed_precurve, tip_cap default, dt,
windows, damping, K_G settings, fluid settings, precice-config, --ntasks 8) is the T15 text.

Diff of the generated case files vs T15 (`diff $SCRATCH/l5_twoway/t15/n20-11775044/case/X t17/gate20-11777577/case/X`; same for N30 vs `t15/n30-11775738`; same REPO path, so no path differences):
```
fluid.yaml  16a17 >       web_min_thickness: 0.001   # T17 (L43): total-thickness floor of the web elements at the free end [m]
solid.yaml  10a11 >       web_min_thickness: 0.001   # T17 (L43): ...
precice-config.xml: identical
```
Copies of the generated yamls: `case_N20/`, `case_N30/` (this directory).

## 3. Gate on the run configuration (jobs 11777577 N20 on sequana_cpu_dev, 11777585 N30 on sequana_cpu; `gate_t17.py`; logs `t17-l5t17_gate{20,30}-*.out`)
Fluid mesh through `aeroelast.cli.run_bem_fsi._build_mesh` (the production entry point), solid generator block through `gmsh_blade_from_config(...).generate(renumber="rcm")`.
| | describe() | full mesh nodes / elements | web elements raised (mesher log) | added mass | verdict |
|---|---|---|---|---|---|
| N20 | chord_divisions=20 span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid tip_cap=True web_min_thickness=0.001 | 38485 / 39667 (fluid coupling subset 33091 / 33138) | 8 (4 per web) | +0.004849 kg | OK = L43 |
| N30 | same with chord_divisions=30 | 83953 / 85721 (coupling subset 70681 / 70756) | 20 (web0 12) | +0.004527 kg | OK = L43 |
Solid and fluid meshes agree (nodes, elements, web count). `aeroelast from` = the snapshot in every log.

## 4. Rigid twin: reused, not resubmitted
`tools/l5tw_t5_rigid.py` run on the generated T17 N20 fluid yaml (in the gate job, `rigid_cone_N20_t17.json`) against `../t5f/rigid_cone_N20.json`: thrust 2488961.9207933424 N, torque 19996329.613736656 N m,
power 15830721.197745327 W, strip radii and reference twist: **identical to all digits** (force sum differs 9e-9 N); only the element count (33119 -> 33138 cap) and the yaml path differ.
Argument: the twin is BEM-only on zero displacement, it reads the reference coordinates and the skin wall-length weights, not the laminate thickness (wall_flow_realisation false), and the floor
changes only web core thickness. It was already mesh-independent between N20 and N30 (t5f README line 14). N30 rigid not re-measured (the T5f record serves both, as in T15).

## 5. Runs
Submitted after both gates passed (snapshot `$SCRATCH/tmp/l5_t17/snap`, `--ntasks=8`, partition sequana_cpu_bigmem chosen (running jobs sequana_cpu 1 = check-full 11777459, bigmem 0), then MOVED to sequana_cpu with `scontrol update` while pending (bigmem estimated start 2026-12-11, all nodes allocated; sequana_cpu had mixed nodes, both started within 2 min); MaxSubmit limit of the dev
partition is 1 job, hence the N30 gate on sequana_cpu).
| job | what | partition | limit | id |
|---|---|---|---|---|
| coned N20 two-way, 60 s, `MAXT=60` | `--job-name=l5t17_n20` | sequana_cpu (moved) | 06:00:00 | 11777597 |
| coned N30 two-way | `--job-name=l5t17_n30` | sequana_cpu (moved) | 10:00:00 | 11777598 |
Run dirs `$SCRATCH/l5_twoway/t17/n20-11777597/`, `n30-11777598/`; job logs `t17-l5t17_n{20,30}-<id>.out` here; `fluid.log` / `solid.log` in the run dirs.
Time basis: T15 N20 took 1h39 (6 h limit as T15); T5f N30 single-node runs 3h09-3h46 (11774344/45); the T15 N30 runs (6 h, 12 h) are not a basis (diverging, K_G rebuilt 418 times, cross-node).
10 h = 2.6x the longest single-node N30, covering a cross-node placement.

## 6. Early health (worker, 2026-12-08 ~14:35-14:50 run time; first 150 windows, N20 also to step 447)
Max Vel [m/s] from `results/structural_report.csv`, steps 21 / 71 / 150: N20 57.0 / 8.8 / 30.7; N30 58.5 / 8.8 / 30.4 (L39 pilots with the defective mass: 0.4 / 0.08 / 0.11 at N30 T5f, 16 / 210 / 1.3e4 unstable).
The numbers are a physical start-up transient, not growth: the blade starts from rest under the full aero load and rings on the first flap mode (max |u| 20.3 m at step ~60, 5.7 m at ~140, steady 14 m);
per-50-step max Max Vel at N20: 64.7, 39.1, 41.3, 37.4, 23.6, 24.4, 25.4, 21.2, 26.3 (decaying); N20 and N30 agree to 0.4 % at the same steps. K_G rebuilt once (step 1), no NaN in solid.log / fluid.log.
Pace: N20 ~2.3 s/step (T15 N20: 1h39 / 6000 -> ~1 s/step; transient windows need ~4.9 iterations), N30 ~4 s/step, 2 nodes (sdumont[6128-6129]).
Completion: `grep "fluid exit" t17-l5t17_n{20,30}-<id>.out`; divergence: `grep -ci nan solid.log fluid.log`, Max Vel growing, `K_G rebuilt` count > 2.

---
# Results of the N20 run (worker, 2026-12-08; spec odd/tasks/l5-two-way.md T17, S5 S6). N30 (11777598) was NOT waited for and NOT touched (one read-only look at its bem_report.csv, section 7)

Run `$SCRATCH/l5_twoway/t17/n20-11777597/`: COMPLETED 3h57, fluid exit 0 / solid exit 0, 6000 windows (60 s), `grep -ci nan` 0, every window converged (`precice-Solid-iterations.log`: 0 non-converged, mean 4.55 iterations, max 9; T15: mean 2.02, max 10),
K_G rebuilt at steps 1 (def_ratio 5.2e-8) and 628 (1.0e-2). Files here: `settle_data.py` -> `settle_series.npz`, `settle.py` -> `settle.{md,json}`, `n20_means.npz` + `report.{md,json,stdout}` (T15 tools, section 9), `delta_vs_t15.{py,md,json}`, `ring_groups.py` (+ `.out`), `cross_n20.json`, `cross_vs_t15.{py,md}`, `t17-t17_cross-11777872.out`.

## 6. Settling (step 1): the run is NOT settled; it is on a growing, saturating flap limit cycle

**Headline.** With the real mass the blade does not ring down onto the steady deflection of T15 (14 m); it oscillates about ~9-13 m with an amplitude that GROWS from the start-up value to saturation near 50 s. Definitions kept: T15 mean = last whole revolution
(T_rev = 60/7.56 = 7.9365 s, 794 windows); every table below is `settle.md` / `settle.json` (reproduce: `scripts/aeroenv.sh python logs/l5_twoway/t17/settle_data.py <run> logs/l5_twoway/t5f/rigid_cone_N20.json logs/l5_twoway/t17/settle_series.npz`, then `settle.py settle_series.npz settle --ref <T15 bem_report.csv>`).

| tip-node flap, per 4 s block | 4-8 s | 12-16 | 20-24 | 28-32 | 36-40 | 44-48 | 52-56 | 56-60 | T15 N20 last rev |
|---|---|---|---|---|---|---|---|---|---|
| min / max m | 7.7 / 20.4 | 7.0 / 21.0 | 4.6 / 22.8 | 0.9 / 25.1 | -4.9 / 27.8 | -10.5 / 29.7 | -13.5 / 30.1 | -13.4 / 29.5 | p2p 0.28 m |
| peak-to-peak m | 12.7 | 14.0 | 18.2 | 24.1 | 32.7 | 40.1 | 43.7 | 42.9 | |

- **Growth**: cycle-by-cycle half peak-to-peak, log-linear fits: tip flap sigma = +0.031 /s (6-20 s), +0.030 (12-30), +0.038 (20-40), +0.031 (30-50), +0.0087 (44-60) [e-fold 32 s, saturating]; edge +0.033 ... +0.016; torque +0.053 ... +0.010; production twist 0.95 R +0.024 ... +0.0075.
  There is no decay at any time after the first 4 s: p2p 12.7 -> 14.0 m between 4-8 and 12-16 s, (block centres 8 s apart) where the structural sigma = -0.153 /s alone would have cut it to 0.29x. Max |v| 64.7 (0-5 s), 43.6 (5-10), 42.0 (10-15), then 59, 96, 138, 174, 175 m/s (20-25 ... 55-60 s): the "decaying Max Vel" of the early-health note (first 447 steps) is the start-up transient only.
- **Frequency**: 0.793 Hz (2-26 s) -> 0.771 (26-38) -> 0.748 (38-50) -> 0.739 Hz (48-60); the 2f component grows with amplitude (0.14 -> 0.38 of the fundamental in the flap; in the last revolution torque has 2f 0.88, 3f 0.34, 4f 0.22). It is NOT the 0.5 Hz of the brief and not 1P
  (0.126 Hz; 0.74 Hz = 5.9 P, not an integer). Structural K + K_G + K_SP modes at this mesh (L43): flap 0.542, edge 0.690 Hz. The coupled oscillation sits above both (inferred: aerodynamic stiffness of the displacement-fed loads moves it; not measured separately).
- **Net damping (inferred)**: Rayleigh zeta = 0.03 on modes 1-2 (solid.yaml); with those two modes taken as the 0.542 / 0.690 Hz modes zeta(0.79 Hz) = 0.0308, structural sigma = -0.153 /s. Measured net sigma = +0.031 /s, so the coupling contributes about +0.18 /s (zeta_eff ~ -0.037). The fluid participant
  reads only `Displacement` (plus Omega / Theta, `precice-config.xml` lines 69, 85-86), so there is no velocity-proportional aerodynamic damping channel in the model (measured from the config; that this is the cause is NOT shown).
- **Not a coupling-iteration artefact (measured)**: all windows converge (relative 1e-4 on Displacement and Force, IQN-ILS), at most 9 of 30 iterations; Newmark gamma 0.5 beta 0.25 has no algorithmic damping. **Not a mesh artefact (measured, read-only on N30 11777598 up to 39.2 s)**: N30 flap p2p per 4 s block 12.6 / 12.1 / 13.8 / 14.7 / 17.7 / 18.4 / 22.9 / 24.9 / 29.0 (4-8 ... 36-40 s) vs N20 12.7 / 12.3 / 14.0 / 14.9 / 18.2 / 19.0 / 24.1 / 26.5 / 32.7; torque min -12.4 vs -14.0 MN m. Same growth at both meshes (p2p differs 0.4-11 %, the gap widening with amplitude).
- **T15 criteria on this run**: `stable_to` (max|U| growth last/prev 5 s < 1.05) = True (0.982; max|U| saturates at 30.6 m): the criterion is blind to a saturated limit cycle. The drift-per-revolution criterion fails: last vs previous revolution power/torque -53.7 %, thrust -2.97 %, tip flap node -2.78 %, tip edge -24.8 %, production twist 0.6 R +18.8 %, 0.8 R +6.0 %, 0.95 R +1.2 % (T15: < 1e-6 %).
- **Window means vs window choice** (power MW, whole revolutions back from 60 s): 1.33 / 2.88 / 4.95 / 7.31 / 9.76 / 11.43 / 12.53; torque 1.68 / 3.63 / 6.26 / 9.23 / 12.33 / 14.44 / 15.83 MN m; thrust 1.65 / 1.70 / 1.78 / 1.90 / 2.05 / 2.14 / 2.10 MN; tip-node flap 8.67 / 8.91 / 10.00 / 11.70 / 12.40 / 12.70 / 13.31 m.
  Last 1 / 2 / 4 revolutions: power 1.33 / 2.10 / 4.12 MW, torque 1.68 / 2.66 / 5.20 MN m, flap 8.67 / 8.79 / 9.82 m. The mean is not converged for any quantity; the torque mean is still falling by ~2 MN m per revolution at 60 s. Last-revolution p2p / |mean|: torque 3000 %, power 3000 %, thrust 295 %, flap node 504 %.
  A fundamental of amplitude A at 0.739 Hz leaks into a whole-revolution mean by at most A |sin(pi f T)| / (pi f T) = 0.022 A (fT = 5.865): 0.5 m of the flap (A = 21.8 m, 2f and the saturation add to it); the measured spread over the last three revolutions is 1.3 m (flap node), 3.6 MW (power).
- **Is 60 s enough? No, for none of the quantities, at any verdict tolerance** (S5 5 %, mesh band 1 %, deltas 0.2 pp; T17 - T15 resolution 0.04-0.07 %). The oscillation does not decay, so no run length gives a steady value on this configuration; a run long enough to see the saturated cycle become periodic would need at least ~300 s more
  (residual growth sigma 0.009-0.010 /s, e-fold 100-115 s) and its mean would be a limit-cycle average, not the L5 rated steady state. For a steady state to exist the net growth must be negative: the coupled mode needs about +0.03 /s more removal than the model has (+0.18 /s of coupling anti-damping against 0.153 /s structural).
  For scale: with only the structural sigma = -0.153 /s a +-6 m ring (the start-up value) falls below 0.07 m (0.5 % of 14 m) in 30 s, i.e. 60 s plus one averaging revolution would suffice.

## 7. Nodal reads: the snapshot sampling of T5f is also invalid here
`l5tw_t5f_core.py` printed `sampling error (tip displacement, snapshot mean vs whole-revolution mean): X +0.8922 m (+271 %); Y +3.5021 m (+40.4 %); Z +0.6466 m (+56.4 %)` (T15: <= 0.004 %): the 4 snapshots at 54/56/58/60 s (2 s spacing, f = 0.74 Hz: 1.48 cycles apart) do not average the oscillation.
The axis tip flap / edge and the rigid-slab twists of section 9 are therefore single-phase samples (their spread over three groups of four snapshots: 3.0 m, 0.17 m, 1.8 / 3.0 / 5.0 deg).

## 8. Ring grouping the run used (item 4)
The run log does not carry it (`skipped_rings=0 ... distribute_fallbacks=53` is the wall-flow-off diagnostic, identical in T15 and T17), so it was recomputed with the run's own source (`PYTHONPATH=<snapshot>/src`, `ring_groups.py`, the production `_build_mesh` on the run's `case/fluid.yaml`):
- T17 snapshot 8be48220 (`$SCRATCH/tmp/l5_t17/snap`, `ecd4e826` is an ancestor, `coupling_elements` present, 19 cap elements excluded): **663 ring groups, 1 without a closed cell**, 0 open rings, 0 groups < 3 nodes, 16 extra cycles (`ring_groups_t17.out`). Matches L39 (663 / 1).
- T15 snapshot (`$SCRATCH/tmp/l5_t15/snap`, no `coupling_elements`): **665 groups, 3 without a closed cell** by this script's definition (`ring_section(...).cells` empty; L39 states 4 "unrealisable", a different count, not reconciled), 0 open, 30 extra cycles (`ring_groups_t15.out`). Same coupling mesh in both (33091 nodes / 33138 elements).

## 9. T17 N20 report with the T15 / T5f tools (item 2)
Commands (cwd repo root, `scripts/aeroenv.sh`, TMPDIR `$SCRATCH/tmp/l5_t17/settle-tmp`; tools of the tree, identical to the snapshot's templates; no band touched):
```
python tools/l5tw_t5f_core.py $SCRATCH/l5_twoway/t17/n20-11777597 logs/l5_twoway/t17/n20_means.npz
python tools/l5tw_t5f_report.py --out logs/l5_twoway/t17/report --run n20=$SCRATCH/l5_twoway/t17/n20-11777597 --means n20=logs/l5_twoway/t17/n20_means.npz --rigid logs/l5_twoway/t5f/rigid_cone_N20.json > logs/l5_twoway/t17/report.stdout
```
Rigid twin = the T5f record (identical to the T17 re-run, section 4). Mesh: GmshBladeMesh chord-scaled N20, span_aspect 1, tip_cap True, web_min_thickness 0.001, 38485 nodes / 39667 elements, coupling 33091 / 33138 (fluid.log, solid log). **Every number below is the T15 definition applied to a run that is not settled (section 6): the verdicts are rows of the tool, not evidence of a steady-state disagreement.**

| quantity | T17 N20 | OpenFAST SONATA [deck] | rel % | verdict (S5 5 %) |
|---|---|---|---|---|
| power MW | 1.3305 | 15.311 [15.351] | -91.31 [-91.33] | RED [RED] |
| torque MN m | 1.6806 | 19.340 [19.391] | -91.31 [-91.33] | RED [RED] |
| thrust MN | 1.6532 | 2.184 [2.186] | -24.32 [-24.36] | RED [RED] |
| flex-rigid P, Q (% of rigid) | -91.60 | -2.73 [-2.46] | diff -88.9 pp | RED |
| flex-rigid thrust | -33.58 | -11.78 [-11.72] | diff -21.8 pp | RED |
| tip flap, axis z 117 (4 snapshots) | 12.255 m | 15.035 | -18.49 | RED |
| tip flap, tip node (last revolution) | 8.666 m | 15.035 [14.583] | -42.36 [-40.57] | RED [RED] |
| tip edge, axis / tip node | -1.2205 / 0.329 m | -1.567 [-1.324] | -22.09 / -78.99 | RED |
| twist 0.6 / 0.8 / 0.95 R, production read | -1.003 / -2.598 / -4.123 deg | -0.909 / -2.409 / -3.672 | +10.4 / +7.9 / +12.3 | RED / RED / RED (deck: PASS -3.56 / RED +5.75 / RED +15.5) |
| twist 0.6 / 0.8 / 0.95 R, rigid-slab read (4 snapshots) | +5.198 / +4.751 / -1.244 deg | same | +472 / +97 / -66 | RED / RED / RED |
| twist production vs AeroDyn effective | -1.003 / -2.598 / -4.123 | -0.976 / -2.541 / -3.847 | +2.8 / +2.3 / +7.2 | PASS / PASS / RED |
Health block of the tool: last window 60.00 s, 6000 windows, max|U| last 13.04 m, `stable to 60 s True`, growth 0.9819, K_G rebuilds 1: 5.16e-8, 628: 0.0100. Our rigid vs OpenFAST rigid +0.58 % (P, Q), +0.52 % (T) (unchanged). The three PASS cells above (twist production vs deck 0.6 R, vs AeroDyn effective 0.6 / 0.8 R) are coincidences of an oscillating twist (+-17 deg about the mean), not agreement.

## 10. T17 - T15 at N20 (item 3; `delta_vs_t15.md`, `.json`, `.py`)
"spread" = max - min over the last three windows of the same kind (three revolutions, or three groups of four snapshots), model-free.
| quantity | unit | T15 | T17 | T17 - T15 | rel % | spread T17 | verdict SONATA T15 -> T17 |
|---|---|---|---|---|---|---|---|
| power | MW | 15.352 | 1.3305 | -14.02 | -91.3 | 3.62 | PASS -> RED |
| torque | MN m | 19.391 | 1.6806 | -17.71 | -91.3 | 4.58 | PASS -> RED |
| thrust | MN | 2.2281 | 1.6532 | -0.575 | -25.8 | 0.129 | PASS -> RED |
| flex-rigid P, Q | % of rigid | -3.027 | -91.60 | -88.57 | | | RED -> RED |
| flex-rigid T | % of rigid | -10.48 | -33.58 | -23.1 | | | RED -> RED |
| tip flap axis / node | m | 14.069 / 13.974 | 12.255 / 8.666 | -1.81 / -5.31 | -12.9 / -38.0 | 3.00 / 1.33 | RED -> RED |
| tip edge axis / node | m | -1.4235 / 1.4283 | -1.2205 / 0.3291 | +0.20 / -1.10 | -14.3 / -77.0 | 0.17 / 0.18 | RED -> RED |
| twist 0.6 / 0.8 / 0.95 R production | deg | -0.383 / -2.117 / -4.331 | -1.003 / -2.598 / -4.123 | -0.62 / -0.48 / +0.21 | +162 / +23 / -4.8 | 0.18 / 0.15 / 0.28 | RED -> RED |
| twist 0.6 / 0.8 / 0.95 R rigid-slab | deg | -0.428 / -2.382 / -5.418 | +5.198 / +4.751 / -1.244 | +5.6 / +7.1 / +4.2 | | 1.8 / 3.0 / 5.0 | RED -> RED, 0.8 R PASS -> RED, RED |

**Test of "steady means do not depend on the stepper mass": FAILED, but as a no-steady-state finding.** Every mean moved by far more than any spread (power -91 % against a spread of 24 % of the T15 value; thrust -26 %). The T15 means were the steady fixed point of a quasi-static stepper (0.05 % of the mass);
with the real mass that fixed point is unstable at the coupled-mode level, so there is no steady mean to compare.

**Attribution.** MEASURED: (i) *Floor + ring fix cannot produce it statically*: the cross-application (section 11) puts the identical AeroDyn mean loads on the T15 and the T17 shells (they differ by the 8 floored web elements): tip flap 13.767 -> 13.774 m (+0.05 %), edge -1.4007 -> -1.4012 m,
slab twist 0.6 / 0.8 / 0.95 R -0.4442 / -2.3629 / -5.0862 -> -0.4443 / -2.3848 / -5.0924 deg; shell-vs-BeamDyn-linear tip flap -7.44 % (T15) vs -7.43 % (T17) under loads that differ by 28 % in flap. L43 measured the floor's own price: mass +0.0048 kg, first flap / edge / torsion <= 0.00013 %.
(ii) *The ring-topology fix changes the BEM load distribution and the production twist read, not the physics*: L39 (c) measured <= 0.6 pp on every shell-vs-BeamDyn percentage and W -0.08 % for the T5f -> T15 mesh change; the production-twist control without load moves 0.8 R by 0.004 deg between the two snapshots (cross, `shell coned load none`).
(iii) *Growth with true mass*: the growth appears in the run with the true mass and with both fixes together; no run isolates one change (T15 N20 has none of the three, T17 has all three; an N20 run without the floor is unstable at true mass, L40/L43).
INFERRED: the mass fix is the cause of the *appearance* of the dynamics (it is the only one of the three that changes the equations of motion the run integrates; the quasi-static stepper hid the mode); the growth itself is a property of the coupled model (displacement-fed loads, no velocity channel), exposed, not created, by the mass fix.
The ring-topology fix feeds the twist estimate of the feedback loop and could shift the growth rate; its effect on sigma is not measured. Isolating experiments NOT run (parent's call; each is a 150-1500-step N20 pilot or a 4 h run): (a) the T4b twin (`deformed_precurve` false) at true mass; (b) the same run with the BEM loads frozen to the T15 steady field (one-way dynamic at true mass: does the blade ring down to 14 m?);
(c) the T15 snapshot's legacy ring grouping with the mass fix (needs a src state outside this task); (d) a damping scan (Rayleigh zeta 0.06 / 0.10) to find the threshold.

## 11. Cross-application on the T17 N20 mean loads (item 5; job 11777872, sequana_cpu_dev, COMPLETED 7 min 39 s; `cross_vs_t15.md`)
`scripts/slurm/l5_t17_cross.sbatch` (copy of the T15 one: T17 snapshot, `logs/l5_twoway/t17/n20_means.npz`, `--run-case-solid $SCRATCH/l5_twoway/t17/n20-11777597/case/solid.yaml`, `--work $SCRATCH/l5_twoway/t17/bd-11777872`, out `cross_n20.json`; TMPDIR `$SCRATCH/tmp/l5_t17/job-<id>`).
Guard passed (run mesh vs coned shell 1.43e-14 m, 38485 unique nodes); mesh line `GmshBladeMesh ... chord_divisions=20 ... tip_cap=True web_min_thickness=0.001 -> nodes=38485`. **The loads are the 4-snapshot means (54-60 s) of the oscillating run (resultant [77309, 906132, 110630] N vs T15 [97122, 734712, 87922]): they are not a steady load, so the shell-vs-BeamDyn percentages are not evidence about the structure model.** What stays meaningful are the controls and the linear (load-shape-light) ratios.
| quantity (our loads) | T15 shell | T17 shell | T15 BD lin / nl | T17 BD lin / nl | T15 shell vs lin / nl % | T17 shell vs lin / nl % |
|---|---|---|---|---|---|---|
| tip flap m | 14.0609 | 17.9926 | 15.1912 / 14.8642 | 19.4369 / 18.7350 | -7.44 / -5.40 | -7.43 / -3.96 |
| tip edge m | -1.4259 | -1.3552 | -1.4916 / -1.5289 | -1.4117 / -1.4243 | -4.41 / -6.74 | -4.00 / -4.85 |
| twist 0.6 R deg | -0.4275 | -0.3040 | -0.6515 / -0.8957 | -0.6056 / -0.5150 | -34.39 / -52.27 | -49.81 / -40.97 |
| twist 0.8 R deg | -2.3374 | -2.1018 | -2.0070 / -2.4125 | -1.8644 / -1.8002 | +16.46 / -3.11 | +12.73 / +16.75 |
| twist 0.95 R deg | -5.0138 | -4.6284 | -3.3266 / -3.7887 | -2.9815 / -2.8638 | +50.72 / +32.33 | +55.24 / +61.62 |
| W = 1/2 sum f.u J | 1 943 737 | 3 153 623 | | | | |
Controls: AeroDyn loads identical (resultant [98354, 723191, 86268] in both), `no load` rows identical to 4 digits; the shell-vs-BD-linear flap ratio -7.44 -> -7.43 % and edge -4.41 -> -4.00 % say the linear structural comparison is unchanged by floor + ring fix (L5 verdict basis); the nonlinear BeamDyn column changes sign of nl - lin in twist (nl 0.6 / 0.8 / 0.95 R twist smaller than lin) under the oscillation-phase load, which is a property of that load, not of BeamDyn.
**Verdict change vs the T15 cross (L39 c): none that can be read as evidence**: the rows move by up to +-16 pp (twist) and +1.4 pp (flap vs nl) because the load moved, not the structure.

## 12. Not done / open
- N30 (11777598): not waited for; its early data (read-only) show the same growth (section 6). The N20-N30 band and N30 stability cannot be stated from T17.
- No isolating run (section 10), no BeamDyn / OpenFAST dynamic check of the same start-up, no velocity-channel test, no longer N20 run, no change of any band, tool, src or crates file. Open for the parent: whether the limit cycle is a defect of the model (displacement-only coupling) or of the start (a run that starts from the T15 steady state and a smaller step response would test it).
- Scratch left: `$SCRATCH/tmp/l5_t17/settle-tmp`, `$SCRATCH/tmp/l5_t17/job-11777872`, `$SCRATCH/l5_twoway/t17/bd-11777872` (cross work dir); `logs/` is gitignored; `scripts/slurm/l5_t17_cross.sbatch` is new and untracked.
