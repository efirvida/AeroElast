# L5 T15 (odd/tasks/l5-two-way.md T15, L35): T5f re-measured on the merged gmsh-mesh-quality mesh

Source: HEAD 0c8ffe34 on feat/windio2-support (merge 5bf56275 of origin/feat/gmsh-mesh-quality: tip_cap default True, web-aware inset,
final quality gate). Written by the T15 launch worker; the runs finish after this file.

## 1. Mesh tests (login node, main tree)
`scripts/aeroenv.sh python -m pytest tests/software/mesh/test_gmsh_*.py -q -x` -> **98 passed in 140 s** (`gmsh_tests.log`).

## 2. Is the v2 test path (tests/support/v2_blade.py, L3 anchors) affected? Mesh: NO. Cache key: YES (rebuild cost only).
- `v2_blade._generate_raw` calls `models/blade/numad/mesh_gen/gmsh_skin.generate_mesh_gmsh` (tests/support/v2_blade.py:156,165) and never
  `core/mesh/gmsh_blade.py` (tip cap, `inset`, `final_quality_gate`, `add_tip_cap` live only there, gmsh_blade.py:144,87,373).
  `git diff --stat 979d3748 HEAD -- src/aeroelast/models` is empty; the merge touches config.py (+2 `tip_cap` fields), generators.py
  (`BladeMesh.tip_cap` forwarded), gmsh_blade.py, new gmsh_quality.py, runner.py (`tip_cap` in `_GMSH_SIZING_KEYS`).
- Evidence: `generate_mesh_gmsh(topology, 0.25, chord_divisions=20, span_aspect=1, min_band 2/1.0, h_range default)` on the pre-merge src
  (979d3748) and on HEAD: nodes 38485, elements 39648, sha256(nodes+elements) 6d97d9d42c04de9a0d57 on both (`v2_raw_N20_{pre,head}.log`,
  `rawhash.py`).
- Side effect: `v2_blade.source_digest()` includes gmsh_blade.py bytes (v2_blade.py:71,92-104), so every v2 cache key changed
  (N20: old 585fb3fd... new dad9d086...). The first anchor test after the merge regenerates its meshes (no old npz to reuse at N20): longer
  wall time, same arrays. Not a physics change.

## 3. Quality gate on the coned coupling meshes the run builds (`quality_gate_N{20,30}.log`, `gate.py`)
GmshBladeMesh chord_divisions 20|30, span_aspect 1, min_band 2/1.0, skin_reference mid, h_range [0.05, 0.25], tip_cap True. Coning is a rigid
rotation about the hub (0,0,-3.97) by -4 deg; the gate was run on the unrotated and on the rotated nodes+normals: identical, 0 violations.
| | raw elements | + tip cap | nodes | skin / web0 / web1 / tip_cap | cap trim (TE, nose) | gate (4 limits) |
|---|---|---|---|---|---|---|
| N20 | 39648 | 39667 | 38485 | 33119 / 3281 / 3248 / 19 | 3, 0 | passed, 0 violations in every surface |
| N30 | 85687 | 85721 | 83953 | 70722 / 7513 / 7452 / 34 | 4, 0 | passed, 0 violations in every surface |
The cap adds elements, no node: the raw arrays equal the pre-merge ones (section 2), so the T5f/T15 difference comes from the 19/34 cap
elements and the web-aware inset (node positions), not from remeshing.

## 4. Frozen snapshot and runs
Snapshot `$SCRATCH/tmp/l5_t15/snap` = `git archive HEAD src` (the tracked `src/_aeroelast/__init__.py` shim kept, as in the T5f snapshot, with
the release `_aeroelast.cpython-312-x86_64-linux-gnu.so` beside it, copied from `$SCRATCH/tmp/l5_t5f/snap` = `l5_t5e/snap_fix`, the K_G
revolution-mean fix 589508f9; crates/ differs from 589508f9 only by 2 unit tests, 1d4eb69d). COMMIT file:
`HEAD 0c8ffe34 src (git archive HEAD src; branch feat/windio2-support, includes merge 5bf56275 ... d36c8713 + write_vtu switch 0a762bca); .so copied from .../l5_t5f/snap (= l5_t5e/snap_fix, K_G revolution-mean fix 589508f9 ...); no uncommitted diff`.
Same .so and same write_vtu switch as T5f: the only change against T5f is the mesh merge.

Script: `scripts/slurm/l5_t15_run.sbatch` (NEW, untracked) = `l5_t5f_run.sbatch` with only the `cd` (main tree; templates tools/l5tw_t5_cases and
aeroenv.sh are byte-identical to ../fem-shell-t5f), `#SBATCH --output` (logs/l5_twoway/t15/), the TMPDIR job dir and the OUT default changed.
`l5_t5f_run.sbatch` is untouched (the running T4b 11774926 uses it from the worktree). A separate file keeps the tree clean for the suite.
```
SNAP=$SCRATCH/tmp/l5_t15/snap
sbatch --partition=sequana_cpu_bigmem --time=06:00:00 --job-name=l5t15_n{20,30} --output=logs/l5_twoway/t15/t15-%x-%j.out \
  --export=ALL,SNAP=$SNAP,TAG=n{20,30},N={20,30},WF=false,MAXT=60,OUT=t15,CONE=true scripts/slurm/l5_t15_run.sbatch     # --ntasks 8 from the header
scripts/check_sbatch.sh full --record          # sequana_cpu, 240 min, 4 tasks, log logs/check/full-slurm-<id>.log
```
| job | what | partition | limit | id |
|---|---|---|---|---|
| coned N20 two-way, 60 s, write_vtu false, precurve true | | sequana_cpu_bigmem | 06:00:00 | 11775044 |
| coned N30 two-way | | sequana_cpu_bigmem | 06:00:00 | 11775045 |
| full suite --record at 0c8ffe34 (git snapshot logs/check/git-snapshot-20261206T204041) | | sequana_cpu | 04:00:00 | 11775047 |
Run dirs: `$SCRATCH/l5_twoway/t15/n20-11775044/`, `n30-11775045/`. Partition choice at submission: running jobs of the user sequana_cpu 1, bigmem 0.
The suite tests the LIVE main tree when it starts: do not edit src/ or tests/ until it ends (revision stamp 0c8ffe34, clean tracked tree).

## 5. What remains (parent, after the jobs finish)
1. Check each run: 6000 windows, `grep "aeroelast from" <run>/fluid.log` must point at the snapshot, mesh line has tip_cap, no divergence.
2. Cross-application on the new means: `scripts/slurm/l5_t5f_cross.sbatch` (as for 11774869).
3. Report: `tools/l5tw_t5f_report.py` on the t15 dirs.
4. Old-vs-new delta per T5f quantity (integral means, flex-rigid deltas, tip flap/edge, twist 0.6/0.8/0.95 R, N20-N30 band) vs `logs/l5_twoway/t5f`;
   whatever moves is the effect of cap + web-aware inset only (same .so, same loads code, raw mesh identical).
5. Suite: compare against known-red-full.txt (b1468da0 at a4263fb9); `--record` rewrites the registries (review the diff, commit).
6. The coned rigid twin was not rerun (login node, as in T5f) unless the report needs it.

## 6. N20 results and old-vs-new delta (parent task, 2026-12-07; N30 pending: 11775738, the N20-N30 band is left for it)

**Step 1, run `n20-11775044`**: 6000 windows (precice-Solid-iterations.log last row 6000); `aeroelast from` (sbatch .out line 8) = `$SCRATCH/tmp/l5_t15/snap/src/aeroelast/__init__.py`;
mesh line `GmshBladeMesh ... chord_divisions=20 span_aspect=1 min_band_elements=2 min_band_fraction=1 -> nodes=38485 elements=39667` (T5f: 39648; +19 = the tip cap; the line does not print
`tip_cap`, the element count shows it; coupling set 33091 nodes / 33138 elements vs 33119); no traceback/NaN/diverge in solid.log or fluid.log. Settling as T5f judged it (`stable_to`, drift last/previous
revolution): stable to 60 s, growth last/prev 5 s 1.0000, drift power/thrust/torque -0.000 %, max |U| last 5 s 14.339 m (T5f 14.389); K_G rebuilt at steps 1 (def_ratio 1.22e-05) and 560 (0.01002)
(T5f 1 and 557). Nodal means: snapshots 54/56/58/60 s, sampling error of the tip displacement <= 0.004 %. Report: `report.md`, `report.json`, `report.stdout` (this directory; rigid twin
`../t5f/rigid_cone_N20.json`, BEM-only and mesh independent, not re-run).

**Cross-application (step 2): NOT RUN, tool blocked.** `scripts/slurm/l5_t15_cross.sbatch` (copy of the T5f cross: paths and snapshot only; env `V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20`) was submitted as
11775743 (sequana_cpu_dev, 6 min 39 s; SLURM state COMPLETED but python exited with `RuntimeError: run mesh is not the coned shell mesh: max distance 7.01e-02`, tools/l5tw_t5f_cross.py:75).
Mesh configuration the job builds: the structure is `X5.build_shell(CONE)` = `v2_blade` raw mesh (`generate_mesh_gmsh`, N20, span_aspect 1, no tip cap, 38485 nodes, the pre-merge nodes); the
production participant is `_build_mesh(production_cfg)` = `GmshBladeMesh` N20 of the snapshot (tip cap, web-aware inset). The check compares the run's nodes (`n20_means.npz`, new inset) with the
raw shell: 5396 of 38485 nodes moved (14 %), max 7.0 cm, median 0, 99th percentile 3.4 cm, so the run loads cannot be scattered node-for-node onto the v2 shell (the T5f run and the shell
shared nodes exactly). The cross-application needs a tool change (outside this task's surfaces): either build the cross shell from the run mesh (GmshBladeMesh with inset) or map F to the raw shell
nodes by a conservative projection, which changes what the cross isolates (the structure would then differ from the L3/T5f shell). Decision for the parent; no cross verdict exists for T15.
Output left from the job: `t15-t15_cross-11775743.out`. The T5f cross rows stay the reference.

**Delta table, N20 coned two-way, T15 (merged mesh: tip cap + web-aware inset) minus T5f; same .so, same loads code, raw mesh identical:**

| quantity | T5f | T15 | delta | verdict T5f -> T15 |
|---|---|---|---|---|
| power MW | 15.3456 | 15.3516 | +0.039 % | PASS -> PASS (vs SONATA +0.23 -> +0.27 %; vs deck -0.04 -> +0.00 %) |
| torque MN m | 19.3835 | 19.3911 | +0.039 % | PASS -> PASS (+0.23 -> +0.26 %; deck -0.04 -> +0.00 %) |
| thrust MN | 2.2265 | 2.2281 | +0.07 % | PASS -> PASS (+1.93 -> +2.00 %; deck +1.86 -> +1.94 %) |
| flex-rigid P, Q (% of rigid) | -3.065 | -3.027 | +0.038 pp | RED -> RED (vs SONATA rel +12.4 / +12.8 -> +11.0 / +11.4 %; vs deck +24.1 / +24.6 -> +22.6 / +23.0 %) |
| flex-rigid thrust (% of rigid) | -10.546 | -10.480 | +0.066 pp | RED -> RED (vs SONATA rel -10.5 -> -11.0 %; vs deck -10.0 -> -10.6 %) |
| tip flap m, axis z 117 | 14.102 | 14.069 | -0.033 m (-0.23 %) | RED -> RED (-6.21 -> -6.43 %) |
| tip flap m, tip node | 14.016 | 13.974 | -0.042 m (-0.30 %) | RED -> RED vs SONATA (-6.78 -> -7.06); PASS -> PASS vs deck (-3.89 -> -4.17) |
| tip edge m, axis / node | 1.422 / 1.426 | 1.424 / 1.428 | +0.002 m | RED -> RED (axis -9.21 -> -9.13 %; node -8.97 -> -8.82) |
| twist 0.6 R, production / rigid-slab deg | -0.382 / -0.426 | -0.383 / -0.428 | -0.001 / -0.002 | RED -> RED (-57.93 -> -57.82 %) |
| twist 0.8 R, production / rigid-slab deg | -2.169 / -2.391 | -2.117 / -2.382 | +0.052 / +0.009 | production RED -> RED (-9.94 -> -12.11 %); rigid-slab PASS -> PASS (-0.71 -> -1.11 %) |
| twist 0.95 R, production / rigid-slab deg | -4.303 / -5.403 | -4.331 / -5.418 | -0.028 / -0.015 | RED -> RED (+17.19 -> +17.95 %; slab +47.14 -> +47.55 %) |

Verdict changes: **none**: every PASS and RED of the T5f N20 table is unchanged and no number crosses the S5 5 % line. Moves against the S6 band: integral means 0.04-0.07 % (< 1 %), flex-rigid
0.04-0.07 pp (< 0.2 pp), tip flap 0.23-0.30 %, edge 0.1-0.2 %. The one quantity that moves visibly is the production twist at 0.8 R (+0.052 deg, 2.4 %), which T5f already found not converged between
N20 and N30 (0.134 deg, 6.6 %); the cap/inset effect lies inside that band. Effect of tip cap + web-aware inset: tip about 0.2-0.3 % softer in flap, +0.04 % in torque/power; the T5f conclusions
(integral means PASS; flex-rigid, tip flap/edge, twist RED) stand on the merged mesh. N20-N30 band of T15: when 11775738 lands.

## 7. Cross-application on the run mesh (T15 worker, 2026-12-07; supersedes the "NOT RUN" paragraph of section 6)

**Tool change** (`tools/l5tw_t5f_cross.py`, additive): new option `--run-case-solid <case/solid.yaml>` -> `build_shell_from_run_case`, which rebuilds the shell the way `FSIRunner` does:
`gmsh_blade_from_config(params)` on the run's `mesh.generator.params`, `generate(renumber=None)`, composite properties `build_rust_properties(generator.numad_mesh_data)`, `cone_mesh` by
`bem.precone` -4 about (0, 0, -3.97) (refuses unless `bem.cone_structure` true, precone = -4, hub 3.97), the YAML's `mesh.renumber` (rcm), fibre span direction coned as `build_shell`.
Without the option the branch `X5.build_shell(CONE)` is the same code as in the T5f run (diff is only additions; `shell_mesh` / `guard_max_distance_m` keys are written to the json only with the option).
The guard (`dist.max() > 1e-6` or non-unique match) is unchanged.

**Mesh configuration actually built** (job log line): `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0)`
-> nodes=38485 elements=39667 (raw 39648 + 19 tip-cap; tip_cap and the web-aware inset are the class defaults, the same the N20 run built). The T5f cross shell was the v2 raw mesh (39648 elements, old inset).
Production participant (loads projector): `_build_mesh(production_cfg)` of the same snapshot, coupling 33091 nodes, weights skin_arc. Convergence evidence for this mesh: section 6 / T5f N20-N30 band.

**Run**: `sbatch --partition=sequana_cpu --job-name=t15_cross scripts/slurm/l5_t15_cross.sbatch` -> job **11776621**, COMPLETED, 8 min 43 s (python 502 s), snapshot `$SCRATCH/tmp/l5_t15/snap`, means `n20_means.npz` of run n20-11775044
(OpenFAST of T5d). Log `t15-t15_cross-11776621.out`, result `cross_n20.json`. **Guard passed: max distance run mesh vs coned shell 1.42e-14 m, 38485 unique nodes of 38485** (failed job 11775743: 7.01e-02).

**Load control**: resultant ours (rotor frame) [97122, 734712, 87922] N (T5f [97085, 734157, 87861]); AD [98354, 723191, 86268] N (identical); |AD - ours| / |ours| 6.30 % (T5f 6.37 %); applied root flap moment ours 54.05 MN m (T5f 54.01), AD 52.96 (52.96).

**Table, coned N20, converged mean strip loads of each run applied one-way (frames and reads as L32: axis flap / edge at z 117, rigid-slab twist deg at r/R; BeamDyn SONATA with the root coned 4 deg; "nl" = full load, "lin" = 0.01 load scaled back)**

| quantity (our loads) | T5f shell | T15 shell | delta | T5f BD lin / nl | T15 BD lin / nl | T5f shell vs lin / nl | T15 shell vs lin / nl |
|---|---|---|---|---|---|---|---|
| tip flap m | 14.094 | 14.061 | -0.033 (-0.23 %) | 15.221 / 14.891 | 15.191 / 14.864 | -7.41 / -5.35 % | -7.44 / -5.40 % |
| tip edge m | -1.4246 | -1.4259 | -0.001 | -1.4911 / -1.5290 | -1.4916 / -1.5289 | -4.46 / -6.83 % | -4.41 / -6.74 % |
| twist 0.6 R deg | -0.4253 | -0.4275 | -0.002 | -0.6538 / -0.8975 | -0.6515 / -0.8957 | -34.95 / -52.61 % | -34.39 / -52.27 % |
| twist 0.8 R deg | -2.3495 | -2.3374 | +0.012 | -2.0100 / -2.4138 | -2.0070 / -2.4125 | +16.89 / -2.66 % | +16.46 / -3.11 % |
| twist 0.95 R deg | -5.0123 | -5.0138 | -0.001 | -3.3352 / -3.7959 | -3.3266 / -3.7887 | +50.29 / +32.05 % | +50.72 / +32.33 % |
| production twist 0.6 / 0.8 / 0.95 deg | -0.392 / -2.237 / -4.417 | -0.393 / -2.181 / -4.436 | -0.001 / +0.056 / -0.019 | | | | |
| W = 1/2 sum f.u (J) | 1 945 302 | 1 943 737 | -1565 (-0.08 %) | | | | |

Vs OpenFAST (BeamDyn nl under AeroDyn loads; OpenFAST means: tip flap 15.035, edge -1.567, twist -0.909 / -2.409 / -3.672): shell(our loads) flap -6.26 -> -6.48 %, edge -9.06 -> -8.98 %, twist 0.6 R -53.19 -> -52.95 %,
0.8 R -2.45 -> -2.95 %, 0.95 R +36.52 -> +36.56 % (T5f -> T15). AeroDyn loads on the shell: flap 13.774 -> 13.767 m, edge -1.4006 -> -1.4007, twist 0.6/0.8/0.95 R -0.442/-2.380/-5.090 -> -0.444/-2.363/-5.086 deg.
BeamDyn (it does not see the shell mesh) moves only through the loads: flap -0.026 m, twist <= 0.007 deg (our loads, nl).

**Reading**: the cross-application on the merged mesh reproduces the T5f one: every shell-vs-BeamDyn percentage moves by <= 0.6 pp (largest: twist 0.6 R vs lin +0.56 pp, 0.8 R vs nl -0.45 pp),
no PASS/RED changes; the T5f attribution (flap -5.4 % vs BD nl, twist 0.6 R -52 % mostly BeamDyn nonlinearity + linear structure, 0.95 R +32 % shell) stands. The 0.8 R twist
moves most (+0.012 slab, +0.056 production), inside the T5f N20-N30 band (0.134 deg). Unverified: only N20 (the tool refuses other chord divisions; N30 cross not run).

## 8. T15d: is K_eff of the production rotor stepper indefinite on the N30 pilot meshes? (worker, 2026-12-08; diagnosis only, no src change; time-domain results of L40 added 2026-12-08, B/C/D eigenvalue jobs closed)

**Tools** (`logs/l5_twoway/t15/diag/`): `diag_keff.py` (builds what `FSIRunner` steps 1-5 + `_assemble_system_matrices(omega)` build: K, consistent M, K_G from the static centrifugal prestress on the free DOFs at X0, Rayleigh etas;
K_SP rebuilt as `rotor_physics::build_ksp_vals`; A = K + K_G + K_SP on free DOFs, symmetric to 1e-16; MUMPS LDL^T inertia of A and of A - sigma M, bisection of every negative eigenvalue, SLEPc shift-invert eigenpairs, location of each
negative mode), `summarize.py`, `probe_mass.py`, `diag_newmark.py` (homogeneous Newmark iteration with the stepper's own D, C, G_cor), sbatch wrappers `run_diag.sbatch`, `run_newmark.sbatch`, `run_probe.sbatch`.
Per-config result files `keff_<A,B,E>.json` (+ `keff_T.json`, an N8 smoke test: 0 negative eigenvalues); first-pass logs of a version that could not locate the eigenvalues are in `diag/old/`. Case dirs `$SCRATCH/tmp/l5_t15/diag/<tag>/case/solid.yaml` = copy of the pilot's `case/solid.yaml`.

**Configurations** (snapshots of the pilots; same .so):
| tag | pilot | snapshot / how produced | nodes / elements |
|---|---|---|---|
| A | wt_base 11776746 | `snap_wt` (HEAD 5e442dce + tip_cap key + cap excluded from the BEM ring topology), N30, `tip_cap=True` (34 cap elements) | 83953 / 85721 |
| B | wt_nocap 11776747 | `snap_wt`, yaml `tip_cap: false` | 83953 / 85687 |
| C | wt_oldinset 11776748 | `snap_wt_oldinset` = `snap_wt` with `gmsh_blade.inset()` replaced by its 979d3748 body (web-only nodes NOT moved with the skin; nothing else changed; scratch, not src), `tip_cap=True` | 83953 / 85721 |
| D | wt_allpre 11776749 | `snap_wt_oldinset`, `tip_cap: false` | 83953 / 85687 |
| E | control | `snap_wt`, chord_divisions 20, cap on (= the mesh of run n20-11775044; 19 cap elements) | 38485 / 39667 |

describe(): `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=<20|30> span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=<True|False>`; coned -4 deg about (0,0,-3.97), rcm, RootNodes clamped, omega 0.791681 rad/s; 503142 (N30) / 230526 (N20) free DOFs.

**Result 1: A = K + K_G + K_SP is indefinite in EVERY configuration, the stable ones included** (the consistent M is positive definite everywhere: 0 negative pivots).
| config | negative eigenvalues of A x = lambda M x | where | pilot (150 steps) |
|---|---|---|---|
| A (N30 cap + web-aware) | 3: -4.775e5, -3.771e4, -4.840e3 | all on web FREE-END nodes: web1 5639 [51.7 % of sum phi^2] + 5642 [45 %]; web1 cluster 5642/5644/5711/5713; web0 5619, 5614; 99.9 % rotation, z 112.15-112.23; cap-ring weight 0.000 | UNSTABLE, 5.2 1/s |
| B (N30 no cap + web-aware) | 2: -4.581e5, -2.735e4 | web1 free end, same nodes (5639 rank 0 in mode 0) | UNSTABLE, 8.3 1/s, max-disp node 5639 at step 150 |
| C (N30 cap + old inset) | 2: -2.484e5, -3.091e3 (job 11776905, keff_C.json) | web1 free end, node 5639 (52.3 % of sum phi^2) and 5642; z 112.15-112.23, rotation 99.9 %, web free-end share 0.99 / 0.63, cap 0 | UNSTABLE at once |
| D (N30 no cap + old inset) | 1: -2.339e5 (job 11776904, keff_D.json) | web1 free end, node 5639 (52.4 %), z 112.219-112.227, rotation 99.96 %, web free-end share 0.99, cap 0 | STABLE |
| E (N20 cap + web-aware) | 1: -1.205e5 | web1 free end nodes 2928/2932 (z 112.22), 99.9 % rotation | STABLE (60 s, run 11775044) |
Reading: node 5639 of the pilots IS the web1 free-end node (z 112.227 in the blade frame = 111.70 coned). Every negative mode is the free end of a web (the nl-rotating-blade L4 point mode, now also at N30); the cap is in none of them. Per unit mass, K / K_G of the modes: 2.42e5 / -3.62e5 (E), 3.32e5 / -8.10e5 (A m0),
4.82e5 / -5.20e5 (A m1), 1.10e5 / -1.15e5 (A m2): centrifugal K_G cancels the bending-rotation stiffness of the thin web-end cells (K_SP about -1: irrelevant). The count separates the pilots only loosely: stable D, E have 1, unstable A, B (C unverified) have 2-3.
Mesh cause (numbers): the last web row is 0.480 mm thick at N20 (2 x 12 um biax + 0.456 mm foam; 4 last-row elements/web, area 8.1e-3 m2, edge aspect 1.3-1.5, 4 web elements < 1 mm) and 0.320 mm at N30 (2 x 7.9 um + 0.304 mm; 4-5 elements/web, area 4.2e-3 .. 5.4e-3 m2, aspect 1.0-1.3, 32 (web1) / 36 (web0) elements < 1 mm), because the yaml tapers the web foam to zero at eta 0.9592 (z 112.226) and the mesher keeps every row with positive thickness. Web-only end nodes at z 112.2336 (web1) / 112.2385 (web0).

**Result 2 (SUPERSEDED by Result 3 below: the operator-level rate with the stepper's own D, C, G_cor does reproduce the pilot, 5.11 vs about 5.2 /s): sqrt(-lambda) does not reproduce the pilots, and the stepper's K_eff is not A + a0 M.** sqrt(-lambda) = 70-690 1/s against the observed 5.2 1/s (A) and 8.3 1/s (B) (fits of Max Vel: x1.67 per 10 steps from step 21, x2.3 per 10 from step 31; D about 0). A Newmark SDOF with stiffness-proportional damping gives 5.5 1/s (A m2) and 7.2 1/s (B m1), but also 63 1/s for the stable N20 control E, so that agreement is not evidence.
The stepper does not use the consistent M (read in the source, not yet proven by the time loop): `crates/aeroelast-py/src/fsi.rs:644-653` builds `m_diag` with `(0..).zip(mv_red.iter())`, i.e. `m_diag[i] = |i-th entry of the reduced consistent-M COO|` (i < n_free), not the row sum, and passes that diagonal to `NewmarkStepper::new` as M (`mv_expanded`); `dynamic_newmark.rs:802-822` sets C = eta_k (K + K_G + K_SP) + eta_m M,
so K_eff = (1 + a1 eta_k)(K + K_G + K_SP) + (a0 + a1 eta_m) D. `probe_mass.py` on the N8 blade (job 11776912, `diag/probe-t15d_probe-11776912.out`): M has 3.73e6 nonzeros, 3.67e6 off-diagonal; true translational mass 65 982 kg vs 17.5 kg summed from the Rust-style m_diag; median m_diag 0 (true row sum 4.1e-2), rotational DOFs median 0 (true 5.2e-4).
The pilots' step 1 (3.27 m and 654 m/s in one 0.01 s window) is that of a nearly massless structure. If it holds, which web-end DOFs carry a positive diagonal mass depends on the rcm DOF index, not on physics, and the stable/unstable split of D, E vs A, B, C is decided by that plus the number of web-end modes. Only the time-domain test below can confirm it.

**Result 3 (L40, jobs 11776916 E, 11776933 A, 11776934 D; `diag_newmark.py`, `newmark_{E,A,D}.json`; homogeneous Newmark, 150 steps, dt 0.01, rng(1) 1e-6 m start, no BEM, the stepper's own A = K + K_G + K_SP, D, C = eta_k A + eta_m D, G_cor; metric: growth rate of max|v| over the last third; "control" = the true row-sum lumped mass instead of the stepper's m_diag):**
| config | mesh (describe: GmshBladeMesh chord-scaled, span_aspect 1, min_band 2/1, skin_reference mid, h_range [0.05, 0.25]) | nodes / elements | production m_diag | control true mass | negative eigenvalues of K_eff sym, production / control |
|---|---|---|---|---|---|
| E | N20, tip_cap True, web-aware inset | 38485 / 39667 | stable, -0.370 /s (max abs u 7.2e-11 at node 10774) | UNSTABLE +71.6 /s (stopped step 59, node 2928 = web free end) | 1 / 1 |
| A | N30, tip_cap True, web-aware inset | 83953 / 85721 | UNSTABLE +5.11 /s (max abs u 3.2e-4 at node 5614, web free end; pilot 11776746 about 5.2 /s) | UNSTABLE (stopped step 25, 2.7e12 m at node 5642) | 3 / 2 |
| D | N30, tip_cap False, pre-merge inset | 83953 / 85687 | stable, -0.378 /s | UNSTABLE +40.5 /s (stopped step 108, node 5639) | 1 / 1 |
Translational mass the stepper sees (sum of m_diag over translational DOFs) vs the true one: E 18.8 kg vs 66 717 kg, A 37.4 vs 66 862, D 37.7 vs 66 862 (median entry 0; zero entries 122 393 / 266 786 / 267 025). Reading: the stepper's `m_diag` (fsi.rs:648-653, first n_free values of the reduced M COO by position) is about 0.05 % of the true mass; D and E are stable only under it; with the true mass every configuration diverges because K + K_G + K_SP is indefinite at the web free ends. Not measured here: B and C in the time domain. The variant study of section 9 starts from this.

**Fix options (not implemented):** (1) cut the cause in the mesher: stop the web at a minimum laminate thickness or hold the last full laminate (nl-rotating-blade L4: lambda_cr rot 0.0037 -> 0.0239 row dropped, 0.0267 laminate held); (2) in `fsi.rs` build `m_diag` as the row sum of |M| per row (as `m_lumped_full` does 25 lines below) and re-measure, since web-end modes would then be massive and could destabilise D and E; (1) must come first or together; (3) stabilise the bending/drilling rotations of free web ends.

## 9. T15v: web free-end variants (worker, 2026-12-08; diagnosis only: no src / crates / tests change, the variants are applied to the mesher's raw arrays inside the scripts; spec odd/tasks/l5-two-way.md T15 / S5 S6, L39 e, L40)

**Question** (user, L40 follow-up): in N20 and N30, with the true mass, does a thickness floor or a truncation of the web before the foam taper to zero remove the negative eigenvalue of K + K_G + K_SP and stabilise the stepper? Decision of the fix is the user's, with these numbers.

**Mesh configuration actually built** (job logs, `describe()` + counts; snapshot `snap_wt` = HEAD 5e442dce src + the tip_cap key + cap excluded from the BEM ring topology, same .so as section 8; case yaml of configurations E and A of section 8, coned -4 deg about (0, 0, -3.97), `renumber: rcm`, RootNodes clamped, omega 0.791681 rad/s):
`GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=<20|30> span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True`, h_range [0.05, 0.25], web-aware inset (class default), quality gate on (a violation would have raised; none did).
E (N20): 38485 nodes / 39667 elements (39648 raw + 19 cap), 230526 free DOFs. A (N30): 83953 / 85721 (85687 + 34 cap), 503142 free DOFs. V0 reproduces section 8 to the digit (mass 66716.587 / 66861.995 kg; inertia 1 / 3; lowest -1.2048e5 / -4.7749e5; Newmark production +/- as L40: E -0.370, A +5.11; true mass E +71.6 stopped at step 59, A unstable at step 25).
The gmsh arrays (`GmshBladeMesh._arrays()`, 2-5 min) are cached once per N in `$SCRATCH/tmp/l5_t15/diag/t15v/arrays_{E,A}.npz` (`prep_arrays.py`, jobs 11777161 / 11777168); each variant job patches `GmshBladeMesh._arrays` to load them and apply the variant BEFORE `add_tip_cap`, `inset` and the quality gate, which run unchanged. Rayleigh etas are given (the baseline values of each N, `--eta-k/--eta-m`), the production auto routine is skipped (it only enters the Newmark damping; < 0.1 % apart between meshes).

**What the yaml layup is over the last web stations** (`web_layup_{E,A}.json`, yaml `structure.layers` web0/web1 x skinLE, filler, skinTE; per element in the mesh): three plies, glass_biax / medium_density_foam / glass_biax. The foam is constant 20 mm from eta 0.653 to 0.9388 and the biax faces fall linearly 0.5918 -> 0.5558 -> 0.5198 mm (eta 0.898 / 0.9184 / 0.9388); between eta 0.9388 (z about 109.84 m) and 0.9592 (z 112.226 m) ALL THREE plies go linearly to zero (the foam too, not only the faces): laminate 21.04 mm -> 0 over 2.39 m. Elements carry the thickness at their own eta (3 247 distinct layups in web0 at N20). Last web row: 0.480 mm at N20 (2 x 0.0119 biax + 0.456 foam; 4 elements, z 112.10-112.24), 0.320 mm at N30 (2 x 0.0079 + 0.304; 4-6 elements). The mesher keeps every row with positive thickness. The inboard web start (z 9.5-9.7, 1.13 mm at N20, 24 elements per web under 1 mm at N30) is NOT touched by any variant and carries no negative mode in V0.

**Variants** (`diag_variant.py`; each changes only the web elements of the outboard taper = foam thinner than the constant 20 mm run and above the last constant-foam element, z 109.857 / 109.854 for web0 / web1; 96 per web at N20, 216 / 167 at N30):
| id | what | reading |
|---|---|---|
| V0 | unchanged arrays | baseline |
| V1a | both biax face plies held at the thickness of the last constant-foam element (0.5207 mm N20, 0.5203 N30; yaml 0.5198 at eta 0.9388), foam keeps tapering to zero | physical reading: face plies are laminate and do not taper, the foam does. This is an assumption, the yaml tapers all three plies. Last row 1.498 mm (N20) / 1.345 (N30); 192 / 383 elements changed |
| V1b | total thickness floor 1 mm, foam ply raised (faces untouched) | round value close to V1a's face-ply total (1.04 mm); 8 / 20 elements changed |
| V1c | total thickness floor 2 mm, foam ply raised | round value; 16 / 30 elements changed |
| V2a | web elements of the taper thinner than 2 mm removed (with the nodes only they used) | truncation at z 112.026 / 112.023 (N20) and 112.027 / 112.023 (N30) = last kept row 2.35 mm (N20) / 2.14-2.18 mm (N30); 16 elements, 12 nodes (N20), 30 elements, 24 nodes (N30) removed |
| V2b | all web elements inside the foam taper removed (web ends where the taper starts) | truncation at z 109.857 / 109.854; web end laminate 21.04 mm; 192 elements, 144 nodes (N20), 383 elements, 310 nodes (N30) removed |
V3 is the attribution on V0 (below).

**Metrics**: negative eigenvalues of A x = lambda M x, A = K + K_G + K_SP on the free DOFs, consistent M (MUMPS LDL^T inertia; SLEPc shift-invert eigenpairs near log-spaced negative targets, count checked against the inertia); lowest eigenvalue = the most negative one, or the lowest positive when none is negative; homogeneous Newmark as `diag_newmark.py` (150 steps, dt 0.01, rng(1) 1e-6 m start; same A, C, G_cor; growth rate of max|v| over the last third of the steps done; "stable" = rate < 0 and no overflow, the L40 criterion); (a) true row-sum lumped mass, (b) the stepper's defective m_diag; a stable (a) is rerun for 1000 steps (growth over the last third of the 1000). Frequencies: eigenpairs of A x = lambda M x nearest 0 (24), true consistent mass; first flap = lowest mode whose flap-direction (rotation axis) share of the translational energy exceeds the edge-direction one with section-rotation fraction < 0.5; first edge = the converse; first torsion = lowest mode with section-rotation (rigid rotation about the span in 0.5 m bins) fraction >= 0.5 (index among the positive modes in brackets; the offline check `classify_modes.py` on the E V0 eigenvectors gives modes #5 3.5077 Hz and #6 3.6712 Hz both without sign change of theta(z), #5 is the first). Frequencies are the pairing by classification, not by MAC.

**Table** (`summarize_variants.py`; growth in 1/s; "st" = steps done; delta = relative change against V0 of the same N, %):
| cfg | var | nodes / elements | neg. count (K+K_G+K_SP) | lowest eigenvalue (omega^2) | growth true mass /s | growth production m_diag /s | mass kg (dmass %) | f flap Hz (d%) | f edge Hz (d%) | f torsion Hz (d%) |
|---|---|---|---|---|---|---|---|---|---|---|
| E | V0 | 38485 / 39667 | 1 | -1.2048e+05 | +71.6 (UNSTABLE, 59 st) | -0.37 (stable, 150 st) | 66716.587 (+0.000) | 0.5419 [#0] (+0.000) | 0.6899 [#1] (+0.000) | 3.5077 [#5] (+0.000) |
| E | V1a | 38485 / 39667 | 0 | 11.588 | -0.571 (stable, 150 st); 1000 st: -0.123 (stable) | -0.37 (stable, 150 st) | 66718.184 (+0.002) | 0.5418 [#0] (-0.027) | 0.6898 [#1] (-0.027) | 3.5063 [#5] (-0.041) |
| E | V1b | 38485 / 39667 | 0 | 11.595 | -0.571 (stable, 150 st); 1000 st: -0.123 (stable) | -0.37 (stable, 150 st) | 66716.591 (+0.000) | 0.5419 [#0] (-0.000) | 0.6899 [#1] (-0.000) | 3.5077 [#5] (-0.000) |
| E | V1c | 38485 / 39667 | 0 | 11.595 | -0.571 (stable, 150 st); 1000 st: -0.123 (stable) | -0.37 (stable, 150 st) | 66716.606 (+0.000) | 0.5419 [#0] (-0.000) | 0.6899 [#1] (-0.000) | 3.5077 [#5] (-0.000) |
| E | V2a | 38473 / 39651 | 0 | 11.595 | -0.457 (stable, 150 st); 1000 st: -0.106 (stable) | -0.59 (stable, 150 st) | 66716.558 (-0.000) | 0.5419 [#0] (+0.000) | 0.6900 [#1] (+0.000) | 3.5074 [#5] (-0.007) |
| E | V2b | 38341 / 39475 | 2 | -438.76 | +22.2 (UNSTABLE, 150 st) | +19.1 (UNSTABLE, 150 st) | 66712.818 (-0.006) | 0.5422 [#0] (+0.055) | 0.6904 [#1] (+0.059) | 3.5033 [#7] (-0.125) |
| A | V0 | 83953 / 85721 | 3 | -4.7749e+05 | +170 (UNSTABLE, 25 st) | +5.11 (UNSTABLE, 150 st) | 66861.995 (+0.000) | 0.5420 [#0] (+0.000) | 0.6898 [#1] (+0.000) | 3.3965 [#5] (+0.000) |
| A | V1a | 83953 / 85721 | 0 | 11.59 | -0.529 (stable, 150 st); 1000 st: -0.124 (stable) | -0.386 (stable, 150 st) | 66863.590 (+0.002) | 0.5418 [#0] (-0.027) | 0.6897 [#1] (-0.027) | 3.3949 [#5] (-0.047) |
| A | V1b | 83953 / 85721 | 0 | 11.597 | -0.529 (stable, 150 st); 1000 st: -0.124 (stable) | -0.386 (stable, 150 st) | 66862.000 (+0.000) | 0.5420 [#0] (-0.000) | 0.6898 [#1] (-0.000) | 3.3965 [#5] (+0.000) |
| A | V1c | 83953 / 85721 | 0 | 11.597 | -0.529 (stable, 150 st); 1000 st: -0.124 (stable) | -0.386 (stable, 150 st) | 66862.014 (+0.000) | 0.5420 [#0] (-0.000) | 0.6898 [#1] (-0.000) | 3.3965 [#5] (-0.000) |
| A | V2a | 83929 / 85691 | 0 | 11.597 | -0.284 (stable, 150 st); 1000 st: -0.099 (stable) | -0.591 (stable, 150 st) | 66861.967 (-0.000) | 0.5420 [#0] (+0.000) | 0.6898 [#1] (+0.000) | 3.3962 [#5] (-0.009) |
| A | V2b | 83643 / 85338 | 4 | -1033.7 | +34.8 (UNSTABLE, 123 st) | +45.4 (UNSTABLE, 99 st) | 66858.241 (-0.006) | 0.5423 [#0] (+0.056) | 0.6902 [#1] (+0.059) | 3.2149 [#5] (-5.346) |

**Negative modes** (location by the eigenvector; "web" = web-only nodes): V0 E: -1.2048e5, node 2928 (web1 free end, z 112.227, 53 %), rotation 99.92 %, web free-end share 0.989, skin 0, cap 0. V0 A: -4.775e5 (node 5639, web1 free end, 52 %), -3.771e4 (node 5642, web1 end cluster, 26 %), -4.840e3 (node 5619, web0 end, 47 %); rotation 99.92-99.96 %, z 112.15-112.23. V2b E: -438.8 and -383.1, V2b A: -1033.7, -962.7, -270.2, -191.1: all on SKIN nodes (share 1.000) at z 108.8-113.8 (top nodes 3623 / 3301 at E, z 110.7 / 111.4; 6304 / 6236 / 5596 / 5600 at A), rotation 97.5-98 %: truncating at the taper start leaves the skin panels outboard of the web without support and they go negative; no web or cap node carries any of them.

**V3 attribution on the baseline mesh** (operator terms, `variant_{E_V0,A_V0_v3}.json`, `v3` key): 
| operator | E (N20) negatives / lowest | A (N30) negatives / lowest |
|---|---|---|
| K | 0 / +10.600 | 0 / +10.602 |
| K + K_G | 1 / -1.2048e5 | 3 / -4.7749e5 (-3.771e4, -4.839e3) |
| K + K_SP | 0 / +10.567 | 0 / +10.569 |
| K + K_G + K_SP | 1 / -1.2048e5 | 3 / -4.7749e5 (-3.771e4, -4.840e3) |
The negatives of K + K_G are the same as those of the full operator to 3e-5 relative; K_SP changes nothing; K alone and K + K_SP are positive definite. Per unit mass of the three A modes at N30: K +3.32e5 / +4.82e5 / +1.10e5, K_G -8.10e5 / -5.20e5 / -1.15e5, K_SP about -1 (E: K +2.42e5, K_G -3.62e5, section 8): the centrifugal geometric stiffness exceeds the elastic stiffness of the free-end rotation of the thin web cells. Measured: which term. Inferred (not tested): that the sign of K_G there comes from the membrane stress state of the end cells (the static centrifugal solve), not from the thickness itself.

**Reading** (measured unless marked):
1. V1a, V1b, V1c, V2a remove the negative eigenvalue at BOTH N20 and N30 (inertia 0 negative; lowest positive eigenvalue 11.59 = first flap) and are stable under the TRUE mass at 150 and at 1000 steps (growth -0.57 / -0.12 /s N20, -0.53 / -0.12 N30; V2a -0.46 / -0.11 and -0.28 / -0.10) and under the production m_diag (-0.37 to -0.59 /s). The baseline instability under the true mass (+71.6 N20, unstable N30) is gone.
2. V2b (cut at the taper start) does NOT: 2 / 4 negative eigenvalues (skin, above), unstable with both masses (+22.2 / +19.1 N20, +34.8 / +45.4 N30). Null result for "truncate before the taper".
3. Price on the blade: mass change <= +0.0024 % (V1a, 1.6 kg) and -0.0063 % (V2b); first flap / edge / torsion frequency change <= 0.047 % for V1a-V1c and V2a (largest: V1a torsion -0.041 % N20, -0.047 % N30), nothing above the 0.1 % flag. Flag (V2b only, a failed variant): torsion -0.125 % (E, pairing index #7 against #5) and -5.35 % (A, #5 = a lower mode, extra skin-panel modes below the torsion), flap/edge +0.055 / +0.059 %.
4. Which variant: V1b/V1c (8-30 element floor), V1a, V2a all pass the same criteria at both N; they differ in what they model: V1b/V1c add foam to <= 30 end elements (mass +0.004 / +0.02 kg at most), V1a changes 192 / 383 elements and +1.6 kg, V2a deletes the last 8-18 elements per web and leaves a free web edge at 2.2-2.3 mm. Not discriminated by this test: all four give the same pass; the choice is the user's (web-end representation, nl-rotating-blade S3).
5. Inferred, not measured: the cure is the thickness at the free end (or its absence), not a particular value: 1 mm, 2 mm and a removal at 2 mm all work, and removal at 21 mm fails because it exposes the skin panels. The minimal tested floor is 1 mm (V1b); lower floors were not run (0.48 mm baseline at N20 is negative, so the threshold lies between 0.48 and 1 mm at N20 and between 0.32 and 1 mm at N30; not bracketed).

**Not run**: B and C in this study (the user asked for E and A); floors below 1 mm and the bracketing of the threshold; a Newmark with the mass defect fixed together with a variant on the two-way (BEM) path; any static/rated-twist anchor with a variant (the structural price was checked by mass and three frequencies only, not by a deflection or the S-4 anchors); several random seeds; MAC-based mode pairing; the K_eff inertia (symmetric part) of the variants. Nothing here changes a T15 verdict: the T5f/T15 means do not depend on the mass or on this mode (section 8 / L40).

**Scripts and jobs** (`logs/l5_twoway/t15/diag/`): `prep_arrays.py` + `run_prep.sbatch` (E 11777161, A 11777168, dev); `diag_variant.py` + `run_variant.sbatch` (`--partition=sequana_cpu --ntasks=4`, `--export=ALL,TAG=<E|A>,VAR=<V0|V1a|V1b|V1c|V2a|V2b>[,V3=1|only|modes]`; outputs `variant_<TAG>_<VAR>[_v3|_modes].json`); `summarize_variants.py`; `classify_modes.py`. Jobs, all COMPLETED: E V0 (+V3) 11777169 (18 min), E V1a 11777175, V1b 11777176, V2b 11777177, V1c 11777193, V2a 11777212 (dev, 7 min), E modes-only 11777208 (dev; `variant_E_V0_modes.json`, eigenvectors in `$SCRATCH/tmp/l5_t15/diag/t15v/modes_E_V0_modes.npz`); A V0 11777182, A V3 11777185 (`variant_A_V0_v3.json`), A V1a 11777195, V1b 11777196, V1c 11777197, V2a 11777198, V2b 11777199 (10-25 min each). Cancelled before running: 11777183 and 11777184 (output name / workdir collision of the V3 job, resubmitted as 11777185), 11777201 and 11777194 (moved to the dev partition). Scratch outside the repo: `$SCRATCH/tmp/l5_t15/diag/t15v/` (arrays, work_*, modes npz), `$SCRATCH/tmp/l5_t15/diag/job-<id>/`.


## 10. T16: `web_min_thickness`, threshold sweep and production-path confirmation (worker, 2026-12-08; spec odd/tasks/l5-two-way.md T16, S5 S6; L41, L42)

**What was done.** (1) The floor swept below 1 mm at N20 and N30 with the T15v tools; (2) the floor implemented as an opt-in mesher option (default OFF); (3) both meshes rebuilt through the configuration path of the L5 run (case yaml -> `FSIRunner._setup_mesh` -> `gmsh_blade_from_config` -> `GmshBladeMesh`, no script override) with the option at 1 mm and with it off; (4) default mesh compared with the base commit by digest. Nothing in `crates/`, `odd/`, the known-red files or any band was touched.

**Mesh configurations actually built** (job logs, `describe()`). E = N20: `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True`, h_range [0.05, 0.25], 38485 nodes / 39667 elements; A = N30 (same line, chord_divisions=30), 83953 / 85721. Case yaml = the T15 diagnostic case (`$SCRATCH/tmp/l5_t15/diag/<E|A>/case/solid.yaml`: coned -4 deg about (0, 0, -3.97), `renumber: rcm`, RootNodes clamped, omega 0.791681 rad/s, Rayleigh etas given as in section 9). Item 1 (sweep) uses the section 9 method: the script variants patch the cached gmsh arrays (`arrays_{E,A}.npz`, snapshot `snap_wt`, HEAD 5e442dce src + tip_cap key), so the sweep values and the L41 V0/V1b/V1c values come from one pipeline; item 3 uses the production path on the frozen working-tree snapshot `$SCRATCH/tmp/t16/snap_prod2` (HEAD 015a05ee + this change, the same `.so`, md5 30e32c59).

### 10.1 Threshold sweep (diagnosis; `diag_variant.py` variants V1d..V1j = "total thickness floor X mm, foam ply raised", the rule of V1b/V1c)
Homogeneous Newmark 150 steps (1000 when the 150-step run is stable), true row-sum mass and production `m_diag`; negative count and lowest eigenvalue of `A = K + K_G + K_SP`; "web elements changed" = elements below the floor in the outboard web taper (both webs).
| cfg | floor mm | web elements changed | neg. count | negative eigenvalues / lowest positive (omega^2) | growth true mass /s (150 st) | 1000 st | growth m_diag /s | mass kg (d%) | f flap / edge / torsion Hz (d% each) |
|---|---|---|---|---|---|---|---|---|---|
| E | 0 (yaml) | 0 | 1 | -1.205e+05 | +71.6 (UNSTABLE, 59 st) | - | -0.37 (stable) | 66716.587 (+0.0000) | 0.5419 (+0.000) / 0.6899 (+0.000) / 3.5077 (+0.000) |
| E | 0.5 | 8 | 1 | -1.03e+05 | +82.3 (UNSTABLE, 51 st) | - | -0.37 (stable) | 66716.587 (+0.0000) | 0.5419 (-0.000) / 0.6899 (-0.000) / 3.5077 (+0.000) |
| E | 0.6 | 8 | 1 | -2.669e+04 | +333 (UNSTABLE, 13 st) | - | -0.37 (stable) | 66716.588 (+0.0000) | 0.5419 (-0.000) / 0.6899 (-0.000) / 3.5077 (+0.000) |
| E | 0.65 | 8 | 0 | +11.595 | -0.571 (stable) | -0.123 (stable) | -0.137 (stable) | 66716.588 (+0.0000) | 0.5419 (-0.000) / 0.6899 (-0.000) / 3.5077 (-0.000) |
| E | 0.7 | 8 | 0 | +11.595 | -0.571 (stable) | -0.123 (stable) | -0.37 (stable) | 66716.589 (+0.0000) | 0.5419 (-0.000) / 0.6899 (-0.000) / 3.5077 (-0.000) |
| E | 0.75 | 8 | 0 | +11.595 | -0.571 (stable) | -0.123 (stable) | -0.37 (stable) | 66716.589 (+0.0000) | 0.5419 (-0.000) / 0.6899 (-0.000) / 3.5077 (-0.000) |
| E | 1 | 8 | 0 | +11.595 | -0.571 (stable) | -0.123 (stable) | -0.37 (stable) | 66716.591 (+0.0000) | 0.5419 (-0.000) / 0.6899 (-0.000) / 3.5077 (-0.000) |
| E | 2 | 16 | 0 | +11.595 | -0.571 (stable) | -0.123 (stable) | -0.37 (stable) | 66716.606 (+0.0000) | 0.5419 (-0.000) / 0.6899 (-0.000) / 3.5077 (-0.000) |
| A | 0 (yaml) | 0 | 3 | -4.775e+05, -3.771e+04, -4840 | +170 (UNSTABLE, 25 st) | - | +5.11 (UNSTABLE, 150 st) | 66861.995 (+0.0000) | 0.5420 (+0.000) / 0.6898 (+0.000) / 3.3965 (+0.000) |
| A | 0.5 | 10 | 1 | -1.737e+05 | +48.4 (UNSTABLE, 92 st) | - | -0.309 (stable) | 66861.997 (+0.0000) | 0.5420 (-0.000) / 0.6898 (-0.000) / 3.3965 (+0.000) |
| A | 0.6 | 10 | 1 | -8.152e+04 | +85.6 (UNSTABLE, 50 st) | - | +0.0442 (UNSTABLE, 150 st) | 66861.997 (+0.0000) | 0.5420 (-0.000) / 0.6898 (-0.000) / 3.3965 (+0.000) |
| A | 0.75 | 10 | 1 | -1.838e+04 | +261 (UNSTABLE, 16 st) | - | +3.32 (UNSTABLE, 150 st) | 66861.998 (+0.0000) | 0.5420 (-0.000) / 0.6898 (-0.000) / 3.3965 (+0.000) |
| A | 0.85 | 10 | 0 | +11.597 | -0.529 (stable) | -0.124 (stable) | -0.386 (stable) | 66861.999 (+0.0000) | 0.5420 (-0.000) / 0.6898 (-0.000) / 3.3965 (+0.000) |
| A | 0.9 | 10 | 0 | +11.597 | -0.529 (stable) | -0.124 (stable) | -0.386 (stable) | 66861.999 (+0.0000) | 0.5420 (-0.000) / 0.6898 (-0.000) / 3.3965 (+0.000) |
| A | 1 | 20 | 0 | +11.597 | -0.529 (stable) | -0.124 (stable) | -0.386 (stable) | 66862.000 (+0.0000) | 0.5420 (-0.000) / 0.6898 (-0.000) / 3.3965 (+0.000) |
| A | 2 | 30 | 0 | +11.597 | -0.529 (stable) | -0.124 (stable) | -0.386 (stable) | 66862.014 (+0.0000) | 0.5420 (-0.000) / 0.6898 (-0.000) / 3.3965 (-0.000) |

(`t16_sweep_table.py`, `t16_sweep_table.md`; 0.5-0.75 mm E/A, 0.9 A, 0.65/0.7 E, 0.85 A: jobs below; V0, 1, 2 mm = L41.)

**Reading** (measured unless marked).
1. Threshold bracket: **N20 (E): between 0.60 and 0.65 mm; N30 (A): between 0.75 and 0.85 mm.** Below it the count is 1 and the true-mass Newmark diverges; above it the count is 0 (lowest eigenvalue 11.595 / 11.597 = the first flap, as L41) and the true-mass run is stable at 150 and 1000 steps. At N30 the 0.5 / 0.6 / 0.75 mm runs still have 1 negative eigenvalue (-1.74e5, -8.15e4, -1.84e4), at N20 0.5 / 0.6 have 1 (-1.03e5, -2.67e4): the negative eigenvalue shrinks monotonically with the floor and crosses zero at about 0.63 (E) and 0.79 mm (A) by linear interpolation of those values (inferred, not a measurement).
2. **The threshold depends on the element size**: it is higher at N30 (element about 1.5 times smaller) than at N20, by a factor 1.15-1.4 (bracket ends: 0.75/0.65 to 0.85/0.60). A fixed floor is therefore not mesh-robust in principle; it is valid inside the range tested. The floors that cover both N20 and N30 with a margin are >= 0.9 mm (0.9 passes N30; N20 passes from 0.65). 1 mm (V1b) passes both: margin 1.18x over the N30 bracket upper bound (0.85) and 1.5x over N20's (0.65); 2 mm (V1c) 2.4x / 3.1x. Nothing is measured for N > 30 (outside the rule of S6, N15-N30) or N < 20; the bracket must be repeated if the mesh leaves that range.
3. Which rows change: at N20 every floor 0.5-1 mm changes the same 8 elements (the last web row, 0.480 mm, 4 per web); at N30 0.5-0.9 changes the last row (0.320 mm, 10 elements) and 1 mm also the second row (0.94-0.955 mm, 10 more: 20); 2 mm 16 (N20) and 30 (N30).
4. The production `m_diag` growth does NOT discriminate (L40 point): A at 0.5 mm has 1 negative eigenvalue and the true-mass run is unstable (+48.4 /s) while the `m_diag` run is stable (-0.309 /s); A at 0.6 / 0.75 mm are marginal / unstable under `m_diag` (+0.044, +3.32 /s). Only the true mass (and the count) separates.
5. Price on the blade, all swept floors: mass <= +0.0000 % (+0.019 kg at 2 mm), first flap / edge / torsion within 0.001 % of V0 (shown as 0.000 at 3 decimals), nothing near the 0.1 % flag. Not measured: any deflection or S-4 anchor under a floor (as L41), B and C, several seeds.

### 10.2 What the floor does on the plies (`src/aeroelast/core/mesh/gmsh_blade.py`)
- `floor_web_thickness(arrays, min_thickness)` (`:174`): per web, the elements whose total ply thickness is below the floor and whose centre (mean chart `eta` of the nodes) lies outboard of the web's thickest element (`:221-222`) get the deficit `floor - total` added to the **core ply** (`:237-238`), nothing else. Core = the thickest ply of the web's thickest element: `medium_density_foam`, 20 of 21 mm, ply 1 of `glass_biax / foam / glass_biax` on the official IEA-15 blade. The two biax face plies keep the thickness the windIO layup gives them at that station (this is not variant V1a, which held the faces and was an assumption; it is V1b/V1c). The stack must be symmetric in materials with the core at the centre (`:225-229`, `ValueError` naming the web and the stack otherwise) so the shell mid-plane does not move and `offsets` (0 on the webs) stay valid. Elements at or above the floor, the thin inboard start of the web (inboard of its thickest element: 24 elements per web under 1 mm at N30, not touched; they carried no negative mode in V0), the skin and the tip cap are not touched. Node coordinates, connectivity, `params`, `areas`, `normals` and `offsets` are not touched (the mid-surface `inset` depends only on skin offsets, areas and normals).
- Consequences, reported in `result["web_floor"]` and stored by `GmshBladeMesh.generate` in `self.web_floor` (N20 / N30 at 1 mm, `prod_{E,A}_0.001.json`): 8 / 20 web elements raised, **+4.85 g / +4.53 g** of foam (report, OML areas; +4.75 / +4.43 g in the assembled lumped mass); the thinnest element goes 0.480 -> 1.000 mm (N20) and 0.320 -> 1.000 mm (N30): membrane stiffness sum(E1 t) 3.22e5 -> 3.89e5 N/m (+20.9 %) and 2.15e5 -> 3.03e5 N/m (+40.9 %), bending stiffness 1.54e-2 -> 7.43e-2 N m (x4.8) and 4.57e-3 -> 5.34e-2 N m (x11.7) (indicator: E1 of each ply about the stack mid-plane, not the shell ABD). The floor stiffens the end cells, which is the point of it and its price; the blade-level price is the mass and frequencies of 10.4.
- Stack-level choice: the faces are glass laminate that the windIO layup gives per station; the foam is the ply the yaml itself tapers to zero. Raising the core leaves every glass quantity as the layup states it and adds the lightest, softest ply (130 kg/m3, E 0.13 GPa). Raising the faces instead (V1a) changes 192 / 383 elements and +1.6 kg for the same result.
- Option plumbing: `GmshBladeMesh(web_min_thickness=None)` validated by `check_web_min_thickness` (`:148`; None, or a finite number > 0; bool, string, NaN, inf, 0 and negatives raise `ValueError("web_min_thickness must be finite and > 0 metres (None for no floor), got ...")`); `generate` applies it to the raw arrays before the tip cap and the inset (`:675`); `describe()` appends ` web_min_thickness=<value>` ONLY when set (the default line, which existing tests and logs carry, is unchanged: `tests/software/test_gmsh_blade_from_config.py` asserts it); `_GMSH_SIZING_KEYS` (`:587`) forwards the key from a YAML `generator.params` block of `type: GmshBladeMesh`; `GmshBladeMeshParams.web_min_thickness` (`config.py:334`). Usage in an L5 case: `web_min_thickness: 0.001` under `mesh.generator.params` in BOTH yamls (the BEM participant builds the same mesh; coordinates do not change, only the web layups). Documented in the module and class docstrings of `gmsh_blade.py`, where `tip_cap` and the inset are documented.

### 10.3 Tests (`tests/software/mesh/test_gmsh_web_floor.py`, 20 tests)
RED = `ImportError: cannot import name 'check_web_min_thickness'` on the base commit's src (`git archive HEAD src`, all rules at once: the API did not exist). GREEN = 20 passed on the final tree. One rule per test group: (a) `test_floor_raises_only_the_free_end_core_ply` (3 floors x aligned / staggered rows, hand-built two-web laminate: changed set == the thin outboard rows, faces unchanged, core carries the deficit, nothing else changes, report mass = rho x area x deficit) and `test_real_mesh_floor_changes_only_the_web_end_elements` (real N6 mesh: changed elements == web elements below the floor, geometry / connectivity / every set identical); (b) `test_option_off_is_bit_identical_to_the_pipeline_without_it` (real N6 mesh: `generate()` with the option off == raw arrays -> tip cap -> `mesh_from_arrays` without it: coordinates, connectivity, node and element sets, layup of every element, materials, section list); (c) `test_invalid_floor_is_rejected_everywhere` (8 bad values x `check_web_min_thickness`, `GmshBladeMesh`, `gmsh_blade_from_config`, `floor_web_thickness`). Further: idempotence, a floor above the thickest element, an unsupported stack, `describe()`, `None` = off.
A bug the production-path check found and the tests now pin: the first version defined the free end as "outboard of every element at or above the floor, by element `eta` edges", but the gmsh rows of a web are staggered by 1e-5 in `eta` at N30 (e.g. 0.957960 vs 0.957942), so the second thin row (0.94-0.955 mm) was missed: 10 elements changed instead of the 20 of the script variant V1b, and the result differed from V1b by 1e-7 relative (`prod_A_0.001_firstimpl.json`; the E result was identical, rows aligned there). The staggered-rows parametrisation fails on that version (`1 failed, 5 passed` against `snap_prod`) and passes on the fix (centres compared with the thickest element). The production runs below are those of the fixed code (`snap_prod2`).

### 10.4 Production path vs the L41 script variants (no script override; 1 mm; same measurements, same etas)
`l5_t16_prod.sbatch` adds `web_min_thickness: 0.001` to the generator block of the case yaml and runs `diag_variant.py --variant P` (the mesh is built by `GmshBladeMesh`, nothing patched). "prod off" = same path, key absent; V0 / V1b = L41 script variants. Relative differences are 0 to the printed digits in every row but the `describe()` text (which names the option):
### E
| quantity | prod off | L41 V0 | prod 1 mm | L41 V1b | prod off vs V0 (rel) | prod 1 mm vs V1b (rel) | price: 1 mm vs off, prod (%) |
|---|---|---|---|---|---|---|---|
| nodes/elements | 38485 / 39667 | 38485 / 39667 | 38485 / 39667 | 38485 / 39667 | same | same |  |
| mass kg | 66716.587 | 66716.587 | 66716.591 | 66716.591 | +0.00e+00 | +0.00e+00 | +0.0000 |
| negative eigenvalues | 1 | 1 | 0 | 0 | +0.00e+00 | same |  |
| lowest eig (omega^2) | -120481.78 | -120481.78 | 11.594686 | 11.594686 | +0.00e+00 | +0.00e+00 |  |
| growth true 150 /s | 71.559621 | 71.559621 | -0.57125512 | -0.57125512 | +0.00e+00 | +0.00e+00 |  |
| growth true 1000 /s | None | None | -0.12256873 | -0.12256873 | same | +0.00e+00 |  |
| growth m_diag /s | -0.3697024 | -0.3697024 | -0.36970245 | -0.36970245 | +0.00e+00 | +0.00e+00 |  |
| f flap Hz | 0.54193846 | 0.54193846 | 0.54193803 | 0.54193803 | +0.00e+00 | +0.00e+00 | -0.0001 |
| f edge Hz | 0.68994836 | 0.68994836 | 0.6899478 | 0.6899478 | +0.00e+00 | +0.00e+00 | -0.0001 |
| f torsion Hz | 3.507685 | 3.507685 | 3.5076848 | 3.5076848 | +0.00e+00 | +0.00e+00 | -0.0000 |
| web elements changed | 0 | 0 | 8 | 8 | same | +0.00e+00 |  |
| describe | skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True | skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True | skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001 | skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True | same | DIFF |  |

### A
| quantity | prod off | L41 V0 | prod 1 mm | L41 V1b | prod off vs V0 (rel) | prod 1 mm vs V1b (rel) | price: 1 mm vs off, prod (%) |
|---|---|---|---|---|---|---|---|
| nodes/elements | 83953 / 85721 | 83953 / 85721 | 83953 / 85721 | 83953 / 85721 | same | same |  |
| mass kg | 66861.995 | 66861.995 | 66862 | 66862 | +0.00e+00 | +0.00e+00 | +0.0000 |
| negative eigenvalues | 3 | 3 | 0 | 0 | +0.00e+00 | same |  |
| lowest eig (omega^2) | -477492.84 | -477492.84 | 11.596568 | 11.596568 | +0.00e+00 | +0.00e+00 |  |
| growth true 150 /s | 170.01397 | 170.01397 | -0.52864444 | -0.52864444 | +0.00e+00 | +0.00e+00 |  |
| growth true 1000 /s | None | None | -0.12387035 | -0.12387035 | same | +0.00e+00 |  |
| growth m_diag /s | 5.1114001 | 5.1114001 | -0.38615805 | -0.38615805 | +0.00e+00 | +0.00e+00 |  |
| f flap Hz | 0.54198241 | 0.54198241 | 0.54198201 | 0.54198201 | +0.00e+00 | +0.00e+00 | -0.0001 |
| f edge Hz | 0.68984083 | 0.68984083 | 0.68984031 | 0.68984031 | +0.00e+00 | +0.00e+00 | -0.0001 |
| f torsion Hz | 3.3965447 | 3.3965447 | 3.3965492 | 3.3965492 | +0.00e+00 | +0.00e+00 | +0.0001 |
| web elements changed | 0 | 0 | 20 | 20 | same | +0.00e+00 |  |
| describe | skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True | skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True | skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001 | skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True | same | DIFF |  |

Reading: the production path reproduces V0 (option off) and V1b (1 mm) to the last digit at N20 and N30: 8 / 20 elements raised, negative count 1 -> 0 (E) and 3 -> 0 (A), true-mass growth +71.6 -> -0.571 /s and +170 -> -0.529 /s (150 steps), -0.123 / -0.124 /s at 1000 steps, `m_diag` runs -0.370 -> -0.370 and +5.11 -> -0.386 /s. Price against the option off on the production path: total mass +0.0047 kg (E) / +0.0044 kg (A) (+7e-8 relative), first flap -0.00008 % / -0.00007 %, first edge -0.00008 % / -0.00008 %, first torsion -0.00001 % / +0.00013 %: nothing above the 0.1 % flag. First flap / edge / torsion as L41: 0.54194 / 0.68995 / 3.5077 Hz (E), 0.54198 / 0.68984 / 3.3965 Hz (A).

### 10.5 The default mesh does not move
Option off, base commit vs the changed tree, GmshBladeMesh at production settings (skin mid, span_aspect 1, h_range [0.05, 0.25], tip cap, `renumber rcm`), sha256 of node coordinates, connectivity, element sets, node sets, layup of every element and materials (`t16_digest.py`, `l5_t16_digest.sbatch`): **identical at N20** (38485 / 39667, section count 33017; base 11777328, final 11777432; also identical for the first version, 11777332) and **identical at N30** (83953 / 85721, 75509 sections; base 11777426, final 11777418). Together with the (b) test this is the evidence; the base is `git archive HEAD src` of 015a05ee.

### 10.6 Recommendation (the value is the parent's / the user's decision; not set anywhere by default)
**1 mm** is the smallest tested round value that passes both configurations with a margin over the measured N30 bracket (upper bound 0.85 mm, so 1.18x) and it changes 8 / 20 elements, +4-5 g. If the user wants margin against a finer mesh than N30 (the threshold grew 1.15-1.4x from N20 to N30), 2 mm costs +0.019 kg and nothing else measured. A floor below 0.85 mm is not mesh-robust (0.75 fails at N30). Whether the option becomes the default for the L5 cases is the user's decision (L42); with it off the L5 runs remain unstable under the true mass (L40) and are only stable under the defective `m_diag`.

**Not run**: any blade deflection, rated-twist or S-4 anchor with a floor (price = mass and three frequencies only, as L41); N < 20, N > 30; B, C; several seeds; the floor in the two-way (BEM) loop and with the `m_diag` fix of `crates/` (ladder T1/T2); the floor on IEA-22 / IEA-34 (stack symmetry checked in code, not run); `BladeMesh` (`type: BladeMesh`) does not forward the key (see risks in the T16 handoff: `runner.py` `_BLADE_MESH_FORWARD_KEYS` is outside this task's surfaces; the L5 cases use `type: GmshBladeMesh`).

**Jobs** (all COMPLETED; sbatch wrappers `scripts/slurm/l5_t16_prod.sbatch`, `l5_t16_digest.sbatch`, `diag/run_variant.sbatch`): sweep E 0.5/0.6/0.75 mm 11777289 / 11777290 / 11777291, A 0.5/0.6/0.75 11777292 / 11777293 / 11777294, A 0.9 11777361, E 0.65 11777365, E 0.7 11777386, A 0.85 11777393; production path E 1 mm 11777407 (first version 11777362), A 1 mm 11777408 (first version 11777363), E off 11777391, A off 11777397; digests N20 base 11777328 / first 11777332 / final 11777432, N30 final 11777418 / base 11777426. Result files `diag/variant_{E,A}_V1{d,e,f,g,h,i,j}.json`, `diag/prod_{E,A}_{off,0.001}.json` (+ `_firstimpl`), logs `diag/variant-t16s_*`, `diag/prod-t16p_*`, `diag/digest-t16d_*`. Scratch outside the repo: `$SCRATCH/tmp/t16/` (snapshots base, snap_prod, snap_prod2, case dirs, job tmp), `$SCRATCH/tmp/l5_t15/diag/t15v/work_*`.
