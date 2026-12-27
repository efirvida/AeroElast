# L5 T28 (odd/tasks/l5-two-way.md T28): covers S5 S6 S11

Job **11781412** (`l5t28_n30_kgu_false`), partition sequana_cpu (0 running jobs of the user on sequana_cpu and on bigmem at submission: tie, the reference partition), `--ntasks=8` (as 11780239), `--time=20:00:00`; submitted 2026-12-11, **not finished at hand-off** (the worker returned when the job was queued).
Run dir (written by the job): `$SCRATCH/l5_twoway/t28/n30_sv_tight60_kgu_false-11781412`; SLURM out `logs/l5_twoway/t28/t28-l5t28_n30_kgu_false-11781412.out`.
Frozen source: `SNAP=$SCRATCH/tmp/l5_t22/snap` = T22 snapshot (git archive 3d2c90af + the T20 `.so`, md5 204e5b01a937683ea9ba9fd379116fb7, present on disk, checked before submission), the same as reference 11780239 (`l5t24_60s_kgu_false`, COMPLETED 4:30:39). No source change, no rebuild, no maturin: test-first not applicable.
Mesh (AGENTS physics discipline 9): merged gmsh chord-scaled N30, tip_cap True, web_min_thickness 0.001, skin_reference mid; every number compared against another must come from this snapshot and configuration. Convergence evidence for N20 vs N30: T22 (L74) and this run's S6 comparison where applicable.

## Submit command (repo root, as run)
```
sbatch --partition=sequana_cpu --ntasks=8 --time=20:00:00 --job-name=l5t28_n30_kgu_false --output=logs/l5_twoway/t28/t28-%x-%j.out --export=ALL,SNAP=$SCRATCH/tmp/l5_t22/snap,WF=false,MAXT=60,SV=true,KGU=false,CONVLIM=1e-6,TAG=n30_sv_tight60_kgu_false,N=30,CONE=true,OUT=t28 scripts/slurm/l5_t24_tight.sbatch
```
Script: `scripts/slurm/l5_t24_tight.sbatch` (unchanged; the script of 11780239).
DRY generation (login node, same script and env, `DRY=true`): `logs/l5_twoway/t28/dry.log`, case dir `$SCRATCH/l5_twoway/t28/n30_sv_tight60_kgu_false-login245501/case` (a scratch leftover of this worker; the real job writes its own `n30_sv_tight60_kgu_false-11781412/case`). `readback.txt` is the raw read-back of that DRY case.

Read-back (values read from the generated `case/` files, not from the knobs; the reference column is the case of 11780239 read the same way):

| item | 11780239 (reference) | this run | source file |
|---|---|---|---|
| kg_use_deformed_coords | false | false | case/solid.yaml |
| preCICE relative-convergence-measure limit | 1e-6 (Displacement and Force) | 1e-6 (Displacement and Force) | case/precice-config.xml |
| bem.structural_velocity | key absent = default on; 6 Velocity lines in precice-config.xml | same (key absent, 6 Velocity lines; solid send_velocity key absent) | fluid.yaml, solid.yaml, precice-config.xml |
| bem.deformed_precurve / deformed_twist / deformed_radius | true / true / true | true / true / true | case/fluid.yaml |
| bem.twist_feedback_scale | absent (= 1.0) | absent (= 1.0) | case/fluid.yaml |
| fluid tilt / precone / cone_structure | -6.0 / -4.0 / true | -6.0 / -4.0 / true | case/fluid.yaml |
| solid.yaml bem block (precone, cone_structure, hub_radius) | -4.0, true, 3.97 | -4.0, true, 3.97 | case/solid.yaml |
| chord_divisions (fluid / solid) | 20 / 20 | **30 / 30** | case/*.yaml |
| web_min_thickness (fluid / solid) | 0.001 / 0.001 | 0.001 / 0.001 | case/*.yaml |
| wall_flow_realisation | false | false | case/fluid.yaml |
| end time (preCICE max-time) | 60 | 60 | case/precice-config.xml |
| source snapshot | /scratch/leahk/eduardo.donestevez/tmp/l5_t22/snap (.so md5 204e5b01) | same | job log line `snapshot=` (printed at start); DRY log shows `aeroelast from <snap>/src` |
| section weights | skin_arc (production) | same (no key changed) | - |

Differences from 11780239: chord_divisions 20 -> 30 (the task: N30 case of T22 11779446 with key false and 1e-6; 11779446 itself had key true and 1e-4). Nothing else (full `diff` against the reference read-back: only the path line and the rows named above differ; the generated-case diff vs template is in `dry.log`).
Not verifiable before the run starts: the job's own `case/` (generated at job start); `aeroelast from` line and `.so` md5 of the job log.

## Read recipe at finish (T23 report tools, `logs/l5_twoway/t23/README.md`; L81 quantities)
1. Health: COMPLETED 0:0, 6000 windows to 60.00 s; `logs/l5_twoway/t24/health.py` / `tight60_measure.py` style: non-finite cells in bem_report.csv / solid.log / fluid.log, coupling iterations per window (mean, max, windows at max-iterations 30), K_G rebuild lines in solid.log (key false: step 1 only), Max Disp / Tip Disp Mag and growth last 5 s / previous 5 s, drift last vs previous revolution.
2. `scripts/aeroenv.sh python -I tools/l5tw_t5f_core.py <run> logs/l5_twoway/t28/means.npz` (snapshots 54/56/58/60 s); cross-application with `scripts/slurm/l5_t23_cross.sbatch` pattern on the run's own case (`tools/l5tw_t5f_cross.py --run-case-solid`, sequana_cpu_dev).
3. `scripts/aeroenv.sh python -I tools/l5tw_t5f_report.py --out logs/l5_twoway/t28/report --run <tag>=<run> --means <tag>=logs/l5_twoway/t28/means.npz --rigid logs/l5_twoway/t22/rigid_cone_N30_t22.json --cross logs/l5_twoway/t28/cross.json` (S5 5 % verdicts, nothing widened).
4. L81 quantities: means (power, torque, thrust), flex-minus-rigid deltas (power, thrust) against the rigid twin, tip flap / edge, twist 0.6 / 0.8 / 0.95 R (production and rigid-slab) ; the S6 band N20 (11780239, tight60_false_*) vs N30 per quantity (|q(N20) - q(N30)| <= 1 %, deltas <= 0.2 pp), as in `logs/l5_twoway/t22/compare.py` / `post.sbatch` (`--run n20=$SCRATCH/l5_twoway/t24/n20_sv_tight60_kgu_false-11780239 --run n30=<this run>`, `--means n20=logs/l5_twoway/t24/tight60_false_means.npz`). Cross-application at N30 needs the L76-patched `tools/l5tw_t5f_cross.py --run-case-solid` (L77). Time-limit note: 20 h set from 5.7 h (N30, 1e-4) x the 1.25-1.9 cost of 1e-6.

## Read on finish (worker, 2026-12-11; no source change, no test-first: nothing under src/ or tools/ touched)
Command (repo root; two jobs, `--ntasks=8` only, the second after the first; each refuses a run whose SLURM state is not COMPLETED 0:0):
```
logs/l5_twoway/t28/submit_read.sh      # main on sequana_cpu_dev (~1.5 min) + chain on sequana_cpu --time=00:45:00 (afterok:main)
```
If `AssocMaxSubmitJobLimit` blocks the second submission (the account allows ~10 submitted jobs), submit them one at a time: `sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t28_main --export=ALL,RUN=<run dir>,OUTDIR=logs/l5_twoway/t28,STEP=main logs/l5_twoway/t28/read.sbatch`, then the same with `--partition=sequana_cpu --time=00:45:00 --job-name=t28_chain ... STEP=chain`.
`main` = `core` (`tools/l5tw_t5f_core.py` on the N30 run) -> `spread` (`t23/sampling_spread.py`) -> `health` (`t22/health.py n20=<11780239> n30=<run>`, `t18/analyze.py`, `t24/cost.py`, `health_early.py`) -> `report` (`tools/l5tw_t5f_report.py --run n20=11780239 --run n30=<run> --means n20=logs/l5_twoway/t24/tight60_false_means.npz --means n30=logs/l5_twoway/t28/means.npz --rigid logs/l5_twoway/t22/rigid_cone_N30_t22.json`, the t22/post.sbatch form) -> `compare` (`compare.py`). `chain` = `cross` (`tools/l5tw_t5f_cross.py --run-case-solid <run>/case/solid.yaml`, the L76 N30 path, 17:48 in T22 so it does not fit comfortably in the 19 min of the dev partition) -> `chain_report` (the N30 run alone under the tool's principal label n20 with the cross-application chain, as t22/post.sbatch does).
Expected outputs in `logs/l5_twoway/t28/`: `means.npz`, `spread.json`, `health.json`, `growth.{md,json}`, `cost.json`, `report.{md,json}` (N20 and N30 together: S5 verdicts of both, integral means and deltas, common reads, the tool's own mesh-band section), **`table.{md,json}` (the S6 band N20 vs N30 per quantity: |q(N20) - q(N30)| / |N30| against 1 %, deltas against 0.2 pp, with "NEAR THE LIMIT" within 20 % of the limit, the S5 verdicts at both meshes, health, rigid-twin check)**, `cross_n30.json`, `report_n30_chain.{md,json}` (the T23 report quantities of the N30 run with the L29 chain), `read_t28_{main,chain}-<job>.out`.
Rigid twin (checked from the files, `compare.py` prints it): `logs/l5_twoway/t22/rigid_cone_N30_t22.json` (merged N30 mesh, 70681 nodes, job 11779889) and `logs/l5_twoway/t23/rigid_cone_N20_t23.json` have identical thrust 2488961.9207933424 N, torque 19996329.613736656 N m, power 15830721.197745327 W and identical `r_m` / `twist_ref_deg` (difference 0.0): L74 is confirmed, either file gives the same deltas; the N30 file is used because it is the mesh-matched record. (The BEM-only rigid does not depend on the structure, K_G key or coupling limit.)
Comparison caveat that stays in any reading: one run per mesh; the key false / 1e-6 N20 run is the L81 reference 11780239 (its means: `tight60_false_means.npz`), so both sides share key, limit, snapshot and rigid twin and differ only by chord_divisions 20 -> 30.

### Dry test (2026-12-11, products in `logs/l5_twoway/t28/dry/`, NOT results)
No finished run of the T28 configuration exists, so the stand-in N30 run was 11779446 (T22: key true, relative limit 1e-4 - NOT the T28 configuration) against 11780239 as N20. `main` ran clean (job 11781448, 1 min 15 s, exit 0, every product written). `dry/table.md` is therefore a key / limit mismatched pair and must not be quoted; it shows the table form and the OUTSIDE / NEAR THE LIMIT flags working. `compare.py` was also run on the T22 `report.json` / `health.json` (N20 11778983 vs N30 11779446, both key true 1e-4) and reproduces the L74 numbers: power +0.043 %, flex-rigid +0.042 / +0.056 pp, tip flap +0.405 %, twist 0.6 R rigid-slab +1.549 %, 0.8 R production -6.517 %, rigid-slab 0.8 R +8.658 %. `chain` ran clean on the same stand-in (job 11781452, sequana_cpu, 16 min 41 s, exit 0: cross at N30 on the run's own case, guard 1.42e-14 m on 83953 shell nodes, then `report_n30_chain.{md,json}`); 16.5 min is too close to the 19 min dev limit, which is why `submit_read.sh` sends it to sequana_cpu with 45 min.

### Early health at hand-off (2026-12-11 08:21, run 23 min into stepping, read-only)
In `early_health.txt`. Pace watch (updated 08:35: 357 windows at 50 min, ~14 windows/min over the last 14 min, i.e. about 7 h for 6000 if it holds, far inside 20 h): 164 windows in ~23 min of stepping at the time of the health file (the start-up windows 43-45 hit 30 iterations as in T22's N30 window 43); 6000 windows in the 20 h limit needs more than 5 windows / min on average, T22's N30 (1e-4) took 5:43 in total.
