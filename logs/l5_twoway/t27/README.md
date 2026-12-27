# L5 T27 (odd/tasks/l5-two-way.md T27): covers S5 S11

Job **11781411** (`l5t27_twscale0`), partition sequana_cpu (0 running jobs of the user on sequana_cpu and on bigmem at submission: tie, the reference partition), `--ntasks=8` (as 11780239), `--time=14:00:00`; submitted 2026-12-11, **not finished at hand-off** (the worker returned when the job was queued).
Run dir (written by the job): `$SCRATCH/l5_twoway/t27/n20_twscale0_kgu_false-11781411`; SLURM out `logs/l5_twoway/t27/t27-l5t27_twscale0-11781411.out`.
Frozen source: `SNAP=$SCRATCH/tmp/l5_t22/snap` = T22 snapshot (git archive 3d2c90af + the T20 `.so`, md5 204e5b01a937683ea9ba9fd379116fb7, present on disk, checked before submission), the same as reference 11780239 (`l5t24_60s_kgu_false`, COMPLETED 4:30:39). No source change, no rebuild, no maturin: test-first not applicable.
Mesh (AGENTS physics discipline 9): merged gmsh chord-scaled N20, tip_cap True, web_min_thickness 0.001, skin_reference mid; every number compared against another must come from this snapshot and configuration. Convergence evidence for N20 vs N30: T22 (L74) and this run's S6 comparison where applicable.

## Submit command (repo root, as run)
```
sbatch --partition=sequana_cpu --ntasks=8 --time=14:00:00 --job-name=l5t27_twscale0 --output=logs/l5_twoway/t27/t27-%x-%j.out --export=ALL,SNAP=$SCRATCH/tmp/l5_t22/snap,WF=false,MAXT=60,SV=true,KGU=false,CONVLIM=1e-6,TAG=n20_twscale0_kgu_false,N=20,CONE=true,TWSCALE=0,OUT=t27 scripts/slurm/l5_t24_tight.sbatch
```
Script: `scripts/slurm/l5_t24_tight.sbatch` (unchanged; the script of 11780239).
DRY generation (login node, same script and env, `DRY=true`): `logs/l5_twoway/t27/dry.log`, case dir `$SCRATCH/l5_twoway/t27/n20_twscale0_kgu_false-login245452/case` (a scratch leftover of this worker; the real job writes its own `n20_twscale0_kgu_false-11781411/case`). `readback.txt` is the raw read-back of that DRY case.

Read-back (values read from the generated `case/` files, not from the knobs; the reference column is the case of 11780239 read the same way):

| item | 11780239 (reference) | this run | source file |
|---|---|---|---|
| kg_use_deformed_coords | false | false | case/solid.yaml |
| preCICE relative-convergence-measure limit | 1e-6 (Displacement and Force) | 1e-6 (Displacement and Force) | case/precice-config.xml |
| bem.structural_velocity | key absent = default on; 6 Velocity lines in precice-config.xml | same (key absent, 6 Velocity lines; solid send_velocity key absent) | fluid.yaml, solid.yaml, precice-config.xml |
| bem.deformed_precurve / deformed_twist / deformed_radius | true / true / true | true / true / true | case/fluid.yaml |
| bem.twist_feedback_scale | absent (= 1.0) | 0 (`twist_feedback_scale: 0`) | case/fluid.yaml |
| fluid tilt / precone / cone_structure | -6.0 / -4.0 / true | -6.0 / -4.0 / true | case/fluid.yaml |
| solid.yaml bem block (precone, cone_structure, hub_radius) | -4.0, true, 3.97 | -4.0, true, 3.97 | case/solid.yaml |
| chord_divisions (fluid / solid) | 20 / 20 | 20 / 20 | case/*.yaml |
| web_min_thickness (fluid / solid) | 0.001 / 0.001 | 0.001 / 0.001 | case/*.yaml |
| wall_flow_realisation | false | false | case/fluid.yaml |
| end time (preCICE max-time) | 60 | 60 | case/precice-config.xml |
| source snapshot | /scratch/leahk/eduardo.donestevez/tmp/l5_t22/snap (.so md5 204e5b01) | same | job log line `snapshot=` (printed at start); DRY log shows `aeroelast from <snap>/src` |
| section weights | skin_arc (production) | same (no key changed) | - |

Differences from 11780239: bem.twist_feedback_scale 0 (the task; inserted after deformed_twist by the script, checked by grep). Nothing else (full `diff` against the reference read-back: only the path line and the rows named above differ; the generated-case diff vs template is in `dry.log`).
Not verifiable before the run starts: the job's own `case/` (generated at job start); `aeroelast from` line and `.so` md5 of the job log.

## Read recipe at finish (T23 report tools, `logs/l5_twoway/t23/README.md`; L81 quantities)
1. Health: COMPLETED 0:0, 6000 windows to 60.00 s; `logs/l5_twoway/t24/health.py` / `tight60_measure.py` style: non-finite cells in bem_report.csv / solid.log / fluid.log, coupling iterations per window (mean, max, windows at max-iterations 30), K_G rebuild lines in solid.log (key false: step 1 only), Max Disp / Tip Disp Mag and growth last 5 s / previous 5 s, drift last vs previous revolution.
2. `scripts/aeroenv.sh python -I tools/l5tw_t5f_core.py <run> logs/l5_twoway/t27/means.npz` (snapshots 54/56/58/60 s); cross-application with `scripts/slurm/l5_t23_cross.sbatch` pattern on the run's own case (`tools/l5tw_t5f_cross.py --run-case-solid`, sequana_cpu_dev).
3. `scripts/aeroenv.sh python -I tools/l5tw_t5f_report.py --out logs/l5_twoway/t27/report --run <tag>=<run> --means <tag>=logs/l5_twoway/t27/means.npz --rigid logs/l5_twoway/t23/rigid_cone_N20_t23.json --cross logs/l5_twoway/t27/cross.json` (S5 5 % verdicts, nothing widened).
4. L81 quantities: means (power, torque, thrust), flex-minus-rigid deltas (power, thrust) against the rigid twin, tip flap / edge, twist 0.6 / 0.8 / 0.95 R (production and rigid-slab) ; then the sensitivity = this run minus 11780239 (means %, flex-rigid deltas pp, tip flap/edge, twist) with `logs/l5_twoway/t24/tight60_compare.py` as the pattern; reference reads in `logs/l5_twoway/t24/tight60_false_*.json` and `tight60_false_means.npz`. Also compare the settled-state growth (T19: scale 0 decayed at 1e-4, -0.104 /s).

## Read on finish (worker, 2026-12-11; no source change, no test-first: nothing under src/ or tools/ touched)
Command (repo root; ONE job, ~8-9 min on sequana_cpu_dev, `--ntasks=8` only; refuses a run whose SLURM state is not COMPLETED 0:0):
```
logs/l5_twoway/t27/submit_read.sh            # = sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t27_read --export=ALL,RUN=$SCRATCH/l5_twoway/t27/n20_twscale0_kgu_false-11781411,OUTDIR=logs/l5_twoway/t27 logs/l5_twoway/t27/read.sbatch
```
Steps in order (`read.sbatch`, copy of `logs/l5_twoway/t24/tight60_read.sbatch` + the T24 health tools; tools unchanged): `core` (`tools/l5tw_t5f_core.py`, snapshots 54/56/58/60 s) -> `spread` (`t23/sampling_spread.py`) -> `health` (`t24/health.py`, `t18/analyze.py`, `t24/cost.py`, `health_early.py`) -> `cross` (`tools/l5tw_t5f_cross.py --run-case-solid`, the run's own case, ~8 min) -> `report` (`tools/l5tw_t5f_report.py` with the rigid twin of 11780239, `logs/l5_twoway/t23/rigid_cone_N20_t23.json`) -> `compare` (`compare.py`). The job stops with "step X FAILED" if a step's product is not written.
One step by hand: `sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t27_core --export=ALL,STEP=core,RUN=<run dir> logs/l5_twoway/t27/read.sbatch` (STEP = core | spread | health | cross | report | compare).
Expected outputs in `logs/l5_twoway/t27/`: `means.npz`, `spread.json`, `health.json`, `growth.{md,json}` (sigma of the tip flap, T19: scale 0 decayed at 1e-4, -0.104 /s), `cost.json`, `cross.json`, `report.{md,json}` (the T23 report of the run: S5 verdicts, flex-rigid deltas, tip flap / edge, twist production and rigid-slab, L29 chain), `sensitivity.{md,json}` (**run minus 11780239**: means in %, flex-rigid deltas in pp, tip flap / edge, twist in deg, health beside the reference; the difference of the means and of the deltas is the torque / power / thrust sensitivity of the elastic twist fed to the BEM), `read_t27_read-<job>.out` (health_early output: iterations per window, windows at the maximum 30, K_G rebuild lines, Max Disp / Tip Disp Mag, per-window difference to 11780239).
Reference reads used by `compare.py`: `logs/l5_twoway/t24/tight60_false_report.json` (11780239, L81); same rigid twin, so the delta difference is a flexible-run difference only.
Also on the table at finish: K_G rebuild lines (key false: step 1 only), iterations mean / windows at max 30, tip-flap growth sigma, drift last vs previous revolution (794 windows).

### Dry test (2026-12-11, products in `logs/l5_twoway/t27/dry/`, NOT results)
The whole chain was run on the finished reference run 11780239 itself (job 11781437, `OUTDIR=logs/l5_twoway/t27/dry`, 8 min 14 s, every step produced its file). The step products reproduce the L81 / tight60 values of 11780239 (means 15.3978 MW / 19.4495 MN m / 2.23615 MN, flex-rigid -2.7347 / -10.1575 %, tip flap axis 14.191 m, twist production 0.6/0.8/0.95 R -0.379 / -2.144 / -4.270 deg, sigma +0.0003 +- 0.0037 /s, rebuild step 1 only) and `sensitivity.md` reads 0.000 everywhere (run = reference), which is the plumbing check. One defect found and fixed in the dry: the first version's "product written" check used `-nt` and flagged the compare step as failed when the file was written in the same second; replaced by a `stat -c %Y >= start` test in all three `read.sbatch` (the T26 / T28 dry jobs after the fix ran clean; the T27 compare step was re-run alone with the fixed script: job 11781457, COMPLETED 0:0, `dry/sensitivity.md` rewritten).

### Early health at hand-off (2026-12-11 08:18, job 33 min in; runs are still going, read-only)
See the table in the worker reply (kept in `early_health.txt` next to this file).
