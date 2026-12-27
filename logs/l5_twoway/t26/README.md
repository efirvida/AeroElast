# L5 T26 (odd/tasks/l5-two-way.md T26): covers S5 S11 (S6 not covered: one mesh)

Job **11781410** (`l5t26_zhou00`), partition sequana_cpu (0 running jobs of the user on sequana_cpu and on bigmem at submission: tie, the reference partition), `--ntasks=8` (as 11780239), `--time=14:00:00`; submitted 2026-12-11, **not finished at hand-off** (the worker returned when the job was queued).
Run dir (written by the job): `$SCRATCH/l5_twoway/t26/n20_zhou00_kgu_false-11781410`; SLURM out `logs/l5_twoway/t26/t26-l5t26_zhou00-11781410.out`.
Frozen source: `SNAP=$SCRATCH/tmp/l5_t22/snap` = T22 snapshot (git archive 3d2c90af + the T20 `.so`, md5 204e5b01a937683ea9ba9fd379116fb7, present on disk, checked before submission), the same as reference 11780239 (`l5t24_60s_kgu_false`, COMPLETED 4:30:39). No source change, no rebuild, no maturin: test-first not applicable.
Mesh (AGENTS physics discipline 9): merged gmsh chord-scaled N20, tip_cap True, web_min_thickness 0.001, skin_reference mid; every number compared against another must come from this snapshot and configuration. Convergence evidence for N20 vs N30: T22 (L74) and this run's S6 comparison where applicable.

## Submit command (repo root, as run)
```
sbatch --partition=sequana_cpu --ntasks=8 --time=14:00:00 --job-name=l5t26_zhou00 --output=logs/l5_twoway/t26/t26-%x-%j.out --export=ALL,SNAP=$SCRATCH/tmp/l5_t22/snap,WF=false,MAXT=60,SV=true,KGU=false,CONVLIM=1e-6,TAG=n20_zhou00_kgu_false,N=20,CONE=false,ZHOU00=true,OUT=t26 scripts/slurm/l5_t26_run.sbatch
```
Script: `scripts/slurm/l5_t26_run.sbatch` (new: copy of l5_t24_tight.sbatch, the script of 11780239, plus the ZHOU00 block of l5_t20_run.sbatch; diff = 1 header comment, 1 usage line, 7-line block).
DRY generation (login node, same script and env, `DRY=true`): `logs/l5_twoway/t26/dry.log`, case dir `$SCRATCH/l5_twoway/t26/n20_zhou00_kgu_false-login245404/case` (a scratch leftover of this worker; the real job writes its own `n20_zhou00_kgu_false-11781410/case`). `readback.txt` is the raw read-back of that DRY case.

Read-back (values read from the generated `case/` files, not from the knobs; the reference column is the case of 11780239 read the same way):

| item | 11780239 (reference) | this run | source file |
|---|---|---|---|
| kg_use_deformed_coords | false | false | case/solid.yaml |
| preCICE relative-convergence-measure limit | 1e-6 (Displacement and Force) | 1e-6 (Displacement and Force) | case/precice-config.xml |
| bem.structural_velocity | key absent = default on; 6 Velocity lines in precice-config.xml | same (key absent, 6 Velocity lines; solid send_velocity key absent) | fluid.yaml, solid.yaml, precice-config.xml |
| bem.deformed_precurve / deformed_twist / deformed_radius | true / true / true | true / true / true | case/fluid.yaml |
| bem.twist_feedback_scale | absent (= 1.0) | absent (= 1.0) | case/fluid.yaml |
| fluid tilt / precone / cone_structure | -6.0 / -4.0 / true | 0.0 / 0.0 / no key (CONE=false, straight structure) | case/fluid.yaml |
| solid.yaml bem block (precone, cone_structure, hub_radius) | -4.0, true, 3.97 | no bem block (straight structure) | case/solid.yaml |
| chord_divisions (fluid / solid) | 20 / 20 | 20 / 20 | case/*.yaml |
| web_min_thickness (fluid / solid) | 0.001 / 0.001 | 0.001 / 0.001 | case/*.yaml |
| wall_flow_realisation | false | false | case/fluid.yaml |
| end time (preCICE max-time) | 60 | 60 | case/precice-config.xml |
| source snapshot | /scratch/leahk/eduardo.donestevez/tmp/l5_t22/snap (.so md5 204e5b01) | same | job log line `snapshot=` (printed at start); DRY log shows `aeroelast from <snap>/src` |
| section weights | skin_arc (production) | same (no key changed) | - |

Differences from 11780239: ZHOU00 (the task): fluid tilt -6.0 -> 0.0 and precone -4.0 -> 0.0, no cone_structure key in fluid.yaml, no bem block in solid.yaml (straight structure). Nothing else (full `diff` against the reference read-back: only the path line and the rows named above differ; the generated-case diff vs template is in `dry.log`).
Not verifiable before the run starts: the job's own `case/` (generated at job start); `aeroelast from` line and `.so` md5 of the job log.

## Read recipe at finish (T23 report tools, `logs/l5_twoway/t23/README.md`; L81 quantities)
1. Health: COMPLETED 0:0, 6000 windows to 60.00 s; `logs/l5_twoway/t24/health.py` / `tight60_measure.py` style: non-finite cells in bem_report.csv / solid.log / fluid.log, coupling iterations per window (mean, max, windows at max-iterations 30), K_G rebuild lines in solid.log (key false: step 1 only), Max Disp / Tip Disp Mag and growth last 5 s / previous 5 s, drift last vs previous revolution.
2. `scripts/aeroenv.sh python -I tools/l5tw_t5f_core.py <run> logs/l5_twoway/t26/means.npz` (snapshots 54/56/58/60 s); cross-application with `scripts/slurm/l5_t23_cross.sbatch` pattern on the run's own case (`tools/l5tw_t5f_cross.py --run-case-solid`, sequana_cpu_dev).
3. `scripts/aeroenv.sh python -I tools/l5tw_t5f_report.py --out logs/l5_twoway/t26/report --run <tag>=<run> --means <tag>=logs/l5_twoway/t26/means.npz --rigid logs/l5_twoway/zhou/rigid_zhou00_N20.json --cross logs/l5_twoway/t26/cross.json` (S5 5 % verdicts, nothing widened).
4. L81 quantities: means (power, torque, thrust), flex-minus-rigid deltas (power, thrust) against the rigid twin, tip flap / edge, twist 0.6 / 0.8 / 0.95 R (production and rigid-slab) vs the rigid twin 11780192 (same-mesh config: see below) and Zhou et al. 2025 Table 6 (tests/validation/blade/test_blade_rated_twist.py:71-85: rigid 2.53 MN / 16.11 MW, flexible 2.20 MN / 14.76 MW, deltas -13.04 % thrust / -8.38 % power, tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg); the OpenFAST SONATA deck rows of the report tool do NOT apply to tilt 0 / precone 0 (label the run Zhou, never mix with deck runs, L76). For T26 the report tool needs the Zhou reference values, not the deck; compute the deltas by hand from bem_report.csv vs the rigid JSON.

## Rigid twin check (11780192, `logs/l5_twoway/zhou/rigid_zhou00_N20.json`)
The JSON records yaml `$SCRATCH/l5_twoway/zhou/rigid_case_N20/case/fluid.yaml` (read): nodes 33091 / elements 33138 (merged gmsh N20 coupling mesh, same count as 11780239), section_weights_mode skin_arc; that yaml has chord_divisions 20, web_min_thickness 0.001, tilt 0.0, precone 0.0, deformed_precurve true, no cone_structure (ZHOU00 DRY case on the T22 snapshot, L78). This run has the same mesh params (chord_divisions 20, web 0.001), tilt/precone 0/0 and the same snapshot: **the twin was built with the same mesh and configuration**. Rigid: thrust 2.5445 MN, torque 20.7099 MN m, power 16.3957 MW (BEM-only, independent of K_G and of the coupling limit).

## Read on finish (worker, 2026-12-11; no source change, no test-first: nothing under src/ or tools/ touched)
Command (repo root; ONE job, ~1-2 min on sequana_cpu_dev, `--ntasks=8` only; refuses a run whose SLURM state is not COMPLETED 0:0):
```
logs/l5_twoway/t26/submit_read.sh            # = sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t26_read --export=ALL,RUN=$SCRATCH/l5_twoway/t26/n20_zhou00_kgu_false-11781410,OUTDIR=logs/l5_twoway/t26 logs/l5_twoway/t26/read.sbatch
```
Steps (`read.sbatch`; tools unchanged except the new `zhou_read.py`): `core` (`tools/l5tw_t5f_core.py`) -> `health` (`t24/health.py`, `t18/analyze.py`, `t24/cost.py`, `health_early.py`) -> `report` (`tools/l5tw_t5f_report.py --cone-deg 0 --rigid logs/l5_twoway/zhou/rigid_zhou00_N20.json`, no `--cross`) -> `zhou` (`zhou_read.py`: new, because no existing tool holds Zhou's Table 4 / 6 as references, reads the tip torsion or runs the snapshot-spread at cone 0; `t23/sampling_spread.py` hardcodes cone -4). One step by hand: `--export=ALL,STEP=core|health|report|zhou,RUN=<run dir>`.
No cross-application: `tools/l5tw_t5f_cross.py` stops for a run without the `bem` cone block of solid.yaml (the Zhou structure is straight), so there is no L29 chain for T26; that is a stated gap, not a missing run.
Expected outputs in `logs/l5_twoway/t26/`: `means.npz`, `health.json`, `growth.{md,json}`, `cost.json`, `report.{md,json}` (the tool's means, flex-minus-rigid delta vs the Zhou rigid twin, common reads, health; **its OpenFAST / deck columns are for tilt -6 / precone -4 and are not references for this run**), `zhou.{md,json}` (the Zhou comparison below), `read_t26_read-<job>.out`.

### What `zhou.md` compares (Zhou et al. 2025, Energy 336:138488; values read from `tests/validation/blade/test_blade_rated_twist.py`, asserted equal to the report tool's copy)
| quantity | Zhou | source line | our read | sign / frame / station |
|---|---|---|---|---|
| rigid thrust / power | 2.53 MN / 16.11 MW | test_blade_rated_twist.py:76-77 (Table 6, rigid, fixed condition) | rigid twin 11780192 (BEM-only) | no mapping issue; L78: +0.57 % / +1.77 % |
| flexible thrust / power | 2.20 MN / 14.76 MW | :79-80 (Table 6) | per-window csv, last whole revolution | direct |
| flex-minus-rigid | -13.04 % thrust, -8.38 % power ((flex-rigid)/rigid) | derived from :76-80 | (our flexible mean - twin 11780192) / twin | same definition; our twin is ours, Zhou's rigid is his (the delta is read against each code's own rigid) |
| tip flap | 13.86 m | :82 (Table 4, comment :81) | axis read z 117 (BD frame flap = mesh Y) and csv tip node Y | Zhou: positive downstream (odd/tasks/composite-bend-twist-verdict.md:688); mesh Y = downwind: same sign |
| tip edge | -1.22 m | :83 | axis read z 117 in the BD frame (= -mesh X) and csv node with X sign flipped | Zhou: positive toward the TE, so -1.22 = toward the LE; mesh +X = LE (test file :14-15), BD edge = -X: same sign. **The csv column "Tip Disp X" has the OPPOSITE sign (+1.44 in 11780239)**: never compare it raw |
| tip torsion | -3.60 deg | :84 | (a) outermost BEM strip (r 120.97) elastic twist, production skin-weight read; (b) rigid-slab fit extrapolated to z 117; (c) last slab z ~116.25 | sign: Zhou "toward feather, reduces the angle of attack" = nose-down = negative on our frame (odd/tasks/rated-twist-sign-convention.md, test file :14-19), our mesh-sense rotation is negative the same way; **station and read are not unique: three candidate reads are printed, none declared Zhou's** |

### Open points (cannot be mapped from the repository; say so in any verdict)
1. Zhou's torsion station and estimator (GEBT tip node rotation, presumably) vs our strip / slab reads; the rigid-slab rotation profile can vary slab to slab near the tip (its last four slabs are printed in `zhou.md`; the dry showed a visible jump, on a coned run read in the wrong frame, so not a number to quote), so the torsion read is only as sharp as that tail.
2. Zhou's GEBT root-frame definition (whether the 15.6 deg built-in root twist is inside the frame in which flap / edge are resolved): not stated in the repository; ours is the straight root frame with the built twist (flap = Y, edge = -X).
3. Zhou's configuration: tilt / precone 0 / 0, "fixed condition", rated 10.59 m/s, 7.56 rpm, pitch 0 are the repository's reading (L61, L76); the paper was not re-read for this task. Zhou aerodynamics is LL-FVW, ours BEM; his structure a GEBT beam, ours the shell from the windIO v2 yaml; gravity is off in our solid (solid.yaml header) and whether Zhou's Table 4 means include it is not stated.
4. One run on one mesh (N20): no mesh band for T26 (S6 not covered); convergence of tip flap / edge at N20 is T22 / T28 for the coned case, not shown for this configuration.
5. The T26 run has no flexible reference twin of its own (flexible Zhou-configuration vs a K_G true run does not exist); health is read against nothing but the run's own steadiness and the coned reference's behaviour (iterations, rebuild lines).

### Dry test (2026-12-11, products in `logs/l5_twoway/t26/dry/`, NOT results)
Whole chain run on the finished run 11780239 (job 11781446, 32 s, exit 0; `zhou` step re-run after the last edit, job 11781453, exit 0). 11780239 is a coned run, so its numbers in `dry/zhou.md` read in the straight frame (cone 0) are geometrically wrong (edge -2.01 m) and prove only that the plumbing works, that the Zhou constants are read from the test file and equal the tool's, and that the printed table has every row. Do not quote any number of `dry/`.

### Early health at hand-off (2026-12-11 08:21, run 8 min in, read-only)
In `early_health.txt` next to this file (windows, non-finite, iterations, K_G rebuild lines, Max Disp / Tip Disp Mag).
