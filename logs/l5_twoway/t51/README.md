# L5 T51 (odd/tasks/l5-two-way.md T51; S7, S5, S11): coupled rated two-way rerun with the edge channel on (`bem.deformed_presweep`, HEAD 4e8b57f4, T50)

Question: T50 (commit 4e8b57f4) feeds the BEM the deformed in-plane axis as CCBlade presweep (reference sweep, which is 0 for the official blade, plus the edge displacement toward the trailing edge per strip). What is NOT shown anywhere:
any coupled result with it. The static whole-channel figures (L124, L139 / L141) are a different field (OpenFAST's edge profile fed to our static BEM) and a different calculation (no feedback on the shell loads). This run measures the
coupled change. Nothing in this directory is a result until section 5 ("Results") exists; sections 0-4 were written BEFORE the job was submitted.

Written 2026-12-14 (before submission) by a worker. No change under `src/` or `crates/`, no commit, no push.

## 0. The run: the T46 recipe, copied exactly, with ONE difference

| item | value |
|---|---|
| reference | run 11785736 (T46: `$SCRATCH/l5_twoway/t46/n20_sv_tight60_kgu_false-11785736`, HEAD 04bd3a03, COMPLETED 0:0, 05:43:34), its read `logs/l5_twoway/t46/{table.md, report.json}` (L134) and its re-base `logs/l5_twoway/t47/table.md` (L138) |
| case | merged N20 coned mesh, `bem.tilt -6`, `bem.precone -4` (`cone_structure true`), `shear_exp 0`, gravity off, `bem.structural_velocity` on, `kg_use_deformed_coords false`, coupling limit 1e-6, 60 s; `deformed_twist`, `deformed_radius`, `deformed_precurve` true as in T46 |
| the ONE difference | `deformed_presweep: true` under `bem:` in `fluid.yaml`, on the line after `deformed_precurve: true`. The source tree differs too, by construction: 4e8b57f4 instead of 04bd3a03; the `src` difference between the two snapshots is exactly the four files of T50 (`config.py`, `aerodynamics.py`, `engine.py`, `fsi_participant.py`; `diff -rq` of the two snapshots) and with the key off those are bit-identical (T50 PRESERVE differential) |
| generator | `scripts/slurm/l5_t24_tight.sbatch` with T46's variables `WF=false MAXT=60 SV=true KGU=false CONVLIM=1e-6 TAG=n20_sv_tight60_kgu_false N=20 CONE=true`, plus the new default-off variable `PRESWEEP` (`true` here); only `SNAP` and `OUT=t51` differ from T46 |
| submission wrapper | `scripts/slurm/l5_t51_run.sbatch` (copy of `l5_t46_run.sbatch`: md5 / COMMIT check of the snapshot, the in-job proof, then `exec bash scripts/slurm/l5_t24_tight.sbatch`) |
| snapshot | `$SCRATCH/tmp/l5_t51/snap` = `git archive 4e8b57f4b4d04e13ce3b36a78fa6bd8ddb8b0221 src tools/l5tw_t5_cases scripts/aeroenv.sh` + `COMMIT` + the `.so` of T34 |
| `.so` | **md5 8d1ae33ad5c32e2b6310420b5b270fb6** (T34's, `cp -p`; identical to T46's snapshot's). Valid because the Rust tree is unchanged: `git rev-parse 4e8b57f4:crates` = `git rev-parse HEAD:crates` = 593ad63de1e06591695cc16782e8bdc1dd152540 (T50 is Python only). `tools/l5tw_t5_cases` (the case templates) are identical to T46's snapshot (`diff -r` empty) |

**Knob and case diff (login-node DRY generation, `case_diff_vs_t46.txt`, `dry_unset.log`, `dry_true.log`).** `PRESWEEP` is read only in `l5_t24_tight.sbatch`; unset or `false` the script writes nothing for it. Measured:
- `PRESWEEP` unset: `fluid.yaml`, `solid.yaml`, `precice-config.xml` are **byte-identical** (`cmp`, `diff -r` empty) to T46's `case/`.
- `PRESWEEP=true`: `solid.yaml` and `precice-config.xml` byte-identical to T46's; `fluid.yaml` differs by exactly one line (`diff T46 T51`):
  ```
  47a48
  >   deformed_presweep: true         # T51 (S7): BEM presweep = reference sweep + edge displacement toward the trailing edge
  ```
- The knob needs a snapshot that carries the key: with `PRESWEEP=true` the script stops (exit 2) if `$SNAP/src/aeroelast/solvers/bem/fsi_participant.py` does not mention `deformed_presweep`, and (exit 3) if the line did not reach the generated file.

**In-job proof** (`tools/l5tw_t46_frame_rerun.py proof case/fluid.yaml --snap $SNAP --label T51 --require-presweep`, run by the wrapper before the long run; the job exits 4 and starts nothing if any line fails). Login-node trial on the DRY case (`proof_login.txt`):
```
T51 PROOF aeroelast / _aeroelast / engine imported from /scratch/leahk/eduardo.donestevez/tmp/l5_t51/snap/src/...      (all three under the snapshot)
T51 PROOF CCBlade rotor precone +4.000000 deg, tilt +6.000000 deg (deck bem.precone -4.0, bem.tilt -6.0)
T51 PROOF rigid twin on this tree: thrust 2488961.9207933424 torque 19996329.61373665 power 15830721.197745325; stored (T23) 2488961.9207933424 / 19996329.613736656 / 15830721.197745327; largest relative difference 1.863e-16
T51 PROOF presweep: config deformed_presweep True, participant solver kwarg use_presweep True, BEM solver use_presweep True (reference sweep max |.| 0.000e+00 m, so the reference solver's own presweep array is absent); a probe of 0.1 m along the rotor tangent moves the presweep by max 1.000000e-01 m; the rebuilt CCBlade presweep matches the request to 0.000e+00 m
T51 PROOF OK (frame hand-off and import path, presweep path)
```
Negative control (`proof_login_negative_control.txt`): the same command on the key-off DRY case reports five `PROBLEM` lines and `FAILED` (exit 4). "The BEM solver is built with the presweep path active" is proved at the two places that matter: the participant's solver kwarg / flag, and a **rebuilt** CCBlade that holds the requested presweep (the reference solver's own presweep array is absent
because the official blade's reference sweep is 0 everywhere; only the per-iteration rebuild carries it, which is where the channel acts).

## 1. Mesh statement (AGENTS.md rule 9; read from the DRY case, `mesher_login.txt`, and printed again by the job's start-up lines)

What the case builds, both in `fluid.yaml` and `solid.yaml`: `GmshBladeMesh yaml=IEA-15-240-RWT.yaml sizing=chord-scaled chord_divisions=20 span_aspect=1 min_band_elements=2 min_band_fraction=1 skin_reference=mid eta_bounds=(0.0, 1.0) tip_cap=True web_min_thickness=0.001`
(N20 chord-scaled, merged mesh; no `V2_BLADE` / `GMSH` / `IEA15` / `MESH` environment override in the login shell, and the job prints its own `env overrides that reach the mesher` line). It is the mesh of T46, T34 and the reference.
Convergence evidence cited per quantity as in T46 (L134, README of T46 section 1): flap tip, edge, W and the integral means converged N20 vs N30 (S6 band inside for 12 of 16 quantities); the production twist at 0.8 R and the three rigid-slab twists are OUTSIDE the N20-N30 band (declared limitation, T40 L120).
**This run measures a CHANGE (new minus reference) between two runs on the same N20 mesh, same mesher configuration; it is not a convergence claim and the N20-N30 band of the change itself is not measured.**

## 2. Pre-set reading (fixed before the run exists; nothing below is widened afterwards)

Quantities and classes: the 16 quantities of T46's table (`logs/l5_twoway/t46/table.md`: power, torque, thrust; flex-minus-rigid power / torque / thrust; tip flap and tip edge by the axis read z 117 and by the tip node; twist at 0.6 / 0.8 / 0.95 R by the production and by the rigid-slab read),
**reference = run 11785736**: `d = (new - 11785736) / |11785736|` in % (pp for the three deltas); **IDENTICAL** if `|d| <= 1e-4` (0.01 %, 0.01 pp); otherwise CHANGED, then **inside scale** if `|d| <= 1 %` (`<= 0.2 pp` for the deltas) or **OUTSIDE scale**. Same reports, same last whole revolution, same stored rigid twin.
A change of about 1 pp in the delta rows is OUTSIDE scale by construction; that class carries no meaning of refutation here (the "any integral row OUTSIDE scale refutes" clause of T46 does not apply to T51: its premise was "azimuth means identical").

**(i) S5 verdicts, tolerances unchanged (5 %; the deltas against the OpenFAST delta), against BOTH reference sets.** (a) stored OpenFAST references: the verdict columns of `table.md` section 4 (reference run = T46 verdict, new run); (b) the artefact-free references of T47: `tools/l5tw_t47_rebase.py` on the new report
(`rebase/table.md`; verdicts stored / q0 / loose) against `logs/l5_twoway/t47/table.md`, row by row by id (P1-P3, D1-D3, F1, E1, W1-W3, R1-R3). A verdict that moves is reported whatever `d` is; "none moved" is a result. T46 baseline: stored verdicts PASS for P1-P3, D1, D2, RED for D3, F1, E1, W1-W3; q0 verdicts as stored except D1 and D2 RED.

**(ii) Expectation, to be confirmed or refuted, not assumed (from the static evidence).** Static whole-channel figures (L124, L139 / L141; static, different field): thrust about -0.40 to -0.44 pp, torque about -1.16 to -1.43 pp of rigid. The coupled change of the flexible-minus-rigid
**torque / power delta is expected NEGATIVE and of that order**; the rigid twin is unaffected, so the change of the delta is the change of the flexible mean in pp of the rigid one. Reading rule fixed now (`tools/l5tw_t46_frame_rerun.py table --reading presweep`, `presweep_expectation`):
"negative, of the static order" if the change `d` (pp) is negative and within a factor **3** of the static range on both sides (torque and power: -0.39 to -4.29 pp; thrust: -0.13 to -1.32 pp); otherwise a **FINDING**, one of: positive change; no change (IDENTICAL); negative but outside a factor 3
(an order-of-magnitude different change). A FINDING is reported as measured, not explained away. The factor 3 is a stated reading rule, not a tolerance on a physical quantity; the S5 verdicts of (i) are the tolerances.

**(iii) Information, no criterion:** the 1P of tip flap (`Tip Disp Y`) and tip edge toward the TE (`-Tip Disp X`), thrust and torque, before / after: `x = a0 + A cos(psi - phi)`, `psi = omega t`, last three whole revolutions (back 0, 1, 2), the T46 tool; the "before" is the reference run 11785736 itself
(T46, L134, back 0: flap A 0.13138 m / phi -150.7 deg; edge A 0.030905 m / phi +57.3 deg; thrust A 22291 N; torque A 2.3088e5 N m). The OpenFAST 1P is printed beside it as information only (T42 A7 / A8: AeroDyn's models move its 1P by about 27 % in amplitude and 50 deg in phase), no pass / fail.
The tip-edge mean and the tip-flap / twist means are read through the classes of the table, with no expectation attached (the edge displacement is both an input to the BEM and a result; the sign and size of its change are measured, not predicted).

**(iv) Health, a precondition of every reading above.** From `health.json` / `growth.md` (labels reference / new): windows 6000 and `t_end` 60; `nan_or_inf_cells` 0; `maxU_growth_last5s_over_prev5s` <= 1.001; |power / thrust / torque drift, last vs previous revolution| <= 1e-4 (T46: 0.999891 and about 1e-7).
A run that fails any of these is **an unsettled or growing run and is NOT read as a result**: the table is then reported as a health finding only, the numbers of (i)-(iii) are not interpreted. A job that ends other than COMPLETED 0:0 is not read (the read script refuses).

**What would not be shown even if every row comes out as expected:** the windIO `reference_axis.y` sense and the yaw sign (T50 NOT shown); a convergence of the change with the mesh; any statement about the OpenFAST edge profile being reproduced (the tip-edge row is read as classes and as the error against OpenFAST, nothing more); T6 itself (the rebuilt verdict table is the parent's step).

## 3. Which rigid twin

The stored rigid twin of T23 (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`, the one T34 / T46 used) is reused. The rigid twin is a zero-displacement evaluation on a blade whose reference sweep is 0 (`max |sweep| = 0.0`, T50), so with the key on the BEM receives no presweep at all there (the engine hands CCBlade a presweep only when the sweep array is not all zero) and it is
**bit-identical** to the key-off one. Measured, not only read: the in-job proof re-measures it on the T51 snapshot, with the key on: thrust 2488961.9207933424 N, torque 19996329.61373665 N m, power 15830721.197745325 W, the same digits as T46's proof line, against the stored record
(thrust 2488961.9207933424, torque 19996329.613736656, power 15830721.197745327): **largest relative difference 1.863e-16** (login-node trial `proof_login.txt`, repeated in the job log). So the deltas use the stored twin and the rigid twin is not re-run.

## 4. Harvest: one command when the job ends

```
sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t51_main --export=ALL,RUN=$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-<jobid> logs/l5_twoway/t51/read.sbatch
```
About 1-2 min. Refuses unless the job is COMPLETED 0:0. Steps: core -> spread -> health -> report -> table (`--reading presweep`, reference = T46's run and `logs/l5_twoway/t46/report.json`) -> rebase (`tools/l5tw_t47_rebase.py --ours --title`, the q0 / loose verdicts). Products in `logs/l5_twoway/t51/`: `means.npz`, `spread.json`, `health.json`, `growth.{md,json}`, `cost.json`,
`report.{md,json}`, **`table.{md,json}`**, **`rebase/table.{md,json}`**, `read_t51_main-<job>.out`. Tools: T46's read pipeline unchanged except `tools/l5tw_t46_frame_rerun.py` (`--reading presweep`, `--require-presweep`, `--label`; tests `tools/tests/test_l5tw_t46_frame_rerun.py`, RED 4 failed + the table tests then skipped, GREEN 35 passed)
and `tools/l5tw_t47_rebase.py` (`--ours`, `--title`; defaults print the T47 text unchanged; tests RED 2 failed, GREEN 9 passed). **Dry tests on stored data only (tool tests, NOT results):** `dry_self/` = the T46 run read as if it were the T51 run against itself (16 / 16 IDENTICAL, every delta reading "FINDING: no change", as it must be for identical inputs;
the table and rebase headers there name run 11785736 under the T51 labels because they are labels of the pipeline, the data are T46's); `dry_self/rebase/table.md` body equals `logs/l5_twoway/t47/table.md`; `dry_self/report.json` equals `logs/l5_twoway/t46/report.json`.

## 5. Job (appended after submission; NO result exists yet)

Submitted 2026-12-14 from `HEAD` 4e8b57f4 (the snapshot is from the commit, not from the tree; the working tree carries only this task's uncommitted files, listed in L144):
```
sbatch --partition=sequana_cpu --ntasks=8 --time=14:00:00 --job-name=l5t51_n20_presweep scripts/slurm/l5_t51_run.sbatch     # -> Submitted batch job 11786668 (submit.log)
```
Job **11786668**, partition **sequana_cpu**, `--ntasks=8` only (no `--nodes`, no `--mem`), time limit 14:00:00 (T46's; its run took 5:43:34), state after submission **PENDING, reason Priority** (the user's full-suite job 11786611 is also queued on sequana_cpu).
Partition choice: `sequana_cpu` and `sequana_cpu_bigmem` both showed 0 of the user's jobs running; a bigmem job requests the whole node memory (T46 / T34 remark), so `sequana_cpu`. TMPDIR `$SCRATCH/tmp/l5_t51/job-<jobid>`; run dir `$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-11786668`;
SLURM log `logs/l5_twoway/t51/t51-l5t51_n20_presweep-11786668.out`. Restart-safe: NO (as T34 / T46: a requeue or time-out starts from t = 0). Git is not used in the job.
Start-up checks to read first in the job log: `grep -n 'snapshot .so md5\|T51 PROOF\|mesher:\|bem flags\|presweep=' logs/l5_twoway/t51/t51-l5t51_n20_presweep-11786668.out | cut -c1-300` (expect md5 8d1ae33a, three imports under `tmp/l5_t51/snap`, `precone +4.000000 deg, tilt +6.000000 deg`, the `T51 PROOF presweep:` line, `T51 PROOF OK (... presweep path)`, `presweep=true`, `deformed_presweep: True` in the bem flags, N20 mesher lines).

## Scratch / leftovers (no rm)
`$SCRATCH/tmp/l5_t51/{snap, login_proof, job-*}`, `$SCRATCH/tmp/l5_t51_pytest`, `$SCRATCH/l5_twoway/t51/n20_sv_tight60_kgu_false-login2623835/` (DRY case, key unset, plus the negative-control proof) and `...-login2623884/` (DRY case with the key and the login proof); keep `snap` until the job is read.
