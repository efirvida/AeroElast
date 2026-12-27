# L5 T46 (odd/tasks/l5-two-way.md T46; S19, S18, S5): coupled rated two-way rerun with the BEM frame hand-off fixed (HEAD 04bd3a03, T45)

Question: commit 04bd3a03 gives CCBlade its own frame (precone / tilt / precurve signs); azimuth-mean thrust / torque / power and per-strip loads are identical to 1e-12, but the
per-azimuth load changes (the sin(psi) part of the tilt 1P was reversed: Np about 3 % of the local mean at r/R 0.5-0.95; one-blade 1P error 3.4 / 4.0 / 3.1 % of the mean for
thrust / torque / flap root moment, L126). What is NOT shown anywhere: the coupled effect of the corrected 1P on the **revolution means** of tip flap, tip edge and twist (second
order) and on the 1P of the tip response. This run measures it. Nothing in this directory is a result until section 5 ("Results") exists; sections 0-4 were written BEFORE the job was submitted.

Written 2026-12-14 (before submission) by a worker. No change under `src/` or `crates/`, no commit, no push, `odd/tasks/l5-two-way.md` not touched.

## 0. The run: T34's reproduction recipe, copied exactly

| item | value |
|---|---|
| reference | run 11780239 (`$SCRATCH/l5_twoway/t24/n20_sv_tight60_kgu_false-11780239`), the T34 reproduction 11782193 (HEAD fdf6a682, 16 / 16 IDENTICAL, L107) is the same case |
| case | merged N20 coned mesh, `bem.tilt -6`, `bem.precone -4` (`cone_structure true`), `shear_exp 0`, gravity off, `bem.structural_velocity` on (Velocity exchanged), `kg_use_deformed_coords false`, coupling limit 1e-6, 60 s |
| generator | `scripts/slurm/l5_t24_tight.sbatch` **unchanged**, T34's variables: `WF=false MAXT=60 SV=true KGU=false CONVLIM=1e-6 TAG=n20_sv_tight60_kgu_false N=20 CONE=true`, only `SNAP` and `OUT=t46` differ (T34's exact command: `logs/l5_twoway/t34/README.md` "Case generation") |
| submission wrapper | `scripts/slurm/l5_t46_run.sbatch` (new): md5 / COMMIT check of the snapshot, the in-job proof, then `exec bash scripts/slurm/l5_t24_tight.sbatch` with those variables |
| snapshot | `$SCRATCH/tmp/l5_t46/snap` = `git archive 04bd3a03db51cb5f2ccea74dafb334bd2a041751 src tools/l5tw_t5_cases scripts/aeroenv.sh` + `COMMIT` file + the `.so` of T34 |
| `.so` | **md5 8d1ae33ad5c32e2b6310420b5b270fb6** (T34's HEAD-built one, `$SCRATCH/tmp/l5_t34/snap`, copied with `cp -p`). It is valid for 04bd3a03 because the Rust tree is the same: `git rev-parse fdf6a682:crates` = `04bd3a03:crates` = 593ad63de1e06591695cc16782e8bdc1dd152540 (the fix is Python only: `engine.py`, `force_projection.py`, `fsi_participant.py`, `aerodynamics.py`, `config.py`). T22's frozen `.so` of 11780239 was 204e5b01 (built from a different, earlier crates tree; T34 reproduced it to 1e-4) |
| trees | `src` e300f7b8752666e3abf73a888481e9ea5ad98b86 at 04bd3a03; `tools/l5tw_t5_cases` and `scripts/slurm/l5_t24_tight.sbatch` have no diff between fdf6a682 and 04bd3a03 (`git diff --stat`, empty) |

**Case diff against T34's run case (DRY generation of this tree, `logs/l5_twoway/t46/case_diff_vs_t34.txt`, `dry.log`)**: `fluid.yaml`, `solid.yaml` and `precice-config.xml` are all identical
to `$SCRATCH/l5_twoway/t34/n20_sv_tight60_kgu_false-11782193/case/` (`diff` empty for the three). Against 11780239's case (`case_diff_vs_11780239.txt`): `fluid.yaml` and `precice-config.xml` identical; `solid.yaml`
differs by the one comment line `# reference coordinates: the L5 choice (odd/tasks/l5-two-way.md L84)` (as in T34). **The only intended difference is the source tree (04bd3a03).**

**Import and hand-off proof** (tool `tools/l5tw_t46_frame_rerun.py proof`, tested pure core `check_frame_handoff`): run in the job before the long run, stops the job (exit 4) if it fails. Login-node trial of the same command on the DRY case
(`proof_login.txt`): `aeroelast`, `_aeroelast` and `solvers/bem/engine.py` import from `$SCRATCH/tmp/l5_t46/snap/src`; **the production participant's CCBlade rotor holds precone +4.000000 deg and tilt +6.000000 deg** from the deck's
-4 / -6 (its own frame); the rigid twin re-measured on this tree equals the stored T23 record to 1.9e-16 relative (section 3). The job log carries the same `T46 PROOF` lines.

Read tools (T34's, unchanged): `tools/l5tw_t5f_core.py`, `logs/l5_twoway/t23/sampling_spread.py`, `logs/l5_twoway/t22/health.py`, `t18/analyze.py`, `t24/cost.py`, `t28/health_early.py`, `tools/l5tw_t5f_report.py` (one run, label n20, the stored rigid twin), then the new
`tools/l5tw_t46_frame_rerun.py table` (replaces T34's `compare.py`: same 16 rows, same order, same IDENTICAL limit, plus the scale classes and the 1P block). One command: `logs/l5_twoway/t46/read.sbatch` (section 4).

## 1. Mesh statement (as in T34)

N20 chord-scaled gmsh blade, `chord_divisions 20`, `span_aspect 1`, `tip_cap True`, `web_min_thickness 0.001`, skin reference mid (the start-up line of T34's job, `t34-l5t34_n20_head-11782193.out:32,34`; this job prints the same two lines).
Convergence evidence cited, per quantity (AGENTS rule 9): flap tip, edge, W and the integral means converged N20 vs N30 (L7, L74, L97: S6 band inside for 12 of 16 quantities, deltas 0.031 / 0.045 pp); the production twist at 0.8 R and the three rigid-slab twists are
OUTSIDE the N20-N30 band (L74, L97) and the 0.8 R excursion does not converge over N20 / N30 / N40 (T35 L102; declared limitation, T40 L120). **This run measures a CHANGE (new minus reference) between two runs on the same N20 mesh, same mesher configuration; it is not a
convergence claim and the N20-N30 band of the change itself is not measured.** The twist rows are read on N20 exactly as in T34 and keep that declared limitation.

## 2. Pre-set reading (fixed before the run exists; nothing below is widened afterwards)

Quantities: the 16 of T34's table (`logs/l5_twoway/t34/table.md`): last-revolution power / torque / thrust, flex-minus-rigid power / torque / thrust, tip flap and tip edge (axis read z 117 and tip node), twist at 0.6 / 0.8 / 0.95 R by the production
(skin-weight strip) read and by the rigid-slab read; same reports, same last whole revolution, same stored rigid twin.

**(i) Change per quantity.** `d = (new - 11780239) / |11780239|` in % (percentage points for the deltas), with T34's own criterion: **IDENTICAL** if `|d| <= 1e-4` (0.01 %, 0.01 pp; settled run-to-run floor 4e-5, L71; T34 reproduction scatter up to 5.8e-5 per window);
otherwise **CHANGED**, and then against the scales already in use (S6): **inside scale** if `|d| <= 1 %` (`<= 0.2 pp` for the deltas), **OUTSIDE scale** above. The 5 % S5 verdict is read for both runs unchanged (PASS / RED); a verdict that changes is reported as moved whatever `d` is.

**(ii) Expectation, to be confirmed or refuted, not assumed.** The corrected frame changes only the 1P part of the load that the shell receives (the azimuth mean of each strip is identical to 1e-12). Expected: integral means and the three deltas (rows 1-6) IDENTICAL or CHANGED inside scale; tip flap / edge and twist
means (rows 7-16) CHANGED but inside the 1 % scale (second order). Written results: integral rows "confirmed" / "refuted" (any row OUTSIDE scale refutes); deflection / twist rows "changed, inside scale (second order)" / "not changed above the T34 floor (the change part is refuted)" /
"larger than second order (OUTSIDE scale)". The three outcomes are reported as they come; a revolution mean can still move above the floor through the nonlinear coupling (deformed twist / radius / precurve feed the BEM), which is why it is a measurement.

**(iii) 1P of tip flap and tip edge, before / after.** `x = a0 + A cos(psi - phi)`, `psi = omega t` (`bem.azimuth 0`, `Theta = omega t`), the T42 tool's convention (`harmonic_1p`, `coupled1p`), over the last three whole revolutions (back 0, 1, 2), `Tip Disp Y` (flap) and
`-Tip Disp X` (edge toward the TE), thrust and torque as information; amplitude change in %, phase change in deg, and the cos / sin coefficients (`a_cos = A cos phi`, `b_sin = A sin phi`). Reading aid, not a criterion: the tilt term is the only 1P source in this run (gravity 0, shear 0) and
the error was a pure sin(psi) part of the load, so to first order the cos coefficient of the response stays and the sin coefficient moves toward its mirror image; geometry feedback and Coriolis make it approximate, and the T42 A6 / T45 statement "the 1P phase of production at psi is the physical at -psi" is
what this tests on the coupled response. Reference 1P before: A 0.113 m, phi -135.5 deg (flap), A 0.0111 m, phi -14.7 deg (edge) (`logs/l5_twoway/t42/coupled1p.json`). The OpenFAST 1P (SONATA flap A 0.283 m, phi -158.2 deg; edge A 0.0598 m, phi +36.7 deg) is printed beside it as INFORMATION ONLY:
AeroDyn's skewed-wake and unsteady models move its 1P by about 27 % in amplitude and 50 deg in phase (T42 A7 / A8), so no pass / fail is attached to the distance to OpenFAST.

**(iv) Verdict rows.** The 16 rows carry the S5 verdict of `tools/l5tw_t5f_report.py` (5 % vs OpenFAST SONATA; the deltas against the OpenFAST delta); the table lists ref / new verdict and the error against OpenFAST for both runs. Tolerances unchanged. Which rows move: reported; "none" is a result. The other rows of the T6 draft
(twist / flap sensitivities of T27, T30-T31, T41-T44) are not re-measured here and are not claimed.

**What would refute the premise of the fix reading.** Nothing in this run can change the azimuth-mean physics; if an integral row is OUTSIDE scale, the T45 statement "azimuth means identical" would be contradicted at the coupled level (a nonlinear feedback) and must be reported as such, not absorbed.

## 3. Which rigid twin

The stored rigid twin of T23 (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`, same record used by T34 and by the reference report) is reused. Reading of the tools: `tools/l5tw_t5_rigid.py` records `res.thrust / torque / power` of the production zero-displacement evaluation, which are the engine's azimuth means (`rotor.evaluate`),
and `twist_ref_deg` / strip radii (geometry); `tools/l5tw_t5_report.py:155,188` uses only thrust / torque / power from it, and `:100` the reference twist. None of them reads a per-azimuth load, so the rigid twin does not depend on the corrected 1P. **Measured, not only read:** the proof step rebuilds the production participant on the T46 snapshot
and evaluates the same zero-displacement branch: thrust 2488961.9207933424 N, torque 19996329.61373665 N m, power 15830721.197745325 W against the stored 2488961.9207933424 / 19996329.613736656 / 15830721.197745327 (largest relative difference 1.863e-16; login-node trial `proof_login.txt`, repeated in the job log). So the deltas
use the stored twin and the rigid twin is not re-run.

## 4. Harvest: one command when the job ends

```
sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t46_main --export=ALL,RUN=$SCRATCH/l5_twoway/t46/n20_sv_tight60_kgu_false-<jobid> logs/l5_twoway/t46/read.sbatch
```
About 1-2 min (the dry run on the reference took 66 s on the login node). Refuses unless the job is COMPLETED 0:0. Products in `logs/l5_twoway/t46/`: `means.npz`, `spread.json`, `health.json`, `growth.{md,json}`, `cost.json`, `report.{md,json}`, **`table.{md,json}`** (16 quantities, classes, expectation (ii), the 1P block, verdict rows, health),
`read_t46_main-<job>.out`. The read tools were exercised before the run only on stored data (NOT results): `dry_self/` (reference against itself: 16 / 16 IDENTICAL) and `dry_t34/` (T34's run 11782193 against the reference through the new table tool: 16 / 16 IDENTICAL, the numbers of L107, 1P identical to 0.2 %).
Tests: `tools/tests/test_l5tw_t46_frame_rerun.py`, RED = `ModuleNotFoundError: No module named 'l5tw_t46_frame_rerun'`, GREEN = 29 passed.

## 5. Job (appended after submission; NO result exists yet)

Submitted 2026-12-14 from `HEAD` 04bd3a03 (working tree: only the other writer's `odd/tasks/l5-two-way.md` and untracked tools of other tasks besides this task's files; the snapshot is from the commit, not from the tree):
```
sbatch --partition=sequana_cpu --ntasks=8 --time=14:00:00 --job-name=l5t46_n20_frame scripts/slurm/l5_t46_run.sbatch     # -> Submitted batch job 11785736 (submit.log)
```
Job **11785736**, partition **sequana_cpu**, `--ntasks=8` only (no `--nodes`, no `--mem`; the partition's DefMemPerCPU 8000 gives 62.5 GB, T34's run peaked at 8.2 GB MaxRSS on the batch step), **time limit 14:00:00** (T34's; the reference took 4:30:39, T34's run 5:27:23), state at submission **PENDING, reason AssocMaxJobsLimit**
(the user's association is at its running-job limit; nothing was cancelled). Partition choice: `sequana_cpu_bigmem` had 0 running jobs of the user against 4 on `sequana_cpu`, but a bigmem job requests the whole node memory (`DefMemPerNode=UNLIMITED`, MIN_MEMORY 0 in `squeue`; T34's bigmem submission showed ReqMem 750G and had to be moved), so `sequana_cpu` is the one that resolves to a sane request.
TMPDIR `$SCRATCH/tmp/l5_t46/job-<jobid>`; run dir `$SCRATCH/l5_twoway/t46/n20_sv_tight60_kgu_false-11785736`; SLURM log `logs/l5_twoway/t46/t46-l5t46_n20_frame-11785736.out`. Restart-safe: NO, as T34's (no checkpoint restart wired into the script; a requeue or time-out starts from t = 0).
Start-up checks to read first in the job log: `grep -n 'snapshot .so md5\|T46 PROOF\|aeroelast from\|mesher:\|bem flags' logs/l5_twoway/t46/t46-l5t46_n20_frame-11785736.out | cut -c1-260` (expect md5 8d1ae33a, three imports under `tmp/l5_t46/snap`, `precone +4.000000 deg, tilt +6.000000 deg`, `T46 PROOF OK`, N20 mesher lines as T34's).

## Scratch / leftovers (no rm)
`$SCRATCH/tmp/l5_t46/{snap, login_proof, job-*}`, `$SCRATCH/l5_twoway/t46/n20_sv_tight60_kgu_false-login3005737/` (DRY case + login-node proof trial + `proof_login.out`); keep `snap` until the job is read.
