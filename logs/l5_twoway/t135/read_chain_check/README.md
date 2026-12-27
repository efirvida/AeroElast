# T135 reading chain: dry validation (2026-12-26). NOT T135 RESULTS.

Nothing here reads a box run. `--stand-in` / `STANDIN=true`: the finished `flat_cut` partners `cut_n20-11800099`, `cut_n30-11800097` (T126) stand in for `box_n20`,
`box_n30`, with T126's names and the flat_cut gate of T129. Chain: `tools/l5tw_t135_read.py`, `scripts/slurm/l5_t135_read.sbatch`, frozen snapshot `$SCRATCH/tmp/l5_t135/snap`.

## Exercised

- 38 unit tests on synthetic inputs, written before the tool and seen failing (`tests_red.out`: no module), then green together with T129's 29 (`tests.out`). Three mutants
  (N30 point of D3, W limit, flat_cut line ignored by the box gate) each turn the suite red.
- `health --stand-in` on both partners: 7 gates PASS each (`health_box_n*.out`, `box_n*/gates.json`).
- STEP=read and STEP=nodal with `STANDIN=true`, by bash on the LOGIN node (as T128's and T129's own): read 0:53, nodal 7:17 for both meshes (N20 3:23)
  (`login_read.log`, `login_nodal.log`); aeroelast imported from the T135 snapshot (IMPORT PROOF line).
- STEP=reread with `STANDIN=true` as SLURM job 11801356 on `sequana_cpu_dev` (COMPLETED, N20 4:20, N30 9:00; `job-t135dry_reread-11801356.out`, `box_n*/reread.json`): nodes
  one to one at 0.0 m, twin datum equal, the participant's own estimator on the mean field reproduces the fed csv to 0.0011 deg at the stations and over the strips
  r/R >= 0.5 (G-B0a limits 0.005 / 0.02 deg), and the participant re-initialised with `flat_cut` equals the constructed one exactly (0.0 deg).
- `table --stand-in` with both meshes (`table.md`, `result.json`, `table.out`) and `table --stand-in --case box_n20` alone (`table_box_n20.md`, `result_box_n20.json`: the N30
  column reads "run not finished", mesh statement "needs both meshes"): every product check of `l5tw_t128_read.load_case` true; the 17 rows equal T128's `result.json`
  (max relative difference 6.4e-13, limit 1e-9), box minus cut <= 1.8e-13, no class change, mesh statement equal, twin difference zero; the predicted cells read MISS, as
  a zero shift must; the re-read column lists the flat cut within 0.0011 deg of the fed read.
- Refusal on the real names while the runs are in flight: `ready` exit 6 and the job script exit 6 before any run is opened (`real_ready_refusal.out`).
- The `box_skin` gate function `box_gate`, OUT OF THE CHAIN, on two real logs: the `fluid.log` of T68's box run 11791379 (pre-fix mesher; `box_gate_on_t68_log.out`) and the
  construction log of the COMMITTED case `cases/l5_twoway_rated/t135_box_n20/fluid.yaml` built on the frozen snapshot (SLURM job 11801358, 3:44, `boxcase/`): PASS on both; it
  FAILS on the two flat_cut partner logs, as it must.
- A rigid twin with `twist_estimator: box_skin` (same job 11801358, `boxcase/rigid_n20.json`): `twin_keys_ok` true; against T128's N20 twin the only bem key that differs is
  `twist_estimator`, CCBlade and nodal integrals equal to 2.2e-16, 33091 nodes / 33138 elements, same mesher file.

## Found while validating (construction fact of the committed N20 box case, not a result of a run)

`box_skin` on the corrected mesher, N20: 43 of 53 strips read the box; strips [0, 1, 2, 3, 37, 48, 49, 50, 51, 52] have no junction window and read the RING
(r/R 0.033 - 0.092, 0.763, 0.980 - 1.0). No fallback strip brackets 0.6, 0.8 or 0.95 R (strips 28-29, 38-39, 46-47). The same list as T68's pre-fix run. The N30 list is not
known before `health` reads the run.

## Not exercised

- STEP=rigid of the sbatch: `rigid_n20.json`, `rigid_n30.json` here are COPIES of T128's twins (`rigid_COPIED_FROM_T128.txt`; first submissions refused,
  `sbatch_attempts.txt`), so the stand-in twin difference is zero by construction. STEP=read and STEP=nodal did not run as SLURM jobs.
- `health` on a real box run: the T135 names on a real job log, `box_gate` inside `health` on a run's `fluid.log`, the N30 strip counts.
- STEP=nodal (`l5tw_t65_nodal.py`) and STEP=read on a `box_skin` case.
- `reread` on a box run: the closure of the BOX estimator against the fed csv, and the `flat_cut` re-initialisation starting from a `box_skin` participant.
- A non-zero box minus cut, a HIT, a class change, a twin that differs by the estimator key inside `table`, on real products (covered by the unit tests only).
- A resubmitted N30 run: the run folders are fixed in the tool and the sbatch (`box_n20-11801338`, `box_n30-11801339`); another job id needs both edited.
