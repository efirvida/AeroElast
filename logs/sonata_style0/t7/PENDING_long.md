# sonata-style0-adoption T7: what is still to be read when 11794930 (`s0t7_flex_w8`) and 11794932 (`s0t7_flex_w8z`) finish

Written 2026-12-21 ~17:10, taken from `README.md` (sha256 `e1ad333b...ef22`, sections 1, 3, 4, 5.3, 6), `tools/sonata_style0_t7.py` and `scripts/slurm/sonata_style0_t7_{olaf,read}.sbatch` (read only). Nothing here is a result. Never edit, touch or chmod any `scripts/slurm/sonata_style0_t7_*.sbatch` while a job is pending or running; do not write into `$SCRATCH/tmp/sonata_style0/t7/flex_w8*`; do not cancel or resubmit.

## 0. State when this was written (17:07)

Both jobs RUNNING on `sequana_cpu_long` (node `sdumont6147`, 8 tasks, `--nodes=1 --no-requeue`, `--time` 1-12:00:00, hard end 2026-12-22 23:21:26), started 2026-12-21 11:21:26, `RESUME=0`, "start from t = 0" at 11:34:29 after G-C1 passed. Latest checkpoint `run.23200.chkp` (232 s of 318 s) and `run.24000.chkp` (240 s). Stored originals: 8 h 59 min 07 s (11785568) and 10 h 03 min 05 s (11785569); the job log prints no progress, `run.log` is the only place (`tr '\r' '\n' < run.log | grep -E '^ *Time:' | tail -1`, it is refreshed every 10 simulated seconds). If the same speed holds (D, not a prediction) they end in the evening of 2026-12-21 or early 2026-12-22.

## 1. Validity checks, in this order, before ANY number is read (all read-only; any miss = report it, do not read, do not resubmit on your own)

```bash
cd /scratch/leahk/eduardo.donestevez/fem-shell
T=logs/sonata_style0/t7; W=$SCRATCH/tmp/sonata_style0/t7
# 1 job state: exactly ONE row per job (-D would list every requeue), COMPLETED, 0:0, Start 2026-12-21T11:21:26.
#   TIMEOUT / FAILED / NODE_FAIL / CANCELLED = no read (section 5)
sacct -D -X -P -j 11794930,11794932 -o JobID,State,ExitCode,Start,End,Elapsed
# 2 no restart from t = 0: must print 1 and 0 for each job (--no-requeue plus the sbatch's "output already present: refusing" make a silent requeue impossible; this shows it)
for f in $T/job-s0t7_flex_w8-11794930.out $T/job-s0t7_flex_w8z-11794932.out; do grep -c 'start from t = 0' $f; grep -c '^restart run' $f; done
# 3 simulated end time reached: each "end ..." line must say rc 0 and last time 318.0000 (>= TMax - 0.2 = 317.8); TMax must read 318.00
grep -h '^end ' $T/job-s0t7_flex_w8-11794930.out $T/job-s0t7_flex_w8z-11794932.out; grep -h TMax $W/flex_w8/run.fst $W/flex_w8z/run.fst
# 4 OpenFAST says so: 1 for each case (T38 is_complete; the `means` command repeats it as `complete`: terminated normally AND t_end >= TMax - 0.2, and an incomplete run never enters a row)
for c in flex_w8 flex_w8z; do tr '\r' '\n' < $W/$c/run.log | grep -c 'OpenFAST terminated normally'; done
# 5 start gates: README.md: OK, six "...: OK" deck lines (the blade included), "G-C1 gate_prefix.json pass true" in both job logs
grep -hE 'OK$|G-C1' $T/job-s0t7_flex_w8-11794930.out $T/job-s0t7_flex_w8z-11794932.out
# 6 the README is the one the jobs ran against: must print e1ad333bf86a7fc6c3f4d92336cfa1cd4007118d8e7b733838d87277ca11ef22 (the read sbatch checks it too and exits 3 otherwise)
sha256sum $T/README.md
```

Elapsed is information only (a restarted OLAF run was 3.0-3.3 x slower in T38); there is no pass limit on it.

## 2. The read (login-node `means` is > 110 s for 965 MB `run.out` files and was stopped in T38; T38 measured 2 min 36 s on a compute node)

Before: nothing to save, `short_read/pre_long/{means_style0.json,table_fc.md,table_fc.json}` already holds the pre-long state (INCOMPLETE `table_fc`, `means_style0.json` with `flex_bem_lc` and `rigid_bem_lc` only; their sha256 are in `short_read/manifest_short.sha256`). The tool REWRITES `means_style0.json` (merging by case) and OVERWRITES `table_fc.{md,json}`.

Submit (parent; `sequana_cpu_dev` takes one job at a time and refuses with `AssocMaxSubmitJobLimit`: retry one submission at a time):

```bash
cd /scratch/leahk/eduardo.donestevez/fem-shell
TMPDIR=$SCRATCH/tmp sbatch --partition=sequana_cpu_dev --time=00:19:00 --job-name=s0t7_read scripts/slurm/sonata_style0_t7_read.sbatch
```

The script (read it, do not edit it): checks the README sha, prints `sacct` for both jobs, runs `scripts/aeroenv.sh python tools/sonata_style0_t7.py means --cases flex_w8 flex_w8z`, then `... read --stage fc`. It does NOT stop on a failed job; checks 1-4 above are the guard. `--ntasks=2` is enough (memory of the mean over 794 samples is small).
Output: `logs/sonata_style0/t7/job-s0t7_read-<jobid>.out`. Expect `flex_w8 complete True t_end 318.00/318.0 thrust ... MN power ... MW flap ... edge ...` for both cases, then the six-row table and `read rc 0`. The job must be COMPLETED 0:0 (`sacct -j <id> -X`).
Writes (all inside `logs/sonata_style0/t7/`): `means_style0.json` (now 4 cases), `table_fc.md`, `table_fc.json`.
After it, check that the short records did not change: `python3 -I -c "import json; a=json.load(open('logs/sonata_style0/t7/means_style0.json')); b=json.load(open('logs/sonata_style0/t7/short_read/pre_long/means_style0.json')); print(all(a[k]==b[k] for k in b), sorted(a))"` must print `True ['flex_bem_lc', 'flex_w8', 'flex_w8z', 'rigid_bem_lc']`.

## 3. What the table means (README 4, 5.3; T38 README 14.4 definitions imported by the tool, no allowance)

Rows and their coupled term F_c(s), s = w8 (guideline regularisation 0.6 / 0.6, `flex_w8`, `rigid_ed_w8`) and w8z (Zhou's 0.7 / 0.4, `flex_w8z`, `rigid_ed_w8z`): `delta_thrust`, `delta_power` = D(flex_bem_lc, rigid_bem_lc) - D(flex_w8(s), rigid_ed_w8(s)) in pp (new style-0 BEM twin pair against the OLAF pair); `flex_power` = 100 (P(flex_bem_lc) - P(flex_w8(s))) / 14.76 MW (% of Zhou); `tip_flap` = bem - olaf (m); `tip_edge`, `tip_twist` = olaf - bem (m, deg). The gaps (ours, gravity on, minus Zhou) are unchanged: 2.3380 pp, 3.3883 pp, 5.5373 %, 0.0652 m, 0.1938 m, 0.1663 deg. Verdict DOES / DOES NOT / NOT DECIDED by the pre-set rule of 14.4; the tool prints both verdicts and marks `CHANGED` when they differ.
Old values to read beside (style 2, `logs/l5_twoway/t38/coupled.json`, already in `table_fc.md`): F_c thrust delta -1.0364 / -1.6793 pp, power delta +0.5537 / -2.0674 pp, flexible power -3.8461 / +0.7021 %, tip flap -0.4079 / +0.0373 m, edge -0.0361 / +0.0356 m, twist -0.0391 / -0.0284 deg (w8 / w8z); every old verdict DOES NOT. Stored OLAF means of the old blade (`t38/means.json`): `flex_w8` 2.258425 MN, 15.82575 MW, flap 14.9031, edge -1.5461, twist -3.7431; `flex_w8z` 2.223418 MN, 15.15443 MW, 14.4579, -1.4744, -3.7323. `rigid_ed_*` are the stored runs (blade-independent, README 3) and are not re-run.
Classes: delta rows (pp) unchanged = |new - old| <= 0.2 pp and same sign, moved = larger, sign changed = signs differ and both |.| > 0.2, "crosses the resolution" otherwise; rows without a resolution (flexible power, tips) are reported with their numbers and have no class. README 5.2 item 6 (G, not arithmetic): the BEM and OLAF are read on the SAME new blade so the blade effect largely cancels; delta terms expected to move less than about 0.2 pp and no verdict expected to change. A changed verdict is a finding, not a failure. Same-configuration rule: every term takes BEM and OLAF from the style-0 blade (R3, R4, R1, R2) and the stored `rigid_ed_*`; nothing is mixed with a style-2 BEM twin.
Declared uncertainty (L11) is carried: one SONATA mesh 400 table (EI_edge not mesh-converged at eta 0.45-0.50, eta 0.1 scatter), OLAF wake length 8 D and regularisation are a bracket and not converged (T38 15.5), DTfvw 0.13 s, DT 0.01, one run per case, no replicate.

## 4. After the read (not part of the read job)

1. Write `RESULT.md` (the complete T7 result): `RESULT_short.md` as the base, plus the filled `table_fc` (style 2 beside style 0, verdicts, classes, the configuration line of each OLAF run read from the job log: node, 8 OpenMP threads, binary sha `45dc3880e295...`, wall time), and the open Z5 / Z6 attribution restated with the 8 D rows (README "NOT shown" list unchanged). Do not turn `table_fc` rows into a Z5 / Z6 cause: part B is arithmetic only.
2. Replace the "pending" lines in `log_entry_proposed_short.md` by one paragraph for the feature document (the parent enters it; the worker never edits `odd/tasks/`).
3. Scratch to report, not delete: `$SCRATCH/tmp/sonata_style0/t7/` (about 14 GB per OLAF run: 40 checkpoints x 332 MB + 1 GB output; `job-<id>` TMPDIR dirs; the old-blade gate runs `pre_*`, `old_*`), plus `$SCRATCH/tmp/sonata_style0/t7/common` symlink.
4. T9 (independent verifier) still owns the per-S# verification.

## 5. If a job did not complete

TIMEOUT / FAILED / NODE_FAIL: no number is read (G-N), `table_fc` stays INCOMPLETE for that column, report the state and the last checkpoint (`ls $SCRATCH/tmp/sonata_style0/t7/<case>/run.*.chkp | sort -V | tail -1`). A resubmission is the parent's decision and uses the command in the header of `scripts/slurm/sonata_style0_t7_olaf.sbatch` with `RESUME=1` in `--export` (continues from the latest checkpoint; T38 saw restarted OLAF runs 3.0-3.3 x slower, cause not isolated; a restarted run is not a run from t = 0 and the read must say so). Disk: `/scratch` is at 88 %.
