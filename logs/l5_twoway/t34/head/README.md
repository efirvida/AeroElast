# T34 suite part at HEAD afb47968 (odd/tasks/l5-two-way.md T34, S11)

User decision 2026-12-14: "Sí, lanzarla ahora (recomendado)" (full suite on the current committed tree before closing and merging to main).

| item | value |
|---|---|
| commit | `afb47968b31100b9bc3247d4ebc2b7fa0d0eab7a` (`git rev-parse HEAD` at submission; main tree had no tracked changes) |
| crates tree | `git rev-parse HEAD:crates` = `593ad63de1e06591695cc16782e8bdc1dd152540` = the tree T34's `.so` was built from (checked by the script; it would exit 2 otherwise) |
| `.so` | copied from `suite_tree`, md5 `8d1ae33ad5c32e2b6310420b5b270fb6` (verified in the clone before submitting; no rebuild) |
| clone | `$SCRATCH/tmp/l5_t34/suite_tree_head` (= `/scratch/leahk/eduardo.donestevez/tmp/l5_t34/suite_tree_head`), `git clone --local` detached at the sha, clean; `.sources`/`.venv` symlinks as in `suite_tree`; the 3 git-ignored artifacts (`logs/check/of_bd/bp20_0/{modes.json,case.1.lin}`, `logs/check/l3/t8/shell-parked.npz`) copied with md5 checks. `suite_tree` untouched |
| job | **11786596**, `check-full`, sequana_cpu (0 running jobs of the user on sequana_cpu and sequana_cpu_bigmem: tie; bigmem gave `mem=750G` in attempt 4 and was cancelled), ReqTRES `cpu=16,mem=125G,node=1`, `--time=08:00:00`, ExcNodeList sdumont[6265,6275] (no git there) |
| state at submission | PENDING, Priority |
| command | `scripts/check_sbatch.sh full -- --ntasks=16 --nodes=1 --time=08:00:00 --exclude=sdumont6265,sdumont6275` run in the clone with `TMPDIR=$SCRATCH/tmp PYTHONPATH=<clone>/src:logs/l5_twoway/t34/probe PYTEST_ADDOPTS='-p l5_t34_probe' L5_T34_PROBE_OUT=logs/l5_twoway/t34/head/suite_import_proof.txt L5_T34_REQUIRE_GIT=1`; whole procedure: `submit_suite_head.sh` (log `submit.log`). No `--record`; `scripts/known-*.txt` untouched |

Same as attempt 4 (11785229, fdf6a682, `check[full]: OK`, 5:45:05, MaxRSS 92 GB): partition, ntasks, nodes=1, time, exclusions, probe, TMPDIR. Differences: commit (afb47968 vs fdf6a682; src/ and scripts/ changed, crates tree identical), clone path, no retry loop.

## Pre-set closure condition
A single run that ends **`check[full]: OK`** with **NEW-FAIL 0** and **NEW-SKIP 0** (and no ERROR). The 16 registered known-skips still have no result; the 26 KNOWN-RED are the registered ones.

## How to read it (when the job ends)
- Log: `$SCRATCH/tmp/l5_t34/suite_tree_head/logs/check/full-slurm-11786596.log` (pytest log `full-<ts>.log` beside it).
- Final classification: `grep -E 'check\[full\]|KNOWN-RED|NEW-FAIL|NEW-SKIP|pytest:' $SCRATCH/tmp/l5_t34/suite_tree_head/logs/check/full-slurm-11786596.log; sacct -j 11786596 -X -o JobID,State,ExitCode,Elapsed,NNodes,NodeList,AllocTRES%40`
- In-job proof: `tail -6 logs/l5_twoway/t34/head/suite_import_proof.txt` (aeroelast and _aeroelast from the clone's src, `.so` md5 8d1ae33a, `command -v git`). If git was not visible the session ends at once with pytest exit code 3.
- Expect ~5.75 h once started (attempt 4: 05:45:05).
