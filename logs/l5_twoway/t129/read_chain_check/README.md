# T129 reading chain: dry validation (2026-12-26). NOT T129 RESULTS.

Nothing here reads a follower run. `--stand-in` / `STANDIN=true`: the finished dead-load partners `cut_n20-11800099`, `cut_n30-11800097` (T126) stand in for `fol_n20`, `fol_n30`, with T126's names in the gates.

Exercised
- `tools/l5tw_t129_read.py health --stand-in` on both partners: 7 gates PASS each, 10 s each (`health_fol_n*.out`, `fol_n*/gates.json`).
- `scripts/slurm/l5_t129_read.sbatch` STEP=read and STEP=nodal with `STANDIN=true`, run with bash on the login node (as T128's own read and nodal were), aeroelast imported from the T129 snapshot (IMPORT PROOF line): read 0:53, nodal 7:33 (N20 3:11) (`login_read.log`, `login_nodal.log`).
- `table --stand-in`: all product checks of `l5tw_t128_read.load_case` true; the 17 rows equal T128's `result.json` (max relative difference 8.9e-13, limit 1e-9), follower minus dead <= 2.5e-13, no class change, mesh statement equal, twin difference zero; the six predicted cells read MISS, as a zero shift must (`table.out`, `result.json`, `table.md`).
- Refusal on the real names while the runs are in flight: `ready` exit 6 and the job script exit 6 before any run is opened (`real_ready_refusal.out`, `real_sbatch_refusal.out`).
- 29 unit tests (`tests.out`).

Not exercised
- STEP=rigid: not run (sbatch refused, AssocMaxSubmitJobLimit); `rigid_n20.json`, `rigid_n30.json` here are COPIES of T128's twins, so the twin difference above is zero by construction.
- No step ran as a SLURM job on a compute node.
- Everything specific to a follower run: the T129 names in the gates on a real log, `health` on a real follower run, a twin with the two follower keys (`twin carries the load keys of the run`), a non-zero follower minus dead, a HIT, a class change, on real products.
