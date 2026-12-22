# REHEARSAL, NOT T107 RESULTS

Plumbing rehearsal of `tools/l5tw_t107_read.py` and `scripts/slurm/l5_t107_read.sbatch` on STORED products of run 11791380 (T68, `bem.deformed_load_direction` alone; not the T107 run, which was PENDING when this was made).
Every number here belongs to that run and to the stored T68 reads; none is a T107 result. G-P1..G-P4 FAIL in `read.md` on purpose of the rehearsal: that run has no `deformed_moment_axis` (the gates trigger).
Inputs: `logs/l5_twoway/t68/{long_follow,nodal_follow}` (stored), the run's own `bem_fsi_results`, a snapshot of HEAD 99584121 (`$SCRATCH/tmp/l5_t107_read/rehearsal_snap`, src identical to 8ee8b4ff).
Commands: `rehearse_heavy.out` (boxskin, replay, defc on the login node), `gates`, `read` as in `README_addendum1.md` section 4 with the run / long / nodal arguments changed.
