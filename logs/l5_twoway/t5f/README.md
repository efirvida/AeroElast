# L5 two-way T5f (odd/tasks/l5-two-way.md T5f, S5 S6; L29-L31) - artefacts

Runs (all COMPLETED, 6000 windows, 60 s, dt 0.01 s, 7.56 rpm, 10.59 m/s, tilt -6 / precone -4, tower off, min-norm loads; `GmshBladeMesh chord_divisions 20|30 span_aspect 1 min_band_elements 2 min_band_fraction 1 skin_reference mid`, no env override):

| run | SLURM | elapsed | run dir | coupling mesh | cone_structure / write_vtu |
|---|---|---|---|---|---|
| coned N20 | 11774343 | 2h16m52 | `$SCRATCH/l5_twoway/t5f/n20-11774343` | 33091 nodes / 33119 elements | true / false |
| coned N30 | 11774344 | 3h09m17 | `$SCRATCH/l5_twoway/t5f/n30-11774344` | 70681 / 70722 | true / false |
| straight, K_G fix, N30 (T5e) | 11774345 | 3h45m57 | `$SCRATCH/l5_twoway/t5e/fix_n30-11774345` | 70681 / 70722 | unset (false) / false |
| cross-application, coned N20 | 11774869 (sequana_cpu_dev) | 9m32 | `cross_n20.json` | N20 | |

Source of the three runs: `$SCRATCH/tmp/l5_t5f/snap` = `git archive a4263fb9 src` + the write_vtu fix (16fd284e) + the K_G revolution-mean fix `.so` (589508f9). The cross-application uses the same snapshot.
The quota-killed `n20-11774087`, `n30-11774088` (L30) are not used; `rigid_cone_N20.json` was produced from the yaml of `n20-11774087`, which differs from the 11774343 yaml only by the blade_file path (worktree).
The rigid twin is BEM-only (zero displacement, 53 strips, azimuth-averaged `rotor.evaluate`) and identical to the straight T5 `rigid_N20.json` to all digits: it does not depend on the structure mesh or on `cone_structure`, so one record serves N20 and N30.

## Means
The T5f cases write no per-window nodal fields (`output.write_vtu: false`). Integral means (power, torque, thrust, tip displacement, strip twist): per-window `bem_report.csv` / `bem_sectional.csv`, last whole revolution (tools/l5tw_t5_report).
Nodal means (common-definition reads, cross-application loads): the solid's own `results/<t>/fields.vtu` every 2 s, snapshots 54, 56, 58, 60 s (4 snapshots = the last revolution, phase step 0.252 rev); points = reference + U, `F_AERO` is inertial and is rotated back with the `rotor_performance.csv` angle.
Sampling error on the per-window tip displacement (snapshot mean vs whole-revolution mean): <= 0.005 % on X, Y, Z (N20, N30 and the straight N30).

```bash
scripts/aeroenv.sh python tools/l5tw_t5f_core.py $SCRATCH/l5_twoway/t5f/n20-11774343 $SCRATCH/l5_twoway/t5f/n20_means.npz     # and n30-11774344 -> n30_means.npz, t5e/fix_n30-11774345 -> t5e/fix_n30_means.npz
sbatch --partition=sequana_cpu_dev --job-name=t5f_cross scripts/slurm/l5_t5f_cross.sbatch
scripts/aeroenv.sh python tools/l5tw_t5f_report.py --out logs/l5_twoway/t5f/report --run n20=<n20 dir> --run n30=<n30 dir> --means n20=<npz> --means n30=<npz> \
    --rigid logs/l5_twoway/t5f/rigid_cone_N20.json --cross logs/l5_twoway/t5f/cross_n20.json --straight-run fix30=<t5e fix_n30 dir> --straight-means fix30=<npz> --t5-report logs/l5_twoway/t5/report.json
```

Report: `report.md` / `report.json`. The T5e straight fixed N20 (11774071) was killed by the quota (L30): the K_G-fix before/after on the straight configuration is read against the T5 runs of L27 (K_G from the start-up transient; T5 N30 cut at 56.4 s).
