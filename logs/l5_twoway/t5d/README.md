# L5 two-way T5d (odd/tasks/l5-two-way.md S5 S2, L27): flap / edge / twist diagnosis

Mesh: gmsh N20 AR 1 mid (38485 nodes, coupling 33091), the T5 run `$SCRATCH/l5_twoway/t5/n20-11773760` (min-norm, frozen src d413157e), last whole revolution 52.07-60.00 s (794 windows).
Mesh evidence (rule 9): flap, edge, W converged at N20 (l5-two-way L7); the twist read is not (band 0.18 deg wall-flow / 0.06 deg min-norm at r/R 0.95); N30 diverged (T5e), so no N30 cross-application.

| step | tool | output | where it ran |
|---|---|---|---|
| mean fields (Force, Displacement, strips) of the settled revolution | `tools/l5tw_t5d_means.py` | `$SCRATCH/l5_twoway/t5d/n20_means.npz` (`means_n20.log`) | login |
| OpenFAST SONATA flexible rerun with AeroDyn `Mm, Cl, Cd, Cm, Theta, Phi, Curve` | `openfast run.fst` in `$SCRATCH/l5_twoway/t5d/of_flex` (T3 deck, only AeroDyn15.dat OutList changed; means reproduce T3: P 15.311 MW, thrust 2.1843 MN, torque 19.340 MN m, tip flap 15.035 m) | `run.out` | login (132 CPU-s) |
| definitions, common definition, spanwise loads | `tools/l5tw_t5d_defs.py` | `defs.json`, `defs.md` | login |
| cross-application (loads x structures) | `tools/l5tw_t5d_cross.py`, `scripts/slurm/l5_t5d_cross.sbatch` | `cross_bd.json` (BeamDyn, login, 190 s), `cross_shell.json` (SLURM 11774053, 9.5 min, sequana_cpu) | login + SLURM |
| flexible-minus-rigid delta, our BEM on each field | `tools/l5tw_t5d_delta.py` | `delta.json`, `delta.md` | login |
| verdict tables | `tools/l5tw_t5d_report.py` | `report.json`, `report.md` | login |
| coned two-way T5 (the config fix): sbatch only, pilot 1 s | `scripts/slurm/l5_t5d_cone_run.sbatch` | `$SCRATCH/l5_twoway/t5d/<tag>-<jobid>` | SLURM |

Tests: `scripts/aeroenv.sh python -m pytest tools/tests/test_l5tw_t5d_core.py tools/tests/test_l5tw_t5d_cross.py -q` (23 passed).
Shell cross-application = the production linear rotating solve (K + K_G + K_SP, gravity off) plus the centrifugal load at the undeformed position, total displacement; straight = T5 config, coned = `cone_mesh(-4)` about the hub with the fibre span rotated (`bem.cone_structure`).
BeamDyn = SONATA blade (T3), L3 deck settings, rotating at 7.56 rpm, root coned by 0 / 4 deg (`l7c_cone_beamdyn.set_root_orientation`, T70 frame, point loads snapped to GLL nodes), scale 1 = nonlinear, 0.01 rescaled = linear.
