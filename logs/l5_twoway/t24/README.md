# L5 T24 (odd/tasks/l5-two-way.md T24, S5 S9, L66): cost and effect of `kg_use_deformed_coords` in the settled N20 two-way run

Twin pair, **same merged gmsh N20 mesh** (GmshBladeMesh chord_divisions 20, span_aspect 1, tip_cap True, web_min_thickness 0.001, skin_reference mid; coupling 33091 nodes / 33138 elements, shell 38485 nodes / 39667 elements; both logs):
- K_G deformed: `$SCRATCH/l5_twoway/t20/n20_sv_on-11778983` (T23), `kg_use_deformed_coords: true`, snapshot `$SCRATCH/tmp/l5_t20/snap` (uncommitted working tree on bfe30bb8, see its COMMIT).
- K_G reference: `$SCRATCH/l5_twoway/t24/n20_sv_kgu0-11779467`, `kg_use_deformed_coords: false`, snapshot `$SCRATCH/tmp/l5_t22/snap` (git archive 3d2c90af). Same `.so` md5 204e5b01a937683ea9ba9fd379116fb7 in both.
Both: structural velocity on, WF false, cone_structure true, deformed twist / radius / precurve on, 60 s = 6000 windows, 8 tasks on sequana_cpu.

## Twin check (generated `case/`)
`diff` of `case/fluid.yaml`, `case/solid.yaml`, `case/precice-config.xml`; nothing else in `case/`. Differences, all expected:
| file | difference |
|---|---|
| solid.yaml | `kg_use_deformed_coords: true` (11778983) vs `false` (11779467); `send_velocity_to_precice: true` explicit in 11778983, absent (default on since L62) in 11779467 |
| fluid.yaml | `structural_velocity: true` explicit in 11778983, absent (default true since L62) in 11779467 |
| precice-config.xml | one comment line (line 6: "Velocity is not exchanged" vs "Velocity (structural, Solid to Fluid) is exchanged ..."); the Velocity exchange lines themselves are identical |
Paths identical (generated in the same layout). Both logs: fluid `bem.structural_velocity on`, solid `interface velocity->preCICE ENABLED`; both print the same mesher line and 33091 / 33138.
Finding (the one thing that is not a key): the **snapshots differ** (T20 vs T22). `diff -r` of `src/` and `tools/l5tw_t5_cases/`: `core/config.py` (default of `send_velocity_to_precice` None vs False), `bem/fsi_participant.py` (docstring + `structural_velocity` default True vs False),
`fsi/rotor.py` (new `resolve_velocity_write_data`, same resolution), precice-config template (Velocity lines added); no numerical code differs, by reading the diffs (L65/T22 DRY diff said the same). Not proven by a repeat run.

## Files
| file | what |
|---|---|
| `table.md` (`compare.py`) | the requested table: K_G deformed vs reference, difference, OpenFAST SONATA [deck], S5 verdicts, S6 band column |
| `report.{md,json}` | `tools/l5tw_t5f_report.py` (unchanged) on 11779467 with the T23 rigid twin and the cross json |
| `n20_means.npz` | `tools/l5tw_t5f_core.py`: snapshots 54/56/58/60 s; sampling error of the snapshot mean on the tip displacement X +0.001 / Y +0.006 / Z +0.006 % |
| `cross_n20.json`, `t24-t24_cross-11779700.out` | cross-application on the run's own mesh (SLURM 11779700, 7.4 min) |
| `sampling_spread.json`, `t24-t24_spread-11779708.out` | axis / rigid-slab reads on the 4-snapshot groups ending 60 / 58 / 56 s; spread tip flap 0.0019 m, edge 0.0001, twist 0.0006 / 0.0015 / 0.0023 deg (T23: 0.0018 / 0.0001 / 0.0006 / 0.0015 / 0.0023) |
| `growth.{md,json}` | `logs/l5_twoway/t18/analyze.py` on both runs |
| `health.{py,json}`, `cost.{py,json}`, `early_identity.{py,out}` | health from bem_report.csv; solver cost; pre-rebuild divergence of the twins |

## Reproduce (repo root)
```
sbatch --partition=sequana_cpu_dev --job-name=t24_core   --export=ALL,STEP=core   scripts/slurm/l5_t24_cross.sbatch      # 11779697
sbatch --partition=sequana_cpu_dev --job-name=t24_cross  --export=ALL,STEP=cross  scripts/slurm/l5_t24_cross.sbatch      # 11779700 (needs core)
sbatch --partition=sequana_cpu_dev --job-name=t24_spread --export=ALL,STEP=spread scripts/slurm/l5_t24_cross.sbatch      # 11779708
sbatch --partition=sequana_cpu_dev --job-name=t24_report --export=ALL,STEP=report scripts/slurm/l5_t24_cross.sbatch      # 11779709 (needs core + cross)
A=$SCRATCH/l5_twoway/t20/n20_sv_on-11778983; B=$SCRATCH/l5_twoway/t24/n20_sv_kgu0-11779467
scripts/aeroenv.sh python -I logs/l5_twoway/t24/compare.py
scripts/aeroenv.sh python -I logs/l5_twoway/t18/analyze.py --md logs/l5_twoway/t24/growth.md --json logs/l5_twoway/t24/growth.json kgu_true=$A kgu_false=$B
scripts/aeroenv.sh python -I logs/l5_twoway/t24/health.py --json logs/l5_twoway/t24/health.json kgu_true=$A kgu_false=$B
scripts/aeroenv.sh python -I logs/l5_twoway/t24/cost.py --json logs/l5_twoway/t24/cost.json kgu_true=$A kgu_false=$B
scripts/aeroenv.sh python -I logs/l5_twoway/t24/early_identity.py $A $B
```
The rigid twin is `logs/l5_twoway/t23/rigid_cone_N20_t23.json` for both columns (the rigid BEM does not involve the structure or K_G; BEM-only, mesh-independent between these meshes, T23 record). No tool was changed. The submit limit (AssocMaxSubmitJobLimit) forced the four SLURM jobs one at a time.

## Health and cost
| | K_G deformed (11778983) | K_G reference (11779467) |
|---|---|---|
| windows / last time / NaN or inf cells in bem_report.csv | 6000 / 60.00 s / 0 | 6000 / 60.00 s / 0 |
| max-displacement growth last / previous 5 s | 0.9994 | 0.9994 |
| last vs previous revolution (794 windows) drift: power / thrust / torque | +6.6e-9 / -1.1e-8 / +9.1e-9 | +8.9e-8 / +3.8e-8 / +9.5e-8 |
| tip flap peak-to-peak, last revolution | 0.220 m | 0.226 m |
| growth sigma of the tip flap (analyze.py, 6-58.8 s) | -0.0043 +- 0.0044 /s, neutral | +0.0005 +- 0.0037 /s, neutral |
| tip flap frequency (whole / 1st / 2nd half) | 0.251 (0.215 / 0.255) Hz | 0.251 (0.216 / 0.255) Hz |
| K_G rebuilds (solid.log) | step 1 (def_ratio 4.8e-8), step 663 (def_ratio 1.0e-2, ||K_G||_F 1.994e8 -> 1.991e8) | step 1 only (K_G(u)=false) |
| elapsed (sacct, 8 tasks, sequana_cpu) | 3:36:02 on sdumont6049 | 3:28:33 on sdumont6147 |
| coupling iterations per window: mean / max (all 6000) | 4.039 / 20 | 4.031 / 12 |
| same, first 10 s / last revolution | 4.233 / 4.0 (max 4) | 4.183 / 4.0 (max 4) |
| total iterations, windows not converged | 24233, 0 | 24183, 0 |
Reading: the false run does what the key says (one build, no rebuild). The elapsed difference (-3.5 %) and the 2 min of fewer iterations (-0.2 %) are of the size of a node-to-node difference; there is no repeat, so no cost is attributed to the K_G rebuild (one extra K_G assembly and one refactorization per run).
Maximum iterations 20 vs 12 occur in the start-up; the settled windows need 4 in both.

## What the numbers show (one mesh N20, one operating point rated, 60 s, no N30 for either side yet)
- Both runs settle: periodic to < 1e-7 between revolutions, neutral growth, no NaN. Reference-coordinate K_G is stable here.
- Integral means: power / torque +0.33 %, thrust +0.47 % higher with K_G reference; both PASS S5 on both sides; inside the S6 1 % band.
- Flexible-minus-rigid (same rigid twin): power / torque -3.089 -> -2.767 %, thrust -10.593 -> -10.172 % of rigid; difference 0.321 pp (power, torque) and 0.421 pp (thrust), **outside the S6 delta band of 0.2 pp**. Against OpenFAST SONATA the
  power / torque delta becomes PASS (+1.5 / +1.9 % relative, 5 % band) from RED (+13.3 / +13.7 %); against the deck it stays RED (+12.1 / +12.5 %); thrust delta stays RED (-13.6 % vs SONATA).
- Tip flap / edge +0.69 / +0.81 % (inside 1 %); verdict unchanged (flap and edge RED vs SONATA; flap node PASS vs deck).
- Twist: production read +0.0078 / +0.0358 / +0.0444 deg (r/R 0.6 / 0.8 / 0.95), i.e. 2.0 / 1.6 / 1.03 % of the value, outside the 1 % band at all three radii (0.95 R marginally), and verdicts unchanged (RED, RED, RED); rigid-slab read 0.95 R moves 0.376 deg (7.0 %), 0.6 R 2.0 %, 0.8 R 1.8 % (PASS vs SONATA on both sides, the same coincidence of two errors of L65).
- Cross-application on the run's own mesh (chain OpenFAST - ours, tip flap gap): +0.852 m vs +0.949 m (K_G deformed): reference closure +0.460 both, load -0.408 vs -0.289, BeamDyn nl -0.337 vs -0.328, structure +1.137 vs +1.127, coupled-vs-static shell 0.000 vs -0.021. The structure split is unchanged; the change sits in the loads (the converged loads are different because the deformed state differs).

## What the numbers do NOT show
- No claim about which K_G is right physically, no default recommended. N30 is not run for either side: the 0.32 pp delta difference and the twist differences are measured at N20 only, and the S6 band (1 % / 0.2 pp) is the mesh band of the other quantity, not a measured K_G band.
- **Unexplained early divergence** (`early_identity.out`): the two runs agree exactly for windows 1-10, then differ at window 11 by 7e-9 (relative to the column max) and the difference grows to 1.5e-3 by window 600, **before step 663**, the only moment where the K_G(u) run differs in the K_G applied (step 1 builds are the same at def_ratio 4.8e-8). Candidate causes (numerical non-determinism of the parallel solve amplified by the start-up transient, or an early K_G(u)-only path) are not separated: no repeat of either run exists. The settled means differ by 0.3-0.8 %, far above the 1e-8 start, and both runs sit on a decaying (stable) attractor, which argues for a model effect after the rebuild, but a repeat of 11778983 or of 11779467 would give the run-to-run noise floor and is not done.
- A single rebuild: in the K_G(u) run the rebuild happened once (step 663, def_ratio 1.0e-2) and ||K_G||_F changed by 0.15 %; the 0.3 pp effect on the delta is large for that change, so a trigger-dependence of the deformed side (threshold `kg_deflection_rebuild_rel_high`, one rebuild only) is open.
- The wall time is a single measurement per side on different nodes.
