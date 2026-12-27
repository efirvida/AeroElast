# L5 T27: twist feedback 0 (11781411) minus reference (11780239)

Mesh of every number: merged gmsh N20 (the coupling mesh and shell of the reference; see README), same snapshot, K_G key false, 1e-6, structural velocity on, one rigid twin (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`).
Single change: `bem.twist_feedback_scale` 1 -> 0 (only the elastic section rotation fed to the BEM is scaled). Difference = run MINUS reference; % of |reference|, pp for the deltas.

| quantity | run (scale 0) | reference (scale 1) | run - reference | % of ref (pp for deltas) | OpenFAST SONATA |
|---|---|---|---|---|---|
| power MW (last rev mean) | +15.39780 | +15.39780 | +0.00000 | +0.000 % | +15.3109 |
| torque MN m (last rev mean) | +19.44949 | +19.44949 | +0.00000 | +0.000 % | +19.3399 |
| thrust MN (last rev mean) | +2.23615 | +2.23615 | +0.00000 | +0.000 % | +2.1843 |
| flex-rigid power % of rigid | -2.73472 | -2.73472 | +0.00000 | +0.000 pp | -2.7261 |
| flex-rigid torque % | -2.73472 | -2.73472 | +0.00000 | +0.000 pp | -2.7170 |
| flex-rigid thrust % | -10.15747 | -10.15747 | +0.00000 | +0.000 pp | -11.7799 |
| tip flap m, axis read z 117 | +14.19096 | +14.19096 | +0.00000 | +0.000 % | +15.0352 |
| tip edge m, axis read z 117 (BD frame, - = toward LE) | -1.43451 | -1.43451 | +0.00000 | +0.000 % | -1.5665 |
| tip flap m, tip node (csv, mesh Y) | +14.09537 | +14.09537 | +0.00000 | +0.000 % | +15.0352 |
| tip edge m, tip node (csv, mesh X, + = toward LE) | +1.43936 | +1.43936 | +0.00000 | +0.000 % | -1.5665 |
| twist 0.6 R production deg | -0.37884 | -0.37884 | +0.00000 | +0.000 % | -0.9086 |
| twist 0.6 R rigid-slab deg | -0.42279 | -0.42279 | +0.00000 | +0.000 % | -0.9086 |
| twist 0.8 R production deg | -2.14443 | -2.14443 | +0.00000 | +0.000 % | -2.4085 |
| twist 0.8 R rigid-slab deg | -2.36173 | -2.36173 | +0.00000 | +0.000 % | -2.4085 |
| twist 0.95 R production deg | -4.27023 | -4.27023 | +0.00000 | +0.000 % | -3.6716 |
| twist 0.95 R rigid-slab deg | -5.01725 | -5.01725 | +0.00000 | +0.000 % | -3.6716 |
| tip strip (r 120.97) production elastic twist deg | -4.01179 | -4.01179 | +0.00000 | +0.000 % | +nan |

## Reading of the sensitivity (the numbers above, nothing else)

- flex-rigid power: reference -2.735 %, scale 0 -2.735 %, OpenFAST SONATA -2.726 %; the twist feedback accounts for +0.000 pp of the reference delta (-0.0 % of it); gap to OpenFAST: reference -0.009 pp, scale 0 -0.009 pp.
- flex-rigid torque: reference -2.735 %, scale 0 -2.735 %, OpenFAST SONATA -2.717 %; the twist feedback accounts for +0.000 pp of the reference delta (-0.0 % of it); gap to OpenFAST: reference -0.018 pp, scale 0 -0.018 pp.
- flex-rigid thrust: reference -10.157 %, scale 0 -10.157 %, OpenFAST SONATA -11.780 %; the twist feedback accounts for +0.000 pp of the reference delta (-0.0 % of it); gap to OpenFAST: reference +1.622 pp, scale 0 +1.622 pp.
- Verdicts (S5 5 %, tool's): power_MW PASS (ref PASS); torque_MNm PASS (ref PASS); thrust_MN RED (ref RED) for the flex-rigid deltas.

## Health (logs/l5_twoway/t24/health.py)

| | run (scale 0) | reference |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.999348 | 0.999348 |
| tip_flap_pk_pk_last_rev_m | 0.22652 | 0.22652 |
| power_drift_last_vs_prev_rev | -4.41687e-08 | -4.41687e-08 |
| thrust_drift_last_vs_prev_rev | -3.60462e-08 | -3.60462e-08 |
| torque_drift_last_vs_prev_rev | -5.4394e-08 | -5.4394e-08 |
