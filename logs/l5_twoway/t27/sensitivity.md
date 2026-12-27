# L5 T27: twist feedback 0 (11781411) minus reference (11780239)

Mesh of every number: merged gmsh N20 (the coupling mesh and shell of the reference; see README), same snapshot, K_G key false, 1e-6, structural velocity on, one rigid twin (`logs/l5_twoway/t23/rigid_cone_N20_t23.json`).
Single change: `bem.twist_feedback_scale` 1 -> 0 (only the elastic section rotation fed to the BEM is scaled). Difference = run MINUS reference; % of |reference|, pp for the deltas.

| quantity | run (scale 0) | reference (scale 1) | run - reference | % of ref (pp for deltas) | OpenFAST SONATA |
|---|---|---|---|---|---|
| power MW (last rev mean) | +15.81519 | +15.39780 | +0.41739 | +2.711 % | +15.3109 |
| torque MN m (last rev mean) | +19.97671 | +19.44949 | +0.52722 | +2.711 % | +19.3399 |
| thrust MN (last rev mean) | +2.49714 | +2.23615 | +0.26099 | +11.671 % | +2.1843 |
| flex-rigid power % of rigid | -0.09813 | -2.73472 | +2.63659 | +2.637 pp | -2.7261 |
| flex-rigid torque % | -0.09813 | -2.73472 | +2.63659 | +2.637 pp | -2.7170 |
| flex-rigid thrust % | +0.32842 | -10.15747 | +10.48589 | +10.486 pp | -11.7799 |
| tip flap m, axis read z 117 | +17.47047 | +14.19096 | +3.27951 | +23.110 % | +15.0352 |
| tip edge m, axis read z 117 (BD frame, - = toward LE) | -1.59894 | -1.43451 | -0.16443 | -11.462 % | -1.5665 |
| tip flap m, tip node (csv, mesh Y) | +17.35132 | +14.09537 | +3.25595 | +23.099 % | +15.0352 |
| tip edge m, tip node (csv, mesh X, + = toward LE) | +1.60371 | +1.43936 | +0.16435 | +11.419 % | -1.5665 |
| twist 0.6 R production deg | +0.00000 | -0.37884 | +0.37884 | +100.000 % | -0.9086 |
| twist 0.6 R rigid-slab deg | -0.21920 | -0.42279 | +0.20358 | +48.153 % | -0.9086 |
| twist 0.8 R production deg | +0.00000 | -2.14443 | +2.14443 | +100.000 % | -2.4085 |
| twist 0.8 R rigid-slab deg | -2.00974 | -2.36173 | +0.35199 | +14.904 % | -2.4085 |
| twist 0.95 R production deg | +0.00000 | -4.27023 | +4.27023 | +100.000 % | -3.6716 |
| twist 0.95 R rigid-slab deg | -4.78956 | -5.01725 | +0.22769 | +4.538 % | -3.6716 |
| tip strip (r 120.97) production elastic twist deg | +0.00000 | -4.01179 | +4.01179 | +100.000 % | +nan |

## Reading of the sensitivity (the numbers above, nothing else)

- flex-rigid power: reference -2.735 %, scale 0 -0.098 %, OpenFAST SONATA -2.726 %; the twist feedback accounts for -2.637 pp of the reference delta (96.4 % of it); gap to OpenFAST: reference -0.009 pp, scale 0 +2.628 pp.
- flex-rigid torque: reference -2.735 %, scale 0 -0.098 %, OpenFAST SONATA -2.717 %; the twist feedback accounts for -2.637 pp of the reference delta (96.4 % of it); gap to OpenFAST: reference -0.018 pp, scale 0 +2.619 pp.
- flex-rigid thrust: reference -10.157 %, scale 0 +0.328 %, OpenFAST SONATA -11.780 %; the twist feedback accounts for -10.486 pp of the reference delta (103.2 % of it); gap to OpenFAST: reference +1.622 pp, scale 0 +12.108 pp.
- Verdicts (S5 5 %, tool's): power_MW RED (ref PASS); torque_MNm RED (ref PASS); thrust_MN RED (ref RED) for the flex-rigid deltas.

## Health (logs/l5_twoway/t24/health.py)

| | run (scale 0) | reference |
|---|---|---|
| windows | 6000 | 6000 |
| t_end | 60 | 60 |
| nan_or_inf_cells | 0 | 0 |
| maxU_growth_last5s_over_prev5s | 0.993302 | 0.999348 |
| tip_flap_pk_pk_last_rev_m | 0.51496 | 0.22652 |
| power_drift_last_vs_prev_rev | -1.42706e-06 | -4.41687e-08 |
| thrust_drift_last_vs_prev_rev | -3.88858e-07 | -3.60462e-08 |
| torque_drift_last_vs_prev_rev | -1.42735e-06 | -5.4394e-08 |
