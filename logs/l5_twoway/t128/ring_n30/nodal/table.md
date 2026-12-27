**Strip identity (lever split guard): max relative 1.279e-06 = FAILED against the pre-set 1e-9; recorded 1e-6 (recorded, not pre-set): FAILED; reported only, not a refusal: it guards the lever split, not D1-D3; the lever block is NOT to be read as a result (exceeds the recorded 1e-6).**

Consistency values (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = 0.000e+00; flexible power / (omega x blades x torque) - 1 = 7.868e-06.

# L5 T65: D1-D3 as the nodal resultants at the deformed positions (S5, user decision L169 b), run ring_n30-11800096

D = 100 (flexible - rigid) / rigid, flexible and rigid twin in the SAME definition. Error = 100 (ours / reference - 1), band 5 % (`l5tw_t5_core.verdict`, unchanged), margin = 5 - |error| in pp of error. stored = OpenFAST t3 flex / rigid at DT 0.01; q0 = artefact-free Richardson value of T44 (loose = ModCoupling 1 corroboration).

| id | definition | ours (pp) | stored ref | error vs stored | verdict | q0 ref | error vs q0 | verdict | margin to band (q0) | loose error / verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | nodal at X+U (reported) | -4.1065 | -2.7261 | +50.640 % | RED | -3.9618 | +3.652 % | PASS | +1.348 pp | +3.668 % PASS |
| D1 | CCBlade integral (diagnostic) | -3.5283 | -2.7261 | +29.430 % | RED | -3.9618 | -10.942 % | RED | -5.942 pp | -10.928 % RED |
| D2 | nodal at X+U (reported) | -4.1058 | -2.7170 | +51.114 % | RED | -3.9618 | +3.633 % | PASS | +1.367 pp | +3.649 % PASS |
| D2 | CCBlade integral (diagnostic) | -3.5283 | -2.7170 | +29.861 % | RED | -3.9618 | -10.942 % | RED | -5.942 pp | -10.928 % RED |
| D3 | nodal at X+U (reported) | -10.7202 | -11.7799 | -8.996 % | RED | -12.1715 | -11.924 % | RED | -6.924 pp | -11.932 % RED |
| D3 | CCBlade integral (diagnostic) | -10.2396 | -11.7799 | -13.075 % | RED | -12.1715 | -15.872 % | RED | -10.872 pp | -15.879 % RED |

## Values (rotor, last-revolution mean; rigid = 24-azimuth twin)

| definition | side | power (MW) | torque (MN m) | thrust (MN) |
|---|---|---|---|---|
| nodal | flex | 15.180241 | 19.174837 | 2.222150 |
| nodal | rigid | 15.830315 | 19.995817 | 2.488972 |
| ccb | flex | 15.272162 | 19.290794 | 2.234101 |
| ccb | rigid | 15.830721 | 19.996330 | 2.488962 |

Revisions: {"tools": "0c821d7f", "tools_dirty_files": [], "src_of_the_run_and_rigid_twin": "HEAD 137b3dffb5d8646999192372d2905574e3c92592", "imported_by_measure": "/scratch/leahk/eduardo.donestevez/tmp/l5_t126/snap/src/aeroelast/__init__.py", "imported_by_flex": "/scratch/leahk/eduardo.donestevez/tmp/l5_t126/snap/src/aeroelast/__init__.py"}

Gates: {"G1prime_flexible": {"max_torque_rel": 5.2544071982296714e-08, "max_thrust_rel": 5.0099565385153255e-08, "pass": true}, "R_rigid_ccblade_vs_stored_twin": {"thrust_rel": 0.0, "torque_rel": 0.0, "pass": true}, "N_rigid_nodal_vs_ccblade": {"thrust_rel": 4.217083295676716e-06, "torque_rel": -2.5632256492880146e-05, "pass": true}, "omega_rigid": 0.0, "strip_torque_nodal_weights": {"max_rel": 1.2792045632759041e-06, "limit": 1e-06, "pass": false, "preset_limit": 1e-09, "preset_pass": false}, "flex_power_over_omega_blades_torque": 7.86846791955842e-06}

CCBlade column against the existing table (`l5tw_t47_rebase.build_rows`): {"D1": {"ours_rel": 2.4424906541753444e-15, "rel_stored_diff": 3.126388037344441e-13, "rel_q0_diff": 2.0961010704922955e-13, "verdicts_equal": true}, "D2": {"ours_rel": 3.3306690738754696e-16, "rel_stored_diff": 4.263256414560601e-14, "rel_q0_diff": 3.197442310920451e-14, "verdicts_equal": true}, "D3": {"ours_rel": 0.0, "rel_stored_diff": 0.0, "rel_q0_diff": 0.0, "verdicts_equal": true}, "pass": true}
