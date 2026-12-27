**Strip identity (lever split guard): max relative 1.881e-07 = FAILED against the pre-set 1e-9; recorded 1e-6 (recorded, not pre-set): PASS; reported only, not a refusal: it guards the lever split, not D1-D3.**

Consistency values (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = 0.000e+00; flexible power / (omega x blades x torque) - 1 = 8.872e-06.

# L5 T65: D1-D3 as the nodal resultants at the deformed positions (S5, user decision L169 b), run ring_n20-11800098

D = 100 (flexible - rigid) / rigid, flexible and rigid twin in the SAME definition. Error = 100 (ours / reference - 1), band 5 % (`l5tw_t5_core.verdict`, unchanged), margin = 5 - |error| in pp of error. stored = OpenFAST t3 flex / rigid at DT 0.01; q0 = artefact-free Richardson value of T44 (loose = ModCoupling 1 corroboration).

| id | definition | ours (pp) | stored ref | error vs stored | verdict | q0 ref | error vs q0 | verdict | margin to band (q0) | loose error / verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | nodal at X+U (reported) | -4.0984 | -2.7261 | +50.340 % | RED | -3.9618 | +3.446 % | PASS | +1.554 pp | +3.462 % PASS |
| D1 | CCBlade integral (diagnostic) | -3.5186 | -2.7261 | +29.074 % | RED | -3.9618 | -11.187 % | RED | -6.187 pp | -11.173 % RED |
| D2 | nodal at X+U (reported) | -4.0975 | -2.7170 | +50.810 % | RED | -3.9618 | +3.425 % | PASS | +1.575 pp | +3.441 % PASS |
| D2 | CCBlade integral (diagnostic) | -3.5186 | -2.7170 | +29.505 % | RED | -3.9618 | -11.186 % | RED | -6.186 pp | -11.173 % RED |
| D3 | nodal at X+U (reported) | -10.6817 | -11.7799 | -9.322 % | RED | -12.1715 | -12.240 % | RED | -7.240 pp | -12.247 % RED |
| D3 | CCBlade integral (diagnostic) | -10.2078 | -11.7799 | -13.345 % | RED | -12.1715 | -16.133 % | RED | -11.133 pp | -16.141 % RED |

## Values (rotor, last-revolution mean; rigid = 24-azimuth twin)

| definition | side | power (MW) | torque (MN m) | thrust (MN) |
|---|---|---|---|---|
| nodal | flex | 15.180561 | 19.175260 | 2.223107 |
| nodal | rigid | 15.829302 | 19.994537 | 2.488972 |
| ccb | flex | 15.273696 | 19.292731 | 2.234893 |
| ccb | rigid | 15.830721 | 19.996330 | 2.488962 |

Revisions: {"tools": "0c821d7f", "tools_dirty_files": [], "src_of_the_run_and_rigid_twin": "HEAD 137b3dffb5d8646999192372d2905574e3c92592", "imported_by_measure": "/scratch/leahk/eduardo.donestevez/tmp/l5_t126/snap/src/aeroelast/__init__.py", "imported_by_flex": "/scratch/leahk/eduardo.donestevez/tmp/l5_t126/snap/src/aeroelast/__init__.py"}

Gates: {"G1prime_flexible": {"max_torque_rel": 4.983775703237825e-08, "max_thrust_rel": 6.080425352106289e-08, "pass": true}, "R_rigid_ccblade_vs_stored_twin": {"thrust_rel": 0.0, "torque_rel": 0.0, "pass": true}, "N_rigid_nodal_vs_ccblade": {"thrust_rel": 4.217083296120805e-06, "torque_rel": -8.965008215633397e-05, "pass": true}, "omega_rigid": 0.0, "strip_torque_nodal_weights": {"max_rel": 1.881486044741365e-07, "limit": 1e-06, "pass": true, "preset_limit": 1e-09, "preset_pass": false}, "flex_power_over_omega_blades_torque": 8.871516300135163e-06}

CCBlade column against the existing table (`l5tw_t47_rebase.build_rows`): {"D1": {"ours_rel": 1.9984014443252818e-15, "rel_stored_diff": 2.4513724383723456e-13, "rel_q0_diff": 1.6697754290362354e-13, "verdicts_equal": true}, "D2": {"ours_rel": 3.774758283725532e-15, "rel_stored_diff": 4.902744876744691e-13, "rel_q0_diff": 3.3217872896784684e-13, "verdicts_equal": true}, "D3": {"ours_rel": 6.661338147750939e-16, "rel_stored_diff": 5.5067062021407764e-14, "rel_q0_diff": 6.750155989720952e-14, "verdicts_equal": true}, "pass": true}
