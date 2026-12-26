**Strip identity (lever split guard): max relative 5.916e-07 = FAILED against the pre-set 1e-9; recorded 1e-6 (recorded, not pre-set): PASS; reported only, not a refusal: it guards the lever split, not D1-D3.**

Consistency values (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = 0.000e+00; flexible power / (omega x blades x torque) - 1 = 9.709e-06.

# L5 T65: D1-D3 as the nodal resultants at the deformed positions (S5, user decision L169 b), run fol_n20-11800866

D = 100 (flexible - rigid) / rigid, flexible and rigid twin in the SAME definition. Error = 100 (ours / reference - 1), band 5 % (`l5tw_t5_core.verdict`, unchanged), margin = 5 - |error| in pp of error. stored = OpenFAST t3 flex / rigid at DT 0.01; q0 = artefact-free Richardson value of T44 (loose = ModCoupling 1 corroboration).

| id | definition | ours (pp) | stored ref | error vs stored | verdict | q0 ref | error vs q0 | verdict | margin to band (q0) | loose error / verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | nodal at X+U (reported) | -2.4875 | -2.7261 | -8.750 % | RED | -3.9618 | -37.213 % | RED | -32.213 pp | -37.203 % RED |
| D1 | CCBlade integral (diagnostic) | -3.2473 | -2.7261 | +19.120 % | RED | -3.9618 | -18.036 % | RED | -13.036 pp | -18.024 % RED |
| D2 | nodal at X+U (reported) | -2.4866 | -2.7170 | -8.481 % | RED | -3.9618 | -37.236 % | RED | -32.236 pp | -37.227 % RED |
| D2 | CCBlade integral (diagnostic) | -3.2473 | -2.7170 | +19.517 % | RED | -3.9618 | -18.036 % | RED | -13.036 pp | -18.024 % RED |
| D3 | nodal at X+U (reported) | -9.9105 | -11.7799 | -15.869 % | RED | -12.1715 | -18.576 % | RED | -13.576 pp | -18.583 % RED |
| D3 | CCBlade integral (diagnostic) | -9.9081 | -11.7799 | -15.890 % | RED | -12.1715 | -18.596 % | RED | -13.596 pp | -18.603 % RED |

## Values (rotor, last-revolution mean; rigid = 24-azimuth twin)

| definition | side | power (MW) | torque (MN m) | thrust (MN) |
|---|---|---|---|---|
| nodal | flex | 15.461898 | 19.530646 | 2.242303 |
| nodal | rigid | 15.856328 | 20.028675 | 2.488972 |
| ccb | flex | 15.316656 | 19.346997 | 2.242353 |
| ccb | rigid | 15.830721 | 19.996330 | 2.488962 |

Revisions: {"tools": "52194b7e", "tools_dirty_files": [], "src_of_the_run_and_rigid_twin": "HEAD 137b3dffb5d8646999192372d2905574e3c92592\nCASES 9c05e6207822de7ced3917d6b2822b7d92dd73c2", "imported_by_measure": "/scratch/leahk/eduardo.donestevez/tmp/l5_t129/snap/src/aeroelast/__init__.py", "imported_by_flex": "/scratch/leahk/eduardo.donestevez/tmp/l5_t129/snap/src/aeroelast/__init__.py"}

Gates: {"G1prime_flexible": {"max_torque_rel": 6.091760984539007e-08, "max_thrust_rel": 6.345064118562505e-08, "pass": true}, "R_rigid_ccblade_vs_stored_twin": {"thrust_rel": 0.0, "torque_rel": 0.0, "pass": true}, "N_rigid_nodal_vs_ccblade": {"thrust_rel": 4.217083296120805e-06, "torque_rel": 0.0016175496881623008, "pass": true}, "omega_rigid": 0.0, "strip_torque_nodal_weights": {"max_rel": 5.916043142040195e-07, "limit": 1e-06, "pass": true, "preset_limit": 1e-09, "preset_pass": false}, "flex_power_over_omega_blades_torque": 9.708992455892407e-06}

CCBlade column against the existing table (`l5tw_t47_rebase.build_rows`): {"D1": {"ours_rel": 2.4424906541753444e-15, "rel_stored_diff": 2.913225216616411e-13, "rel_q0_diff": 2.0250467969162855e-13, "verdicts_equal": true}, "D2": {"ours_rel": 6.661338147750939e-16, "rel_stored_diff": 6.750155989720952e-14, "rel_q0_diff": 5.684341886080802e-14, "verdicts_equal": true}, "D3": {"ours_rel": 3.3306690738754696e-16, "rel_stored_diff": 2.3092638912203256e-14, "rel_q0_diff": 3.197442310920451e-14, "verdicts_equal": true}, "pass": true}
