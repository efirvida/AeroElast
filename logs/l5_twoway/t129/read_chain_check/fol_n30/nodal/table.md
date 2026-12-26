**Strip identity (lever split guard): max relative 1.357e-06 = FAILED against the pre-set 1e-9; recorded 1e-6 (recorded, not pre-set): FAILED; reported only, not a refusal: it guards the lever split, not D1-D3; the lever block is NOT to be read as a result (exceeds the recorded 1e-6).**

Consistency values (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = 0.000e+00; flexible power / (omega x blades x torque) - 1 = 9.023e-06.

# L5 T65: D1-D3 as the nodal resultants at the deformed positions (S5, user decision L169 b), run cut_n30-11800097

D = 100 (flexible - rigid) / rigid, flexible and rigid twin in the SAME definition. Error = 100 (ours / reference - 1), band 5 % (`l5tw_t5_core.verdict`, unchanged), margin = 5 - |error| in pp of error. stored = OpenFAST t3 flex / rigid at DT 0.01; q0 = artefact-free Richardson value of T44 (loose = ModCoupling 1 corroboration).

| id | definition | ours (pp) | stored ref | error vs stored | verdict | q0 ref | error vs q0 | verdict | margin to band (q0) | loose error / verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | nodal at X+U (reported) | -4.1225 | -2.7261 | +51.226 % | RED | -3.9618 | +4.056 % | PASS | +0.944 pp | +4.072 % PASS |
| D1 | CCBlade integral (diagnostic) | -3.5447 | -2.7261 | +30.032 % | RED | -3.9618 | -10.528 % | RED | -5.528 pp | -10.514 % RED |
| D2 | nodal at X+U (reported) | -4.1216 | -2.7170 | +51.698 % | RED | -3.9618 | +4.034 % | PASS | +0.966 pp | +4.050 % PASS |
| D2 | CCBlade integral (diagnostic) | -3.5447 | -2.7170 | +30.465 % | RED | -3.9618 | -10.528 % | RED | -5.528 pp | -10.514 % RED |
| D3 | nodal at X+U (reported) | -10.7555 | -11.7799 | -8.696 % | RED | -12.1715 | -11.633 % | RED | -6.633 pp | -11.641 % RED |
| D3 | CCBlade integral (diagnostic) | -10.2740 | -11.7799 | -12.783 % | RED | -12.1715 | -15.589 % | RED | -10.589 pp | -15.597 % RED |

## Values (rotor, last-revolution mean; rigid = 24-azimuth twin)

| definition | side | power (MW) | torque (MN m) | thrust (MN) |
|---|---|---|---|---|
| nodal | flex | 15.177710 | 19.171662 | 2.221271 |
| nodal | rigid | 15.830315 | 19.995817 | 2.488972 |
| ccb | flex | 15.269564 | 19.287512 | 2.233245 |
| ccb | rigid | 15.830721 | 19.996330 | 2.488962 |

Revisions: {"tools": "0a3a9927", "tools_dirty_files": [], "src_of_the_run_and_rigid_twin": "HEAD 137b3dffb5d8646999192372d2905574e3c92592\nCASES 9c05e6207822de7ced3917d6b2822b7d92dd73c2", "imported_by_measure": "/scratch/leahk/eduardo.donestevez/tmp/l5_t129/snap/src/aeroelast/__init__.py", "imported_by_flex": "/scratch/leahk/eduardo.donestevez/tmp/l5_t129/snap/src/aeroelast/__init__.py"}

Gates: {"G1prime_flexible": {"max_torque_rel": 6.65584098946681e-08, "max_thrust_rel": 4.489822169606583e-08, "pass": true}, "R_rigid_ccblade_vs_stored_twin": {"thrust_rel": 0.0, "torque_rel": 0.0, "pass": true}, "N_rigid_nodal_vs_ccblade": {"thrust_rel": 4.217083296120805e-06, "torque_rel": -2.5632256493213212e-05, "pass": true}, "omega_rigid": 0.0, "strip_torque_nodal_weights": {"max_rel": 1.3566021433986108e-06, "limit": 1e-06, "pass": false, "preset_limit": 1e-09, "preset_pass": false}, "flex_power_over_omega_blades_torque": 9.02280774117692e-06}

CCBlade column against the existing table (`l5tw_t47_rebase.build_rows`): {"D1": {"ours_rel": 6.661338147750939e-16, "rel_stored_diff": 8.881784197001252e-14, "rel_q0_diff": 5.684341886080802e-14, "verdicts_equal": true}, "D2": {"ours_rel": 3.3306690738754696e-15, "rel_stored_diff": 4.192202140984591e-13, "rel_q0_diff": 2.8954616482224083e-13, "verdicts_equal": true}, "D3": {"ours_rel": 1.9984014443252818e-15, "rel_stored_diff": 1.6697754290362354e-13, "rel_q0_diff": 1.6697754290362354e-13, "verdicts_equal": true}, "pass": true}
