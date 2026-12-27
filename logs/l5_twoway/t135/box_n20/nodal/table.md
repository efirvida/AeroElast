**Strip identity (lever split guard): max relative 9.334e-07 = FAILED against the pre-set 1e-9; recorded 1e-6 (recorded, not pre-set): PASS; reported only, not a refusal: it guards the lever split, not D1-D3.**

Consistency values (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = 0.000e+00; flexible power / (omega x blades x torque) - 1 = 9.744e-06.

# L5 T65: D1-D3 as the nodal resultants at the deformed positions (S5, user decision L169 b), run box_n20-11801338

D = 100 (flexible - rigid) / rigid, flexible and rigid twin in the SAME definition. Error = 100 (ours / reference - 1), band 5 % (`l5tw_t5_core.verdict`, unchanged), margin = 5 - |error| in pp of error. stored = OpenFAST t3 flex / rigid at DT 0.01; q0 = artefact-free Richardson value of T44 (loose = ModCoupling 1 corroboration).

| id | definition | ours (pp) | stored ref | error vs stored | verdict | q0 ref | error vs q0 | verdict | margin to band (q0) | loose error / verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | nodal at X+U (reported) | -3.1116 | -2.7261 | +14.145 % | RED | -3.9618 | -21.459 % | RED | -16.459 pp | -21.447 % RED |
| D1 | CCBlade integral (diagnostic) | -2.5031 | -2.7261 | -8.178 % | RED | -3.9618 | -36.819 % | RED | -31.819 pp | -36.809 % RED |
| D2 | nodal at X+U (reported) | -3.1107 | -2.7170 | +14.491 % | RED | -3.9618 | -21.483 % | RED | -16.483 pp | -21.471 % RED |
| D2 | CCBlade integral (diagnostic) | -2.5031 | -2.7170 | -7.872 % | RED | -3.9618 | -36.819 % | RED | -31.819 pp | -36.809 % RED |
| D3 | nodal at X+U (reported) | -8.7817 | -11.7799 | -25.452 % | RED | -12.1715 | -27.851 % | RED | -22.851 pp | -27.857 % RED |
| D3 | CCBlade integral (diagnostic) | -8.3606 | -11.7799 | -29.027 % | RED | -12.1715 | -31.310 % | RED | -26.310 pp | -31.316 % RED |

## Values (rotor, last-revolution mean; rigid = 24-azimuth twin)

| definition | side | power (MW) | torque (MN m) | thrust (MN) |
|---|---|---|---|---|
| nodal | flex | 15.336750 | 19.372566 | 2.270399 |
| nodal | rigid | 15.829302 | 19.994537 | 2.488972 |
| ccb | flex | 15.434458 | 19.495797 | 2.280871 |
| ccb | rigid | 15.830721 | 19.996330 | 2.488962 |

Revisions: {"tools": "f71339f2", "tools_dirty_files": [], "src_of_the_run_and_rigid_twin": "HEAD 137b3dffb5d8646999192372d2905574e3c92592\nCASES ccc82221b1c1507c22fc5e8bc259999b7f02206f", "imported_by_measure": "/scratch/leahk/eduardo.donestevez/tmp/l5_t135/snap/src/aeroelast/__init__.py", "imported_by_flex": "/scratch/leahk/eduardo.donestevez/tmp/l5_t135/snap/src/aeroelast/__init__.py"}

Gates: {"G1prime_flexible": {"max_torque_rel": 6.893243742478461e-08, "max_thrust_rel": 6.584124501163302e-08, "pass": true}, "R_rigid_ccblade_vs_stored_twin": {"thrust_rel": 0.0, "torque_rel": 0.0, "pass": true}, "N_rigid_nodal_vs_ccblade": {"thrust_rel": 4.217083296120805e-06, "torque_rel": -8.965008215089387e-05, "pass": true}, "omega_rigid": 0.0, "strip_torque_nodal_weights": {"max_rel": 9.334350528078517e-07, "limit": 1e-06, "pass": true, "preset_limit": 1e-09, "preset_pass": false}, "flex_power_over_omega_blades_torque": 9.743651944282838e-06}

CCBlade column against the existing table (`l5tw_t47_rebase.build_rows`): {"D1": {"ours_rel": 5.10702591327572e-15, "rel_stored_diff": 4.778399897986674e-13, "rel_q0_diff": 3.339550858072471e-13, "verdicts_equal": true}, "D2": {"ours_rel": 0.0, "rel_stored_diff": 0.0, "rel_q0_diff": 0.0, "verdicts_equal": true}, "D3": {"ours_rel": 6.661338147750939e-16, "rel_stored_diff": 4.618527782440651e-14, "rel_q0_diff": 4.263256414560601e-14, "verdicts_equal": true}, "pass": true}
