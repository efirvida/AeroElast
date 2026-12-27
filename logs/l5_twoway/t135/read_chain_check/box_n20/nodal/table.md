**Strip identity (lever split guard): max relative 1.119e-06 = FAILED against the pre-set 1e-9; recorded 1e-6 (recorded, not pre-set): FAILED; reported only, not a refusal: it guards the lever split, not D1-D3; the lever block is NOT to be read as a result (exceeds the recorded 1e-6).**

Consistency values (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = 0.000e+00; flexible power / (omega x blades x torque) - 1 = 8.271e-06.

# L5 T65: D1-D3 as the nodal resultants at the deformed positions (S5, user decision L169 b), run cut_n20-11800099

D = 100 (flexible - rigid) / rigid, flexible and rigid twin in the SAME definition. Error = 100 (ours / reference - 1), band 5 % (`l5tw_t5_core.verdict`, unchanged), margin = 5 - |error| in pp of error. stored = OpenFAST t3 flex / rigid at DT 0.01; q0 = artefact-free Richardson value of T44 (loose = ModCoupling 1 corroboration).

| id | definition | ours (pp) | stored ref | error vs stored | verdict | q0 ref | error vs q0 | verdict | margin to band (q0) | loose error / verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | nodal at X+U (reported) | -4.1406 | -2.7261 | +51.889 % | RED | -3.9618 | +4.512 % | PASS | +0.488 pp | +4.528 % PASS |
| D1 | CCBlade integral (diagnostic) | -3.5625 | -2.7261 | +30.684 % | RED | -3.9618 | -10.079 % | RED | -5.079 pp | -10.065 % RED |
| D2 | nodal at X+U (reported) | -4.1398 | -2.7170 | +52.366 % | RED | -3.9618 | +4.492 % | PASS | +0.508 pp | +4.508 % PASS |
| D2 | CCBlade integral (diagnostic) | -3.5625 | -2.7170 | +31.120 % | RED | -3.9618 | -10.079 % | RED | -5.079 pp | -10.065 % RED |
| D3 | nodal at X+U (reported) | -10.7929 | -11.7799 | -8.378 % | RED | -12.1715 | -11.326 % | RED | -6.326 pp | -11.334 % RED |
| D3 | CCBlade integral (diagnostic) | -10.3131 | -11.7799 | -12.452 % | RED | -12.1715 | -15.268 % | RED | -10.268 pp | -15.276 % RED |

## Values (rotor, last-revolution mean; rigid = 24-azimuth twin)

| definition | side | power (MW) | torque (MN m) | thrust (MN) |
|---|---|---|---|---|
| nodal | flex | 15.173878 | 19.166807 | 2.220339 |
| nodal | rigid | 15.829302 | 19.994537 | 2.488972 |
| ccb | flex | 15.266750 | 19.283957 | 2.232273 |
| ccb | rigid | 15.830721 | 19.996330 | 2.488962 |

Revisions: {"tools": "9dc05de5", "tools_dirty_files": [], "src_of_the_run_and_rigid_twin": "HEAD 137b3dffb5d8646999192372d2905574e3c92592\nCASES ccc82221b1c1507c22fc5e8bc259999b7f02206f", "imported_by_measure": "/scratch/leahk/eduardo.donestevez/tmp/l5_t135/snap/src/aeroelast/__init__.py", "imported_by_flex": "/scratch/leahk/eduardo.donestevez/tmp/l5_t135/snap/src/aeroelast/__init__.py"}

Gates: {"G1prime_flexible": {"max_torque_rel": 6.687406994831946e-08, "max_thrust_rel": 6.33419213746933e-08, "pass": true}, "R_rigid_ccblade_vs_stored_twin": {"thrust_rel": 0.0, "torque_rel": 0.0, "pass": true}, "N_rigid_nodal_vs_ccblade": {"thrust_rel": 4.217083296120805e-06, "torque_rel": -8.965008214978365e-05, "pass": true}, "omega_rigid": 0.0, "strip_torque_nodal_weights": {"max_rel": 1.1189753192919483e-06, "limit": 1e-06, "pass": false, "preset_limit": 1e-09, "preset_pass": false}, "flex_power_over_omega_blades_torque": 8.270737572035891e-06}

CCBlade column against the existing table (`l5tw_t47_rebase.build_rows`): {"D1": {"ours_rel": 2.886579864025407e-15, "rel_stored_diff": 3.801403636316536e-13, "rel_q0_diff": 2.540190280342358e-13, "verdicts_equal": true}, "D2": {"ours_rel": 7.438494264988549e-15, "rel_stored_diff": 9.805489753489383e-13, "rel_q0_diff": 6.785683126508957e-13, "verdicts_equal": true}, "D3": {"ours_rel": 4.440892098500626e-16, "rel_stored_diff": 4.440892098500626e-14, "rel_q0_diff": 4.618527782440651e-14, "verdicts_equal": true}, "pass": true}
