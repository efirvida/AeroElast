**Strip identity (lever split guard): max relative 3.995e-07 = FAILED against the pre-set 1e-9; recorded 1e-6 (recorded, not pre-set): PASS; reported only, not a refusal: it guards the lever split, not D1-D3.**

Consistency values (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = 0.000e+00; flexible power / (omega x blades x torque) - 1 = 8.333e-06.

# L5 T65: D1-D3 as the nodal resultants at the deformed positions (S5, user decision L169 b), run n20_sv_tight60_t107_follow_axis_kgu_false-11796547

D = 100 (flexible - rigid) / rigid, flexible and rigid twin in the SAME definition. Error = 100 (ours / reference - 1), band 5 % (`l5tw_t5_core.verdict`, unchanged), margin = 5 - |error| in pp of error. stored = OpenFAST t3 flex / rigid at DT 0.01; q0 = artefact-free Richardson value of T44 (loose = ModCoupling 1 corroboration).

| id | definition | ours (pp) | stored ref | error vs stored | verdict | q0 ref | error vs q0 | verdict | margin to band (q0) | loose error / verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | nodal at X+U (reported) | -2.7068 | -2.7261 | -0.705 % | PASS | -3.9618 | -31.677 % | RED | -26.677 pp | -31.667 % RED |
| D1 | CCBlade integral (diagnostic) | -3.4463 | -2.7261 | +26.423 % | RED | -3.9618 | -13.011 % | RED | -8.011 pp | -12.998 % RED |
| D2 | nodal at X+U (reported) | -2.7060 | -2.7170 | -0.404 % | PASS | -3.9618 | -31.698 % | RED | -26.698 pp | -31.687 % RED |
| D2 | CCBlade integral (diagnostic) | -3.4463 | -2.7170 | +26.844 % | RED | -3.9618 | -13.011 % | RED | -8.011 pp | -12.998 % RED |
| D3 | nodal at X+U (reported) | -10.2731 | -11.7799 | -12.791 % | RED | -12.1715 | -15.597 % | RED | -10.597 pp | -15.604 % RED |
| D3 | CCBlade integral (diagnostic) | -10.2705 | -11.7799 | -12.813 % | RED | -12.1715 | -15.618 % | RED | -10.618 pp | -15.625 % RED |

## Values (rotor, last-revolution mean; rigid = 24-azimuth twin)

| definition | side | power (MW) | torque (MN m) | thrust (MN) |
|---|---|---|---|---|
| nodal | flex | 15.427129 | 19.486700 | 2.233277 |
| nodal | rigid | 15.856332 | 20.028679 | 2.488972 |
| ccb | flex | 15.285140 | 19.307187 | 2.233332 |
| ccb | rigid | 15.830721 | 19.996330 | 2.488962 |

Revisions: {"tools": "65033684", "tools_dirty_files": [], "src_of_the_run_and_rigid_twin": "HEAD 650336848b9ae4a379dd3da44920cda373cbec67", "imported_by_measure": "/scratch/leahk/eduardo.donestevez/tmp/l5_t107/readsnap/src/aeroelast/__init__.py", "imported_by_flex": "/scratch/leahk/eduardo.donestevez/tmp/l5_t107/readsnap/src/aeroelast/__init__.py"}

Gates: {"G1prime_flexible": {"max_torque_rel": 3.101945811323503e-08, "max_thrust_rel": 5.608298048187521e-08, "pass": true}, "R_rigid_ccblade_vs_stored_twin": {"thrust_rel": 0.0, "torque_rel": -2.220446049250313e-16, "pass": true}, "N_rigid_nodal_vs_ccblade": {"thrust_rel": 4.217083296120805e-06, "torque_rel": 0.0016177826106476, "pass": true}, "omega_rigid": 0.0, "strip_torque_nodal_weights": {"max_rel": 3.9953462305231113e-07, "limit": 1e-06, "pass": true, "preset_limit": 1e-09, "preset_pass": false}, "flex_power_over_omega_blades_torque": 8.332766704421957e-06}

CCBlade column against the existing table (`l5tw_t47_rebase.build_rows`): {"D1": {"ours_rel": 3.774758283725532e-15, "rel_stored_diff": 4.689582056016661e-13, "rel_q0_diff": 3.2152058793144533e-13, "verdicts_equal": true}, "D2": {"ours_rel": 1.5543122344752192e-15, "rel_stored_diff": 1.9895196601282805e-13, "rel_q0_diff": 1.3322676295501878e-13, "verdicts_equal": true}, "D3": {"ours_rel": 8.881784197001252e-16, "rel_stored_diff": 7.815970093361102e-14, "rel_q0_diff": 7.815970093361102e-14, "verdicts_equal": true}, "pass": true}
