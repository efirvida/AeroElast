**Strip identity (lever split guard): max relative 8.236e-07 = FAILED against the pre-set 1e-9; recorded 1e-6 (recorded, not pre-set): PASS; reported only, not a refusal: it guards the lever split, not D1-D3.**

Consistency values (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = 0.000e+00; flexible power / (omega x blades x torque) - 1 = 8.629e-06.

# L5 T65: D1-D3 as the nodal resultants at the deformed positions (S5, user decision L169 b), run fol_n30-11800867

D = 100 (flexible - rigid) / rigid, flexible and rigid twin in the SAME definition. Error = 100 (ours / reference - 1), band 5 % (`l5tw_t5_core.verdict`, unchanged), margin = 5 - |error| in pp of error. stored = OpenFAST t3 flex / rigid at DT 0.01; q0 = artefact-free Richardson value of T44 (loose = ModCoupling 1 corroboration).

| id | definition | ours (pp) | stored ref | error vs stored | verdict | q0 ref | error vs q0 | verdict | margin to band (q0) | loose error / verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | nodal at X+U (reported) | -2.4701 | -2.7261 | -9.388 % | RED | -3.9618 | -37.652 % | RED | -32.652 pp | -37.642 % RED |
| D1 | CCBlade integral (diagnostic) | -3.2314 | -2.7261 | +18.537 % | RED | -3.9618 | -18.437 % | RED | -13.437 pp | -18.424 % RED |
| D2 | nodal at X+U (reported) | -2.4693 | -2.7170 | -9.117 % | RED | -3.9618 | -37.673 % | RED | -32.673 pp | -37.663 % RED |
| D2 | CCBlade integral (diagnostic) | -3.2314 | -2.7170 | +18.933 % | RED | -3.9618 | -18.437 % | RED | -13.437 pp | -18.424 % RED |
| D3 | nodal at X+U (reported) | -9.8727 | -11.7799 | -16.190 % | RED | -12.1715 | -18.887 % | RED | -13.887 pp | -18.894 % RED |
| D3 | CCBlade integral (diagnostic) | -9.8702 | -11.7799 | -16.211 % | RED | -12.1715 | -18.907 % | RED | -13.907 pp | -18.914 % RED |

## Values (rotor, last-revolution mean; rigid = 24-azimuth twin)

| definition | side | power (MW) | torque (MN m) | thrust (MN) |
|---|---|---|---|---|
| nodal | flex | 15.465645 | 19.535358 | 2.243244 |
| nodal | rigid | 15.857342 | 20.029955 | 2.488972 |
| ccb | flex | 15.319168 | 19.350169 | 2.243295 |
| ccb | rigid | 15.830721 | 19.996330 | 2.488962 |

Revisions: {"tools": "52194b7e", "tools_dirty_files": [], "src_of_the_run_and_rigid_twin": "HEAD 137b3dffb5d8646999192372d2905574e3c92592\nCASES 9c05e6207822de7ced3917d6b2822b7d92dd73c2", "imported_by_measure": "/scratch/leahk/eduardo.donestevez/tmp/l5_t129/snap/src/aeroelast/__init__.py", "imported_by_flex": "/scratch/leahk/eduardo.donestevez/tmp/l5_t129/snap/src/aeroelast/__init__.py"}

Gates: {"G1prime_flexible": {"max_torque_rel": 6.9255141399438e-08, "max_thrust_rel": 6.288946452492894e-08, "pass": true}, "R_rigid_ccblade_vs_stored_twin": {"thrust_rel": 0.0, "torque_rel": 0.0, "pass": true}, "N_rigid_nodal_vs_ccblade": {"thrust_rel": 4.217083296120805e-06, "torque_rel": 0.001681567513817983, "pass": true}, "omega_rigid": 0.0, "strip_torque_nodal_weights": {"max_rel": 8.235517088284183e-07, "limit": 1e-06, "pass": true, "preset_limit": 1e-09, "preset_pass": false}, "flex_power_over_omega_blades_torque": 8.628535482668731e-06}

CCBlade column against the existing table (`l5tw_t47_rebase.build_rows`): {"D1": {"ours_rel": 1.3322676295501878e-15, "rel_stored_diff": 1.7763568394002505e-13, "rel_q0_diff": 1.1013412404281553e-13, "verdicts_equal": true}, "D2": {"ours_rel": 1.3322676295501878e-15, "rel_stored_diff": 1.3145040611561853e-13, "rel_q0_diff": 1.0302869668521453e-13, "verdicts_equal": true}, "D3": {"ours_rel": 1.7763568394002505e-15, "rel_stored_diff": 1.5631940186722204e-13, "rel_q0_diff": 1.4566126083082054e-13, "verdicts_equal": true}, "pass": true}
