**DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows)**

**Strip identity (lever split guard): max relative 1.951e-07 = FAILED against the pre-set 1e-9; recorded 1e-6 (recorded, not pre-set): PASS; reported only, not a refusal: it guards the lever split, not D1-D3.**

Consistency values (recorded, no pre-set limit): rigid-twin omega |P / (Q omega) - 1| = 0.000e+00; flexible power / (omega x blades x torque) - 1 = 2.252e-05.

# L5 T65: D1-D3 as the nodal resultants at the deformed positions (S5, user decision L169 b), run box_n30-11801339

D = 100 (flexible - rigid) / rigid, flexible and rigid twin in the SAME definition. Error = 100 (ours / reference - 1), band 5 % (`l5tw_t5_core.verdict`, unchanged), margin = 5 - |error| in pp of error. stored = OpenFAST t3 flex / rigid at DT 0.01; q0 = artefact-free Richardson value of T44 (loose = ModCoupling 1 corroboration).

| id | definition | ours (pp) | stored ref | error vs stored | verdict | q0 ref | error vs q0 | verdict | margin to band (q0) | loose error / verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | nodal at X+U (reported) | -3.1714 | -2.7261 | +16.337 % | RED | -3.9618 | -19.951 % | RED | -14.951 pp | -19.939 % RED |
| D1 | CCBlade integral (diagnostic) | -2.5653 | -2.7261 | -5.897 % | RED | -3.9618 | -35.250 % | RED | -30.250 pp | -35.240 % RED |
| D2 | nodal at X+U (reported) | -3.1692 | -2.7170 | +16.644 % | RED | -3.9618 | -20.006 % | RED | -15.006 pp | -19.994 % RED |
| D2 | CCBlade integral (diagnostic) | -2.5653 | -2.7170 | -5.584 % | RED | -3.9618 | -35.250 % | RED | -30.250 pp | -35.240 % RED |
| D3 | nodal at X+U (reported) | -8.9818 | -11.7799 | -23.753 % | RED | -12.1715 | -26.206 % | RED | -21.206 pp | -26.213 % RED |
| D3 | CCBlade integral (diagnostic) | -8.5489 | -11.7799 | -27.428 % | RED | -12.1715 | -29.762 % | RED | -24.762 pp | -29.769 % RED |

## Values (rotor, last-revolution mean; rigid = 24-azimuth twin)

| definition | side | power (MW) | torque (MN m) | thrust (MN) |
|---|---|---|---|---|
| nodal | flex | 15.328274 | 19.362107 | 2.265417 |
| nodal | rigid | 15.830315 | 19.995817 | 2.488972 |
| ccb | flex | 15.424618 | 19.483367 | 2.276182 |
| ccb | rigid | 15.830721 | 19.996330 | 2.488962 |

Revisions: {"tools": "586ad6fc", "tools_dirty_files": [], "src_of_the_run_and_rigid_twin": "HEAD 137b3dffb5d8646999192372d2905574e3c92592\nCASES ccc82221b1c1507c22fc5e8bc259999b7f02206f", "imported_by_measure": "/scratch/leahk/eduardo.donestevez/tmp/l5_t135/snap/src/aeroelast/__init__.py", "imported_by_flex": "/scratch/leahk/eduardo.donestevez/tmp/l5_t135/snap/src/aeroelast/__init__.py"}

Gates: {"G1prime_flexible": {"max_torque_rel": 3.019097682965821e-08, "max_thrust_rel": 6.503170602023545e-08, "pass": true}, "R_rigid_ccblade_vs_stored_twin": {"thrust_rel": 0.0, "torque_rel": 0.0, "pass": true}, "N_rigid_nodal_vs_ccblade": {"thrust_rel": 4.217083296120805e-06, "torque_rel": -2.563225649399037e-05, "pass": true}, "omega_rigid": 0.0, "strip_torque_nodal_weights": {"max_rel": 1.951065771166327e-07, "limit": 1e-06, "pass": true, "preset_limit": 1e-09, "preset_pass": false}, "flex_power_over_omega_blades_torque": 2.2517026098345383e-05}

CCBlade column against the existing table (`l5tw_t47_rebase.build_rows`): {"D1": {"ours_rel": 6.661338147750939e-16, "rel_stored_diff": 5.595524044110789e-14, "rel_q0_diff": 4.263256414560601e-14, "verdicts_equal": true}, "D2": {"ours_rel": 4.440892098500626e-15, "rel_stored_diff": 4.227729277772596e-13, "rel_q0_diff": 2.8421709430404007e-13, "verdicts_equal": true}, "D3": {"ours_rel": 1.2212453270876722e-15, "rel_stored_diff": 8.881784197001252e-14, "rel_q0_diff": 8.881784197001252e-14, "verdicts_equal": true}, "pass": true}
