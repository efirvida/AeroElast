# L5 T61: the T61 rows against the artefact-free OpenFAST references of T44 (stored references in the side columns; reference run 11786724 = logs/l5_twoway/t51/rebase/table.md)

ours = run n20_sv_tight60_box_kgu_false-11789299 (T61, N20, bem.twist_estimator box_skin) and its stored rigid twin, from `logs/l5_twoway/t61/long/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.4343 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | +0.806 % | +1.177 % | +1.177 % | +0.12342 | +0.17955 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.4956 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | +0.806 % | +1.177 % | +1.177 % | +0.15578 | +0.22679 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.27731 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +4.257 % | +4.394 % | +4.393 % | +0.092981 | +0.095856 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -2.50388 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | -8.150 % | -36.800 % | -36.790 % | +0.22217 | +1.4579 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -2.50388 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | -7.844 % | -36.800 % | -36.790 % | +0.21312 | +1.4579 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -8.50358 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -27.813 % | -30.135 % | -30.141 % | +3.2763 | +3.6679 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +14.7466 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -1.920 % | -1.684 % | -1.683 % | -0.28868 | -0.25265 | PASS | PASS | PASS |
| E1 | tip edge, axis read z 117 (m) | -1.46059 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -6.762 % | -6.385 % | -6.396 % | +0.10592 | +0.099626 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.442033 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -51.348 % | -51.323 % | -51.328 % | +0.46654 | +0.46606 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -1.79357 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -25.532 % | -25.490 % | -25.495 % | +0.61494 | +0.61357 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -3.21941 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | -12.316 % | -12.292 % | -12.297 % | +0.45218 | +0.4512 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: none.
Rows where the loose-coupled reference gives a different verdict than q0: none.
