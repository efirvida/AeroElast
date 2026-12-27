**DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows)**

# DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows): L5 T135 box_n30 (R rows here are the constants of t44/dt_refs5.json, not this run's twin)

ours = T135 box_n30 and its stored rigid twin, from `logs/l5_twoway/t135/diagnostic_n30/box_n30/long/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.4246 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | +0.743 % | +1.113 % | +1.113 % | +0.1137 | +0.16983 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.4834 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | +0.742 % | +1.113 % | +1.113 % | +0.14351 | +0.21451 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.27618 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +4.205 % | +4.342 % | +4.341 % | +0.091852 | +0.094727 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -2.56529 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | -5.897 % | -35.250 % | -35.240 % | +0.16077 | +1.3965 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -2.56529 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | -5.584 % | -35.250 % | -35.240 % | +0.15171 | +1.3965 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -8.54894 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -27.428 % | -29.762 % | -29.769 % | +3.2309 | +3.6225 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +14.8339 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -1.339 % | -1.102 % | -1.100 % | -0.20129 | -0.16526 | PASS | PASS | PASS |
| E1 | tip edge, axis read z 117 (m) | -1.47333 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -5.949 % | -5.569 % | -5.580 % | +0.09319 | +0.086893 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.440796 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -51.485 % | -51.459 % | -51.465 % | +0.46777 | +0.4673 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -1.78178 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -26.021 % | -25.980 % | -25.985 % | +0.62673 | +0.62536 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -3.21131 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | -12.536 % | -12.513 % | -12.517 % | +0.46027 | +0.45929 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: none.
Rows where the loose-coupled reference gives a different verdict than q0: none.
