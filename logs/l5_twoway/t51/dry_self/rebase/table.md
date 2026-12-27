# L5 T51: the T51 rows against the artefact-free OpenFAST references of T44 (stored references in the side columns)

ours = run n20_sv_tight60_kgu_false-11785736 (T51, N20, bem.deformed_presweep on) and its stored rigid twin, from `logs/l5_twoway/t51/dry_self/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.3985 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | +0.572 % | +0.942 % | +0.942 % | +0.087618 | +0.14375 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.4504 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | +0.572 % | +0.942 % | +0.942 % | +0.11056 | +0.18157 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.23618 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +2.374 % | +2.509 % | +2.508 % | +0.051849 | +0.054724 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -2.73003 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | +0.146 % | -31.092 % | -31.081 % | -0.003978 | +1.2318 | PASS | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -2.73003 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | +0.480 % | -31.092 % | -31.081 % | -0.013035 | +1.2318 | PASS | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -10.1562 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -13.784 % | -16.558 % | -16.565 % | +1.6237 | +2.0153 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +14.1904 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -5.619 % | -5.393 % | -5.391 % | -0.84487 | -0.80883 | RED | RED | RED |
| E1 | tip edge, axis read z 117 (m) | -1.43486 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -8.405 % | -8.035 % | -8.045 % | +0.13166 | +0.12536 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.378681 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -58.321 % | -58.299 % | -58.304 % | +0.52989 | +0.52941 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -2.1441 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -10.978 % | -10.928 % | -10.934 % | +0.26441 | +0.26304 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -4.26979 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | +16.293 % | +16.324 % | +16.318 % | -0.59821 | -0.59919 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: D1, D2.
Rows where the loose-coupled reference gives a different verdict than q0: none.
