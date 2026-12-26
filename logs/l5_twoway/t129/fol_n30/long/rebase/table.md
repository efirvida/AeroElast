# L5 T129 fol_n30 (R rows here are the constants of t44/dt_refs5.json, not this run's twin)

ours = T129 fol_n30 and its stored rigid twin, from `logs/l5_twoway/t129/fol_n30/long/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.3192 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | +0.054 % | +0.422 % | +0.422 % | +0.0082489 | +0.064376 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.3502 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | +0.053 % | +0.422 % | +0.422 % | +0.010308 | +0.081315 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.2433 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +2.699 % | +2.835 % | +2.834 % | +0.058965 | +0.06184 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -3.23139 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | +18.537 % | -18.437 % | -18.424 % | -0.50534 | +0.73043 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -3.2314 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | +18.933 % | -18.437 % | -18.424 % | -0.5144 | +0.73042 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -9.87025 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -16.211 % | -18.907 % | -18.914 % | +1.9096 | +2.3012 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +14.0232 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -6.731 % | -6.507 % | -6.505 % | -1.012 | -0.976 | RED | RED | RED |
| E1 | tip edge, axis read z 117 (m) | -1.44269 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -7.904 % | -7.533 % | -7.543 % | +0.12382 | +0.11753 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.375501 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -58.671 % | -58.649 % | -58.654 % | +0.53307 | +0.53259 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -1.88917 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -21.563 % | -21.518 % | -21.524 % | +0.51934 | +0.51798 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -4.07949 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | +11.110 % | +11.139 % | +11.133 % | -0.4079 | -0.40888 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: none.
Rows where the loose-coupled reference gives a different verdict than q0: none.
