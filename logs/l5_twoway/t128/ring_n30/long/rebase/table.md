# L5 T128 ring_n30 (R rows here are the constants of t44/dt_refs5.json, not this run's twin)

ours = T128 ring_n30 and its stored rigid twin, from `logs/l5_twoway/t128/ring_n30/long/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.2722 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | -0.253 % | +0.114 % | +0.114 % | -0.038758 | +0.017369 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.2908 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | -0.254 % | +0.114 % | +0.114 % | -0.049067 | +0.02194 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.2341 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +2.279 % | +2.413 % | +2.412 % | +0.049771 | +0.052646 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -3.52833 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | +29.430 % | -10.942 % | -10.928 % | -0.80227 | +0.4335 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -3.52832 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | +29.861 % | -10.942 % | -10.928 % | -0.81133 | +0.43349 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -10.2396 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -13.075 % | -15.872 % | -15.879 % | +1.5402 | +1.9318 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +14.2099 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -5.489 % | -5.262 % | -5.260 % | -0.82529 | -0.78926 | RED | RED | RED |
| E1 | tip edge, axis read z 117 (m) | -1.4345 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -8.427 % | -8.058 % | -8.068 % | +0.13201 | +0.12572 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.385698 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -57.549 % | -57.527 % | -57.531 % | +0.52287 | +0.52239 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -1.89034 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -21.514 % | -21.470 % | -21.475 % | +0.51817 | +0.5168 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -4.20059 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | +14.408 % | +14.439 % | +14.432 % | -0.52901 | -0.52999 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: none.
Rows where the loose-coupled reference gives a different verdict than q0: none.
