# L5 T128 ring_n20 (R rows here are the constants of t44/dt_refs5.json, not this run's twin)

ours = T128 ring_n20 and its stored rigid twin, from `logs/l5_twoway/t128/ring_n20/long/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.2737 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | -0.243 % | +0.124 % | +0.124 % | -0.037224 | +0.018903 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.2927 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | -0.244 % | +0.124 % | +0.124 % | -0.04713 | +0.023877 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.23489 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +2.315 % | +2.450 % | +2.449 % | +0.050563 | +0.053438 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -3.51864 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | +29.074 % | -11.187 % | -11.173 % | -0.79258 | +0.44319 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -3.51864 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | +29.505 % | -11.186 % | -11.173 % | -0.80164 | +0.44318 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -10.2078 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -13.345 % | -16.133 % | -16.141 % | +1.5721 | +1.9636 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +14.2604 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -5.154 % | -4.926 % | -4.924 % | -0.77485 | -0.73882 | RED | PASS | PASS |
| E1 | tip edge, axis read z 117 (m) | -1.43468 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -8.416 % | -8.046 % | -8.056 % | +0.13183 | +0.12553 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.384333 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -57.699 % | -57.677 % | -57.682 % | +0.52424 | +0.52376 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -2.00639 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -16.696 % | -16.648 % | -16.654 % | +0.40211 | +0.40075 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -4.21237 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | +14.729 % | +14.760 % | +14.753 % | -0.54079 | -0.54177 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: F1.
Rows where the loose-coupled reference gives a different verdict than q0: none.
