# L5 T135 box_n30 (R rows here are the constants of t44/dt_refs5.json, not this run's twin)

ours = T135 box_n30 and its stored rigid twin, from `logs/l5_twoway/t135/read_chain_check/box_n30/long/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.2696 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | -0.270 % | +0.097 % | +0.097 % | -0.041356 | +0.014771 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.2875 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | -0.271 % | +0.097 % | +0.097 % | -0.052349 | +0.018658 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.23325 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +2.239 % | +2.374 % | +2.373 % | +0.048915 | +0.05179 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -3.54474 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | +30.032 % | -10.528 % | -10.514 % | -0.81869 | +0.41709 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -3.54474 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | +30.465 % | -10.528 % | -10.514 % | -0.82774 | +0.41708 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -10.274 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -12.783 % | -15.589 % | -15.597 % | +1.5059 | +1.8975 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +14.1967 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -5.577 % | -5.350 % | -5.349 % | -0.83856 | -0.80253 | RED | RED | RED |
| E1 | tip edge, axis read z 117 (m) | -1.43375 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -8.475 % | -8.106 % | -8.116 % | +0.13276 | +0.12647 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.386014 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -57.514 % | -57.492 % | -57.497 % | +0.52256 | +0.52208 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -1.94052 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -19.430 % | -19.385 % | -19.390 % | +0.46798 | +0.46662 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -4.2142 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | +14.779 % | +14.809 % | +14.803 % | -0.54262 | -0.5436 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: none.
Rows where the loose-coupled reference gives a different verdict than q0: none.
