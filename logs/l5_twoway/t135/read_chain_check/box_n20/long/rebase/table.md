# L5 T135 box_n20 (R rows here are the constants of t44/dt_refs5.json, not this run's twin)

ours = T135 box_n20 and its stored rigid twin, from `logs/l5_twoway/t135/read_chain_check/box_n20/long/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.2667 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | -0.288 % | +0.078 % | +0.078 % | -0.04417 | +0.011957 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.284 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | -0.289 % | +0.078 % | +0.078 % | -0.055904 | +0.015103 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.23227 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +2.195 % | +2.330 % | +2.329 % | +0.047943 | +0.050818 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -3.56251 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | +30.684 % | -10.079 % | -10.065 % | -0.83646 | +0.39931 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -3.56251 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | +31.120 % | -10.079 % | -10.065 % | -0.84552 | +0.3993 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -10.3131 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -12.452 % | -15.268 % | -15.276 % | +1.4668 | +1.8584 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +14.2016 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -5.545 % | -5.318 % | -5.316 % | -0.83364 | -0.79761 | RED | RED | RED |
| E1 | tip edge, axis read z 117 (m) | -1.43216 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -8.577 % | -8.208 % | -8.218 % | +0.13436 | +0.12806 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.387043 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -57.401 % | -57.378 % | -57.383 % | +0.52153 | +0.52105 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -1.96028 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -18.610 % | -18.564 % | -18.570 % | +0.44823 | +0.44687 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -4.22852 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | +15.169 % | +15.199 % | +15.193 % | -0.55693 | -0.55791 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: none.
Rows where the loose-coupled reference gives a different verdict than q0: none.
