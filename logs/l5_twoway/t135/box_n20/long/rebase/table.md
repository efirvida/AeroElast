# L5 T135 box_n20 (R rows here are the constants of t44/dt_refs5.json, not this run's twin)

ours = T135 box_n20 and its stored rigid twin, from `logs/l5_twoway/t135/box_n20/long/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.4345 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | +0.807 % | +1.178 % | +1.177 % | +0.12354 | +0.17967 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.4958 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | +0.806 % | +1.178 % | +1.177 % | +0.15594 | +0.22694 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.28087 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +4.420 % | +4.557 % | +4.556 % | +0.096541 | +0.099415 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -2.50313 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | -8.178 % | -36.819 % | -36.809 % | +0.22293 | +1.4587 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -2.50312 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | -7.872 % | -36.819 % | -36.809 % | +0.21387 | +1.4587 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -8.36056 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -29.027 % | -31.310 % | -31.316 % | +3.4193 | +3.8109 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +14.9314 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -0.691 % | -0.452 % | -0.450 % | -0.10385 | -0.067821 | PASS | PASS | PASS |
| E1 | tip edge, axis read z 117 (m) | -1.47621 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -5.765 % | -5.384 % | -5.395 % | +0.090307 | +0.084009 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.438072 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -51.784 % | -51.759 % | -51.765 % | +0.4705 | +0.47002 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -1.76438 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -26.744 % | -26.702 % | -26.707 % | +0.64412 | +0.64276 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -3.15181 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | -14.157 % | -14.134 % | -14.138 % | +0.51977 | +0.51879 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: none.
Rows where the loose-coupled reference gives a different verdict than q0: none.
