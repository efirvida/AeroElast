# L5 T129 fol_n20 (R rows here are the constants of t44/dt_refs5.json, not this run's twin)

ours = T129 fol_n20 and its stored rigid twin, from `logs/l5_twoway/t129/fol_n20/long/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.3167 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | +0.037 % | +0.406 % | +0.405 % | +0.0057371 | +0.061864 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.347 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | +0.037 % | +0.406 % | +0.405 % | +0.0071353 | +0.078143 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.24235 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +2.656 % | +2.792 % | +2.791 % | +0.058023 | +0.060898 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -3.24726 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | +19.120 % | -18.036 % | -18.024 % | -0.52121 | +0.71457 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -3.24726 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | +19.517 % | -18.036 % | -18.024 % | -0.53027 | +0.71456 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -9.90809 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -15.890 % | -18.596 % | -18.603 % | +1.8718 | +2.2634 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +14.0275 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -6.703 % | -6.479 % | -6.477 % | -1.0078 | -0.97174 | RED | RED | RED |
| E1 | tip edge, axis read z 117 (m) | -1.44115 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -8.003 % | -7.632 % | -7.642 % | +0.12537 | +0.11907 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.376443 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -58.568 % | -58.546 % | -58.550 % | +0.53213 | +0.53165 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -1.9087 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -20.752 % | -20.707 % | -20.712 % | +0.49981 | +0.49845 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -4.0945 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | +11.519 % | +11.548 % | +11.542 % | -0.42292 | -0.42389 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: none.
Rows where the loose-coupled reference gives a different verdict than q0: none.
