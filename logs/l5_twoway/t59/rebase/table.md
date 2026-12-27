# L5 T59: the T59 rows against the artefact-free OpenFAST references of T44 (stored references in the side columns; reference run 11786724 = logs/l5_twoway/t51/rebase/table.md)

ours = run n20_sv_tight60_follow_kgu_false-11789095 (T59, N20, bem.deformed_load_direction on) and its stored rigid twin, from `logs/l5_twoway/t59/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.2634 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | -0.311 % | +0.056 % | +0.056 % | -0.047564 | +0.0085633 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.2797 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | -0.311 % | +0.056 % | +0.056 % | -0.060191 | +0.010816 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.22532 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +1.876 % | +2.011 % | +2.010 % | +0.040989 | +0.043863 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -3.58395 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | +31.470 % | -9.538 % | -9.524 % | -0.8579 | +0.37787 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -3.58395 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | +31.909 % | -9.538 % | -9.524 % | -0.86696 | +0.37786 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -10.5925 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -10.080 % | -12.973 % | -12.980 % | +1.1874 | +1.579 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +13.7872 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -8.301 % | -8.080 % | -8.079 % | -1.248 | -1.212 | RED | RED | RED |
| E1 | tip edge, axis read z 117 (m) | -1.42946 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -8.749 % | -8.381 % | -8.391 % | +0.13705 | +0.13075 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.407144 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -55.188 % | -55.165 % | -55.170 % | +0.50143 | +0.50095 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -2.18979 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -9.081 % | -9.030 % | -9.036 % | +0.21872 | +0.21736 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -4.30275 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | +17.191 % | +17.222 % | +17.215 % | -0.63117 | -0.63214 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: none.
Rows where the loose-coupled reference gives a different verdict than q0: none.
