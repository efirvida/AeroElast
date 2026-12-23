# L5 T61: the T61 rows against the artefact-free OpenFAST references of T44 (stored references in the side columns; reference run 11786724 = logs/l5_twoway/t51/rebase/table.md)

ours = run n20_sv_tight60_t107_follow_axis_kgu_false-11796547 (T107_N20_follow_axis) and its stored rigid twin, from `logs/l5_twoway/t107/read/long/report.json`; stored reference = t3 flex / rigid at DT 0.01 (same file); artefact-free reference q0 = Richardson value of the DT 0.005 / 0.0025 / 0.00125 runs and loose = ModCoupling 1 at DT 0.01 (corroboration), from `logs/l5_twoway/t44/dt_refs5.json`. rel = 100 (ours / ref - 1), S5 band 5 % (`l5tw_t5_core.verdict`); gap = ours - reference in the unit of the row (pp for the deltas).

| id | quantity | ours | stored ref | q0 (+- unc.) | loose ref | rel stored | rel q0 | rel loose | gap stored | gap q0 | verdict stored | verdict q0 | verdict loose |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | mean power (MW) | +15.2851 | +15.3109 | +15.2548 (+- 0.00017) | +15.2548 | -0.168 % | +0.199 % | +0.199 % | -0.02578 | +0.030347 | PASS | PASS | PASS |
| P2 | mean torque (MN m) | +19.3072 | +19.3399 | +19.2689 (+- 0.00022) | +19.2689 | -0.169 % | +0.199 % | +0.199 % | -0.032675 | +0.038333 | PASS | PASS | PASS |
| P3 | mean thrust (MN) | +2.23333 | +2.18433 | +2.18146 (+- 1.7e-05) | +2.18147 | +2.243 % | +2.378 % | +2.377 % | +0.049002 | +0.051877 | PASS | PASS | PASS |
| D1 | flex-minus-rigid power, % of rigid (%) | -3.44635 | -2.72605 | -3.96183 (+- 0.0011) | -3.96122 | +26.423 % | -13.011 % | -12.998 % | -0.72029 | +0.51548 | RED | RED | RED |
| D2 | flex-minus-rigid torque, % (%) | -3.44635 | -2.71699 | -3.96182 (+- 0.0011) | -3.96121 | +26.844 % | -13.011 % | -12.998 % | -0.72935 | +0.51547 | RED | RED | RED |
| D3 | flex-minus-rigid thrust, % (%) | -10.2705 | -11.7799 | -12.1715 (+- 0.00052) | -12.1726 | -12.813 % | -15.618 % | -15.625 % | +1.5093 | +1.9009 | RED | RED | RED |
| F1 | tip flap, axis read z 117 (m) | +13.9495 | +15.0352 | +14.9992 (+- 0.00052) | +14.9989 | -7.222 % | -6.999 % | -6.997 % | -1.0858 | -1.0497 | RED | RED | RED |
| E1 | tip edge, axis read z 117 (m) | -1.43459 | -1.56652 | -1.56022 (+- 0.00011) | -1.56039 | -8.422 % | -8.052 % | -8.063 % | +0.13193 | +0.12563 | RED | RED | RED |
| W1 | twist 0.6 R, production read (deg) | -0.383964 | -0.90857 | -0.908093 (+- 8.3e-06) | -0.908196 | -57.740 % | -57.718 % | -57.722 % | +0.52461 | +0.52413 | RED | RED | RED |
| W2 | twist 0.8 R, production read (deg) | -2.13036 | -2.40851 | -2.40714 (+- 3e-05) | -2.40731 | -11.549 % | -11.498 % | -11.504 % | +0.27815 | +0.27678 | RED | RED | RED |
| W3 | twist 0.95 R, production read (deg) | -4.18766 | -3.67158 | -3.67061 (+- 5.7e-07) | -3.6708 | +14.056 % | +14.086 % | +14.080 % | -0.51608 | -0.51706 | RED | RED | RED |
| R1 | our rigid power vs OpenFAST rigid (MW) | +15.8307 | +15.74 | +15.8842 (+- 0.00036) | +15.884 | +0.576 % | -0.337 % | -0.336 % | +0.090721 | -0.05349 | PASS | PASS | PASS |
| R2 | our rigid torque vs OpenFAST rigid (MN m) | +19.9963 | +19.88 | +20.0639 (+- 0.00046) | +20.0637 | +0.585 % | -0.337 % | -0.336 % | +0.11633 | -0.067563 | PASS | PASS | PASS |
| R3 | our rigid thrust vs OpenFAST rigid (MN) | +2.48896 | +2.476 | +2.48377 (+- 1.2e-05) | +2.48382 | +0.524 % | +0.209 % | +0.207 % | +0.012962 | +0.0051935 | PASS | PASS | PASS |

Rows whose verdict changes with the re-base: none.
Rows where the loose-coupled reference gives a different verdict than q0: none.
