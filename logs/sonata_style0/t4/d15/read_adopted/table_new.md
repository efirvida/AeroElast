> DECLARED UNCERTAINTY of the adopted style-0 table (odd/tasks/sonata-style0-adoption.md L11): style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from SONATA mesh 300 to 400, +1.95 % from 400 to 500; 600 and 800 do not mesh); eta 0.1 scatters run to run (K 1.26e-5); the net mesh excess in the mass is within 0.5 % at 22 of 26 stations (0.10 +1.65 %, 0.15 -0.62 %, 0.20 +1.21 %, 1.00 -0.89 %) with its stiffness effect unmeasured; the `noadh` table is unscreened; SONATA mesh 400 throughout; mesh evidence only at the stations of L6 and L8. Everything here is ONE load mesh (N20) and ONE SONATA mesh (400): nothing is mesh-converged.

# L5 T82: one table, BeamDyn nonlinear (s = 1) under the stored loads (field t64, run 11790528, N20); change = variant - V0 (q0's discretisation)

Baseline gates G-D1 / G-D2: PASS.

| id | rule | order | refine | el | nodes | F1 [m] | dF1 [%] | E1 [m] | dE1 [%] | W1 [deg] | dW1 | W2 [deg] | dW2 | W3 [deg] | dW3 | F1 line | E1 line | W3 reading | lin dF1 [%] | lin dE1 [%] | lin dW3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| V0 | trapezoidal | 10 | 2 | 1 | 51 | +14.17374 | +0.000 | -1.45248 | +0.000 | -0.93102 | +0.0000 | -2.53492 | +0.0000 | -3.94300 | +0.0000 | within | within | within | +0.000 | +0.000 | +0.0000 |
| O6 | trapezoidal | 6 | 2 | 1 | 51 | +14.04772 | -0.889 | -1.43953 | +0.892 | -1.05042 | -0.1194 | -2.34663 | +0.1883 | -4.39965 | -0.4567 | outside | outside | discretisation-limited | -2.495 | +1.168 | -0.2455 |
| O8 | trapezoidal | 8 | 2 | 1 | 51 | +14.09247 | -0.573 | -1.44531 | +0.493 | -0.93056 | +0.0005 | -2.55671 | -0.0218 | -4.04968 | -0.1067 | outside | within | outside the 0.05 deg line, not discretisation-limited | -0.553 | +0.427 | -0.2354 |
| O12 | trapezoidal | 12 | 2 | 1 | 51 | +14.23630 | +0.441 | -1.45725 | -0.328 | -0.93288 | -0.0019 | -2.52931 | +0.0056 | -3.87780 | +0.0652 | within | within | outside the 0.05 deg line, not discretisation-limited | +0.408 | -0.240 | +0.0330 |
| O14 | trapezoidal | 14 | 2 | 1 | 51 | +14.26523 | +0.645 | -1.45859 | -0.421 | -0.93186 | -0.0008 | -2.52576 | +0.0092 | -3.83715 | +0.1058 | outside | within | outside the 0.05 deg line, not discretisation-limited | +0.600 | -0.341 | +0.0427 |
| R1 | trapezoidal | 10 | 1 | 1 | 26 | +14.29239 | +0.837 | -1.47260 | -1.385 | -0.94121 | -0.0102 | -2.56385 | -0.0289 | -3.97736 | -0.0344 | outside | outside | within | +0.855 | -1.351 | -0.0088 |
| R4 | trapezoidal | 10 | 4 | 1 | 101 | +14.14538 | -0.200 | -1.44785 | +0.319 | -0.92762 | +0.0034 | -2.52824 | +0.0067 | -3.93604 | +0.0070 | within | within | within | -0.205 | +0.312 | +0.0011 |
| R8 | trapezoidal | 10 | 8 | 1 | 201 | +14.13833 | -0.250 | -1.44672 | +0.397 | -0.92704 | +0.0040 | -2.52661 | +0.0083 | -3.93430 | +0.0087 | within | within | within | -0.256 | +0.388 | +0.0015 |
| O14R4 | trapezoidal | 14 | 4 | 1 | 101 | +14.23705 | +0.447 | -1.45399 | -0.104 | -0.92904 | +0.0020 | -2.52182 | +0.0131 | -3.83743 | +0.1056 | within | within | outside the 0.05 deg line, not discretisation-limited | +0.393 | -0.025 | +0.0441 |
| G1 | gauss | 10 | - | 1 | 11 | +14.26987 | +0.678 | -1.44972 | +0.190 | -0.96522 | -0.0342 | -2.54916 | -0.0142 | -3.95759 | -0.0146 | outside | within | within | +0.666 | +0.359 | -0.0309 |
| G2 | gauss | 10 | - | 2 | 22 | +14.23725 | +0.448 | -1.44550 | +0.480 | -0.93237 | -0.0013 | -2.48072 | +0.0542 | -3.77557 | +0.1674 | within | within | discretisation-limited | +0.366 | +0.517 | +0.1050 |
| G3 | gauss | 10 | - | 3 | 33 | +14.28736 | +0.802 | -1.45390 | -0.098 | -0.93392 | -0.0029 | -2.50048 | +0.0344 | -3.75969 | +0.1833 | outside | within | discretisation-limited | +0.722 | -0.039 | +0.1236 |
| G4 | gauss | 10 | - | 4 | 44 | +14.29051 | +0.824 | -1.45678 | -0.296 | -0.92924 | +0.0018 | -2.48789 | +0.0470 | -3.74484 | +0.1982 | outside | within | discretisation-limited | +0.728 | -0.263 | +0.1356 |
| V0dt | trapezoidal | 10 | 2 | 1 | 51 | +14.17374 | +0.000 | -1.45248 | +0.000 | -0.93102 | +0.0000 | -2.53492 | +0.0000 | -3.94300 | +0.0000 | within | within | within | +0.000 | +0.000 | +0.0000 |
| G1dt01 | gauss | 10 | - | 1 | 11 | +14.26987 | +0.678 | -1.44972 | +0.190 | -0.96522 | -0.0342 | -2.54916 | -0.0142 | -3.95759 | -0.0146 | outside | within | within | +0.666 | +0.359 | -0.0309 |

Pre-set sentence (W3 > 0.15 deg => the 0.95 R reference is discretisation-limited), whole list: **TRUE**; carried by ['O6', 'G2', 'G3', 'G4']; of which refinements of q0: none.

Node-height convention floor (V0): the chain's arc-fraction heights differ from the source's z = L eta by at most 0.0762 m; W1 / W2 / W3 read at the source's heights: W1 -0.93445 (chain -0.93102), W2 -2.53980 (chain -2.53492), W3 -3.94465 (chain -3.94300).
