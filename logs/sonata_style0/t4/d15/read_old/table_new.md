> DECLARED UNCERTAINTY of the adopted style-0 table (odd/tasks/sonata-style0-adoption.md L11): style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from SONATA mesh 300 to 400, +1.95 % from 400 to 500; 600 and 800 do not mesh); eta 0.1 scatters run to run (K 1.26e-5); the net mesh excess in the mass is within 0.5 % at 22 of 26 stations (0.10 +1.65 %, 0.15 -0.62 %, 0.20 +1.21 %, 1.00 -0.89 %) with its stiffness effect unmeasured; the `noadh` table is unscreened; SONATA mesh 400 throughout; mesh evidence only at the stations of L6 and L8. Everything here is ONE load mesh (N20) and ONE SONATA mesh (400): nothing is mesh-converged.

# L5 T82: one table, BeamDyn nonlinear (s = 1) under the stored loads (field t64, run 11790528, N20); change = variant - V0 (q0's discretisation)

Baseline gates G-D1 / G-D2: PASS.

| id | rule | order | refine | el | nodes | F1 [m] | dF1 [%] | E1 [m] | dE1 [%] | W1 [deg] | dW1 | W2 [deg] | dW2 | W3 [deg] | dW3 | F1 line | E1 line | W3 reading | lin dF1 [%] | lin dE1 [%] | lin dW3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| V0 | trapezoidal | 10 | 2 | 1 | 51 | +14.92177 | +0.000 | -1.52888 | +0.000 | -0.90040 | +0.0000 | -2.42635 | +0.0000 | -3.81700 | +0.0000 | within | within | within | +0.000 | +0.000 | +0.0000 |
| O6 | trapezoidal | 6 | 2 | 1 | 51 | +14.77612 | -0.976 | -1.51485 | +0.918 | -1.02834 | -0.1279 | -2.23427 | +0.1921 | -4.25462 | -0.4376 | outside | outside | discretisation-limited | -2.505 | +1.136 | -0.2276 |
| O8 | trapezoidal | 8 | 2 | 1 | 51 | +14.83496 | -0.582 | -1.52106 | +0.512 | -0.90216 | -0.0018 | -2.43929 | -0.0129 | -3.92049 | -0.1035 | outside | outside | outside the 0.05 deg line, not discretisation-limited | -0.560 | +0.422 | -0.2357 |
| O12 | trapezoidal | 12 | 2 | 1 | 51 | +14.98748 | +0.440 | -1.53384 | -0.325 | -0.90123 | -0.0008 | -2.41849 | +0.0079 | -3.74775 | +0.0693 | within | within | outside the 0.05 deg line, not discretisation-limited | +0.405 | -0.240 | +0.0327 |
| O14 | trapezoidal | 14 | 2 | 1 | 51 | +15.01759 | +0.642 | -1.53516 | -0.411 | -0.90033 | +0.0001 | -2.41452 | +0.0118 | -3.70641 | +0.1106 | outside | within | outside the 0.05 deg line, not discretisation-limited | +0.593 | -0.344 | +0.0434 |
| R1 | trapezoidal | 10 | 1 | 1 | 26 | +15.04417 | +0.820 | -1.54978 | -1.367 | -0.90951 | -0.0091 | -2.45443 | -0.0281 | -3.85249 | -0.0355 | outside | outside | within | +0.842 | -1.353 | -0.0087 |
| R4 | trapezoidal | 10 | 4 | 1 | 101 | +14.89232 | -0.197 | -1.52405 | +0.316 | -0.89728 | +0.0031 | -2.41981 | +0.0065 | -3.80966 | +0.0073 | within | within | within | -0.203 | +0.313 | +0.0011 |
| R8 | trapezoidal | 10 | 8 | 1 | 201 | +14.88500 | -0.246 | -1.52286 | +0.394 | -0.89676 | +0.0036 | -2.41821 | +0.0081 | -3.80783 | +0.0092 | within | within | within | -0.254 | +0.390 | +0.0016 |
| O14R4 | trapezoidal | 14 | 4 | 1 | 101 | +14.98832 | +0.446 | -1.53036 | -0.097 | -0.89766 | +0.0027 | -2.41057 | +0.0158 | -3.70641 | +0.1106 | within | within | outside the 0.05 deg line, not discretisation-limited | +0.388 | -0.028 | +0.0451 |
| G1 | gauss | 10 | - | 1 | 11 | +15.00043 | +0.527 | -1.52537 | +0.230 | -0.92289 | -0.0225 | -2.43528 | -0.0089 | -3.83232 | -0.0153 | outside | within | within | +0.508 | +0.355 | -0.0266 |
| G2 | gauss | 10 | - | 2 | 22 | +14.98992 | +0.457 | -1.52203 | +0.448 | -0.90266 | -0.0023 | -2.37272 | +0.0536 | -3.64798 | +0.1690 | within | within | discretisation-limited | +0.367 | +0.484 | +0.1035 |
| G3 | gauss | 10 | - | 3 | 33 | +15.04094 | +0.799 | -1.53036 | -0.097 | -0.90267 | -0.0023 | -2.39000 | +0.0363 | -3.62952 | +0.1875 | outside | within | discretisation-limited | +0.712 | -0.050 | +0.1249 |
| G4 | gauss | 10 | - | 4 | 44 | +15.04376 | +0.817 | -1.53288 | -0.261 | -0.89893 | +0.0015 | -2.37810 | +0.0483 | -3.61599 | +0.2010 | outside | within | discretisation-limited | +0.714 | -0.234 | +0.1357 |
| V0dt | trapezoidal | 10 | 2 | 1 | 51 | +14.92177 | +0.000 | -1.52888 | +0.000 | -0.90040 | +0.0000 | -2.42635 | +0.0000 | -3.81700 | +0.0000 | within | within | within | +0.000 | +0.000 | +0.0000 |
| G1dt01 | gauss | 10 | - | 1 | 11 | +15.00043 | +0.527 | -1.52537 | +0.230 | -0.92289 | -0.0225 | -2.43528 | -0.0089 | -3.83232 | -0.0153 | outside | within | within | +0.508 | +0.355 | -0.0266 |

Pre-set sentence (W3 > 0.15 deg => the 0.95 R reference is discretisation-limited), whole list: **TRUE**; carried by ['O6', 'G2', 'G3', 'G4']; of which refinements of q0: none.

Node-height convention floor (V0): the chain's arc-fraction heights differ from the source's z = L eta by at most 0.0762 m; W1 / W2 / W3 read at the source's heights: W1 -0.90356 (chain -0.90040), W2 -2.43109 (chain -2.42635), W3 -3.81865 (chain -3.81700).
