# T13 (S9) shell EI vs BD+SONATA EI, iea34 N20

mesh: v2 mesh: mesher=gmsh chord N=20 AR=1 min_band=2/1.0 eta=(0.0, 1.0) skin=mid nodes=29426 elements=30209 sections=22432 cache=065dda06aad3fc05 env={'V2_BLADE_CHORD_DIVISIONS': '20'}
shell EI: reused from /scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s0/iea34/N20/ei_sonata/result.json (job 11765650); blade length 63.0 m; stations 49 (z 0.58-62.53 m)
axes: shell: tangent-frame EI = |M| / kappa, with M the moment of the global tip force (+Y flap, +X edge) about the edge axis (global X projected normal to the station tangent) resp. the flap axis (tangent x edge) and kappa the rate of the station rigid rotation about that axis (twist NOT removed: the axes are the untwisted global ones); BD deck and SONATA 'principal': ei_flap_ec / ei_edge_ec of beam_reference.load_beamdyn_blade = smaller / larger eigenvalue of K[3:5,3:5] - k k^T / K33 (k = K[2,3:5]), i.e. the elastic-centre principal bending stiffness of the section frame; 'load_case': 1 / K^-1[4,4] resp. [3,3] of the full 6x6 (the deck column of the S-1 test's load-case reference).

## shell / SONATA-adh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 0.776 (0.525-1.097) | 0.843 (0.689-1.004) |
| 0.1-0.2 | 4 | 0.807 (0.587-0.949) | 0.769 (0.688-0.832) |
| 0.2-0.5 | 14 | 0.962 (0.912-1.022) | 1.057 (0.987-1.141) |
| 0.5-0.85 | 16 | 0.990 (0.884-1.096) | 0.974 (0.732-1.059) |
| 0.85-1 | 9 | 0.627 (0.245-0.931) | 0.764 (0.214-1.019) |

## shell / SONATA-noadh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 0.776 (0.525-1.097) | 0.843 (0.689-1.004) |
| 0.1-0.2 | 4 | 0.807 (0.587-0.949) | 0.769 (0.688-0.832) |
| 0.2-0.5 | 14 | 0.964 (0.916-1.023) | 1.100 (1.001-1.191) |
| 0.5-0.85 | 16 | 0.991 (0.884-1.097) | 1.012 (0.748-1.109) |
| 0.85-1 | 9 | 0.627 (0.245-0.932) | 0.796 (0.214-1.085) |

## shell / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 0.790 (0.541-1.101) | 0.872 (0.735-1.010) |
| 0.1-0.2 | 4 | 0.790 (0.596-0.912) | 0.815 (0.722-0.881) |
| 0.2-0.5 | 14 | 0.997 (0.953-1.034) | 1.001 (0.915-1.215) |
| 0.5-0.85 | 16 | 0.986 (0.898-1.034) | 0.971 (0.744-1.069) |
| 0.85-1 | 9 | 0.630 (0.245-0.938) | 0.805 (0.213-1.096) |

## SONATA-adh / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 1.021 (1.003-1.030) | 1.037 (1.005-1.066) |
| 0.1-0.2 | 4 | 0.982 (0.961-1.015) | 1.059 (1.051-1.069) |
| 0.2-0.5 | 14 | 1.037 (0.980-1.057) | 0.946 (0.908-1.065) |
| 0.5-0.85 | 16 | 0.998 (0.933-1.031) | 0.999 (0.915-1.064) |
| 0.85-1 | 9 | 1.004 (0.999-1.013) | 1.041 (0.996-1.082) |

## SONATA-noadh / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 1.021 (1.003-1.030) | 1.037 (1.005-1.066) |
| 0.1-0.2 | 4 | 0.982 (0.961-1.015) | 1.059 (1.051-1.069) |
| 0.2-0.5 | 14 | 1.035 (0.980-1.056) | 0.910 (0.869-1.065) |
| 0.5-0.85 | 16 | 0.998 (0.932-1.031) | 0.963 (0.874-1.029) |
| 0.85-1 | 9 | 1.003 (0.999-1.012) | 1.008 (0.996-1.039) |

## shell / SONATA-adh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 0.776 (0.524-1.097) | 0.844 (0.692-1.004) |
| 0.1-0.2 | 4 | 0.799 (0.584-0.939) | 0.785 (0.704-0.860) |
| 0.2-0.5 | 14 | 0.953 (0.896-1.000) | 1.074 (1.007-1.192) |
| 0.5-0.85 | 16 | 0.988 (0.882-1.092) | 0.979 (0.737-1.063) |
| 0.85-1 | 9 | 0.626 (0.245-0.930) | 0.768 (0.215-1.023) |

## shell / SONATA-noadh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 0.776 (0.524-1.097) | 0.844 (0.692-1.004) |
| 0.1-0.2 | 4 | 0.799 (0.584-0.939) | 0.785 (0.704-0.860) |
| 0.2-0.5 | 14 | 0.953 (0.896-1.000) | 1.120 (1.045-1.229) |
| 0.5-0.85 | 16 | 0.988 (0.882-1.092) | 1.018 (0.753-1.112) |
| 0.85-1 | 9 | 0.627 (0.245-0.931) | 0.800 (0.215-1.090) |

## shell / deck, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 0.788 (0.539-1.100) | 0.875 (0.737-1.011) |
| 0.1-0.2 | 4 | 0.787 (0.595-0.909) | 0.819 (0.727-0.890) |
| 0.2-0.5 | 14 | 0.992 (0.942-1.033) | 1.010 (0.915-1.235) |
| 0.5-0.85 | 16 | 0.985 (0.896-1.033) | 0.975 (0.748-1.074) |
| 0.85-1 | 9 | 0.629 (0.245-0.936) | 0.809 (0.214-1.102) |

## LC2 (flap EI), load 223052: EB tips on the shell stations [m]

| EI of | EB tip | per band (0-.1, .1-.2, .2-.5, .5-.85, .85-1) | EB on native stations |
|---|---|---|---|
| shell | 53.8159 | 1.376, 2.066, 5.161, 13.595, 31.618 | - |
| deck | 39.8056 | 0.972, 1.625, 5.159, 13.436, 18.614 | 42.0016 |
| adh | 39.6161 | 0.951, 1.655, 4.969, 13.476, 18.565 | 41.8232 |
| noadh | 39.6412 | 0.951, 1.655, 4.977, 13.482, 18.577 | 41.8473 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.425, +0.412, +0.191, +0.119, +13.053  (sum +14.200 m = +14.200)
- vs noadh: +0.425, +0.412, +0.184, +0.112, +13.042  (sum +14.175 m = +14.175)
- vs deck: +0.403, +0.442, +0.002, +0.159, +13.004  (sum +14.010 m = +14.010)

chain FE_shell 58.1812 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s0/iea34/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/bd/s0/iea34/N20/report_bd/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.0811 (+8.11 %) | 1.3584 (+35.84 %) | 0.8976 (-10.24 %) | 1.31824 | 1.31824 (+31.82 %) | -2.2e-16 |
| noadh | 1.0811 (+8.11 %) | 1.3576 (+35.76 %) | 0.8979 (-10.21 %) | 1.31780 | 1.31780 (+31.78 %) | -2.2e-16 |
| deck | 1.0811 (+8.11 %) | 1.3520 (+35.20 %) | 0.8985 (-10.15 %) | 1.31332 | 1.31332 (+31.33 %) | -3.3e-16 |

## LC3 (edge EI), load 303730: EB tips on the shell stations [m]

| EI of | EB tip | per band (0-.1, .1-.2, .2-.5, .5-.85, .85-1) | EB on native stations |
|---|---|---|---|
| shell | 18.7353 | 1.209, 1.287, 3.936, 8.497, 3.806 | - |
| deck | 17.4963 | 1.032, 1.079, 3.893, 8.376, 3.115 | 17.5928 |
| adh | 17.5209 | 0.994, 1.019, 4.143, 8.396, 2.968 | 17.6171 |
| noadh | 18.1483 | 0.994, 1.019, 4.322, 8.729, 3.084 | 18.2446 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.214, +0.268, -0.207, +0.101, +0.838  (sum +1.214 m = +1.214)
- vs noadh: +0.214, +0.268, -0.386, -0.232, +0.722  (sum +0.587 m = +0.587)
- vs deck: +0.176, +0.208, +0.043, +0.121, +0.691  (sum +1.239 m = +1.239)

chain FE_shell 20.2946 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s0/iea34/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/bd/s0/iea34/N20/report_bd/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.0832 (+8.32 %) | 1.0693 (+6.93 %) | 0.9450 (-5.50 %) | 1.09456 | 1.09456 (+9.46 %) | 0.0e+00 |
| noadh | 1.0832 (+8.32 %) | 1.0323 (+3.23 %) | 0.9459 (-5.41 %) | 1.05777 | 1.05777 (+5.78 %) | 0.0e+00 |
| deck | 1.0832 (+8.32 %) | 1.0708 (+7.08 %) | 0.9427 (-5.73 %) | 1.09343 | 1.09343 (+9.34 %) | 0.0e+00 |

