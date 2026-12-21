# T13 (S9) shell EI vs BD+SONATA EI, iea34 N20

mesh: v2 mesh: mesher=gmsh chord N=20 AR=1 min_band=2/1.0 eta=(0.0, 1.0) skin=mid nodes=29426 elements=30209 sections=22432 cache=065dda06aad3fc05 env={'V2_BLADE_CHORD_DIVISIONS': '20'}
shell EI: reused from /scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s2/iea34/N20/ei_sonata/result.json (job 11765650); blade length 63.0 m; stations 49 (z 0.58-62.53 m)
axes: shell: tangent-frame EI = |M| / kappa, with M the moment of the global tip force (+Y flap, +X edge) about the edge axis (global X projected normal to the station tangent) resp. the flap axis (tangent x edge) and kappa the rate of the station rigid rotation about that axis (twist NOT removed: the axes are the untwisted global ones); BD deck and SONATA 'principal': ei_flap_ec / ei_edge_ec of beam_reference.load_beamdyn_blade = smaller / larger eigenvalue of K[3:5,3:5] - k k^T / K33 (k = K[2,3:5]), i.e. the elastic-centre principal bending stiffness of the section frame; 'load_case': 1 / K^-1[4,4] resp. [3,3] of the full 6x6 (the deck column of the S-1 test's load-case reference).

## shell / SONATA-adh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 0.776 (0.526-1.097) | 0.843 (0.689-1.004) |
| 0.1-0.2 | 4 | 0.817 (0.589-0.962) | 0.774 (0.692-0.841) |
| 0.2-0.5 | 14 | 1.010 (0.966-1.061) | 1.092 (1.006-1.173) |
| 0.5-0.85 | 16 | 1.019 (0.897-1.135) | 1.022 (0.770-1.107) |
| 0.85-1 | 9 | 0.630 (0.245-0.937) | 0.772 (0.214-1.029) |

## shell / SONATA-noadh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 0.776 (0.526-1.097) | 0.843 (0.689-1.004) |
| 0.1-0.2 | 4 | 0.817 (0.589-0.962) | 0.774 (0.692-0.841) |
| 0.2-0.5 | 14 | 1.011 (0.971-1.062) | 1.138 (1.021-1.235) |
| 0.5-0.85 | 16 | 1.020 (0.897-1.136) | 1.063 (0.788-1.161) |
| 0.85-1 | 9 | 0.630 (0.245-0.938) | 0.805 (0.214-1.096) |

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
| 0-0.1 | 6 | 1.021 (1.003-1.030) | 1.036 (1.005-1.065) |
| 0.1-0.2 | 4 | 0.971 (0.948-1.011) | 1.053 (1.044-1.067) |
| 0.2-0.5 | 14 | 0.988 (0.950-1.002) | 0.917 (0.870-1.049) |
| 0.5-0.85 | 16 | 0.970 (0.901-1.001) | 0.953 (0.875-1.023) |
| 0.85-1 | 9 | 1.000 (0.999-1.001) | 1.033 (0.996-1.065) |

## SONATA-noadh / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 1.021 (1.003-1.030) | 1.036 (1.005-1.065) |
| 0.1-0.2 | 4 | 0.971 (0.948-1.011) | 1.053 (1.044-1.067) |
| 0.2-0.5 | 14 | 0.986 (0.949-1.001) | 0.880 (0.830-1.048) |
| 0.5-0.85 | 16 | 0.970 (0.900-1.000) | 0.916 (0.834-0.989) |
| 0.85-1 | 9 | 1.000 (0.999-1.000) | 0.999 (0.996-1.005) |

## shell / SONATA-adh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 0.776 (0.525-1.097) | 0.844 (0.692-1.004) |
| 0.1-0.2 | 4 | 0.810 (0.587-0.952) | 0.790 (0.708-0.868) |
| 0.2-0.5 | 14 | 1.001 (0.951-1.040) | 1.109 (1.047-1.209) |
| 0.5-0.85 | 16 | 1.017 (0.895-1.131) | 1.027 (0.774-1.112) |
| 0.85-1 | 9 | 0.629 (0.245-0.935) | 0.776 (0.215-1.033) |

## shell / SONATA-noadh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 6 | 0.776 (0.525-1.097) | 0.844 (0.692-1.004) |
| 0.1-0.2 | 4 | 0.810 (0.587-0.952) | 0.790 (0.708-0.868) |
| 0.2-0.5 | 14 | 1.001 (0.951-1.040) | 1.157 (1.063-1.270) |
| 0.5-0.85 | 16 | 1.017 (0.895-1.131) | 1.069 (0.793-1.165) |
| 0.85-1 | 9 | 0.629 (0.245-0.936) | 0.809 (0.215-1.101) |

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
| adh | 40.3138 | 0.952, 1.678, 5.215, 13.861, 18.608 | 42.5161 |
| noadh | 40.3388 | 0.952, 1.678, 5.221, 13.868, 18.620 | 42.5401 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.424, +0.388, -0.054, -0.266, +13.010  (sum +13.502 m = +13.502)
- vs noadh: +0.424, +0.388, -0.061, -0.273, +12.999  (sum +13.477 m = +13.477)
- vs deck: +0.403, +0.442, +0.002, +0.159, +13.004  (sum +14.010 m = +14.010)

chain FE_shell 58.1812 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s2/iea34/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/l3xm/iea34/bd/iea34/N20/report_bd/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.0811 (+8.11 %) | 1.3349 (+33.49 %) | 0.8993 (-10.07 %) | 1.29788 | 1.29788 (+29.79 %) | -2.2e-16 |
| noadh | 1.0811 (+8.11 %) | 1.3341 (+33.41 %) | 0.8996 (-10.04 %) | 1.29744 | 1.29744 (+29.74 %) | 2.2e-16 |
| deck | 1.0811 (+8.11 %) | 1.3520 (+35.20 %) | 0.8985 (-10.15 %) | 1.31332 | 1.31332 (+31.33 %) | -3.3e-16 |

## LC3 (edge EI), load 303730: EB tips on the shell stations [m]

| EI of | EB tip | per band (0-.1, .1-.2, .2-.5, .5-.85, .85-1) | EB on native stations |
|---|---|---|---|
| shell | 18.7353 | 1.209, 1.287, 3.936, 8.497, 3.806 | - |
| deck | 17.4963 | 1.032, 1.079, 3.893, 8.376, 3.115 | 17.5928 |
| adh | 18.1113 | 0.995, 1.026, 4.284, 8.809, 2.998 | 18.2075 |
| noadh | 18.7886 | 0.995, 1.026, 4.475, 9.176, 3.117 | 18.8849 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.214, +0.262, -0.348, -0.312, +0.808  (sum +0.624 m = +0.624)
- vs noadh: +0.214, +0.261, -0.539, -0.679, +0.689  (sum -0.053 m = -0.053)
- vs deck: +0.176, +0.208, +0.043, +0.121, +0.691  (sum +1.239 m = +1.239)

chain FE_shell 20.2946 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s2/iea34/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/l3xm/iea34/bd/iea34/N20/report_bd/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.0832 (+8.32 %) | 1.0345 (+3.45 %) | 0.9454 (-5.46 %) | 1.05942 | 1.05942 (+5.94 %) | 2.2e-16 |
| noadh | 1.0832 (+8.32 %) | 0.9972 (-0.28 %) | 0.9465 (-5.35 %) | 1.02232 | 1.02232 (+2.23 %) | 0.0e+00 |
| deck | 1.0832 (+8.32 %) | 1.0708 (+7.08 %) | 0.9427 (-5.73 %) | 1.09343 | 1.09343 (+9.34 %) | 0.0e+00 |

