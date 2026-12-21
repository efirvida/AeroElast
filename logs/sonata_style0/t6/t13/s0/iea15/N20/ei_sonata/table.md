# T13 (S9) shell EI vs BD+SONATA EI, iea15 N20

mesh: v2 mesh: mesher=gmsh chord N=20 AR=1 min_band=2/1.0 eta=(0.0, 1.0) skin=mid nodes=38485 elements=39648 sections=33017 cache=b2eef6e47cbe93c9 env={'V2_BLADE_CHORD_DIVISIONS': '20'}
shell EI: reused from /scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s0/iea15/N20/ei_sonata/result.json (job None); blade length 117.0 m; stations 49 (z 1.12-115.80 m)
axes: shell: tangent-frame EI = |M| / kappa, with M the moment of the global tip force (+Y flap, +X edge) about the edge axis (global X projected normal to the station tangent) resp. the flap axis (tangent x edge) and kappa the rate of the station rigid rotation about that axis (twist NOT removed: the axes are the untwisted global ones); BD deck and SONATA 'principal': ei_flap_ec / ei_edge_ec of beam_reference.load_beamdyn_blade = smaller / larger eigenvalue of K[3:5,3:5] - k k^T / K33 (k = K[2,3:5]), i.e. the elastic-centre principal bending stiffness of the section frame; 'load_case': 1 / K^-1[4,4] resp. [3,3] of the full 6x6 (the deck column of the S-1 test's load-case reference).

## shell / SONATA-adh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 1.007 (0.908-1.102) | 0.949 (0.821-1.011) |
| 0.1-0.2 | 5 | 0.949 (0.904-1.043) | 0.832 (0.811-0.857) |
| 0.2-0.5 | 15 | 1.056 (0.945-1.129) | 1.027 (0.872-1.086) |
| 0.5-0.85 | 17 | 1.012 (0.942-1.128) | 1.030 (0.964-1.082) |
| 0.85-1 | 7 | 1.046 (0.930-1.489) | 1.127 (0.974-1.672) |

## shell / SONATA-noadh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 1.007 (0.908-1.102) | 0.949 (0.821-1.011) |
| 0.1-0.2 | 5 | 0.949 (0.904-1.043) | 0.832 (0.811-0.857) |
| 0.2-0.5 | 15 | 1.056 (0.945-1.129) | 1.034 (0.873-1.095) |
| 0.5-0.85 | 17 | 1.012 (0.942-1.128) | 1.038 (0.969-1.091) |
| 0.85-1 | 7 | 1.046 (0.930-1.489) | 1.139 (0.981-1.691) |

## shell / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 1.026 (0.955-1.119) | 0.963 (0.848-1.028) |
| 0.1-0.2 | 5 | 0.991 (0.949-1.065) | 0.856 (0.836-0.881) |
| 0.2-0.5 | 15 | 1.066 (1.008-1.085) | 0.949 (0.865-1.062) |
| 0.5-0.85 | 17 | 1.027 (0.978-1.066) | 0.954 (0.782-1.100) |
| 0.85-1 | 7 | 1.054 (0.940-1.496) | 0.725 (0.625-0.996) |

## SONATA-adh / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 1.020 (1.000-1.052) | 1.015 (1.000-1.032) |
| 0.1-0.2 | 5 | 1.045 (1.021-1.065) | 1.030 (1.012-1.054) |
| 0.2-0.5 | 15 | 1.011 (0.951-1.067) | 0.925 (0.865-1.015) |
| 0.5-0.85 | 17 | 1.017 (0.942-1.061) | 0.924 (0.779-1.032) |
| 0.85-1 | 7 | 1.007 (1.004-1.013) | 0.650 (0.588-0.749) |

## SONATA-noadh / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 1.020 (1.000-1.052) | 1.015 (1.000-1.032) |
| 0.1-0.2 | 5 | 1.045 (1.021-1.065) | 1.030 (1.012-1.054) |
| 0.2-0.5 | 15 | 1.010 (0.951-1.067) | 0.919 (0.859-1.013) |
| 0.5-0.85 | 17 | 1.017 (0.942-1.061) | 0.917 (0.775-1.025) |
| 0.85-1 | 7 | 1.007 (1.004-1.013) | 0.644 (0.581-0.744) |

## shell / SONATA-adh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 0.997 (0.888-1.097) | 0.960 (0.846-1.017) |
| 0.1-0.2 | 5 | 0.927 (0.881-1.021) | 0.863 (0.841-0.891) |
| 0.2-0.5 | 15 | 1.051 (0.926-1.129) | 1.036 (0.902-1.090) |
| 0.5-0.85 | 17 | 1.012 (0.942-1.128) | 1.031 (0.964-1.083) |
| 0.85-1 | 7 | 1.046 (0.930-1.489) | 1.128 (0.974-1.672) |

## shell / SONATA-noadh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 0.997 (0.888-1.097) | 0.960 (0.846-1.017) |
| 0.1-0.2 | 5 | 0.927 (0.881-1.021) | 0.863 (0.841-0.891) |
| 0.2-0.5 | 15 | 1.051 (0.926-1.129) | 1.043 (0.903-1.098) |
| 0.5-0.85 | 17 | 1.012 (0.942-1.128) | 1.038 (0.969-1.091) |
| 0.85-1 | 7 | 1.046 (0.930-1.489) | 1.139 (0.981-1.691) |

## shell / deck, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 1.014 (0.933-1.111) | 0.976 (0.875-1.037) |
| 0.1-0.2 | 5 | 0.969 (0.928-1.044) | 0.888 (0.866-0.913) |
| 0.2-0.5 | 15 | 1.064 (0.991-1.085) | 0.953 (0.874-1.062) |
| 0.5-0.85 | 17 | 1.027 (0.978-1.066) | 0.954 (0.782-1.100) |
| 0.85-1 | 7 | 1.054 (0.940-1.496) | 0.725 (0.625-0.996) |

## LC2 (flap EI), load 1e+06: EB tips on the shell stations [m]

| EI of | EB tip | per band (0-.1, .1-.2, .2-.5, .5-.85, .85-1) | EB on native stations |
|---|---|---|---|
| shell | 77.2445 | 1.614, 3.906, 18.056, 37.309, 16.359 | - |
| deck | 79.0720 | 1.643, 3.884, 19.250, 38.167, 16.127 | 79.3438 |
| adh | 77.8912 | 1.606, 3.721, 19.048, 37.532, 15.984 | 78.1342 |
| noadh | 77.8934 | 1.606, 3.721, 19.050, 37.533, 15.984 | 78.1365 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.008, +0.185, -0.991, -0.224, +0.375  (sum -0.647 m = -0.647)
- vs noadh: +0.008, +0.185, -0.993, -0.224, +0.375  (sum -0.649 m = -0.649)
- vs deck: -0.029, +0.022, -1.194, -0.858, +0.232  (sum -1.827 m = -1.827)

chain FE_shell 85.0864 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s0/iea15/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/bd/s0/iea15/N20/report_bd/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.1015 (+10.15 %) | 0.9917 (-0.83 %) | 0.9600 (-4.00 %) | 1.04870 | 1.04870 (+4.87 %) | 0.0e+00 |
| noadh | 1.1015 (+10.15 %) | 0.9917 (-0.83 %) | 0.9571 (-4.29 %) | 1.04552 | 1.04552 (+4.55 %) | 2.2e-16 |
| deck | 1.1015 (+10.15 %) | 0.9769 (-2.31 %) | 0.9611 (-3.89 %) | 1.03419 | 1.03419 (+3.42 %) | 2.2e-16 |

## LC3 (edge EI), load 1e+06: EB tips on the shell stations [m]

| EI of | EB tip | per band (0-.1, .1-.2, .2-.5, .5-.85, .85-1) | EB on native stations |
|---|---|---|---|
| shell | 35.8589 | 1.481, 2.667, 9.133, 16.512, 6.067 | - |
| deck | 31.8368 | 1.411, 2.285, 8.595, 15.330, 4.217 | 31.9099 |
| adh | 35.9191 | 1.388, 2.221, 9.327, 16.841, 6.142 | 36.0261 |
| noadh | 36.1622 | 1.388, 2.221, 9.394, 16.964, 6.195 | 36.2703 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.093, +0.445, -0.194, -0.329, -0.075  (sum -0.060 m = -0.060)
- vs noadh: +0.093, +0.445, -0.261, -0.452, -0.128  (sum -0.303 m = -0.303)
- vs deck: +0.070, +0.381, +0.538, +1.182, +1.850  (sum +4.022 m = +4.022)

chain FE_shell 38.5814 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s0/iea15/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/bd/s0/iea15/N20/report_bd/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.0759 (+7.59 %) | 0.9983 (-0.17 %) | 0.9273 (-7.27 %) | 0.99603 | 0.99603 (-0.40 %) | -1.1e-16 |
| noadh | 1.0759 (+7.59 %) | 0.9916 (-0.84 %) | 0.9197 (-8.03 %) | 0.98128 | 0.98128 (-1.87 %) | 2.2e-16 |
| deck | 1.0759 (+7.59 %) | 1.1263 (+12.63 %) | 0.9236 (-7.64 %) | 1.11929 | 1.11929 (+11.93 %) | 0.0e+00 |

