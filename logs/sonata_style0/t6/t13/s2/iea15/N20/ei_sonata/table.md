# T13 (S9) shell EI vs BD+SONATA EI, iea15 N20

mesh: v2 mesh: mesher=gmsh chord N=20 AR=1 min_band=2/1.0 eta=(0.0, 1.0) skin=mid nodes=38485 elements=39648 sections=33017 cache=b2eef6e47cbe93c9 env={'V2_BLADE_CHORD_DIVISIONS': '20'}
shell EI: reused from /scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s2/iea15/N20/ei_sonata/result.json (job None); blade length 117.0 m; stations 49 (z 1.12-115.80 m)
axes: shell: tangent-frame EI = |M| / kappa, with M the moment of the global tip force (+Y flap, +X edge) about the edge axis (global X projected normal to the station tangent) resp. the flap axis (tangent x edge) and kappa the rate of the station rigid rotation about that axis (twist NOT removed: the axes are the untwisted global ones); BD deck and SONATA 'principal': ei_flap_ec / ei_edge_ec of beam_reference.load_beamdyn_blade = smaller / larger eigenvalue of K[3:5,3:5] - k k^T / K33 (k = K[2,3:5]), i.e. the elastic-centre principal bending stiffness of the section frame; 'load_case': 1 / K^-1[4,4] resp. [3,3] of the full 6x6 (the deck column of the S-1 test's load-case reference).

## shell / SONATA-adh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 1.007 (0.920-1.097) | 0.949 (0.825-1.010) |
| 0.1-0.2 | 5 | 0.977 (0.923-1.064) | 0.845 (0.817-0.868) |
| 0.2-0.5 | 15 | 1.144 (1.006-1.218) | 1.087 (0.910-1.149) |
| 0.5-0.85 | 17 | 1.068 (0.978-1.205) | 1.094 (1.009-1.151) |
| 0.85-1 | 7 | 1.054 (0.940-1.496) | 1.147 (1.000-1.689) |

## shell / SONATA-noadh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 1.007 (0.920-1.097) | 0.949 (0.825-1.010) |
| 0.1-0.2 | 5 | 0.977 (0.923-1.064) | 0.845 (0.817-0.868) |
| 0.2-0.5 | 15 | 1.144 (1.006-1.218) | 1.095 (0.912-1.158) |
| 0.5-0.85 | 17 | 1.068 (0.978-1.205) | 1.102 (1.014-1.160) |
| 0.85-1 | 7 | 1.054 (0.940-1.496) | 1.159 (1.008-1.709) |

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
| 0-0.1 | 5 | 1.019 (1.000-1.039) | 1.015 (1.000-1.027) |
| 0.1-0.2 | 5 | 1.014 (1.001-1.034) | 1.014 (1.005-1.023) |
| 0.2-0.5 | 15 | 0.934 (0.881-1.002) | 0.874 (0.825-0.972) |
| 0.5-0.85 | 17 | 0.965 (0.882-1.002) | 0.871 (0.753-0.970) |
| 0.85-1 | 7 | 1.000 (1.000-1.000) | 0.638 (0.582-0.727) |

## SONATA-noadh / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 1.019 (1.000-1.039) | 1.015 (1.000-1.027) |
| 0.1-0.2 | 5 | 1.014 (1.001-1.034) | 1.014 (1.005-1.023) |
| 0.2-0.5 | 15 | 0.933 (0.881-1.002) | 0.868 (0.819-0.970) |
| 0.5-0.85 | 17 | 0.965 (0.882-1.002) | 0.864 (0.748-0.963) |
| 0.85-1 | 7 | 1.000 (0.999-1.000) | 0.632 (0.575-0.722) |

## shell / SONATA-adh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 0.997 (0.901-1.091) | 0.960 (0.848-1.017) |
| 0.1-0.2 | 5 | 0.957 (0.902-1.043) | 0.875 (0.844-0.899) |
| 0.2-0.5 | 15 | 1.138 (0.987-1.218) | 1.096 (0.939-1.150) |
| 0.5-0.85 | 17 | 1.068 (0.978-1.205) | 1.094 (1.009-1.152) |
| 0.85-1 | 7 | 1.054 (0.940-1.496) | 1.147 (1.000-1.689) |

## shell / SONATA-noadh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 5 | 0.997 (0.901-1.091) | 0.960 (0.848-1.017) |
| 0.1-0.2 | 5 | 0.957 (0.902-1.043) | 0.875 (0.844-0.899) |
| 0.2-0.5 | 15 | 1.138 (0.987-1.218) | 1.104 (0.941-1.160) |
| 0.5-0.85 | 17 | 1.068 (0.978-1.205) | 1.103 (1.014-1.161) |
| 0.85-1 | 7 | 1.054 (0.940-1.496) | 1.159 (1.008-1.709) |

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
| adh | 81.7115 | 1.608, 3.834, 20.630, 39.510, 16.129 | 81.9568 |
| noadh | 81.7140 | 1.608, 3.834, 20.632, 39.511, 16.130 | 81.9592 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.007, +0.071, -2.573, -2.202, +0.230  (sum -4.467 m = -4.467)
- vs noadh: +0.007, +0.071, -2.576, -2.202, +0.230  (sum -4.469 m = -4.469)
- vs deck: -0.029, +0.022, -1.194, -0.858, +0.232  (sum -1.827 m = -1.827)

chain FE_shell 85.0864 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s2/iea15/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/l3xm/t2/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.1015 (+10.15 %) | 0.9453 (-5.47 %) | 0.9619 (-3.81 %) | 1.00163 | 1.00163 (+0.16 %) | 0.0e+00 |
| noadh | 1.1015 (+10.15 %) | 0.9453 (-5.47 %) | 0.9591 (-4.09 %) | 0.99869 | 0.99869 (-0.13 %) | -1.1e-16 |
| deck | 1.1015 (+10.15 %) | 0.9769 (-2.31 %) | 0.9611 (-3.89 %) | 1.03419 | 1.03419 (+3.42 %) | 2.2e-16 |

## LC3 (edge EI), load 1e+06: EB tips on the shell stations [m]

| EI of | EB tip | per band (0-.1, .1-.2, .2-.5, .5-.85, .85-1) | EB on native stations |
|---|---|---|---|
| shell | 35.8589 | 1.481, 2.667, 9.133, 16.512, 6.067 | - |
| deck | 31.8368 | 1.411, 2.285, 8.595, 15.330, 4.217 | 31.9099 |
| adh | 37.6580 | 1.388, 2.256, 9.850, 17.878, 6.285 | 37.7681 |
| noadh | 37.9300 | 1.388, 2.256, 9.925, 18.019, 6.342 | 38.0414 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.092, +0.410, -0.717, -1.366, -0.218  (sum -1.799 m = -1.799)
- vs noadh: +0.092, +0.410, -0.792, -1.507, -0.275  (sum -2.071 m = -2.071)
- vs deck: +0.070, +0.381, +0.538, +1.182, +1.850  (sum +4.022 m = +4.022)

chain FE_shell 38.5814 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s2/iea15/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/l3xm/t2/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.0759 (+7.59 %) | 0.9522 (-4.78 %) | 0.9290 (-7.10 %) | 0.95182 | 0.95182 (-4.82 %) | 2.2e-16 |
| noadh | 1.0759 (+7.59 %) | 0.9454 (-5.46 %) | 0.9217 (-7.83 %) | 0.93753 | 0.93753 (-6.25 %) | 0.0e+00 |
| deck | 1.0759 (+7.59 %) | 1.1263 (+12.63 %) | 0.9236 (-7.64 %) | 1.11929 | 1.11929 (+11.93 %) | 0.0e+00 |

