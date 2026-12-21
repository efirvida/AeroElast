# T13 (S9) shell EI vs BD+SONATA EI, iea22 N20

mesh: v2 mesh: mesher=gmsh chord N=20 AR=1 min_band=2/1.0 eta=(0.0, 1.0) skin=mid nodes=50075 elements=51749 sections=44327 cache=eceb7ebfac77d90c env={'V2_BLADE_CHORD_DIVISIONS': '20'}
shell EI: reused from /scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s0/iea22/N20/ei_sonata/result.json (job None); blade length 137.8 m; stations 101 (z 0.77-137.46 m)
axes: shell: tangent-frame EI = |M| / kappa, with M the moment of the global tip force (+Y flap, +X edge) about the edge axis (global X projected normal to the station tangent) resp. the flap axis (tangent x edge) and kappa the rate of the station rigid rotation about that axis (twist NOT removed: the axes are the untwisted global ones); BD deck and SONATA 'principal': ei_flap_ec / ei_edge_ec of beam_reference.load_beamdyn_blade = smaller / larger eigenvalue of K[3:5,3:5] - k k^T / K33 (k = K[2,3:5]), i.e. the elastic-centre principal bending stiffness of the section frame; 'load_case': 1 / K^-1[4,4] resp. [3,3] of the full 6x6 (the deck column of the S-1 test's load-case reference).

## shell / SONATA-adh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 1.006 (0.669-1.175) | 0.794 (0.598-1.150) |
| 0.1-0.2 | 10 | 0.971 (0.882-1.059) | 0.761 (0.670-0.857) |
| 0.2-0.5 | 30 | 1.009 (0.978-1.036) | 1.001 (0.906-1.040) |
| 0.5-0.85 | 35 | 1.015 (0.969-1.135) | 1.050 (0.987-1.103) |
| 0.85-1 | 16 | 0.837 (0.091-1.167) | 0.895 (0.160-1.118) |

## shell / SONATA-noadh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 1.006 (0.669-1.175) | 0.794 (0.598-1.150) |
| 0.1-0.2 | 10 | 0.971 (0.882-1.059) | 0.761 (0.670-0.857) |
| 0.2-0.5 | 30 | 1.009 (0.978-1.036) | 1.006 (0.906-1.050) |
| 0.5-0.85 | 35 | 1.015 (0.969-1.136) | 1.057 (0.993-1.106) |
| 0.85-1 | 16 | 0.837 (0.091-1.167) | 0.898 (0.160-1.122) |

## shell / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 0.963 (0.603-1.172) | 0.736 (0.555-1.072) |
| 0.1-0.2 | 10 | 0.942 (0.858-1.017) | 0.766 (0.673-0.846) |
| 0.2-0.5 | 30 | 0.991 (0.963-1.003) | 0.948 (0.857-0.981) |
| 0.5-0.85 | 35 | 0.983 (0.967-1.000) | 0.979 (0.935-1.019) |
| 0.85-1 | 16 | 0.740 (0.090-0.995) | 0.756 (0.135-0.941) |

## SONATA-adh / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 0.953 (0.883-0.998) | 0.929 (0.835-0.992) |
| 0.1-0.2 | 10 | 0.971 (0.948-0.995) | 1.006 (0.972-1.018) |
| 0.2-0.5 | 30 | 0.982 (0.959-0.998) | 0.947 (0.942-0.954) |
| 0.5-0.85 | 35 | 0.972 (0.863-1.005) | 0.933 (0.850-0.965) |
| 0.85-1 | 16 | 0.909 (0.853-0.995) | 0.843 (0.830-0.850) |

## SONATA-noadh / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 0.953 (0.883-0.998) | 0.929 (0.835-0.992) |
| 0.1-0.2 | 10 | 0.971 (0.948-0.995) | 1.006 (0.972-1.018) |
| 0.2-0.5 | 30 | 0.982 (0.959-0.998) | 0.942 (0.934-0.952) |
| 0.5-0.85 | 35 | 0.972 (0.863-1.005) | 0.927 (0.848-0.960) |
| 0.85-1 | 16 | 0.909 (0.853-0.995) | 0.840 (0.830-0.846) |

## shell / SONATA-adh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 0.907 (0.634-1.174) | 0.875 (0.702-1.150) |
| 0.1-0.2 | 10 | 0.929 (0.867-0.982) | 0.810 (0.711-0.884) |
| 0.2-0.5 | 30 | 1.004 (0.962-1.035) | 1.010 (0.934-1.042) |
| 0.5-0.85 | 35 | 1.014 (0.969-1.134) | 1.052 (0.989-1.107) |
| 0.85-1 | 16 | 0.836 (0.091-1.166) | 0.897 (0.161-1.120) |

## shell / SONATA-noadh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 0.907 (0.634-1.174) | 0.875 (0.702-1.150) |
| 0.1-0.2 | 10 | 0.929 (0.867-0.982) | 0.811 (0.711-0.884) |
| 0.2-0.5 | 30 | 1.004 (0.962-1.035) | 1.016 (0.935-1.051) |
| 0.5-0.85 | 35 | 1.014 (0.969-1.134) | 1.058 (0.995-1.110) |
| 0.85-1 | 16 | 0.836 (0.091-1.166) | 0.900 (0.161-1.123) |

## shell / deck, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 0.813 (0.505-1.062) | 0.872 (0.685-1.136) |
| 0.1-0.2 | 10 | 0.895 (0.824-0.943) | 0.820 (0.724-0.886) |
| 0.2-0.5 | 30 | 0.987 (0.963-1.000) | 0.956 (0.880-0.985) |
| 0.5-0.85 | 35 | 0.983 (0.967-0.999) | 0.980 (0.939-1.020) |
| 0.85-1 | 16 | 0.739 (0.090-0.994) | 0.757 (0.135-0.944) |

## LC2 (flap EI), load 1.03041e+06: EB tips on the shell stations [m]

| EI of | EB tip | per band (0-.1, .1-.2, .2-.5, .5-.85, .85-1) | EB on native stations |
|---|---|---|---|
| shell | 104.5992 | 2.147, 4.219, 19.522, 52.726, 25.985 | - |
| deck | 95.9562 | 2.017, 3.961, 19.318, 51.910, 18.751 | 96.0382 |
| adh | 100.8424 | 2.107, 4.072, 19.711, 53.740, 21.213 | 100.9336 |
| noadh | 100.8446 | 2.107, 4.072, 19.712, 53.740, 21.213 | 100.9357 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.040, +0.147, -0.188, -1.014, +4.772  (sum +3.757 m = +3.757)
- vs noadh: +0.040, +0.147, -0.189, -1.014, +4.772  (sum +3.755 m = +3.755)
- vs deck: +0.129, +0.258, +0.205, +0.816, +7.235  (sum +8.643 m = +8.643)

chain FE_shell 113.6038 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s0/iea22/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/bd/s0/iea22/N20/report_bd/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.0861 (+8.61 %) | 1.0373 (+3.73 %) | 0.9825 (-1.75 %) | 1.10679 | 1.10679 (+10.68 %) | 0.0e+00 |
| noadh | 1.0861 (+8.61 %) | 1.0372 (+3.72 %) | 0.9824 (-1.76 %) | 1.10670 | 1.10670 (+10.67 %) | 2.2e-16 |
| deck | 1.0861 (+8.61 %) | 1.0901 (+9.01 %) | 0.9903 (-0.97 %) | 1.17239 | 1.17239 (+17.24 %) | 0.0e+00 |

## LC3 (edge EI), load 1.02755e+06: EB tips on the shell stations [m]

| EI of | EB tip | per band (0-.1, .1-.2, .2-.5, .5-.85, .85-1) | EB on native stations |
|---|---|---|---|
| shell | 37.0166 | 2.259, 3.117, 9.249, 17.610, 4.782 | - |
| deck | 33.9414 | 1.545, 2.385, 8.781, 17.218, 4.013 | 33.9542 |
| adh | 36.5476 | 1.658, 2.372, 9.271, 18.501, 4.746 | 36.5621 |
| noadh | 36.7245 | 1.658, 2.372, 9.323, 18.608, 4.763 | 36.7390 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.601, +0.745, -0.022, -0.892, +0.036  (sum +0.469 m = +0.469)
- vs noadh: +0.601, +0.745, -0.074, -0.998, +0.018  (sum +0.292 m = +0.292)
- vs deck: +0.715, +0.732, +0.468, +0.392, +0.769  (sum +3.075 m = +3.075)

chain FE_shell 42.4330 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s0/iea22/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/bd/s0/iea22/N20/report_bd/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.1463 (+14.63 %) | 1.0128 (+1.28 %) | 0.8461 (-15.39 %) | 0.98237 | 0.98237 (-1.76 %) | 0.0e+00 |
| noadh | 1.1463 (+14.63 %) | 1.0080 (+0.80 %) | 0.8460 (-15.40 %) | 0.97747 | 0.97747 (-2.25 %) | 0.0e+00 |
| deck | 1.1463 (+14.63 %) | 1.0906 (+9.06 %) | 0.8360 (-16.40 %) | 1.04522 | 1.04522 (+4.52 %) | 0.0e+00 |

