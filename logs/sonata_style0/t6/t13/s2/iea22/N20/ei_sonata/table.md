# T13 (S9) shell EI vs BD+SONATA EI, iea22 N20

mesh: v2 mesh: mesher=gmsh chord N=20 AR=1 min_band=2/1.0 eta=(0.0, 1.0) skin=mid nodes=50075 elements=51749 sections=44327 cache=eceb7ebfac77d90c env={'V2_BLADE_CHORD_DIVISIONS': '20'}
shell EI: reused from /scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s2/iea22/N20/ei_sonata/result.json (job None); blade length 137.8 m; stations 101 (z 0.77-137.46 m)
axes: shell: tangent-frame EI = |M| / kappa, with M the moment of the global tip force (+Y flap, +X edge) about the edge axis (global X projected normal to the station tangent) resp. the flap axis (tangent x edge) and kappa the rate of the station rigid rotation about that axis (twist NOT removed: the axes are the untwisted global ones); BD deck and SONATA 'principal': ei_flap_ec / ei_edge_ec of beam_reference.load_beamdyn_blade = smaller / larger eigenvalue of K[3:5,3:5] - k k^T / K33 (k = K[2,3:5]), i.e. the elastic-centre principal bending stiffness of the section frame; 'load_case': 1 / K^-1[4,4] resp. [3,3] of the full 6x6 (the deck column of the S-1 test's load-case reference).

## shell / SONATA-adh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 1.004 (0.668-1.175) | 0.795 (0.600-1.149) |
| 0.1-0.2 | 10 | 0.990 (0.901-1.068) | 0.753 (0.670-0.850) |
| 0.2-0.5 | 30 | 1.070 (1.039-1.095) | 1.026 (0.935-1.068) |
| 0.5-0.85 | 35 | 1.046 (1.004-1.152) | 1.079 (1.025-1.134) |
| 0.85-1 | 16 | 0.843 (0.091-1.178) | 0.896 (0.148-1.140) |

## shell / SONATA-noadh, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 1.004 (0.668-1.175) | 0.795 (0.600-1.149) |
| 0.1-0.2 | 10 | 0.990 (0.901-1.068) | 0.754 (0.670-0.850) |
| 0.2-0.5 | 30 | 1.070 (1.039-1.095) | 1.033 (0.936-1.079) |
| 0.5-0.85 | 35 | 1.046 (1.004-1.152) | 1.086 (1.032-1.138) |
| 0.85-1 | 16 | 0.843 (0.091-1.178) | 0.899 (0.148-1.144) |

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
| 0-0.1 | 10 | 0.955 (0.883-1.004) | 0.927 (0.837-0.976) |
| 0.1-0.2 | 10 | 0.952 (0.932-0.971) | 1.016 (0.979-1.076) |
| 0.2-0.5 | 30 | 0.926 (0.910-0.940) | 0.924 (0.912-0.931) |
| 0.5-0.85 | 35 | 0.941 (0.853-0.974) | 0.908 (0.828-0.929) |
| 0.85-1 | 16 | 0.904 (0.845-0.991) | 0.856 (0.825-0.907) |

## SONATA-noadh / deck, principal (spec) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 0.955 (0.883-1.004) | 0.927 (0.837-0.976) |
| 0.1-0.2 | 10 | 0.952 (0.932-0.971) | 1.016 (0.979-1.076) |
| 0.2-0.5 | 30 | 0.926 (0.910-0.940) | 0.918 (0.909-0.928) |
| 0.5-0.85 | 35 | 0.941 (0.853-0.974) | 0.902 (0.826-0.924) |
| 0.85-1 | 16 | 0.904 (0.845-0.991) | 0.854 (0.823-0.907) |

## shell / SONATA-adh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 0.906 (0.632-1.174) | 0.875 (0.700-1.149) |
| 0.1-0.2 | 10 | 0.953 (0.889-1.007) | 0.795 (0.702-0.875) |
| 0.2-0.5 | 30 | 1.065 (1.022-1.094) | 1.035 (0.963-1.069) |
| 0.5-0.85 | 35 | 1.046 (1.003-1.150) | 1.080 (1.027-1.138) |
| 0.85-1 | 16 | 0.842 (0.091-1.177) | 0.898 (0.149-1.144) |

## shell / SONATA-noadh, load-case (frame check) columns: band mean (min-max) of the station ratio

| band (z/L) | n | flap | edge |
|---|---|---|---|
| 0-0.1 | 10 | 0.906 (0.632-1.174) | 0.875 (0.700-1.149) |
| 0.1-0.2 | 10 | 0.953 (0.889-1.007) | 0.795 (0.702-0.875) |
| 0.2-0.5 | 30 | 1.065 (1.022-1.094) | 1.042 (0.964-1.080) |
| 0.5-0.85 | 35 | 1.046 (1.003-1.150) | 1.087 (1.034-1.142) |
| 0.85-1 | 16 | 0.842 (0.091-1.177) | 0.901 (0.149-1.148) |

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
| adh | 103.8376 | 2.103, 4.158, 20.894, 55.317, 21.366 | 103.9285 |
| noadh | 103.8400 | 2.103, 4.158, 20.895, 55.318, 21.366 | 103.9308 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.044, +0.061, -1.371, -2.591, +4.619  (sum +0.762 m = +0.762)
- vs noadh: +0.044, +0.061, -1.373, -2.592, +4.619  (sum +0.759 m = +0.759)
- vs deck: +0.129, +0.258, +0.205, +0.816, +7.235  (sum +8.643 m = +8.643)

chain FE_shell 113.6038 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s2/iea22/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/l3xm/iea22/bd/iea22/N20/report_bd/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.0861 (+8.61 %) | 1.0073 (+0.73 %) | 0.9825 (-1.75 %) | 1.07494 | 1.07494 (+7.49 %) | 2.2e-16 |
| noadh | 1.0861 (+8.61 %) | 1.0073 (+0.73 %) | 0.9825 (-1.75 %) | 1.07486 | 1.07486 (+7.49 %) | 0.0e+00 |
| deck | 1.0861 (+8.61 %) | 1.0901 (+9.01 %) | 0.9903 (-0.97 %) | 1.17239 | 1.17239 (+17.24 %) | 0.0e+00 |

## LC3 (edge EI), load 1.02755e+06: EB tips on the shell stations [m]

| EI of | EB tip | per band (0-.1, .1-.2, .2-.5, .5-.85, .85-1) | EB on native stations |
|---|---|---|---|
| shell | 37.0166 | 2.259, 3.117, 9.249, 17.610, 4.782 | - |
| deck | 33.9414 | 1.545, 2.385, 8.781, 17.218, 4.013 | 33.9542 |
| adh | 37.2928 | 1.662, 2.349, 9.504, 18.992, 4.785 | 37.3060 |
| noadh | 37.4993 | 1.662, 2.349, 9.568, 19.117, 4.803 | 37.5125 |

per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):

- vs adh: +0.597, +0.768, -0.256, -1.382, -0.004  (sum -0.276 m = -0.276)
- vs noadh: +0.597, +0.768, -0.319, -1.507, -0.021  (sum -0.483 m = -0.483)
- vs deck: +0.715, +0.732, +0.468, +0.392, +0.769  (sum +3.075 m = +3.075)

chain FE_shell 42.4330 m (`/scratch/leahk/eduardo.donestevez/fem-shell/logs/sonata_style0/t6/t13/s2/iea22/N20/s2_shell/result.json`), BD tips from `/scratch/leahk/eduardo.donestevez/fem-shell/logs/l3xm/iea22/bd/iea22/N20/report_bd/results.json`

| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |
|---|---|---|---|---|---|---|
| adh | 1.1463 (+14.63 %) | 0.9926 (-0.74 %) | 0.8481 (-15.19 %) | 0.96501 | 0.96501 (-3.50 %) | 0.0e+00 |
| noadh | 1.1463 (+14.63 %) | 0.9871 (-1.29 %) | 0.8479 (-15.21 %) | 0.95951 | 0.95951 (-4.05 %) | 0.0e+00 |
| deck | 1.1463 (+14.63 %) | 1.0906 (+9.06 %) | 0.8360 (-16.40 %) | 1.04522 | 1.04522 (+4.52 %) | 0.0e+00 |

