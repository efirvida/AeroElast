## Meshes as built

| mesh | N | S | aspect | nodes | elements | rings | ring spacing mean (m) | AR skin median / p95 / max | min angle (deg) | final gate | participant subset | builder (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| N15_S30 | 15 | 30 | 0.500 | 44112 | 45897 | 965 | 0.1214 | 1.88 / 2.45 / 5.98 | 10.7 | True | True | 125 |
| N20_S15 | 20 | 15 | 1.333 | 28497 | 29397 | 494 | 0.2373 | 1.48 / 3.14 / 9.11 | 6.3 | True | True | 91 |
| N20_S20 | 20 | 20 | 1.000 | 38485 | 39648 | 662 | 0.1770 | 1.13 / 2.49 / 5.91 | 9.7 | True | True | 4 |
| N20_S25 | 20 | 25 | 0.800 | 46413 | 47826 | 804 | 0.1457 | 1.21 / 1.98 / 4.96 | 11.8 | True | True | 121 |
| N20_S30 | 20 | 30 | 0.667 | 56916 | 58667 | 968 | 0.1210 | 1.44 / 1.85 / 4.96 | 14.0 | True | True | 151 |
| N30_S30 | 30 | 30 | 1.000 | 83953 | 85687 | 986 | 0.1188 | 1.11 / 1.72 / 6.51 | 9.1 | True | True | 6 |
| N40_S30 | 40 | 30 | 1.333 | 111905 | 113708 | 992 | 0.1181 | 1.41 / 1.91 / 8.14 | 7.1 | True | True | 267 |
| N20_S35 | 20 | 35 | 0.571 | 69686 | 71719 | 1176 | 0.0996 | 1.68 / 3.52 / 15.99 | 9.4 | False | None | 171 |
| N20_S40 | 20 | 40 | 0.500 | 94463 | 97300 | 1610 | 0.0727 | 2.22 / 3.95 / 15.79 | 9.4 | False | None | 233 |
| N30_S20 | | | | NOT BUILT: quality gate rejected the mesh: {'non_positive_jacobian': 0, 'ar_above_limit': 15, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} | | | | | | | | |
| N30_S25 | | | | NOT BUILT: quality gate rejected the mesh: {'non_positive_jacobian': 0, 'ar_above_limit': 2, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} | | | | | | | | |
| N30_S35 | 30 | 35 | 0.857 | 103085 | 105067 | 1202 | 0.0974 | 1.17 / 2.38 / 12.09 | 9.1 | False | None | 243 |
| N30_S40 | 30 | 40 | 0.750 | 138426 | 141198 | 1620 | 0.0723 | 1.50 / 2.80 / 11.62 | 13.2 | False | None | 325 |

## Gates

| run | G-store-BE (eta) | G-strips | G-nodes | G-conserve |
|---|---|---|---|---|
| N15_S30_base_K | PASS (2.3327511803323435e-17) | True | True | True |
| N15_S30_base_Keff | PASS (2.305281752536283e-17) | True | True | True |
| N20_S15_base_K | PASS (2.0647480869804965e-17) | True | True | True |
| N20_S15_base_Keff | PASS (1.9678130999459158e-17) | True | True | True |
| N20_S20_F1_K | PASS (3.0866842755921637e-17) | True | True | True |
| N20_S20_F1_Keff | PASS (2.628232900608906e-17) | True | True | True |
| N20_S20_F5_K | PASS (3.3988716635306156e-17) | True | True | True |
| N20_S20_F5_Keff | PASS (2.4933380290569714e-17) | True | True | True |
| N20_S20_base_K | PASS (2.649624036098689e-17) | True | True | True |
| N20_S20_base_Keff | PASS (3.71389744737891e-17) | True | True | True |
| N20_S25_base_K | PASS (3.301622651816811e-17) | True | True | True |
| N20_S25_base_Keff | PASS (2.988399154695928e-17) | True | True | True |
| N20_S30_base_K | PASS (2.4780521602033934e-17) | True | True | True |
| N20_S30_base_Keff | PASS (8.913830273197158e-18) | True | True | True |
| N30_S30_F1_K | PASS (3.794728215770227e-17) | True | True | True |
| N30_S30_F1_Keff | PASS (3.7806162253497865e-17) | True | True | True |
| N30_S30_F5_K | PASS (4.369082092457881e-17) | True | True | True |
| N30_S30_F5_Keff | PASS (2.7366559777840146e-17) | True | True | True |
| N30_S30_base_K | PASS (3.541191216228139e-17) | True | True | True |
| N30_S30_base_Keff | PASS (1.607335490387768e-17) | True | True | True |
| N30_S30_ctl_K | PASS (3.3946980662433456e-17) | True | True | False |
| N30_S30_ctl_Keff | PASS (1.4657770138873987e-17) | True | True | False |
| N40_S30_base_K | PASS (4.100049662454633e-17) | True | True | True |
| N40_S30_base_Keff | PASS (1.0782123197665347e-17) | True | True | True |

| mesh | G-conserve vs this unit's N30_S30 field: force rel | moment rel | pass | node-by-node vs T35 N30s (rel L2) | |
|---|---|---|---|---|---|
| N15_S30 | 4.00e-15 | 8.14e-06 | True | not matched | information |
| N20_S15 | 1.01e-14 | 7.05e-05 | True | not matched | information |
| N20_S20 | 1.16e-14 | 1.98e-05 | True | not matched | information |
| N20_S25 | 2.95e-15 | 2.44e-05 | True | not matched | information |
| N20_S30 | 1.78e-14 | 5.31e-05 | True | not matched | information |
| N30_S30 | 0.00e+00 | 0.00e+00 | True | 0.011210002688982834 | information |
| N40_S30 | 3.47e-15 | 3.80e-05 | True | not matched | information |

Control against T115's N30s (strip reads, tolerance 1e-09 deg): K: True (max 3.02e-13); Keff: True (max 2.88e-13)

Information (addendum 2): N30_S30 common load (current projector) minus the control under T35's stored field, twist increment at 0.6 / 0.8 / 0.95 R (deg): K|ring: -0.0019 / -0.0042 / +0.0211; K|box: -0.0017 / -0.0042 / -0.0072; Keff|ring: -0.0021 / -0.0053 / +0.0115; Keff|box: -0.0019 / -0.0047 / -0.0078

Global gates (a failure withholds every verdict): PASS

## Twist increment from eta 0.25 at 0.6 / 0.8 / 0.95 R, K (deg; ring | box)

| run | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N15_S30_base | -0.2919 / -0.5363 | -1.9805 / -1.9854 | -3.8703 / -3.4353 |
| N20_S15_base | -0.2741 / -0.5359 | -1.9710 / -1.9745 | -3.9295 / -3.4679 |
| N20_S20_F1 | -0.2746 / -0.5358 | -2.0438 / -1.9841 | -3.9559 / -3.4529 |
| N20_S20_F5 | -0.2746 / -0.5358 | -2.0438 / -1.9841 | -3.9581 / -3.4347 |
| N20_S20_base | -0.2746 / -0.5358 | -2.0438 / -1.9841 | -3.9552 / -3.4568 |
| N20_S25_base | -0.2738 / -0.5360 | -1.9852 / -1.9729 | -3.9672 / -3.5809 |
| N20_S30_base | -0.2749 / -0.5364 | -2.0195 / -1.9958 | -3.9258 / -3.4734 |
| N30_S30_F1 | -0.2751 / -0.5323 | -1.9101 / -1.9911 | -3.9023 / -3.4942 |
| N30_S30_F5 | -0.2751 / -0.5323 | -1.9101 / -1.9912 | -3.9050 / -3.4739 |
| N30_S30_base | -0.2751 / -0.5323 | -1.9101 / -1.9911 | -3.9014 / -3.4997 |
| N30_S30_ctl | -0.2732 / -0.5306 | -1.9059 / -1.9870 | -3.9225 / -3.4925 |
| N40_S30_base | -0.2736 / -0.5332 | -1.9569 / -2.0016 | -3.8978 / -3.5499 |

## Twist increment from eta 0.25 at 0.6 / 0.8 / 0.95 R, Keff (deg; ring | box)

| run | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N15_S30_base | -0.2893 / -0.5181 | -1.9555 / -1.9052 | -3.9313 / -3.3135 |
| N20_S15_base | -0.2719 / -0.5184 | -1.9808 / -1.8961 | -4.1475 / -3.3567 |
| N20_S20_F1 | -0.2724 / -0.5182 | -2.0566 / -1.9092 | -4.1861 / -3.3495 |
| N20_S20_F5 | -0.2724 / -0.5182 | -2.0565 / -1.9091 | -4.1839 / -3.3291 |
| N20_S20_base | -0.2724 / -0.5182 | -2.0564 / -1.9090 | -4.1862 / -3.3483 |
| N20_S25_base | -0.2716 / -0.5184 | -1.9850 / -1.8938 | -4.2308 / -3.4552 |
| N20_S30_base | -0.2727 / -0.5191 | -2.0350 / -1.9205 | -4.1245 / -3.3870 |
| N30_S30_F1 | -0.2728 / -0.5148 | -1.9341 / -1.9142 | -4.1711 / -3.3927 |
| N30_S30_F5 | -0.2728 / -0.5148 | -1.9340 / -1.9142 | -4.1686 / -3.3691 |
| N30_S30_base | -0.2729 / -0.5149 | -1.9343 / -1.9144 | -4.1692 / -3.4073 |
| N30_S30_ctl | -0.2708 / -0.5130 | -1.9290 / -1.9097 | -4.1807 / -3.3995 |
| N40_S30_base | -0.2711 / -0.5157 | -1.9949 / -1.9212 | -4.2644 / -3.4433 |

## Per-radius verdicts (last difference deg / % of the finest value / label; ring | box)


**K, chord_S30**

| radius | ring | box |
|---|---|---|
| 0.6 R | +0.0016 deg / +0.57 % / WITHIN BAND, NON-MONOTONE | -0.0009 deg / +0.17 % / WITHIN BAND, NON-MONOTONE |
| 0.8 R | -0.0468 deg / +2.39 % / NOT CONVERGED | -0.0105 deg / +0.52 % / WITHIN BAND, NON-MONOTONE |
| 0.95 R | +0.0036 deg / +0.09 % / CONVERGED (p 4.32) | -0.0502 deg / +1.41 % / NOT CONVERGED |

ring: profile 53 strips, 42 not CONVERGED, 5 outside the band, largest last difference 0.2092 deg at strip 50, rms 0.0376 deg

box: profile 53 strips, 40 not CONVERGED, 19 outside the band, largest last difference 12.5704 deg at strip 48, rms 2.3121 deg

**K, span_N20**

| radius | ring | box |
|---|---|---|
| 0.6 R | -0.0011 deg / +0.39 % / WITHIN BAND, NON-MONOTONE | -0.0005 deg / +0.09 % / WITHIN BAND, NOT CONTRACTING |
| 0.8 R | -0.0343 deg / +1.70 % / NOT CONVERGED | -0.0229 deg / +1.15 % / NOT CONVERGED |
| 0.95 R | +0.0415 deg / +1.06 % / NOT CONVERGED | +0.1075 deg / +3.09 % / NOT CONVERGED |

ring: profile 53 strips, 46 not CONVERGED, 4 outside the band, largest last difference 0.3370 deg at strip 48, rms 0.0493 deg

box: profile 53 strips, 49 not CONVERGED, 9 outside the band, largest last difference 0.3380 deg at strip 48, rms 0.0683 deg

**Keff, chord_S30**

| radius | ring | box |
|---|---|---|
| 0.6 R | +0.0017 deg / +0.64 % / WITHIN BAND, NON-MONOTONE | -0.0009 deg / +0.17 % / WITHIN BAND, NON-MONOTONE |
| 0.8 R | -0.0607 deg / +3.04 % / NOT CONVERGED | -0.0068 deg / +0.35 % / WITHIN BAND, NON-MONOTONE |
| 0.95 R | -0.0953 deg / +2.23 % / NOT CONVERGED | -0.0360 deg / +1.05 % / NOT CONVERGED |

ring: profile 53 strips, 49 not CONVERGED, 11 outside the band, largest last difference 0.1943 deg at strip 50, rms 0.0463 deg

box: profile 53 strips, 40 not CONVERGED, 17 outside the band, largest last difference 10.5480 deg at strip 48, rms 2.0857 deg

**Keff, span_N20**

| radius | ring | box |
|---|---|---|
| 0.6 R | -0.0011 deg / +0.39 % / WITHIN BAND, NON-MONOTONE | -0.0007 deg / +0.14 % / WITHIN BAND, NOT CONTRACTING |
| 0.8 R | -0.0500 deg / +2.45 % / NOT CONVERGED | -0.0267 deg / +1.39 % / NOT CONVERGED |
| 0.95 R | +0.1063 deg / +2.58 % / NOT CONVERGED | +0.0682 deg / +2.01 % / NOT CONVERGED |

ring: profile 53 strips, 46 not CONVERGED, 6 outside the band, largest last difference 0.3068 deg at strip 48, rms 0.0550 deg

box: profile 53 strips, 51 not CONVERGED, 13 outside the band, largest last difference 0.3080 deg at strip 48, rms 0.0601 deg

## Combined verdict (worst of the chordwise family and the spanwise family; WITHHELD when a family is)

| op | read | 0.6 R | 0.8 R | 0.95 R | strips CONVERGED |
|---|---|---|---|---|---|
| K | ring | WITHIN BAND, NON-MONOTONE | NOT CONVERGED | NOT CONVERGED | 3 of 53 |
| K | box | WITHIN BAND, NOT CONTRACTING | NOT CONVERGED | NOT CONVERGED | 0 of 53 |
| Keff | ring | WITHIN BAND, NON-MONOTONE | NOT CONVERGED | NOT CONVERGED | 2 of 53 |
| Keff | box | WITHIN BAND, NOT CONTRACTING | NOT CONVERGED | NOT CONVERGED | 0 of 53 |

## The meshes of the coupled runs against the finest chordwise level N40_S30 (deg; sizing, not a verdict)

| op | read | radius | finest | N20_S20 | minus finest | span step S20 -> S30 | chord step N20 -> N40 | N30_S30 | minus finest |
|---|---|---|---|---|---|---|---|---|---|
| K | ring | 0.6 R | -0.2736 | -0.2746 | -0.0011 | -0.0003 | +0.0013 | -0.2751 | -0.0016 |
| K | ring | 0.8 R | -1.9569 | -2.0438 | -0.0869 | +0.0243 | +0.0626 | -1.9101 | +0.0468 |
| K | ring | 0.95 R | -3.8978 | -3.9552 | -0.0575 | +0.0295 | +0.0280 | -3.9014 | -0.0036 |
| K | box | 0.6 R | -0.5332 | -0.5358 | -0.0027 | -0.0006 | +0.0033 | -0.5323 | +0.0009 |
| K | box | 0.8 R | -2.0016 | -1.9841 | +0.0175 | -0.0117 | -0.0058 | -1.9911 | +0.0105 |
| K | box | 0.95 R | -3.5499 | -3.4568 | +0.0931 | -0.0166 | -0.0765 | -3.4997 | +0.0502 |
| Keff | ring | 0.6 R | -0.2711 | -0.2724 | -0.0012 | -0.0003 | +0.0015 | -0.2729 | -0.0017 |
| Keff | ring | 0.8 R | -1.9949 | -2.0564 | -0.0614 | +0.0214 | +0.0400 | -1.9343 | +0.0607 |
| Keff | ring | 0.95 R | -4.2644 | -4.1862 | +0.0783 | +0.0616 | -0.1399 | -4.1692 | +0.0953 |
| Keff | box | 0.6 R | -0.5157 | -0.5182 | -0.0025 | -0.0009 | +0.0034 | -0.5149 | +0.0009 |
| Keff | box | 0.8 R | -1.9212 | -1.9090 | +0.0122 | -0.0115 | -0.0007 | -1.9144 | +0.0068 |
| Keff | box | 0.95 R | -3.4433 | -3.3483 | +0.0950 | -0.0387 | -0.0563 | -3.4073 | +0.0360 |

## Rotation dofs (rad)

| run | max | z of max (m) | at coupling node | dofs > 0.5 rad | web-end group nodes / above / max |
|---|---|---|---|---|---|
| N15_S30_base_K | 1.357 | 114.74 | True | 1220 | 20 / 3 / 0.753 |
| N15_S30_base_Keff | 1.887 | 102.51 | True | 1659 | 20 / 2 / 0.779 |
| N20_S15_base_K | 2.348 | 112.23 | False | 1006 | 15 / 3 / 2.348 |
| N20_S15_base_Keff | 9.288 | 112.23 | False | 1332 | 15 / 5 / 9.288 |
| N20_S20_F1_K | 1.748 | 114.81 | True | 1341 | 18 / 1 / 0.698 |
| N20_S20_F1_Keff | 2.295 | 103.12 | True | 1789 | 18 / 2 / 1.054 |
| N20_S20_F5_K | 1.744 | 114.81 | True | 1339 | 18 / 0 / 0.318 |
| N20_S20_F5_Keff | 2.295 | 103.12 | True | 1784 | 18 / 0 / 0.312 |
| N20_S20_base_K | 2.435 | 112.23 | False | 1347 | 18 / 3 / 2.435 |
| N20_S20_base_Keff | 7.305 | 112.23 | False | 1792 | 18 / 4 / 7.305 |
| N20_S25_base_K | 4.374 | 112.23 | False | 1694 | 22 / 6 / 4.374 |
| N20_S25_base_Keff | 6.824 | 112.22 | False | 2196 | 22 / 9 / 6.824 |
| N20_S30_base_K | 4.678 | 112.23 | False | 2016 | 24 / 6 / 4.678 |
| N20_S30_base_Keff | 58.634 | 112.22 | False | 2652 | 24 / 14 / 58.634 |
| N30_S30_F1_K | 1.776 | 114.74 | True | 2628 | 32 / 1 / 0.807 |
| N30_S30_F1_Keff | 2.474 | 103.03 | True | 3633 | 32 / 5 / 2.178 |
| N30_S30_F5_K | 1.772 | 114.74 | True | 2629 | 32 / 0 / 0.333 |
| N30_S30_F5_Keff | 2.474 | 103.03 | True | 3619 | 32 / 0 / 0.330 |
| N30_S30_base_K | 4.571 | 112.23 | False | 2640 | 32 / 8 / 4.571 |
| N30_S30_base_Keff | 32.316 | 112.22 | False | 3653 | 32 / 14 / 32.316 |
| N30_S30_ctl_K | 4.623 | 112.23 | False | 2631 | 32 / 8 / 4.623 |
| N30_S30_ctl_Keff | 33.380 | 112.22 | False | 3645 | 32 / 14 / 33.380 |
| N40_S30_base_K | 4.607 | 112.24 | False | 4095 | 55 / 14 / 4.607 |
| N40_S30_base_Keff | 39.554 | 112.22 | False | 5331 | 55 / 19 / 39.554 |

## Web floor against its baseline


**N20_S20|F1|K**: neutral inboard (z <= 105.0 m, tol 0.005 deg): ring True (max 2.35e-05), box True (max 1.17e-05); web-end group removed: False; dofs > 0.5 rad {'base': 1347, 'floor': 1341, 'change': -6}; max rotation {'base': 2.435402213827397, 'floor': 1.748033034428929}
| radius | ring floor / base | box floor / base |
|---|---|---|
| 0.9 R | -3.5824 / -3.5824 | -3.1188 / -3.1187 |
| 0.95 R | -3.9559 / -3.9552 | -3.4529 / -3.4568 |
| 0.97 R | -3.6100 / -3.6084 | -3.5441 / -3.5477 |

**N20_S20|F1|Keff**: neutral inboard (z <= 105.0 m, tol 0.005 deg): ring True (max 3.08e-04), box True (max 2.78e-04); web-end group removed: False; dofs > 0.5 rad {'base': 1792, 'floor': 1789, 'change': -3}; max rotation {'base': 7.304606068693403, 'floor': 2.2947084206877557}
| radius | ring floor / base | box floor / base |
|---|---|---|
| 0.9 R | -3.8022 / -3.8018 | -3.0176 / -3.0173 |
| 0.95 R | -4.1861 / -4.1862 | -3.3495 / -3.3483 |
| 0.97 R | -3.8528 / -3.8533 | -3.4399 / -3.4387 |

**N20_S20|F5|K**: neutral inboard (z <= 105.0 m, tol 0.005 deg): ring True (max 2.72e-04), box True (max 1.46e-04); web-end group removed: True; dofs > 0.5 rad {'base': 1347, 'floor': 1339, 'change': -8}; max rotation {'base': 2.435402213827397, 'floor': 1.744393067034829}
| radius | ring floor / base | box floor / base |
|---|---|---|
| 0.9 R | -3.5819 / -3.5824 | -3.1190 / -3.1187 |
| 0.95 R | -3.9581 / -3.9552 | -3.4347 / -3.4568 |
| 0.97 R | -3.6169 / -3.6084 | -3.5264 / -3.5477 |

**N20_S20|F5|Keff**: neutral inboard (z <= 105.0 m, tol 0.005 deg): ring True (max 2.17e-04), box True (max 3.44e-04); web-end group removed: True; dofs > 0.5 rad {'base': 1792, 'floor': 1784, 'change': -8}; max rotation {'base': 7.304606068693403, 'floor': 2.294815406459622}
| radius | ring floor / base | box floor / base |
|---|---|---|
| 0.9 R | -3.8018 / -3.8018 | -3.0177 / -3.0173 |
| 0.95 R | -4.1839 / -4.1862 | -3.3291 / -3.3483 |
| 0.97 R | -3.8564 / -3.8533 | -3.4204 / -3.4387 |

**N30_S30|F1|K**: neutral inboard (z <= 105.0 m, tol 0.005 deg): ring True (max 3.50e-05), box True (max 1.65e-05); web-end group removed: False; dofs > 0.5 rad {'base': 2640, 'floor': 2628, 'change': -12}; max rotation {'base': 4.571056387916206, 'floor': 1.7761306188183816}
| radius | ring floor / base | box floor / base |
|---|---|---|
| 0.9 R | -3.5258 / -3.5259 | -3.1553 / -3.1553 |
| 0.95 R | -3.9023 / -3.9014 | -3.4942 / -3.4997 |
| 0.97 R | -3.9006 / -3.8987 | -3.8857 / -3.8912 |

**N30_S30|F1|Keff**: neutral inboard (z <= 105.0 m, tol 0.005 deg): ring True (max 5.19e-04), box True (max 2.21e-04); web-end group removed: False; dofs > 0.5 rad {'base': 3653, 'floor': 3633, 'change': -20}; max rotation {'base': 32.31591084368196, 'floor': 2.473865474707859}
| radius | ring floor / base | box floor / base |
|---|---|---|
| 0.9 R | -3.7977 / -3.7984 | -3.0545 / -3.0544 |
| 0.95 R | -4.1711 / -4.1692 | -3.3927 / -3.4073 |
| 0.97 R | -4.1896 / -4.1841 | -3.7886 / -3.8054 |

**N30_S30|F5|K**: neutral inboard (z <= 105.0 m, tol 0.005 deg): ring True (max 2.99e-04), box True (max 1.57e-04); web-end group removed: True; dofs > 0.5 rad {'base': 2640, 'floor': 2629, 'change': -11}; max rotation {'base': 4.571056387916206, 'floor': 1.7718068630283366}
| radius | ring floor / base | box floor / base |
|---|---|---|
| 0.9 R | -3.5253 / -3.5259 | -3.1556 / -3.1553 |
| 0.95 R | -3.9050 / -3.9014 | -3.4739 / -3.4997 |
| 0.97 R | -3.9070 / -3.8987 | -3.8647 / -3.8912 |

**N30_S30|F5|Keff**: neutral inboard (z <= 105.0 m, tol 0.005 deg): ring True (max 8.91e-04), box True (max 2.37e-04); web-end group removed: True; dofs > 0.5 rad {'base': 3653, 'floor': 3619, 'change': -34}; max rotation {'base': 32.31591084368196, 'floor': 2.4739895058248407}
| radius | ring floor / base | box floor / base |
|---|---|---|
| 0.9 R | -3.7972 / -3.7984 | -3.0546 / -3.0544 |
| 0.95 R | -4.1686 / -4.1692 | -3.3691 / -3.4073 |
| 0.97 R | -4.1921 / -4.1841 | -3.7643 / -3.8054 |
