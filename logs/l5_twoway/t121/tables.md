# T121 tables: INFORMATION ONLY. Every S35 / S40 mesh is OUT-OF-GATE (rejected by the final quality gate)

## Gates

Control N20_S30 against T119's stored reads: PASS; K: max 9.32e-13 deg; Keff: max 1.85e-12 deg
Withheld: none

| run | backward error | force rel | moment rel | gate violations |
|---|---|---|---|---|
| N20_S35 [OUT-OF-GATE] K | 2.3e-17 | 8.2e-15 | 7.5e-05 | {'non_positive_jacobian': 0, 'ar_above_limit': 41, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} |
| N20_S35 [OUT-OF-GATE] Keff | 3.0e-17 | 8.2e-15 | 7.5e-05 | {'non_positive_jacobian': 0, 'ar_above_limit': 41, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} |
| N20_S40 [OUT-OF-GATE] K | 4.9e-17 | 9.4e-15 | 1.6e-04 | {'non_positive_jacobian': 0, 'ar_above_limit': 41, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} |
| N20_S40 [OUT-OF-GATE] Keff | 3.5e-17 | 9.4e-15 | 1.6e-04 | {'non_positive_jacobian': 0, 'ar_above_limit': 41, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} |
| N30_S35 [OUT-OF-GATE] K | 2.9e-17 | 1.0e-14 | 9.7e-05 | {'non_positive_jacobian': 0, 'ar_above_limit': 5, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} |
| N30_S35 [OUT-OF-GATE] Keff | 2.6e-17 | 1.0e-14 | 9.7e-05 | {'non_positive_jacobian': 0, 'ar_above_limit': 5, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} |
| N30_S40 [OUT-OF-GATE] K | 5.4e-17 | 6.3e-15 | 1.0e-04 | {'non_positive_jacobian': 0, 'ar_above_limit': 5, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} |
| N30_S40 [OUT-OF-GATE] Keff | 3.8e-17 | 6.3e-15 | 1.0e-04 | {'non_positive_jacobian': 0, 'ar_above_limit': 5, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} |
| N20_S30 K | 2.5e-17 | 1.7e-14 | 5.3e-05 | {'non_positive_jacobian': 0, 'ar_above_limit': 0, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} |
| N20_S30 Keff | 8.4e-18 | 1.7e-14 | 5.3e-05 | {'non_positive_jacobian': 0, 'ar_above_limit': 0, 'quad_max_angle_above_limit': 0, 'min_angle_below_limit': 0} |

## ring read, K: twist increment from eta 0.25 (deg)


**N20**

| mesh | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N20_S15 | -0.2741 | -1.9710 | -3.9295 |
| N20_S20 | -0.2746 | -2.0438 | -3.9552 |
| N20_S25 | -0.2738 | -1.9852 | -3.9672 |
| N20_S30 | -0.2749 | -2.0195 | -3.9258 |
| N20_S35 [OUT-OF-GATE] | -0.2729 | -2.0447 | -3.8882 |
| N20_S40 [OUT-OF-GATE] | -0.2743 | -2.0023 | -3.9964 |
| S35 - S30 [OUT-OF-GATE] | +0.0020 | -0.0252 | +0.0376 |
| S40 - S30 [OUT-OF-GATE] | +0.0005 | +0.0172 | -0.0707 |
| S40 - S35 [OUT-OF-GATE] | -0.0014 | +0.0424 | -0.1083 |
| band at S30 | 0.0100 | 0.0202 | 0.0393 |
| outcome [OUT-OF-GATE] | WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) |
| T119's criterion, nominal h, INFORMATION [OUT-OF-GATE] | WITHIN BAND, NON-MONOTONE | NOT CONVERGED | NOT CONVERGED |
| spread of the gate-passing levels | +0.0011 | +0.0727 | +0.0415 |
| spread with S35, S40 [OUT-OF-GATE] | +0.0020 | +0.0736 | +0.1083 |

**N30**

| mesh | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N30_S30 | -0.2751 | -1.9101 | -3.9014 |
| N30_S35 [OUT-OF-GATE] | -0.2741 | -1.9668 | -3.9049 |
| N30_S40 [OUT-OF-GATE] | -0.2756 | -1.9044 | -3.9533 |
| S35 - S30 [OUT-OF-GATE] | +0.0010 | -0.0568 | -0.0035 |
| S40 - S30 [OUT-OF-GATE] | -0.0005 | +0.0056 | -0.0519 |
| S40 - S35 [OUT-OF-GATE] | -0.0014 | +0.0624 | -0.0484 |
| band at S30 | 0.0100 | 0.0191 | 0.0390 |
| outcome [OUT-OF-GATE] | WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ONE-SIGNED) |
| T119's criterion, nominal h, INFORMATION [OUT-OF-GATE] | WITHIN BAND, NON-MONOTONE | NOT CONVERGED | NOT CONVERGED |
| spread of the gate-passing levels | n/a | n/a | n/a |
| spread with S35, S40 [OUT-OF-GATE] | +0.0014 | +0.0624 | +0.0519 |

## ring read, Keff: twist increment from eta 0.25 (deg)


**N20**

| mesh | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N20_S15 | -0.2719 | -1.9808 | -4.1475 |
| N20_S20 | -0.2724 | -2.0564 | -4.1862 |
| N20_S25 | -0.2716 | -1.9850 | -4.2308 |
| N20_S30 | -0.2727 | -2.0350 | -4.1245 |
| N20_S35 [OUT-OF-GATE] | -0.2706 | -2.0598 | -4.0374 |
| N20_S40 [OUT-OF-GATE] | -0.2719 | -1.9901 | -4.1214 |
| S35 - S30 [OUT-OF-GATE] | +0.0020 | -0.0249 | +0.0872 |
| S40 - S30 [OUT-OF-GATE] | +0.0008 | +0.0448 | +0.0031 |
| S40 - S35 [OUT-OF-GATE] | -0.0013 | +0.0697 | -0.0840 |
| band at S30 | 0.0100 | 0.0203 | 0.0412 |
| outcome [OUT-OF-GATE] | WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) |
| T119's criterion, nominal h, INFORMATION [OUT-OF-GATE] | WITHIN BAND, NON-MONOTONE | NOT CONVERGED | NOT CONVERGED |
| spread of the gate-passing levels | +0.0011 | +0.0756 | +0.1063 |
| spread with S35, S40 [OUT-OF-GATE] | +0.0020 | +0.0790 | +0.1934 |

**N30**

| mesh | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N30_S30 | -0.2729 | -1.9343 | -4.1692 |
| N30_S35 [OUT-OF-GATE] | -0.2718 | -1.9984 | -4.1798 |
| N30_S40 [OUT-OF-GATE] | -0.2731 | -1.9244 | -4.1699 |
| S35 - S30 [OUT-OF-GATE] | +0.0011 | -0.0641 | -0.0106 |
| S40 - S30 [OUT-OF-GATE] | -0.0002 | +0.0098 | -0.0008 |
| S40 - S35 [OUT-OF-GATE] | -0.0012 | +0.0740 | +0.0098 |
| band at S30 | 0.0100 | 0.0193 | 0.0417 |
| outcome [OUT-OF-GATE] | WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) | WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL (ALTERNATING) |
| T119's criterion, nominal h, INFORMATION [OUT-OF-GATE] | WITHIN BAND, NON-MONOTONE | NOT CONVERGED | WITHIN BAND, NON-MONOTONE |
| spread of the gate-passing levels | n/a | n/a | n/a |
| spread with S35, S40 [OUT-OF-GATE] | +0.0012 | +0.0740 | +0.0106 |

## box read, K: twist increment from eta 0.25 (deg)


**N20**

| mesh | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N20_S15 | -0.5359 | -1.9745 | -3.4679 |
| N20_S20 | -0.5358 | -1.9841 | -3.4568 |
| N20_S25 | -0.5360 | -1.9729 | -3.5809 |
| N20_S30 | -0.5364 | -1.9958 | -3.4734 |
| N20_S35 [OUT-OF-GATE] | -0.5359 | -2.0011 | -3.5411 |
| N20_S40 [OUT-OF-GATE] | -0.5371 | -1.9497 | -3.3892 |
| S35 - S30 [OUT-OF-GATE] | +0.0006 | -0.0053 | -0.0677 |
| S40 - S30 [OUT-OF-GATE] | -0.0007 | +0.0461 | +0.0842 |
| S40 - S35 [OUT-OF-GATE] | -0.0013 | +0.0514 | +0.1519 |
| band at S30 | 0.0100 | 0.0200 | 0.0347 |
| outcome [OUT-OF-GATE] | WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) |
| T119's criterion, nominal h, INFORMATION [OUT-OF-GATE] | WITHIN BAND, NON-MONOTONE | NOT CONVERGED | NOT CONVERGED |
| spread of the gate-passing levels | +0.0006 | +0.0229 | +0.1241 |
| spread with S35, S40 [OUT-OF-GATE] | +0.0013 | +0.0514 | +0.1917 |

**N30**

| mesh | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N30_S30 | -0.5323 | -1.9911 | -3.4997 |
| N30_S35 [OUT-OF-GATE] | -0.5312 | -2.0082 | -3.5076 |
| N30_S40 [OUT-OF-GATE] | -0.5328 | -1.9827 | -3.4361 |
| S35 - S30 [OUT-OF-GATE] | +0.0011 | -0.0170 | -0.0079 |
| S40 - S30 [OUT-OF-GATE] | -0.0005 | +0.0085 | +0.0636 |
| S40 - S35 [OUT-OF-GATE] | -0.0016 | +0.0255 | +0.0715 |
| band at S30 | 0.0100 | 0.0199 | 0.0350 |
| outcome [OUT-OF-GATE] | WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL (ALTERNATING) | WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) |
| T119's criterion, nominal h, INFORMATION [OUT-OF-GATE] | WITHIN BAND, NON-MONOTONE | NOT CONVERGED | NOT CONVERGED |
| spread of the gate-passing levels | n/a | n/a | n/a |
| spread with S35, S40 [OUT-OF-GATE] | +0.0016 | +0.0255 | +0.0715 |

## box read, Keff: twist increment from eta 0.25 (deg)


**N20**

| mesh | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N20_S15 | -0.5184 | -1.8961 | -3.3567 |
| N20_S20 | -0.5182 | -1.9090 | -3.3483 |
| N20_S25 | -0.5184 | -1.8938 | -3.4552 |
| N20_S30 | -0.5191 | -1.9205 | -3.3870 |
| N20_S35 [OUT-OF-GATE] | -0.5183 | -1.9308 | -3.4293 |
| N20_S40 [OUT-OF-GATE] | -0.5195 | -1.8739 | -3.2928 |
| S35 - S30 [OUT-OF-GATE] | +0.0007 | -0.0103 | -0.0423 |
| S40 - S30 [OUT-OF-GATE] | -0.0004 | +0.0466 | +0.0943 |
| S40 - S35 [OUT-OF-GATE] | -0.0011 | +0.0569 | +0.1365 |
| band at S30 | 0.0100 | 0.0192 | 0.0339 |
| outcome [OUT-OF-GATE] | WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) |
| T119's criterion, nominal h, INFORMATION [OUT-OF-GATE] | WITHIN BAND, NON-MONOTONE | NOT CONVERGED | NOT CONVERGED |
| spread of the gate-passing levels | +0.0009 | +0.0267 | +0.1069 |
| spread with S35, S40 [OUT-OF-GATE] | +0.0013 | +0.0569 | +0.1624 |

**N30**

| mesh | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| N30_S30 | -0.5149 | -1.9144 | -3.4073 |
| N30_S35 [OUT-OF-GATE] | -0.5137 | -1.9343 | -3.4039 |
| N30_S40 [OUT-OF-GATE] | -0.5151 | -1.9062 | -3.3434 |
| S35 - S30 [OUT-OF-GATE] | +0.0012 | -0.0198 | +0.0034 |
| S40 - S30 [OUT-OF-GATE] | -0.0002 | +0.0082 | +0.0639 |
| S40 - S35 [OUT-OF-GATE] | -0.0014 | +0.0280 | +0.0605 |
| band at S30 | 0.0100 | 0.0191 | 0.0341 |
| outcome [OUT-OF-GATE] | WITHIN S30's BAND: NO SIGN OF A REMAINING SPANWISE TREND AT THIS LEVEL (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ALTERNATING) | OUTSIDE S30's BAND: SPANWISE DIRECTION NOT SETTLED (ONE-SIGNED) |
| T119's criterion, nominal h, INFORMATION [OUT-OF-GATE] | WITHIN BAND, NON-MONOTONE | NOT CONVERGED | NOT CONVERGED |
| spread of the gate-passing levels | n/a | n/a | n/a |
| spread with S35, S40 [OUT-OF-GATE] | +0.0014 | +0.0280 | +0.0639 |

## Summary per radius (all four cells N20 / N30, K / K_eff) [OUT-OF-GATE]

| read | radius | all within | outside |
|---|---|---|---|
| ring | 0.6 R | True | -  |
| ring | 0.8 R | False | N20 K, N20 Keff, N30 K, N30 Keff  |
| ring | 0.95 R | False | N20 K, N20 Keff, N30 K  |
| box | 0.6 R | True | -  |
| box | 0.8 R | False | N20 K, N20 Keff, N30 Keff  |
| box | 0.95 R | False | N20 K, N20 Keff, N30 K, N30 Keff  |

## Profile [OUT-OF-GATE]

| N, op, read | strips with both levels within the band of S30 | largest departure (deg) at strip | largest departure, strip 24 to z 111 m |
|---|---|---|---|
| N20 K ring | 45 of 53 | 0.3622 at 48 | 0.0891 |
| N20 K box | 35 of 53 | 3.3194 at 48 | 0.0755 |
| N20 Keff ring | 42 of 53 | 0.3452 at 48 | 0.2675 |
| N20 Keff box | 36 of 53 | 2.9571 at 48 | 0.0628 |
| N30 K ring | 46 of 53 | 0.1426 at 49 | 0.0684 |
| N30 K box | 40 of 53 | 3.5538 at 48 | 0.0603 |
| N30 Keff ring | 45 of 53 | 0.1634 at 49 | 0.1469 |
| N30 Keff box | 40 of 53 | 3.3384 at 48 | 0.0498 |

## Locality

| run | flagged strips | ring read with the offending nodes left out: move (deg) | largest abs change of a flagged strip vs S30, ring / box (deg) | rotation at eta 0.25 vs S30, ring / box (deg) |
|---|---|---|---|---|
| N20_S35 [OUT-OF-GATE] K | {'1': 'NEAR', '2': 'NEAR', '3': 'DIRECT', '4': 'DIRECT', '5': 'NEAR', '6': 'NEAR'} | strip 3: -0.00053 (2 of 66 nodes); strip 4: -0.00110 (3 of 74 nodes) | 0.0017 / 0.0737 | -0.00018 / -0.00117 |
| N20_S35 [OUT-OF-GATE] Keff | {'1': 'NEAR', '2': 'NEAR', '3': 'DIRECT', '4': 'DIRECT', '5': 'NEAR', '6': 'NEAR'} | strip 3: -0.00054 (2 of 66 nodes); strip 4: -0.00110 (3 of 74 nodes) | 0.0016 / 0.0714 | -0.00021 / -0.00120 |
| N20_S40 [OUT-OF-GATE] K | {'1': 'NEAR', '2': 'NEAR', '3': 'DIRECT', '4': 'DIRECT', '5': 'NEAR', '6': 'NEAR'} | strip 3: -0.00053 (2 of 66 nodes); strip 4: -0.00135 (4 of 73 nodes) | 0.0016 / 0.0583 | +0.00017 / -0.00095 |
| N20_S40 [OUT-OF-GATE] Keff | {'1': 'NEAR', '2': 'NEAR', '3': 'DIRECT', '4': 'DIRECT', '5': 'NEAR', '6': 'NEAR'} | strip 3: -0.00054 (2 of 66 nodes); strip 4: -0.00135 (4 of 73 nodes) | 0.0016 / 0.0565 | +0.00018 / -0.00093 |
| N30_S35 [OUT-OF-GATE] K | {'2': 'NEAR', '3': 'NEAR', '4': 'NEAR', '5': 'NEAR', '6': 'NEAR'} | strip 4: -0.00047 (2 of 106 nodes) | 0.0009 / 0.0459 | -0.00022 / -0.00019 |
| N30_S35 [OUT-OF-GATE] Keff | {'2': 'NEAR', '3': 'NEAR', '4': 'NEAR', '5': 'NEAR', '6': 'NEAR'} | strip 4: -0.00047 (2 of 106 nodes) | 0.0009 / 0.0448 | -0.00021 / -0.00019 |
| N30_S40 [OUT-OF-GATE] K | {'2': 'NEAR', '3': 'NEAR', '4': 'NEAR', '5': 'NEAR', '6': 'NEAR'} | strip 4: -0.00043 (2 of 113 nodes) | 0.0018 / 0.0460 | -0.00030 / -0.00027 |
| N30_S40 [OUT-OF-GATE] Keff | {'2': 'NEAR', '3': 'NEAR', '4': 'NEAR', '5': 'NEAR', '6': 'NEAR'} | strip 4: -0.00043 (2 of 113 nodes) | 0.0018 / 0.0455 | -0.00028 / -0.00025 |

## Tips (m)

| run | flap | edge |
|---|---|---|
| N15_S30 K | 14.5043 | -1.4718 |
| N15_S30 Keff | 14.2691 | -1.4437 |
| N20_S15 K | 14.4581 | -1.4685 |
| N20_S15 Keff | 14.2262 | -1.4400 |
| N20_S20 K | 14.4641 | -1.4710 |
| N20_S20 Keff | 14.2316 | -1.4424 |
| N20_S25 K | 14.4584 | -1.4710 |
| N20_S25 Keff | 14.2260 | -1.4424 |
| N20_S30 K | 14.4676 | -1.4725 |
| N20_S30 Keff | 14.2350 | -1.4439 |
| N30_S30 K | 14.4551 | -1.4690 |
| N30_S30 Keff | 14.2269 | -1.4394 |
| N40_S30 K | 14.4502 | -1.4682 |
| N40_S30 Keff | 14.2220 | -1.4381 |
| N20_S35 [OUT-OF-GATE] K | 14.4631 | -1.4722 |
| N20_S35 [OUT-OF-GATE] Keff | 14.2304 | -1.4435 |
| N20_S40 [OUT-OF-GATE] K | 14.4558 | -1.4721 |
| N20_S40 [OUT-OF-GATE] Keff | 14.2240 | -1.4439 |
| N30_S35 [OUT-OF-GATE] K | 14.4584 | -1.4699 |
| N30_S35 [OUT-OF-GATE] Keff | 14.2299 | -1.4402 |
| N30_S40 [OUT-OF-GATE] K | 14.4460 | -1.4700 |
| N30_S40 [OUT-OF-GATE] Keff | 14.2182 | -1.4406 |
