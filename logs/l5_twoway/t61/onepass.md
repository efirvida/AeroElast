# L5 T61 one-pass (static BEM, NOT coupled): twist per estimator on the time-mean deformed state of run 11786724 (N20)

gates pass: True; rigid vs record (pp) {'thrust': 4.440892098500626e-14, 'torque': 2.220446049250313e-14, 'power': -1.1102230246251565e-14}; ring vs T53 skin_arc max 2.678e-13 deg; box vs T53 skin_between_arc: finite strips max 0.0000 deg (n 42), r/R >= 0.5 max 0.0000 deg

fallback strips (participant): [0, 1, 2, 3, 37, 48, 49, 50, 51, 52] (r/R 0.0328, 0.0526, 0.0723, 0.0920, 0.7631, 0.9803, 0.9855, 0.9903, 0.9952, 1.0000); T53 NaN: [0, 1, 2, 3, 11, 37, 48, 49, 50, 51, 52]; only participant [], only T53 [11]

| r/R | strips | ring | box_skin | box_skin - ring | T53 skin_arc | T53 skin_between_arc | T53 box |
|---|---|---|---|---|---|---|---|
| 0.30 | 13, 14 | -0.1356 | -0.0059 | +0.1297 | -0.1356 | -0.0059 | -0.0261 |
| 0.60 | 28, 29 | -0.3919 | -0.4854 | -0.0935 | -0.3919 | -0.4854 | -0.4801 |
| 0.80 | 38, 39 | -2.1636 | -1.8690 | +0.2947 | -2.1636 | -1.8690 | -1.8723 |
| 0.95 | 46, 47 | -4.2878 | -3.2890 | +0.9988 | -4.2878 | -3.2890 | -3.3086 |

tip strips (r/R: ring / box_skin, deg): 0.9803: -3.3442 / -3.3442; 0.9855: -3.7036 / -3.7036; 0.9903: -3.4830 / -3.4830; 0.9952: -3.6523 / -3.6523; 1.0000: -4.0258 / -4.0258

| quantity | rigid | ring | box_skin | ring (pp of rigid) | box_skin (pp of rigid) | box_skin - ring (pp of rigid) |
|---|---|---|---|---|---|---|
| thrust | 2.48896e+06 | 2.23419e+06 | 2.28077e+06 | -10.2359 | -8.3646 | +1.8713 |
| torque | 1.99963e+07 | 1.94466e+07 | 1.97294e+07 | -2.7493 | -1.3351 | +1.4141 |
| power | 1.58307e+07 | 1.53955e+07 | 1.56194e+07 | -2.7493 | -1.3351 | +1.4141 |

- thrust: effect +1.8713 pp, T49 range (0.08, 0.44), factor-3 band 0.027 .. 1.320, sign positive True: **MISS**
- torque: effect +1.4141 pp, T49 range (0.15, 0.44), factor-3 band 0.050 .. 1.320, sign positive True: **MISS**
- power: effect +1.4141 pp, T49 range (0.15, 0.44), factor-3 band 0.050 .. 1.320, sign positive True: **MISS**
