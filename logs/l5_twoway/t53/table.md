# T53 table (tools/l5tw_t53_table.py; criteria: README.md Part A; mesh sense, deg, nose-down negative; r/R 0.95)

q0 -3.67061 (stored DT 0.01 -3.67158, loose -3.67080); S5 production T51 -4.28891; F3 under AeroDyn loads (stored) -3.75667

## Gates

| gate | values | status |
|---|---|---|
| G1 re-read production vs the run's own per-window csv (station, deg; gate 0.003) | {"t51": 0.00128, "o20": -0.00105, "o30": -0.000984} | OK |
| G1b max over strips r/R >= 0.5 (deg) | {"t51": 0.00135, "o20": 0.00107, "o30": 0.000999} | OK |
| G2 O20 / O30 production re-read minus stored T41 (deg; gate 0.002) | {"o20": 0.0, "o30": 0.0} | OK |
| G2b O20 / O30 box re-read minus stored T41 (deg; gate 0.002) | {"o20": 0.0, "o30": 0.0} | OK |
| G3 BeamDyn O20 F2 / F3 minus stored T24 cross (deg; gate 1e-4) | {"F2": 0.0, "F3": 0.0} | OK |
| G4 BeamDyn base (no load) minus stored (deg; gate 1e-4) | {"0.95": 0.0} | OK |
| G5 O20 chain (box) minus the T41 chain (L123), per term (deg; gate 5e-4) | {"read": 0.0, "structure_linear": 0.0, "nonlinearity": 0.0, "load": 0.0, "closure": 0.0} | OK |

## 1. Reads at 0.95 R (own-ring strip interpolation) and BeamDyn F2 / F3 under each field's loads

- t51: strips r/R 0.9408 / 0.9605; TE-panel skin nodes removed at the two strips: [23, 23] of [46, 46]
- o20: strips r/R 0.9408 / 0.9605; TE-panel skin nodes removed at the two strips: [23, 23] of [46, 46]
- o30: strips r/R 0.9408 / 0.9605; TE-panel skin nodes removed at the two strips: [31, 29] of [66, 64]

| read | T51 N20 | O20 N20 | O30 N30 | O20 - O30 (S6 1 % of q0 = 0.0367) |
|---|---|---|---|---|
| skin_arc | -4.2878 | -4.2712 | -4.2599 | -0.0113 in |
| box | -3.3086 | -3.2874 | -3.3354 | +0.0480 OUT |
| skin_noTE_arc | -3.2167 | -3.1933 | -3.2268 | +0.0335 in |
| skin_noTE_equal | -3.2265 | -3.2035 | -3.2284 | +0.0249 in |
| full_noTE_arc | -3.2303 | -3.2075 | -3.2420 | +0.0345 in |
| skin_between_arc | -3.2890 | -3.2673 | -3.3216 | +0.0542 OUT |
| skin_web | -4.3357 | -4.3198 | -4.3094 | -0.0104 in |
| equal | -3.8375 | -3.8169 | -4.0772 | +0.2602 OUT |
| BeamDyn F2 (lin) | -3.3413 | -3.3232 | -3.3642 | +0.0410 OUT |
| BeamDyn F3 (nl) | -3.7880 | -3.7889 | -3.8099 | +0.0210 |

Strip-level values (the 0.95 R value is a mix of the two strips; the second is beyond r/R 0.96, where T33 declared the rings defective):

| field | read | strip lo | strip hi |
|---|---|---|---|
| t51 | skin_arc | -4.0239 | -4.5892 |
| t51 | skin_noTE_arc | -2.9974 | -3.4670 |
| t51 | box | -3.1686 | -3.4684 |
| o20 | skin_arc | -4.0060 | -4.5740 |
| o20 | skin_noTE_arc | -2.9726 | -3.4453 |
| o20 | box | -3.1471 | -3.4477 |
| o30 | skin_arc | -3.9514 | -4.6121 |
| o30 | skin_noTE_arc | -3.0008 | -3.4848 |
| o30 | box | -3.1845 | -3.5077 |

## 2. H-W3a: INSIDE F2 (|read - F2| <= 0.04 deg) per field; confirmed = inside in all three

| read | T51 D | O20 D | O30 D | H-W3a |
|---|---|---|---|---|
| skin_arc | -0.9466 out | -0.9480 out | -0.8957 out | not confirmed |
| box | +0.0327 IN | +0.0358 IN | +0.0288 IN | CONFIRMED |
| skin_noTE_arc | +0.1246 out | +0.1299 out | +0.1374 out | not confirmed |
| skin_noTE_equal | +0.1148 out | +0.1197 out | +0.1358 out | not confirmed |
| full_noTE_arc | +0.1110 out | +0.1157 out | +0.1222 out | not confirmed |
| skin_between_arc | +0.0523 out | +0.0559 out | +0.0426 out | not confirmed |
| skin_web | -0.9944 out | -0.9966 out | -0.9452 out | not confirmed |
| equal | -0.4963 out | -0.4937 out | -0.7130 out | not confirmed |

## 3. H-W3b: nl - lin at 0.95 R

| field | lin RDzr | nl RDzr | D RDzr | lin tangent | nl tangent | D tangent | M1 share | user reading (RDzr) |
|---|---|---|---|---|---|---|---|---|
| t51 | -3.3413 | -3.7880 | -0.4467 | -3.4525 | -3.8893 | -0.4367 | 0.978 own_axis | model_difference |
| o20 | -3.3232 | -3.7889 | -0.4657 | -3.4361 | -3.8918 | -0.4558 | 0.979 own_axis | model_difference |
| o30 | -3.3642 | -3.8099 | -0.4457 | -3.4770 | -3.9126 | -0.4356 | 0.977 own_axis | model_difference |

- RDzr - tangent (T51): nl +0.1013, lin +0.1113 (context: the L123 RDzr -> Theta offset is 0.176 deg, opposite definition direction not tested)
- M2 exponent (T51): RDzr 0.710 -> quadratic; tangent 0.714 -> quadratic; D(scale): {"1.0": -0.4467, "0.75": -0.3987, "0.5": -0.3072, "0.25": -0.1701}
- M3 groups (T51, nl - lin RDzr): {"flap": 0.3673, "edge": -0.0005, "rest": 0.0026}; cross -0.8162; named None; interaction True
- M4 build height z [m] (50 % / 90 %; station z = 110.92): RDzr {0.5: 67.15741346816634, 0.9: 102.68230047477215}, tangent {0.5: 66.6972691290463, 0.9: 102.07531019012642}
- POST HOC components (T51): singles {"Fx": 0.3673, "Fy": -0.0005, "Fz": 0.0001, "Mx": 0.0, "My": 0.0, "Mz": 0.0025}; sum singles +0.3694, sum pair interactions -0.8413, remainder +0.0251; largest interaction Fx+Fy

| pair | D (nl - lin) | interaction |
|---|---|---|
| Fx+Fy | -0.5526 | -0.9194 |
| Fx+Mz | +0.4501 | +0.0803 |
| Fx+Fz | +0.3886 | +0.0211 |
| Fy+Mz | -0.0084 | -0.0104 |
| Fy+Fz | -0.0087 | -0.0084 |
| Fx+Mx | +0.3633 | -0.0040 |

## 4. Closed gap table on T51 (deg and % of |q0|); terms in the order of README A.5

| term | box | skin_noTE_arc | skin_noTE_equal | full_noTE_arc | skin_between_arc (post hoc) |
|---|---|---|---|---|---|
| phase | -0.0011 (-0.03 %) | -0.0011 (-0.03 %) | -0.0011 (-0.03 %) | -0.0011 (-0.03 %) | -0.0011 (-0.03 %) |
| read | -0.9792 (-26.68 %) | -1.0712 (-29.18 %) | -1.0613 (-28.91 %) | -1.0575 (-28.81 %) | -0.9988 (-27.21 %) |
| structure_linear | +0.0327 (+0.89 %) | +0.1246 (+3.39 %) | +0.1148 (+3.13 %) | +0.1110 (+3.02 %) | +0.0523 (+1.42 %) |
| nonlinearity | +0.4467 (+12.17 %) | +0.4467 (+12.17 %) | +0.4467 (+12.17 %) | +0.4467 (+12.17 %) | +0.4467 (+12.17 %) |
| load | -0.0313 (-0.85 %) | -0.0313 (-0.85 %) | -0.0313 (-0.85 %) | -0.0313 (-0.85 %) | -0.0313 (-0.85 %) |
| closure | -0.0861 (-2.34 %) | -0.0861 (-2.34 %) | -0.0861 (-2.34 %) | -0.0861 (-2.34 %) | -0.0861 (-2.34 %) |
| gap = S5 production - q0 | -0.6183 (-16.84 %) | -0.6183 (-16.84 %) | -0.6183 (-16.84 %) | -0.6183 (-16.84 %) | -0.6183 (-16.84 %) |
| sum - gap (identity) | 0.0e+00 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 0.0e+00 |

## 5. S5 verdict under each candidate row definition (T51 N20; error = (value - ref) / ref, PASS iff |error| <= 5 %)

| definition | err vs q0 % | verdict q0 | err vs stored % | verdict stored |
|---|---|---|---|---|
| production (S5 row as is, per-window mean) | +16.84 | RED | +16.81 | RED |
| production re-read (mean field) | +16.81 | RED | +16.78 | RED |
| box | -9.86 | RED | -9.89 | RED |
| skin_noTE_arc | -12.37 | RED | -12.39 | RED |
| skin_noTE_equal | -12.10 | RED | -12.12 | RED |
| full_noTE_arc | -12.00 | RED | -12.02 | RED |
| skin_between_arc (post hoc) | -10.40 | RED | -10.42 | RED |
| skin_web | +18.12 | RED | +18.09 | RED |
| equal (S16: out of the verdicts) | +4.55 | PASS | +4.52 | PASS |

