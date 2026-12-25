# L5 T125 tables (static, T119's common load, corrected mesher 319844a8; `tools/l5tw_t125_read.py`)

Reads: R0 = production ring, R1 = flat cut, RB = box on the flat cut, RS = `box_skin`. Loads: L0 per node (production), L1 per unit area. Twist = increment from eta 0.25 [deg]. *As built* = T123's stored fields (pre-fix mesher) read with the same functions.

ALL GATES PASS: True

## Meshes as built

| mesh | nodes | elements | rings | quality gate | violations | AR max / p95 | participant mesh a vertex subset | same counts as T119 |
|---|---|---|---|---|---|---|---|---|
| N15_S30 | 44112 | 45897 | 965 | pass | 0 | 6.0 / 2.43 | True | True |
| N20_S15 | 28497 | 29397 | 494 | pass | 0 | 9.1 / 2.91 | True | True |
| N20_S20 | 38485 | 39648 | 662 | pass | 0 | 5.9 / 2.33 | True | True |
| N20_S25 | 46413 | 47826 | 804 | pass | 0 | 5.0 / 1.91 | True | True |
| N20_S30 | 56916 | 58667 | 968 | pass | 0 | 5.0 / 1.83 | True | True |
| N30_S30 | 83953 | 85687 | 986 | pass | 0 | 6.5 / 1.74 | True | True |
| N40_S30 | 111905 | 113708 | 992 | pass | 0 | 8.1 / 2.04 | True | True |

## Unbroken range from z 85 m, band 0.05 deg: last passing height [m] (as built -> corrected), 0.5 m grid

| read | load | operator | four finest | seven meshes | first failing height, four / seven | with the 12 strips: four / seven | heights passing of 72: seven / four only / not / no read | profile verdict |
|---|---|---|---|---|---|---|---|---|
| R0 | L0 | K | 91.5 -> **92.5** | 88.5 -> **88.5** | 93.0 / 89.0 | 92.5 / 88.5 | 17 / 20 / 35 / 0 | NOT CONVERGED |
| R0 | L0 | Keff | 92.5 -> **92.5** | 88.5 -> **88.5** | 93.0 / 89.0 | 92.5 / 88.5 | 21 / 9 / 42 / 0 | NOT CONVERGED |
| R0 | L1 | K | 90.5 -> **90.5** | 88.5 -> **88.5** | 91.0 / 89.0 | 90.7347 / 88.5 | 20 / 22 / 30 / 0 | NOT CONVERGED |
| R0 | L1 | Keff | 90.5 -> **90.5** | 88.5 -> **88.5** | 91.0 / 89.0 | 90.7347 / 88.5 | 16 / 9 / 47 / 0 | NOT CONVERGED |
| R1 | L0 | K | 91.5 -> **93.5** | 91.5 -> **93.5** | 94.0 / 94.0 | 93.5 / 93.5 | 25 / 20 / 27 / 0 | NOT CONVERGED |
| R1 | L0 | Keff | 93.5 -> **94.5** | 93 -> **93.5** | 95.0 / 94.0 | 94.5 / 93.5 | 29 / 12 / 31 / 0 | NOT CONVERGED |
| R1 | L1 | K | 94.5 -> **98.5** | 93 -> **93.5** | 99.0 / 94.0 | 98.5 / 93.5 | 30 / 20 / 22 / 0 | NOT CONVERGED |
| R1 | L1 | Keff | 93.5 -> **94** | 92 -> **92.5** | 94.5 / 93.0 | 94 / 92.5 | 21 / 7 / 44 / 0 | NOT CONVERGED |
| RB | L0 | K | 96 -> **96** | 96 -> **95.5** | 96.5 / 96.0 | 96 / 95.5102 | 29 / 1 / 40 / 2 | NOT EVALUABLE |
| RB | L0 | Keff | 96 -> **96.5** | 96 -> **96** | 97.0 / 96.5 | 96.5 / 96 | 30 / 1 / 39 / 2 | NOT EVALUABLE |
| RB | L1 | K | 112 -> **112** | 112 -> **112** | 112.5 / 112.5 | 112 / 112 | 68 / 0 / 2 / 2 | NOT EVALUABLE |
| RB | L1 | Keff | 109 -> **109.5** | 109 -> **109.5** | 110.0 / 110.0 | 109.837 / 109.837 | 63 / 0 / 7 / 2 | NOT EVALUABLE |
| RS | L0 | K | 91.5 -> **91.5** | 88.5 -> **88** | 92.0 / 88.5 | 91.5 / 88 | 25 / 3 / 44 / 0 | NOT CONVERGED |
| RS | L0 | Keff | 91.5 -> **91.5** | 88 -> **88** | 92.0 / 88.5 | 91.5 / 88 | 25 / 4 / 43 / 0 | NOT CONVERGED |
| RS | L1 | K | 91.5 -> **111.5** | 88.5 -> **88.5** | 112.0 / 89.0 | 111.5 / 88.5 | 65 / 2 / 5 / 0 | NOT CONVERGED |
| RS | L1 | Keff | 91.5 -> **91.5** | 88.5 -> **88** | 92.0 / 88.5 | 91.5 / 88 | 61 / 3 / 8 / 0 | NOT CONVERGED |

## Unbroken range from z 85 m, band max(1 %, 0.01 deg): last passing height [m] (as built -> corrected), 0.5 m grid

| read | load | operator | four finest | seven meshes | first failing height, four / seven | with the 12 strips: four / seven | heights passing of 72: seven / four only / not / no read | profile verdict |
|---|---|---|---|---|---|---|---|---|
| R0 | L0 | K | none -> **none** | none -> **none** | 85.0 / 85.0 | none / none | 0 / 2 / 70 / 0 | NOT CONVERGED |
| R0 | L0 | Keff | none -> **none** | none -> **none** | 85.0 / 85.0 | none / none | 0 / 4 / 68 / 0 | NOT CONVERGED |
| R0 | L1 | K | 90 -> **90** | none -> **none** | 90.5 / 85.0 | 90 / none | 2 / 19 / 51 / 0 | NOT CONVERGED |
| R0 | L1 | Keff | 90 -> **90** | none -> **none** | 90.5 / 85.0 | 90 / none | 2 / 13 / 57 / 0 | NOT CONVERGED |
| R1 | L0 | K | none -> **none** | none -> **none** | 85.0 / 85.0 | none / none | 0 / 5 / 67 / 0 | NOT CONVERGED |
| R1 | L0 | Keff | none -> **none** | none -> **none** | 85.0 / 85.0 | none / none | 0 / 6 / 66 / 0 | NOT CONVERGED |
| R1 | L1 | K | 91 -> **91** | 86 -> **86** | 91.5 / 86.5 | 91 / 86 | 6 / 19 / 47 / 0 | NOT CONVERGED |
| R1 | L1 | Keff | 90.5 -> **90.5** | 86 -> **86** | 91.0 / 86.5 | 90.7347 / 86 | 6 / 12 / 54 / 0 | NOT CONVERGED |
| RB | L0 | K | 89.5 -> **89.5** | none -> **none** | 90.0 / 85.0 | 89.5 / none | 0 / 13 / 57 / 2 | NOT EVALUABLE |
| RB | L0 | Keff | 91 -> **90** | none -> **none** | 90.5 / 85.0 | 90 / none | 0 / 14 / 56 / 2 | NOT EVALUABLE |
| RB | L1 | K | 101.5 -> **103.5** | none -> **none** | 104.0 / 85.0 | 103.5 / none | 34 / 16 / 20 / 2 | NOT EVALUABLE |
| RB | L1 | Keff | 96.5 -> **98.5** | none -> **none** | 99.0 / 85.0 | 98.5 / none | 20 / 16 / 34 / 2 | NOT EVALUABLE |
| RS | L0 | K | 89 -> **88.5** | none -> **none** | 89.0 / 85.0 | 88.5 / none | 2 / 9 / 61 / 0 | NOT CONVERGED |
| RS | L0 | Keff | 89 -> **89** | none -> **none** | 89.5 / 85.0 | 89 / none | 2 / 11 / 59 / 0 | NOT CONVERGED |
| RS | L1 | K | 91.5 -> **91.5** | 86.5 -> **86.5** | 92.0 / 87.0 | 91.5 / 86.5 | 52 / 8 / 12 / 0 | NOT CONVERGED |
| RS | L1 | Keff | 91.5 -> **91.5** | 86.5 -> **86.5** | 92.0 / 87.0 | 91.5 / 86.5 | 51 / 9 / 12 / 0 | NOT CONVERGED |

## Worst height (72), spread [deg], as built -> corrected

| read | load | operator | four finest | seven meshes | largest abs(N30_S30 - N20_S20) | heights without a read |
|---|---|---|---|---|---|---|
| R0 | L0 | K | 0.228 (95.0) -> 0.235 (95.0) | 0.359 (95.5) -> 0.443 (95.5) | 0.155 -> 0.146 | - |
| R0 | L0 | Keff | 0.659 (95.0) -> 0.515 (112.0) | 0.967 (95.5) -> 0.659 (111.5) | 0.142 -> 0.139 | - |
| R0 | L1 | K | 0.313 (95.0) -> 0.309 (95.0) | 0.513 (95.5) -> 0.581 (95.5) | 0.128 -> 0.144 | - |
| R0 | L1 | Keff | 0.710 (95.0) -> 0.560 (112.0) | 1.125 (95.5) -> 0.725 (strip 40) | 0.167 -> 0.133 | - |
| R1 | L0 | K | 0.092 (113.0) -> 0.088 (113.0) | 0.148 (111.0) -> 0.152 (111.0) | 0.077 -> 0.074 | - |
| R1 | L0 | Keff | 0.319 (95.5) -> 0.245 (112.0) | 0.589 (112.0) -> 0.591 (112.0) | 0.086 -> 0.085 | - |
| R1 | L1 | K | 0.078 (113.0) -> 0.076 (113.0) | 0.129 (104.0) -> 0.126 (104.0) | 0.050 -> 0.050 | - |
| R1 | L1 | Keff | 0.310 (95.5) -> 0.272 (112.0) | 0.490 (112.0) -> 0.487 (112.0) | 0.125 -> 0.125 | - |
| RB | L0 | K | 0.147 (strip 47) -> 0.149 (strip 47) | 0.157 (strip 47) -> 0.163 (strip 47) | 0.076 -> 0.078 | 112.5, 113.0 |
| RB | L0 | Keff | 0.135 (strip 47) -> 0.136 (strip 47) | 0.177 (strip 47) -> 0.180 (strip 47) | 0.119 -> 0.119 | 112.5, 113.0 |
| RB | L1 | K | 0.072 (strip 47) -> 0.070 (strip 47) | 0.075 (strip 47) -> 0.075 (strip 47) | 0.053 -> 0.053 | 112.5, 113.0 |
| RB | L1 | Keff | 0.095 (strip 47) -> 0.093 (strip 47) | 0.107 (strip 47) -> 0.107 (strip 47) | 0.105 -> 0.103 | 112.5, 113.0 |
| RS | L0 | K | 1.890 (113.0) -> 1.894 (113.0) | 1.953 (113.0) -> 1.953 (113.0) | 0.096 -> 0.099 | - |
| RS | L0 | Keff | 1.941 (113.0) -> 1.942 (113.0) | 1.941 (113.0) -> 1.942 (113.0) | 0.172 -> 0.172 | - |
| RS | L1 | K | 1.927 (113.0) -> 1.927 (113.0) | 2.050 (113.0) -> 2.051 (113.0) | 0.089 -> 0.089 | - |
| RS | L1 | Keff | 1.941 (113.0) -> 1.938 (113.0) | 1.941 (113.0) -> 1.938 (113.0) | 0.166 -> 0.165 | - |

## 0.6 / 0.8 / 0.95 R per mesh: corrected (as built) [deg]

| read | load | operator | radius | N15_S30 | N20_S15 | N20_S20 | N20_S25 | N20_S30 | N30_S30 | N40_S30 | N30_S30 - N20_S20 | spread of 4 finest | spread of 7 | strict | 0.05 deg | T119 label: chordwise; spanwise |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| R0 | L0 | K | 0.6 R | -0.292 (-0.292) | -0.274 (-0.274) | -0.275 (-0.275) | -0.274 (-0.274) | -0.275 (-0.275) | -0.275 (-0.275) | -0.273 (-0.274) | -0.000 (-0.000) | 0.002 (0.002) | 0.018 (0.018) | FOUR FINEST | ALL MESHES | WITHIN BAND, NON-MONOTONE; WITHIN BAND, NON-MONOTONE |
| R0 | L0 | K | 0.8 R | -1.859 (-1.981) | -1.836 (-1.971) | -1.906 (-2.044) | -1.855 (-1.985) | -1.884 (-2.020) | -1.780 (-1.910) | -1.832 (-1.957) | +0.126 (+0.134) | 0.104 (0.109) | 0.126 (0.134) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; NOT CONVERGED |
| R0 | L0 | K | 0.95 R | -3.764 (-3.870) | -3.825 (-3.930) | -3.850 (-3.955) | -3.865 (-3.967) | -3.823 (-3.926) | -3.798 (-3.901) | -3.798 (-3.898) | +0.051 (+0.054) | 0.067 (0.069) | 0.101 (0.097) | NOT CONVERGED | NOT CONVERGED | CONVERGED; NOT CONVERGED |
| R0 | L0 | Keff | 0.6 R | -0.289 (-0.289) | -0.272 (-0.272) | -0.272 (-0.272) | -0.272 (-0.272) | -0.273 (-0.273) | -0.273 (-0.273) | -0.271 (-0.271) | -0.000 (-0.001) | 0.002 (0.002) | 0.018 (0.018) | FOUR FINEST | ALL MESHES | WITHIN BAND, NON-MONOTONE; WITHIN BAND, NON-MONOTONE |
| R0 | L0 | Keff | 0.8 R | -1.822 (-1.955) | -1.818 (-1.981) | -1.889 (-2.056) | -1.832 (-1.985) | -1.867 (-2.035) | -1.770 (-1.934) | -1.829 (-1.995) | +0.119 (+0.122) | 0.097 (0.101) | 0.119 (0.122) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; NOT CONVERGED |
| R0 | L0 | Keff | 0.95 R | -3.833 (-3.931) | -4.049 (-4.148) | -4.086 (-4.186) | -4.134 (-4.231) | -4.027 (-4.125) | -4.071 (-4.169) | -4.168 (-4.264) | +0.016 (+0.017) | 0.141 (0.140) | 0.336 (0.333) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; NOT CONVERGED |
| R0 | L1 | K | 0.6 R | -0.283 (-0.283) | -0.278 (-0.278) | -0.278 (-0.278) | -0.277 (-0.277) | -0.278 (-0.278) | -0.279 (-0.279) | -0.279 (-0.279) | -0.001 (-0.001) | 0.002 (0.002) | 0.006 (0.006) | ALL MESHES | ALL MESHES | CONVERGED; WITHIN BAND, NON-MONOTONE |
| R0 | L1 | K | 0.8 R | -1.811 (-1.920) | -1.815 (-1.942) | -1.889 (-2.017) | -1.832 (-1.954) | -1.860 (-1.987) | -1.783 (-1.912) | -1.846 (-1.973) | +0.106 (+0.105) | 0.078 (0.075) | 0.106 (0.105) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; NOT CONVERGED |
| R0 | L1 | K | 0.95 R | -3.753 (-3.852) | -3.800 (-3.899) | -3.807 (-3.907) | -3.819 (-3.916) | -3.779 (-3.878) | -3.823 (-3.923) | -3.842 (-3.942) | -0.016 (-0.016) | 0.063 (0.065) | 0.090 (0.091) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; NOT CONVERGED |
| R0 | L1 | Keff | 0.6 R | -0.280 (-0.281) | -0.276 (-0.276) | -0.276 (-0.276) | -0.275 (-0.275) | -0.276 (-0.276) | -0.277 (-0.277) | -0.277 (-0.277) | -0.001 (-0.001) | 0.002 (0.002) | 0.006 (0.006) | ALL MESHES | ALL MESHES | CONVERGED; WITHIN BAND, NON-MONOTONE |
| R0 | L1 | Keff | 0.8 R | -1.787 (-1.916) | -1.809 (-1.971) | -1.885 (-2.050) | -1.821 (-1.974) | -1.856 (-2.023) | -1.780 (-1.949) | -1.844 (-2.014) | +0.105 (+0.102) | 0.076 (0.075) | 0.105 (0.134) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; NOT CONVERGED |
| R0 | L1 | Keff | 0.95 R | -3.933 (-4.027) | -4.059 (-4.154) | -4.073 (-4.169) | -4.116 (-4.210) | -4.021 (-4.114) | -4.143 (-4.239) | -4.215 (-4.311) | -0.070 (-0.070) | 0.194 (0.197) | 0.282 (0.284) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; NOT CONVERGED |
| R1 | L0 | K | 0.6 R | -0.291 (-0.292) | -0.275 (-0.275) | -0.274 (-0.274) | -0.275 (-0.275) | -0.275 (-0.275) | -0.275 (-0.275) | -0.273 (-0.273) | -0.001 (-0.001) | 0.002 (0.002) | 0.018 (0.018) | FOUR FINEST | ALL MESHES | WITHIN BAND, NON-MONOTONE; WITHIN BAND, NON-MONOTONE |
| R1 | L0 | K | 0.8 R | -1.867 (-1.997) | -1.850 (-1.980) | -1.860 (-1.997) | -1.863 (-1.999) | -1.865 (-2.002) | -1.831 (-1.957) | -1.833 (-1.958) | +0.029 (+0.040) | 0.034 (0.046) | 0.035 (0.046) | NOT CONVERGED | ALL MESHES | WITHIN BAND, NON-MONOTONE; CONVERGED |
| R1 | L0 | K | 0.95 R | -3.769 (-3.875) | -3.832 (-3.936) | -3.853 (-3.959) | -3.853 (-3.955) | -3.839 (-3.942) | -3.803 (-3.906) | -3.803 (-3.903) | +0.051 (+0.053) | 0.050 (0.052) | 0.084 (0.083) | NOT CONVERGED | FOUR FINEST | WITHIN BAND, NON-MONOTONE; WITHIN BAND, NOT CONTRACTING |
| R1 | L0 | Keff | 0.6 R | -0.289 (-0.289) | -0.272 (-0.272) | -0.272 (-0.272) | -0.273 (-0.273) | -0.272 (-0.272) | -0.273 (-0.273) | -0.271 (-0.271) | -0.001 (-0.001) | 0.002 (0.002) | 0.018 (0.018) | FOUR FINEST | ALL MESHES | WITHIN BAND, NON-MONOTONE; WITHIN BAND, NON-MONOTONE |
| R1 | L0 | Keff | 0.8 R | -1.832 (-1.977) | -1.829 (-1.986) | -1.841 (-2.008) | -1.842 (-2.002) | -1.847 (-2.013) | -1.822 (-1.983) | -1.829 (-1.994) | +0.020 (+0.025) | 0.026 (0.030) | 0.026 (0.035) | NOT CONVERGED | ALL MESHES | WITHIN BAND, NON-MONOTONE; WITHIN BAND, NOT CONTRACTING |
| R1 | L0 | Keff | 0.95 R | -3.843 (-3.942) | -4.064 (-4.163) | -4.096 (-4.195) | -4.093 (-4.189) | -4.078 (-4.176) | -4.082 (-4.181) | -4.181 (-4.277) | +0.014 (+0.015) | 0.103 (0.102) | 0.338 (0.336) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; WITHIN BAND, NOT CONTRACTING |
| R1 | L1 | K | 0.6 R | -0.283 (-0.283) | -0.278 (-0.278) | -0.278 (-0.278) | -0.278 (-0.278) | -0.278 (-0.278) | -0.279 (-0.279) | -0.279 (-0.279) | -0.001 (-0.001) | 0.001 (0.001) | 0.005 (0.005) | ALL MESHES | ALL MESHES | CONVERGED; WITHIN BAND, NON-MONOTONE |
| R1 | L1 | K | 0.8 R | -1.819 (-1.936) | -1.833 (-1.956) | -1.835 (-1.961) | -1.839 (-1.967) | -1.834 (-1.961) | -1.838 (-1.963) | -1.847 (-1.973) | -0.004 (-0.002) | 0.012 (0.012) | 0.028 (0.038) | FOUR FINEST | ALL MESHES | WITHIN BAND, NOT CONTRACTING; WITHIN BAND, NON-MONOTONE |
| R1 | L1 | K | 0.95 R | -3.761 (-3.860) | -3.806 (-3.906) | -3.811 (-3.911) | -3.807 (-3.904) | -3.796 (-3.894) | -3.828 (-3.928) | -3.847 (-3.947) | -0.017 (-0.017) | 0.051 (0.053) | 0.087 (0.088) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; WITHIN BAND, NOT CONTRACTING |
| R1 | L1 | Keff | 0.6 R | -0.280 (-0.280) | -0.276 (-0.276) | -0.276 (-0.276) | -0.276 (-0.276) | -0.276 (-0.276) | -0.277 (-0.277) | -0.277 (-0.277) | -0.001 (-0.001) | 0.001 (0.001) | 0.005 (0.005) | ALL MESHES | ALL MESHES | CONVERGED; WITHIN BAND, NON-MONOTONE |
| R1 | L1 | Keff | 0.8 R | -1.798 (-1.939) | -1.823 (-1.980) | -1.830 (-1.994) | -1.831 (-1.991) | -1.830 (-1.994) | -1.836 (-2.002) | -1.845 (-2.014) | -0.007 (-0.008) | 0.014 (0.023) | 0.046 (0.075) | FOUR FINEST | ALL MESHES | WITHIN BAND, NOT CONTRACTING; WITHIN BAND, NON-MONOTONE |
| R1 | L1 | Keff | 0.95 R | -3.949 (-4.042) | -4.074 (-4.169) | -4.082 (-4.178) | -4.076 (-4.169) | -4.070 (-4.163) | -4.155 (-4.251) | -4.227 (-4.323) | -0.073 (-0.073) | 0.157 (0.160) | 0.279 (0.282) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; WITHIN BAND, NOT CONTRACTING |
| RB | L0 | K | 0.6 R | -0.255 (-0.255) | -0.236 (-0.236) | -0.235 (-0.236) | -0.236 (-0.236) | -0.235 (-0.235) | -0.230 (-0.231) | -0.228 (-0.228) | +0.005 (+0.005) | 0.008 (0.008) | 0.027 (0.027) | FOUR FINEST | ALL MESHES | CONVERGED; WITHIN BAND, NON-MONOTONE |
| RB | L0 | K | 0.8 R | -1.705 (-1.740) | -1.693 (-1.727) | -1.687 (-1.720) | -1.691 (-1.724) | -1.689 (-1.722) | -1.700 (-1.733) | -1.716 (-1.748) | -0.013 (-0.013) | 0.026 (0.026) | 0.029 (0.028) | NOT CONVERGED | ALL MESHES | WITHIN BAND, NOT CONTRACTING; WITHIN BAND, NON-MONOTONE |
| RB | L0 | K | 0.95 R | -3.027 (-3.129) | -3.057 (-3.157) | -3.049 (-3.150) | -3.053 (-3.151) | -3.065 (-3.164) | -3.119 (-3.217) | -3.180 (-3.276) | -0.070 (-0.067) | 0.127 (0.124) | 0.153 (0.146) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; WITHIN BAND, NOT CONTRACTING |
| RB | L0 | Keff | 0.6 R | -0.257 (-0.257) | -0.239 (-0.239) | -0.238 (-0.238) | -0.238 (-0.238) | -0.238 (-0.238) | -0.234 (-0.234) | -0.231 (-0.231) | +0.005 (+0.005) | 0.008 (0.007) | 0.026 (0.026) | FOUR FINEST | ALL MESHES | NOT CONVERGED; WITHIN BAND, NON-MONOTONE |
| RB | L0 | Keff | 0.8 R | -1.645 (-1.678) | -1.633 (-1.666) | -1.626 (-1.659) | -1.631 (-1.663) | -1.630 (-1.662) | -1.639 (-1.671) | -1.653 (-1.685) | -0.013 (-0.012) | 0.023 (0.022) | 0.027 (0.025) | NOT CONVERGED | ALL MESHES | WITHIN BAND, NOT CONTRACTING; WITHIN BAND, NON-MONOTONE |
| RB | L0 | Keff | 0.95 R | -2.949 (-3.045) | -2.993 (-3.089) | -2.988 (-3.085) | -2.996 (-3.091) | -3.032 (-3.128) | -3.072 (-3.169) | -3.116 (-3.209) | -0.084 (-0.084) | 0.119 (0.119) | 0.167 (0.164) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; NOT CONVERGED |
| RB | L1 | K | 0.6 R | -0.251 (-0.251) | -0.239 (-0.239) | -0.238 (-0.238) | -0.238 (-0.238) | -0.238 (-0.238) | -0.233 (-0.233) | -0.233 (-0.233) | +0.005 (+0.005) | 0.005 (0.005) | 0.018 (0.018) | FOUR FINEST | ALL MESHES | CONVERGED; WITHIN BAND, NON-MONOTONE |
| RB | L1 | K | 0.8 R | -1.723 (-1.755) | -1.717 (-1.749) | -1.710 (-1.742) | -1.713 (-1.745) | -1.712 (-1.744) | -1.712 (-1.744) | -1.718 (-1.750) | -0.002 (-0.002) | 0.006 (0.006) | 0.013 (0.013) | ALL MESHES | ALL MESHES | WITHIN BAND, NON-MONOTONE; WITHIN BAND, NON-MONOTONE |
| RB | L1 | K | 0.95 R | -3.133 (-3.228) | -3.108 (-3.203) | -3.094 (-3.190) | -3.099 (-3.193) | -3.110 (-3.204) | -3.134 (-3.230) | -3.150 (-3.246) | -0.040 (-0.040) | 0.051 (0.053) | 0.056 (0.055) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; WITHIN BAND, NOT CONTRACTING |
| RB | L1 | Keff | 0.6 R | -0.253 (-0.253) | -0.242 (-0.242) | -0.240 (-0.240) | -0.240 (-0.240) | -0.240 (-0.240) | -0.236 (-0.236) | -0.235 (-0.235) | +0.005 (+0.005) | 0.005 (0.005) | 0.017 (0.017) | FOUR FINEST | ALL MESHES | CONVERGED; WITHIN BAND, NON-MONOTONE |
| RB | L1 | Keff | 0.8 R | -1.659 (-1.691) | -1.655 (-1.686) | -1.648 (-1.679) | -1.651 (-1.682) | -1.651 (-1.682) | -1.650 (-1.681) | -1.656 (-1.687) | -0.003 (-0.003) | 0.006 (0.006) | 0.012 (0.012) | ALL MESHES | ALL MESHES | WITHIN BAND, NON-MONOTONE; WITHIN BAND, NON-MONOTONE |
| RB | L1 | Keff | 0.95 R | -3.052 (-3.143) | -3.039 (-3.131) | -3.028 (-3.122) | -3.038 (-3.129) | -3.075 (-3.167) | -3.091 (-3.185) | -3.089 (-3.183) | -0.063 (-0.063) | 0.053 (0.057) | 0.063 (0.063) | NOT CONVERGED | NOT CONVERGED | WITHIN BAND, NON-MONOTONE; NOT CONVERGED |
| RS | L0 | K | 0.6 R | -0.536 (-0.536) | -0.536 (-0.536) | -0.536 (-0.536) | -0.536 (-0.536) | -0.536 (-0.536) | -0.532 (-0.532) | -0.533 (-0.533) | +0.004 (+0.004) | 0.004 (0.004) | 0.004 (0.004) | ALL MESHES | ALL MESHES | WITHIN BAND, NON-MONOTONE; WITHIN BAND, NOT CONTRACTING |
| RS | L0 | K | 0.8 R | -1.950 (-1.985) | -1.940 (-1.975) | -1.948 (-1.984) | -1.939 (-1.973) | -1.960 (-1.996) | -1.956 (-1.991) | -1.968 (-2.002) | -0.008 (-0.007) | 0.029 (0.029) | 0.029 (0.029) | NOT CONVERGED | ALL MESHES | WITHIN BAND, NON-MONOTONE; NOT CONVERGED |
| RS | L0 | K | 0.95 R | -3.333 (-3.435) | -3.368 (-3.468) | -3.355 (-3.457) | -3.482 (-3.581) | -3.374 (-3.473) | -3.401 (-3.500) | -3.454 (-3.550) | -0.045 (-0.043) | 0.108 (0.107) | 0.149 (0.146) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; NOT CONVERGED |
| RS | L0 | Keff | 0.6 R | -0.518 (-0.518) | -0.518 (-0.518) | -0.518 (-0.518) | -0.518 (-0.518) | -0.519 (-0.519) | -0.515 (-0.515) | -0.516 (-0.516) | +0.003 (+0.003) | 0.004 (0.004) | 0.004 (0.004) | ALL MESHES | ALL MESHES | WITHIN BAND, NON-MONOTONE; WITHIN BAND, NOT CONTRACTING |
| RS | L0 | Keff | 0.8 R | -1.871 (-1.905) | -1.862 (-1.896) | -1.872 (-1.909) | -1.860 (-1.894) | -1.883 (-1.920) | -1.879 (-1.914) | -1.888 (-1.921) | -0.007 (-0.005) | 0.027 (0.027) | 0.027 (0.027) | NOT CONVERGED | ALL MESHES | WITHIN BAND, NON-MONOTONE; NOT CONVERGED |
| RS | L0 | Keff | 0.95 R | -3.217 (-3.313) | -3.260 (-3.357) | -3.251 (-3.348) | -3.361 (-3.455) | -3.291 (-3.387) | -3.311 (-3.407) | -3.350 (-3.443) | -0.060 (-0.059) | 0.069 (0.068) | 0.144 (0.142) | NOT CONVERGED | NOT CONVERGED | NOT CONVERGED; NOT CONVERGED |
| RS | L1 | K | 0.6 R | -0.536 (-0.536) | -0.529 (-0.529) | -0.529 (-0.529) | -0.528 (-0.529) | -0.529 (-0.529) | -0.529 (-0.529) | -0.528 (-0.528) | +0.000 (+0.000) | 0.001 (0.001) | 0.009 (0.009) | ALL MESHES | ALL MESHES | WITHIN BAND, NOT CONTRACTING; WITHIN BAND, NON-MONOTONE |
| RS | L1 | K | 0.8 R | -1.967 (-2.000) | -1.964 (-1.997) | -1.972 (-2.007) | -1.961 (-1.994) | -1.984 (-2.019) | -1.968 (-2.001) | -1.967 (-2.000) | +0.005 (+0.005) | 0.023 (0.025) | 0.023 (0.025) | NOT CONVERGED | ALL MESHES | CONVERGED; NOT CONVERGED |
| RS | L1 | K | 0.95 R | -3.420 (-3.515) | -3.407 (-3.502) | -3.389 (-3.485) | -3.533 (-3.627) | -3.407 (-3.502) | -3.417 (-3.513) | -3.428 (-3.524) | -0.028 (-0.027) | 0.126 (0.125) | 0.144 (0.142) | NOT CONVERGED | NOT CONVERGED | WITHIN BAND, NOT CONTRACTING; NOT CONVERGED |
| RS | L1 | Keff | 0.6 R | -0.518 (-0.518) | -0.511 (-0.511) | -0.511 (-0.511) | -0.511 (-0.511) | -0.512 (-0.512) | -0.511 (-0.511) | -0.510 (-0.510) | +0.000 (-0.000) | 0.001 (0.001) | 0.008 (0.008) | ALL MESHES | ALL MESHES | WITHIN BAND, NOT CONTRACTING; WITHIN BAND, NON-MONOTONE |
| RS | L1 | Keff | 0.8 R | -1.885 (-1.918) | -1.884 (-1.917) | -1.894 (-1.930) | -1.881 (-1.913) | -1.906 (-1.942) | -1.890 (-1.924) | -1.887 (-1.920) | +0.005 (+0.006) | 0.025 (0.029) | 0.025 (0.029) | NOT CONVERGED | ALL MESHES | CONVERGED; NOT CONVERGED |
| RS | L1 | Keff | 0.95 R | -3.300 (-3.391) | -3.295 (-3.388) | -3.280 (-3.374) | -3.408 (-3.499) | -3.322 (-3.414) | -3.329 (-3.423) | -3.327 (-3.420) | -0.049 (-0.049) | 0.086 (0.085) | 0.128 (0.125) | NOT CONVERGED | NOT CONVERGED | WITHIN BAND, NON-MONOTONE; NOT CONVERGED |

## T119's family verdicts, corrected (as built); last difference / estimated remaining error [deg]

| read | load | operator | radius | chordwise S30 | spanwise N20 |
|---|---|---|---|---|---|
| R0 | L0 | K | 0.6 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0016 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0011 / - |
| R0 | L0 | K | 0.8 R | NOT CONVERGED (NOT CONVERGED); -0.0519 / - | NOT CONVERGED (NOT CONVERGED); -0.0288 / - |
| R0 | L0 | K | 0.95 R | CONVERGED (CONVERGED); +0.0003 / +0.0000 | NOT CONVERGED (NOT CONVERGED); +0.0424 / - |
| R0 | L0 | Keff | 0.6 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0017 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0011 / - |
| R0 | L0 | Keff | 0.8 R | NOT CONVERGED (NOT CONVERGED); -0.0584 / - | NOT CONVERGED (NOT CONVERGED); -0.0349 / - |
| R0 | L0 | Keff | 0.95 R | NOT CONVERGED (NOT CONVERGED); -0.0977 / - | NOT CONVERGED (NOT CONVERGED); +0.1068 / - |
| R0 | L1 | K | 0.6 R | CONVERGED (CONVERGED); -0.0003 / +0.0003 | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0011 / - |
| R0 | L1 | K | 0.8 R | NOT CONVERGED (NOT CONVERGED); -0.0630 / - | NOT CONVERGED (NOT CONVERGED); -0.0280 / - |
| R0 | L1 | K | 0.95 R | NOT CONVERGED (CONVERGED); -0.0194 / +0.0408 | NOT CONVERGED (WITHIN BAND, NON-MONOTONE); +0.0394 / - |
| R0 | L1 | Keff | 0.6 R | CONVERGED (CONVERGED); -0.0001 / +0.0000 | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0011 / - |
| R0 | L1 | Keff | 0.8 R | NOT CONVERGED (NOT CONVERGED); -0.0642 / - | NOT CONVERGED (NOT CONVERGED); -0.0346 / - |
| R0 | L1 | Keff | 0.95 R | NOT CONVERGED (NOT CONVERGED); -0.0718 / - | NOT CONVERGED (NOT CONVERGED); +0.0956 / - |
| R1 | L0 | K | 0.6 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0016 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0002 / - |
| R1 | L0 | K | 0.8 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0020 / - | CONVERGED (WITHIN BAND, NOT CONTRACTING); -0.0020 / +0.0061 |
| R1 | L0 | K | 0.95 R | WITHIN BAND, NON-MONOTONE (CONVERGED); -0.0002 / - | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); +0.0137 / - |
| R1 | L0 | Keff | 0.6 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0017 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0001 / - |
| R1 | L0 | Keff | 0.8 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0075 / - | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NON-MONOTONE); -0.0052 / - |
| R1 | L0 | Keff | 0.95 R | NOT CONVERGED (NOT CONVERGED); -0.0993 / - | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); +0.0145 / - |
| R1 | L1 | K | 0.6 R | CONVERGED (CONVERGED); -0.0002 / +0.0001 | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0002 / - |
| R1 | L1 | K | 0.8 R | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); -0.0082 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0049 / - |
| R1 | L1 | K | 0.95 R | NOT CONVERGED (NOT CONVERGED); -0.0195 / +0.1435 | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); +0.0108 / - |
| R1 | L1 | Keff | 0.6 R | CONVERGED (CONVERGED); -0.0001 / +0.0000 | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0001 / - |
| R1 | L1 | Keff | 0.8 R | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); -0.0085 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0007 / - |
| R1 | L1 | Keff | 0.95 R | NOT CONVERGED (NOT CONVERGED); -0.0722 / - | WITHIN BAND, NOT CONTRACTING (CONVERGED); +0.0057 / - |
| RB | L0 | K | 0.6 R | CONVERGED (CONVERGED); +0.0025 / +0.0074 | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0002 / - |
| RB | L0 | K | 0.8 R | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); -0.0158 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0015 / - |
| RB | L0 | K | 0.95 R | NOT CONVERGED (NOT CONVERGED); -0.0617 / - | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); -0.0121 / - |
| RB | L0 | Keff | 0.6 R | NOT CONVERGED (NOT CONVERGED); +0.0028 / +0.0213 | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0001 / - |
| RB | L0 | Keff | 0.8 R | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); -0.0142 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0010 / - |
| RB | L0 | Keff | 0.95 R | NOT CONVERGED (NOT CONVERGED); -0.0435 / - | NOT CONVERGED (NOT CONVERGED); -0.0359 / - |
| RB | L1 | K | 0.6 R | CONVERGED (CONVERGED); +0.0000 / +0.0000 | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0002 / - |
| RB | L1 | K | 0.8 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0062 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0006 / - |
| RB | L1 | K | 0.95 R | NOT CONVERGED (NOT CONVERGED); -0.0157 / +0.2005 | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); -0.0107 / - |
| RB | L1 | Keff | 0.6 R | CONVERGED (CONVERGED); +0.0004 / +0.0001 | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0000 / - |
| RB | L1 | Keff | 0.8 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0057 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0002 / - |
| RB | L1 | Keff | 0.95 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0021 / - | NOT CONVERGED (NOT CONVERGED); -0.0370 / - |
| RS | L0 | K | 0.6 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0009 / - | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); -0.0005 / - |
| RS | L0 | K | 0.8 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0116 / - | NOT CONVERGED (NOT CONVERGED); -0.0206 / - |
| RS | L0 | K | 0.95 R | NOT CONVERGED (NOT CONVERGED); -0.0534 / - | NOT CONVERGED (NOT CONVERGED); +0.1082 / - |
| RS | L0 | Keff | 0.6 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0008 / - | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); -0.0007 / - |
| RS | L0 | Keff | 0.8 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0087 / - | NOT CONVERGED (NOT CONVERGED); -0.0229 / - |
| RS | L0 | Keff | 0.95 R | NOT CONVERGED (NOT CONVERGED); -0.0388 / - | NOT CONVERGED (NOT CONVERGED); +0.0694 / - |
| RS | L1 | K | 0.6 R | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); +0.0007 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0004 / - |
| RS | L1 | K | 0.8 R | CONVERGED (CONVERGED); +0.0010 / +0.0002 | NOT CONVERGED (NOT CONVERGED); -0.0228 / - |
| RS | L1 | K | 0.95 R | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); -0.0110 / - | NOT CONVERGED (NOT CONVERGED); +0.1260 / - |
| RS | L1 | Keff | 0.6 R | WITHIN BAND, NOT CONTRACTING (WITHIN BAND, NOT CONTRACTING); +0.0007 / - | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); -0.0006 / - |
| RS | L1 | Keff | 0.8 R | CONVERGED (CONVERGED); +0.0030 / +0.0015 | NOT CONVERGED (NOT CONVERGED); -0.0254 / - |
| RS | L1 | Keff | 0.95 R | WITHIN BAND, NON-MONOTONE (WITHIN BAND, NON-MONOTONE); +0.0022 / - | NOT CONVERGED (NOT CONVERGED); +0.0859 / - |

## Exact split of the flat-cut twist: spread of each part, four finest (seven) [deg], and the wall with the largest one

| load | operator | z [m] | total | box | cap | te_suction | te_pressure | le | largest: four / seven | N40 suction trailing panel: width [m], median thickness, thickest foam [mm] | its deflection, N40 [mm] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| L0 | K | 85.00 | 0.019 (0.036) | 0.004 (0.010) | 0.006 (0.010) | 0.010 (0.012) | 0.006 (0.009) | 0.001 (0.002) | te_suction / te_suction | 1.83, 15.81, 10.8 | 36 |
| L0 | K | 86.00 | 0.019 (0.034) | 0.005 (0.011) | 0.006 (0.010) | 0.010 (0.011) | 0.006 (0.009) | 0.001 (0.002) | te_suction / box | 1.80, 15.09, 10.1 | 39 |
| L0 | K | 87.00 | 0.018 (0.032) | 0.006 (0.012) | 0.007 (0.010) | 0.011 (0.013) | 0.006 (0.009) | 0.001 (0.002) | te_suction / te_suction | 1.76, 14.41, 9.5 | 42 |
| L0 | K | 88.00 | 0.018 (0.032) | 0.009 (0.012) | 0.007 (0.010) | 0.014 (0.015) | 0.007 (0.009) | 0.001 (0.002) | te_suction / te_suction | 1.75, 13.74, 8.8 | 45 |
| L0 | K | 89.00 | 0.025 (0.045) | 0.012 (0.013) | 0.006 (0.009) | 0.019 (0.039) | 0.008 (0.010) | 0.001 (0.002) | te_suction / te_suction | 1.70, 13.07, 8.1 | 50 |
| L0 | K | 90.00 | 0.030 (0.044) | 0.017 (0.018) | 0.007 (0.009) | 0.025 (0.037) | 0.010 (0.011) | 0.002 (0.002) | te_suction / te_suction | 1.67, 12.40, 7.5 | 55 |
| L0 | K | 91.00 | 0.032 (0.035) | 0.020 (0.022) | 0.007 (0.009) | 0.025 (0.025) | 0.013 (0.014) | 0.002 (0.003) | te_suction / te_suction | 1.64, 11.78, 6.8 | 66 |
| L0 | K | 92.00 | 0.046 (0.046) | 0.024 (0.026) | 0.007 (0.008) | 0.040 (0.040) | 0.016 (0.016) | 0.002 (0.004) | te_suction / te_suction | 1.61, 11.05, 6.1 | 75 |
| L0 | K | 93.00 | 0.036 (0.036) | 0.029 (0.031) | 0.006 (0.008) | 0.034 (0.034) | 0.015 (0.015) | 0.004 (0.006) | te_suction / te_suction | 1.58, 10.40, 5.4 | 86 |
| L0 | K | 93.50 | 0.046 (0.046) | 0.033 (0.035) | 0.006 (0.008) | 0.053 (0.054) | 0.016 (0.018) | 0.004 (0.005) | te_suction / te_suction | 1.56, 9.55, 4.6 | 94 |
| L0 | K | 94.00 | 0.050 (0.050) | 0.037 (0.039) | 0.006 (0.007) | 0.061 (0.063) | 0.017 (0.022) | 0.004 (0.006) | te_suction / te_suction | 1.56, 8.26, 3.5 | 108 |
| L0 | K | 94.50 | 0.056 (0.056) | 0.040 (0.042) | 0.006 (0.007) | 0.065 (0.065) | 0.023 (0.033) | 0.004 (0.006) | te_suction / te_suction | 1.53, 7.16, 2.3 | 125 |
| L0 | K | 95.00 | 0.042 (0.049) | 0.043 (0.045) | 0.006 (0.007) | 0.047 (0.047) | 0.030 (0.042) | 0.005 (0.006) | te_suction / te_suction | 1.51, 5.96, 1.1 | 145 |
| L0 | K | 95.50 | 0.030 (0.053) | 0.047 (0.048) | 0.006 (0.006) | 0.032 (0.053) | 0.035 (0.035) | 0.005 (0.006) | box / te_suction | 1.50, 4.82, 0.0 | 168 |
| L0 | K | 96.00 | 0.032 (0.099) | 0.050 (0.051) | 0.005 (0.006) | 0.032 (0.088) | 0.037 (0.040) | 0.004 (0.005) | box / te_suction | 1.48, 4.72, 0.0 | 180 |
| L0 | K | 97.00 | 0.045 (0.110) | 0.057 (0.058) | 0.005 (0.005) | 0.053 (0.105) | 0.041 (0.046) | 0.004 (0.007) | box / te_suction | 1.45, 4.54, 0.0 | 185 |
| L0 | K | 98.00 | 0.052 (0.088) | 0.065 (0.065) | 0.005 (0.005) | 0.066 (0.084) | 0.044 (0.055) | 0.005 (0.009) | te_suction / te_suction | 1.42, 4.34, 0.0 | 205 |
| L0 | K | 99.00 | 0.046 (0.078) | 0.072 (0.075) | 0.005 (0.005) | 0.060 (0.077) | 0.050 (0.061) | 0.005 (0.010) | box / te_suction | 1.38, 4.09, 0.0 | 237 |
| L0 | K | 100.00 | 0.047 (0.080) | 0.079 (0.085) | 0.005 (0.005) | 0.065 (0.084) | 0.052 (0.064) | 0.006 (0.012) | box / box | 1.35, 3.83, 0.0 | 259 |
| L0 | K | 101.00 | 0.076 (0.085) | 0.085 (0.095) | 0.005 (0.005) | 0.102 (0.102) | 0.053 (0.067) | 0.006 (0.013) | te_suction / te_suction | 1.31, 3.62, 0.0 | 279 |
| L0 | K | 102.00 | 0.043 (0.086) | 0.090 (0.103) | 0.005 (0.006) | 0.067 (0.100) | 0.057 (0.069) | 0.007 (0.014) | box / box | 1.28, 3.44, 0.0 | 297 |
| L0 | K | 103.00 | 0.052 (0.074) | 0.094 (0.110) | 0.006 (0.007) | 0.063 (0.081) | 0.055 (0.070) | 0.007 (0.016) | box / box | 1.24, 3.28, 0.0 | 320 |
| L0 | K | 104.00 | 0.071 (0.071) | 0.095 (0.115) | 0.007 (0.010) | 0.084 (0.084) | 0.054 (0.075) | 0.007 (0.017) | box / box | 1.20, 3.18, 0.0 | 313 |
| L0 | K | 105.00 | 0.076 (0.133) | 0.098 (0.120) | 0.012 (0.016) | 0.088 (0.154) | 0.047 (0.074) | 0.007 (0.018) | box / te_suction | 1.17, 3.09, 0.0 | 297 |
| L0 | K | 106.00 | 0.069 (0.139) | 0.092 (0.118) | 0.010 (0.015) | 0.102 (0.152) | 0.043 (0.070) | 0.007 (0.018) | te_suction / te_suction | 1.13, 3.05, 0.0 | 270 |
| L0 | K | 107.00 | 0.038 (0.122) | 0.095 (0.125) | 0.020 (0.025) | 0.046 (0.133) | 0.040 (0.065) | 0.007 (0.018) | box / te_suction | 1.10, 3.03, 0.0 | 258 |
| L0 | K | 108.00 | 0.033 (0.138) | 0.100 (0.132) | 0.029 (0.034) | 0.052 (0.151) | 0.032 (0.065) | 0.008 (0.020) | box / te_suction | 1.06, 3.01, 0.0 | 236 |
| L0 | K | 109.00 | 0.069 (0.125) | 0.106 (0.142) | 0.038 (0.042) | 0.089 (0.143) | 0.029 (0.061) | 0.009 (0.025) | box / te_suction | 1.02, 3.01, 0.0 | 197 |
| L0 | K | 110.00 | 0.065 (0.112) | 0.116 (0.155) | 0.052 (0.055) | 0.067 (0.128) | 0.030 (0.064) | 0.010 (0.028) | box / box | 0.99, 3.00, 0.0 | 188 |
| L0 | K | 111.00 | 0.075 (0.153) | 0.116 (0.160) | 0.058 (0.063) | 0.080 (0.177) | 0.037 (0.071) | 0.009 (0.029) | box / te_suction | 0.95, 3.00, 0.0 | 165 |
| L0 | K | 112.00 | 0.076 (0.098) | 0.117 (0.152) | 0.061 (0.066) | 0.095 (0.126) | 0.039 (0.065) | 0.013 (0.036) | box / box | 0.91, 3.00, 0.0 | 117 |
| L0 | K | 110.95 | 0.072 (0.148) | 0.114 (0.158) | 0.057 (0.062) | 0.078 (0.174) | 0.036 (0.071) | 0.010 (0.030) | box / te_suction | 0.96, 3.00, 0.0 | 167 |
| L0 | Keff | 85.00 | 0.018 (0.035) | 0.004 (0.010) | 0.006 (0.010) | 0.009 (0.012) | 0.006 (0.009) | 0.001 (0.002) | te_suction / te_suction | 1.83, 15.81, 10.8 | 36 |
| L0 | Keff | 86.00 | 0.018 (0.033) | 0.005 (0.011) | 0.006 (0.010) | 0.009 (0.009) | 0.006 (0.009) | 0.001 (0.002) | te_suction / box | 1.80, 15.09, 10.1 | 40 |
| L0 | Keff | 87.00 | 0.016 (0.030) | 0.005 (0.011) | 0.007 (0.010) | 0.009 (0.013) | 0.007 (0.009) | 0.001 (0.002) | te_suction / te_suction | 1.76, 14.41, 9.5 | 43 |
| L0 | Keff | 88.00 | 0.016 (0.030) | 0.007 (0.012) | 0.007 (0.010) | 0.010 (0.012) | 0.007 (0.009) | 0.001 (0.002) | te_suction / te_suction | 1.75, 13.74, 8.8 | 47 |
| L0 | Keff | 89.00 | 0.022 (0.044) | 0.010 (0.013) | 0.006 (0.008) | 0.014 (0.035) | 0.008 (0.010) | 0.001 (0.002) | te_suction / te_suction | 1.70, 13.07, 8.1 | 53 |
| L0 | Keff | 90.00 | 0.027 (0.040) | 0.015 (0.016) | 0.007 (0.008) | 0.020 (0.031) | 0.010 (0.011) | 0.001 (0.002) | te_suction / te_suction | 1.67, 12.40, 7.5 | 61 |
| L0 | Keff | 91.00 | 0.025 (0.027) | 0.017 (0.020) | 0.007 (0.008) | 0.017 (0.017) | 0.013 (0.014) | 0.002 (0.003) | box / box | 1.64, 11.78, 6.8 | 73 |
| L0 | Keff | 92.00 | 0.039 (0.039) | 0.021 (0.024) | 0.007 (0.008) | 0.031 (0.031) | 0.016 (0.016) | 0.002 (0.004) | te_suction / te_suction | 1.61, 11.05, 6.1 | 85 |
| L0 | Keff | 93.00 | 0.025 (0.025) | 0.025 (0.029) | 0.006 (0.008) | 0.019 (0.031) | 0.015 (0.015) | 0.004 (0.006) | box / te_suction | 1.58, 10.40, 5.4 | 102 |
| L0 | Keff | 93.50 | 0.027 (0.040) | 0.029 (0.032) | 0.006 (0.008) | 0.026 (0.058) | 0.016 (0.020) | 0.004 (0.005) | box / te_suction | 1.56, 9.55, 4.6 | 119 |
| L0 | Keff | 94.00 | 0.030 (0.073) | 0.033 (0.036) | 0.006 (0.008) | 0.032 (0.096) | 0.019 (0.025) | 0.004 (0.006) | box / te_suction | 1.56, 8.26, 3.5 | 150 |
| L0 | Keff | 94.50 | 0.040 (0.052) | 0.036 (0.039) | 0.006 (0.008) | 0.044 (0.077) | 0.025 (0.037) | 0.004 (0.006) | te_suction / te_suction | 1.53, 7.16, 2.3 | 187 |
| L0 | Keff | 95.00 | 0.062 (0.062) | 0.040 (0.042) | 0.006 (0.007) | 0.067 (0.067) | 0.034 (0.047) | 0.004 (0.006) | te_suction / te_suction | 1.51, 5.96, 1.1 | 231 |
| L0 | Keff | 95.50 | 0.082 (0.082) | 0.043 (0.045) | 0.006 (0.006) | 0.089 (0.089) | 0.040 (0.040) | 0.005 (0.006) | te_suction / te_suction | 1.50, 4.82, 0.0 | 264 |
| L0 | Keff | 96.00 | 0.070 (0.078) | 0.046 (0.048) | 0.006 (0.006) | 0.075 (0.082) | 0.042 (0.046) | 0.004 (0.005) | te_suction / te_suction | 1.48, 4.72, 0.0 | 269 |
| L0 | Keff | 97.00 | 0.033 (0.040) | 0.054 (0.055) | 0.005 (0.006) | 0.033 (0.033) | 0.044 (0.051) | 0.004 (0.007) | box / box | 1.45, 4.54, 0.0 | 266 |
| L0 | Keff | 98.00 | 0.031 (0.031) | 0.062 (0.063) | 0.005 (0.006) | 0.028 (0.044) | 0.048 (0.061) | 0.005 (0.009) | box / box | 1.42, 4.34, 0.0 | 292 |
| L0 | Keff | 99.00 | 0.076 (0.076) | 0.070 (0.072) | 0.005 (0.006) | 0.072 (0.072) | 0.056 (0.068) | 0.005 (0.010) | te_suction / te_suction | 1.38, 4.09, 0.0 | 334 |
| L0 | Keff | 100.00 | 0.060 (0.071) | 0.077 (0.083) | 0.005 (0.005) | 0.050 (0.077) | 0.058 (0.072) | 0.006 (0.012) | box / box | 1.35, 3.83, 0.0 | 370 |
| L0 | Keff | 101.00 | 0.069 (0.101) | 0.084 (0.093) | 0.005 (0.005) | 0.057 (0.105) | 0.061 (0.078) | 0.006 (0.013) | box / te_suction | 1.31, 3.62, 0.0 | 416 |
| L0 | Keff | 102.00 | 0.121 (0.157) | 0.090 (0.103) | 0.005 (0.006) | 0.110 (0.159) | 0.068 (0.085) | 0.007 (0.015) | te_suction / te_suction | 1.28, 3.44, 0.0 | 466 |
| L0 | Keff | 103.00 | 0.124 (0.243) | 0.093 (0.112) | 0.006 (0.007) | 0.110 (0.246) | 0.067 (0.092) | 0.007 (0.016) | te_suction / te_suction | 1.24, 3.28, 0.0 | 508 |
| L0 | Keff | 104.00 | 0.107 (0.354) | 0.095 (0.117) | 0.008 (0.010) | 0.098 (0.363) | 0.063 (0.100) | 0.007 (0.017) | te_suction / te_suction | 1.20, 3.18, 0.0 | 490 |
| L0 | Keff | 105.00 | 0.046 (0.327) | 0.097 (0.122) | 0.013 (0.016) | 0.041 (0.348) | 0.052 (0.094) | 0.008 (0.019) | box / te_suction | 1.17, 3.09, 0.0 | 447 |
| L0 | Keff | 106.00 | 0.008 (0.276) | 0.092 (0.122) | 0.013 (0.017) | 0.029 (0.298) | 0.048 (0.085) | 0.008 (0.019) | box / te_suction | 1.13, 3.05, 0.0 | 391 |
| L0 | Keff | 107.00 | 0.061 (0.232) | 0.096 (0.130) | 0.023 (0.029) | 0.041 (0.253) | 0.044 (0.080) | 0.008 (0.020) | box / te_suction | 1.10, 3.03, 0.0 | 357 |
| L0 | Keff | 108.00 | 0.034 (0.215) | 0.100 (0.138) | 0.033 (0.040) | 0.036 (0.237) | 0.034 (0.076) | 0.009 (0.022) | box / te_suction | 1.06, 3.01, 0.0 | 308 |
| L0 | Keff | 109.00 | 0.085 (0.191) | 0.108 (0.150) | 0.045 (0.051) | 0.093 (0.220) | 0.033 (0.073) | 0.011 (0.027) | box / te_suction | 1.02, 3.01, 0.0 | 252 |
| L0 | Keff | 110.00 | 0.087 (0.238) | 0.120 (0.166) | 0.059 (0.067) | 0.077 (0.255) | 0.040 (0.086) | 0.013 (0.031) | box / te_suction | 0.99, 3.00, 0.0 | 259 |
| L0 | Keff | 111.00 | 0.155 (0.463) | 0.126 (0.179) | 0.067 (0.078) | 0.170 (0.516) | 0.061 (0.120) | 0.012 (0.032) | te_suction / te_suction | 0.95, 3.00, 0.0 | 332 |
| L0 | Keff | 112.00 | 0.244 (0.591) | 0.118 (0.180) | 0.067 (0.086) | 0.294 (0.686) | 0.072 (0.145) | 0.015 (0.044) | te_suction / te_suction | 0.91, 3.00, 0.0 | 439 |
| L0 | Keff | 110.95 | 0.144 (0.448) | 0.124 (0.177) | 0.066 (0.077) | 0.159 (0.500) | 0.060 (0.118) | 0.013 (0.034) | te_suction / te_suction | 0.96, 3.00, 0.0 | 327 |
| L1 | K | 85.00 | 0.011 (0.012) | 0.003 (0.004) | 0.002 (0.002) | 0.006 (0.010) | 0.001 (0.001) | 0.000 (0.001) | te_suction / te_suction | 1.83, 15.81, 10.8 | 37 |
| L1 | K | 86.00 | 0.009 (0.013) | 0.003 (0.005) | 0.002 (0.002) | 0.003 (0.011) | 0.001 (0.001) | 0.000 (0.001) | box / te_suction | 1.80, 15.09, 10.1 | 40 |
| L1 | K | 87.00 | 0.009 (0.019) | 0.004 (0.005) | 0.002 (0.002) | 0.003 (0.016) | 0.000 (0.002) | 0.000 (0.001) | box / te_suction | 1.76, 14.41, 9.5 | 43 |
| L1 | K | 88.00 | 0.012 (0.016) | 0.005 (0.006) | 0.002 (0.002) | 0.006 (0.013) | 0.000 (0.002) | 0.000 (0.001) | te_suction / te_suction | 1.75, 13.74, 8.8 | 46 |
| L1 | K | 89.00 | 0.014 (0.035) | 0.006 (0.006) | 0.002 (0.002) | 0.008 (0.037) | 0.001 (0.002) | 0.000 (0.001) | te_suction / te_suction | 1.70, 13.07, 8.1 | 52 |
| L1 | K | 90.00 | 0.012 (0.028) | 0.008 (0.009) | 0.001 (0.002) | 0.006 (0.028) | 0.001 (0.002) | 0.001 (0.001) | box / te_suction | 1.67, 12.40, 7.5 | 57 |
| L1 | K | 91.00 | 0.015 (0.023) | 0.007 (0.009) | 0.002 (0.002) | 0.012 (0.023) | 0.002 (0.003) | 0.001 (0.001) | te_suction / te_suction | 1.64, 11.78, 6.8 | 64 |
| L1 | K | 92.00 | 0.029 (0.030) | 0.008 (0.009) | 0.002 (0.002) | 0.024 (0.024) | 0.003 (0.003) | 0.001 (0.002) | te_suction / te_suction | 1.61, 11.05, 6.1 | 73 |
| L1 | K | 93.00 | 0.019 (0.038) | 0.008 (0.010) | 0.002 (0.002) | 0.012 (0.034) | 0.001 (0.002) | 0.003 (0.005) | te_suction / te_suction | 1.58, 10.40, 5.4 | 87 |
| L1 | K | 93.50 | 0.009 (0.040) | 0.010 (0.011) | 0.002 (0.002) | 0.006 (0.044) | 0.001 (0.002) | 0.003 (0.004) | box / te_suction | 1.56, 9.55, 4.6 | 98 |
| L1 | K | 94.00 | 0.019 (0.064) | 0.012 (0.013) | 0.001 (0.002) | 0.020 (0.070) | 0.003 (0.005) | 0.003 (0.004) | te_suction / te_suction | 1.56, 8.26, 3.5 | 114 |
| L1 | K | 94.50 | 0.025 (0.057) | 0.013 (0.014) | 0.001 (0.001) | 0.029 (0.071) | 0.005 (0.012) | 0.003 (0.005) | te_suction / te_suction | 1.53, 7.16, 2.3 | 132 |
| L1 | K | 95.00 | 0.040 (0.044) | 0.013 (0.014) | 0.001 (0.001) | 0.039 (0.055) | 0.009 (0.016) | 0.003 (0.004) | te_suction / te_suction | 1.51, 5.96, 1.1 | 151 |
| L1 | K | 95.50 | 0.046 (0.046) | 0.015 (0.015) | 0.001 (0.002) | 0.045 (0.045) | 0.010 (0.010) | 0.003 (0.004) | te_suction / te_suction | 1.50, 4.82, 0.0 | 169 |
| L1 | K | 96.00 | 0.041 (0.063) | 0.015 (0.016) | 0.001 (0.001) | 0.038 (0.065) | 0.010 (0.010) | 0.003 (0.004) | te_suction / te_suction | 1.48, 4.72, 0.0 | 180 |
| L1 | K | 97.00 | 0.023 (0.039) | 0.017 (0.017) | 0.001 (0.001) | 0.017 (0.036) | 0.009 (0.009) | 0.003 (0.005) | te_suction / te_suction | 1.45, 4.54, 0.0 | 186 |
| L1 | K | 98.00 | 0.026 (0.046) | 0.019 (0.019) | 0.001 (0.001) | 0.020 (0.051) | 0.009 (0.011) | 0.004 (0.007) | te_suction / te_suction | 1.42, 4.34, 0.0 | 207 |
| L1 | K | 99.00 | 0.056 (0.066) | 0.021 (0.021) | 0.002 (0.002) | 0.053 (0.072) | 0.012 (0.012) | 0.004 (0.009) | te_suction / te_suction | 1.38, 4.09, 0.0 | 236 |
| L1 | K | 100.00 | 0.045 (0.075) | 0.024 (0.024) | 0.002 (0.002) | 0.040 (0.080) | 0.011 (0.011) | 0.005 (0.010) | te_suction / te_suction | 1.35, 3.83, 0.0 | 256 |
| L1 | K | 101.00 | 0.036 (0.083) | 0.026 (0.026) | 0.002 (0.003) | 0.039 (0.099) | 0.010 (0.010) | 0.005 (0.011) | te_suction / te_suction | 1.31, 3.62, 0.0 | 274 |
| L1 | K | 102.00 | 0.057 (0.091) | 0.028 (0.028) | 0.003 (0.003) | 0.051 (0.094) | 0.013 (0.013) | 0.006 (0.013) | te_suction / te_suction | 1.28, 3.44, 0.0 | 289 |
| L1 | K | 103.00 | 0.044 (0.106) | 0.030 (0.030) | 0.004 (0.004) | 0.034 (0.110) | 0.010 (0.010) | 0.006 (0.014) | te_suction / te_suction | 1.24, 3.28, 0.0 | 307 |
| L1 | K | 104.00 | 0.046 (0.129) | 0.031 (0.031) | 0.005 (0.005) | 0.035 (0.133) | 0.009 (0.009) | 0.006 (0.014) | te_suction / te_suction | 1.20, 3.18, 0.0 | 291 |
| L1 | K | 105.00 | 0.046 (0.114) | 0.034 (0.034) | 0.007 (0.007) | 0.031 (0.116) | 0.006 (0.009) | 0.007 (0.015) | box / te_suction | 1.17, 3.09, 0.0 | 279 |
| L1 | K | 106.00 | 0.048 (0.098) | 0.029 (0.029) | 0.003 (0.003) | 0.035 (0.100) | 0.007 (0.008) | 0.007 (0.015) | te_suction / te_suction | 1.13, 3.05, 0.0 | 267 |
| L1 | K | 107.00 | 0.070 (0.105) | 0.033 (0.033) | 0.008 (0.008) | 0.059 (0.106) | 0.007 (0.007) | 0.007 (0.014) | te_suction / te_suction | 1.10, 3.03, 0.0 | 243 |
| L1 | K | 108.00 | 0.054 (0.127) | 0.036 (0.036) | 0.011 (0.011) | 0.040 (0.128) | 0.004 (0.006) | 0.007 (0.014) | te_suction / te_suction | 1.06, 3.01, 0.0 | 225 |
| L1 | K | 109.00 | 0.052 (0.092) | 0.039 (0.039) | 0.014 (0.014) | 0.035 (0.086) | 0.003 (0.003) | 0.007 (0.015) | box / te_suction | 1.02, 3.01, 0.0 | 193 |
| L1 | K | 110.00 | 0.055 (0.100) | 0.044 (0.044) | 0.019 (0.019) | 0.036 (0.092) | 0.002 (0.005) | 0.007 (0.015) | box / te_suction | 0.99, 3.00, 0.0 | 180 |
| L1 | K | 111.00 | 0.071 (0.107) | 0.045 (0.045) | 0.016 (0.017) | 0.055 (0.093) | 0.008 (0.008) | 0.006 (0.012) | te_suction / te_suction | 0.95, 3.00, 0.0 | 158 |
| L1 | K | 112.00 | 0.059 (0.091) | 0.046 (0.048) | 0.011 (0.026) | 0.051 (0.077) | 0.007 (0.014) | 0.012 (0.017) | te_suction / te_suction | 0.91, 3.00, 0.0 | 116 |
| L1 | K | 110.95 | 0.068 (0.107) | 0.043 (0.045) | 0.015 (0.016) | 0.052 (0.095) | 0.007 (0.008) | 0.007 (0.014) | te_suction / te_suction | 0.96, 3.00, 0.0 | 160 |
| L1 | Keff | 85.00 | 0.010 (0.012) | 0.002 (0.004) | 0.002 (0.002) | 0.006 (0.010) | 0.001 (0.001) | 0.000 (0.000) | te_suction / te_suction | 1.83, 15.81, 10.8 | 37 |
| L1 | Keff | 86.00 | 0.008 (0.013) | 0.003 (0.005) | 0.002 (0.002) | 0.004 (0.011) | 0.001 (0.001) | 0.000 (0.001) | te_suction / te_suction | 1.80, 15.09, 10.1 | 40 |
| L1 | Keff | 87.00 | 0.009 (0.018) | 0.003 (0.005) | 0.002 (0.002) | 0.004 (0.017) | 0.000 (0.002) | 0.000 (0.001) | te_suction / te_suction | 1.76, 14.41, 9.5 | 44 |
| L1 | Keff | 88.00 | 0.011 (0.016) | 0.004 (0.005) | 0.002 (0.002) | 0.006 (0.014) | 0.000 (0.001) | 0.000 (0.001) | te_suction / te_suction | 1.75, 13.74, 8.8 | 48 |
| L1 | Keff | 89.00 | 0.014 (0.037) | 0.005 (0.006) | 0.002 (0.002) | 0.009 (0.039) | 0.001 (0.002) | 0.000 (0.001) | te_suction / te_suction | 1.70, 13.07, 8.1 | 55 |
| L1 | Keff | 90.00 | 0.012 (0.029) | 0.007 (0.009) | 0.001 (0.002) | 0.007 (0.030) | 0.001 (0.002) | 0.000 (0.001) | te_suction / te_suction | 1.67, 12.40, 7.5 | 62 |
| L1 | Keff | 91.00 | 0.017 (0.027) | 0.006 (0.008) | 0.002 (0.002) | 0.015 (0.028) | 0.002 (0.003) | 0.001 (0.001) | te_suction / te_suction | 1.64, 11.78, 6.8 | 71 |
| L1 | Keff | 92.00 | 0.032 (0.035) | 0.007 (0.009) | 0.002 (0.002) | 0.028 (0.034) | 0.003 (0.003) | 0.001 (0.002) | te_suction / te_suction | 1.61, 11.05, 6.1 | 83 |
| L1 | Keff | 93.00 | 0.020 (0.056) | 0.008 (0.010) | 0.002 (0.002) | 0.014 (0.055) | 0.001 (0.001) | 0.003 (0.004) | te_suction / te_suction | 1.58, 10.40, 5.4 | 103 |
| L1 | Keff | 93.50 | 0.021 (0.071) | 0.009 (0.011) | 0.002 (0.002) | 0.015 (0.071) | 0.002 (0.005) | 0.003 (0.004) | te_suction / te_suction | 1.56, 9.55, 4.6 | 124 |
| L1 | Keff | 94.00 | 0.036 (0.110) | 0.012 (0.014) | 0.002 (0.002) | 0.030 (0.110) | 0.004 (0.006) | 0.003 (0.004) | te_suction / te_suction | 1.56, 8.26, 3.5 | 157 |
| L1 | Keff | 94.50 | 0.055 (0.103) | 0.013 (0.014) | 0.001 (0.001) | 0.052 (0.111) | 0.008 (0.016) | 0.003 (0.004) | te_suction / te_suction | 1.53, 7.16, 2.3 | 195 |
| L1 | Keff | 95.00 | 0.080 (0.095) | 0.014 (0.015) | 0.001 (0.001) | 0.081 (0.108) | 0.013 (0.021) | 0.003 (0.004) | te_suction / te_suction | 1.51, 5.96, 1.1 | 237 |
| L1 | Keff | 95.50 | 0.092 (0.111) | 0.016 (0.016) | 0.001 (0.001) | 0.093 (0.109) | 0.014 (0.014) | 0.003 (0.004) | te_suction / te_suction | 1.50, 4.82, 0.0 | 264 |
| L1 | Keff | 96.00 | 0.077 (0.090) | 0.017 (0.017) | 0.001 (0.001) | 0.076 (0.093) | 0.013 (0.013) | 0.003 (0.004) | te_suction / te_suction | 1.48, 4.72, 0.0 | 267 |
| L1 | Keff | 97.00 | 0.049 (0.064) | 0.020 (0.020) | 0.001 (0.001) | 0.045 (0.066) | 0.011 (0.011) | 0.003 (0.005) | te_suction / te_suction | 1.45, 4.54, 0.0 | 263 |
| L1 | Keff | 98.00 | 0.052 (0.112) | 0.023 (0.023) | 0.001 (0.001) | 0.047 (0.119) | 0.012 (0.017) | 0.004 (0.007) | te_suction / te_suction | 1.42, 4.34, 0.0 | 291 |
| L1 | Keff | 99.00 | 0.093 (0.141) | 0.025 (0.025) | 0.001 (0.001) | 0.090 (0.148) | 0.017 (0.019) | 0.004 (0.009) | te_suction / te_suction | 1.38, 4.09, 0.0 | 329 |
| L1 | Keff | 100.00 | 0.072 (0.165) | 0.028 (0.028) | 0.002 (0.002) | 0.066 (0.171) | 0.015 (0.021) | 0.005 (0.010) | te_suction / te_suction | 1.35, 3.83, 0.0 | 362 |
| L1 | Keff | 101.00 | 0.081 (0.199) | 0.031 (0.031) | 0.002 (0.002) | 0.073 (0.205) | 0.016 (0.023) | 0.005 (0.012) | te_suction / te_suction | 1.31, 3.62, 0.0 | 405 |
| L1 | Keff | 102.00 | 0.122 (0.242) | 0.033 (0.033) | 0.003 (0.003) | 0.118 (0.249) | 0.021 (0.026) | 0.006 (0.013) | te_suction / te_suction | 1.28, 3.44, 0.0 | 448 |
| L1 | Keff | 103.00 | 0.105 (0.268) | 0.035 (0.035) | 0.003 (0.003) | 0.098 (0.276) | 0.018 (0.027) | 0.006 (0.014) | te_suction / te_suction | 1.24, 3.28, 0.0 | 481 |
| L1 | Keff | 104.00 | 0.089 (0.271) | 0.037 (0.037) | 0.004 (0.004) | 0.078 (0.278) | 0.016 (0.026) | 0.007 (0.014) | te_suction / te_suction | 1.20, 3.18, 0.0 | 451 |
| L1 | Keff | 105.00 | 0.077 (0.217) | 0.040 (0.040) | 0.007 (0.007) | 0.064 (0.222) | 0.012 (0.021) | 0.007 (0.016) | te_suction / te_suction | 1.17, 3.09, 0.0 | 419 |
| L1 | Keff | 106.00 | 0.071 (0.164) | 0.036 (0.036) | 0.004 (0.004) | 0.060 (0.166) | 0.013 (0.019) | 0.008 (0.016) | te_suction / te_suction | 1.13, 3.05, 0.0 | 386 |
| L1 | Keff | 107.00 | 0.092 (0.150) | 0.040 (0.040) | 0.009 (0.009) | 0.082 (0.152) | 0.011 (0.015) | 0.008 (0.015) | te_suction / te_suction | 1.10, 3.03, 0.0 | 338 |
| L1 | Keff | 108.00 | 0.058 (0.147) | 0.043 (0.043) | 0.013 (0.013) | 0.044 (0.149) | 0.008 (0.013) | 0.008 (0.016) | te_suction / te_suction | 1.06, 3.01, 0.0 | 295 |
| L1 | Keff | 109.00 | 0.052 (0.107) | 0.047 (0.047) | 0.017 (0.017) | 0.038 (0.105) | 0.008 (0.008) | 0.009 (0.017) | box / te_suction | 1.02, 3.01, 0.0 | 245 |
| L1 | Keff | 110.00 | 0.080 (0.169) | 0.055 (0.055) | 0.023 (0.023) | 0.071 (0.171) | 0.012 (0.013) | 0.009 (0.017) | te_suction / te_suction | 0.99, 3.00, 0.0 | 248 |
| L1 | Keff | 111.00 | 0.178 (0.333) | 0.060 (0.060) | 0.025 (0.025) | 0.182 (0.349) | 0.028 (0.034) | 0.010 (0.015) | te_suction / te_suction | 0.95, 3.00, 0.0 | 316 |
| L1 | Keff | 112.00 | 0.272 (0.489) | 0.055 (0.057) | 0.019 (0.022) | 0.302 (0.524) | 0.038 (0.056) | 0.014 (0.023) | te_suction / te_suction | 0.91, 3.00, 0.0 | 432 |
| L1 | Keff | 110.95 | 0.169 (0.322) | 0.058 (0.058) | 0.025 (0.025) | 0.173 (0.339) | 0.027 (0.033) | 0.010 (0.016) | te_suction / te_suction | 0.96, 3.00, 0.0 | 311 |

## Lowest pairs of K_eff x = mu K x

| mesh | state | negative | lowest six: mu (z, region) | trailing-panel mode z 94 - 96 m | highest mu computed |
|---|---|---|---|---|---|
| N20_S20 | as built | 1 | -0.250 (112.2, web), 0.242 (113.1, te), 0.263 (112.5, te), 0.348 (95.3, te), 0.376 (114.0, noweb), 0.395 (113.5, noweb) | PRESENT: 0.348 (95.3) | 0.520 |
| N20_S20 | corrected | 1 | -0.250 (112.2, web), 0.242 (113.1, te), 0.263 (112.5, te), 0.376 (114.0, noweb), 0.395 (113.5, noweb), 0.406 (102.6, te) | GONE | 0.573 |
| N30_S30 | as built | 1 | -0.961 (112.2, web), 0.013 (112.2, web), 0.202 (113.1, te), 0.221 (112.5, te), 0.325 (95.3, te), 0.329 (113.8, noweb) | PRESENT: 0.325 (95.3) | 0.432 |
| N30_S30 | corrected | 1 | -0.961 (112.2, web), 0.013 (112.2, web), 0.202 (113.1, te), 0.221 (112.5, te), 0.329 (113.8, noweb), 0.344 (112.2, web) | GONE | 0.529 |
| N40_S30 | as built | 2 | -3.387 (112.2, web), -0.971 (112.2, web), 0.040 (112.2, web), 0.173 (112.9, te), 0.192 (112.5, te), 0.298 (113.8, noweb) | PRESENT: 0.305 (95.4) | 0.413 |
| N40_S30 | corrected | 2 | -3.387 (112.2, web), -0.971 (112.2, web), 0.041 (112.2, web), 0.173 (112.9, te), 0.192 (112.5, te), 0.298 (113.8, noweb) | GONE | 0.481 |

## Inertia, tips, rotations (L0; tips and rotations as built -> corrected)

| mesh | operator | negative eigenvalues (LDL^T) | tip flap [m] | tip edge [m] | largest rotation [rad] (z [m]) | nodes above 0.5 rad | box fallback strips |
|---|---|---|---|---|---|---|---|
| N15_S30 | K | 0 | 14.5043 -> 14.5033 | -1.4718 -> -1.4712 | 1.36 (114.7) -> 1.36 (114.7) | 1220 -> 1217 | [0, 1, 2, 3, 4, 48, 49, 50, 51, 52] |
| N15_S30 | Keff | 0 | 14.2691 -> 14.2683 | -1.4437 -> -1.4431 | 1.89 (102.5) -> 1.89 (102.5) | 1659 -> 1602 | [0, 1, 2, 3, 4, 48, 49, 50, 51, 52] |
| N20_S15 | K | 0 | 14.4581 -> 14.4572 | -1.4685 -> -1.4680 | 2.35 (112.2) -> 2.35 (112.2) | 1005 -> 1006 | [0, 1, 2, 3, 4, 5, 17, 37, 48, 49, 50, 51, 52] |
| N20_S15 | Keff | 1 | 14.2262 -> 14.2254 | -1.4400 -> -1.4396 | 9.29 (112.2) -> 9.25 (112.2) | 1325 -> 1279 | [0, 1, 2, 3, 4, 5, 17, 37, 48, 49, 50, 51, 52] |
| N20_S20 | K | 0 | 14.4641 -> 14.4631 | -1.4710 -> -1.4705 | 2.44 (112.2) -> 2.43 (112.2) | 1346 -> 1343 | [0, 1, 2, 3, 37, 48, 49, 50, 51, 52] |
| N20_S20 | Keff | 1 | 14.2316 -> 14.2308 | -1.4424 -> -1.4420 | 7.30 (112.2) -> 7.27 (112.2) | 1786 -> 1727 | [0, 1, 2, 3, 37, 48, 49, 50, 51, 52] |
| N20_S25 | K | 0 | 14.4584 -> 14.4575 | -1.4710 -> -1.4704 | 4.37 (112.2) -> 4.37 (112.2) | 1692 -> 1674 | [0, 1, 2, 3, 48, 49, 50, 51, 52] |
| N20_S25 | Keff | 1 | 14.2260 -> 14.2253 | -1.4424 -> -1.4419 | 6.82 (112.2) -> 6.79 (112.2) | 2183 -> 2143 | [0, 1, 2, 3, 48, 49, 50, 51, 52] |
| N20_S30 | K | 0 | 14.4676 -> 14.4667 | -1.4725 -> -1.4719 | 4.68 (112.2) -> 4.67 (112.2) | 2013 -> 2014 | [0, 1, 2, 3, 8, 11, 48, 49, 50, 51, 52] |
| N20_S30 | Keff | 1 | 14.2350 -> 14.2342 | -1.4439 -> -1.4434 | 58.63 (112.2) -> 57.11 (112.2) | 2632 -> 2571 | [0, 1, 2, 3, 8, 11, 48, 49, 50, 51, 52] |
| N30_S30 | K | 0 | 14.4551 -> 14.4541 | -1.4690 -> -1.4686 | 4.57 (112.2) -> 4.57 (112.2) | 2635 -> 2664 | [0, 1, 2, 3, 48, 49, 50, 51, 52] |
| N30_S30 | Keff | 1 | 14.2269 -> 14.2261 | -1.4394 -> -1.4391 | 32.32 (112.2) -> 31.76 (112.2) | 3633 -> 3505 | [0, 1, 2, 3, 48, 49, 50, 51, 52] |
| N40_S30 | K | 0 | 14.4502 -> 14.4493 | -1.4682 -> -1.4677 | 4.61 (112.2) -> 4.61 (112.2) | 4082 -> 4109 | [0, 1, 2, 3, 4] |
| N40_S30 | Keff | 2 | 14.2220 -> 14.2212 | -1.4381 -> -1.4378 | 39.55 (112.2) -> 38.74 (112.2) | 5303 -> 5086 | [0, 1, 2, 3, 4] |

Tips, last step in % of the finest value (band 1 %): tip_flap_m_K: chordwise 0.034, spanwise 0.064; tip_flap_m_Keff: chordwise 0.034, spanwise 0.063; tip_edge_m_K: chordwise 0.060, spanwise 0.100; tip_edge_m_Keff: chordwise 0.091, spanwise 0.102

`box_skin` reads the ring where the section has no box: N15_S30: none; N20_S15: 87.5, 88.0, 88.5, 89.0, strip 37; N20_S20: 88.5, 89.0, 89.5, strip 37; N20_S25: 113.0; N20_S30: 92.5; N30_S30: 92.0; N40_S30: none

## K: per height, corrected: spread of the four finest / of the seven / N30_S30 - N20_S20 [deg]

| height | z [m] | R0 L0 | R0 L1 | R1 L0 | R1 L1 | RB L0 | RB L1 | RS L0 | RS L1 |
|---|---|---|---|---|---|---|---|---|---|
| 85.0 | 85.00 | 0.017 / 0.036 / +0.024 | 0.009 / 0.014 / +0.000 | 0.017 / 0.035 / +0.019 | 0.010 / 0.010 / -0.005 | 0.002 / 0.016 / -0.003 | 0.002 / 0.013 / +0.001 | 0.010 / 0.019 / -0.007 | 0.001 / 0.012 / +0.004 |
| 85.5 | 85.50 | 0.017 / 0.035 / +0.024 | 0.008 / 0.010 / +0.000 | 0.016 / 0.034 / +0.019 | 0.010 / 0.011 / -0.005 | 0.003 / 0.017 / -0.003 | 0.002 / 0.013 / +0.001 | 0.010 / 0.010 / -0.007 | 0.001 / 0.005 / +0.003 |
| 86.0 | 86.00 | 0.017 / 0.034 / +0.018 | 0.008 / 0.019 / -0.005 | 0.017 / 0.033 / +0.017 | 0.008 / 0.011 / -0.007 | 0.003 / 0.017 / -0.004 | 0.003 / 0.013 / +0.000 | 0.011 / 0.018 / -0.012 | 0.001 / 0.011 / -0.001 |
| 86.5 | 86.50 | 0.023 / 0.033 / +0.010 | 0.008 / 0.015 / -0.013 | 0.018 / 0.032 / +0.013 | 0.008 / 0.013 / -0.009 | 0.004 / 0.017 / -0.004 | 0.003 / 0.013 / +0.000 | 0.010 / 0.016 / -0.016 | 0.004 / 0.011 / -0.006 |
| 87.0 | 87.00 | 0.018 / 0.040 / +0.018 | 0.008 / 0.032 / -0.005 | 0.017 / 0.031 / +0.012 | 0.008 / 0.019 / -0.011 | 0.005 / 0.018 / -0.005 | 0.003 / 0.013 / -0.000 | 0.010 / 0.030 / -0.007 | 0.002 / 0.023 / +0.003 |
| 87.5 | 87.50 | 0.018 / 0.045 / +0.035 | 0.010 / 0.043 / +0.011 | 0.017 / 0.031 / +0.014 | 0.012 / 0.021 / -0.009 | 0.006 / 0.018 / -0.005 | 0.003 / 0.013 / -0.000 | 0.011 / 0.017 / -0.015 | 0.002 / 0.011 / -0.005 |
| 88.0 | 88.00 | 0.018 / 0.033 / +0.027 | 0.009 / 0.017 / +0.004 | 0.018 / 0.033 / +0.016 | 0.011 / 0.014 / -0.006 | 0.007 / 0.018 / -0.005 | 0.004 / 0.013 / +0.000 | 0.012 / 0.033 / -0.006 | 0.002 / 0.013 / +0.004 |
| 88.5 | 88.50 | 0.019 / 0.039 / +0.039 | 0.012 / 0.026 / +0.015 | 0.020 / 0.033 / +0.021 | 0.012 / 0.018 / -0.003 | 0.009 / 0.018 / -0.003 | 0.007 / 0.016 / +0.003 | 0.014 / 0.065 / +0.055 | 0.003 / 0.044 / +0.044 |
| 89.0 | 89.00 | 0.027 / 0.072 / +0.040 | 0.005 / 0.075 / +0.016 | 0.023 / 0.042 / +0.023 | 0.014 / 0.032 / -0.000 | 0.010 / 0.019 / -0.005 | 0.006 / 0.015 / +0.001 | 0.016 / 0.072 / +0.057 | 0.003 / 0.075 / +0.046 |
| 89.5 | 89.50 | 0.033 / 0.069 / -0.031 | 0.011 / 0.068 / -0.063 | 0.023 / 0.048 / +0.025 | 0.013 / 0.035 / -0.001 | 0.012 / 0.020 / -0.006 | 0.006 / 0.015 / +0.001 | 0.020 / 0.021 / -0.014 | 0.007 / 0.038 / -0.032 |
| 90.0 | 90.00 | 0.030 / 0.038 / +0.022 | 0.011 / 0.017 / -0.006 | 0.028 / 0.041 / +0.024 | 0.011 / 0.025 / -0.006 | 0.015 / 0.022 / -0.008 | 0.006 / 0.016 / -0.001 | 0.024 / 0.024 / -0.005 | 0.010 / 0.013 / +0.005 |
| 90.5 | 90.50 | 0.028 / 0.037 / +0.015 | 0.026 / 0.026 / -0.015 | 0.031 / 0.036 / +0.020 | 0.012 / 0.019 / -0.012 | 0.017 / 0.022 / -0.010 | 0.006 / 0.016 / -0.002 | 0.017 / 0.024 / -0.017 | 0.002 / 0.011 / -0.006 |
| 91.0 | 91.00 | 0.035 / 0.040 / +0.014 | 0.069 / 0.069 / -0.019 | 0.030 / 0.034 / +0.015 | 0.014 / 0.020 / -0.017 | 0.018 / 0.021 / -0.011 | 0.005 / 0.015 / -0.002 | 0.021 / 0.021 / -0.009 | 0.004 / 0.007 / +0.003 |
| 91.5 | 91.50 | 0.035 / 0.035 / +0.012 | 0.027 / 0.028 / -0.023 | 0.035 / 0.035 / +0.014 | 0.020 / 0.023 / -0.020 | 0.020 / 0.023 / -0.011 | 0.006 / 0.014 / -0.001 | 0.030 / 0.030 / -0.017 | 0.010 / 0.015 / -0.005 |
| 92.0 | 92.00 | 0.038 / 0.044 / +0.025 | 0.026 / 0.043 / -0.006 | 0.045 / 0.045 / +0.014 | 0.029 / 0.029 / -0.018 | 0.023 / 0.025 / -0.012 | 0.006 / 0.014 / -0.001 | 0.057 / 0.057 / -0.049 | 0.044 / 0.044 / -0.035 |
| 92.5 | 92.50 | 0.037 / 0.144 / -0.088 | 0.006 / 0.146 / -0.144 | 0.044 / 0.044 / +0.017 | 0.029 / 0.029 / -0.014 | 0.025 / 0.028 / -0.013 | 0.006 / 0.012 / -0.002 | 0.093 / 0.104 / +0.005 | 0.037 / 0.047 / +0.020 |
| 93.0 | 93.00 | 0.097 / 0.113 / +0.113 | 0.075 / 0.092 / +0.090 | 0.035 / 0.035 / +0.028 | 0.018 / 0.036 / -0.004 | 0.027 / 0.030 / -0.014 | 0.006 / 0.012 / -0.002 | 0.024 / 0.034 / -0.023 | 0.004 / 0.012 / -0.009 |
| 93.5 | 93.50 | 0.075 / 0.159 / +0.005 | 0.041 / 0.217 / -0.029 | 0.046 / 0.046 / +0.037 | 0.008 / 0.038 / +0.001 | 0.031 / 0.033 / -0.015 | 0.007 / 0.013 / -0.003 | 0.037 / 0.037 / +0.006 | 0.011 / 0.029 / +0.021 |
| 94.0 | 94.00 | 0.044 / 0.067 / +0.051 | 0.050 / 0.086 / +0.010 | 0.050 / 0.050 / +0.038 | 0.018 / 0.062 / -0.004 | 0.035 / 0.038 / -0.018 | 0.009 / 0.014 / -0.004 | 0.029 / 0.029 / +0.015 | 0.028 / 0.031 / +0.031 |
| 94.5 | 94.50 | 0.087 / 0.087 / +0.015 | 0.052 / 0.065 / -0.028 | 0.056 / 0.056 / +0.033 | 0.025 / 0.055 / -0.010 | 0.038 / 0.040 / -0.019 | 0.010 / 0.013 / -0.005 | 0.033 / 0.046 / -0.009 | 0.006 / 0.027 / +0.006 |
| 95.0 | 95.00 | 0.235 / 0.254 / +0.011 | 0.309 / 0.309 / -0.052 | 0.042 / 0.050 / +0.027 | 0.040 / 0.042 / -0.021 | 0.042 / 0.044 / -0.020 | 0.011 / 0.014 / -0.006 | 0.042 / 0.042 / -0.011 | 0.011 / 0.015 / +0.004 |
| 95.5 | 95.50 | 0.041 / 0.443 / +0.044 | 0.053 / 0.581 / -0.003 | 0.029 / 0.052 / +0.034 | 0.045 / 0.045 / -0.014 | 0.045 / 0.047 / -0.023 | 0.012 / 0.016 / -0.007 | 0.043 / 0.043 / -0.016 | 0.009 / 0.018 / -0.001 |
| 96.0 | 96.00 | 0.031 / 0.117 / +0.038 | 0.038 / 0.068 / -0.008 | 0.030 / 0.098 / +0.037 | 0.040 / 0.062 / -0.009 | 0.049 / 0.050 / -0.024 | 0.013 / 0.016 / -0.008 | 0.045 / 0.045 / -0.020 | 0.008 / 0.012 / -0.004 |
| 96.5 | 96.50 | 0.033 / 0.076 / +0.039 | 0.039 / 0.155 / -0.007 | 0.032 / 0.118 / +0.042 | 0.031 / 0.063 / -0.003 | 0.052 / 0.053 / -0.026 | 0.014 / 0.016 / -0.009 | 0.057 / 0.057 / -0.026 | 0.019 / 0.020 / -0.009 |
| 97.0 | 97.00 | 0.045 / 0.111 / +0.049 | 0.022 / 0.044 / +0.004 | 0.045 / 0.110 / +0.044 | 0.022 / 0.037 / -0.000 | 0.056 / 0.057 / -0.028 | 0.015 / 0.016 / -0.009 | 0.050 / 0.050 / -0.021 | 0.009 / 0.012 / -0.004 |
| 97.5 | 97.50 | 0.055 / 0.100 / +0.048 | 0.022 / 0.030 / +0.003 | 0.054 / 0.099 / +0.042 | 0.023 / 0.027 / -0.003 | 0.059 / 0.061 / -0.030 | 0.015 / 0.016 / -0.010 | 0.053 / 0.053 / -0.023 | 0.009 / 0.012 / -0.004 |
| 98.0 | 98.00 | 0.054 / 0.090 / +0.043 | 0.024 / 0.043 / -0.005 | 0.052 / 0.089 / +0.039 | 0.026 / 0.043 / -0.009 | 0.063 / 0.064 / -0.032 | 0.017 / 0.017 / -0.011 | 0.057 / 0.057 / -0.026 | 0.010 / 0.012 / -0.006 |
| 98.5 | 98.50 | 0.047 / 0.082 / +0.028 | 0.037 / 0.056 / -0.023 | 0.046 / 0.081 / +0.029 | 0.031 / 0.055 / -0.021 | 0.067 / 0.068 / -0.035 | 0.018 / 0.018 / -0.012 | 0.064 / 0.064 / -0.031 | 0.015 / 0.016 / -0.010 |
| 99.0 | 99.00 | 0.047 / 0.078 / +0.024 | 0.051 / 0.063 / -0.027 | 0.046 / 0.078 / +0.017 | 0.055 / 0.064 / -0.034 | 0.071 / 0.071 / -0.037 | 0.019 / 0.019 / -0.013 | 0.061 / 0.061 / -0.027 | 0.010 / 0.012 / -0.005 |
| 99.5 | 99.50 | 0.048 / 0.080 / +0.022 | 0.063 / 0.068 / -0.029 | 0.047 / 0.079 / +0.016 | 0.065 / 0.068 / -0.035 | 0.074 / 0.075 / -0.040 | 0.020 / 0.020 / -0.014 | 0.064 / 0.064 / -0.029 | 0.011 / 0.012 / -0.006 |
| 100.0 | 100.00 | 0.048 / 0.080 / +0.035 | 0.043 / 0.078 / -0.012 | 0.047 / 0.080 / +0.025 | 0.044 / 0.073 / -0.022 | 0.078 / 0.079 / -0.042 | 0.021 / 0.022 / -0.016 | 0.067 / 0.068 / -0.030 | 0.011 / 0.015 / -0.005 |
| 100.5 | 100.50 | 0.064 / 0.083 / +0.055 | 0.033 / 0.076 / +0.007 | 0.062 / 0.083 / +0.045 | 0.033 / 0.077 / -0.003 | 0.081 / 0.083 / -0.044 | 0.023 / 0.023 / -0.016 | 0.069 / 0.072 / -0.030 | 0.012 / 0.012 / -0.005 |
| 101.0 | 101.00 | 0.079 / 0.085 / +0.056 | 0.037 / 0.083 / +0.010 | 0.076 / 0.085 / +0.050 | 0.035 / 0.081 / +0.003 | 0.084 / 0.087 / -0.046 | 0.024 / 0.024 / -0.018 | 0.071 / 0.075 / -0.034 | 0.012 / 0.012 / -0.007 |
| 101.5 | 101.50 | 0.054 / 0.087 / +0.031 | 0.036 / 0.084 / -0.018 | 0.050 / 0.088 / +0.025 | 0.037 / 0.084 / -0.024 | 0.086 / 0.092 / -0.048 | 0.025 / 0.025 / -0.018 | 0.073 / 0.079 / -0.035 | 0.013 / 0.013 / -0.008 |
| 102.0 | 102.00 | 0.044 / 0.086 / +0.023 | 0.052 / 0.088 / -0.035 | 0.042 / 0.086 / +0.017 | 0.056 / 0.089 / -0.041 | 0.089 / 0.096 / -0.049 | 0.025 / 0.025 / -0.019 | 0.074 / 0.082 / -0.036 | 0.013 / 0.013 / -0.009 |
| 102.5 | 102.50 | 0.040 / 0.080 / +0.025 | 0.063 / 0.095 / -0.045 | 0.039 / 0.080 / +0.041 | 0.054 / 0.095 / -0.030 | 0.091 / 0.098 / -0.051 | 0.026 / 0.026 / -0.020 | 0.080 / 0.085 / -0.046 | 0.017 / 0.019 / -0.017 |
| 103.0 | 103.00 | 0.052 / 0.075 / +0.074 | 0.043 / 0.103 / +0.000 | 0.051 / 0.072 / +0.066 | 0.043 / 0.104 / -0.009 | 0.092 / 0.103 / -0.052 | 0.027 / 0.027 / -0.020 | 0.076 / 0.087 / -0.037 | 0.013 / 0.014 / -0.007 |
| 103.5 | 103.50 | 0.068 / 0.082 / +0.078 | 0.045 / 0.115 / +0.008 | 0.067 / 0.075 / +0.073 | 0.045 / 0.116 / +0.002 | 0.093 / 0.106 / -0.052 | 0.028 / 0.028 / -0.020 | 0.077 / 0.088 / -0.038 | 0.013 / 0.015 / -0.008 |
| 104.0 | 104.00 | 0.070 / 0.072 / +0.072 | 0.045 / 0.125 / -0.009 | 0.070 / 0.070 / +0.068 | 0.045 / 0.126 / -0.014 | 0.094 / 0.108 / -0.052 | 0.028 / 0.028 / -0.020 | 0.077 / 0.089 / -0.038 | 0.013 / 0.016 / -0.008 |
| 104.5 | 104.50 | 0.066 / 0.199 / +0.056 | 0.046 / 0.264 / -0.022 | 0.066 / 0.095 / +0.053 | 0.045 / 0.118 / -0.024 | 0.094 / 0.109 / -0.052 | 0.029 / 0.029 / -0.020 | 0.079 / 0.113 / -0.041 | 0.015 / 0.019 / -0.010 |
| 105.0 | 105.00 | 0.073 / 0.145 / +0.054 | 0.045 / 0.121 / -0.022 | 0.075 / 0.133 / +0.062 | 0.045 / 0.112 / -0.013 | 0.096 / 0.113 / -0.054 | 0.031 / 0.031 / -0.022 | 0.076 / 0.086 / -0.040 | 0.013 / 0.022 / -0.010 |
| 105.5 | 105.50 | 0.072 / 0.134 / +0.057 | 0.047 / 0.104 / -0.011 | 0.075 / 0.136 / +0.055 | 0.045 / 0.102 / -0.014 | 0.098 / 0.116 / -0.056 | 0.033 / 0.033 / -0.023 | 0.074 / 0.088 / -0.038 | 0.011 / 0.018 / -0.008 |
| 106.0 | 106.00 | 0.107 / 0.135 / +0.060 | 0.026 / 0.073 / -0.006 | 0.069 / 0.137 / +0.059 | 0.047 / 0.096 / -0.007 | 0.090 / 0.111 / -0.049 | 0.027 / 0.027 / -0.017 | 0.073 / 0.088 / -0.038 | 0.011 / 0.020 / -0.009 |
| 106.5 | 106.50 | 0.040 / 0.118 / +0.061 | 0.058 / 0.093 / -0.007 | 0.039 / 0.120 / +0.060 | 0.057 / 0.093 / -0.007 | 0.091 / 0.114 / -0.049 | 0.027 / 0.027 / -0.017 | 0.072 / 0.088 / -0.037 | 0.011 / 0.021 / -0.008 |
| 107.0 | 107.00 | 0.037 / 0.121 / +0.044 | 0.069 / 0.102 / -0.020 | 0.036 / 0.120 / +0.044 | 0.069 / 0.103 / -0.020 | 0.094 / 0.118 / -0.052 | 0.031 / 0.031 / -0.020 | 0.071 / 0.087 / -0.036 | 0.011 / 0.022 / -0.008 |
| 107.5 | 107.50 | 0.145 / 0.215 / +0.028 | 0.174 / 0.225 / -0.037 | 0.033 / 0.134 / +0.028 | 0.065 / 0.117 / -0.036 | 0.099 / 0.125 / -0.056 | 0.035 / 0.035 / -0.025 | 0.070 / 0.096 / -0.035 | 0.011 / 0.044 / -0.008 |
| 108.0 | 108.00 | 0.032 / 0.129 / +0.018 | 0.053 / 0.123 / -0.042 | 0.031 / 0.136 / +0.017 | 0.054 / 0.125 / -0.043 | 0.098 / 0.125 / -0.054 | 0.033 / 0.033 / -0.023 | 0.070 / 0.087 / -0.034 | 0.010 / 0.026 / -0.008 |
| 108.5 | 108.50 | 0.050 / 0.108 / +0.035 | 0.051 / 0.083 / -0.029 | 0.051 / 0.129 / +0.035 | 0.052 / 0.112 / -0.029 | 0.101 / 0.133 / -0.053 | 0.035 / 0.035 / -0.022 | 0.071 / 0.125 / -0.028 | 0.010 / 0.018 / -0.003 |
| 109.0 | 109.00 | 0.068 / 0.207 / +0.074 | 0.050 / 0.221 / -0.003 | 0.068 / 0.126 / +0.073 | 0.051 / 0.089 / -0.004 | 0.104 / 0.135 / -0.056 | 0.036 / 0.036 / -0.025 | 0.071 / 0.106 / -0.029 | 0.010 / 0.014 / -0.004 |
| 109.5 | 109.50 | 0.068 / 0.111 / +0.074 | 0.051 / 0.087 / -0.010 | 0.069 / 0.112 / +0.074 | 0.052 / 0.088 / -0.010 | 0.108 / 0.140 / -0.060 | 0.037 / 0.037 / -0.027 | 0.071 / 0.108 / -0.029 | 0.009 / 0.015 / -0.005 |
| 110.0 | 110.00 | 0.064 / 0.111 / +0.054 | 0.052 / 0.097 / -0.032 | 0.064 / 0.111 / +0.055 | 0.054 / 0.098 / -0.031 | 0.114 / 0.148 / -0.065 | 0.042 / 0.042 / -0.032 | 0.072 / 0.110 / -0.030 | 0.010 / 0.017 / -0.006 |
| 110.5 | 110.50 | 0.057 / 0.123 / +0.032 | 0.058 / 0.105 / -0.052 | 0.059 / 0.125 / +0.033 | 0.059 / 0.106 / -0.050 | 0.114 / 0.150 / -0.049 | 0.041 / 0.041 / -0.015 | 0.082 / 0.111 / +0.006 | 0.041 / 0.045 / +0.029 |
| 111.0 | 111.00 | 0.111 / 0.160 / +0.020 | 0.168 / 0.168 / -0.049 | 0.074 / 0.152 / +0.020 | 0.071 / 0.105 / -0.049 | 0.114 / 0.153 / -0.050 | 0.042 / 0.043 / -0.018 | 0.069 / 0.112 / -0.026 | 0.050 / 0.051 / -0.006 |
| 111.5 | 111.50 | 0.144 / 0.208 / +0.029 | 0.132 / 0.153 / -0.028 | 0.084 / 0.150 / +0.028 | 0.073 / 0.093 / -0.029 | 0.101 / 0.140 / -0.053 | 0.031 / 0.034 / -0.022 | 0.068 / 0.109 / -0.028 | 0.015 / 0.018 / -0.011 |
| 112.0 | 112.00 | 0.184 / 0.184 / +0.039 | 0.197 / 0.197 / -0.013 | 0.076 / 0.098 / +0.038 | 0.058 / 0.089 / -0.014 | 0.117 / 0.145 / -0.061 | 0.044 / 0.046 / -0.033 | 0.258 / 0.332 / -0.041 | 0.306 / 0.333 / -0.027 |
| 112.5 | 112.50 | 0.090 / 0.099 / +0.025 | 0.032 / 0.068 / -0.013 | 0.056 / 0.081 / +0.026 | 0.050 / 0.084 / -0.013 | nan / nan / +nan | nan / nan / +nan | 0.187 / 0.187 / -0.065 | 0.113 / 0.173 / -0.059 |
| 113.0 | 113.00 | 0.130 / 0.142 / -0.015 | 0.221 / 0.275 / -0.026 | 0.088 / 0.088 / -0.029 | 0.076 / 0.076 / -0.041 | nan / nan / +nan | nan / nan / +nan | 1.894 / 1.953 / -0.099 | 1.927 / 2.051 / -0.089 |
| strip 36 | 85.96 | 0.017 / 0.034 / +0.018 | 0.008 / 0.019 / -0.005 | 0.017 / 0.034 / +0.017 | 0.008 / 0.010 / -0.006 | 0.003 / 0.017 / -0.004 | 0.003 / 0.013 / +0.000 | 0.011 / 0.018 / -0.012 | 0.001 / 0.011 / -0.001 |
| strip 37 | 88.35 | 0.018 / 0.042 / +0.028 | 0.011 / 0.030 / +0.005 | 0.019 / 0.035 / +0.019 | 0.011 / 0.012 / -0.004 | 0.008 / 0.018 / -0.004 | 0.005 / 0.015 / +0.002 | 0.014 / 0.067 / +0.044 | 0.003 / 0.048 / +0.033 |
| strip 38 | 90.73 | 0.029 / 0.037 / -0.003 | 0.023 / 0.033 / -0.033 | 0.031 / 0.037 / +0.018 | 0.012 / 0.018 / -0.013 | 0.018 / 0.022 / -0.011 | 0.005 / 0.016 / -0.002 | 0.021 / 0.024 / -0.015 | 0.004 / 0.009 / -0.004 |
| strip 39 | 93.12 | 0.117 / 0.146 / +0.146 | 0.093 / 0.128 / +0.128 | 0.034 / 0.035 / +0.030 | 0.012 / 0.029 / -0.002 | 0.028 / 0.031 / -0.014 | 0.006 / 0.012 / -0.002 | 0.031 / 0.031 / -0.007 | 0.027 / 0.027 / +0.006 |
| strip 40 | 95.51 | 0.031 / 0.443 / +0.034 | 0.038 / 0.581 / -0.014 | 0.031 / 0.051 / +0.037 | 0.043 / 0.060 / -0.011 | 0.045 / 0.047 / -0.022 | 0.012 / 0.016 / -0.007 | 0.044 / 0.047 / -0.024 | 0.009 / 0.012 / -0.008 |
| strip 41 | 97.90 | 0.053 / 0.091 / +0.039 | 0.024 / 0.040 / -0.009 | 0.055 / 0.091 / +0.040 | 0.022 / 0.040 / -0.008 | 0.062 / 0.064 / -0.032 | 0.017 / 0.017 / -0.011 | 0.057 / 0.059 / -0.029 | 0.012 / 0.013 / -0.009 |
| strip 42 | 100.29 | 0.048 / 0.082 / +0.036 | 0.032 / 0.075 / -0.011 | 0.049 / 0.085 / +0.037 | 0.029 / 0.071 / -0.010 | 0.080 / 0.081 / -0.043 | 0.022 / 0.022 / -0.016 | 0.070 / 0.072 / -0.037 | 0.013 / 0.014 / -0.012 |
| strip 43 | 102.67 | 0.040 / 0.078 / +0.050 | 0.051 / 0.096 / -0.026 | 0.043 / 0.099 / +0.049 | 0.050 / 0.070 / -0.027 | 0.091 / 0.101 / -0.051 | 0.026 / 0.026 / -0.019 | 0.078 / 0.086 / -0.041 | 0.014 / 0.015 / -0.012 |
| strip 44 | 105.06 | 0.075 / 0.137 / +0.054 | 0.044 / 0.103 / -0.023 | 0.077 / 0.123 / +0.058 | 0.038 / 0.086 / -0.018 | 0.095 / 0.112 / -0.052 | 0.029 / 0.029 / -0.019 | 0.076 / 0.080 / -0.039 | 0.013 / 0.027 / -0.009 |
| strip 45 | 107.45 | 0.116 / 0.183 / +0.030 | 0.148 / 0.196 / -0.034 | 0.034 / 0.128 / +0.028 | 0.066 / 0.108 / -0.036 | 0.096 / 0.121 / -0.053 | 0.032 / 0.032 / -0.021 | 0.070 / 0.086 / -0.035 | 0.011 / 0.024 / -0.008 |
| strip 46 | 109.84 | 0.067 / 0.108 / +0.060 | 0.052 / 0.093 / -0.023 | 0.068 / 0.107 / +0.061 | 0.053 / 0.089 / -0.023 | 0.111 / 0.144 / -0.062 | 0.039 / 0.039 / -0.029 | 0.072 / 0.109 / -0.030 | 0.009 / 0.017 / -0.005 |
| strip 47 | 112.22 | 0.109 / 0.109 / +0.041 | 0.080 / 0.090 / -0.008 | 0.072 / 0.074 / +0.039 | 0.050 / 0.084 / -0.010 | 0.149 / 0.163 / -0.078 | 0.070 / 0.075 / -0.053 | 0.230 / 0.276 / -0.063 | 0.266 / 0.303 / -0.053 |
| 0.6 R | 68.61 | 0.002 / 0.018 / -0.000 | 0.002 / 0.006 / -0.001 | 0.002 / 0.018 / -0.001 | 0.001 / 0.005 / -0.001 | 0.008 / 0.027 / +0.005 | 0.005 / 0.018 / +0.005 | 0.004 / 0.004 / +0.004 | 0.001 / 0.009 / +0.000 |
| 0.8 R | 92.81 | 0.104 / 0.126 / +0.126 | 0.078 / 0.106 / +0.106 | 0.034 / 0.035 / +0.029 | 0.012 / 0.028 / -0.004 | 0.026 / 0.029 / -0.013 | 0.006 / 0.013 / -0.002 | 0.029 / 0.029 / -0.008 | 0.023 / 0.023 / +0.005 |
| 0.95 R | 110.95 | 0.067 / 0.101 / +0.051 | 0.063 / 0.090 / -0.016 | 0.050 / 0.084 / +0.051 | 0.051 / 0.087 / -0.017 | 0.127 / 0.153 / -0.070 | 0.051 / 0.056 / -0.040 | 0.108 / 0.149 / -0.045 | 0.126 / 0.144 / -0.028 |

## Keff: per height, corrected: spread of the four finest / of the seven / N30_S30 - N20_S20 [deg]

| height | z [m] | R0 L0 | R0 L1 | R1 L0 | R1 L1 | RB L0 | RB L1 | RS L0 | RS L1 |
|---|---|---|---|---|---|---|---|---|---|
| 85.0 | 85.00 | 0.017 / 0.034 / +0.023 | 0.008 / 0.014 / +0.000 | 0.016 / 0.034 / +0.018 | 0.010 / 0.010 / -0.005 | 0.002 / 0.015 / -0.003 | 0.002 / 0.012 / +0.000 | 0.009 / 0.018 / -0.007 | 0.001 / 0.011 / +0.003 |
| 85.5 | 85.50 | 0.016 / 0.033 / +0.023 | 0.007 / 0.010 / -0.000 | 0.015 / 0.032 / +0.018 | 0.009 / 0.011 / -0.005 | 0.003 / 0.016 / -0.004 | 0.002 / 0.012 / +0.000 | 0.010 / 0.010 / -0.008 | 0.001 / 0.005 / +0.002 |
| 86.0 | 86.00 | 0.016 / 0.033 / +0.017 | 0.008 / 0.019 / -0.006 | 0.016 / 0.031 / +0.015 | 0.008 / 0.011 / -0.007 | 0.003 / 0.016 / -0.004 | 0.002 / 0.012 / -0.000 | 0.011 / 0.017 / -0.012 | 0.001 / 0.010 / -0.002 |
| 86.5 | 86.50 | 0.022 / 0.030 / +0.008 | 0.007 / 0.015 / -0.013 | 0.017 / 0.030 / +0.012 | 0.008 / 0.013 / -0.010 | 0.003 / 0.016 / -0.005 | 0.002 / 0.012 / -0.000 | 0.010 / 0.016 / -0.016 | 0.004 / 0.011 / -0.006 |
| 87.0 | 87.00 | 0.016 / 0.039 / +0.016 | 0.007 / 0.032 / -0.005 | 0.015 / 0.028 / +0.010 | 0.008 / 0.019 / -0.011 | 0.004 / 0.017 / -0.005 | 0.002 / 0.012 / -0.001 | 0.010 / 0.027 / -0.007 | 0.001 / 0.021 / +0.003 |
| 87.5 | 87.50 | 0.016 / 0.045 / +0.033 | 0.010 / 0.043 / +0.012 | 0.016 / 0.029 / +0.012 | 0.011 / 0.019 / -0.009 | 0.005 / 0.017 / -0.006 | 0.003 / 0.012 / -0.001 | 0.010 / 0.021 / -0.015 | 0.001 / 0.008 / -0.005 |
| 88.0 | 88.00 | 0.016 / 0.030 / +0.025 | 0.009 / 0.015 / +0.005 | 0.015 / 0.029 / +0.014 | 0.010 / 0.014 / -0.006 | 0.006 / 0.017 / -0.006 | 0.003 / 0.012 / -0.000 | 0.011 / 0.039 / -0.005 | 0.001 / 0.022 / +0.005 |
| 88.5 | 88.50 | 0.016 / 0.036 / +0.036 | 0.012 / 0.027 / +0.015 | 0.017 / 0.029 / +0.018 | 0.012 / 0.021 / -0.003 | 0.008 / 0.018 / -0.003 | 0.006 / 0.015 / +0.002 | 0.013 / 0.070 / +0.061 | 0.003 / 0.052 / +0.052 |
| 89.0 | 89.00 | 0.026 / 0.073 / +0.040 | 0.005 / 0.076 / +0.018 | 0.021 / 0.041 / +0.020 | 0.014 / 0.034 / -0.002 | 0.009 / 0.018 / -0.005 | 0.005 / 0.014 / +0.001 | 0.014 / 0.077 / +0.067 | 0.002 / 0.076 / +0.059 |
| 89.5 | 89.50 | 0.031 / 0.068 / -0.035 | 0.012 / 0.069 / -0.064 | 0.021 / 0.045 / +0.021 | 0.013 / 0.036 / -0.003 | 0.010 / 0.019 / -0.006 | 0.006 / 0.014 / +0.000 | 0.019 / 0.019 / -0.005 | 0.007 / 0.026 / -0.019 |
| 90.0 | 90.00 | 0.030 / 0.032 / +0.016 | 0.009 / 0.020 / -0.010 | 0.025 / 0.037 / +0.019 | 0.012 / 0.026 / -0.009 | 0.013 / 0.021 / -0.008 | 0.005 / 0.015 / -0.001 | 0.022 / 0.022 / -0.003 | 0.008 / 0.013 / +0.008 |
| 90.5 | 90.50 | 0.024 / 0.030 / +0.008 | 0.028 / 0.028 / -0.019 | 0.026 / 0.029 / +0.013 | 0.013 / 0.022 / -0.015 | 0.015 / 0.021 / -0.010 | 0.005 / 0.015 / -0.002 | 0.015 / 0.023 / -0.016 | 0.003 / 0.011 / -0.006 |
| 91.0 | 91.00 | 0.034 / 0.036 / +0.008 | 0.065 / 0.065 / -0.020 | 0.024 / 0.026 / +0.008 | 0.016 / 0.025 / -0.020 | 0.016 / 0.021 / -0.010 | 0.005 / 0.015 / -0.002 | 0.019 / 0.019 / -0.009 | 0.004 / 0.007 / +0.002 |
| 91.5 | 91.50 | 0.031 / 0.031 / +0.005 | 0.033 / 0.035 / -0.024 | 0.029 / 0.029 / +0.006 | 0.024 / 0.028 / -0.023 | 0.018 / 0.021 / -0.011 | 0.005 / 0.014 / -0.002 | 0.026 / 0.026 / -0.017 | 0.009 / 0.013 / -0.006 |
| 92.0 | 92.00 | 0.034 / 0.041 / +0.020 | 0.028 / 0.048 / -0.004 | 0.038 / 0.038 / +0.006 | 0.031 / 0.033 / -0.019 | 0.020 / 0.023 / -0.011 | 0.005 / 0.013 / -0.002 | 0.081 / 0.081 / -0.077 | 0.073 / 0.073 / -0.068 |
| 92.5 | 92.50 | 0.035 / 0.132 / -0.087 | 0.009 / 0.141 / -0.133 | 0.035 / 0.035 / +0.009 | 0.030 / 0.041 / -0.015 | 0.022 / 0.025 / -0.012 | 0.006 / 0.012 / -0.002 | 0.126 / 0.137 / +0.012 | 0.083 / 0.093 / +0.026 |
| 93.0 | 93.00 | 0.089 / 0.109 / +0.109 | 0.075 / 0.094 / +0.092 | 0.023 / 0.023 / +0.019 | 0.020 / 0.054 / -0.006 | 0.024 / 0.028 / -0.013 | 0.006 / 0.011 / -0.003 | 0.022 / 0.030 / -0.020 | 0.011 / 0.017 / -0.008 |
| 93.5 | 93.50 | 0.054 / 0.183 / -0.024 | 0.058 / 0.244 / -0.053 | 0.025 / 0.040 / +0.023 | 0.021 / 0.069 / -0.006 | 0.028 / 0.031 / -0.014 | 0.007 / 0.011 / -0.003 | 0.035 / 0.035 / +0.014 | 0.012 / 0.037 / +0.028 |
| 94.0 | 94.00 | 0.043 / 0.119 / +0.039 | 0.076 / 0.143 / +0.008 | 0.030 / 0.073 / +0.021 | 0.035 / 0.108 / -0.011 | 0.032 / 0.035 / -0.017 | 0.010 / 0.012 / -0.005 | 0.028 / 0.028 / +0.017 | 0.032 / 0.032 / +0.031 |
| 94.5 | 94.50 | 0.066 / 0.066 / -0.013 | 0.065 / 0.086 / -0.046 | 0.040 / 0.052 / +0.006 | 0.055 / 0.101 / -0.026 | 0.035 / 0.038 / -0.018 | 0.011 / 0.013 / -0.006 | 0.032 / 0.050 / -0.005 | 0.007 / 0.033 / +0.008 |
| 95.0 | 95.00 | 0.350 / 0.350 / -0.030 | 0.410 / 0.410 / -0.078 | 0.062 / 0.062 / -0.007 | 0.080 / 0.093 / -0.042 | 0.039 / 0.041 / -0.019 | 0.013 / 0.014 / -0.007 | 0.040 / 0.040 / -0.009 | 0.010 / 0.014 / +0.004 |
| 95.5 | 95.50 | 0.090 / 0.581 / +0.013 | 0.101 / 0.718 / -0.018 | 0.082 / 0.082 / +0.004 | 0.091 / 0.109 / -0.028 | 0.042 / 0.044 / -0.021 | 0.014 / 0.015 / -0.008 | 0.042 / 0.042 / -0.016 | 0.011 / 0.021 / -0.003 |
| 96.0 | 96.00 | 0.067 / 0.097 / +0.007 | 0.074 / 0.092 / -0.023 | 0.070 / 0.076 / +0.008 | 0.076 / 0.088 / -0.022 | 0.046 / 0.047 / -0.023 | 0.015 / 0.015 / -0.009 | 0.043 / 0.043 / -0.020 | 0.011 / 0.012 / -0.006 |
| 96.5 | 96.50 | 0.052 / 0.111 / +0.009 | 0.063 / 0.205 / -0.017 | 0.045 / 0.062 / +0.012 | 0.055 / 0.075 / -0.013 | 0.049 / 0.050 / -0.025 | 0.016 / 0.016 / -0.010 | 0.056 / 0.056 / -0.025 | 0.022 / 0.022 / -0.011 |
| 97.0 | 97.00 | 0.033 / 0.041 / +0.017 | 0.049 / 0.063 / -0.006 | 0.033 / 0.040 / +0.012 | 0.049 / 0.062 / -0.010 | 0.053 / 0.054 / -0.027 | 0.018 / 0.018 / -0.012 | 0.049 / 0.049 / -0.021 | 0.012 / 0.012 / -0.006 |
| 97.5 | 97.50 | 0.028 / 0.028 / +0.013 | 0.048 / 0.085 / -0.009 | 0.028 / 0.028 / +0.006 | 0.048 / 0.086 / -0.016 | 0.056 / 0.058 / -0.030 | 0.018 / 0.019 / -0.013 | 0.052 / 0.052 / -0.023 | 0.013 / 0.013 / -0.007 |
| 98.0 | 98.00 | 0.029 / 0.029 / +0.001 | 0.049 / 0.109 / -0.023 | 0.031 / 0.033 / -0.004 | 0.051 / 0.110 / -0.027 | 0.062 / 0.062 / -0.032 | 0.021 / 0.021 / -0.014 | 0.056 / 0.056 / -0.025 | 0.015 / 0.015 / -0.009 |
| 98.5 | 98.50 | 0.053 / 0.053 / -0.021 | 0.071 / 0.127 / -0.045 | 0.048 / 0.048 / -0.020 | 0.065 / 0.127 / -0.044 | 0.066 / 0.066 / -0.034 | 0.022 / 0.022 / -0.015 | 0.063 / 0.063 / -0.031 | 0.020 / 0.020 / -0.013 |
| 99.0 | 99.00 | 0.071 / 0.071 / -0.026 | 0.088 / 0.138 / -0.049 | 0.076 / 0.076 / -0.035 | 0.093 / 0.139 / -0.057 | 0.069 / 0.069 / -0.037 | 0.024 / 0.024 / -0.017 | 0.060 / 0.060 / -0.027 | 0.015 / 0.015 / -0.008 |
| 99.5 | 99.50 | 0.077 / 0.077 / -0.027 | 0.095 / 0.148 / -0.047 | 0.080 / 0.080 / -0.035 | 0.097 / 0.150 / -0.054 | 0.073 / 0.073 / -0.039 | 0.025 / 0.025 / -0.018 | 0.063 / 0.063 / -0.029 | 0.015 / 0.015 / -0.009 |
| 100.0 | 100.00 | 0.056 / 0.069 / -0.012 | 0.069 / 0.161 / -0.025 | 0.060 / 0.071 / -0.026 | 0.072 / 0.163 / -0.039 | 0.076 / 0.077 / -0.042 | 0.026 / 0.026 / -0.019 | 0.065 / 0.067 / -0.029 | 0.015 / 0.015 / -0.009 |
| 100.5 | 100.50 | 0.055 / 0.083 / +0.002 | 0.071 / 0.177 / -0.010 | 0.057 / 0.085 / -0.012 | 0.072 / 0.179 / -0.023 | 0.080 / 0.082 / -0.044 | 0.027 / 0.027 / -0.020 | 0.067 / 0.071 / -0.030 | 0.016 / 0.016 / -0.009 |
| 101.0 | 101.00 | 0.066 / 0.099 / -0.010 | 0.079 / 0.195 / -0.019 | 0.069 / 0.101 / -0.020 | 0.080 / 0.197 / -0.028 | 0.084 / 0.087 / -0.047 | 0.029 / 0.029 / -0.022 | 0.071 / 0.075 / -0.034 | 0.017 / 0.017 / -0.011 |
| 101.5 | 101.50 | 0.080 / 0.121 / -0.042 | 0.088 / 0.214 / -0.054 | 0.086 / 0.124 / -0.052 | 0.091 / 0.217 / -0.063 | 0.087 / 0.092 / -0.048 | 0.030 / 0.031 / -0.023 | 0.073 / 0.079 / -0.035 | 0.018 / 0.018 / -0.012 |
| 102.0 | 102.00 | 0.114 / 0.153 / -0.048 | 0.116 / 0.237 / -0.071 | 0.121 / 0.157 / -0.056 | 0.122 / 0.240 / -0.079 | 0.089 / 0.097 / -0.050 | 0.031 / 0.031 / -0.023 | 0.074 / 0.082 / -0.037 | 0.018 / 0.018 / -0.013 |
| 102.5 | 102.50 | 0.133 / 0.198 / -0.046 | 0.127 / 0.258 / -0.080 | 0.125 / 0.198 / -0.029 | 0.118 / 0.259 / -0.063 | 0.091 / 0.100 / -0.051 | 0.032 / 0.033 / -0.024 | 0.080 / 0.086 / -0.046 | 0.023 / 0.025 / -0.021 |
| 103.0 | 103.00 | 0.122 / 0.238 / +0.006 | 0.105 / 0.266 / -0.028 | 0.124 / 0.243 / -0.002 | 0.105 / 0.266 / -0.036 | 0.092 / 0.105 / -0.052 | 0.033 / 0.033 / -0.024 | 0.076 / 0.088 / -0.037 | 0.019 / 0.019 / -0.012 |
| 103.5 | 103.50 | 0.117 / 0.287 / +0.012 | 0.097 / 0.265 / -0.020 | 0.118 / 0.294 / +0.008 | 0.098 / 0.266 / -0.023 | 0.093 / 0.109 / -0.052 | 0.034 / 0.034 / -0.024 | 0.077 / 0.090 / -0.038 | 0.019 / 0.019 / -0.012 |
| 104.0 | 104.00 | 0.105 / 0.345 / +0.009 | 0.088 / 0.266 / -0.034 | 0.106 / 0.353 / +0.006 | 0.088 / 0.269 / -0.036 | 0.094 / 0.111 / -0.053 | 0.034 / 0.034 / -0.024 | 0.077 / 0.092 / -0.038 | 0.019 / 0.019 / -0.012 |
| 104.5 | 104.50 | 0.082 / 0.504 / -0.001 | 0.081 / 0.428 / -0.039 | 0.083 / 0.362 / -0.006 | 0.082 / 0.242 / -0.044 | 0.094 / 0.113 / -0.052 | 0.035 / 0.035 / -0.024 | 0.079 / 0.106 / -0.040 | 0.021 / 0.024 / -0.015 |
| 105.0 | 105.00 | 0.043 / 0.346 / +0.006 | 0.077 / 0.237 / -0.034 | 0.045 / 0.327 / +0.015 | 0.077 / 0.215 / -0.024 | 0.096 / 0.116 / -0.054 | 0.037 / 0.037 / -0.026 | 0.076 / 0.091 / -0.039 | 0.019 / 0.020 / -0.014 |
| 105.5 | 105.50 | 0.025 / 0.289 / +0.015 | 0.075 / 0.186 / -0.022 | 0.025 / 0.291 / +0.012 | 0.072 / 0.185 / -0.024 | 0.097 / 0.120 / -0.055 | 0.039 / 0.039 / -0.027 | 0.074 / 0.092 / -0.037 | 0.018 / 0.018 / -0.012 |
| 106.0 | 106.00 | 0.067 / 0.271 / +0.026 | 0.037 / 0.128 / -0.014 | 0.007 / 0.274 / +0.023 | 0.070 / 0.162 / -0.017 | 0.091 / 0.115 / -0.048 | 0.033 / 0.033 / -0.020 | 0.074 / 0.093 / -0.037 | 0.018 / 0.018 / -0.012 |
| 106.5 | 106.50 | 0.042 / 0.240 / +0.028 | 0.086 / 0.147 / -0.019 | 0.042 / 0.243 / +0.027 | 0.086 / 0.148 / -0.019 | 0.092 / 0.118 / -0.048 | 0.034 / 0.034 / -0.020 | 0.073 / 0.093 / -0.036 | 0.019 / 0.019 / -0.012 |
| 107.0 | 107.00 | 0.060 / 0.232 / +0.015 | 0.090 / 0.147 / -0.035 | 0.061 / 0.231 / +0.014 | 0.091 / 0.148 / -0.034 | 0.095 / 0.123 / -0.050 | 0.038 / 0.038 / -0.023 | 0.073 / 0.094 / -0.035 | 0.019 / 0.019 / -0.011 |
| 107.5 | 107.50 | 0.198 / 0.372 / +0.007 | 0.223 / 0.294 / -0.051 | 0.044 / 0.228 / +0.007 | 0.077 / 0.150 / -0.049 | 0.099 / 0.130 / -0.053 | 0.042 / 0.042 / -0.026 | 0.072 / 0.094 / -0.033 | 0.019 / 0.031 / -0.011 |
| 108.0 | 108.00 | 0.034 / 0.205 / +0.015 | 0.057 / 0.143 / -0.049 | 0.032 / 0.213 / +0.013 | 0.057 / 0.145 / -0.050 | 0.099 / 0.131 / -0.050 | 0.041 / 0.041 / -0.024 | 0.073 / 0.095 / -0.032 | 0.020 / 0.020 / -0.011 |
| 108.5 | 108.50 | 0.062 / 0.174 / +0.048 | 0.050 / 0.089 / -0.031 | 0.063 / 0.199 / +0.048 | 0.051 / 0.122 / -0.030 | 0.103 / 0.140 / -0.048 | 0.043 / 0.043 / -0.022 | 0.075 / 0.129 / -0.025 | 0.021 / 0.030 / -0.006 |
| 109.0 | 109.00 | 0.084 / 0.301 / +0.086 | 0.050 / 0.272 / -0.009 | 0.084 / 0.191 / +0.085 | 0.051 / 0.105 / -0.010 | 0.107 / 0.144 / -0.050 | 0.045 / 0.045 / -0.024 | 0.076 / 0.116 / -0.026 | 0.021 / 0.021 / -0.007 |
| 109.5 | 109.50 | 0.079 / 0.187 / +0.075 | 0.060 / 0.122 / -0.024 | 0.080 / 0.190 / +0.075 | 0.060 / 0.122 / -0.024 | 0.112 / 0.151 / -0.053 | 0.048 / 0.048 / -0.026 | 0.078 / 0.120 / -0.026 | 0.022 / 0.022 / -0.008 |
| 110.0 | 110.00 | 0.084 / 0.237 / +0.043 | 0.079 / 0.168 / -0.057 | 0.085 / 0.238 / +0.045 | 0.080 / 0.167 / -0.055 | 0.119 / 0.160 / -0.056 | 0.053 / 0.053 / -0.029 | 0.081 / 0.124 / -0.026 | 0.024 / 0.024 / -0.009 |
| 110.5 | 110.50 | 0.117 / 0.328 / +0.026 | 0.116 / 0.236 / -0.072 | 0.102 / 0.330 / +0.011 | 0.117 / 0.236 / -0.087 | 0.122 / 0.166 / -0.041 | 0.054 / 0.054 / -0.014 | 0.082 / 0.128 / +0.001 | 0.038 / 0.038 / +0.017 |
| 111.0 | 111.00 | 0.376 / 0.455 / -0.015 | 0.400 / 0.400 / -0.107 | 0.155 / 0.463 / -0.017 | 0.178 / 0.331 / -0.110 | 0.125 / 0.172 / -0.041 | 0.058 / 0.058 / -0.017 | 0.083 / 0.132 / -0.020 | 0.066 / 0.066 / -0.008 |
| 111.5 | 111.50 | 0.304 / 0.659 / -0.030 | 0.277 / 0.470 / -0.121 | 0.231 / 0.589 / -0.031 | 0.242 / 0.435 / -0.123 | 0.115 / 0.169 / -0.045 | 0.050 / 0.050 / -0.023 | 0.079 / 0.132 / -0.024 | 0.032 / 0.032 / -0.015 |
| 112.0 | 112.00 | 0.515 / 0.577 / -0.036 | 0.560 / 0.560 / -0.123 | 0.245 / 0.591 / -0.038 | 0.272 / 0.487 / -0.125 | 0.118 / 0.174 / -0.073 | 0.053 / 0.055 / -0.053 | 0.264 / 0.369 / -0.054 | 0.307 / 0.353 / -0.047 |
| 112.5 | 112.50 | 0.168 / 0.211 / -0.042 | 0.254 / 0.254 / -0.075 | 0.136 / 0.241 / -0.039 | 0.221 / 0.286 / -0.074 | nan / nan / +nan | nan / nan / +nan | 0.214 / 0.214 / -0.119 | 0.151 / 0.151 / -0.119 |
| 113.0 | 113.00 | 0.276 / 0.276 / -0.049 | 0.337 / 0.337 / -0.007 | 0.204 / 0.290 / -0.072 | 0.103 / 0.162 / -0.032 | nan / nan / +nan | nan / nan / +nan | 1.942 / 1.942 / -0.172 | 1.938 / 1.938 / -0.165 |
| strip 36 | 85.96 | 0.016 / 0.033 / +0.017 | 0.008 / 0.019 / -0.006 | 0.017 / 0.032 / +0.016 | 0.008 / 0.010 / -0.007 | 0.003 / 0.016 / -0.004 | 0.002 / 0.012 / -0.000 | 0.011 / 0.017 / -0.012 | 0.001 / 0.010 / -0.002 |
| strip 37 | 88.35 | 0.015 / 0.044 / +0.026 | 0.011 / 0.037 / +0.004 | 0.016 / 0.031 / +0.017 | 0.011 / 0.013 / -0.004 | 0.007 / 0.018 / -0.005 | 0.005 / 0.014 / +0.001 | 0.014 / 0.078 / +0.049 | 0.003 / 0.062 / +0.041 |
| strip 38 | 90.73 | 0.020 / 0.029 / -0.010 | 0.025 / 0.037 / -0.037 | 0.026 / 0.030 / +0.012 | 0.014 / 0.022 / -0.016 | 0.016 / 0.021 / -0.010 | 0.004 / 0.015 / -0.002 | 0.020 / 0.023 / -0.015 | 0.004 / 0.009 / -0.004 |
| strip 39 | 93.12 | 0.110 / 0.139 / +0.139 | 0.091 / 0.127 / +0.127 | 0.026 / 0.026 / +0.021 | 0.014 / 0.050 / -0.005 | 0.025 / 0.028 / -0.013 | 0.006 / 0.011 / -0.003 | 0.029 / 0.029 / -0.006 | 0.029 / 0.029 / +0.006 |
| strip 40 | 95.51 | 0.075 / 0.581 / +0.004 | 0.083 / 0.725 / -0.029 | 0.080 / 0.087 / +0.007 | 0.088 / 0.140 / -0.024 | 0.042 / 0.044 / -0.021 | 0.014 / 0.014 / -0.008 | 0.042 / 0.045 / -0.023 | 0.011 / 0.015 / -0.010 |
| strip 41 | 97.90 | 0.028 / 0.032 / -0.003 | 0.049 / 0.105 / -0.026 | 0.026 / 0.032 / -0.003 | 0.046 / 0.104 / -0.026 | 0.061 / 0.061 / -0.031 | 0.021 / 0.021 / -0.014 | 0.057 / 0.057 / -0.029 | 0.016 / 0.016 / -0.012 |
| strip 42 | 100.29 | 0.051 / 0.078 / -0.018 | 0.068 / 0.172 / -0.030 | 0.049 / 0.074 / -0.018 | 0.065 / 0.167 / -0.029 | 0.079 / 0.080 / -0.043 | 0.027 / 0.027 / -0.020 | 0.069 / 0.071 / -0.036 | 0.018 / 0.019 / -0.015 |
| strip 43 | 102.67 | 0.120 / 0.211 / -0.019 | 0.112 / 0.260 / -0.057 | 0.121 / 0.182 / -0.023 | 0.111 / 0.227 / -0.060 | 0.092 / 0.103 / -0.051 | 0.032 / 0.032 / -0.024 | 0.078 / 0.087 / -0.041 | 0.021 / 0.021 / -0.016 |
| strip 44 | 105.06 | 0.036 / 0.323 / +0.004 | 0.074 / 0.214 / -0.038 | 0.037 / 0.297 / +0.010 | 0.066 / 0.179 / -0.031 | 0.095 / 0.115 / -0.051 | 0.036 / 0.036 / -0.023 | 0.076 / 0.084 / -0.038 | 0.019 / 0.019 / -0.013 |
| strip 45 | 107.45 | 0.162 / 0.337 / +0.009 | 0.189 / 0.259 / -0.047 | 0.046 / 0.222 / +0.006 | 0.080 / 0.140 / -0.050 | 0.097 / 0.127 / -0.050 | 0.039 / 0.039 / -0.023 | 0.072 / 0.094 / -0.034 | 0.019 / 0.019 / -0.011 |
| strip 46 | 109.84 | 0.080 / 0.212 / +0.054 | 0.071 / 0.148 / -0.044 | 0.082 / 0.212 / +0.054 | 0.071 / 0.143 / -0.044 | 0.116 / 0.156 / -0.054 | 0.050 / 0.050 / -0.027 | 0.080 / 0.122 / -0.026 | 0.023 / 0.023 / -0.008 |
| strip 47 | 112.22 | 0.290 / 0.477 / -0.027 | 0.335 / 0.434 / -0.099 | 0.207 / 0.483 / -0.033 | 0.256 / 0.434 / -0.105 | 0.136 / 0.180 / -0.119 | 0.093 / 0.107 / -0.103 | 0.140 / 0.251 / -0.098 | 0.190 / 0.268 / -0.095 |
| 0.6 R | 68.61 | 0.002 / 0.018 / -0.000 | 0.002 / 0.006 / -0.001 | 0.002 / 0.018 / -0.001 | 0.001 / 0.005 / -0.001 | 0.008 / 0.026 / +0.005 | 0.005 / 0.017 / +0.005 | 0.004 / 0.004 / +0.003 | 0.001 / 0.008 / +0.000 |
| 0.8 R | 92.81 | 0.097 / 0.119 / +0.119 | 0.076 / 0.105 / +0.105 | 0.026 / 0.026 / +0.020 | 0.014 / 0.046 / -0.007 | 0.023 / 0.027 / -0.013 | 0.006 / 0.012 / -0.003 | 0.027 / 0.027 / -0.007 | 0.025 / 0.025 / +0.005 |
| 0.95 R | 110.95 | 0.141 / 0.336 / +0.016 | 0.194 / 0.282 / -0.070 | 0.103 / 0.338 / +0.014 | 0.157 / 0.279 / -0.073 | 0.119 / 0.167 / -0.084 | 0.053 / 0.063 / -0.063 | 0.069 / 0.144 / -0.060 | 0.086 / 0.128 / -0.049 |

## Gates

```
{
 "backward_error_max": 4.092125565097237e-17,
 "conserve": {
  "N15_S30_L0": {
   "force_rel": 2.6060935220036316e-15,
   "moment_rel": 8.145077079599657e-06,
   "pass": true
  },
  "N15_S30_L1": {
   "force_rel": 1.0377585664050665e-14,
   "moment_rel": 8.14507708700095e-06,
   "pass": true
  },
  "N20_S15_L0": {
   "force_rel": 8.380415921082004e-15,
   "moment_rel": 7.046006458950359e-05,
   "pass": true
  },
  "N20_S15_L1": {
   "force_rel": 3.602303287723913e-15,
   "moment_rel": 7.046006458535546e-05,
   "pass": true
  },
  "N20_S20_L0": {
   "force_rel": 8.98779885904346e-15,
   "moment_rel": 1.981137976340254e-05,
   "pass": true
  },
  "N20_S20_L1": {
   "force_rel": 6.300647148703867e-15,
   "moment_rel": 1.9811379767030788e-05,
   "pass": true
  },
  "N20_S25_L0": {
   "force_rel": 2.1424598403164927e-15,
   "moment_rel": 2.436519531407845e-05,
   "pass": true
  },
  "N20_S25_L1": {
   "force_rel": 5.173050578030656e-15,
   "moment_rel": 2.4365195323792095e-05,
   "pass": true
  },
  "N20_S30_L0": {
   "force_rel": 1.5643936437474264e-14,
   "moment_rel": 5.308061239641821e-05,
   "pass": true
  },
  "N20_S30_L1": {
   "force_rel": 1.1623771867458613e-14,
   "moment_rel": 5.3080612419942565e-05,
   "pass": true
  },
  "N30_S30_L0": {
   "force_rel": 0.0,
   "moment_rel": 0.0,
   "pass": true
  },
  "N30_S30_L1": {
   "force_rel": 1.503175984149179e-14,
   "moment_rel": 2.2894867783131423e-15,
   "pass": true
  },
  "N40_S30_L0": {
   "force_rel": 2.567718167222323e-15,
   "moment_rel": 3.80281573749626e-05,
   "pass": true
  },
  "N40_S30_L1": {
   "force_rel": 1.9213885432061953e-14,
   "moment_rel": 3.802815738030677e-05,
   "pass": true
  }
 },
 "own_reads_vs_production": {
  "N15_S30_L0_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N15_S30_L0_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N15_S30_L1_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N15_S30_L1_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S15_L0_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S15_L0_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S15_L1_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S15_L1_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S20_L0_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S20_L0_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S20_L1_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S20_L1_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S25_L0_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S25_L0_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S25_L1_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S25_L1_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S30_L0_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S30_L0_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S30_L1_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N20_S30_L1_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N30_S30_L0_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N30_S30_L0_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N30_S30_L1_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N30_S30_L1_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N40_S30_L0_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N40_S30_L0_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N40_S30_L1_K": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  },
  "N40_S30_L1_Keff": {
   "ring": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   },
   "box_skin": {
    "max_abs_deg": 0.0,
    "same_nan": true,
    "pass": true
   }
  }
 },
 "t124_after": {
  "N20_S20": {
   "ring_strips_deg": 2.2213342276700132e-12,
   "tips_m": 7.283063041541027e-14,
   "profiles_deg": 1.169730978745065e-12,
   "pass": true
  },
  "N30_S30": {
   "ring_strips_deg": 2.4784618801731995e-12,
   "tips_m": 3.552713678800501e-14,
   "profiles_deg": 1.4068746168049984e-12,
   "pass": true
  }
 },
 "control": {
  "N20_S20": {
   "K: ring strips vs T119": {
    "max_abs_deg": 7.167599846980011e-13,
    "same_nan": true,
    "pass": true
   },
   "K: box strips vs T119": {
    "max_abs_deg": 8.255618411112664e-13,
    "same_nan": true,
    "pass": true
   },
   "K: own ring read vs T119": {
    "max_abs_deg": 7.167599846980011e-13,
    "same_nan": true,
    "pass": true
   },
   "Keff: ring strips vs T119": {
    "max_abs_deg": 1.311395436687235e-12,
    "same_nan": true,
    "pass": true
   },
   "Keff: box strips vs T119": {
    "max_abs_deg": 1.311395436687235e-12,
    "same_nan": true,
    "pass": true
   },
   "Keff: own ring read vs T119": {
    "max_abs_deg": 1.311395436687235e-12,
    "same_nan": true,
    "pass": true
   },
   "72 heights, all reads and loads, vs T123's fields [deg]": 1.91580085129317e-12,
   "pass": true,
   "mesher": "ee3b527a34a8",
   "aeroelast": "/scratch/leahk/eduardo.donestevez/tmp/t125/prefix/src/aeroelast/__init__.py"
  },
  "N30_S30": {
   "K: ring strips vs T119": {
    "max_abs_deg": 1.4073187060148484e-12,
    "same_nan": true,
    "pass": true
   },
   "K: box strips vs T119": {
    "max_abs_deg": 1.4073187060148484e-12,
    "same_nan": true,
    "pass": true
   },
   "K: own ring read vs T119": {
    "max_abs_deg": 1.4073187060148484e-12,
    "same_nan": true,
    "pass": true
   },
   "Keff: ring strips vs T119": {
    "max_abs_deg": 1.5090151350705128e-12,
    "same_nan": true,
    "pass": true
   },
   "Keff: box strips vs T119": {
    "max_abs_deg": 2.2222224060897133e-12,
    "same_nan": true,
    "pass": true
   },
   "Keff: own ring read vs T119": {
    "max_abs_deg": 1.5090151350705128e-12,
    "same_nan": true,
    "pass": true
   },
   "72 heights, all reads and loads, vs T123's fields [deg]": 1.6906476218991884e-12,
   "pass": true,
   "mesher": "ee3b527a34a8",
   "aeroelast": "/scratch/leahk/eduardo.donestevez/tmp/t125/prefix/src/aeroelast/__init__.py"
  }
 },
 "stored_t123_reads": {
  "R0": 0.0,
  "R1": 0.0,
  "RB (up to its reference value)": 4.440892098500626e-16,
  "pass": true
 },
 "backward_error_pass": true,
 "pass": true,
 "split_sum_max_deg": 2.1405099914773018e-13
}
```
