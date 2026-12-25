# L5 T125 RESULT (2026-12-25): the static mesh convergence of the twist on the corrected mesher

Static, linear, clamped root, T119's common load, corrected mesher (f7f18809, `gmsh_skin.py` 319844a8...). Rule fixed before any number: `README.md` (248fa1ae..., 00:04:12), not blind. Worker result, not independently verified. Items marked POST HOC were not in the plan.

* **Meshes** `N<chord>_S<span>`: element sizes c / N by c / S. Four finest = N20_S25, N20_S30, N30_S30, N40_S30.
* **Operators:** K = aero load only; K_eff = K + K_G + K_SP with aero + centrifugal load.
* **Loads:** L0 = production, per node; L1 = same strip force and moment per unit skin area.
* **Reads:** R0 = production ring; R1 = flat section cut; RB = rotation of the box (wall between the webs) on that cut; RS = production's `box_skin`. RB and RS are other quantities than the section twist R0 / R1.
* Twist = increment from eta 0.25, in deg. "As built" = T123's fields from the pre-fix mesher, read with the same functions.

## 1. Conclusion

1. **The section twist is mesh-converged to 0.05 deg up to z 93.5 m (0.8 R is z 92.8 m), with the flat cut only.** With the production load this holds for all seven meshes and both operators.
2. **The production ring read does not converge at 0.8 R** with either load (0.08 - 0.10 deg between the four finest meshes). The mesher fix did not change that.
3. **Nothing converges at 0.95 R**, with any read or load, when both operators are required.
4. **The box rotation with the per-area load converges much further: to z 109.5 m** (K_eff) and 112.0 m (K), all seven meshes.
5. **The fix moved values more than ranges.** At 0.8 R the flat cut moved by 0.12 - 0.17 deg, but its converged range under K_eff grew by only 0.5 - 1 m.
6. **What remains is the bending of the thin suction-side trailing panel**, first where its foam core runs out (z 94 - 96 m), then over the coreless skin out to the web end (z 112.2 m).

## 2. Unbroken converged range from z 85 m

Last passing height [m] on the 0.5 m grid before the first failure; as built -> corrected.

| read + load | operator | 0.05 deg, four finest | 0.05 deg, seven meshes | strict, four finest | strict, seven | worst height, four finest [deg] | worst, seven [deg] |
|---|---|---|---|---|---|---|---|
| R0 + L0 (production) | K | 91.5 -> 92.5 | 88.5 -> 88.5 | none | none | 0.235 (z 95.0) | 0.443 (z 95.5) |
| | K_eff | 92.5 -> 92.5 | 88.5 -> 88.5 | none | none | 0.515 (z 112.0) | 0.659 (z 111.5) |
| R0 + L1 | K | 90.5 -> 90.5 | 88.5 -> 88.5 | 90 -> 90 | none | 0.309 (z 95.0) | 0.581 (z 95.5) |
| | K_eff | 90.5 -> 90.5 | 88.5 -> 88.5 | 90 -> 90 | none | 0.560 (z 112.0) | 0.725 (z 95.5) |
| **R1 + L0** | K | 91.5 -> **93.5** | 91.5 -> **93.5** | none | none | 0.088 (z 113.0) | 0.152 (z 111.0) |
| | K_eff | 93.5 -> **94.5** | 93 -> **93.5** | none | none | 0.245 (z 112.0) | 0.591 (z 112.0) |
| **R1 + L1** | K | 94.5 -> **98.5** | 93 -> **93.5** | 91 -> 91 | 86 -> 86 | 0.076 (z 113.0) | 0.126 (z 104.0) |
| | K_eff | 93.5 -> **94** | 92 -> **92.5** | 90.5 -> 90.5 | 86 -> 86 | 0.272 (z 112.0) | 0.487 (z 112.0) |
| RB + L0 | K | 96 -> 96 | 96 -> 95.5 | 89.5 -> 89.5 | none | 0.149 (z 112.2) | 0.163 (z 112.2) |
| | K_eff | 96 -> 96.5 | 96 -> 96 | 91 -> 90 | none | 0.136 (z 112.2) | 0.180 (z 112.2) |
| **RB + L1** | K | 112 -> **112** | 112 -> **112** | 101.5 -> 103.5 | none | 0.070 (z 112.2) | 0.075 (z 112.2) |
| | K_eff | 109 -> **109.5** | 109 -> **109.5** | 96.5 -> 98.5 | none | 0.093 (z 112.2) | 0.107 (z 112.2) |
| RS + L0 | K | 91.5 -> 91.5 | 88.5 -> 88 | 89 -> 88.5 | none | 1.894 (z 113.0) | 1.953 (z 113.0) |
| | K_eff | 91.5 -> 91.5 | 88 -> 88 | 89 -> 89 | none | 1.942 (z 113.0) | 1.942 (z 113.0) |
| RS + L1 | K | 91.5 -> 111.5 | 88.5 -> 88.5 | 91.5 -> 91.5 | 86.5 -> 86.5 | 1.927 (z 113.0) | 2.051 (z 113.0) |
| | K_eff | 91.5 -> 91.5 | 88.5 -> 88 | 91.5 -> 91.5 | 86.5 -> 86.5 | 1.938 (z 113.0) | 1.938 (z 113.0) |

* Strict = max(1 %, 0.01 deg), the criterion of record. "none" = already fails at z 85 m.
* **Profile verdict (worst of the 72 heights): NOT CONVERGED for R0, R1 and RS; NOT EVALUABLE for RB** (no webs at z 112.5 and 113.0 m; it also fails at the web end). Both bands, every load and operator.
* Including the 12 strip heights shortens no range.
* R1 + L1 passes again outside its unbroken range at some heights (K_eff: z 97.0 and 97.5 m). Not counted, as pre-set.
* **Unfavourable for L1:** under K_eff the flat cut passes fewer heights with L1 than with L0 (28 against 41 of 72), and its step N30 -> N40 is negative at 71 - 72 of 72 heights: a steady drift that has not ended.
* **RS is broken by its own fallback.** Where a section has no box it returns the ring: z 87.5 - 89.5 m on N20_S15 / N20_S20, 92.5 m on N20_S30, 92.0 m on N30_S30, 113.0 m on N20_S25. POST HOC: with those heights set aside, RS + L1 runs to z 110.5 m for the seven meshes under both operators.
* POST HOC, inboard: from z 30 to 84.5 m the flat cut and the box stay within 0.05 deg at every height, all seven meshes, both loads and operators (largest 0.039 deg). The ring was not extended.

## 3. Which numbers can be reported with a mesh uncertainty

Pre-set rule: the radius passes and lies in the unbroken range under both operators. Engineering band only; no 0.8 R section-twist number lies inside a strict range.

| radius | read + load | K: N40_S30 value, spread of four / seven | K_eff: value, spread of four / seven | covered by |
|---|---|---|---|---|
| 0.8 R | R1 + L0 | -1.833, 0.034 / 0.035 | -1.829, 0.026 / 0.026 | seven meshes |
| 0.8 R | R1 + L1 | -1.847, 0.012 / 0.028 | -1.845, 0.014 / 0.046 | four finest only: under K_eff the seven-mesh range ends at z 92.5 m, 0.3 m short |
| 0.8 R | RB + L0 (box) | -1.716, 0.026 / 0.029 | -1.653, 0.023 / 0.027 | seven meshes |
| 0.8 R | RB + L1 (box) | -1.718, 0.006 / 0.013 | -1.656, 0.006 / 0.012 | seven meshes; strict band: four finest |
| 0.8 R | R0, either load | fails | fails | - |
| 0.8 R | RS, either load | passes at the radius (0.023 - 0.029) but outside its range | same | not reportable by the rule |
| 0.95 R | every read and load | not converged | not converged | - |

* **0.6 R** (z 68.6 m) passes 0.05 deg for every read, load and operator (seven-mesh spread at most 0.027). The pre-set range starts at z 85 m, so its range condition cannot be applied there; this was an oversight of the pre-set. The POST HOC inboard profile supports the flat cut and the box.
* **0.95 R near misses:** R1 + L0 under K passes for the four finest (0.050) but fails under K_eff (0.103). RB + L1 misses by 0.001 (K) and 0.003 deg (K_eff). POST HOC, on a cut at z 110.95 m itself instead of between strips: RB + L1 0.040 (K, passes) and 0.056 (K_eff, fails).
* **These uncertainties are for the meshes tested, not error bounds.** No read, load, operator and radius is CONVERGED in both of T119's families. At 0.8 R with R1 + L1 the chordwise steps do not shrink (last -0.008 deg), so no remaining error can be estimated. Nothing finer than c / 30 along the span passes the quality gate.
* **Not covered:** the assumption on the trailing-edge skin. Rule X instead of U moves 0.8 R by 0.08 deg (T124 verifier, N20_S20, L0, K_eff), more than any mesh spread above.

## 4. N30_S30 - N20_S20 (the coupled-run sizings), as built -> corrected [deg]

| read + load | operator | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|---|
| R0 + L0 | K | -0.000 -> -0.000 | +0.134 -> +0.126 | +0.054 -> +0.051 |
| R0 + L0 | Keff | -0.001 -> -0.000 | +0.122 -> +0.119 | +0.017 -> +0.016 |
| R0 + L1 | K | -0.001 -> -0.001 | +0.105 -> +0.106 | -0.016 -> -0.016 |
| R0 + L1 | Keff | -0.001 -> -0.001 | +0.102 -> +0.105 | -0.070 -> -0.070 |
| R1 + L0 | K | -0.001 -> -0.001 | +0.040 -> +0.029 | +0.053 -> +0.051 |
| R1 + L0 | Keff | -0.001 -> -0.001 | +0.025 -> +0.020 | +0.015 -> +0.014 |
| R1 + L1 | K | -0.001 -> -0.001 | -0.002 -> -0.004 | -0.017 -> -0.017 |
| R1 + L1 | Keff | -0.001 -> -0.001 | -0.008 -> -0.007 | -0.073 -> -0.073 |
| RB + L0 | K | +0.005 -> +0.005 | -0.013 -> -0.013 | -0.067 -> -0.070 |
| RB + L0 | Keff | +0.005 -> +0.005 | -0.012 -> -0.013 | -0.084 -> -0.084 |
| RB + L1 | K | +0.005 -> +0.005 | -0.002 -> -0.002 | -0.040 -> -0.040 |
| RB + L1 | Keff | +0.005 -> +0.005 | -0.003 -> -0.003 | -0.063 -> -0.063 |
| RS + L0 | K | +0.004 -> +0.004 | -0.007 -> -0.008 | -0.043 -> -0.045 |
| RS + L0 | Keff | +0.003 -> +0.003 | -0.005 -> -0.007 | -0.059 -> -0.060 |
| RS + L1 | K | +0.000 -> +0.000 | +0.005 -> +0.005 | -0.027 -> -0.028 |
| RS + L1 | Keff | -0.000 -> +0.000 | +0.006 -> +0.005 | -0.049 -> -0.049 |

At fixed loads the fix leaves this difference almost unchanged. The ring's 0.8 R difference of 0.12 - 0.13 deg with the production load is still there; the flat cut reduces it to 0.02 - 0.03 deg.

## 5. What stands in the way

The flat-cut twist splits exactly into box rotation plus what each wall adds by moving relative to the box. **Suction trailing panel**, L1, K_eff:

| place | panel on N40_S30: width, median thickness, thickest foam | deflection relative to the box, N40_S30 | spread of the section, four finest | from this panel | from the box |
|---|---|---|---|---|---|
| z 94.0 m (last pass) | 1.56 m, 8.3 mm, 3.5 mm | 157 mm | 0.036 | 0.030 | 0.012 |
| z 94.5 m (first failure) | 1.53 m, 7.2 mm, 2.3 mm | 195 mm | 0.055 | 0.052 | 0.013 |
| z 95.5 m (foam ends) | 1.50 m, 4.8 mm, none | 264 mm | 0.092 | 0.093 | 0.016 |
| z 102.0 m | 1.28 m, 3.4 mm, none | 448 mm | 0.122 | 0.118 | 0.033 |
| 0.95 R (z 110.95 m) | 0.96 m, 3.0 mm, none | 311 mm | 0.169 | 0.173 | 0.058 |
| z 112.0 m (web end) | 0.91 m, 3.0 mm, none | 432 mm | 0.272 | 0.302 | 0.055 |

* With L1 this panel is the largest part at 96 of the 112 heights and operators tabulated. **With L0 the box itself also spreads**, to 0.13 deg near z 111 m: a load given per node depends on the mesh.
* Deflections of 0.2 - 0.45 m of a 3 - 5 mm skin are linear results. T123 found these skins buckling at a few per cent of the load, so a finer mesh would not make them physical. That analysis was made before the fix and not repeated; outboard of eta 0.816 the fix changes no laminate.
* Beyond z 112.2 m there are no webs, so no box and no split.

### Modes and inertia (K_eff x = mu K x, 24 lowest pairs)

| | N20_S20 | N30_S30 | N40_S30 |
|---|---|---|---|
| panel mode at z 95.3 m, as built | 0.348 | 0.325 | 0.305 |
| same, corrected (z 94 - 96 m) | **gone** (none below 0.573) | **gone** (none below 0.529) | **gone** (none below 0.481) |
| lowest mode of all: web end, z 112.2 m | -0.250 | -0.961 | -3.387 |
| softest skin mode: just beyond the web end, z 112.9 - 113.1 m | 0.242 | 0.202 | 0.173 |
| softest mode inboard of the web end: trailing panel, z 102.6 m | 0.406 | 0.366 | 0.341 |
| next trailing-panel mode near the old one, z 97.7 - 97.8 m | 0.489 | 0.452 | 0.427 |

* None of these is mesh-converged: from N30 to N40 the skin modes drop by a further 6 - 14 %.
* **K_eff is indefinite on six of the seven meshes** (negative eigenvalues by factorisation: 0 on N15_S30, 2 on N40_S30, 1 on the others). They sit in the webs, which taper to zero thickness at their end, and come with rotations of up to 57 rad there. T123 found that the 1 mm web floor of the production run meshes removes them and changes the twist by at most 0.014 deg (before the fix; the webs are unchanged by it). K is positive definite on all seven.
* Tip flap and tip edge change by at most 0.10 % in the last step of either family (band 1 %); the fix moved them by less than 0.05 %.

## 6. Values per mesh: corrected (as built) [deg]

Labels: ALL = all seven within the band, FOUR = four finest only, NO = not converged.

| read + load | op. | radius | N15_S30 | N20_S15 | N20_S20 | N20_S25 | N20_S30 | N30_S30 | N40_S30 | spread of 4 | spread of 7 | strict | 0.05 deg |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| R0 + L0 | K | 0.6 R | -0.292 (-0.292) | -0.274 (-0.274) | -0.275 (-0.275) | -0.274 (-0.274) | -0.275 (-0.275) | -0.275 (-0.275) | -0.273 (-0.274) | 0.002 (0.002) | 0.018 (0.018) | FOUR | ALL |
| R0 + L0 | K | 0.8 R | -1.859 (-1.981) | -1.836 (-1.971) | -1.906 (-2.044) | -1.855 (-1.985) | -1.884 (-2.020) | -1.780 (-1.910) | -1.832 (-1.957) | 0.104 (0.109) | 0.126 (0.134) | NO | NO |
| R0 + L0 | K | 0.95 R | -3.764 (-3.870) | -3.825 (-3.930) | -3.850 (-3.955) | -3.865 (-3.967) | -3.823 (-3.926) | -3.798 (-3.901) | -3.798 (-3.898) | 0.067 (0.069) | 0.101 (0.097) | NO | NO |
| R0 + L0 | Keff | 0.6 R | -0.289 (-0.289) | -0.272 (-0.272) | -0.272 (-0.272) | -0.272 (-0.272) | -0.273 (-0.273) | -0.273 (-0.273) | -0.271 (-0.271) | 0.002 (0.002) | 0.018 (0.018) | FOUR | ALL |
| R0 + L0 | Keff | 0.8 R | -1.822 (-1.955) | -1.818 (-1.981) | -1.889 (-2.056) | -1.832 (-1.985) | -1.867 (-2.035) | -1.770 (-1.934) | -1.829 (-1.995) | 0.097 (0.101) | 0.119 (0.122) | NO | NO |
| R0 + L0 | Keff | 0.95 R | -3.833 (-3.931) | -4.049 (-4.148) | -4.086 (-4.186) | -4.134 (-4.231) | -4.027 (-4.125) | -4.071 (-4.169) | -4.168 (-4.264) | 0.141 (0.140) | 0.336 (0.333) | NO | NO |
| R0 + L1 | K | 0.6 R | -0.283 (-0.283) | -0.278 (-0.278) | -0.278 (-0.278) | -0.277 (-0.277) | -0.278 (-0.278) | -0.279 (-0.279) | -0.279 (-0.279) | 0.002 (0.002) | 0.006 (0.006) | ALL | ALL |
| R0 + L1 | K | 0.8 R | -1.811 (-1.920) | -1.815 (-1.942) | -1.889 (-2.017) | -1.832 (-1.954) | -1.860 (-1.987) | -1.783 (-1.912) | -1.846 (-1.973) | 0.078 (0.075) | 0.106 (0.105) | NO | NO |
| R0 + L1 | K | 0.95 R | -3.753 (-3.852) | -3.800 (-3.899) | -3.807 (-3.907) | -3.819 (-3.916) | -3.779 (-3.878) | -3.823 (-3.923) | -3.842 (-3.942) | 0.063 (0.065) | 0.090 (0.091) | NO | NO |
| R0 + L1 | Keff | 0.6 R | -0.280 (-0.281) | -0.276 (-0.276) | -0.276 (-0.276) | -0.275 (-0.275) | -0.276 (-0.276) | -0.277 (-0.277) | -0.277 (-0.277) | 0.002 (0.002) | 0.006 (0.006) | ALL | ALL |
| R0 + L1 | Keff | 0.8 R | -1.787 (-1.916) | -1.809 (-1.971) | -1.885 (-2.050) | -1.821 (-1.974) | -1.856 (-2.023) | -1.780 (-1.949) | -1.844 (-2.014) | 0.076 (0.075) | 0.105 (0.134) | NO | NO |
| R0 + L1 | Keff | 0.95 R | -3.933 (-4.027) | -4.059 (-4.154) | -4.073 (-4.169) | -4.116 (-4.210) | -4.021 (-4.114) | -4.143 (-4.239) | -4.215 (-4.311) | 0.194 (0.197) | 0.282 (0.284) | NO | NO |
| R1 + L0 | K | 0.6 R | -0.291 (-0.292) | -0.275 (-0.275) | -0.274 (-0.274) | -0.275 (-0.275) | -0.275 (-0.275) | -0.275 (-0.275) | -0.273 (-0.273) | 0.002 (0.002) | 0.018 (0.018) | FOUR | ALL |
| R1 + L0 | K | 0.8 R | -1.867 (-1.997) | -1.850 (-1.980) | -1.860 (-1.997) | -1.863 (-1.999) | -1.865 (-2.002) | -1.831 (-1.957) | -1.833 (-1.958) | 0.034 (0.046) | 0.035 (0.046) | NO | ALL |
| R1 + L0 | K | 0.95 R | -3.769 (-3.875) | -3.832 (-3.936) | -3.853 (-3.959) | -3.853 (-3.955) | -3.839 (-3.942) | -3.803 (-3.906) | -3.803 (-3.903) | 0.050 (0.052) | 0.084 (0.083) | NO | FOUR |
| R1 + L0 | Keff | 0.6 R | -0.289 (-0.289) | -0.272 (-0.272) | -0.272 (-0.272) | -0.273 (-0.273) | -0.272 (-0.272) | -0.273 (-0.273) | -0.271 (-0.271) | 0.002 (0.002) | 0.018 (0.018) | FOUR | ALL |
| R1 + L0 | Keff | 0.8 R | -1.832 (-1.977) | -1.829 (-1.986) | -1.841 (-2.008) | -1.842 (-2.002) | -1.847 (-2.013) | -1.822 (-1.983) | -1.829 (-1.994) | 0.026 (0.030) | 0.026 (0.035) | NO | ALL |
| R1 + L0 | Keff | 0.95 R | -3.843 (-3.942) | -4.064 (-4.163) | -4.096 (-4.195) | -4.093 (-4.189) | -4.078 (-4.176) | -4.082 (-4.181) | -4.181 (-4.277) | 0.103 (0.102) | 0.338 (0.336) | NO | NO |
| R1 + L1 | K | 0.6 R | -0.283 (-0.283) | -0.278 (-0.278) | -0.278 (-0.278) | -0.278 (-0.278) | -0.278 (-0.278) | -0.279 (-0.279) | -0.279 (-0.279) | 0.001 (0.001) | 0.005 (0.005) | ALL | ALL |
| R1 + L1 | K | 0.8 R | -1.819 (-1.936) | -1.833 (-1.956) | -1.835 (-1.961) | -1.839 (-1.967) | -1.834 (-1.961) | -1.838 (-1.963) | -1.847 (-1.973) | 0.012 (0.012) | 0.028 (0.038) | FOUR | ALL |
| R1 + L1 | K | 0.95 R | -3.761 (-3.860) | -3.806 (-3.906) | -3.811 (-3.911) | -3.807 (-3.904) | -3.796 (-3.894) | -3.828 (-3.928) | -3.847 (-3.947) | 0.051 (0.053) | 0.087 (0.088) | NO | NO |
| R1 + L1 | Keff | 0.6 R | -0.280 (-0.280) | -0.276 (-0.276) | -0.276 (-0.276) | -0.276 (-0.276) | -0.276 (-0.276) | -0.277 (-0.277) | -0.277 (-0.277) | 0.001 (0.001) | 0.005 (0.005) | ALL | ALL |
| R1 + L1 | Keff | 0.8 R | -1.798 (-1.939) | -1.823 (-1.980) | -1.830 (-1.994) | -1.831 (-1.991) | -1.830 (-1.994) | -1.836 (-2.002) | -1.845 (-2.014) | 0.014 (0.023) | 0.046 (0.075) | FOUR | ALL |
| R1 + L1 | Keff | 0.95 R | -3.949 (-4.042) | -4.074 (-4.169) | -4.082 (-4.178) | -4.076 (-4.169) | -4.070 (-4.163) | -4.155 (-4.251) | -4.227 (-4.323) | 0.157 (0.160) | 0.279 (0.282) | NO | NO |
| RB + L0 | K | 0.6 R | -0.255 (-0.255) | -0.236 (-0.236) | -0.235 (-0.236) | -0.236 (-0.236) | -0.235 (-0.235) | -0.230 (-0.231) | -0.228 (-0.228) | 0.008 (0.008) | 0.027 (0.027) | FOUR | ALL |
| RB + L0 | K | 0.8 R | -1.705 (-1.740) | -1.693 (-1.727) | -1.687 (-1.720) | -1.691 (-1.724) | -1.689 (-1.722) | -1.700 (-1.733) | -1.716 (-1.748) | 0.026 (0.026) | 0.029 (0.028) | NO | ALL |
| RB + L0 | K | 0.95 R | -3.027 (-3.129) | -3.057 (-3.157) | -3.049 (-3.150) | -3.053 (-3.151) | -3.065 (-3.164) | -3.119 (-3.217) | -3.180 (-3.276) | 0.127 (0.124) | 0.153 (0.146) | NO | NO |
| RB + L0 | Keff | 0.6 R | -0.257 (-0.257) | -0.239 (-0.239) | -0.238 (-0.238) | -0.238 (-0.238) | -0.238 (-0.238) | -0.234 (-0.234) | -0.231 (-0.231) | 0.008 (0.007) | 0.026 (0.026) | FOUR | ALL |
| RB + L0 | Keff | 0.8 R | -1.645 (-1.678) | -1.633 (-1.666) | -1.626 (-1.659) | -1.631 (-1.663) | -1.630 (-1.662) | -1.639 (-1.671) | -1.653 (-1.685) | 0.023 (0.022) | 0.027 (0.025) | NO | ALL |
| RB + L0 | Keff | 0.95 R | -2.949 (-3.045) | -2.993 (-3.089) | -2.988 (-3.085) | -2.996 (-3.091) | -3.032 (-3.128) | -3.072 (-3.169) | -3.116 (-3.209) | 0.119 (0.119) | 0.167 (0.164) | NO | NO |
| RB + L1 | K | 0.6 R | -0.251 (-0.251) | -0.239 (-0.239) | -0.238 (-0.238) | -0.238 (-0.238) | -0.238 (-0.238) | -0.233 (-0.233) | -0.233 (-0.233) | 0.005 (0.005) | 0.018 (0.018) | FOUR | ALL |
| RB + L1 | K | 0.8 R | -1.723 (-1.755) | -1.717 (-1.749) | -1.710 (-1.742) | -1.713 (-1.745) | -1.712 (-1.744) | -1.712 (-1.744) | -1.718 (-1.750) | 0.006 (0.006) | 0.013 (0.013) | ALL | ALL |
| RB + L1 | K | 0.95 R | -3.133 (-3.228) | -3.108 (-3.203) | -3.094 (-3.190) | -3.099 (-3.193) | -3.110 (-3.204) | -3.134 (-3.230) | -3.150 (-3.246) | 0.051 (0.053) | 0.056 (0.055) | NO | NO |
| RB + L1 | Keff | 0.6 R | -0.253 (-0.253) | -0.242 (-0.242) | -0.240 (-0.240) | -0.240 (-0.240) | -0.240 (-0.240) | -0.236 (-0.236) | -0.235 (-0.235) | 0.005 (0.005) | 0.017 (0.017) | FOUR | ALL |
| RB + L1 | Keff | 0.8 R | -1.659 (-1.691) | -1.655 (-1.686) | -1.648 (-1.679) | -1.651 (-1.682) | -1.651 (-1.682) | -1.650 (-1.681) | -1.656 (-1.687) | 0.006 (0.006) | 0.012 (0.012) | ALL | ALL |
| RB + L1 | Keff | 0.95 R | -3.052 (-3.143) | -3.039 (-3.131) | -3.028 (-3.122) | -3.038 (-3.129) | -3.075 (-3.167) | -3.091 (-3.185) | -3.089 (-3.183) | 0.053 (0.057) | 0.063 (0.063) | NO | NO |
| RS + L0 | K | 0.6 R | -0.536 (-0.536) | -0.536 (-0.536) | -0.536 (-0.536) | -0.536 (-0.536) | -0.536 (-0.536) | -0.532 (-0.532) | -0.533 (-0.533) | 0.004 (0.004) | 0.004 (0.004) | ALL | ALL |
| RS + L0 | K | 0.8 R | -1.950 (-1.985) | -1.940 (-1.975) | -1.948 (-1.984) | -1.939 (-1.973) | -1.960 (-1.996) | -1.956 (-1.991) | -1.968 (-2.002) | 0.029 (0.029) | 0.029 (0.029) | NO | ALL |
| RS + L0 | K | 0.95 R | -3.333 (-3.435) | -3.368 (-3.468) | -3.355 (-3.457) | -3.482 (-3.581) | -3.374 (-3.473) | -3.401 (-3.500) | -3.454 (-3.550) | 0.108 (0.107) | 0.149 (0.146) | NO | NO |
| RS + L0 | Keff | 0.6 R | -0.518 (-0.518) | -0.518 (-0.518) | -0.518 (-0.518) | -0.518 (-0.518) | -0.519 (-0.519) | -0.515 (-0.515) | -0.516 (-0.516) | 0.004 (0.004) | 0.004 (0.004) | ALL | ALL |
| RS + L0 | Keff | 0.8 R | -1.871 (-1.905) | -1.862 (-1.896) | -1.872 (-1.909) | -1.860 (-1.894) | -1.883 (-1.920) | -1.879 (-1.914) | -1.888 (-1.921) | 0.027 (0.027) | 0.027 (0.027) | NO | ALL |
| RS + L0 | Keff | 0.95 R | -3.217 (-3.313) | -3.260 (-3.357) | -3.251 (-3.348) | -3.361 (-3.455) | -3.291 (-3.387) | -3.311 (-3.407) | -3.350 (-3.443) | 0.069 (0.068) | 0.144 (0.142) | NO | NO |
| RS + L1 | K | 0.6 R | -0.536 (-0.536) | -0.529 (-0.529) | -0.529 (-0.529) | -0.528 (-0.529) | -0.529 (-0.529) | -0.529 (-0.529) | -0.528 (-0.528) | 0.001 (0.001) | 0.009 (0.009) | ALL | ALL |
| RS + L1 | K | 0.8 R | -1.967 (-2.000) | -1.964 (-1.997) | -1.972 (-2.007) | -1.961 (-1.994) | -1.984 (-2.019) | -1.968 (-2.001) | -1.967 (-2.000) | 0.023 (0.025) | 0.023 (0.025) | NO | ALL |
| RS + L1 | K | 0.95 R | -3.420 (-3.515) | -3.407 (-3.502) | -3.389 (-3.485) | -3.533 (-3.627) | -3.407 (-3.502) | -3.417 (-3.513) | -3.428 (-3.524) | 0.126 (0.125) | 0.144 (0.142) | NO | NO |
| RS + L1 | Keff | 0.6 R | -0.518 (-0.518) | -0.511 (-0.511) | -0.511 (-0.511) | -0.511 (-0.511) | -0.512 (-0.512) | -0.511 (-0.511) | -0.510 (-0.510) | 0.001 (0.001) | 0.008 (0.008) | ALL | ALL |
| RS + L1 | Keff | 0.8 R | -1.885 (-1.918) | -1.884 (-1.917) | -1.894 (-1.930) | -1.881 (-1.913) | -1.906 (-1.942) | -1.890 (-1.924) | -1.887 (-1.920) | 0.025 (0.029) | 0.025 (0.029) | NO | ALL |
| RS + L1 | Keff | 0.95 R | -3.300 (-3.391) | -3.295 (-3.388) | -3.280 (-3.374) | -3.408 (-3.499) | -3.322 (-3.414) | -3.329 (-3.423) | -3.327 (-3.420) | 0.086 (0.085) | 0.128 (0.125) | NO | NO |

### T119's family verdicts, corrected mesher

C = CONVERGED, NM = within band but non-monotone, NC = within band but not contracting, **X** = NOT CONVERGED. Chordwise (S30) / spanwise (N20).

| read + load | operator | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|---|
| R0 + L0 | K | NM / NM | **X** / **X** | C / **X** |
| R0 + L0 | Keff | NM / NM | **X** / **X** | **X** / **X** |
| R0 + L1 | K | C / NM | **X** / **X** | **X** / **X** |
| R0 + L1 | Keff | C / NM | **X** / **X** | **X** / **X** |
| R1 + L0 | K | NM / NM | NM / C | NM / NC |
| R1 + L0 | Keff | NM / NM | NM / NC | **X** / NC |
| R1 + L1 | K | C / NM | NC / NM | **X** / NC |
| R1 + L1 | Keff | C / NM | NC / NM | **X** / NC |
| RB + L0 | K | C / NM | NC / NM | **X** / NC |
| RB + L0 | Keff | **X** / NM | NC / NM | **X** / **X** |
| RB + L1 | K | C / NM | NM / NM | **X** / NC |
| RB + L1 | Keff | C / NM | NM / NM | NM / **X** |
| RS + L0 | K | NM / NC | NM / **X** | **X** / **X** |
| RS + L0 | Keff | NM / NC | NM / **X** | **X** / **X** |
| RS + L1 | K | NC / NM | C / **X** | NC / **X** |
| RS + L1 | Keff | NC / NM | C / **X** | NM / **X** |

Labels the fix changed (6 of 96): R0 + L1 K 0.95 R chordwise C -> X; R0 + L1 K 0.95 R spanwise NM -> X; R1 + L0 K 0.8 R spanwise NC -> C; R1 + L0 K 0.95 R chordwise C -> NM; R1 + L0 Keff 0.8 R spanwise NM -> NC; R1 + L1 Keff 0.95 R spanwise C -> NC.

## 7. Gates and meshes

* **All gates pass.** Backward error at most 4.1e-17 (limit 1e-12). Load against this unit's N30_S30: force 1.9e-14 (1e-9), moment 7.0e-5 (1e-3).
* **Control:** this unit's whole chain on the pre-fix mesher, meshes generated afresh, reproduces T119's ring and `box_skin` strip reads on N20_S20 and N30_S30 to 2.2e-12 deg (1e-9), and T123's 72-height profiles to 1.9e-12. So the differences between old and new are the mesher's.
* T124's stored "after" values: 2.5e-12 deg, tips 7e-14 m (1e-8). T123's stored profiles are reproduced exactly. This and the check of the reads against the production participant (also exact) are weak: they run the same functions on the same data.
* **All seven meshes pass the quality gate** with no violation, have T119's node, element and ring counts, and contain the participant mesh as a vertex subset.
* Expectations of the pre-set: met, including z 94.0 / 98.5 m for R1 + L1 and 0.272 deg at z 112.0 m.

## 8. Process and limits

* Jobs: 11799692 (mesh scan and smoke, dev), 11799704 (N40_S30), 11799705 (N30_S30 and control), 11799706 (N40_S30 modes), 11799708 (small meshes and control, dev), 11799718 (N20_S30, modes of N20_S20 and N30_S30, dev). My pending jobs 11799707 and 11799709 were cancelled and their work moved to 11799718.
* The smoke ran only the control chain (N20_S20, pre-fix overlay); the corrected tree uses the same code but had no smoke of its own.
* Tests: 10, on synthetic data. The first run failed only because the modules did not exist; one expectation of mine was wrong and corrected before the pre-set. The drivers, gates and tables have no tests. No mutants run. The tools were not edited after the pre-set.
* Meshes and the control overlay live in `$SCRATCH/tmp/t125/`; the shared mesh cache was not touched.
* **Limits.** One load set, static, linear. Modes on three meshes only. Aero buckling, the web floor and the nonlinear solve were not repeated on the corrected mesher. No coupled run.
* Nothing here is about OpenFAST (L264). No `src/`, band, default, estimator, anchor or registry changed; nothing committed.
* Files: `tables.md` (every height), `result.json`, `profiles.npz`, `posthoc.py` / `.out` / `.json`, `solve_*.json`, `eig_*.json`, `mesh/`, `control/`, `fields/` (displacements, both loads, rings), `snapshot_1/`.
