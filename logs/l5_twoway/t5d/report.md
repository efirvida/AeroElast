# L5 two-way T5d: verdict per red quantity (common definition, N20)

## Reported vs common definition

| quantity | OpenFAST reported | ours reported | gap reported | OpenFAST common | ours common | gap common | definition shift of ours |
|---|---|---|---|---|---|---|---|
| tip flap [m] | +15.035 | +13.854 | +1.181 | +15.035 | +13.845 | +1.190 | -0.009 |
| tip edge [m] | -1.567 | -1.417 | -0.149 | -1.567 | -1.413 | -0.153 | +0.004 |
| twist 0.6 R [deg] | -0.909 | -0.258 | -0.651 | -0.909 | -0.295 | -0.614 | -0.037 |
| twist 0.8 R [deg] | -2.409 | -1.971 | -0.438 | -2.409 | -2.099 | -0.309 | -0.129 |
| twist 0.95 R [deg] | -3.672 | -3.939 | +0.268 | -3.672 | -4.518 | +0.846 | -0.578 |

## Telescoping split of the common gap (OpenFAST - ours); a step = value before - value after along the chain

| quantity | gap | ref_closure | load | nonlinearity | structure | cone (T5 straight) | ours_closure |
|---|---|---|---|---|---|---|---|
| tip flap [m] | +1.190 | +0.308 (+26 %) | -0.781 (-66 %) | -0.202 (-17 %) | +1.180 (+99 %) | +0.705 (+59 %) | -0.019 (-2 %) |
| tip edge [m] | -0.153 | -0.047 (+31 %) | +0.062 (-41 %) | -0.052 (+34 %) | -0.069 (+45 %) | -0.044 (+29 %) | -0.003 (+2 %) |
| twist 0.6 R [deg] | -0.614 | +0.000 (-0 %) | -0.018 (+3 %) | -0.263 (+43 %) | -0.239 (+39 %) | -0.118 (+19 %) | +0.024 (-4 %) |
| twist 0.8 R [deg] | -0.309 | +0.026 (-8 %) | -0.010 (+3 %) | -0.455 (+147 %) | +0.317 (-103 %) | -0.288 (+93 %) | +0.101 (-33 %) |
| twist 0.95 R [deg] | +0.846 | +0.122 (+14 %) | +0.022 (+3 %) | -0.538 (-64 %) | +1.683 (+199 %) | -0.867 (-103 %) | +0.425 (+50 %) |

## Chain values

| quantity | OpenFAST | BD nl AD loads (coned) | BD nl our loads (coned) | BD lin our loads (coned) | shell our loads coned | shell our loads straight | ours coupled |
|---|---|---|---|---|---|---|---|
| tip flap [m] | +15.035 | +14.727 | +15.508 | +15.711 | +14.531 | +13.826 | +13.845 |
| tip edge [m] | -1.567 | -1.519 | -1.581 | -1.529 | -1.460 | -1.416 | -1.413 |
| twist 0.6 R [deg] | -0.909 | -0.909 | -0.891 | -0.628 | -0.389 | -0.271 | -0.295 |
| twist 0.8 R [deg] | -2.409 | -2.435 | -2.424 | -1.969 | -2.286 | -1.998 | -2.099 |
| twist 0.95 R [deg] | -3.672 | -3.794 | -3.815 | -3.277 | -4.960 | -4.093 | -4.518 |

## Cross-checks

| quantity | load on BD (AD - ours, coned) | load on shell (AD - ours, coned) | cone effect shell | cone effect BD nl | structure BD lin - shell, straight |
|---|---|---|---|---|---|
| tip flap [m] | -0.781 | -0.766 | +0.705 | +0.874 | +1.119 |
| tip edge [m] | +0.062 | +0.058 | -0.044 | -0.074 | -0.051 |
| twist 0.6 R [deg] | -0.018 | -0.050 | -0.118 | -0.151 | -0.190 |
| twist 0.8 R [deg] | -0.010 | -0.078 | -0.288 | -0.248 | +0.294 |
| twist 0.95 R [deg] | +0.022 | -0.105 | -0.867 | -0.304 | +1.131 |

## Flexible-minus-rigid delta (our BEM on both fields)

torque split (pp): {"total_gap_ours_minus_of": 0.706, "field_share(BEM our field - BEM OF field)": 0.804, "aero_model_share(BEM OF field - AeroDyn)": -0.06, "static_closure(ours two-way - BEM our field)": -0.038}
thrust split (pp): {"total_gap_ours_minus_of": 2.904, "field_share(BEM our field - BEM OF field)": 2.32, "aero_model_share(BEM OF field - AeroDyn)": 0.606, "static_closure(ours two-way - BEM our field)": -0.023}
channel swaps our -> OpenFAST (pp thrust / torque): twist -2.13 / -0.52; radius -0.24 / -0.26; flap +0.05 / -0.02
torque delta chain ours -> OpenFAST (pp, share of the +0.744 pp): structure +0.136 (+18 %); cone +0.977 (+131 %); load -0.235 (-32 %); reference closure -0.074 (-10 %); aero model -0.060 (-8 %)
thrust delta chain ours -> OpenFAST (pp, share of the +2.926 pp): structure +1.129 (+39 %); cone +1.508 (+52 %); load -0.133 (-5 %); reference closure -0.184 (-6 %); aero model +0.606 (+21 %)

Applied root flap moment [MN m] (BD frame): {"ours_up0": 55.331, "ours_up4": 55.375, "ad_up0": 52.957, "ad_up4": 52.998}
