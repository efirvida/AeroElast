# L5 T82: the DT -> 0 order check on the stored OpenFAST runs behind q0 (SONATA BeamDyn, flexible; DT 0.01 / 0.005 / 0.0025 / 0.00125; `dt_refs5.json`)

| row | v(0.01) | v(0.005) | v(0.0025) | v(0.00125) | order prev | order last | q0 recomputed | q0 stored | reproduces | q0 prev | first order | q0 - v(0.00125) | spread | spread [%] | line |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| F1 (tip_flap_m/flex) | +15.035148 | +15.016937 | +15.007821 | +15.003392 | 0.998 | 1.041 | +14.999205 | +14.999205 | True | +14.998685 | +14.998962 | -0.004187 | 0.000521 | 0.0035 | within (0.5 % of the value) |
| E1 (tip_edge_m/flex) | -1.566521 | -1.563323 | -1.561720 | -1.560945 | 0.996 | 1.048 | -1.560219 | -1.560219 | True | -1.560107 | -1.560169 | +0.000726 | 0.000112 | 0.0072 | within (0.5 % of the value) |
| W1 (twist_0.6/flex) | -0.908572 | -0.908338 | -0.908216 | -0.908155 | 0.945 | 0.990 | -0.908093 | -0.908093 | True | -0.908084 | -0.908093 | +0.000062 | 0.000008 | 0.0009 | within (0.05 deg (read as for W3; W1 / W2 have no pre-set line)) |
| W2 (twist_0.8/flex) | -2.408508 | -2.407834 | -2.407486 | -2.407313 | 0.951 | 1.010 | -2.407142 | -2.407142 | True | -2.407113 | -2.407140 | +0.000171 | 0.000030 | 0.0012 | within (0.05 deg (read as for W3; W1 / W2 have no pre-set line)) |
| W3 (twist_0.95/flex) | -3.671585 | -3.671112 | -3.670868 | -3.670741 | 0.950 | 0.949 | -3.670605 | -3.670605 | True | -3.670606 | -3.670615 | +0.000136 | 0.000009 | 0.0003 | within (0.05 deg (read as for W3; W1 / W2 have no pre-set line)) |
