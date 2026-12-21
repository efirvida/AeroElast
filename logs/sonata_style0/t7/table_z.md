| row | part | style 2 (stored) | style 0 | change | class (0.2 pp) |
|---|---|---|---|---|---|
| Z5 thrust | OpenFAST D | -13.4772 | -13.4858 | -0.0086 | - |
| Z5 thrust | A = ours - OpenFAST | +1.9345 | +1.9431 | +0.0086 | unchanged |
| Z5 thrust | B = OpenFAST - Zhou | -0.4337 | -0.4423 | -0.0086 | unchanged |
| Z6 power | OpenFAST D | -7.0580 | -6.7780 | +0.2801 | - |
| Z6 power | A = ours - OpenFAST | +0.2109 | -0.0691 | -0.2801 | crosses the resolution |
| Z6 power | B = OpenFAST - Zhou | +1.3218 | +1.6019 | +0.2801 | moved |

Rigid twin (style 0 `rigid_bem_lc` against the stored one): thrust_MN 2.538119 vs 2.538137 (-0.00070 %), power_MW 16.416738 vs 16.416756 (-0.00011 %), torque_MNm 20.736548 vs 20.736570 (-0.00011 %)
Thrust / power D with the STORED rigid twin instead: -13.4864 / -6.7781 pp (with the style-0 twin -13.4858 / -6.7780)

OpenFAST tips and rotor (last whole revolution): thrust_MN: +2.19607 -> +2.19583; power_MW: +15.25805 -> +15.30402; tip_flap_m: +14.49523 -> +13.67556; tip_edge_m: -1.50996 -> -1.43084; tip_twist_deg: -3.70396 -> -3.83065
Drift of the last revolution (style 0, %% per rev, thrust / power): -0.00176 / -0.00146
