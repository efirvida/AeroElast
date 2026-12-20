Effect of the swap on D (CCBlade integral; pp of rigid; variant minus ours) and on the rotor quantities (% of ours); N20, ONE mesh:

| row | band | dD1 power | dD2 torque | dD3 thrust | dP % | dQ % | dT % |
|---|---|---|---|---|---|---|---|
| F1 | whole span | -0.5545 | -0.5545 | -0.3731 | -0.594 | -0.594 | -0.422 |
| E1 | whole span | -0.0941 | -0.0941 | -0.0340 | -0.101 | -0.101 | -0.038 |
| W1 | 0.5 - 0.7 R | -0.1893 | -0.1893 | -0.7875 | -0.203 | -0.203 | -0.890 |
| W2 | 0.7 - 0.875 R | -0.2181 | -0.2181 | -0.6792 | -0.234 | -0.234 | -0.767 |
| W3 | 0.875 R - tip | +0.3609 | +0.3609 | +0.4380 | +0.387 | +0.387 | +0.495 |
| inboard | root - 0.5 R | -0.0129 | -0.0129 | -0.0860 | -0.014 | -0.014 | -0.097 |
| whole twist | all strips | -0.0599 | -0.0599 | -1.1156 | -0.064 | -0.064 | -1.261 |
| sum of the four bands | four bands, added | -0.0594 | -0.0594 | -1.1148 | -0.064 | -0.064 | -1.260 |

Share of the gap ours (T71 stored) minus OpenFAST (flex_bem_lc / rigid_bem_lc) that the swap closes (positive = toward OpenFAST; n/r = gap <= 0.2 pp, S5 L185 (1)):

| row | share D1 | share D2 | share D3 (thrust, the +1.934 pp part) |
|---|---|---|---|
| F1 | +2.629 | +2.629 | +0.193 |
| E1 | +0.446 | +0.446 | +0.018 |
| W1 | +0.897 | +0.897 | +0.407 |
| W2 | +1.034 | +1.034 | +0.351 |
| W3 | -1.711 | -1.711 | -0.226 |
| inboard | +0.061 | +0.061 | +0.044 |
| whole twist | +0.284 | +0.284 | +0.577 |
| sum of the four bands | +0.282 | +0.282 | +0.576 |

## Reading (README 6, applied literally)

{
 "x1_w1_plus_w2_D3": -1.4667754564417912,
 "x2_flap_D3": -0.3731245899995628,
 "P1_band": [
  -1.5,
  -1.0
 ],
 "P2_band": [
  -0.3,
  -0.2
 ],
 "P1_in_band": true,
 "P2_in_band": false,
 "class": "partly",
 "gates_that_guard_the_reading_pass": true,
 "sum_flap_edge_whole_twist": {
  "D1": -0.7084617283661059,
  "D2": -0.7084617283661059,
  "D3": -1.5227561977628756
 },
 "ours_minus_openfast": {
  "D1": 0.2109305337978924,
  "D2": 0.2109271910943793,
  "D3": 1.9344888027122078
 },
 "of_D": {
  "D1": -7.0580427701405934,
  "D2": -7.058041046162645,
  "D3": -13.477152189658813
 },
 "stored_ours_D": {
  "D1": -6.847112236342701,
  "D2": -6.847113855068265,
  "D3": -11.542663386946606
 },
 "share_of_thrust_part_flap_edge_twist": {
  "D3": 0.7871620635011837
 },
 "additivity": {
  "residual": {
   "D1": 0.000473616995598114,
   "D2": 0.0004736169956212066,
   "D3": 0.000817944956459371
  },
  "limit_pp": 0.05,
  "pass": true
 },
 "rigid_spread_rel": {
  "power": 0.0,
  "torque": 0.0,
  "thrust": 0.0
 },
 "v0_spread_rel": {
  "power": 0.0,
  "torque": 0.0,
  "thrust": 0.0
 }
}

## Gates

{
 "G-C stored flexible read (csv vs zhou.json, 1e-9)": true,
 "G-C no-swap closure": true,
 "G-T rigid twin against the stored twin of the T71 job": true,
 "G-R OpenFAST profiles read back": true,
 "G-R split arithmetic (-13.477 / -7.058, +1.934 / +0.211)": true,
 "G-W twist twist_whole": true,
 "G-W twist twist_inboard": true,
 "G-W twist twist_W1": true,
 "G-W twist twist_W2": true,
 "G-W twist twist_W3": true,
 "G-A additivity (information for the reading, README 5)": true
}

## Gate records

{
 "G-C stored flexible read (csv vs zhou.json, 1e-9)": {
  "diff": {
   "thrust": 0.0,
   "power": 0.0
  },
  "pass": true
 },
 "G-C no-swap closure": {
  "values_rel": {
   "power": 0.001481995781352774,
   "torque": 0.0014820131841897233,
   "thrust": 0.0004890730918982733
  },
  "limit_rel": 0.002,
  "D_pp": {
   "D1": 0.1380521866865667,
   "D2": 0.13805380541211942,
   "D3": 0.043262103118435036
  },
  "limit_pp": 0.2,
  "pass": true
 },
 "G-T rigid twin against the stored twin of the T71 job": {
  "values_rel": {
   "power": 0.0,
   "torque": 0.0,
   "thrust": 0.0
  },
  "limit_rel": 0.0001,
  "pass": true
 }
}
