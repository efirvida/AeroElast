Effect of the swap on D (CCBlade integral; pp of rigid; variant minus ours) and on the rotor quantities (% of ours); N20, ONE mesh:

| row | band | dD1 power | dD2 torque | dD3 thrust | dP % | dQ % | dT % |
|---|---|---|---|---|---|---|---|
| F1 | whole span | +0.0559 | +0.0559 | +0.0292 | +0.060 | +0.060 | +0.033 |
| E1 | whole span | -0.0011 | -0.0011 | -0.0001 | -0.001 | -0.001 | -0.000 |
| W1 | 0.5 - 0.7 R | -0.2059 | -0.2059 | -0.8365 | -0.221 | -0.221 | -0.945 |
| W2 | 0.7 - 0.875 R | -0.3138 | -0.3138 | -0.8811 | -0.336 | -0.336 | -0.996 |
| W3 | 0.875 R - tip | +0.2322 | +0.2322 | +0.2456 | +0.249 | +0.249 | +0.278 |
| inboard | root - 0.5 R | -0.0119 | -0.0119 | -0.0802 | -0.013 | -0.013 | -0.091 |
| whole twist | all strips | -0.2999 | -0.2999 | -1.5530 | -0.321 | -0.321 | -1.755 |
| sum of the four bands | four bands, added | -0.2994 | -0.2994 | -1.5522 | -0.321 | -0.321 | -1.754 |

Share of the gap ours (T71 stored) minus OpenFAST (flex_bem_lc / rigid_bem_lc) that the swap closes (positive = toward OpenFAST; n/r = gap <= 0.2 pp, S5 L185 (1)):

| row | share D1 | share D2 | share D3 (thrust, the +1.934 pp part) |
|---|---|---|---|
| F1 | n/r | n/r | -0.015 |
| E1 | n/r | n/r | +0.000 |
| W1 | n/r | n/r | +0.430 |
| W2 | n/r | n/r | +0.453 |
| W3 | n/r | n/r | -0.126 |
| inboard | n/r | n/r | +0.041 |
| whole twist | n/r | n/r | +0.799 |
| sum of the four bands | n/r | n/r | +0.799 |

## Reading (README 6, applied literally)

{
 "x1_w1_plus_w2_D3": -1.7176396429536833,
 "x2_flap_D3": 0.029200367770465974,
 "P1_band": [
  -1.5,
  -1.0
 ],
 "P2_band": [
  -0.3,
  -0.2
 ],
 "P1_in_band": false,
 "P2_in_band": false,
 "class": "not decided",
 "gates_that_guard_the_reading_pass": false,
 "sum_flap_edge_whole_twist": {
  "D1": -0.24513454000251045,
  "D2": -0.2451345400025442,
  "D3": -1.5239200012359007
 },
 "ours_minus_openfast": {
  "D1": -0.06914984542242308,
  "D2": -0.06914991626834066,
  "D3": 1.9431222334031393
 },
 "of_D": {
  "D1": -6.777962390920278,
  "D2": -6.777963938799925,
  "D3": -13.485785620349745
 },
 "stored_ours_D": {
  "D1": -6.847112236342701,
  "D2": -6.847113855068265,
  "D3": -11.542663386946606
 },
 "share_of_thrust_part_flap_edge_twist": {
  "D3": 0.7842635810753616
 },
 "additivity": {
  "residual": {
   "D1": 0.0005078556157300795,
   "D2": 0.0005078556157185332,
   "D3": 0.000824459293225388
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
 "G-R split arithmetic (-13.477 / -7.058, +1.934 / +0.211)": false,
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
   "power": 0.001481995781352996,
   "torque": 0.0014820131841901674,
   "thrust": 0.0004890730918991615
  },
  "limit_rel": 0.002,
  "D_pp": {
   "D1": 0.13805218668658803,
   "D2": 0.1380538054121523,
   "D3": 0.043262103118513195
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
