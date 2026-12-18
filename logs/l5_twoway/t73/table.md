Effect of the swap on D (pp of rigid; variant minus ours) and on the rotor quantities (% of ours):

| row | band | dD1 nodal | dD2 nodal | dD3 nodal | dD1 CCBlade | dD2 CCBlade | dD3 CCBlade | dP nodal % | dQ nodal % | dT nodal % |
|---|---|---|---|---|---|---|---|---|---|---|
| F1 | whole span | -0.4469 | -0.4469 | -0.2382 | -0.5029 | -0.5029 | -0.3055 | -0.467 | -0.467 | -0.268 |
| E1 | whole span | -0.1183 | -0.1183 | -0.0221 | -0.0620 | -0.0620 | -0.0223 | -0.124 | -0.124 | -0.025 |
| W1 | 0.5 - 0.7 R | -0.2336 | -0.2336 | -0.8399 | -0.2411 | -0.2411 | -0.8456 | -0.244 | -0.244 | -0.945 |
| W2 | 0.7 - 0.875 R | -0.1389 | -0.1389 | -0.4934 | -0.1452 | -0.1452 | -0.4973 | -0.145 | -0.145 | -0.555 |
| W3 | 0.875 R - tip | +0.6593 | +0.6593 | +0.7661 | +0.6742 | +0.6742 | +0.7724 | +0.689 | +0.689 | +0.862 |
| inboard | root - 0.5 R | -0.0166 | -0.0166 | -0.1001 | -0.0170 | -0.0170 | -0.1005 | -0.017 | -0.017 | -0.113 |
| whole twist | all strips | +0.2702 | +0.2702 | -0.6673 | +0.2707 | +0.2707 | -0.6711 | +0.282 | +0.282 | -0.751 |
| sum of the four bands | four bands, added | +0.2703 | +0.2703 | -0.6672 | +0.2708 | +0.2708 | -0.6710 | +0.283 | +0.283 | -0.751 |

Rotor changes in CCBlade's integral (% of ours):

| row | dP CCBlade % | dQ CCBlade % | dT CCBlade % |
|---|---|---|---|
| F1 | -0.523 | -0.523 | -0.342 |
| E1 | -0.064 | -0.064 | -0.025 |
| W1 | -0.251 | -0.251 | -0.947 |
| W2 | -0.151 | -0.151 | -0.557 |
| W3 | +0.700 | +0.700 | +0.865 |
| inboard | -0.018 | -0.018 | -0.112 |
| whole twist | +0.281 | +0.281 | -0.751 |
| sum of the four bands | +0.281 | +0.281 | -0.751 |

Share of the S5 gap of D (production minus q0) the swap closes (positive = toward q0; n/r = gap <= 0.2 pp, not resolved, S5 L185 (1)):

| row | share D1 nodal | share D2 nodal | share D3 nodal | share D1 CCBlade | share D2 CCBlade | share D3 CCBlade |
|---|---|---|---|---|---|---|
| F1 | -1.193 | -1.196 | +0.235 | n/r | n/r | +0.204 |
| E1 | -0.316 | -0.317 | +0.022 | n/r | n/r | +0.015 |
| W1 | -0.624 | -0.625 | +0.830 | n/r | n/r | +0.566 |
| W2 | -0.371 | -0.372 | +0.488 | n/r | n/r | +0.333 |
| W3 | +1.761 | +1.764 | -0.757 | n/r | n/r | -0.517 |
| inboard | -0.044 | -0.044 | +0.099 | n/r | n/r | +0.067 |
| whole twist | +0.721 | +0.723 | +0.659 | n/r | n/r | +0.449 |
| sum of the four bands | +0.722 | +0.723 | +0.659 | n/r | n/r | +0.449 |

## Gaps (pp of rigid: S5 coupled run, replay V0, their difference)

{
 "nodal": {
  "D1": {
   "s5_gap": -0.37447710055066885,
   "replay_gap": -0.3955724420358022,
   "replay_minus_s5": -0.021095341485133368,
   "resolved": true
  },
  "D2": {
   "s5_gap": -0.37371978833448916,
   "replay_gap": -0.39558048498189136,
   "replay_minus_s5": -0.0218606966474022,
   "resolved": true
  },
  "D3": {
   "s5_gap": 1.012031721378591,
   "replay_gap": 1.0201814599917398,
   "replay_minus_s5": 0.008149738613148827,
   "resolved": true
  }
 },
 "ccb": {
  "D1": {
   "s5_gap": 0.1977326136025801,
   "replay_gap": 0.2008181106325888,
   "replay_minus_s5": 0.0030854970300087103,
   "resolved": false
  },
  "D2": {
   "s5_gap": 0.1977242642619257,
   "replay_gap": 0.20081006768651077,
   "replay_minus_s5": 0.0030858034245850874,
   "resolved": false
  },
  "D3": {
   "s5_gap": 1.4943760548068994,
   "replay_gap": 1.5000308445944448,
   "replay_minus_s5": 0.005654789787545411,
   "resolved": true
  }
 }
}

## Gates

{
 "G-T73a replay closure nodal": true,
 "G-T73c rigid twin nodal against T65": true,
 "G-T73a replay closure ccb": true,
 "G-T73c rigid twin ccb against T65": true,
 "G-T73b twist twist_whole": true,
 "G-T73b twist twist_inboard": true,
 "G-T73b twist twist_W1": true,
 "G-T73b twist twist_W2": true,
 "G-T73b twist twist_W3": true,
 "G-T73 additivity": {
  "nodal": {
   "residual": {
    "D1": 0.00010063684199312917,
    "D2": 0.00010063684199401735,
    "D3": 0.00011176544481550366
   },
   "limit_pp": 0.05,
   "pass": true
  },
  "ccb": {
   "residual": {
    "D1": 9.976124740740389e-05,
    "D2": 9.97612473736531e-05,
    "D3": 0.00011222952719514012
   },
   "limit_pp": 0.05,
   "pass": true
  }
 },
 "G-T73 reproduction (nodal, L178 f)": {
  "diff": {
   "flap": {
    "D1": 0.00010073906681279388,
    "D2": 0.0001007390668243402,
    "D3": -0.00016345441521847803
   },
   "edge": {
    "D1": -0.0003260982316580785,
    "D2": -0.0003260982316580785,
    "D3": -9.966814443653632e-05
   },
   "twist": {
    "D1": 0.00018166346605186234,
    "D2": 0.00018166346606252048,
    "D3": -0.0003470753743906041
   }
  },
  "limit_pp": 0.001,
  "misses": [],
  "pass": true
 }
}
