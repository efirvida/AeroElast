Effect of the swap on D (pp of rigid; variant minus ours) and on the rotor quantities (% of ours):

| row | band | dD1 nodal | dD2 nodal | dD3 nodal | dD1 CCBlade | dD2 CCBlade | dD3 CCBlade | dP nodal % | dQ nodal % | dT nodal % |
|---|---|---|---|---|---|---|---|---|---|---|
| F1 | whole span | -0.0227 | -0.0227 | -0.0199 | -0.0302 | -0.0302 | -0.0217 | -0.024 | -0.024 | -0.022 |
| E1 | whole span | -0.0102 | -0.0102 | -0.0027 | -0.0086 | -0.0086 | -0.0028 | -0.011 | -0.011 | -0.003 |
| W1 | 0.5 - 0.7 R | -0.2559 | -0.2559 | -0.8993 | -0.2641 | -0.2641 | -0.9054 | -0.268 | -0.268 | -1.012 |
| W2 | 0.7 - 0.875 R | -0.2580 | -0.2580 | -0.7186 | -0.2680 | -0.2680 | -0.7241 | -0.270 | -0.270 | -0.809 |
| W3 | 0.875 R - tip | +0.5071 | +0.5071 | +0.5540 | +0.5173 | +0.5173 | +0.5592 | +0.530 | +0.530 | +0.624 |
| inboard | root - 0.5 R | -0.0158 | -0.0158 | -0.0958 | -0.0162 | -0.0162 | -0.0962 | -0.017 | -0.017 | -0.108 |
| whole twist | all strips | -0.0228 | -0.0228 | -1.1597 | -0.0311 | -0.0311 | -1.1666 | -0.024 | -0.024 | -1.305 |
| sum of the four bands | four bands, added | -0.0227 | -0.0227 | -1.1596 | -0.0310 | -0.0310 | -1.1665 | -0.024 | -0.024 | -1.305 |

Rotor changes in CCBlade's integral (% of ours):

| row | dP CCBlade % | dQ CCBlade % | dT CCBlade % |
|---|---|---|---|
| F1 | -0.031 | -0.031 | -0.024 |
| E1 | -0.009 | -0.009 | -0.003 |
| W1 | -0.274 | -0.274 | -1.014 |
| W2 | -0.279 | -0.279 | -0.811 |
| W3 | +0.538 | +0.538 | +0.626 |
| inboard | -0.017 | -0.017 | -0.108 |
| whole twist | -0.032 | -0.032 | -1.306 |
| sum of the four bands | -0.032 | -0.032 | -1.306 |

Share of the S5 gap of D (production minus q0) the swap closes (positive = toward q0; n/r = gap <= 0.2 pp, not resolved, S5 L185 (1)):

| row | share D1 nodal | share D2 nodal | share D3 nodal | share D1 CCBlade | share D2 CCBlade | share D3 CCBlade |
|---|---|---|---|---|---|---|
| F1 | -0.054 | -0.054 | +0.017 | n/r | n/r | +0.013 |
| E1 | -0.024 | -0.024 | +0.002 | n/r | n/r | +0.002 |
| W1 | -0.606 | -0.607 | +0.749 | n/r | n/r | +0.538 |
| W2 | -0.611 | -0.612 | +0.598 | n/r | n/r | +0.430 |
| W3 | +1.201 | +1.203 | -0.461 | n/r | n/r | -0.332 |
| inboard | -0.037 | -0.038 | +0.080 | n/r | n/r | +0.057 |
| whole twist | -0.054 | -0.054 | +0.966 | n/r | n/r | +0.693 |
| sum of the four bands | -0.054 | -0.054 | +0.966 | n/r | n/r | +0.693 |

## Gaps (pp of rigid: S5 coupled run, replay V0, their difference)

{
 "nodal": {
  "D1": {
   "s5_gap": -0.42221111579785653,
   "replay_gap": -0.44330645728295703,
   "replay_minus_s5": -0.021095341485100505,
   "resolved": true
  },
  "D2": {
   "s5_gap": -0.42145520679888193,
   "replay_gap": -0.44331590344625127,
   "replay_minus_s5": -0.021860696647369338,
   "resolved": true
  },
  "D3": {
   "s5_gap": 1.2009015934945975,
   "replay_gap": 1.2090513321076362,
   "replay_minus_s5": 0.008149738613038693,
   "resolved": true
  }
 },
 "ccb": {
  "D1": {
   "s5_gap": 0.14999859835539242,
   "replay_gap": 0.15308409538533452,
   "replay_minus_s5": 0.003085497029942097,
   "resolved": false
  },
  "D2": {
   "s5_gap": 0.1499888457975329,
   "replay_gap": 0.15307464922204028,
   "replay_minus_s5": 0.0030858034245073718,
   "resolved": false
  },
  "D3": {
   "s5_gap": 1.6832459269229059,
   "replay_gap": 1.6889007167103411,
   "replay_minus_s5": 0.005654789787435277,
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
    "D1": 0.00011811466940159221,
    "D2": 0.00011811466939048998,
    "D3": 0.00011623919046321873
   },
   "limit_pp": 0.05,
   "pass": true
  },
  "ccb": {
   "residual": {
    "D1": 0.00011733785283363218,
    "D2": 0.0001173378528780411,
    "D3": 0.00011677183444547268
   },
   "limit_pp": 0.05,
   "pass": true
  }
 },
 "G-T73 reproduction (nodal, L178 f)": {
  "diff": {
   "flap": {
    "D1": 0.4243154461831801,
    "D2": 0.4243154461831801,
    "D3": 0.21811810357261274
   },
   "edge": {
    "D1": 0.10781981421436504,
    "D2": 0.10781981421436504,
    "D3": 0.019260901988482827
   },
   "twist": {
    "D1": -0.2927879625657064,
    "D2": -0.2927879625657064,
    "D3": -0.49274919057711997
   }
  },
  "limit_pp": 0.001,
  "misses": [
   "flap D1",
   "flap D2",
   "flap D3",
   "edge D1",
   "edge D2",
   "edge D3",
   "twist D1",
   "twist D2",
   "twist D3"
  ],
  "pass": false
 }
}
