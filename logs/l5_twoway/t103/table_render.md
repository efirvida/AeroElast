### Gates (N20)

| gate | value | reference | error | limit | result |
|---|---|---|---|---|---|
| G-R dead D1 | -4.3574 | -4.3574 | 1.22e-13 | 0.001 (abs) | PASS |
| G-R follower D1 | -2.46265 | -2.46265 | 7.77e-14 | 0.001 (abs) | PASS |
| G-R dead D3 | -11.1513 | -11.1513 | 8.88e-14 | 0.001 (abs) | PASS |
| G-R follower D3 | -10.6714 | -10.6714 | 1.1e-13 | 0.001 (abs) | PASS |
| G-N0 flex/dead torque | 6.39982e+06 | 6.39982e+06 | 2.22e-16 | 0.001 (rel) | PASS |
| G-N0 flex/follow torque | 6.42109e+06 | 6.42109e+06 | 0 | 0.001 (rel) | PASS |
| G-N0 rigid/dead torque | 6.66485e+06 | 6.66485e+06 | 2.22e-16 | 0.001 (rel) | PASS |
| G-M0 rigid (Mp term, N m / blade) | 19163.8 | 19163.8 | 9.71e-14 | 0.01 (rel) | PASS |
| G-M0 flexible (Mp term, N m / blade) | 19041.1 | 16828.7 | 0.131 | 0.03 (rel) | **FAILED** |
| G-dir (pp) | 1.88086 | 1.89475 | 0.0139 | 0.15 (abs) | PASS |
| G-grid (pp) | -3.47834 | -3.43793 | 0.0404 | 0.03 (abs) | **FAILED** |
| G-AD (pp) | -3.5821 | -3.5821 | 4.44e-14 | 0.01 (abs) | PASS |
| G-AD channel vs rebuilt (pp) | -3.5821 | -3.58109 | 0.00101 | 0.05 (abs) | PASS |
| G-D1 (AeroDyn node loads: Fz + Fx tan theta, relative) | flex 6.36e-08 / rigid 2.37e-08 | 0 | | 2e-3 | PASS |
| G-same (BEM loads equal in both modes) | {'rigid': 0.0, 'flex': 0.0} | 0 | | | PASS |

AC line (post hoc, addendum 2): {"max|x_AC - st.sweep| (the first-pass gate: BEM presweep line)": 0.5206886718899597, "st.sweep nonzero strips": 0, "max|y_deck + x_AC| for r > 38 m": 0.0611794876939452, "max|y_deck + x_AC| for r <= 38 m": 0.4027747284013874, "limit_m (addendum 2, r > 38 m)": 0.005}

### Cells (D1 = D2, pp of rigid, N20 mean field of run 11790528; one mesh)

| cell | definition | D1 = D2 | D3 |
|---|---|---|---|
| N0 | nodal at X+U, dead (the table's definition, replay) | -4.3574 | -11.1513 |
| N1 | nodal at X+U, follower | -2.4626 | -10.6714 |
| N(X) | nodal at the reference positions, dead / follower | -3.9765 / -3.6574 | |
| C0 | C: dead direction, axis b, handed arms (own strips, CCBlade weights) | -4.7563 | -11.1513 |
| C1 | C: follower direction, axis b | -2.8755 | -10.6714 |
| C2 | C: follower direction, axis kappa (the FULL follower of definition C) | -3.4379 | -10.6714 |
| C3 | C2 on the AeroDyn node grid (loads resampled, consistent lumping) | -3.4783 | -10.5922 |
| AD(C) | AeroDyn's own node loads through definition C (AeroDyn grid) | -3.5821 | -10.6135 |
| AD_B | AeroDyn's loads resampled to our strips, our weights | -3.4994 | -10.5210 |
| CCBlade integral | sum Tp L z (T65's diagnostic) | -3.7619 | |

### Budget on the own grid (primary; G-grid failed) and on the AeroDyn grid (sensitivity), D1 = D2, pp

| term | own grid | AeroDyn grid | kind |
|---|---|---|---|
| N0 -> C0: arm (shell X+U -> handed positions; dead) | -0.3989 | -0.3989 | formulation (linear shell) |
| C0 -> C1: direction of Np | +1.8809 | +1.8809 | projector omission |
| C1 -> C2: axis of Mp | -0.5625 | -0.5625 | projector omission |
| C2 -> C3: radial discretisation of ours (own strips -> AeroDyn nodes) | 0 | -0.0404 | not a difference (grid) |
| sum of the definition terms | +0.9195 | +0.8791 | |
| ours(C) - AeroDyn(C), loads differ (aerodynamic model, not split) | +0.0614 (C2 - AD_B) | +0.1038 (C3 - AD) | aerodynamic model |
| AeroDyn's own loads: radial discretisation of OUR grid minus its own (AD_B - AD) | +0.0827 | 0 | not a difference (grid) |
| AD(C) -> AD channel (rebuild miss) | -0.0010 | -0.0010 | instrument |
| deformation seen by AeroDyn (stored, T93) | +0.2610 | +0.2610 | structure (twist channel, T93b) |
| I-hand (stored) | +0.0211 | +0.0211 | coupled run vs replay |
| **g in definition C** (ours - q0) | **+0.4253** | **+0.3848** | |
| g in the table's definition (stored) | -0.4942 | | |

Interactions: direction x arm +0.0139 pp (arm term dead -0.3989, follower -0.4128); direction x axis +0.0032 pp. Lever block N(X+U) - N(X): dead -0.3809, follower +1.1947.
Cancelling pairs (README section 4): in the definition-C budget []; in the nodal budget [['N0 -> C0', 'U-def', -0.3989133262672926, 0.261]].
AC-line variants of the own-grid cells (D1, pp): {"axis/C0": -4.7821, "axis/C1": -3.2249, "axis/C2": -3.7851, "deck/C0": -4.7561, "deck/C1": -2.8757, "deck/C2": -3.4381}.
Root axial force (kN, one blade): {"dead (a_ref)": 36.62474591365942, "follower (a_def)": -81.31858739310837, "stored: dead (T57), follower static (T58), OpenFAST R0": [36.42, -80.38, -83.65]}. Moment shares (% of the torque): {"rigid/dead/axis_b": 0.2883, "rigid/follow/axis_kappa": 0.4596, "flex/dead/axis_b": 0.3008, "flex/follow/axis_kappa": -0.1156}.

### N30 (same replay, own grid; no AeroDyn twin)

Gates: G-N0 [('rigid/dead', True), ('rigid/follow', True), ('flex/dead', True), ('flex/follow', True)], G-dir {"value": 1.8668281590401792, "ref": 1.8808696389280066, "error": 0.014041479887827446, "limit": 0.15, "kind": "abs", "pass": true}, G-same {'rigid': 0.0, 'flex': 0.0}.
Nodal D1: dead -4.3695, follower -2.4886; cells {"C0": -4.7679, "C1": -2.9011, "C2": -3.4615, "C0k": -5.3251}; telescope [["N0 -> C0", -0.3984426365526872], ["C0 -> C1", 1.8668281590401792], ["C1 -> C2", -0.5604064895107563]].
g (replay nodal vs q0) -0.5274; C2 - q0 +0.3806.
