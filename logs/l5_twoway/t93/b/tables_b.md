## 1. Predicted against measured (D3 decision row; D1 secondary, tier G; sign = D of the twin with the channel changed minus none; pp of rigid; N20; window = the +-50 % of README 5, tier G)

| run | predicted dD3 | window | measured dD3 | inside window / <0.2 | predicted dD1 (G; addendum 3 for V-b, V-ab) | measured dD1 |
|---|---|---|---|---|---|---|
| flap | +0.2332 | +0.117 .. +0.350 | +0.0191 | **NO (contradicts)** | +0.1408 | +0.0604 |
| edge | -0.0024 | |d| < 0.2 | +0.0072 | YES | -0.0042 | +0.0088 |
| twist | -2.0287 | -3.043 .. -1.014 | -2.0805 | YES | -0.0079 | -0.6082 |
| axial | -0.0000 | |d| < 0.2 | +0.0667 | YES | -0.1582 | +0.0787 |
| all | -1.7979 | -2.70 .. -0.90 | -1.9883 | YES | -0.0294 | -0.4625 |
| Va | +2.8324 | +1.416 .. +4.249 | +1.8871 | YES | +0.6231 | +1.4361 |
| Vb | -2.6675 | -4.001 .. -1.334 | -1.8507 | YES | -0.3620 | -1.0467 |
| Vab | +0.1649 | |d - (Va + Vb)| <= 0.2 | +0.0566 | YES | +0.2611 | +0.5208 |

Non-additivity: channels (flap + edge + twist + axial) - all = +0.0008 pp (limit 0.2); V-ab - (V-a + V-b) = +0.0203 pp (limit 0.2). D1: +0.0022 / +0.1315.

## 2. D (pp of rigid) of every run, the controls

| run | D3 | D1 = D2 | gates (rebuild G-B4' / field / lag net / window) |
|---|---|---|---|
| none | -10.6135 | -3.5811 | True / True / True / True |
| flap | -10.5944 | -3.5207 | True / True / True / True |
| edge | -10.6063 | -3.5723 | True / True / True / True |
| twist | -12.6940 | -4.1892 | True / True / True / True |
| axial | -10.5468 | -3.5024 | True / True / True / True |
| all | -12.6018 | -4.0436 | True / True / True / True |
| Va | -8.7264 | -2.1450 | True / True / True / True |
| Vb | -12.4642 | -4.6278 | True / True / True / True |
| Vab | -10.5569 | -3.0602 | True / True / True / True |
| all_s0 | -12.5111 | -4.1049 | True / True / True / True |

C0 (none vs T80 stored D3 -10.613475, limit 1e-3): diff +0.00e+00, PASS; blade file byte-identical to T80's (decks.json `_none_equals_t80` true).
C1 (all, style 0R): D3 -12.6018; delta_twin = all - own DT 0.00125 carrier (-12.3849) = -0.2170; delta_q0 = all - q0 (-12.4287) = -0.1731; limit 0.2 on both: **FAIL (delta_twin beyond 0.2 by 0.017 pp)**.
C1' (all_s0, style 0): D3 -12.5111; delta_twin -0.1956 (carrier -12.3156); delta_q0 -0.1515 (q0 -12.3596): PASS.
D1 (not pre-set as a control; reported): all -4.0436 vs q0 -3.8421 (-0.2016), vs carrier -3.7012 (-0.3425); carrier D3 -12.3849 against q0 -12.4287 (DT extrapolation +0.0439).

## 3. The D3 terms and the class (RULE 5, both readings of addendum 1 section 4)

### column A (style 0R): g = +1.2693 pp (S5 coupled run), q0 -12.4287

| term | kind | value (pp) | source |
|---|---|---|---|
| I-hand: coupled run - replay of its own mean field | I | -0.0081 | T93 TERMS 2.2 (stored) (M, N20, one mesh, 0R-blade increments for V-b) |
| I-dir: ours dead - ours follower (same field) | I | -0.4799 | T80b (stored) (M, N20, one mesh, 0R-blade increments for V-b) |
| F-aero: ours follower - AeroDyn (thrust) | F | -0.0579 | T80b (stored) (M, N20, one mesh, 0R-blade increments for V-b) |
| F-nl: the nonlinearity the shell lacks, in AeroDyn's frame (V-b) | F | +1.8507 | V-b: D3(none) - D3(Vb), run `Vb` (M, N20, one mesh, 0R-blade increments for V-b) |
| I-read: ring read of the panel, in AeroDyn's frame (V-a) | I | -1.8871 | V-a: D3(none) - D3(Va), run `Va` (M, N20, one mesh, 0R-blade increments for V-b) |
| U-inst: D3(all) - q0 (instrument + field construction + DT) | U | -0.1731 | D3(all) - q0, run `all` (M, N20, one mesh, 0R-blade increments for V-b) |
| U-rest: the part of the deformation term neither member explains | U | +2.0247 | [D3(none) - D3(all)] - I-read - F-nl (M, N20, one mesh, 0R-blade increments for V-b) |
| **sum** | | **+1.2693** | = g (identity) |

Pair I-read + F-nl = -0.0363 pp (cancelling pair, each member far above 0.2; net below the resolution). Reading D (driver as written): **PARTLY** (c_same +1.7928 = 1.41 of g; i* 0.000; non-F terms above eps: 3). Reading S (RULE 3 literal): **NOT DECIDABLE FROM STORED DATA** (excluded as members of cancelling pairs: 4 terms; c_same +0.0000).

### column B (style 0): g = +1.2002 pp (S5 coupled run), q0 -12.3596

| term | kind | value (pp) | source |
|---|---|---|---|
| I-hand: coupled run - replay of its own mean field | I | -0.0081 | T93 TERMS 2.2 (stored) (M, N20, one mesh, 0R-blade increments for V-b) |
| I-dir: ours dead - ours follower (same field) | I | -0.4799 | T80b (stored) (M, N20, one mesh, 0R-blade increments for V-b) |
| F-aero: ours follower - AeroDyn (thrust) | F | -0.0579 | T80b (stored) (M, N20, one mesh, 0R-blade increments for V-b) |
| F-nl: the nonlinearity the shell lacks, in AeroDyn's frame (V-b) | F | +1.8507 | V-b: D3(none) - D3(Vb), run `Vb` (M, N20, one mesh, 0R-blade increments for V-b) |
| I-read: ring read of the panel, in AeroDyn's frame (V-a) | I | -1.8871 | V-a: D3(none) - D3(Va), run `Va` (M, N20, one mesh, 0R-blade increments for V-b) |
| U-inst: D3(all) - q0 (instrument + field construction + DT) | U | -0.1515 | D3(all_s0) - q0, run `all_s0` (M, N20, one mesh, 0R-blade increments for V-b) |
| U-rest: the part of the deformation term neither member explains | U | +1.9340 | [D3(none) - D3(all_s0)] - I-read - F-nl (M, N20, one mesh, 0R-blade increments for V-b) |
| **sum** | | **+1.2002** | = g (identity) |

Pair I-read + F-nl = -0.0363 pp (cancelling pair, each member far above 0.2; net below the resolution). Reading D (driver as written): **PARTLY** (c_same +1.7928 = 1.49 of g; i* 0.000; non-F terms above eps: 3). Reading S (RULE 3 literal): **NOT DECIDABLE FROM STORED DATA** (excluded as members of cancelling pairs: 4 terms; c_same +0.0000).

