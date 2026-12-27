**DIAGNOSTIC, OUTSIDE THE PRE-SET (health gate failed: 5998 of 5999 converged windows)**

# L5 two-way T5f: coned two-way measurement (K_G revolution-mean fix), common definitions

## Health: K_G trigger and stability

| run | last window s | windows | max disp last m | stable to 60 s | growth last/prev 5 s | K_G rebuilds (step: def_ratio) |
|---|---|---|---|---|---|---|
| n20 | 60.00 | 6000 | 15.120 | True | 1.0001 | 1: 0 |

## Common definitions (blade frame): tip flap / edge at the reference axis z = 117, twist deg (mesh sense)

| quantity | OpenFAST | n20 ours | n20 rel % (S5) |
|---|---|---|---|
| tip flap m | +15.035 | +14.834 | -1.34 PASS |
| tip edge m (|.|) | -1.567 | -1.473 | -5.95 RED |
| twist 0.6 R rigid-slab | -0.909 | -0.392 | -56.84 RED |
| twist 0.8 R rigid-slab | -2.409 | -2.237 | -7.13 RED |
| twist 0.95 R rigid-slab | -3.672 | -5.287 | +44.01 RED |
| twist 0.6 R production read | -0.909 | -0.441 | -51.48 RED |
| twist 0.8 R production read | -2.409 | -1.782 | -26.02 RED |
| twist 0.95 R production read | -3.672 | -3.211 | -12.54 RED |
| twist 0.6 R production vs AeroDyn effective | -0.976 | -0.441 | -54.85 RED |
| twist 0.8 R production vs AeroDyn effective | -2.541 | -1.782 | -29.87 RED |
| twist 0.95 R production vs AeroDyn effective | -3.847 | -3.211 | -16.53 RED |

## Integral means and flexible minus rigid (tools/l5tw_t5_report), T5 definitions

# L5 two-way T5 report (principal run `n20`)

- run `n20`: /scratch/leahk/eduardo.donestevez/l5_twoway/t135/box_n30-11801339; t_end 60.00 s, 6000 windows, mesh 70681 nodes / 70756 elements, twist weights `skin_arc`, drift last/prev rev (%): power +0.001, thrust +0.001, torque +0.001

## vs OpenFAST SONATA (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.4246 | 15.3109 | +0.74 | PASS |
| n20 | thrust_MN | 2.2762 | 2.1843 | +4.21 | PASS |
| n20 | torque_MNm | 19.4834 | 19.3399 | +0.74 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 14.731 | 15.035 | -2.02 | PASS |
| n20 | tip_edge_m (tip node, |.|) | 1.477 | -1.567 | -5.72 | RED |
| n20 | twist r/R 0.6 [deg] | -0.441 | -0.909 | -51.48 (+0.47 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -1.782 | -2.409 | -26.02 (+0.63 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -3.211 | -3.672 | -12.54 (+0.46 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -2.565 | -2.726 | +0.161 | -5.9 | RED |
| n20 | thrust_MN | -8.549 | -11.780 | +3.231 | -27.4 | RED |
| n20 | torque_MNm | -2.565 | -2.717 | +0.152 | -5.6 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## vs OpenFAST DECK (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.4246 | 15.3513 | +0.48 | PASS |
| n20 | thrust_MN | 2.2762 | 2.1857 | +4.14 | PASS |
| n20 | torque_MNm | 19.4834 | 19.3908 | +0.48 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 14.731 | 14.583 | +1.02 | PASS |
| n20 | tip_edge_m (tip node, |.|) | 1.477 | -1.324 | +11.54 | RED |
| n20 | twist r/R 0.6 [deg] | -0.441 | -1.040 | -57.63 (+0.60 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -1.782 | -2.457 | -27.49 (+0.68 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -3.211 | -3.570 | -10.04 (+0.36 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -2.565 | -2.469 | -0.096 | +3.9 | PASS |
| n20 | thrust_MN | -8.549 | -11.723 | +3.174 | -27.1 | RED |
| n20 | torque_MNm | -2.565 | -2.461 | -0.105 | +4.3 | PASS |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## Known sensitivities (quoted from the Log; every red above carries these, none is added by this report)

- twist load-introduction band (L10, L12): changing the shell twist to BeamDyn phi_z moves the two-way delta by torque(=power) / thrust +0.945 / -0.462 pp (wall-flow shell) and -0.618 / -2.684 pp (min-norm shell) vs SONATA; r/R 0.6-0.95 carries >= 76 % of the torque effect; wall-flow and min-norm shells differ by 1.40 pp torque (the L12 band: this run's n20wf - n20).
- mesh band of the twist read (L7): wall-flow deltas 0.26 pp torque / 0.42 pp thrust over N20-N26 (not converged); min-norm deltas <= 0.10 pp torque; twist at r/R 0.95 N20-N30 0.06 deg min-norm, 0.18 deg wall-flow.
- geometric nonlinearity (L11, L13): BeamDyn nl - lin in the force channel at r/R 0.6 / 0.8 / 0.95 = -0.38 / -0.69 / -0.78 deg (tip flap -0.82 m at N8); absent from the linear shell solve; the TL shell path does not reach rated (L13, L15, L16).
- model-form edge (L9): shell tip edge 5.3-5.9 % stiffer than SONATA BeamDyn (+11.95 % vs the deck BeamDyn); tip flap -3.99 % vs SONATA (pass); twist r/R 0.95 vs SONATA +3.45 % (min-norm), shell twist ~0 inboard of r/R 0.6 where BeamDyn has -0.2 to -0.8 deg.
- OpenFAST input (L3): SONATA vs deck BeamDyn blade: delta flex-rigid 0.26 pp torque; tip flap +3.1 %, edge +18.3 %, tip rotation +7.6 %.
- BEM feedback channels (L4, L8): our BEM with the flap channel gets thrust -11.33 / torque -2.69 vs OpenFAST -11.72 / -2.49 on the same OpenFAST field; AeroDyn's channel torque effect is 1/0.7 of ours (cause not isolated); edge/sweep not fed (sign disagreement, L4).
- Zhou et al. 2025 (cone = tilt = 0, 7.55 rpm): rigid 16.11 MW / 2.53 MN, flexible 14.76 MW / 2.20 MN, tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg: NOT compared (different operating configuration, -6/-4 vs 0/0 is +2.44 % torque, L4); no 0/0 two-way case was run in T5.

