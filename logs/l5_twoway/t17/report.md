# L5 two-way T5f: coned two-way measurement (K_G revolution-mean fix), common definitions

## Health: K_G trigger and stability

| run | last window s | windows | max disp last m | stable to 60 s | growth last/prev 5 s | K_G rebuilds (step: def_ratio) |
|---|---|---|---|---|---|---|
| n20 | 60.00 | 6000 | 13.039 | True | 0.9819 | 1: 5.163e-08, 628: 0.01 |

## Common definitions (blade frame): tip flap / edge at the reference axis z = 117, twist deg (mesh sense)

| quantity | OpenFAST | n20 ours | n20 rel % (S5) |
|---|---|---|---|
| tip flap m | +15.035 | +12.255 | -18.49 RED |
| tip edge m (|.|) | -1.567 | -1.220 | -22.09 RED |
| twist 0.6 R rigid-slab | -0.909 | +5.198 | +472.10 RED |
| twist 0.8 R rigid-slab | -2.409 | +4.751 | +97.24 RED |
| twist 0.95 R rigid-slab | -3.672 | -1.244 | -66.11 RED |
| twist 0.6 R production read | -0.909 | -1.003 | +10.43 RED |
| twist 0.8 R production read | -2.409 | -2.598 | +7.89 RED |
| twist 0.95 R production read | -3.672 | -4.123 | +12.30 RED |
| twist 0.6 R production vs AeroDyn effective | -0.976 | -1.003 | +2.78 PASS |
| twist 0.8 R production vs AeroDyn effective | -2.541 | -2.598 | +2.28 PASS |
| twist 0.95 R production vs AeroDyn effective | -3.847 | -4.123 | +7.17 RED |

## Integral means and flexible minus rigid (tools/l5tw_t5_report), T5 definitions

# L5 two-way T5 report (principal run `n20`)

- run `n20`: /scratch/leahk/eduardo.donestevez/l5_twoway/t17/n20-11777597; t_end 60.00 s, 6000 windows, mesh 33091 nodes / 33138 elements, twist weights `skin_arc`, drift last/prev rev (%): power -53.715, thrust -2.974, torque -53.715

## vs OpenFAST SONATA (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 1.3305 | 15.3109 | -91.31 | RED |
| n20 | thrust_MN | 1.6532 | 2.1843 | -24.32 | RED |
| n20 | torque_MNm | 1.6806 | 19.3399 | -91.31 | RED |
| n20 | tip_flap_m (tip node, |.|) | 8.666 | 15.035 | -42.36 | RED |
| n20 | tip_edge_m (tip node, |.|) | 0.329 | -1.567 | -78.99 | RED |
| n20 | twist r/R 0.6 [deg] | -1.003 | -0.909 | +10.43 (-0.09 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.598 | -2.409 | +7.89 (-0.19 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.123 | -3.672 | +12.30 (-0.45 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -91.595 | -2.726 | -88.869 | +3260.0 | RED |
| n20 | thrust_MN | -33.579 | -11.780 | -21.799 | +185.1 | RED |
| n20 | torque_MNm | -91.595 | -2.717 | -88.878 | +3271.2 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## vs OpenFAST DECK (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 1.3305 | 15.3513 | -91.33 | RED |
| n20 | thrust_MN | 1.6532 | 2.1857 | -24.36 | RED |
| n20 | torque_MNm | 1.6806 | 19.3908 | -91.33 | RED |
| n20 | tip_flap_m (tip node, |.|) | 8.666 | 14.583 | -40.57 | RED |
| n20 | tip_edge_m (tip node, |.|) | 0.329 | -1.324 | -75.14 | RED |
| n20 | twist r/R 0.6 [deg] | -1.003 | -1.040 | -3.56 (+0.04 deg) | PASS |
| n20 | twist r/R 0.8 [deg] | -2.598 | -2.457 | +5.75 (-0.14 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.123 | -3.570 | +15.50 (-0.55 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -91.595 | -2.469 | -89.126 | +3609.2 | RED |
| n20 | thrust_MN | -33.579 | -11.723 | -21.856 | +186.4 | RED |
| n20 | torque_MNm | -91.595 | -2.461 | -89.135 | +3622.5 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## Known sensitivities (quoted from the Log; every red above carries these, none is added by this report)

- twist load-introduction band (L10, L12): changing the shell twist to BeamDyn phi_z moves the two-way delta by torque(=power) / thrust +0.945 / -0.462 pp (wall-flow shell) and -0.618 / -2.684 pp (min-norm shell) vs SONATA; r/R 0.6-0.95 carries >= 76 % of the torque effect; wall-flow and min-norm shells differ by 1.40 pp torque (the L12 band: this run's n20wf - n20).
- mesh band of the twist read (L7): wall-flow deltas 0.26 pp torque / 0.42 pp thrust over N20-N26 (not converged); min-norm deltas <= 0.10 pp torque; twist at r/R 0.95 N20-N30 0.06 deg min-norm, 0.18 deg wall-flow.
- geometric nonlinearity (L11, L13): BeamDyn nl - lin in the force channel at r/R 0.6 / 0.8 / 0.95 = -0.38 / -0.69 / -0.78 deg (tip flap -0.82 m at N8); absent from the linear shell solve; the TL shell path does not reach rated (L13, L15, L16).
- model-form edge (L9): shell tip edge 5.3-5.9 % stiffer than SONATA BeamDyn (+11.95 % vs the deck BeamDyn); tip flap -3.99 % vs SONATA (pass); twist r/R 0.95 vs SONATA +3.45 % (min-norm), shell twist ~0 inboard of r/R 0.6 where BeamDyn has -0.2 to -0.8 deg.
- OpenFAST input (L3): SONATA vs deck BeamDyn blade: delta flex-rigid 0.26 pp torque; tip flap +3.1 %, edge +18.3 %, tip rotation +7.6 %.
- BEM feedback channels (L4, L8): our BEM with the flap channel gets thrust -11.33 / torque -2.69 vs OpenFAST -11.72 / -2.49 on the same OpenFAST field; AeroDyn's channel torque effect is 1/0.7 of ours (cause not isolated); edge/sweep not fed (sign disagreement, L4).
- Zhou et al. 2025 (cone = tilt = 0, 7.55 rpm): rigid 16.11 MW / 2.53 MN, flexible 14.76 MW / 2.20 MN, tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg: NOT compared (different operating configuration, -6/-4 vs 0/0 is +2.44 % torque, L4); no 0/0 two-way case was run in T5.

