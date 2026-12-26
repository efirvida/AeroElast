# L5 two-way T5f: coned two-way measurement (K_G revolution-mean fix), common definitions

## Health: K_G trigger and stability

| run | last window s | windows | max disp last m | stable to 60 s | growth last/prev 5 s | K_G rebuilds (step: def_ratio) |
|---|---|---|---|---|---|---|
| n20 | 60.00 | 6000 | 14.025 | True | 1.0000 | 1: 0 |

## Common definitions (blade frame): tip flap / edge at the reference axis z = 117, twist deg (mesh sense)

| quantity | OpenFAST | n20 ours | n20 rel % (S5) |
|---|---|---|---|
| tip flap m | +15.035 | +13.778 | -8.36 RED |
| tip edge m (|.|) | -1.567 | -1.392 | -11.15 RED |
| twist 0.6 R rigid-slab | -0.909 | -0.294 | -67.60 RED |
| twist 0.8 R rigid-slab | -2.409 | -2.062 | -14.39 RED |
| twist 0.95 R rigid-slab | -3.672 | -4.183 | +13.94 RED |
| twist 0.6 R production read | -0.909 | -0.250 | -72.46 RED |
| twist 0.8 R production read | -2.409 | -1.871 | -22.30 RED |
| twist 0.95 R production read | -3.672 | -3.764 | +2.52 PASS |
| twist 0.6 R production vs AeroDyn effective | -0.976 | -0.250 | -74.37 RED |
| twist 0.8 R production vs AeroDyn effective | -2.541 | -1.871 | -26.34 RED |
| twist 0.95 R production vs AeroDyn effective | -3.847 | -3.764 | -2.16 PASS |

## Integral means and flexible minus rigid (tools/l5tw_t5_report), T5 definitions

# L5 two-way T5 report (principal run `n20`)

- run `n20`: /scratch/leahk/eduardo.donestevez/l5_twoway/t71/n20_zhou00_grav_t71_kgu_false-11792251; t_end 60.00 s, 6000 windows, mesh 33091 nodes / 33138 elements, twist weights `skin_arc`, drift last/prev rev (%): power +0.000, thrust +0.000, torque +0.000

## vs OpenFAST SONATA (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.2730 | 15.3109 | -0.25 | PASS |
| n20 | thrust_MN | 2.2508 | 2.1843 | +3.04 | PASS |
| n20 | torque_MNm | 19.2919 | 19.3399 | -0.25 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 13.782 | 15.035 | -8.34 | RED |
| n20 | tip_edge_m (tip node, |.|) | 1.406 | -1.567 | -10.23 | RED |
| n20 | twist r/R 0.6 [deg] | -0.250 | -0.909 | -72.46 (+0.66 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -1.871 | -2.409 | -22.30 (+0.54 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -3.764 | -3.672 | +2.52 (-0.09 deg) | PASS |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -6.847 | -2.726 | -4.121 | +151.2 | RED |
| n20 | thrust_MN | -11.543 | -11.780 | +0.237 | -2.0 | PASS |
| n20 | torque_MNm | -6.847 | -2.717 | -4.130 | +152.0 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +4.166, thrust_MN +2.765, torque_MNm +4.175

## vs OpenFAST DECK (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.2730 | 15.3513 | -0.51 | PASS |
| n20 | thrust_MN | 2.2508 | 2.1857 | +2.98 | PASS |
| n20 | torque_MNm | 19.2919 | 19.3908 | -0.51 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 13.782 | 14.583 | -5.49 | RED |
| n20 | tip_edge_m (tip node, |.|) | 1.406 | -1.324 | +6.21 | RED |
| n20 | twist r/R 0.6 [deg] | -0.250 | -1.040 | -75.95 (+0.79 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -1.871 | -2.457 | -23.84 (+0.59 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -3.764 | -3.570 | +5.45 (-0.19 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -6.847 | -2.469 | -4.378 | +177.3 | RED |
| n20 | thrust_MN | -11.543 | -11.723 | +0.181 | -1.5 | PASS |
| n20 | torque_MNm | -6.847 | -2.461 | -4.387 | +178.3 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +4.166, thrust_MN +2.765, torque_MNm +4.175

## Known sensitivities (quoted from the Log; every red above carries these, none is added by this report)

- twist load-introduction band (L10, L12): changing the shell twist to BeamDyn phi_z moves the two-way delta by torque(=power) / thrust +0.945 / -0.462 pp (wall-flow shell) and -0.618 / -2.684 pp (min-norm shell) vs SONATA; r/R 0.6-0.95 carries >= 76 % of the torque effect; wall-flow and min-norm shells differ by 1.40 pp torque (the L12 band: this run's n20wf - n20).
- mesh band of the twist read (L7): wall-flow deltas 0.26 pp torque / 0.42 pp thrust over N20-N26 (not converged); min-norm deltas <= 0.10 pp torque; twist at r/R 0.95 N20-N30 0.06 deg min-norm, 0.18 deg wall-flow.
- geometric nonlinearity (L11, L13): BeamDyn nl - lin in the force channel at r/R 0.6 / 0.8 / 0.95 = -0.38 / -0.69 / -0.78 deg (tip flap -0.82 m at N8); absent from the linear shell solve; the TL shell path does not reach rated (L13, L15, L16).
- model-form edge (L9): shell tip edge 5.3-5.9 % stiffer than SONATA BeamDyn (+11.95 % vs the deck BeamDyn); tip flap -3.99 % vs SONATA (pass); twist r/R 0.95 vs SONATA +3.45 % (min-norm), shell twist ~0 inboard of r/R 0.6 where BeamDyn has -0.2 to -0.8 deg.
- OpenFAST input (L3): SONATA vs deck BeamDyn blade: delta flex-rigid 0.26 pp torque; tip flap +3.1 %, edge +18.3 %, tip rotation +7.6 %.
- BEM feedback channels (L4, L8): our BEM with the flap channel gets thrust -11.33 / torque -2.69 vs OpenFAST -11.72 / -2.49 on the same OpenFAST field; AeroDyn's channel torque effect is 1/0.7 of ours (cause not isolated); edge/sweep not fed (sign disagreement, L4).
- Zhou et al. 2025 (cone = tilt = 0, 7.55 rpm): rigid 16.11 MW / 2.53 MN, flexible 14.76 MW / 2.20 MN, tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg: NOT compared (different operating configuration, -6/-4 vs 0/0 is +2.44 % torque, L4); no 0/0 two-way case was run in T5.

