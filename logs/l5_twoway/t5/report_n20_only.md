# L5 two-way T5 report (principal run `n20`)

- run `n20`: /scratch/leahk/eduardo.donestevez/l5_twoway/t5/n20-11773760; t_end 60.00 s, 6000 windows, mesh 33091 nodes / 33119 elements, twist weights `skin_arc`, drift last/prev rev (%): power -0.000, thrust +0.000, torque +0.000

## vs OpenFAST SONATA (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.5123 | 15.3109 | +1.32 | PASS |
| n20 | thrust_MN | 2.2680 | 2.1843 | +3.83 | PASS |
| n20 | torque_MNm | 19.5942 | 19.3399 | +1.31 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 13.854 | 15.035 | -7.86 | RED |
| n20 | tip_edge_m (tip node, |.|) | 1.417 | -1.567 | -9.54 | RED |
| n20 | twist r/R 0.6 [deg] | -0.257 | -0.909 | -71.73 (+0.65 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -1.933 | -2.409 | -19.75 (+0.48 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -3.917 | -3.672 | +6.69 (-0.25 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -2.011 | -2.726 | +0.715 | -26.2 | RED |
| n20 | thrust_MN | -8.876 | -11.780 | +2.904 | -24.6 | RED |
| n20 | torque_MNm | -2.011 | -2.717 | +0.706 | -26.0 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## vs OpenFAST DECK (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.5123 | 15.3513 | +1.05 | PASS |
| n20 | thrust_MN | 2.2680 | 2.1857 | +3.77 | PASS |
| n20 | torque_MNm | 19.5942 | 19.3908 | +1.05 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 13.854 | 14.583 | -5.00 | PASS |
| n20 | tip_edge_m (tip node, |.|) | 1.417 | -1.324 | +7.03 | RED |
| n20 | twist r/R 0.6 [deg] | -0.257 | -1.040 | -75.31 (+0.78 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -1.933 | -2.457 | -21.34 (+0.52 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -3.917 | -3.570 | +9.73 (-0.35 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -2.011 | -2.469 | +0.458 | -18.6 | RED |
| n20 | thrust_MN | -8.876 | -11.723 | +2.847 | -24.3 | RED |
| n20 | torque_MNm | -2.011 | -2.461 | +0.449 | -18.3 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## Known sensitivities (quoted from the Log; every red above carries these, none is added by this report)

- twist load-introduction band (L10, L12): changing the shell twist to BeamDyn phi_z moves the two-way delta by torque(=power) / thrust +0.945 / -0.462 pp (wall-flow shell) and -0.618 / -2.684 pp (min-norm shell) vs SONATA; r/R 0.6-0.95 carries >= 76 % of the torque effect; wall-flow and min-norm shells differ by 1.40 pp torque (the L12 band: this run's n20wf - n20).
- mesh band of the twist read (L7): wall-flow deltas 0.26 pp torque / 0.42 pp thrust over N20-N26 (not converged); min-norm deltas <= 0.10 pp torque; twist at r/R 0.95 N20-N30 0.06 deg min-norm, 0.18 deg wall-flow.
- geometric nonlinearity (L11, L13): BeamDyn nl - lin in the force channel at r/R 0.6 / 0.8 / 0.95 = -0.38 / -0.69 / -0.78 deg (tip flap -0.82 m at N8); absent from the linear shell solve; the TL shell path does not reach rated (L13, L15, L16).
- model-form edge (L9): shell tip edge 5.3-5.9 % stiffer than SONATA BeamDyn (+11.95 % vs the deck BeamDyn); tip flap -3.99 % vs SONATA (pass); twist r/R 0.95 vs SONATA +3.45 % (min-norm), shell twist ~0 inboard of r/R 0.6 where BeamDyn has -0.2 to -0.8 deg.
- OpenFAST input (L3): SONATA vs deck BeamDyn blade: delta flex-rigid 0.26 pp torque; tip flap +3.1 %, edge +18.3 %, tip rotation +7.6 %.
- BEM feedback channels (L4, L8): our BEM with the flap channel gets thrust -11.33 / torque -2.69 vs OpenFAST -11.72 / -2.49 on the same OpenFAST field; AeroDyn's channel torque effect is 1/0.7 of ours (cause not isolated); edge/sweep not fed (sign disagreement, L4).
- Zhou et al. 2025 (cone = tilt = 0, 7.55 rpm): rigid 16.11 MW / 2.53 MN, flexible 14.76 MW / 2.20 MN, tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg: NOT compared (different operating configuration, -6/-4 vs 0/0 is +2.44 % torque, L4); no 0/0 two-way case was run in T5.
