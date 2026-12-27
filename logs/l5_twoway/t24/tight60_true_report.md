# L5 two-way T5f: coned two-way measurement (K_G revolution-mean fix), common definitions

## Health: K_G trigger and stability

| run | last window s | windows | max disp last m | stable to 60 s | growth last/prev 5 s | K_G rebuilds (step: def_ratio) |
|---|---|---|---|---|---|---|
| n20 | 60.00 | 6000 | 14.318 | True | 0.9994 | 1: 4.761e-08, 663: 0.01 |

## Common definitions (blade frame): tip flap / edge at the reference axis z = 117, twist deg (mesh sense)

| quantity | OpenFAST | n20 ours | n20 rel % (S5) |
|---|---|---|---|
| tip flap m | +15.035 | +14.088 | -6.30 RED |
| tip edge m (|.|) | -1.567 | -1.422 | -9.20 RED |
| twist 0.6 R rigid-slab | -0.909 | -0.432 | -52.46 RED |
| twist 0.8 R rigid-slab | -2.409 | -2.407 | -0.07 PASS |
| twist 0.95 R rigid-slab | -3.672 | -5.395 | +46.94 RED |
| twist 0.6 R production read | -0.909 | -0.387 | -57.39 RED |
| twist 0.8 R production read | -2.409 | -2.181 | -9.44 RED |
| twist 0.95 R production read | -3.672 | -4.307 | +17.31 RED |
| twist 0.6 R production vs AeroDyn effective | -0.976 | -0.387 | -60.34 RED |
| twist 0.8 R production vs AeroDyn effective | -2.541 | -2.181 | -14.14 RED |
| twist 0.95 R production vs AeroDyn effective | -3.847 | -4.307 | +11.95 RED |

## Integral means and flexible minus rigid (tools/l5tw_t5_report), T5 definitions

# L5 two-way T5 report (principal run `n20`)

- run `n20`: /scratch/leahk/eduardo.donestevez/l5_twoway/t24/n20_sv_tight60_kgu_true-11780238; t_end 60.00 s, 6000 windows, mesh 33091 nodes / 33138 elements, twist weights `skin_arc`, drift last/prev rev (%): power +0.000, thrust +0.000, torque +0.000

## vs OpenFAST SONATA (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.3428 | 15.3109 | +0.21 | PASS |
| n20 | thrust_MN | 2.2254 | 2.1843 | +1.88 | PASS |
| n20 | torque_MNm | 19.3800 | 19.3399 | +0.21 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 13.993 | 15.035 | -6.93 | RED |
| n20 | tip_edge_m (tip node, |.|) | 1.427 | -1.567 | -8.90 | RED |
| n20 | twist r/R 0.6 [deg] | -0.387 | -0.909 | -57.39 (+0.52 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.181 | -2.409 | -9.44 (+0.23 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.307 | -3.672 | +17.31 (-0.64 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -3.082 | -2.726 | -0.356 | +13.1 | RED |
| n20 | thrust_MN | -10.590 | -11.780 | +1.190 | -10.1 | RED |
| n20 | torque_MNm | -3.082 | -2.717 | -0.365 | +13.4 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## vs OpenFAST DECK (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.3428 | 15.3513 | -0.06 | PASS |
| n20 | thrust_MN | 2.2254 | 2.1857 | +1.81 | PASS |
| n20 | torque_MNm | 19.3800 | 19.3908 | -0.06 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 13.993 | 14.583 | -4.05 | PASS |
| n20 | tip_edge_m (tip node, |.|) | 1.427 | -1.324 | +7.79 | RED |
| n20 | twist r/R 0.6 [deg] | -0.387 | -1.040 | -62.78 (+0.65 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.181 | -2.457 | -11.23 (+0.28 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.307 | -3.570 | +20.66 (-0.74 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -3.082 | -2.469 | -0.613 | +24.8 | RED |
| n20 | thrust_MN | -10.590 | -11.723 | +1.133 | -9.7 | RED |
| n20 | torque_MNm | -3.082 | -2.461 | -0.622 | +25.3 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## Known sensitivities (quoted from the Log; every red above carries these, none is added by this report)

- twist load-introduction band (L10, L12): changing the shell twist to BeamDyn phi_z moves the two-way delta by torque(=power) / thrust +0.945 / -0.462 pp (wall-flow shell) and -0.618 / -2.684 pp (min-norm shell) vs SONATA; r/R 0.6-0.95 carries >= 76 % of the torque effect; wall-flow and min-norm shells differ by 1.40 pp torque (the L12 band: this run's n20wf - n20).
- mesh band of the twist read (L7): wall-flow deltas 0.26 pp torque / 0.42 pp thrust over N20-N26 (not converged); min-norm deltas <= 0.10 pp torque; twist at r/R 0.95 N20-N30 0.06 deg min-norm, 0.18 deg wall-flow.
- geometric nonlinearity (L11, L13): BeamDyn nl - lin in the force channel at r/R 0.6 / 0.8 / 0.95 = -0.38 / -0.69 / -0.78 deg (tip flap -0.82 m at N8); absent from the linear shell solve; the TL shell path does not reach rated (L13, L15, L16).
- model-form edge (L9): shell tip edge 5.3-5.9 % stiffer than SONATA BeamDyn (+11.95 % vs the deck BeamDyn); tip flap -3.99 % vs SONATA (pass); twist r/R 0.95 vs SONATA +3.45 % (min-norm), shell twist ~0 inboard of r/R 0.6 where BeamDyn has -0.2 to -0.8 deg.
- OpenFAST input (L3): SONATA vs deck BeamDyn blade: delta flex-rigid 0.26 pp torque; tip flap +3.1 %, edge +18.3 %, tip rotation +7.6 %.
- BEM feedback channels (L4, L8): our BEM with the flap channel gets thrust -11.33 / torque -2.69 vs OpenFAST -11.72 / -2.49 on the same OpenFAST field; AeroDyn's channel torque effect is 1/0.7 of ours (cause not isolated); edge/sweep not fed (sign disagreement, L4).
- Zhou et al. 2025 (cone = tilt = 0, 7.55 rpm): rigid 16.11 MW / 2.53 MN, flexible 14.76 MW / 2.20 MN, tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg: NOT compared (different operating configuration, -6/-4 vs 0/0 is +2.44 % torque, L4); no 0/0 two-way case was run in T5.


## Updated L29 chain on the coned end point (N20): OpenFAST - ours

| quantity | gap | ref_closure | load | nonlinearity | structure | ours_closure | load on the shell |
|---|---|---|---|---|---|---|---|
| tip flap m | +0.948 | +0.460 (+49 %) | -0.303 (-32 %) | -0.329 (-35 %) | +1.128 (+119 %) | -0.008 (-1 %) | -0.306 |
| tip edge m (|.|) | -0.144 | -0.064 (+44 %) | +0.025 (-17 %) | -0.038 (+26 %) | -0.065 (+45 %) | -0.003 (+2 %) | +0.024 |
| twist 0.6 R rigid-slab | -0.477 | -0.004 (+1 %) | -0.007 (+2 %) | -0.243 (+51 %) | -0.226 (+47 %) | +0.004 (-1 %) | -0.016 |
| twist 0.8 R rigid-slab | -0.002 | +0.007 (-378 %) | -0.001 (+65 %) | -0.403 (+22506 %) | +0.345 (-19260 %) | +0.051 (-2833 %) | -0.029 |
| twist 0.95 R rigid-slab | +1.723 | +0.085 (+5 %) | +0.040 (+2 %) | -0.460 (-27 %) | +1.682 (+98 %) | +0.377 (+22 %) | -0.074 |

a step = value before - value after along OpenFAST -> BD nl (AeroDyn loads) -> BD nl (our loads) -> BD lin (our loads) -> shell (our loads) -> ours coupled
