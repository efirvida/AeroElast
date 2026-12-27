# L5 two-way T5f: coned two-way measurement (K_G revolution-mean fix), common definitions

## Health: K_G trigger and stability

| run | last window s | windows | max disp last m | stable to 60 s | growth last/prev 5 s | K_G rebuilds (step: def_ratio) |
|---|---|---|---|---|---|---|
| n20 | 60.00 | 6000 | 14.256 | True | 0.9994 | 1: 4.612e-08, 664: 0.01 |

## Common definitions (blade frame): tip flap / edge at the reference axis z = 117, twist deg (mesh sense)

| quantity | OpenFAST | n20 ours | n20 rel % (S5) |
|---|---|---|---|
| tip flap m | +15.035 | +14.029 | -6.69 RED |
| tip edge m (|.|) | -1.567 | -1.421 | -9.27 RED |
| twist 0.6 R rigid-slab | -0.909 | -0.439 | -51.69 RED |
| twist 0.8 R rigid-slab | -2.409 | -2.635 | +9.41 RED |
| twist 0.95 R rigid-slab | -3.672 | -5.852 | +59.38 RED |
| twist 0.6 R production read | -0.909 | -0.389 | -57.19 RED |
| twist 0.8 R production read | -2.409 | -2.048 | -14.97 RED |
| twist 0.95 R production read | -3.672 | -4.326 | +17.83 RED |
| twist 0.6 R production vs AeroDyn effective | -0.976 | -0.389 | -60.15 RED |
| twist 0.8 R production vs AeroDyn effective | -2.541 | -2.048 | -19.39 RED |
| twist 0.95 R production vs AeroDyn effective | -3.847 | -4.326 | +12.45 RED |

## Integral means and flexible minus rigid (tools/l5tw_t5_report), T5 definitions

# L5 two-way T5 report (principal run `n20`)

- run `n20`: /scratch/leahk/eduardo.donestevez/l5_twoway/t22/n30_sv_on-11779446; t_end 60.00 s, 6000 windows, mesh 70681 nodes / 70756 elements, twist weights `skin_arc`, drift last/prev rev (%): power +0.000, thrust -0.000, torque +0.000

## vs OpenFAST SONATA (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.3351 | 15.3109 | +0.16 | PASS |
| n20 | thrust_MN | 2.2239 | 2.1843 | +1.81 | PASS |
| n20 | torque_MNm | 19.3703 | 19.3399 | +0.16 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 13.933 | 15.035 | -7.33 | RED |
| n20 | tip_edge_m (tip node, |.|) | 1.425 | -1.567 | -9.02 | RED |
| n20 | twist r/R 0.6 [deg] | -0.389 | -0.909 | -57.19 (+0.52 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.048 | -2.409 | -14.97 (+0.36 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.326 | -3.672 | +17.83 (-0.65 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -3.131 | -2.726 | -0.405 | +14.8 | RED |
| n20 | thrust_MN | -10.649 | -11.780 | +1.131 | -9.6 | RED |
| n20 | torque_MNm | -3.131 | -2.717 | -0.414 | +15.2 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## vs OpenFAST DECK (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.3351 | 15.3513 | -0.11 | PASS |
| n20 | thrust_MN | 2.2239 | 2.1857 | +1.75 | PASS |
| n20 | torque_MNm | 19.3703 | 19.3908 | -0.11 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 13.933 | 14.583 | -4.46 | PASS |
| n20 | tip_edge_m (tip node, |.|) | 1.425 | -1.324 | +7.64 | RED |
| n20 | twist r/R 0.6 [deg] | -0.389 | -1.040 | -62.61 (+0.65 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.048 | -2.457 | -16.65 (+0.41 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.326 | -3.570 | +21.19 (-0.76 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -3.131 | -2.469 | -0.661 | +26.8 | RED |
| n20 | thrust_MN | -10.649 | -11.723 | +1.074 | -9.2 | RED |
| n20 | torque_MNm | -3.131 | -2.461 | -0.670 | +27.2 | RED |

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
| tip flap m | +1.006 | +0.466 (+46 %) | -0.247 (-25 %) | -0.326 (-32 %) | +1.134 (+113 %) | -0.021 (-2 %) | -0.248 |
| tip edge m (|.|) | -0.145 | -0.064 (+44 %) | +0.021 (-15 %) | -0.038 (+26 %) | -0.064 (+44 %) | -0.001 (+1 %) | +0.020 |
| twist 0.6 R rigid-slab | -0.470 | -0.001 (+0 %) | -0.008 (+2 %) | -0.237 (+51 %) | -0.227 (+48 %) | +0.003 (-1 %) | -0.012 |
| twist 0.8 R rigid-slab | +0.227 | +0.033 (+15 %) | -0.003 (-1 %) | -0.389 (-172 %) | +0.489 (+216 %) | +0.096 (+43 %) | -0.016 |
| twist 0.95 R rigid-slab | +2.180 | +0.107 (+5 %) | +0.040 (+2 %) | -0.437 (-20 %) | +1.914 (+88 %) | +0.556 (+26 %) | -0.114 |

a step = value before - value after along OpenFAST -> BD nl (AeroDyn loads) -> BD nl (our loads) -> BD lin (our loads) -> shell (our loads) -> ours coupled
