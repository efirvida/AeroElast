# L5 two-way T5f: coned two-way measurement (K_G revolution-mean fix), common definitions

## Health: K_G trigger and stability

| run | last window s | windows | max disp last m | stable to 60 s | growth last/prev 5 s | K_G rebuilds (step: def_ratio) |
|---|---|---|---|---|---|---|
| n20 | 60.00 | 6000 | 17.748 | True | 0.9933 | 1: 0 |

## Common definitions (blade frame): tip flap / edge at the reference axis z = 117, twist deg (mesh sense)

| quantity | OpenFAST | n20 ours | n20 rel % (S5) |
|---|---|---|---|
| tip flap m | +15.035 | +17.470 | +16.20 RED |
| tip edge m (|.|) | -1.567 | -1.599 | +2.07 PASS |
| twist 0.6 R rigid-slab | -0.909 | -0.219 | -75.87 RED |
| twist 0.8 R rigid-slab | -2.409 | -2.010 | -16.56 RED |
| twist 0.95 R rigid-slab | -3.672 | -4.790 | +30.45 RED |
| twist 0.6 R production read | -0.909 | +0.000 | -100.00 RED |
| twist 0.8 R production read | -2.409 | +0.000 | -100.00 RED |
| twist 0.95 R production read | -3.672 | +0.000 | -100.00 RED |
| twist 0.6 R production vs AeroDyn effective | -0.976 | +0.000 | -100.00 RED |
| twist 0.8 R production vs AeroDyn effective | -2.541 | +0.000 | -100.00 RED |
| twist 0.95 R production vs AeroDyn effective | -3.847 | +0.000 | -100.00 RED |

## Integral means and flexible minus rigid (tools/l5tw_t5_report), T5 definitions

# L5 two-way T5 report (principal run `n20`)

- run `n20`: /scratch/leahk/eduardo.donestevez/l5_twoway/t27/n20_twscale0_kgu_false-11781411; t_end 60.00 s, 6000 windows, mesh 33091 nodes / 33138 elements, twist weights `skin_arc`, drift last/prev rev (%): power -0.000, thrust -0.000, torque -0.000

## vs OpenFAST SONATA (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.8152 | 15.3109 | +3.29 | PASS |
| n20 | thrust_MN | 2.4971 | 2.1843 | +14.32 | RED |
| n20 | torque_MNm | 19.9767 | 19.3399 | +3.29 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 17.351 | 15.035 | +15.40 | RED |
| n20 | tip_edge_m (tip node, |.|) | 1.604 | -1.567 | +2.37 | PASS |
| n20 | twist r/R 0.6 [deg] | 0.000 | -0.909 | -100.00 (+0.91 deg) | RED |
| n20 | twist r/R 0.8 [deg] | 0.000 | -2.409 | -100.00 (+2.41 deg) | RED |
| n20 | twist r/R 0.95 [deg] | 0.000 | -3.672 | -100.00 (+3.67 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -0.098 | -2.726 | +2.628 | -96.4 | RED |
| n20 | thrust_MN | +0.328 | -11.780 | +12.108 | -102.8 | RED |
| n20 | torque_MNm | -0.098 | -2.717 | +2.619 | -96.4 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## vs OpenFAST DECK (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.8152 | 15.3513 | +3.02 | PASS |
| n20 | thrust_MN | 2.4971 | 2.1857 | +14.25 | RED |
| n20 | torque_MNm | 19.9767 | 19.3908 | +3.02 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 17.351 | 14.583 | +18.98 | RED |
| n20 | tip_edge_m (tip node, |.|) | 1.604 | -1.324 | +21.13 | RED |
| n20 | twist r/R 0.6 [deg] | 0.000 | -1.040 | -100.00 (+1.04 deg) | RED |
| n20 | twist r/R 0.8 [deg] | 0.000 | -2.457 | -100.00 (+2.46 deg) | RED |
| n20 | twist r/R 0.95 [deg] | 0.000 | -3.570 | -100.00 (+3.57 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -0.098 | -2.469 | +2.371 | -96.0 | RED |
| n20 | thrust_MN | +0.328 | -11.723 | +12.052 | -102.8 | RED |
| n20 | torque_MNm | -0.098 | -2.461 | +2.362 | -96.0 | RED |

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
| tip flap m | -2.435 | +0.460 (-19 %) | -3.610 (+148 %) | -0.674 (+28 %) | +1.390 (-57 %) | -0.000 (+0 %) | -3.696 |
| tip edge m (|.|) | +0.032 | -0.064 (-196 %) | +0.194 (+599 %) | -0.024 (-73 %) | -0.075 (-230 %) | +0.000 (+0 %) | +0.198 |
| twist 0.6 R rigid-slab | -0.689 | -0.004 (+1 %) | -0.116 (+17 %) | -0.274 (+40 %) | -0.301 (+44 %) | +0.004 (-1 %) | -0.229 |
| twist 0.8 R rigid-slab | -0.399 | +0.007 (-2 %) | -0.145 (+36 %) | -0.492 (+124 %) | +0.209 (-52 %) | +0.023 (-6 %) | -0.398 |
| twist 0.95 R rigid-slab | +1.118 | +0.085 (+8 %) | -0.255 (-23 %) | -0.540 (-48 %) | +1.776 (+159 %) | +0.052 (+5 %) | -0.355 |

a step = value before - value after along OpenFAST -> BD nl (AeroDyn loads) -> BD nl (our loads) -> BD lin (our loads) -> shell (our loads) -> ours coupled
