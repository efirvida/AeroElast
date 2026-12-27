# L5 two-way T5f: coned two-way measurement (K_G revolution-mean fix), common definitions

## Health: K_G trigger and stability

| run | last window s | windows | max disp last m | stable to 60 s | growth last/prev 5 s | K_G rebuilds (step: def_ratio) |
|---|---|---|---|---|---|---|
| n20 | 60.00 | 6000 | 14.418 | True | 0.9994 | 1: 0 |

## Common definitions (blade frame): tip flap / edge at the reference axis z = 117, twist deg (mesh sense)

| quantity | OpenFAST | n20 ours | n20 rel % (S5) |
|---|---|---|---|
| tip flap m | +15.035 | +14.183 | -5.67 RED |
| tip edge m (|.|) | -1.567 | -1.434 | -8.48 RED |
| twist 0.6 R rigid-slab | -0.909 | -0.423 | -53.39 RED |
| twist 0.8 R rigid-slab | -2.409 | -2.363 | -1.88 PASS |
| twist 0.95 R rigid-slab | -3.672 | -5.019 | +36.70 RED |
| twist 0.6 R production read | -0.909 | -0.380 | -58.22 RED |
| twist 0.8 R production read | -2.409 | -2.146 | -10.91 RED |
| twist 0.95 R production read | -3.672 | -4.268 | +16.24 RED |
| twist 0.6 R production vs AeroDyn effective | -0.976 | -0.380 | -61.12 RED |
| twist 0.8 R production vs AeroDyn effective | -2.541 | -2.146 | -15.54 RED |
| twist 0.95 R production vs AeroDyn effective | -3.847 | -4.268 | +10.93 RED |

## Integral means and flexible minus rigid (tools/l5tw_t5_report), T5 definitions

# L5 two-way T5 report (principal run `n20`)

- run `n20`: /scratch/leahk/eduardo.donestevez/l5_twoway/t24/n20_sv_kgu0-11779467; t_end 60.00 s, 6000 windows, mesh 33091 nodes / 33138 elements, twist weights `skin_arc`, drift last/prev rev (%): power +0.000, thrust +0.000, torque +0.000

## vs OpenFAST SONATA (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.3926 | 15.3109 | +0.53 | PASS |
| n20 | thrust_MN | 2.2358 | 2.1843 | +2.36 | PASS |
| n20 | torque_MNm | 19.4430 | 19.3399 | +0.53 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 14.088 | 15.035 | -6.30 | RED |
| n20 | tip_edge_m (tip node, |.|) | 1.439 | -1.567 | -8.17 | RED |
| n20 | twist r/R 0.6 [deg] | -0.380 | -0.909 | -58.22 (+0.53 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.146 | -2.409 | -10.91 (+0.26 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.268 | -3.672 | +16.24 (-0.60 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -2.767 | -2.726 | -0.041 | +1.5 | PASS |
| n20 | thrust_MN | -10.172 | -11.780 | +1.608 | -13.6 | RED |
| n20 | torque_MNm | -2.767 | -2.717 | -0.050 | +1.9 | PASS |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## vs OpenFAST DECK (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.3926 | 15.3513 | +0.27 | PASS |
| n20 | thrust_MN | 2.2358 | 2.1857 | +2.29 | PASS |
| n20 | torque_MNm | 19.4430 | 19.3908 | +0.27 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 14.088 | 14.583 | -3.39 | PASS |
| n20 | tip_edge_m (tip node, |.|) | 1.439 | -1.324 | +8.65 | RED |
| n20 | twist r/R 0.6 [deg] | -0.380 | -1.040 | -63.51 (+0.66 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.146 | -2.457 | -12.67 (+0.31 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.268 | -3.570 | +19.56 (-0.70 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -2.767 | -2.469 | -0.298 | +12.1 | RED |
| n20 | thrust_MN | -10.172 | -11.723 | +1.551 | -13.2 | RED |
| n20 | torque_MNm | -2.767 | -2.461 | -0.307 | +12.5 | RED |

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
| tip flap m | +0.852 | +0.460 (+54 %) | -0.408 (-48 %) | -0.337 (-40 %) | +1.137 (+133 %) | -0.000 (-0 %) | -0.409 |
| tip edge m (|.|) | -0.133 | -0.064 (+48 %) | +0.034 (-25 %) | -0.037 (+28 %) | -0.066 (+50 %) | +0.000 (-0 %) | +0.032 |
| twist 0.6 R rigid-slab | -0.485 | -0.004 (+1 %) | -0.011 (+2 %) | -0.246 (+51 %) | -0.229 (+47 %) | +0.004 (-1 %) | -0.025 |
| twist 0.8 R rigid-slab | -0.045 | +0.007 (-15 %) | -0.006 (+12 %) | -0.408 (+899 %) | +0.341 (-752 %) | +0.020 (-44 %) | -0.042 |
| twist 0.95 R rigid-slab | +1.348 | +0.085 (+6 %) | +0.032 (+2 %) | -0.464 (-34 %) | +1.667 (+124 %) | +0.027 (+2 %) | -0.101 |

a step = value before - value after along OpenFAST -> BD nl (AeroDyn loads) -> BD nl (our loads) -> BD lin (our loads) -> shell (our loads) -> ours coupled
