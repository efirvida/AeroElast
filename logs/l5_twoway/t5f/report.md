# L5 two-way T5f: coned two-way measurement (K_G revolution-mean fix), common definitions

## Health: K_G trigger and stability

| run | last window s | windows | max disp last m | stable to 60 s | growth last/prev 5 s | K_G rebuilds (step: def_ratio) |
|---|---|---|---|---|---|---|
| n20 | 60.00 | 6000 | 14.389 | True | 1.0000 | 1: 1.347e-05, 557: 0.01002 |
| n30 | 60.00 | 6000 | 14.325 | True | 1.0000 | 1: 1.065e-05, 559: 0.01001 |

## Common definitions (blade frame): tip flap / edge at the reference axis z = 117, twist deg (mesh sense)

| quantity | OpenFAST | n20 ours | n20 rel % (S5)  | n30 ours | n30 rel % (S5) |
|---|---|---|---|---|---|
| tip flap m | +15.035 | +14.102 | -6.21 RED | +14.054 | -6.53 RED |
| tip edge m (|.|) | -1.567 | -1.422 | -9.21 RED | -1.415 | -9.65 RED |
| twist 0.6 R rigid-slab | -0.909 | -0.426 | -53.11 RED | -0.433 | -52.39 RED |
| twist 0.8 R rigid-slab | -2.409 | -2.391 | -0.71 PASS | -2.618 | +8.69 RED |
| twist 0.95 R rigid-slab | -3.672 | -5.403 | +47.14 RED | -5.867 | +59.80 RED |
| twist 0.6 R production read | -0.909 | -0.382 | -57.93 RED | -0.384 | -57.77 RED |
| twist 0.8 R production read | -2.409 | -2.169 | -9.94 RED | -2.035 | -15.51 RED |
| twist 0.95 R production read | -3.672 | -4.303 | +17.19 RED | -4.319 | +17.64 RED |
| twist 0.6 R production vs AeroDyn effective | -0.976 | -0.382 | -60.85 RED | -0.384 | -60.70 RED |
| twist 0.8 R production vs AeroDyn effective | -2.541 | -2.169 | -14.62 RED | -2.035 | -19.90 RED |
| twist 0.95 R production vs AeroDyn effective | -3.847 | -4.303 | +11.83 RED | -4.319 | +12.27 RED |

Mesh band N20 vs N30 (S6: 1 %, common definition): tip_flap +0.34 % CONVERGED; tip_edge +0.48 % CONVERGED; twist_0.6 -1.51 % NOT CONVERGED; twist_0.8 -8.64 % NOT CONVERGED; twist_0.95 -7.92 % NOT CONVERGED; twist_prod_0.6 -0.38 % CONVERGED; twist_prod_0.8 +6.59 % NOT CONVERGED; twist_prod_0.95 -0.39 % CONVERGED
production twist N20 - N30 [deg]: 0.6 R +0.001, 0.8 R -0.134, 0.95 R +0.017

## Integral means and flexible minus rigid (tools/l5tw_t5_report), T5 definitions

# L5 two-way T5 report (principal run `n20`)

- run `n20`: /scratch/leahk/eduardo.donestevez/l5_twoway/t5f/n20-11774343; t_end 60.00 s, 6000 windows, mesh 33091 nodes / 33119 elements, twist weights `skin_arc`, drift last/prev rev (%): power -0.000, thrust -0.000, torque -0.000
- run `n30`: /scratch/leahk/eduardo.donestevez/l5_twoway/t5f/n30-11774344; t_end 60.00 s, 6000 windows, mesh 70681 nodes / 70722 elements, twist weights `skin_arc`, drift last/prev rev (%): power -0.000, thrust -0.000, torque -0.000

## vs OpenFAST SONATA (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.3456 | 15.3109 | +0.23 | PASS |
| n20 | thrust_MN | 2.2265 | 2.1843 | +1.93 | PASS |
| n20 | torque_MNm | 19.3835 | 19.3399 | +0.23 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 14.016 | 15.035 | -6.78 | RED |
| n20 | tip_edge_m (tip node, |.|) | 1.426 | -1.567 | -8.97 | RED |
| n20 | twist r/R 0.6 [deg] | -0.382 | -0.909 | -57.93 (+0.53 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.169 | -2.409 | -9.94 (+0.24 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.303 | -3.672 | +17.19 (-0.63 deg) | RED |
| n30 | power_MW | 15.3378 | 15.3109 | +0.18 | PASS |
| n30 | thrust_MN | 2.2249 | 2.1843 | +1.86 | PASS |
| n30 | torque_MNm | 19.3737 | 19.3399 | +0.17 | PASS |
| n30 | tip_flap_m (tip node, |.|) | 13.954 | 15.035 | -7.19 | RED |
| n30 | tip_edge_m (tip node, |.|) | 1.424 | -1.567 | -9.11 | RED |
| n30 | twist r/R 0.6 [deg] | -0.384 | -0.909 | -57.77 (+0.52 deg) | RED |
| n30 | twist r/R 0.8 [deg] | -2.035 | -2.409 | -15.51 (+0.37 deg) | RED |
| n30 | twist r/R 0.95 [deg] | -4.319 | -3.672 | +17.64 (-0.65 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -3.065 | -2.726 | -0.339 | +12.4 | RED |
| n20 | thrust_MN | -10.546 | -11.780 | +1.234 | -10.5 | RED |
| n20 | torque_MNm | -3.065 | -2.717 | -0.348 | +12.8 | RED |
| n30 | power_MW | -3.114 | -2.726 | -0.388 | +14.2 | RED |
| n30 | thrust_MN | -10.610 | -11.780 | +1.170 | -9.9 | RED |
| n30 | torque_MNm | -3.114 | -2.717 | -0.397 | +14.6 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## vs OpenFAST DECK (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.3456 | 15.3513 | -0.04 | PASS |
| n20 | thrust_MN | 2.2265 | 2.1857 | +1.86 | PASS |
| n20 | torque_MNm | 19.3835 | 19.3908 | -0.04 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 14.016 | 14.583 | -3.89 | PASS |
| n20 | tip_edge_m (tip node, |.|) | 1.426 | -1.324 | +7.71 | RED |
| n20 | twist r/R 0.6 [deg] | -0.382 | -1.040 | -63.26 (+0.66 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.169 | -2.457 | -11.73 (+0.29 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.303 | -3.570 | +20.53 (-0.73 deg) | RED |
| n30 | power_MW | 15.3378 | 15.3513 | -0.09 | PASS |
| n30 | thrust_MN | 2.2249 | 2.1857 | +1.79 | PASS |
| n30 | torque_MNm | 19.3737 | 19.3908 | -0.09 | PASS |
| n30 | tip_flap_m (tip node, |.|) | 13.954 | 14.583 | -4.31 | PASS |
| n30 | tip_edge_m (tip node, |.|) | 1.424 | -1.324 | +7.54 | RED |
| n30 | twist r/R 0.6 [deg] | -0.384 | -1.040 | -63.12 (+0.66 deg) | RED |
| n30 | twist r/R 0.8 [deg] | -2.035 | -2.457 | -17.18 (+0.42 deg) | RED |
| n30 | twist r/R 0.95 [deg] | -4.319 | -3.570 | +21.00 (-0.75 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -3.065 | -2.469 | -0.595 | +24.1 | RED |
| n20 | thrust_MN | -10.546 | -11.723 | +1.177 | -10.0 | RED |
| n20 | torque_MNm | -3.065 | -2.461 | -0.604 | +24.6 | RED |
| n30 | power_MW | -3.114 | -2.469 | -0.644 | +26.1 | RED |
| n30 | thrust_MN | -10.610 | -11.723 | +1.114 | -9.5 | RED |
| n30 | torque_MNm | -3.114 | -2.461 | -0.653 | +26.5 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## mesh band (principal vs finest, S6: 1 %, deltas 0.2 pp)

- power_MW: {"rel_pct": 0.05060071975033775, "status": "CONVERGED"}
- thrust_MN: {"rel_pct": 0.07104981856651538, "status": "CONVERGED"}
- torque_MNm: {"rel_pct": 0.050600049580329376, "status": "CONVERGED"}
- tip_flap_m: {"rel_pct": 0.44040181738318473, "status": "CONVERGED"}
- tip_edge_m: {"rel_pct": 0.15204734591391933, "status": "CONVERGED"}
- delta_power_MW: {"pp": 0.049025136938785074, "status": "CONVERGED"}
- delta_thrust_MN: {"pp": 0.06351170352035851, "status": "CONVERGED"}
- delta_torque_MNm: {"pp": 0.04902448812427185, "status": "CONVERGED"}
- twist_deg: {"0.6": 0.0014547759538436345, "0.8": -0.13403964457902795, "0.95": 0.0167972632400728}

## Known sensitivities (quoted from the Log; every red above carries these, none is added by this report)

- twist load-introduction band (L10, L12): changing the shell twist to BeamDyn phi_z moves the two-way delta by torque(=power) / thrust +0.945 / -0.462 pp (wall-flow shell) and -0.618 / -2.684 pp (min-norm shell) vs SONATA; r/R 0.6-0.95 carries >= 76 % of the torque effect; wall-flow and min-norm shells differ by 1.40 pp torque (the L12 band: this run's n20wf - n20).
- mesh band of the twist read (L7): wall-flow deltas 0.26 pp torque / 0.42 pp thrust over N20-N26 (not converged); min-norm deltas <= 0.10 pp torque; twist at r/R 0.95 N20-N30 0.06 deg min-norm, 0.18 deg wall-flow.
- geometric nonlinearity (L11, L13): BeamDyn nl - lin in the force channel at r/R 0.6 / 0.8 / 0.95 = -0.38 / -0.69 / -0.78 deg (tip flap -0.82 m at N8); absent from the linear shell solve; the TL shell path does not reach rated (L13, L15, L16).
- model-form edge (L9): shell tip edge 5.3-5.9 % stiffer than SONATA BeamDyn (+11.95 % vs the deck BeamDyn); tip flap -3.99 % vs SONATA (pass); twist r/R 0.95 vs SONATA +3.45 % (min-norm), shell twist ~0 inboard of r/R 0.6 where BeamDyn has -0.2 to -0.8 deg.
- OpenFAST input (L3): SONATA vs deck BeamDyn blade: delta flex-rigid 0.26 pp torque; tip flap +3.1 %, edge +18.3 %, tip rotation +7.6 %.
- BEM feedback channels (L4, L8): our BEM with the flap channel gets thrust -11.33 / torque -2.69 vs OpenFAST -11.72 / -2.49 on the same OpenFAST field; AeroDyn's channel torque effect is 1/0.7 of ours (cause not isolated); edge/sweep not fed (sign disagreement, L4).
- Zhou et al. 2025 (cone = tilt = 0, 7.55 rpm): rigid 16.11 MW / 2.53 MN, flexible 14.76 MW / 2.20 MN, tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg: NOT compared (different operating configuration, -6/-4 vs 0/0 is +2.44 % torque, L4); no 0/0 two-way case was run in T5.


## T5e: the K_G revolution-mean fix on the STRAIGHT configuration (bem.cone_structure unset), same mesh and reads

- `fix30`: coupling mesh 70681 nodes / 70722 elements; last window 60.00 s, stable to 60 s True (growth last/prev 5 s 1.0000), K_G rebuilds step 1 def_ratio 3.201e-05, step 136 def_ratio 0.01007
  means: power 15.5736 MW, thrust 2.2845 MN, torque 19.6715 MN m; tip flap (rotor-frame Y) 13.978 m, edge 1.433 m; twist 0.6/0.8/0.95 R -0.222/-1.693/-3.675 deg; common read flap 13.982, edge -1.425 m
  vs OpenFAST SONATA: power_MW +1.72 % PASS, thrust_MN +4.59 % PASS, torque_MNm +1.71 % PASS
  fixed minus T5 n20 (L27, K_G from the start-up transient, same straight configuration): power_MW +0.395 %, thrust_MN +0.726 %, torque_MNm +0.395 %
  fixed minus T5 n30 (L27, K_G from the start-up transient, same straight configuration): power_MW +0.896 %, thrust_MN +1.888 %, torque_MNm +0.896 %

## Updated L29 chain on the coned end point (N20): OpenFAST - ours

| quantity | gap | ref_closure | load | nonlinearity | structure | ours_closure | load on the shell |
|---|---|---|---|---|---|---|---|
| tip flap m | +0.934 | +0.460 (+49 %) | -0.315 (-34 %) | -0.330 (-35 %) | +1.127 (+121 %) | -0.008 (-1 %) | -0.319 |
| tip edge m (|.|) | -0.144 | -0.064 (+44 %) | +0.026 (-18 %) | -0.038 (+26 %) | -0.067 (+46 %) | -0.002 (+2 %) | +0.024 |
| twist 0.6 R rigid-slab | -0.483 | -0.004 (+1 %) | -0.007 (+2 %) | -0.244 (+51 %) | -0.228 (+47 %) | +0.001 (-0 %) | -0.017 |
| twist 0.8 R rigid-slab | -0.017 | +0.007 (-40 %) | -0.002 (+9 %) | -0.404 (+2368 %) | +0.339 (-1991 %) | +0.042 (-246 %) | -0.030 |
| twist 0.95 R rigid-slab | +1.731 | +0.085 (+5 %) | +0.039 (+2 %) | -0.461 (-27 %) | +1.677 (+97 %) | +0.390 (+23 %) | -0.078 |

a step = value before - value after along OpenFAST -> BD nl (AeroDyn loads) -> BD nl (our loads) -> BD lin (our loads) -> shell (our loads) -> ours coupled
