# L5 two-way T5f: coned two-way measurement (K_G revolution-mean fix), common definitions

## Health: K_G trigger and stability

| run | last window s | windows | max disp last m | stable to 60 s | growth last/prev 5 s | K_G rebuilds (step: def_ratio) |
|---|---|---|---|---|---|---|
| n20 | 60.00 | 6000 | 14.426 | True | 0.9993 | 1: 0 |
| n30 | 60.00 | 6000 | 14.372 | True | 0.9994 | 1: 0 |

## Common definitions (blade frame): tip flap / edge at the reference axis z = 117, twist deg (mesh sense)

| quantity | OpenFAST | n20 ours | n20 rel % (S5)  | n30 ours | n30 rel % (S5) |
|---|---|---|---|---|---|
| tip flap m | +15.035 | +14.191 | -5.62 RED | +14.142 | -5.94 RED |
| tip edge m (|.|) | -1.567 | -1.435 | -8.43 RED | -1.434 | -8.46 RED |
| twist 0.6 R rigid-slab | -0.909 | -0.423 | -53.47 RED | -0.430 | -52.72 RED |
| twist 0.8 R rigid-slab | -2.409 | -2.362 | -1.94 PASS | -2.531 | +5.09 RED |
| twist 0.95 R rigid-slab | -3.672 | -5.017 | +36.65 RED | -5.284 | +43.91 RED |
| twist 0.6 R production read | -0.909 | -0.379 | -58.30 RED | -0.381 | -58.12 RED |
| twist 0.8 R production read | -2.409 | -2.144 | -10.96 RED | -2.028 | -15.78 RED |
| twist 0.95 R production read | -3.672 | -4.270 | +16.30 RED | -4.259 | +16.00 RED |
| twist 0.6 R production vs AeroDyn effective | -0.976 | -0.379 | -61.19 RED | -0.381 | -61.02 RED |
| twist 0.8 R production vs AeroDyn effective | -2.541 | -2.144 | -15.59 RED | -2.028 | -20.16 RED |
| twist 0.95 R production vs AeroDyn effective | -3.847 | -4.270 | +10.99 RED | -4.259 | +10.70 RED |

Mesh band N20 vs N30 (S6: 1 %, common definition): tip_flap +0.35 % CONVERGED; tip_edge +0.03 % CONVERGED; twist_0.6 -1.59 % NOT CONVERGED; twist_0.8 -6.69 % NOT CONVERGED; twist_0.95 -5.04 % NOT CONVERGED; twist_prod_0.6 -0.44 % CONVERGED; twist_prod_0.8 +5.72 % NOT CONVERGED; twist_prod_0.95 +0.26 % CONVERGED
production twist N20 - N30 [deg]: 0.6 R +0.002, 0.8 R -0.116, 0.95 R -0.011

## Integral means and flexible minus rigid (tools/l5tw_t5_report), T5 definitions

# L5 two-way T5 report (principal run `n20`)

- run `n20`: /scratch/leahk/eduardo.donestevez/l5_twoway/t24/n20_sv_tight60_kgu_false-11780239; t_end 60.00 s, 6000 windows, mesh 33091 nodes / 33138 elements, twist weights `skin_arc`, drift last/prev rev (%): power -0.000, thrust -0.000, torque -0.000
- run `n30`: /scratch/leahk/eduardo.donestevez/l5_twoway/t28/n30_sv_tight60_kgu_false-11781412; t_end 60.00 s, 6000 windows, mesh 70681 nodes / 70756 elements, twist weights `skin_arc`, drift last/prev rev (%): power +0.000, thrust +0.000, torque +0.000

## vs OpenFAST SONATA (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.3978 | 15.3109 | +0.57 | PASS |
| n20 | thrust_MN | 2.2361 | 2.1843 | +2.37 | PASS |
| n20 | torque_MNm | 19.4495 | 19.3399 | +0.57 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 14.095 | 15.035 | -6.25 | RED |
| n20 | tip_edge_m (tip node, |.|) | 1.439 | -1.567 | -8.12 | RED |
| n20 | twist r/R 0.6 [deg] | -0.379 | -0.909 | -58.30 (+0.53 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.144 | -2.409 | -10.96 (+0.26 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.270 | -3.672 | +16.30 (-0.60 deg) | RED |
| n30 | power_MW | 15.3929 | 15.3109 | +0.54 | PASS |
| n30 | thrust_MN | 2.2350 | 2.1843 | +2.32 | PASS |
| n30 | torque_MNm | 19.4433 | 19.3399 | +0.54 | PASS |
| n30 | tip_flap_m (tip node, |.|) | 14.044 | 15.035 | -6.59 | RED |
| n30 | tip_edge_m (tip node, |.|) | 1.438 | -1.567 | -8.20 | RED |
| n30 | twist r/R 0.6 [deg] | -0.381 | -0.909 | -58.12 (+0.53 deg) | RED |
| n30 | twist r/R 0.8 [deg] | -2.028 | -2.409 | -15.78 (+0.38 deg) | RED |
| n30 | twist r/R 0.95 [deg] | -4.259 | -3.672 | +16.00 (-0.59 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -2.735 | -2.726 | -0.009 | +0.3 | PASS |
| n20 | thrust_MN | -10.157 | -11.780 | +1.622 | -13.8 | RED |
| n20 | torque_MNm | -2.735 | -2.717 | -0.018 | +0.7 | PASS |
| n30 | power_MW | -2.765 | -2.726 | -0.039 | +1.4 | PASS |
| n30 | thrust_MN | -10.203 | -11.780 | +1.577 | -13.4 | RED |
| n30 | torque_MNm | -2.765 | -2.717 | -0.048 | +1.8 | PASS |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## vs OpenFAST DECK (flexible, last revolution to 60 s)

| run | quantity | ours | OpenFAST | rel % | S5 |
|---|---|---|---|---|---|
| n20 | power_MW | 15.3978 | 15.3513 | +0.30 | PASS |
| n20 | thrust_MN | 2.2361 | 2.1857 | +2.31 | PASS |
| n20 | torque_MNm | 19.4495 | 19.3908 | +0.30 | PASS |
| n20 | tip_flap_m (tip node, |.|) | 14.095 | 14.583 | -3.34 | PASS |
| n20 | tip_edge_m (tip node, |.|) | 1.439 | -1.324 | +8.71 | RED |
| n20 | twist r/R 0.6 [deg] | -0.379 | -1.040 | -63.58 (+0.66 deg) | RED |
| n20 | twist r/R 0.8 [deg] | -2.144 | -2.457 | -12.73 (+0.31 deg) | RED |
| n20 | twist r/R 0.95 [deg] | -4.270 | -3.570 | +19.62 (-0.70 deg) | RED |
| n30 | power_MW | 15.3929 | 15.3513 | +0.27 | PASS |
| n30 | thrust_MN | 2.2350 | 2.1857 | +2.26 | PASS |
| n30 | torque_MNm | 19.4433 | 19.3908 | +0.27 | PASS |
| n30 | tip_flap_m (tip node, |.|) | 14.044 | 14.583 | -3.69 | PASS |
| n30 | tip_edge_m (tip node, |.|) | 1.438 | -1.324 | +8.61 | RED |
| n30 | twist r/R 0.6 [deg] | -0.381 | -1.040 | -63.42 (+0.66 deg) | RED |
| n30 | twist r/R 0.8 [deg] | -2.028 | -2.457 | -17.45 (+0.43 deg) | RED |
| n30 | twist r/R 0.95 [deg] | -4.259 | -3.570 | +19.31 (-0.69 deg) | RED |

Flexible minus rigid (percent of rigid), ours vs OpenFAST:

| run | quantity | ours | OpenFAST | diff pp | delta rel % | S5 |
|---|---|---|---|---|---|---|
| n20 | power_MW | -2.735 | -2.469 | -0.265 | +10.7 | RED |
| n20 | thrust_MN | -10.157 | -11.723 | +1.566 | -13.4 | RED |
| n20 | torque_MNm | -2.735 | -2.461 | -0.274 | +11.1 | RED |
| n30 | power_MW | -2.765 | -2.469 | -0.296 | +12.0 | RED |
| n30 | thrust_MN | -10.203 | -11.723 | +1.521 | -13.0 | RED |
| n30 | torque_MNm | -2.765 | -2.461 | -0.305 | +12.4 | RED |

Our rigid vs OpenFAST rigid (%): power_MW +0.576, thrust_MN +0.524, torque_MNm +0.585

## mesh band (principal vs finest, S6: 1 %, deltas 0.2 pp)

- power_MW: {"rel_pct": 0.0315930580446544, "status": "CONVERGED"}
- thrust_MN: {"rel_pct": 0.05039254090339895, "status": "CONVERGED"}
- torque_MNm: {"rel_pct": 0.03159441152584819, "status": "CONVERGED"}
- tip_flap_m: {"rel_pct": 0.36391738658909656, "status": "CONVERGED"}
- tip_edge_m: {"rel_pct": 0.08950223451733574, "status": "CONVERGED"}
- delta_power_MW: {"pp": 0.030719372642773468, "status": "CONVERGED"}
- delta_thrust_MN: {"pp": 0.04525112923204766, "status": "CONVERGED"}
- delta_torque_MNm: {"pp": 0.03072068821744489, "status": "CONVERGED"}
- twist_deg: {"0.6": 0.0016628117229671724, "0.8": -0.11604834617943505, "0.95": -0.01124707998584018}

## Known sensitivities (quoted from the Log; every red above carries these, none is added by this report)

- twist load-introduction band (L10, L12): changing the shell twist to BeamDyn phi_z moves the two-way delta by torque(=power) / thrust +0.945 / -0.462 pp (wall-flow shell) and -0.618 / -2.684 pp (min-norm shell) vs SONATA; r/R 0.6-0.95 carries >= 76 % of the torque effect; wall-flow and min-norm shells differ by 1.40 pp torque (the L12 band: this run's n20wf - n20).
- mesh band of the twist read (L7): wall-flow deltas 0.26 pp torque / 0.42 pp thrust over N20-N26 (not converged); min-norm deltas <= 0.10 pp torque; twist at r/R 0.95 N20-N30 0.06 deg min-norm, 0.18 deg wall-flow.
- geometric nonlinearity (L11, L13): BeamDyn nl - lin in the force channel at r/R 0.6 / 0.8 / 0.95 = -0.38 / -0.69 / -0.78 deg (tip flap -0.82 m at N8); absent from the linear shell solve; the TL shell path does not reach rated (L13, L15, L16).
- model-form edge (L9): shell tip edge 5.3-5.9 % stiffer than SONATA BeamDyn (+11.95 % vs the deck BeamDyn); tip flap -3.99 % vs SONATA (pass); twist r/R 0.95 vs SONATA +3.45 % (min-norm), shell twist ~0 inboard of r/R 0.6 where BeamDyn has -0.2 to -0.8 deg.
- OpenFAST input (L3): SONATA vs deck BeamDyn blade: delta flex-rigid 0.26 pp torque; tip flap +3.1 %, edge +18.3 %, tip rotation +7.6 %.
- BEM feedback channels (L4, L8): our BEM with the flap channel gets thrust -11.33 / torque -2.69 vs OpenFAST -11.72 / -2.49 on the same OpenFAST field; AeroDyn's channel torque effect is 1/0.7 of ours (cause not isolated); edge/sweep not fed (sign disagreement, L4).
- Zhou et al. 2025 (cone = tilt = 0, 7.55 rpm): rigid 16.11 MW / 2.53 MN, flexible 14.76 MW / 2.20 MN, tip flap 13.86 m, edge -1.22 m, torsion -3.60 deg: NOT compared (different operating configuration, -6/-4 vs 0/0 is +2.44 % torque, L4); no 0/0 two-way case was run in T5.

