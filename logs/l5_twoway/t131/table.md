# L5 T131: Zhou et al. 2025 rows Z1 - Z9 (T71 README 2, unchanged) on the corrected mesher, flat_cut read

Pre-set `logs/l5_twoway/t131/README.md` rev1 d34c05136c39b97d. Z1 - Z6 in CCBlade's integral (T71's definition, not the nodal one). Class = T71's own rule: 5 % (S5) and the spread of Zhou's two codes for Z1 - Z4, Z7 - Z9; Z5 / Z6 by gap in pp, resolved above 0.2 pp, no PASS / RED. Two meshes are a difference, not a convergence proof (README 2).

- zhou_n20 (N20): read; run `/scratch/leahk/eduardo.donestevez/l5_twoway/t131/zhou_n20-11800873`; mesh [33091, 33138]; health PASS against t126_ref_11790528, t71_ref_t32_11782182; root-search failures: recorded, none; estimator line: BEM twist estimator flat_cut: 52 of 53 strips; fallback strips [0]; tip strip fed by flat_cut
- zhou_n30 (N30): run not finished (job 11800874: RUNNING|0:0)

| row | Zhou (ALM-GEBT) | T71 stored (rel %, class) | N20 | N20 vs Zhou % / gap pp | N20 class | N20 - T71 | N30 | N30 vs Zhou % / gap pp | N30 class | N30 - T71 | N30 - N20 | S6 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Z1 thrust MN, rigid twin (T71) | +2.5300 | +2.5445 (+0.57, PASS) | +2.5445 | +0.57 | PASS | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z2 power MW, rigid twin | +16.1100 | +16.3957 (+1.77, PASS) | +16.3957 | +1.77 | PASS | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z3 thrust MN, flexible (last-revolution mean) | +2.2000 | +2.2508 (+2.31, PASS) | +2.2575 | +2.62 | PASS | +0.0068 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z4 power MW, flexible | +14.7600 | +15.2730 (+3.48, PASS) | +15.2920 | +3.60 | PASS | +0.0190 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z5 flex-minus-rigid thrust % of rigid | -13.0435 | -11.5427 (+1.501 pp, resolved gap (> 0.2 pp), to explain) | -11.2768 | +1.767 pp | resolved gap (> 0.2 pp), to explain | +0.2659 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z6 flex-minus-rigid power % of rigid | -8.3799 | -6.8471 (+1.533 pp, resolved gap (> 0.2 pp), to explain) | -6.7315 | +1.648 pp | resolved gap (> 0.2 pp), to explain | +0.1157 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z7 tip flap m, BeamDyn-like axis read z 117 | +13.8600 (+14.10) | +13.7782 (-0.59, PASS; inside the reference's own spread) | +13.8440 | -0.12 | PASS; inside the reference's own spread | +0.0658 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z7d (diag) tip flap m, tip node (csv Tip Disp Y) | +13.8600 (+14.10) | +13.7820 (-0.56, PASS; inside the reference's own spread) | +13.8478 | -0.09 | PASS; inside the reference's own spread | +0.0658 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z8 tip edge m, axis read z 117 (BD frame) | -1.2200 (-1.27) | -1.3919 (+14.09, RED; outside the reference's own spread) | -1.3967 | +14.48 | RED; outside the reference's own spread | -0.0048 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z8d (diag) tip edge m, tip node (csv Tip Disp X, sign flipped) | -1.2200 (-1.27) | -1.4062 (+15.27, RED; outside the reference's own spread) | -1.4109 | +15.65 | RED; outside the reference's own spread | -0.0046 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z9a tip torsion deg, production tip strip (r 120.97) | -3.6000 (-3.77) | -3.7636 (+4.55, PASS; inside the reference's own spread) | -3.6259 | +0.72 | PASS; inside the reference's own spread | +0.1377 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z9b tip torsion deg, rigid-slab, extrapolated to z 117 | -3.6000 (-3.77) | -3.3320 (-7.45, RED; outside the reference's own spread) | -3.2175 | -10.62 | RED; outside the reference's own spread | +0.1144 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z9c tip torsion deg, rigid-slab, last slab (no extrapolation) | -3.6000 (-3.77) | -3.3156 (-7.90, RED; outside the reference's own spread) | -3.2049 | -10.98 | RED; outside the reference's own spread | +0.1108 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |

## Prediction of the pre-set (README 3)

- zhou_n20: **HIT**; Z1 predicted PASS, measured PASS (rel +0.57 %); Z2 predicted PASS, measured PASS (rel +1.77 %); Z3 predicted PASS, measured PASS (rel +2.62 %); Z4 predicted PASS, measured PASS (rel +3.60 %); Z7 predicted PASS, measured PASS (rel -0.12 %); Z8 predicted RED, measured RED (rel +14.48 %); Z5 predicted 1.9, measured +1.767 pp (miss -0.133 pp); Z6 predicted 1.7, measured +1.648 pp (miss -0.052 pp)

## Z9a: the estimator that fed the BEM, and the ring read of the same field beside it (information, no class)

- zhou_n20: Z9a -3.6259 deg, fed by **flat_cut** (per-window csv, last revolution); ring read of the 54 - 60 s snapshot-mean field -3.6469 deg; flat_cut re-read of that field -3.6291 deg; ring - flat_cut -0.0178 deg; csv minus the re-read of the feeding estimator +0.0032 deg
