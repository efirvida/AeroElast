# L5 T131: Zhou et al. 2025 rows Z1 - Z9 (T71 README 2, unchanged) on the corrected mesher, ring read [STAND-IN: T71's run 11792251, dry validation, NOT a T131 result]

Pre-set `logs/l5_twoway/t131/README.md` rev1 d34c05136c39b97d. Z1 - Z6 in CCBlade's integral (T71's definition, not the nodal one). Class = T71's own rule: 5 % (S5) and the spread of Zhou's two codes for Z1 - Z4, Z7 - Z9; Z5 / Z6 by gap in pp, resolved above 0.2 pp, no PASS / RED. Two meshes are a difference, not a convergence proof (README 2).

- zhou_n20 (N20): read; run `/scratch/leahk/eduardo.donestevez/l5_twoway/t71/n20_zhou00_grav_t71_kgu_false-11792251`; mesh [33091, 33138]; health PASS against t126_ref_11790528, t71_ref_t32_11782182; root-search failures: recorded, none; estimator line: None; fallback strips []; tip strip fed by ring
- zhou_n30 (N30): run not finished (job none: no stand-in run)

| row | Zhou (ALM-GEBT) | T71 stored (rel %, class) | N20 | N20 vs Zhou % / gap pp | N20 class | N20 - T71 | N30 | N30 vs Zhou % / gap pp | N30 class | N30 - T71 | N30 - N20 | S6 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Z1 thrust MN, rigid twin (T71) | +2.5300 | +2.5445 (+0.57, PASS) | +2.5445 | +0.57 | PASS | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z2 power MW, rigid twin | +16.1100 | +16.3957 (+1.77, PASS) | +16.3957 | +1.77 | PASS | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z3 thrust MN, flexible (last-revolution mean) | +2.2000 | +2.2508 (+2.31, PASS) | +2.2508 | +2.31 | PASS | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z4 power MW, flexible | +14.7600 | +15.2730 (+3.48, PASS) | +15.2730 | +3.48 | PASS | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z5 flex-minus-rigid thrust % of rigid | -13.0435 | -11.5427 (+1.501 pp, resolved gap (> 0.2 pp), to explain) | -11.5427 | +1.501 pp | resolved gap (> 0.2 pp), to explain | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z6 flex-minus-rigid power % of rigid | -8.3799 | -6.8471 (+1.533 pp, resolved gap (> 0.2 pp), to explain) | -6.8471 | +1.533 pp | resolved gap (> 0.2 pp), to explain | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z7 tip flap m, BeamDyn-like axis read z 117 | +13.8600 (+14.10) | +13.7782 (-0.59, PASS; inside the reference's own spread) | +13.7782 | -0.59 | PASS; inside the reference's own spread | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z7d (diag) tip flap m, tip node (csv Tip Disp Y) | +13.8600 (+14.10) | +13.7820 (-0.56, PASS; inside the reference's own spread) | +13.7820 | -0.56 | PASS; inside the reference's own spread | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z8 tip edge m, axis read z 117 (BD frame) | -1.2200 (-1.27) | -1.3919 (+14.09, RED; outside the reference's own spread) | -1.3919 | +14.09 | RED; outside the reference's own spread | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z8d (diag) tip edge m, tip node (csv Tip Disp X, sign flipped) | -1.2200 (-1.27) | -1.4062 (+15.27, RED; outside the reference's own spread) | -1.4062 | +15.27 | RED; outside the reference's own spread | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z9a tip torsion deg, production tip strip (r 120.97) | -3.6000 (-3.77) | -3.7636 (+4.55, PASS; inside the reference's own spread) | -3.7636 | +4.55 | PASS; inside the reference's own spread | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z9b tip torsion deg, rigid-slab, extrapolated to z 117 | -3.6000 (-3.77) | -3.3320 (-7.45, RED; outside the reference's own spread) | -3.3320 | -7.45 | RED; outside the reference's own spread | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |
| Z9c tip torsion deg, rigid-slab, last slab (no extrapolation) | -3.6000 (-3.77) | -3.3156 (-7.90, RED; outside the reference's own spread) | -3.3156 | -7.90 | RED; outside the reference's own spread | +0.0000 | run not finished | run not finished | run not finished | run not finished |  | needs both meshes |

## Prediction of the pre-set (README 3)

- zhou_n20: **MISS**; Z1 predicted PASS, measured PASS (rel +0.57 %); Z2 predicted PASS, measured PASS (rel +1.77 %); Z3 predicted PASS, measured PASS (rel +2.31 %); Z4 predicted PASS, measured PASS (rel +3.48 %); Z7 predicted PASS, measured PASS (rel -0.59 %); Z8 predicted RED, measured RED (rel +14.09 %); Z5 predicted 1.9, measured +1.501 pp (miss -0.399 pp) MISS; Z6 predicted 1.7, measured +1.533 pp (miss -0.167 pp)

## Z9a: the estimator that fed the BEM, and the ring read of the same field beside it (information, no class)

- zhou_n20: Z9a -3.7636 deg, fed by **ring** (per-window csv, last revolution); not read: the field's nodes are not the participant's (max distance 0.00109 m)

Stand-in identity against `logs/l5_twoway/t71/zhou.json`: largest relative difference 0 (row Z1), classes equal True: PASS at 1e-09.
