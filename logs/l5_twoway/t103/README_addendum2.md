# T103 PRE-SET addendum 2 (written 2026-12-22 after the FIRST pass of the table, BEFORE the corrected cells were computed; `addendum2_sha256.txt`). README.md and addendum 1 are not edited.

## 1. What the first pass gave (read, disclosed; kept as `table_n20_pass1.json`, `table_n20_pass1.out`)

Replay `replay_n20.json` (job on the login node, 207 s, import proof printed, snapshot `snap60`). Gates of addendum 1 section 7, as pre-set:

| gate | result |
|---|---|
| G-same (BEM loads equal in both modes) | PASS (0.0) |
| G-R (nodal replay = `t80b.json`, D1 / D3, dead / follower) | PASS (1.2e-13 pp) |
| G-N0 (nodal at `X` = strip wrench at the reference AC points) | PASS (2e-16 relative, all four cells) |
| G-M0 rigid (Mp term formula vs stored nodal) | PASS (1e-13) |
| **G-M0 flexible** | **FAILED**: 19 041 N m (formula, axis b) against 16 829 N m (stored nodal, dead), 13.1 % (limit 3 %) |
| **G-dir** (C-family direction step vs nodal follower - dead) | **FAILED**: +1.557 against +1.895 pp (error 0.338 pp, limit 0.15) |
| **G-grid** (C on the AeroDyn grid against own strips) | **FAILED**: -4.0475 against -3.7851 (0.262 pp, limit 0.03) |
| G-AD (C of AeroDyn's own loads = `rebuild.json`) | PASS (4e-14) |
| G-D1 (AeroDyn node loads: `Fz / Fx = -tan(theta)`, no radial `Tp`) | PASS (6e-8 flexible, 2e-8 rigid): the reading of `AeroDyn.f90:3880-3889`, `4121-4123` is confirmed on the data |
| G-AC (shell AC points on the BEM presweep line, limit 0.05 m) | **FAILED**: max 0.52 m; `st.sweep` is 0.0 at EVERY strip |

First-pass cells (own strips, CCBlade weights, positions = the handed sweep only; D1 = D2 in pp): N0 -4.3574, C0 -4.7821, C1 -3.2249, C2 -3.7851, C3 (AeroDyn grid) -4.0475, AeroDyn(C) -3.5821; nodal follower -2.4626; nodal at the reference positions `X`: dead -3.9765, follower -3.6574;
root axial force dead +36.62 kN, follower -81.32 kN; moment shares (rigid axis b 0.2875 %, axis kappa 0.4582 %; flexible follower axis kappa -0.1157 %).
By the pre-set of addendum 1 the numbers guarded by a failed gate (the own-grid cells and the terms built from them) are NOT read as results; they are quoted above only so that the order of discovery is on the record.

## 2. The diagnosis (reasoned from two arrays, then written here; the numbers below were read AFTER the first pass and are post hoc)

(a) `logs/l5_twoway/t103/replay_n20.json` `reference.sweep` (`st.sweep`, the presweep CCBlade is handed as the reference line) is 0.0 at every strip; `reference.centroid - reference.ac_offset` is the shell's AC point, whose tangential coordinate `x_AC` is +0.44 .. +0.14 m.
(b) AeroDyn's twin reference line (`rebuild.json` `geometry.rigid.pos_p[:, 1]` = the deck's `BlSwpAC`, the line the AeroDyn nodes sit on) equals `-x_AC` of the shell (p y = -shell x) to **1e-3 m at every strip with r > 38 m** and differs by up to 0.39 m inboard of it
(strip 5, r = 15.9 m: deck -0.135 against -0.521; strip 10: 0.098). So the shell applies the load at the AC line, AeroDyn applies it at the AC line (the deck's sweep column IS that line), and CCBlade's geometry, which the first-pass C cells used for positions, has no AC line.
(c) The first-pass C cells therefore put the radial force (`F_z`, the term `y F_z`) at the wrong tangential offset by the AC line (-0.14 .. -0.44 m): a missing seventh difference. It enters `y F_z` for both states; it cancels in D for the dead direction (rigid and flexible radial forces of the same sign) and does not for the follower
(`F_z` changes sign along the blade), which is the sign of the miss of G-dir (the C-family step 1.557 against the nodal 1.895). It also moves the own-grid cells by the same terms and so the comparison with the AeroDyn grid (G-grid), whose geometry has the AC line.
(d) G-M0 flexible is not about positions (the moment term `Mp w sin(b)` has none): the nodal moment term of the flexible blade is the realised COUPLE of nodal forces at `X + U`, whose arms have rotated with the section; 2 212 N m per blade = 0.035 pp of D is the difference between the strip-level couple and the nodal one,
i.e. a part of the arm term of the nodal definition, not an error of the C family. The gate was set at 3 % without that argument; it stays FAILED as pre-set, and I read through it (below) because the term it moves is 0.035 pp, one sixth of the resolution.

## 3. The correction, and what is pre-set about it (before any corrected cell)

1. Positions of the own-grid C cells: `y = -x_AC + handed sweep` (the AC line plus the edge increment; the handed sweep is `0 + edge`), `z`, `x` as before (`handed r`, `handed prebend`). Variants reported beside, not primary: `axis` (the first pass) and `deck` (AeroDyn's deck line plus the edge, resampled to the strips): their spread is the size of the AC-line question.
2. Everything else is as addendum 1: same cells (C0, C1, C2, C3), same gates and limits (G-dir 0.15 pp, G-grid 0.03 pp, G-M0 rigid 1 %, G-M0 flexible 3 % -> FAILED already, read through), same order of the budget. G-AC is replaced by two findings, not gates: the AC-line identity above (limit 0.005 m for r > 38 m, `G-AC'`) and the inboard mismatch (reported).
3. Predictions (tier G, written now): with the AC line the C-family direction step equals the nodal one: **G-dir passes** (`C1 - C0 = 1.895 +- 0.15`); **G-grid** improves to inside **0.10 pp** (I do not predict it passes at 0.03: the two grids integrate the same loads with different end rules and different resampling; if it stays above 0.03 the budget carries the grid
   sensitivity as its uncertainty, named, and the AeroDyn-grid cells are not the primary); the arm term `C0 - N0` moves from -0.425 to **-0.40 +- 0.1** (the stored lever block, with the AC line the C0 cell should sit where N0 would sit with the shortening corrected); the follower arm term `C1 - N1` equals the dead one within 0.15 pp
   (first-order: it is `Tp` x the shortening). If any of these three is missed, the item is reported as a miss and the budget is read only with that miss named.
4. Reading rule unchanged from README section 4. A numbers-not-read case remains possible: if G-dir and G-N0 pass but G-grid fails, the own-grid cells are the primary and the AeroDyn-grid cell C3 is reported as a sensitivity.

## 4. What this addendum does not do

No new OpenFAST twin, no job; the AC-line question inboard of 38 m (a 0.39 m disagreement between the shell's AC point and the deck's line at r = 16-28 m) is reported with its effect on D (variants), not resolved: whose line is right there (a root-transition property of the deck against the yaml) is NOT SHOWN.
