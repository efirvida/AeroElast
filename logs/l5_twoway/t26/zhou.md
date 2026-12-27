# L5 T26: Zhou-configuration flexible run (tilt 0, precone 0, straight) vs Zhou et al. 2025

Run `/scratch/leahk/eduardo.donestevez/l5_twoway/t26/n20_zhou00_kgu_false-11781410`; mesh: merged gmsh N20 (coupling 33091 nodes / 33138 elements), K_G key false, 1e-6, structural velocity on, 60 s. Rigid twin 11780192 (same mesh and configuration). Verdict = S5 band 5 % (tool), nothing widened.
Zhou values: `tests/validation/blade/test_blade_rated_twist.py` lines rigid_MN :76, rigid_MW :77, flex_MN :79, flex_MW :80, tip_flap_m :82, tip_edge_m :83, tip_twist_deg :84 (thrust / power: Table 6; tip deflections: Table 4 per the comment at :81).

| quantity | ours | Zhou | ours vs Zhou % | pp (deltas) | S5 | definition of our read |
|---|---|---|---|---|---|---|
| thrust MN, rigid twin (11780192) | +2.5445 | +2.5300 | +0.57 |  | PASS | BEM-only, same mesh and configuration (L78) |
| power MW, rigid twin | +16.3957 | +16.1100 | +1.77 |  | PASS | BEM-only |
| thrust MN, flexible (last-revolution mean) | +2.2734 | +2.2000 | +3.34 |  | PASS | per-window csv, last whole revolution |
| power MW, flexible | +15.5923 | +14.7600 | +5.64 |  | RED | per-window csv, last whole revolution |
| flex-minus-rigid thrust % of rigid | -10.6513 | -13.0435 | -18.34 | +2.392 | RED | (flexible mean - rigid twin 11780192) / rigid twin; Zhou (flexible - rigid) / rigid from Table 6 |
| flex-minus-rigid power % of rigid | -4.9000 | -8.3799 | -41.53 | +3.480 | RED | (flexible mean - rigid twin 11780192) / rigid twin; Zhou (flexible - rigid) / rigid from Table 6 |
| tip flap m, BeamDyn-like axis read z 117 | +13.9393 | +13.8600 | +0.57 |  | PASS | BD frame flap = mesh Y (downwind +), reference axis, rigid-slab fit extrapolated to z 117; mean of 4 snapshots 54-60 s |
| tip flap m, tip node (csv Tip Disp Y) | +13.9412 | +13.8600 | +0.59 |  | PASS | mesh Y of the preCICE watchpoint node, last-revolution mean (a skin node, not the reference axis) |
| tip edge m, axis read z 117 (BD frame) | -1.4253 | -1.2200 | +16.83 |  | RED | BD frame edge = -mesh X: negative = toward the leading edge; Zhou: positive toward the trailing edge, so the signs are the same convention |
| tip edge m, tip node (csv Tip Disp X, sign flipped) | -1.4299 | -1.2200 | +17.21 |  | RED | csv column is mesh X (+ = toward LE); -X puts it in the BD / Zhou sign |
| tip torsion deg, production tip strip (r 120.97) | -3.7655 | -3.6000 | +4.60 |  | PASS | elastic section rotation of the outermost BEM strip, skin wall-length weights, mesh sense (nose-down negative); the tip ring is distorted by the cap (L26) |
| tip torsion deg, rigid-slab, extrapolated to z 117 | -3.2747 | -3.6000 | -9.04 |  | RED | 6-parameter rigid slab fit of the 0.5 m slab, last slab z 116.79, linear continuation of the last two slabs to z 117 |
| tip torsion deg, rigid-slab, last slab (no extrapolation) | -3.2676 | -3.6000 | -9.23 |  | RED | same fit at the last slab, z 116.79 (0.75 m inboard of the tip) |

Snapshot-phase spread of the axis reads (groups ending 60 / 58 / 56 s, max - min): flap 0.0000 m, edge 0.0000 m, rigid-slab torsion at z 117 0.0000 deg.
Rigid-slab profile tail (z, rotation deg): [[115.25085836666955, -4.952612469475717], [115.74528267508069, -3.777577351597782], [116.28480880568776, -3.2503478183410706], [116.79248275661081, -3.267633524937895]]
The rigid-slab profile varies slab to slab near the tip (tail above): the two-slab extrapolation and the last-slab read inherit that variation, so a torsion read is only as sharp as the tail; the spread above is the snapshot-phase spread, not this.
Context (not Zhou's station): production twist at r/R 0.6 / 0.8 / 0.95 = -0.225 / -1.817 / -3.703 deg.

## How the reads map to Zhou's definitions, and what does not map

- Sign of flap: Zhou 'positive downstream' (docs / odd/tasks/composite-bend-twist-verdict.md:688); ours mesh Y = downwind = BD flap: same sign, direct comparison.
- Sign of edge: Zhou 'positive toward the trailing edge', -1.22 m = toward the LE; the BD-frame axis read (-mesh X, mesh +X = LE, tests/.../test_blade_rated_twist.py:14-15) has the same convention; the csv node column has the opposite sign and is flipped in the row above.
- Sign of torsion: Zhou -3.60 deg 'toward feather, reduces the angle of attack' = nose-down = negative on our frame (odd/tasks/rated-twist-sign-convention.md; test_blade_rated_twist.py:14-19); our mesh-sense rotation has the same sign.
- Station: Zhou's values are tip values of the GEBT beam; ours are (a) the reference-axis read extrapolated to z 117 (0.5 m beyond the last slab) and (b) skin-node / outermost-strip reads. Torsion has no direct tip read: both candidates are shown and neither is declared Zhou's definition.
- Frame: our reads are in the straight blade root frame with the root twist as built (precone 0, so blade frame = rotor frame); Zhou's GEBT root-frame definition (whether the 15.6 deg root twist is inside the frame) is not stated in the repository.
- Not mappable / open: Zhou's aerodynamics is LL-FVW (ours BEM), his structure a GEBT beam (ours a shell from the windIO v2 yaml); gravity is off in our solid (solid.yaml header), whether Zhou's Table 4 means include it is not stated; his tilt / precone 0/0 and 'fixed condition' are the repository's reading (L61 / L76), the paper was not re-read for this task.

