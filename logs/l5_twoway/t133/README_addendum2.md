# L5 T133 pre-set, ADDENDUM 2 (written 2026-12-26 after the addendum-1 tables of N20 were seen; no new job; hashed before its number)

Seen: the ten-band fit of A1 is ill-conditioned (alternating band torques of 1e6 N m / m, "shifts" of hundreds of metres in 0.2 - 0.7 R, residual
0.041 deg > 0.03): by A1's own rule the shift of F is NOT DETERMINED by it, and that is reported. A2: V1 = V0 and V4 = V3 = V2 to the printed
digits (the 0R 6x6 holds no bend-twist and no extension-twist compliance; its only torsion coupling is the shear-centre offset); V2 moves
BeamDyn's twist under F from +0.523 / +0.826 / +1.291 to +0.927 / +2.156 / +3.521 deg (N20; shell +0.878 / +1.443 / +1.770); no variant
reproduces d_F by A2's rule.

One more read of products that already exist (no job), labelled POST HOC:
* **A1b**: the four-band fit of the pre-set (section 6, the stored `torque_B0..B3` responses), unchanged except that the least squares runs on
  the BeamDyn points with r/R in [0.15, 0.92] (the range of A1) instead of all 51. Four unknowns on about 40 points: well-posed. Reported for
  B1 and B2 with the residual; "determined" if the residual is <= 0.03 deg on the fitted points (A1's reading size). No prediction: the
  all-points fit gave B1 +0.309 m / B2 +0.010 m with 0.204 deg residual, and I expect the residual to fall and B1 to stay positive (toward LE).
* **A2b**: per station, `d_F / (BeamDyn_F(V2) - BeamDyn_F(V0))`: the fraction of BeamDyn's own response to moving its shear centre onto the
  reference axis that the shell - BeamDyn difference under F amounts to. If one shear-centre position explained d_F the fraction would be about
  the same at 0.6, 0.8 and 0.95 R. Seen already from the table: about 0.88 / 0.46 / 0.21 on N20. Also the same fraction for C (the rotating
  base moves with V2 as well), as a consistency check of the "shear-centre" reading: if the shell's effective shear centre differed from
  SONATA's, C would have to show the same fraction as F.
