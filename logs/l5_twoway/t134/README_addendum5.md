# T134 addendum 5 (POST HOC to addendum 4's N20 table; before the number it concerns; geometry only)

Addendum 4 on N20 gave a lever slope b of the shell of +0.003 to +0.007 m/m (BeamDyn +0.001) and, once the load on the band's own
edge is left out, band shear centres within 0.02 m of BeamDyn's. Two additions to the same post-processing:
1. the spread of `d theta_T(k)` and the fit residual are reported also WITHOUT the load on the band's own outer edge (a beam gives
   zero spread; the edge load sits on the read section and carries its local load-introduction deformation);
2. a candidate for b, geometry only, named and not tested further: in a tapered section the spar caps are inclined to the reference
   axis, and the chordwise component of the cap forces of a flap bending moment M makes a torque `M x s`, `s = d x_box / dz` (slope of
   the box centre line, mean x of the four box corners from the reference axis, from `u2.json`), which a beam built from station-wise
   6x6 matrices on a straight reference axis does not carry. Reported: s per band beside b. Expectation: |s| of the size of
   b(shell) - b(BeamDyn) (0.002 - 0.006 m/m) with one sign along 0.3 - 0.8 R. The sign relation between s and b is NOT derived here;
   equal size and a constant sign relation would make it a candidate worth an L3 test, nothing more.
