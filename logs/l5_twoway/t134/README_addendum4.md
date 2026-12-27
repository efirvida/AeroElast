# T134 addendum 4 (POST HOC to the N20 U1 table; written before the number it concerns; no new job)

Seen on N20 (N30 not yet read): the station (cumulative) shear centre of the shell with the R introduction is within 0.025 m of
BeamDyn's from 0.5 to 0.9 R but +0.42 / +0.16 m toward the leading edge at 0.3 / 0.4 R, while the band-local values (load at 0.9 R)
are 0.08 - 0.33 m toward the TRAILING edge of BeamDyn's in 0.3 - 0.7 R; the parked control moved x_sc by +0.024 / +0.029 m (P-U1-4
missed), about the size of "BeamDyn minus 6x6 weighted". A shear centre cannot depend on where the load is; a BEND-TWIST coupling
does: a flap force at z_k gives at an inboard section a flap bending moment proportional to the lever `z_k - z`, so a twist rate
`b x F x (z_k - z) / GJ` on top of the shear-centre term. The stored fields allow the separation with no new solve:

* For every band between consecutive read stations (i, i+1) and every load station k >= i+1 (R introduction, box read; all-skin
  read beside): `e_k = x_applied,k - d theta_F(k) / d theta_T(k)` (increments over the band). Model: `e_k = x_sc(band) - b(band) L_k`,
  `L_k = z_k - z_mid(band)`. Least squares over k (needs >= 2 load stations: bands 0.3-0.4 ... 0.7-0.8): intercept = the shear centre
  of the band with the bend-twist part removed, slope b [m of apparent shift per m of lever] = torque per unit flap bending moment.
  Reported: x_sc, b, the fit residual (max |e_k - fit|), and the spread of `d theta_T(k)` over k (must be ~0: the same couple).
* The same on BeamDyn (unit cases at the GLL nodes, `L_k = z_node,k - z_mid`), as the control: the 0R 6x6 has no bend-twist term, so
  b(BeamDyn) measures what the rotating prestress and the pre-bent axis put there; and on the shell's parked fields where two load
  stations exist (bands 0.3-0.4 and 0.4-0.5: loads at 0.5 and 0.8 R).
* Expectation written now: b(shell) is positive-or-negative but one sign over 0.3 - 0.7 R and |b| >= 0.005 m/m (i.e. >= 0.25 m of
  apparent shift at a 50 m lever) inboard of 0.5 R; |b(BeamDyn)| <= 0.002 m/m; with b removed, x_sc(shell) - x_sc(BeamDyn) per band is
  within 0.05 m in 0.4 - 0.8 R. If b(shell) is not distinguishable from b(BeamDyn), the lever dependence is not the explanation and
  that is reported.
* Reading: a nonzero b(shell) - b(BeamDyn) is a bend-twist coupling the shell has and the 0R 6x6 (K46 = 0, L305) does not: a
  section-property difference of another kind than a shear-centre offset. It belongs to L3. Nothing of the pre-set changes.
