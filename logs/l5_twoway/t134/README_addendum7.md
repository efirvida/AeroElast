# T134 addendum 7 (POST HOC to the band fits of addenda 4 - 6, both meshes read; before the number it concerns; no job)

The band fits say: per band of 0.3 - 0.7 R the shell's shear centre (rigid-section load outboard, lever dependence removed, box read)
is within 0.02 m of BeamDyn's, and the shell has a lever slope b 0.002 - 0.005 m/m larger than BeamDyn's. CLOSING CHECK, to see
whether these two fitted numbers per band account for T133's twist difference under the real flap-force component F:

* per band j (0.3-0.4, 0.4-0.5, 0.5-0.6, 0.6-0.7 R) and model m (shell, BeamDyn):
  `dtheta_m,j = c_m,j x sum_i f_y,i [ (x_i - x_sc,m,j) - b_m,j (z_i - z_mid,j) ]` over the nodes i of T133's F component outboard
  of the band's mid-point; `c` = the band's twist increment per unit torque (mean over the loads used in the fit), `x_sc`, `b` = the
  fit WITHOUT the load on the band's own edge (shell, box read) and BeamDyn's fit; x from the reference axis at the band's mid-point.
* against the ACTUAL increments over the same bands: shell = my box rigid-fit rotation of T133's static F field on the station
  cuts; BeamDyn = T133's stored F increment (`bd.json`, `rdzr`), cubic spline at the stations.
* reported: actual and model increment of each side, actual and model difference d (shell - BeamDyn), and the model difference
  split into its three parts (shear-centre position, lever slope b, torsional compliance c).
* Expectation: each side's model reproduces its actual increment within 20 % in all four bands, and the b part is the largest of the
  three parts of d in at least three of the four bands. If the model does not reproduce the actual increments, the band fit does not
  describe the response to the distributed load and the mechanism stays NOT SHOWN.
