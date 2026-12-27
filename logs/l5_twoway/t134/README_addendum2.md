# T134 addendum 2 (after U2, before any U1 job or number)

1. Introduction S, membership. Checked on the stored loads (no solve): the span band between the mid-points of the strip centres
   (`ref_r`, node coordinate `z_blade + 3.97`) is NOT exactly the node set of one strip of the projector (mesh rings straddle the band
   edges): the band's flap resultant is `Np x 2.28 .. 2.42 m` against the strip length 2.388 m, and the band's M component has a net
   force up to 193 N (N20) / 116 N (N30). The projector's own strip node sets need the participant (4 - 9 min more per mesh, the job
   would not fit 19 min). So S is DEFINED as: the production nodal loads (component F for the force, component M for the torque) on the
   nodes of that span band, rescaled; its exact resultant, line of action (`x_applied`) and, for the torque case, its net force are
   computed from the nodal loads as applied and reported per station. The shear-centre formula uses those exact values; the net force
   of the torque case is corrected for by linearity with the R force response only in the "mixed" value, and its size is listed
   (expected effect on `x_sc(S)` < 2 mm: 190 N x 0.3 m against a band torque of about 1e4 N m).
2. U2 found (not predicted) that outboard of 0.7 R the trailing-edge panel moves 10 - 250 mm relative to the rigid box. For U1 this
   means the all-skin read is expected to be meaningless outboard of 0.7 R under S; both reads are still reported, as pre-set.
   No prediction of the pre-set is changed.
3. The job runs a copy of the tool taken at submission (`$SCRATCH/tmp/l5_t134/tool-*/`), so the tool can gain the login-side table
   step while the job is pending; the copy's hash is printed in the job log.
