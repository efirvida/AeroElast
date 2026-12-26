# L5 T133 pre-set, ADDENDUM 1 (written 2026-12-26 after the N20 tables and the N30 BeamDyn numbers were seen; hashed before its own job)

`README.md` is unchanged (sha256 in `preset_sha256.txt`). Everything here is POST HOC with respect to the first numbers and is labelled so in
RESULT.md. No band, class or tolerance of any row is defined.

## A0. What I had seen when writing this

N20 complete (shell and BeamDyn), N30 BeamDyn only (N30 shell job 11801269 timed out after its loads were written; job 11801300 is running the
N30 solve). N20, `box_skin`, deg at 0.6 / 0.8 / 0.95 R: d_F +0.355 / +0.617 / +0.479, d_M -0.084 / -0.274 / -0.156, d_E -0.004 / +0.037 /
+0.044, d_C -0.002 / -0.014 / -0.030, A and R within 0.002. F carries the term on N20 (share of the sum 1.33 / 1.68). The four-band fit of
section 6 of the pre-set gave B1 +0.309 m (8.2 % chord, toward LE), B2 +0.010 m, with a fit residual of 0.204 deg (max over the 51 points):
the fit is poor, so its shifts are reported as obtained and NOT used as the answer of Step 4. Reasons visible in the profile: d_F is already
+0.16 deg at 0.2 R (inboard of the first strips with a box read the shell profile is held at its end value while BeamDyn's twist goes to zero
at the root), and d_F falls from +0.62 at 0.8 R to +0.46 at 0.9 R, which four uniform bands cannot follow. Also seen: the 0R 6x6 band means of
the shear centre (y_sc -0.006 / -0.119 / -0.173 / -0.135 m in B0 - B3, BeamDyn section frame) and the line of action of F as applied
(+0.29 / +0.15 / +0.17 / +0.20 m along mesh +x from the reference axis, i.e. toward the leading edge), and that BeamDyn's key points equal the
yaml reference axis within 1.5 mm (no offset between the reduction axis and the shell's reference axis).
A defect of a gate print, not of a number: the job's G-L2 used `round(z / slab)` as slab key and merged neighbouring slabs (printed 0.94 / 0.90);
re-keyed by `floor` on the stored rows it is 1.1e-15. The table uses the re-keyed value and shows the printed one beside.

## A1. Step 4 with a finer fit (replaces the four-band fit as the reported shift)

* Ten unit-torque bands of 0.1 R (b0 = [0, 0.1) ... b9 = [0.9, 1]), same amplitude and chain as section 6: `G10` (51 points x 10).
* Fit only where the shell's `box_skin` profile is a read and not an end value or a fall-back strip: BeamDyn points with r/R in [0.15, 0.92].
  `t` = least squares of `G10 t = d_F` on those points; residual reported at 0.6 / 0.8 R and as max over the fitted points.
* Reported bands B1 = 0.5 - 0.7 R and B2 = 0.7 - 0.9 R: shift = (sum of `t_i L_i` over the sub-bands) / (sum of F's force rows over the
  sub-bands) = required torque per unit span / force per unit span of the band; same sign convention, m and % of the band's mean chord.
  Also reported: the same for 0.2 - 0.5 R (information).
* Reading size (not a tolerance of any row): the shift of a band is called "determined" if the fit residual is <= 0.03 deg over the fitted
  points; otherwise "not determined by a band shift" and no comparison with an offset is made for it.

## A2. A direct test of the two candidates named for F (one short BeamDyn job)

The 0R blade file with the COMPLIANCE `S = K^-1` of every station changed and inverted back (so the direct flexibilities, 1 / GJ_eff
included, are untouched):
* **V0** control: the file rewritten by the same writer with K unchanged; must return the stored responses (<= 1e-6 deg).
* **V1** no bend-twist coupling: `S[5,3] = S[3,5] = S[5,4] = S[4,5] = 0`.
* **V2** shear centre on the reference axis: `S[5,0] = S[0,5] = S[5,1] = S[1,5] = 0`.
* **V3** both; **V4** V3 plus no extension-twist (`S[5,2] = S[2,5] = 0`).
Each variant: its own rotating base, and the F, E, M and total rows of each mesh at load scale 0.01, as in the pre-set.
Reported per variant and mesh at 0.6 / 0.8 / 0.95 R: BeamDyn's twist under F, M, E, C and the total, and `d = shell - BeamDyn(variant)`.
* "Reproduces d_F" (a reading size of this addendum): `|shell_F - BeamDyn_F(variant)| <= 0.2 |d_F|` at 0.6 R AND 0.8 R on BOTH meshes.
  A variant that reproduces d_F names the mechanism as "the coupling inside SONATA's 6x6 that the shell does not show (or shows differently)";
  it does NOT say which of the two models is right, and it is not a statement about the shell's own shear centre or coupling, which this task
  does not measure.
* Predictions (low confidence, written before the job): (a) V0 passes; (b) V2 moves BeamDyn's F twist at 0.8 R by more than V1 does, in the
  nose-up direction (the 6x6 shear centre lies 0.12 - 0.17 m from the reference axis outboard, toward the leading edge, close to where F is
  applied, so moving it to the axis gives F a nose-up lever); (c) V2 changes BeamDyn_F by +0.3 to +1.0 deg at 0.8 R; (d) no variant changes
  BeamDyn's twist under M by more than 0.03 deg at 0.6 / 0.8 R (M is a pure couple; direct torsional flexibility untouched);
  (e) whether any variant "reproduces d_F": no prediction.

## A3. What this may and may not say

MAY: whether removing one named coupling from BeamDyn's section table makes its response to the flap force equal the shell's, per mesh.
MAY NOT: prove that the shell lacks that coupling physically (a shell of this lay-up has one; its size was not measured here), change any
row, or replace a section-level comparison shell against SONATA of the coupling terms, which belongs to L3.
