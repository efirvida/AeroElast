# T134 addendum 8 (correction of addendum 7, written AFTER its first table was seen; disclosed)

The first table of the closing check (kept as `u1_check_first_wrong_sign.md`) did not reproduce either side (BeamDyn model about 0
against +0.11 to +0.20 deg actual). Cause: a sign error in addendum 7's formula, which contradicts addendum 4's own definition.
Addendum 4 defines `e_k = x_applied - d theta_F / d theta_T = x_sc - b L_k`, hence `d theta_F = d theta_T [ (x_applied - x_sc) + b L ]`.
Addendum 7 wrote `- b (z_i - z_mid)`. Corrected formula, the only change:
`dtheta_m,j = c_m,j x sum_i f_y,i [ (x_i - x_sc,m,j) + b_m,j (z_i - z_mid,j) ]`.
The expectation of addendum 7 is unchanged and is judged on the corrected table. Because the correction came after a number, the
check is weaker evidence than a pre-set one, and is labelled so in RESULT.md.
