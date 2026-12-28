# Addendum 1 to PRESET.md (2026-12-28, 14:27; before any state with aerodynamic load existed: the march was at 25 % of the centrifugal load)

Sign error in row N1. The term quoted from T130 is F-nl = BeamDyn LINEAR minus NONLINEAR (`logs/l5_twoway/t130/RESULT.md` line 38, `tools/l5tw_t130_terms.py:86`).
The reference of N1 (NONLINEAR minus LINEAR) is therefore -0.211 deg at 0.6 R and -0.361 deg at 0.8 R: more nose-down. Bands unchanged (0.05 / 0.13 deg).
`docs/validation_l5_two_way.md` 3.3 carried the same wording error and is corrected; no number, class or conclusion there changes (the sum with C2 used the right sign).
Residual norm: the applied load is |f_cf0 + f_aero| (the first job, 11802578, divided by |f_aero| alone).
