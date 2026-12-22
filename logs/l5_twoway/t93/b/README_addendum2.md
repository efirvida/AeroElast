# L5 T93b PRE-SET, ADDENDUM 2 (written 2026-12-22 BEFORE any deck of this task was built and before any job; `README.md` and `README_addendum1.md` are NOT edited, their sha256 are in `preset_sha256.txt` / `preset_addendum1_sha256.txt`; this file's sha256 is in `preset_addendum2_sha256.txt`)

## 1. What happened and what it changes

The first call of `tools/l5tw_t93_swap.py decks` failed at the reference field: `l5tw_t5d_defs.of_means` read `AB1N001Mm` and the OpenFAST runs of T92 (style 0R) and T84 (style 0) do not carry the AeroDyn node outputs (`Mm`, `Theta`, `Curve`, ...; the q0 decks never had them). `README.md` section 2 defined the reference twist as `Theta - BlTwist`; that channel does not exist for either reference run, so that definition cannot be used. No deck, no job and no OpenFAST number of this task existed at that point.

## 2. The replacement definition (supersedes README section 2, "twist = Theta - BlTwist", for the reference field only)

Reference twist (BEM sense, deg, AeroDyn nodes) = `-RDzr / cos(atan(d flap / dz)) + e_s2(z)`, where `RDzr` is the BeamDyn node rotation of the reference run (T31's `tw_rd`, mapped by `shape_at`), `flap` the reference flap profile on the AeroDyn nodes, and `e_s2(z) = (Theta - BlTwist) - (-RDzr / cos(atan(d flap / dz)))` measured on the stored STYLE-2 run that does carry `Theta` (`l5tw_t31_openfast_twin.field()`, `t5d/of_flex/run.out`), on the same nodes. Flap, edge, axial of the reference field are as in README section 2 (they do not use `Theta`). Root node 0.

Evidence seen on the style-2 run BEFORE any run of this task (an input check, not an outcome): `(Theta - BlTwist) - (-RDzr)` = +0.07 / +0.13 / +0.18 deg at z = 69 / 93 / 110 m (0.17 deg at the tip); after the 1 / cos(flap slope) factor the residual is +0.05 .. +0.073 deg for z > 60 m (single-signed, max 0.073, rms 0.045 over all nodes); `e_s2` is that residual. Without any correction the reference twist would be too small by 0.07-0.18 deg, i.e. by about 0.1-0.3 pp of D3 through the station sensitivities of TERMS 3 (derived), which is why the plain `-RDzr` is NOT used.

## 3. Consequences (declared)

* The reference twist is a RECONSTRUCTION (tier D): the transfer of `e_s2` to the 0R and style-0 fields assumes that the residual scales with the deformation; the 0R flap deflection is 9 % smaller than style 2's, so the transfer error is estimated at <= 0.1 x 0.073 = 0.007 deg, <= 0.03 pp of D3 (derived with S = 1.2-2.2 pp/deg). This estimate is G.
* The runs `twist`, `all` and `all_s0` use this twist. The effect of the `twist` run and the control C1 therefore include it; `delta_twin` of addendum 1 section 5 is "twin offset + field construction (PCHIP, inextensible axial, this twist reconstruction)" and cannot separate the three; this is stated again in RESULT.md. The control tolerance (0.2 pp), the predictions, the contradiction lines and the reading rule are unchanged.
* Test-first: the function `twist_from_rdzr` and the `Theta`-less path of `reference_field_from_means` were written after the failing call and their test (`test_reference_field_without_theta_uses_minus_rdzr_over_cos_of_the_flap_slope_plus_the_residual`) was added after the code, so no separate RED was observed for them; the other 19 tests had RED (`tests_red.out`) before the implementation.
