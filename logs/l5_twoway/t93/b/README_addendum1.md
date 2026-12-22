# L5 T93b PRE-SET, ADDENDUM 1 (written 2026-12-22 after `README.md` was hashed and BEFORE any new number; answers the five points of the parent's independent verification of TERMS section 8; `README.md` is NOT edited, its sha256 is in `preset_sha256.txt`; this file's sha256 is in `preset_addendum1_sha256.txt`)

State when written: `README.md` hashed (13:16:19Z); the test file `tools/tests/test_l5tw_t93_swap.py` exists but has NOT been run; no tool, no deck, no job, no number of this task exists. Where this addendum and `README.md` differ, this addendum governs (sections 1-5 below say which line they supersede). `RULE.md` of T93 is not edited.

## 1. Which twist field replaces ours where (supersedes the ambiguity of README section 3)

* Run `twist` (a channel run): ours' `tw_ad` is replaced by the REFERENCE's own twist, `Theta - BlTwist` of OpenFAST's flexible run at the AeroDyn nodes (column A: style 0R carrier; no box read, no beam value, no ring read).
* Run `V-a`: ours' `tw_ad` + sense x (box_skin read - production single-ring read) per strip (T83 `reads_n20.json`): the ring read is replaced by the box_skin read of the SAME shell field; nothing else changes; no beam or OpenFAST value enters.
* Run `V-b`: the production RING-READ twist of ours + the beam increment (BDnl - BDlin), and the same increment on flap, edge, axial. The twist of V-b is therefore the ring-read twist PLUS the increment. The predicted dD3 = -2.6675 pp of `README.md` section 5 is for exactly this meaning (increment on the ring-read field; it contains NO read difference). If the increment were applied on the box_skin-read twist the prediction would be -2.6675 + 2.8324 = +0.1649 pp (additive assumption, tier G): the two meanings differ by the V-a effect, 2.83 pp. That second meaning is measured by a TENTH run, `V-ab` = box_skin-read twist + the increment on all four channels (the combination the TERMS 8 wording "twist (box_skin read)" could have meant). Predicted dD3(V-ab) = +0.165 pp (tier G, additivity of the two members in AeroDyn's frame is the assumption under test); contradicted if |dD3(V-ab) - (dD3(V-a) + dD3(V-b))| > 0.2 pp (non-additivity beyond the resolution). Ten flexible runs, one job, `--ntasks=10`, still `sequana_cpu_dev` by T80's recorded 4 min 36 s.

## 2. What the run can and cannot decide when the deciding terms are a cancelling pair

The predicted outcome is itself a cancelling pair: t_Fnl = +2.668 (V-b) and t_read = -2.832 (V-a) are opposite in sign and each is 13 x the 0.2 pp resolution; their net is -0.165 pp, below the resolution, so on the prediction the pair explains NOTHING of the gap and the undivided +1.8153 pp becomes U-rest = 1.8153 - (-0.165) = +1.980 pp, larger than the whole gap (+1.269). RULE section 3 ("a cancelling pair is never counted as carrying the gap") applies.

CAN decide: the size and sign of each member in AeroDyn's own frame (the single most uncertain input of TERMS 3: the gain ratio 1.68); the size of U-rest, i.e. whether anything but the pair carries the deformation term; the additivity of the pair (V-ab); the per-channel split (flap, edge, twist, axial) of the reference-minus-ours effect; the bound on the instrument offset (section 5).
CANNOT decide: that the nonlinearity carries the gap (a member of a cancelling pair never does, RULE 3); the composition of U-rest (linear section term, closure, axial, interaction, instrument offset are NOT separated by any run here); order O2 for the 0R reference; mesh convergence (N20 only).

Consequence per outcome interval (every interval has one; D3 effects in pp; g = +1.2693, eps = 0.2; tier-G window = the +-50 % window of README section 5, section 3 below):

| quantity | interval | consequence |
|---|---|---|
| dD3(V-b) | > +0.20 | t_Fnl < -0.20: the nonlinearity has the sign opposite to the gap's removal; contradicts the prediction in SIGN; F-nl joins the compensating side; Reading D and Reading S both give no PARTLY from F-nl |
| dD3(V-b) | -0.258 .. +0.20 | |t_Fnl| below the resolution: the nonlinearity does not carry D3 in AeroDyn's frame; contradicts the prediction in size; D3 stays NOT DECIDABLE (U-rest large) |
| dD3(V-b) | -1.334 .. -0.258 | F-nl carries 0.26-1.33 pp (20-100 % of g) but less than half the predicted size: contradicts the window; Reading D PARTLY (if V-a does not give OPEN DEFECT); Reading S as section 4 |
| dD3(V-b) | -4.001 .. -1.334 | predicted window; Reading D PARTLY; Reading S depends on whether t_read is a member of a pair with it (section 4) |
| dD3(V-b) | < -4.001 | beyond the window (AeroDyn gain > 2.5 x ours); same classes as the previous row, prediction contradicted in size |
| dD3(V-a) | < -0.20 | t_read > +0.20, same sign as g: the ring read does NOT hide the gap; contradicts the prediction in sign; Reading D OPEN DEFECT (implementation) if t_read >= c_same, else PARTLY |
| dD3(V-a) | -0.20 .. +0.20 | the read term is below the resolution in AeroDyn's frame: contradicts the prediction in size; no pair with F-nl (no member above 0.2): F-nl is unblocked in both readings |
| dD3(V-a) | +0.20 .. +1.416 | the read hides 0.2-1.4 pp: smaller than the window; a pair with F-nl if t_Fnl > 0.2 |
| dD3(V-a) | +1.416 .. +4.249 | predicted window; pair with F-nl if t_Fnl > 0.2 |
| dD3(V-a) | > +4.249 | beyond the window |
| dD3(V-ab) | within +-0.2 of dD3(V-a) + dD3(V-b) | additive; the pair's net is measured directly: if |dD3(V-ab)| <= 0.2 the pair cancels to within the resolution in AeroDyn's own frame (the predicted outcome) and U-rest = 1.8153 - (-dD3(V-ab)) carries the gap; if |dD3(V-ab)| > 0.2 the pair does not cancel and the net is carried by whichever member dominates |
| dD3(V-ab) | beyond +-0.2 of the sum | non-additive: the member values are not a decomposition of the combined effect; both readings of section 4 are reported and flagged NON-ADDITIVE; no class change from this alone |
| |U-rest| | <= 0.2 / > 0.2 | <= 0.2: the deformation term is fully divided by the members; > 0.2: the gap's carrier is not separated (NOT DECIDABLE stays unless a member carries it by section 4) |

## 3. The window is tier G

The +-50 % window around every predicted value (README section 5) is a tier-G assumption (the gain ratio 1.683 / 0.541 was measured on the style-2 field and carried to 0R; the chain sensitivities S are station-based and assume linear response, TERMS 3): it has no measured uncertainty behind it. Reading rules never use the window except to say "inside / outside the prediction"; classes use only the 0.2 pp resolution.

## 4. The class when the deciding terms are members of a cancelling pair: both readings, no edit of the rule

RULE section 3 says a cancelling pair is never counted as carrying the gap; the driver `t93_terms.classify` blocks only F-F pairs (clause 1). They are reported as two readings, neither preferred:

* Reading D (the driver as written; the class of record in TERMS): c = sum of tier-M F terms; i* = the largest tier-M I term of the sign of g above eps; opposite-sign I and U terms only block clause 1.
* Reading S (RULE section 3 applied literally): every tier-M term that is a member of at least one cancelling pair (an opposite-sign tier-M pair, each member above eps in magnitude) is excluded from c and from i*; the class is then computed by RULE section 5 on what remains (clauses 1-4 unchanged, `all_pieces_M_split` False while U-rest > eps).

The tool's `classify(..., strict=False)` is Reading D (and reproduces the stored T93 classes), `strict=True` is Reading S. For D3 the terms are I-hand, I-dir, F-aero, F-nl, I-read, U-rest, and the instrument term of section 5. On the predicted outcome: Reading D = PARTLY (c_same = +2.61 > 0.2); Reading S = every term above eps is in a pair (F-nl and U-rest against I-read and I-dir) so c_same = F-aero only (-0.058, below eps), i* = 0, and the class is NOT DECIDABLE FROM STORED DATA (U-rest composition unseparated). The two readings are reported together in `RESULT.md`; the class that the pre-set rule of `README.md` section 7 assigns is Reading D (as in TERMS); Reading S is the literal-RULE-3 class; which one binds is the parent's / user's, not this task's.

## 5. The instrument offset: the control that bounds it (supersedes README section 4 C1 and the "if C1 fails" clause)

The offset between the T80 twin (fixed geometry, ModCoupling 1, DT 0.01) and OpenFAST's own coupled ladder (q0) is NOT measured by T80 (G-T80b failed as pre-set). It is bounded here by the `all` run (and `all_s0` on the style-0 table): AeroDyn fed OpenFAST's OWN mean deformation must return OpenFAST's own D3. Two numbers are reported separately: delta_twin = D3(all) - D3(own flexible run at the same DT 0.00125, rigid DT 0.00125, same window rule) = the twin offset plus the field construction (T31 `field()`: PCHIP profiles, inextensible axial estimate); and delta_q0 = D3(carrier) - q0 (the DT extrapolation). Control C1 passes iff |delta_twin| <= 0.2 pp (the resolution) AND |D3(all) - q0| <= 0.2 pp. The offset is measured AT THE REFERENCE FIELD only: its value at OUR field is not measured by any run here, and a field-dependent offset is not excluded (the non-additivity of V-ab and of the channel sum is the only indirect check). Whatever C1 gives, delta_q0 + delta_twin = D3(all) - q0 is entered in the D3 term table as its own tier-M term of kind U ("instrument + field construction + DT"), so that U-def_total = [D3(none) - D3(all)] + [D3(all) - q0] and U-rest = [D3(none) - D3(all)] - t_read - t_Fnl; the identity g = sum of terms is tested.

## 6. Summary of the changes to the run list and gates

Ten runs: none, flap, edge, twist, axial, all, V-a, V-b, V-ab, all_s0; `--ntasks=10`. Gates, controls, lag treatment (net statistic), tolerances and the D3 definitions of `README.md` unchanged except as stated in sections 1, 4, 5 above.
