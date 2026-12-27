# L5 T128 pre-set, addendum 1 (2026-12-26)

Written AFTER the table was read and independently verified. `README.md` (sha256 267a361e..., pre-set 2026-12-25T20:23:47-03:00) is not edited; this file corrects what it says. No value, class, band or rule of the pre-set changes.

## 1. Correction to section 6 ("What was known, and predictions")

Section 6 says that "no level of P, D, F or E" was known when the predictions were written. That is not accurate as a statement about what was on disk: `logs/l5_twoway/t126/<case>/health_t22.json` of the four runs (written 2026-12-25 18:30 - 18:31, about two hours before the pre-set) already held the last-revolution power, torque, thrust, tip flap and tip edge. Corrected statement: **these levels were on disk in T126's `health_t22.json` before the pre-set; it is not established whether they were consulted** (nothing indicates that they were, and the D3 miss at N20 suggests they were not, but that cannot be established now). **The predictions are therefore not claimed blind for P1 - P3 and for the D diagnostic (CCBlade) rows**, which follow from those levels and the rigid twin. Worker's addition, not the verifier's wording: the tip flap and edge levels were in the same files, so the F1 / E1 predictions carry the same reservation; the nodal D rows are read by STEP=nodal, submitted after the pre-set (`preset_time.txt`).

## 2. Tool version

The rigid-twin job 11800472 ran an earlier version of `tools/l5tw_t128_read.py` (sha256 b3e8d58aa3b68e91..., printed in `job-t128_rigid-11800472.out`); that version was not kept. The file now on the working tree is sha256 47b9ecaf946148c2... (untracked). Consequence measured by the verifier: the corrected twins match the pre-fix twins to about 2e-16 (CCBlade integral; `twins.json`), so no row depends on which version computed them.

## 3. W3 flag

`result.json` and `table.md` were regenerated on 2026-12-26 08:23 after a tool fix: for W3 `prefix_L216.class_changed` is now `true` (L216 classed it RED+, here it is NOT CLASSED by rule L274) and the band prints "none (not classed)". No number changed.
