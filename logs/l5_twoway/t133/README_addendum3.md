# L5 T133 pre-set, ADDENDUM 3 (written 2026-12-26 AFTER RESULT.md, on the parent's note from the independent verification of T132; no job)

The note arrived after every number of RESULT.md had been read. Two consequences, stated plainly:
* Note (2) (a pure tip torque: the stored shell twists MORE than a 0R integral, ring 1.09 / 1.17, box 1.05 / 1.15 at 0.6 / 0.8 R, so M alone
  is expected to give the opposite sign to the total) asks for a prediction BEFORE the M component is read. That is no longer possible: M was
  read in jobs 11801269 / 11801300. It is recorded here as received, NOT as a prediction of this task. The pre-set's own P2 (hashed 19:52:22,
  from T132's M3) had already written the same sign, and it HIT (d_M negative; shell / BeamDyn under M 1.060 / 1.055 at 0.6 R and 1.088 /
  1.077 at 0.8 R with `box_skin`). The note's box ratios (1.05 / 1.15) are an independent number to set beside them, nothing more.
* Note (1) (`box_skin` sits +0.19 / +0.16 deg above BeamDyn linear already at 0.2 R, where `flat_cut` reads -0.02) changes how the result must
  be read. Already seen by me in RESULT.md: d_F with `box_skin` is +0.16 / +0.14 at 0.2 R; the station values of d with `flat_cut`. NOT yet
  seen: any `flat_cut` profile inboard of 0.6 R, per component.

What is done now, from `result.json` only (profiles on BeamDyn's points, r/R 0.1 ... 0.95), both reads with equal weight:
1. per component and mesh: shell twist with `box_skin` and with `flat_cut`, BeamDyn linear, and d for each read, as spanwise profiles;
2. per component, read and station x in (0.6, 0.8): `offset = d(0.2 R)`, `growth = d(x) - d(0.2 R)`, and the label
   **inboard offset** if `|offset| > |growth|`, **distributed** if `|growth| >= |offset|`; shown with both numbers so the label hides nothing.
   0.2 R is the note's station. A component with `|d(x)| < 0.02 deg` is labelled "small" and not classed.
3. the carrier and the shares restated with `flat_cut`, and with the 0.2 R offset removed for each read (d(x) - d(0.2 R)).
No prediction is written: the outcome for `box_skin` at 0.2 R is known from the note and from my own table.
Caution carried into the reading: strip 0 of `flat_cut` and the first strips of `box_skin` are fall-back (ring) reads; 0.1 R lies there.
