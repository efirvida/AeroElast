# L5 T135 (odd/tasks/l5-two-way.md L310): PRE-SET of two coupled runs with the BEM fed by the `box_skin` read, N20 and N30

**Specs.** S5, S6, S11, S27. **Decision implemented.** User, 2026-12-26: "midelo" (S27), in answer to "how much does D3 move if the BEM is fed the box rotation in the outboard span instead of `flat_cut`: one coupled run per mesh".
**Status.** Written before any coupled run of this task exists; never edited after its hash is taken. Corrections go to a hashed addendum written before the number they concern.

## 1. Question and what is actually run

L309: outboard of about 0.7 R the production read `flat_cut` contains the bending of a 2 - 3 mm coreless trailing panel computed in linear theory outside its validity (0.06 - 0.25 m at the trailing edge), while the box (the skin between the outer shear-web junctions) stays rigid to 0.4 - 2 mm. Question: what is every row of the accepted table (T128) when the BEM is fed the box rotation instead.

The code has no estimator that is `flat_cut` inboard and the box outboard; writing one is a change of the production path and is not done here. What is run is the EXISTING opt-in read `twist_estimator: box_skin` (T61) over the WHOLE span: the T126 `cut` cases with that one line replaced, on the frozen T126 code (commit 137b3dff), corrected mesher f7f18809, dead load, 60 s. A run and its partner (`cut_n20-11800099`, `cut_n30-11800097`) differ by that line alone.

Known limits of `box_skin` as a whole-span feed, so that they are not discovered afterwards: it reads +0.15 deg above `flat_cut` at 0.2 R and +0.10 at 0.3 R under the flap force (L305, cause not shown), where the section is not the issue; strips where the box fit falls back are counted by the participant and listed in the result. The split of the effect between the inboard and the outboard span is NOT given by these runs; it is estimated separately on the fixed field (T135b, fixed-geometry twins) and labelled as an estimate.

Mesh the code builds: `GmshBladeMesh ... sizing=chord-scaled chord_divisions=N span_aspect=1 ... skin_reference=mid tip_cap=True web_min_thickness=0.001`, fluid and solid alike, no environment override. Two meshes are a difference, not a convergence proof.

## 2. Rows, references, classes: T128's, unchanged

As `logs/l5_twoway/t129/README.md` section 3 (the same reader, with this task's names): every row of T128 for the box runs beside the `flat_cut` partner: value, gap to OpenFAST 0R, class, box minus cut, class changed. W1 - W3 are the read that FEEDS the BEM, so in these runs they are box reads; the `flat_cut` read of the same field is listed beside them where the products allow. Rigid twins from each run's own `case/fluid.yaml` (the estimator does not act on a rigid blade: they are expected equal to T128's; a difference is reported).

## 3. Known before the runs, and the prediction

* Fixed field (T132, uncoupled, AeroDyn channel, like-for-like for D3): replacing the `flat_cut` twist by the `box_skin` twist moves D3 by +1.87 / +1.59 pp (N20 / N30), away from OpenFAST.
* Stored reads of the partners' mean fields (deg, N20 / N30): 0.6 R box -0.482 / -0.480 against cut -0.387 / -0.386; 0.8 R -1.843 / -1.851 against -1.960 / -1.940; 0.95 R -3.228 / -3.273 against -4.228 / -4.213.
* Pre-fix mesher, ring -> box_skin coupled, N20 (T68): F1 RED -> PASS, W3 sign of the gap flipped, D1 - D3 moved away.

**Prediction (box minus cut, coupled).** D3 nodal +1.9 / +1.6 pp (to about -8.9 / -9.2 pp; gap to 0R about +3.5 / +3.3 pp, resolved+). D1 = D2 nodal: positive, between +0.3 and +1.5 pp (T132 found D1's twist terms order-dependent, so no point value). W1 fed read about -0.48 (gap +0.49 deg, still diag RED-); W2 about -1.85 (gap +0.70, diag RED-); W3 about -3.25 (gap +0.60 deg, sign of the gap flipped against the partner's -0.38 / -0.36). P3 up by about +0.02 MN, F1 up by 0.05 - 0.15 m: F1 may leave the 5 % band (the partner is at +4.4 %). HIT for the D rows: within 0.2 pp of the predicted shift (D3) or inside the stated interval (D1, D2), per mesh; for W rows within 0.05 deg; a MISS is reported with its size, cause NOT SHOWN unless measured.

In words, written before the runs: feeding the box is predicted to move the thrust delta AWAY from OpenFAST by about the size of the present gap. If that holds, the present agreement of D3 owes about half of its closeness to the linear-theory panel deflection inside `flat_cut`: two limits of the linear shell (no geometric nonlinearity of the section twist; panel bending outside linear validity) partly cancelling in the accepted table.

## 4. Health gates, before any reading

Those of `logs/l5_twoway/t126/README.md` section 4 with this task's names (`T135 PROOF OK`, `T135 <case> COMPLETE`, case diff True, SLURM COMPLETED 0:0; `tools/l5tw_t61_health.py --windows 6000` against run 11790528; drift <= 1e-4; `bem_root_failures.csv` present); no `flat_cut` line in `fluid.log`; the participant's count of box strips and fallback strips listed. A run that fails one is reported with its numbers and none of its rows is read.

## 5. What the result may and may not say

What the rows are when the BEM is fed the whole-span box read, on two meshes. Not: which estimator is production (the user's, L281); that a row nearer to OpenFAST is more correct; anything about a hybrid inboard / outboard read beyond the labelled estimate of T135b.
