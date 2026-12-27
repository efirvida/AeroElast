# L5 T142 result: products of the closed validation that printed something wrong or stale (2026-12-27)

Task: `odd/tasks/l5-two-way.md` T142 (L324; findings L300, L320 b3 - b6). Tree: HEAD fd45ce56 + the working tree. Nothing committed.
No value, class or verdict of the closure moved. No SLURM job: every regeneration ran on the login node from stored products.

## 1. Zhou table (T131): regenerated

Cause of the sign: T71's reader uses `l5tw_t5d_core.pct` = `100 (x / ref - 1)`, which equals `(ours - Zhou) / |Zhou|` only for a
positive reference. `tools/l5tw_t131_read.py` now post-processes the reader's rows (the reader and its products are not edited):

* `rule_rel_pct`: the reader's magnitude, the sign of `ours - zhou`; the reader's own value is kept as `rel_pct_t71_reader`.
* header `Zhou Present (ALM-GEBT in brackets)`; one added paragraph stating the rule and that the reader's products
  (`logs/l5_twoway/t71/zhou.md`, `zhou.json`, and `zhou_n20/`, `zhou_n30/zhou.md` here) keep their HISTORICAL sign.
* Z9b / Z9c print the station of each read (`main_reads.z_last` of the reader's product: T71 and N20 z 116.792, N30 z 117.003) and,
  when the two differ by more than `STATION_TOL_M` = 0.05 m (a tenth of the reader's 0.5 m slab; the same slab on two meshes is
  about 1 mm apart), no S6 statement: "DIFFERENT STATIONS ... no S6 statement"; the number the old table called S6 is kept as
  `difference_of_the_two_reads`, labelled "not a mesh sensitivity (L300)". "CLASS DIFFERS between meshes" is kept (a fact).

Regenerated with `scripts/aeroenv.sh python tools/l5tw_t131_read.py table` (log `table_step.log`, exit 0) from the stored products
of both runs; `sacct` still answers COMPLETED 0:0 for 11800873 / 11800874. Every input product is byte-equal before and after
(`t131_sha256_before.txt`, 36 files; only `table.md` and `result.json` differ). Old products kept beside the new ones:
`logs/l5_twoway/t131/table_2026-12-26_wrong_sign.md` (a one-line note, then the old file) and
`result_2026-12-26_wrong_sign.json` (the note as a first key `_note`, the rest byte-equal, so that it is still JSON).

Proof, `diff_t131.py` -> `diff_t131.txt` (446 checks, ALL HOLD; old = `git show HEAD:`):

* every `ours`, `zhou`, `pp`, `minus_t71`, class, `n30_minus_n20`, and every `|rel_pct|` bit for bit equal; every class cell equal;
* `rel_pct` now equals `(ours - Zhou) / |Zhou|` in every row and column; sign flipped exactly in the rows with a negative reference;
* `table.md`: the header cell; the rule paragraph (added); 15 sign cells = rel % of Z8, Z8d, Z9a, Z9b, Z9c in the T71, N20, N30
  columns; 6 station / S6 cells of Z9b, Z9c; the Z8 "rel" of the two prediction lines. No other line differs.
* prediction HIT / HIT, columns, checks, Z9a block: equal.

Signs now printed (N20 / N30): Z8 -14.48 / -14.71, Z8d -15.65 / -15.82, Z9a -0.72 / -0.14, Z9b +10.62 / +1.08, Z9c +10.98 / +0.89
(L300's). T71 stored column: Z8 -14.09, Z8d -15.27, Z9a -4.55, Z9b +7.45, Z9c +7.90.

Tests (first, seen failing: 5 failed / 21 passed before the code): `tools/tests/test_l5tw_t131_read.py` 26 passed; with the T129 /
T135 / T135b reader tests 108 passed; `ruff check` and `ruff format --check` clean. One-mesh, refusal and stand-in paths unchanged.

## 2. D1 against D2 nodal: measured, tool NOT changed

`d1_power_measure.py` -> `d1_power_measure.txt` / `.json`; stored nodal products of T128 and the runs' own `rotor_performance.csv`.

| | N20 (cut_n20-11800099) | N30 (cut_n30-11800097) |
|---|---|---|
| D1 nodal now (csv power) | -4.140572 pp | -4.122501 pp |
| D2 nodal | -4.139779 pp | -4.121636 pp |
| D1 nodal with power = omega x torque | -4.139779 pp (= D2 to 5e-15) | -4.121636 pp (= D2) |
| move of D1 | +0.00079 pp | +0.00087 pp |
| D1 gap to q0 / rel to q0 | -0.1787 -> -0.1780 pp / +4.512 -> +4.492 % | -0.1607 -> -0.1598 / +4.056 -> +4.034 % |
| class or verdict strings that change | none | none |

CAUSE: not rounding and not another omega. The column `Aero Power Rotor Equivalent [W]` is the solver's phase sum
(`rotor.py` `_rotor_power_phase_sum`): P(t) + P(t - T/3) + P(t - 2T/3) of the SINGLE-blade power, linearly interpolated. Its mean
over the last revolution (52.07 - 60 s) therefore averages the single-blade power over three windows, two of them earlier
(49.42 - 57.35 s and 46.78 - 54.71 s), where the mean torque is 21.5 / 3.4 ppm (N20) and 22.0 / 5.1 ppm (N30) lower than in the
last revolution (the 794-sample window is 0.0035 s longer than a revolution, and the run is not exactly periodic). The mean of the
three windows is -8.28 ppm (N20) / -9.02 ppm (N30) against the current one: exactly the -8.27 / -9.02 ppm of csv power against
omega x torque. Checks: single-blade power = omega x torque to 2e-9 (so no omega or rounding term); the column rebuilt from the
single-blade column to 4e-7 per row (csv digits). The torque and thrust of the same row are read on the last revolution alone,
so D1 nodal is the one row of the table averaged over a different time window.

PROPOSAL (the user's): form the flexible nodal power in `tools/l5tw_t65_nodal.py` `flexible_values` as omega x (blades x mean
`Aero Torque`), as the rigid side does. Measured effect: D1 nodal -4.1406 -> -4.1398 (N20), -4.1225 -> -4.1216 (N30); D1 = D2
exactly; no class changes (resolved- / resolved-). It moves a printed digit of the closing table, hence not applied.

## 3. Stale status text: a dated "STATUS UPDATE 2026-12-27" block at the top, nothing else changed

* `logs/l5_twoway/t128/RESULT.md`: acceptance given (S21, L285), closing table by L317, with the declared compensation.
* `logs/l5_twoway/t135/table_box_n20.md`: box_n30 finished, failed `converged_ok` (5998 of 5999), read only as a labelled diagnostic
  (L315, L316, L318; `diagnostic_n30/`). NOT regenerated: the tool prints "run not finished" for every case it does not read
  (`tools/l5tw_t135_read.py` `_health_lines`), so a regeneration would print the same; `result_box_n20.json` untouched.
* `logs/l5_twoway/t135/t135b/RESULT.md`: verified, PASS (L316). The stale line is now line 118 (was 113).
* `cases/l5_twoway_rated/README.md`: run and closed (L317); pointer to `COMMENTS_ERRATA.md` (last line of the block).

## 4. Comments of the committed cases

`cases/l5_twoway_rated/COMMENTS_ERRATA.md`, generated by `make_errata.py` from the ten case folders (file, line and comment are read
from the files): 12 entries. The eight of L320 (b6) plus: the arithmetic of "5e-3 s = 0.0022 rev" is wrong in itself;
`include_pitching_moment` (inert key); "template" in the header of substituted instances. No case file edited (`git status` clean
for the ten folders).

## 5. Lines of `docs/validation_l5_two_way.md` to update (not edited here)

* 206 - 208 ("`table.md` prints the opposite sign ... known defect") and the last column "as printed in `table.md`" of 211 - 220
  (219: "+14.48 / +14.71", 220: "+0.72 / +0.14"): `table.md` now prints the corrected sign; the old print is in
  `table_2026-12-26_wrong_sign.md`. 224 ("printed +15.65 / +15.82") likewise.
* 225 - 228 (Z9b / Z9c): the table now prints the stations and no S6 statement for them.
* 1152 - 1154 (item 2), 1190 - 1192 (item 12): corrected by regeneration. 1193 - 1197 (item 13): cause and size in section 2 here.
* 1164 - 1173 (items 5, 6, 7) and 1176: each file now carries a status block; item 5's line number is 118.
* 648 and 1174 - 1175 say "100 s" is in the headers of `solid.yaml`, `fluid.yaml` and `precice-config.xml`: `fluid.yaml` has no
  "100 s" (0 matches in the ten folders). Item 8 can point to `COMMENTS_ERRATA.md`.

## FINDINGS

1. `result.json` of T131: `rel_pct` of Z5 / Z6 (negative references, -13.04 / -8.38) had the wrong sign too. They are not printed
   (those rows are judged by the gap in pp) and L300 does not name them; under the one rule they are flipped as well
   (N20 Z5 -13.54 -> +13.54 %), the reader's value kept in `rel_pct_t71_reader`. JSON only; no table cell.
2. The sign was wrong in the "T71 stored" column and in the Z8 item of the prediction lines as well; both corrected.
3. Z7 / Z8 at N30 are extrapolated from the same extra slab (z 117.003) as Z9b / Z9c; their S6 statements are kept (L300: without
   that slab 13.8562 / -1.3987, same classes), but they too compare reads continued from different last slabs.
4. The reader's `zhou.md` / `zhou.json` in `t131/zhou_n30/` say "last slab z 117.00 (0.75 m inboard of the tip)": a hard-coded text
   of the T71 reader (`zhou_read.py:101`), wrong for N30 (0.75 m inboard is z 116.25; the tip is at z 117). Not edited (T71 reader).
5. `logs/l5_twoway/t131/read_chain_check/table.md` (the stand-in, "NOT a T131 result") still has the old header and signs: not
   regenerated (not asked; its run is T71's).
6. `tools/l5tw_t135_read.py` words a case that failed a gate, or was not requested, as "run not finished" in a one-mesh table.
7. `tools/l5tw_t131_read.py table` deletes `table.md` and `result.json` when it refuses (by design): it also depends on `sacct`
   still knowing jobs 11800873 / 11800874; once they age out of the accounting window the table cannot be regenerated.
8. D1 nodal: the csv's `Omega [rad/s]` column has 4 decimals (0.7917, +2.4e-5 from the true value): unusable as omega; nobody uses it.
9. `tools/l5tw_t5_rigid.py`, `tools/l5tw_t58_axial.py` and others are modified in the working tree by other workers; the 108 tests
   above ran on that tree.
