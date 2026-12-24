# T118 Step B pre-set, addendum 2 (ADOPTED 2026-12-24): the growth sub-check of G-H over whole revolutions

**User decision (verbatim, 2026-12-24):** "si" to: "¿adoptas el addendum 2 (crecimiento de max |U| medido sobre revoluciones completas, límite 1.001 intacto, FAIL literal conservado) para poder leer TG1–TG5?"

**NOT BLIND to the growth values:** this was written after the literal gate failed and after the replacement's values were known. It was written BEFORE `rows` or `compare` was run on either run. `STEP_B_PRESET.md` (39b8a3bd...) and `ADDENDUM1_PROPOSED.md` (cb860fb6...) are not edited.

## 1. What failed literally

G-H, sub-check "growth <= 1.001" (`l5tw_t58_health.growth`: max of `Max Disp [m]` over the last 5 s / max over the previous 5 s, at 60 s):

| run | value | limit | literal verdict |
|---|---:|---:|---|
| N20 11797715 | 1.0014168236857866 | 1.001 | FAIL: NOT HEALTHY |
| N30 11797716 | 1.001475878533977 | 1.001 | FAIL: NOT HEALTHY |

Record: `read/n20/gates/gates.json`, `read/n30/gates/gates.json`. **These literal FAILs stay on record as superseded**; the files are not edited or regenerated.

## 2. Why the measure is wrong for this case

The revolution is 60 / 6.45 = 9.3023 s, so 5 s is 0.537 revolution and the two windows cover different azimuths. With gravity on, max |U| carries a 1P ripple of about 12 % of its mean peak to peak (0.119 on both meshes; 0.019 in the rated reference without gravity, 11790528). The ratio therefore depends on the end time: swept over 50-60 s it runs from 0.953 to 1.036 on both meshes. The limit came from the rated case without gravity (T51) and the pre-set did not adapt the windows.

## 3. The replacement

**Growth = max |U| over the last whole revolution (60 - T, 60] / max |U| over the previous whole revolution (60 - 2T, 60 - T], T = 60 / 6.45 s. PASS iff <= 1.001 (limit UNCHANGED).** Every other G-H sub-check is unchanged (windows, converged, iteration ratio, non-finite, root failures in the read window, drift <= 1e-4), as is every other gate, band, reference, window and definition of the pre-set.

Computation: `read/growth_diagnostic.py` (sha256 565efe4bf21ba969ec5e69ab768dda49e627a328ed7f6a9b1b47916a5b385002; output `read/growth_diagnostic.out`, sha256 9080abbdf2ba9b28d35ed81b70a7f8b07e15b42c4eebc9dfa22f110d208ef5b8), column `Max Disp [m]` of `bem_fsi_results/bem_report.csv`, the column the literal gate uses; the number is the first one of its line "whole-revolution max ratio, last/prev".

| run | value | limit | sub-check |
|---|---:|---:|---|
| N20 11797715 | 1.0000000 | 1.001 | PASS |
| N30 11797716 | 1.0000008 | 1.001 | PASS |

## 4. What had been seen when this was written

* The gates products, including `tip_rev_flap` of `gates.json` (last-revolution mean of the participant's `Tip Disp Y`): **11.4355 m (N20), 11.4085 m (N30)**. It is not TG1 (other point, frame and averaging) but hints at it.
* The growth / drift ratios (`read/growth_diagnostic.out`; `read/tipflap_drift.py`, sha256 8c12530424fc8aa003a37924abfd96cb21e3ea4d8e2d2d38745dbe69c5dacb83).
* TG6 / TG7 (rigid twins, 2026-12-23). **No TG1-TG5 value.**
