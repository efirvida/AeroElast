# L5 T131 pre-set, addendum 1 (written 2026-12-26 while both runs are in flight, before any of their numbers is read)

Two readings of section 4 of `README.md`, fixed here so that the reading tool (`tools/l5tw_t131_read.py`, written and dry-validated on run 11792251 only) applies a rule stated beforehand:

1. `tools/l5tw_t61_health.py --windows 6000` is named without a reference run. The verdict is required against BOTH references: run 11790528 (the reference of T126 / T129) and the T32 run that T71 used. A run that fails either is not read.
2. The `flat_cut` fallback strips are listed; they gate no Z row. If the outermost BEM strip (the one Z9a reads) is a fallback strip, Z9a is labelled "fed by ring (fallback strip)" and is not presented as a `flat_cut` read.

Nothing else of the pre-set changes.
