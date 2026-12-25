# T116 PRE-SET (written after DIAGNOSIS.md, before any test, any edit under src/ and any "after" number)

**Seen before this text:** everything in DIAGNOSIS.md, including the outputs of T113's floor on the unfixed code, and the probe of "Limit" below.

## Intended behaviour
A band of zero width is a band that is not there: the blade definition names no reinforcement at that station. The two span rules at `keypoints.py:171-200` (hold the first width inboard, taper the last one outboard) exist to avoid a geometric step where a band begins or ends; with no band anywhere there is no beginning, no end, nothing to hold or taper.

**Rule Z (to be implemented).** An all-zero band stays zero at every station, and `definition.leband` / `teband` are not written. The existing clamps then give the NuMAD regions their minimum width (LE 1 % of the side arc on each side; TE 2 % HP, 4 % LP): the 12-region topology needs non-empty regions; they are bookkeeping, not material. LE and TE are treated independently. Bands with any nonzero entry: unchanged, bit for bit.

## Other defensible rules (not implemented)
- **F**, a floor of 1e-6 mm in src/ (T113's workaround): expected to give the same arrays as Z, but writes a fictitious width into the definition.
- **E**, a clear error instead of the numpy one: refuses a valid definition.
- **N**, Z plus dropping the reinforcement layer from the legacy stacks where the width is zero. It differs from Z only for a yaml with zero width AND nonzero thickness.

**Limit of Z, measured before (probe on the unfixed code with the floor):** eta 0.90 section, 30 m long, reinforcement thickness set to 2 mm by hand: the legacy stacks hold 0.0028 m3 (LE), 0.0057 (TE SS), 0.0028 (TE PS) in the minimum-width regions. The code already does this at the zero-width stations of a partly zero band. No station of the official blade is such an input (its thickness is zero wherever its width is), and no mesher reads the stacks. On the official definition Z and N add the same: nothing. So Z satisfies "no material the definition does not name" for it; N is the user's option for other inputs.

## Tests (`tests/models/test_keypoints_zero_band.py`)
1. LE only, TE only, both all zero: `generate` returns finite, ordered arrays; the definition's band stays exactly zero; the region widths are the minimum ones.
2. The same three cases equal a 1e-6 mm floor, bit for bit.
3. A zero LE band leaves the TE band edges as they were, and the reverse.
4. A constant-section yaml of eta 0.90 reads, with no reinforcement ply in the legacy stacks.
5. Characterisation, green before and after: leading zeros take the first width, trailing zeros taper by 0.75.

## Gates
- **g1** (a) `compare-scan`: official blade and every station that read before: all legacy digests and bands identical; stations that failed at line 165 and read with the floor: identical to the floor. (b) `compare`: official N20 and N30 meshes, before against after: every array byte-identical.
- **g2** the tests above, RED first for tests 1, 2, 3 and 4 with the ValueError of line 165.
- **g3** `scripts/check.sh quick`.
- **g4** `scripts/check.sh full --only` on the windIO reader and gmsh mesh modules of `tests/software/`, and `tests/validation/blade/v2/test_v2_blades_mesh_reproducibility.py`; no `--record`.

## Step 5
NOT APPLICABLE by the diagnosis: the mesher does not read the changed code's output, so no static solve is run. Condition: g1(b) passes on both meshes. If any array differs, step 5 runs with this rule: |change| of the flat-cut twist at 0.6 R and 0.8 R <= 0.01 deg AND tip flap change <= 0.1 % on both meshes: "the T126 coupled runs stand"; otherwise "the T126 coupled runs must be repeated on the fixed mesher" (0.01 deg is a quarter of the 0.04 deg mesh uncertainty of L274; a screening threshold, not an acceptance band).
