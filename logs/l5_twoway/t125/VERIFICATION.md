# T125 independent verification (read-only; corrected mesher f7f18809)

**Bottom line.** The numbers are right and the main conclusions hold.
- On this mesher the linear static twist, read on a flat cut, is mesh-converged to 0.05 deg out to about z 93.5 m with the production load. 0.8 R (z 92.81 m) lies 0.7 m inside that limit. The mesh uncertainty there is about 0.04 deg (the worker's "0.03" rounds down).
- At 0.6 R it is 0.02 deg or better. At 0.95 R there is no converged section twist: under K_eff at least 0.10 - 0.17 deg between the four finest meshes and 0.28 - 0.45 deg over all seven (K alone: 0.05 - 0.07 and 0.08 - 0.15).
- The production ring read carries 0.10 - 0.13 deg at 0.8 R. That is an error of the read, not of the displacement field.
- At 0.8 R the trailing-edge skin assumption (rule X against U, 0.08 deg) is larger than the flat-cut mesh uncertainty.
- All of this is linear statics at fixed load. It says nothing about coupled runs or OpenFAST.

Method: my own cut code (no import from `tools/`), run on the stored displacement fields of all 7 meshes x 2 loads x 2 operators. Box read in two versions: (a) the worker's rule re-coded, (b) mine, the skin arcs between the actual web-skin junctions. No solves, no jobs, nothing written in the repository. Scripts and outputs: `$SCRATCH/tmp/t125_verify/`.

Terms: L0 = per-node (production) load, L1 = per-area load. "Four" = N20_S25, N20_S30, N30_S30, N40_S30. "Seven" = all meshes. Twist = increment from eta 0.25, in deg.

## Verdict per item

### 1. Pre-set and order: CONFIRMED, one labelling gap
- The README hash is 248fa1ae..., as recorded, stamped 00:04:12. The first job started 00:04:33 and the first cached mesh is 00:08:44. All six job logs print `README.md: OK`; every process returned 0.
- The tool files are dated 00:02:00 and 00:03:24. The final hashes match, and the read tool equals its snapshot.
- Limit: README and results entered git in one commit (00:54:43), so the order rests on file times and job logs, not on git.
- Labelled POST HOC as they should be: the check from z 30 m, `box_skin` without its fallback heights, the cut at 0.95 R itself.
- Not labelled, though they come from `posthoc.py`: the rows for the softest skin mode, the softest mode inboard and the z 97.7 m mode in the section 5 table, and the "negative at 71 - 72 of 72 heights" count.

### 2. Own reads: CONFIRMED
Flat cut: largest difference from the worker over the 57 grid heights, 7 meshes and 4 cases is 2e-13 deg. Box version (a): 3e-13 deg.

Last passing height from z 85 m, 0.05 deg, 0.5 m grid (four / seven):

| read + load | operator | worker | mine |
|---|---|---|---|
| flat cut + L0 | K | 93.5 / 93.5 | 93.5 / 93.5 |
| flat cut + L0 | K_eff | 94.5 / 93.5 | 94.5 / 93.5 |
| flat cut + L1 | K | 98.5 / 93.5 | 98.5 / 93.5 |
| flat cut + L1 | K_eff | 94 / 92.5 | 94 / 92.5 |
| box + L1 | K | 112 / 112 | (a) 112 / 112; (b) 112 / 112 |
| box + L1 | K_eff | 109.5 / 109.5 | (a) 109.5 / 109.5; **(b) 111.5 / 111.5** |

- A 0.1 m grid finds no hidden failure inside any of these ranges (flat cut + L0: 93.7 / 93.7 under K, 94.8 / 93.5 under K_eff).
- So the box limit under K_eff depends on how the box edge is defined, by 2 m.

K_eff at the three radii: N40_S30 value; spread of four; N30_S30 - N20_S20. Mine equal the worker's to the digits shown. The ring row uses the strip values the production participant stored.

| read + load | 0.6 R | 0.8 R | 0.95 R |
|---|---|---|---|
| ring + L0 | -0.271; 0.002; -0.000 (L273 prints 0.000) | -1.829; 0.097; +0.119 | -4.168; 0.141; +0.016 |
| flat cut + L0 | -0.271; 0.002; -0.001 | -1.829; 0.026; +0.020 | -4.181; 0.103; +0.014 |
| flat cut + L1 | -0.277; 0.001; -0.001 | -1.845; 0.014; -0.007 | -4.227; 0.157; -0.073 |

These values are interpolated linearly between strips about 2.4 m apart. Cutting at the radius itself gives (K_eff):

| read + load | 0.8 R | 0.95 R |
|---|---|---|
| flat cut + L0 | -1.821; 0.028; +0.014 | **-4.276; 0.144; -0.016** |
| flat cut + L1 | -1.833; 0.025; -0.011 | **-4.274; 0.169; -0.109** |

Under K, flat cut + L0 at 0.8 R has spread 0.034 between strips and **0.038** on the exact cut.

### 3. Control: CONFIRMED, it is a real control
- The overlay's `gmsh_skin.py` hashes to ee3b527a..., identical to `git show 2280cdc9:...`. It is the only file that differs from the repository in `src/aeroelast` and `tests/support`.
- The control JSONs record that `aeroelast` and the mesher were imported from the overlay. The tool refuses to run if the hash or the cache key does not match.
- The two pre-fix meshes were built fresh in their own cache, under other keys than the corrected ones.
- Stored agreement with T119: at most 2.2e-12 deg.
- Limits: two of seven meshes. It proves the chain is unchanged, not that the physics is right.
- The gates "T123 profiles" and "own reads against production" run the same functions on the same data. The worker says so.

### 4. Is "four finest" doing the work? Only for one headline number
The subset is inherited from T123 and fixed in advance. It drops N15_S30 (coarsest chordwise) and N20_S15 and N20_S20 (coarsest spanwise), which is defensible on mesh grounds.

| claim | seven-mesh result | outlier | does the subset matter? |
|---|---|---|---|
| flat cut + L0 to 93.5 m | the same, 93.5 | none: every 4-mesh subset reaches at least 93.5 | no |
| flat cut + L0, K_eff, 94.5 m | 93.5 | N15_S30 | 1 m |
| **flat cut + L1, K, 98.5 m** | **93.5** | N15_S30, then N20_S15 | **yes: only 6 of 35 four-mesh subsets reach it; dropping N15 alone gives 95.5** |
| flat cut + L1, K_eff, 94 m | 92.5 (short of 0.8 R) | N15_S30 | 1.5 m |
| box + L1, 112 / 109.5 m | the same | **N40_S30, the finest** (K_eff) | no |
| 0.8 R, flat cut + L0, K_eff, 0.026 | 0.026 | none | no |
| 0.8 R, flat cut + L1, K_eff, 0.014 | 0.046 | N15_S30 | factor 3 |
| 0.95 R, flat cut, K_eff, 0.103 / 0.157 | **0.338 / 0.279** | N15_S30 | factor 2 - 3; it fails either way |

- This is not selection, but 98.5 m should not be quoted without 93.5 m beside it.
- For the box, and for the flat cut + L0 under K near z 94 - 95.5 m, the limit is set by the finest mesh. Leaving N40_S30 out would extend the range. The solution is still drifting, so the spreads are lower bounds.

### 5. Production ring at 0.8 R: CONFIRMED, and the cause is the read
- Spread of four 0.097 deg and N30_S30 - N20_S20 +0.119 deg. The same displacement fields on the flat cut give 0.026 and +0.020.
- It comes almost entirely from one strip, z 93.12 m, which carries 87 % of the 0.8 R interpolation. Ring minus flat cut there: N20_S20 **-0.057**, N30_S30 **+0.061**, N20_S30 -0.023, N40_S30 -0.001 deg.
- Reading the cut at the ring's own mean height does not remove it on N20_S20 and N30_S30 (-0.056, +0.057). It does on N20_S30, whose ring sits 0.12 m off the strip. These rings are not flat: they extend 0.05 - 0.32 m along the span. That non-planarity is the mechanism is my inference, not a test.
- The two coupled-run sizings are the two worst cases, with opposite signs.
- The ring can fail much harder: N15_S30 at z 95.51 m is off by +0.49 deg.

### 6. Modes and the indefinite K_eff: CONFIRMED; harmless at 0.8 R; one omission
- The z 95.3 m panel mode is gone on the three meshes: no computed pair peaks between 92 and 97.7 m. It is only excluded below the highest mu computed (0.573 / 0.529 / 0.481).
- The negative web-end modes (-0.250 / -0.961 / -3.387) are confirmed, with negative-eigenvalue counts 0, 1, 1, 1, 1, 1, 2.
- **Omitted by RESULT.md and L273:** K_eff also has nearly singular POSITIVE web-end modes: mu +0.013 on N30_S30, +0.041 on N40_S30, and in T123's as-built meshes +0.007 on N20_S30 and +0.089 on N20_S25. These, not the negative ones, give the metre-size web displacements (0.9 - 1.8 m) and probably the 57 rad.
- I computed the exact share of the web-end modes in the flat-cut twist from the stored vectors and load products (corrected fields for N20_S20, N30_S30, N40_S30; as-built for N20_S15, N20_S25, N20_S30):
  - 0.8 R: at most **0.0005 deg**.
  - 0.95 R: negative modes at most 0.0015, near-singular ones at most **0.008 deg** (N20_S30).
  - Box at z 112 m: up to 0.03 deg.
- So the indefinite K_eff does not put the 0.8 R twist in doubt. At 0.95 R it is small beside the 0.10 - 0.45 deg spread. It does matter for the box's near miss there.
- **1 mm web floor** (T123 fields F1 - base, before the fix, N20_S20 and N30_S30, my cut): at most 0.0002 deg at 0.8 R and 0.007 deg at 0.95 R on the exact cut; largest 0.014 deg at z 112.5 m, and 0.018 deg for the box at z 112 m. It removes the negative mode on both and lifts N30_S30's lowest web mode to +0.234. NOT CHECKED: any floored mesh on the corrected mesher, and the floor on the other five meshes.

### 7. What is reportable
| worker's statement | verdict |
|---|---|
| 0.6 R, every read | supported (seven-mesh spread at most 0.03); the range condition rests on a post hoc check, as stated |
| 0.8 R, flat cut, 0.03 deg with the production load | supported, but **say 0.04**: 0.034 (K), 0.038 on the exact cut |
| ring at 0.8 R not reportable | supported |
| box to 109.5 - 112 m with L1 | supported; it is another quantity, and the load is not the production one |
| 0.95 R not reportable | supported for the flat cut and the ring. **For the box + L1 it is a coin toss:** version (b) on the exact cut passes under both operators (0.024 K, 0.042 K_eff); version (a) gives 0.040 and 0.056 |

Mesh uncertainty I would attach (engineering judgement; full width between meshes, production load, not an error bound):

| radius | flat cut | production ring | largest other known sensitivity |
|---|---|---|---|
| 0.6 R | 0.02 deg (0.002 between the four finest) | 0.02 deg | X against U at 0.7 R: 0.02 deg; not measured at 0.6 R |
| 0.8 R | **0.04 deg** | **0.10 - 0.13 deg** | **X against U: 0.08 deg** (N20_S20 only) |
| 0.95 R (K_eff) | none; at least 0.10 - 0.15 between the four finest, up to 0.45 with the coarsest | none; at least 0.14, up to 0.34 | X against U 0.06 deg; strip interpolation 0.05 - 0.12 deg (flat cut) |

Outboard of about z 94 m a larger caveat than any of these is that T123 found the skins buckling at a few per cent of the aero load, before the fix; not repeated.

### 8. Overstatements and errors
See the findings. The rest of RESULT.md that I checked (0.12 - 0.17 deg shift, tips, mode table) agrees with the stored data.

## Findings by severity

**High:** none. No headline number is wrong.

**Medium**
1. **L273 has a false sentence:** "Under the strict band no read x load passes from z 85 m with the per-node load." It holds for the ring and the flat cut only. RESULT.md's own table shows box + L0 passing to 89.5 / 90 m and `box_skin` + L0 to 88.5 / 89 m (four finest).
2. **Selective post hoc report at 0.95 R.** RESULT.md quotes the exact-height cut only for the box, where it helps. The same output shows flat cut + L0 under K going from 0.050 (listed as passing) to **0.070, a fail**. That near miss should be withdrawn.
3. **Strip interpolation at 0.95 R is not mentioned.** On N40_S30 it shifts the box by 0.17 - 0.18 deg (L1: -3.150 against -2.968 under K) and the flat cut by 0.05 - 0.12 deg, because the outer strip (z 112.22 m) sits at the web end. This is as large as the mesh spread.
4. **L273 gives only the four-finest spread at 0.95 R** (0.103 / 0.157), not the seven-mesh one (0.338 / 0.279).
5. **The near-singular web-end modes are not reported** (item 6).

**Low**
6. "0.03 deg" at 0.8 R should read 0.04.
7. The box limit of 109.5 m under K_eff depends on the box-edge definition (111.5 m with mine).
8. "What remains is the bending of the suction trailing panel" is the L1 picture. RESULT.md says further down that with L0 the box spreads too, to 0.13 deg.
9. Missing POST HOC labels (item 1).

## Not checked
The solves themselves (I relied on the stored fields and gates), the `box_skin` ranges, the T119 family labels, modes on the four other corrected meshes, rule X on any mesh but N20_S20, and anything coupled or nonlinear.
