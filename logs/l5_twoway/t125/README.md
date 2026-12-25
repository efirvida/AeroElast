# L5 T125 PRE-SET (odd/tasks/l5-two-way.md L272): the static mesh convergence of the twist, repeated on the corrected mesher

Written after the tools `tools/l5tw_t125.py`, `tools/l5tw_t125_read.py` and their tests (synthetic data only) and BEFORE any number of this unit: no mesh, load, solve, read or mode of T125 exists. Hash in `preset_sha256.txt`, time in `preset_time.txt`; the tools and the job script refuse to run on a mismatch. Later changes are `README_addendumN.md` with their own hash.

**Boundary.** Static, linear, clamped root, T119's common load (mean strip loads of the N30 coupled run through each mesh's own current projector). No coupled run. No change under `src/` or `crates/`, to the mesher, the quality gate, a band, a default, an estimator, an anchor or a registry. No statement about agreement with OpenFAST (L264).

**Question.** With the trailing-edge strip fixed (commit f7f18809, `gmsh_skin.py` 319844a8...), what of the outboard twist converges with the mesh, to what band, and up to which height?

## 1. What has been seen (NOT BLIND)

Everything of T119 - T124, including the T123 verifier's "filled" counterfactual on all seven meshes (flat cut, L1, K and K_eff at z 94 - 97 m and 0.95 R; its ranges and spreads) and T124's before / after on N20_S20 and N30_S30 (ring and flat cut, L0 and L1). Not seen on the corrected mesher: any read on the other five meshes as built by the mesher itself; the ring, the box reads and L0 over the seven meshes; the modes; the inertia; the rotations.

**Expected** (so that a surprise is visible; no reason to change a rule):
* Flat cut + L1, four finest, 0.05 deg: unbroken to z 94.0 m (K_eff) and 98.5 m (K); worst K_eff height near z 112 m, about 0.27 deg.
* 0.6 R passes everywhere. 0.8 R passes with the flat cut and fails with the ring (N30_S30 - N20_S20 about 0.12 deg). 0.95 R fails with the flat cut under K_eff (about 0.17 deg).
* The box on the flat cut with L1 is within 0.05 deg to about z 109 m.
* The z 95.3 m panel mode is gone. The softest remaining modes are at the web end and beyond it (z 112 - 114 m). K_eff keeps its negative eigenvalues at the unfloored web end.

## 2. What is run

**Meshes** (T119's, chord c / N, span c / S, `min_band_elements` 2, quality gate on, webs tapering to zero): N15_S30, N20_S15, N20_S20, N20_S25, N20_S30, N30_S30, N40_S30, rebuilt into a mesh cache of this unit that starts empty. Scan facts re-taken with T119's `mesh-one`: gate, counts, participant mesh a vertex subset of the shell mesh. A mesh that the gate now rejects is reported, not bypassed; the seven-mesh columns are then NOT EVALUABLE.

**Operators.** K (aero load only); K_eff = K + K_G + K_SP (aero + centrifugal load). **Loads.** L0 production (minimum norm per node); L1 the same strip force and moment per unit skin area (T123's `respread`; the field is stored).

**Reads**, each as increment from its OWN value at eta 0.25 (linear between strips):
* R0 production ring (skin wall-length weights).
* R1 flat cut of the skin.
* RB **the box read of the headline**: rigid in-plane rotation of the wall between the webs on the same flat cut (T123's `split_twist`, "box"). No value where two webs are not cut (at and beyond the web end, z 112.2 m).
* RS production's `box_skin` on the rings, exactly as the code returns it: it falls back to the ring where a section has no box. The fallback heights are listed per mesh.

RB and RS are different quantities from the section twist R0 / R1, not better estimates of it.

**Heights**: T123's 72 (z 85.0 - 113.0 m every 0.5 m; the 12 production strips in that range; 0.6 / 0.8 / 0.95 R, linear between strips).

Also: tip flap and edge, T119's rotation statistics, number of negative eigenvalues of K and K_eff on all seven meshes (LDL^T), and the 24 lowest pairs of `K_eff x = mu K x` on N20_S20, N30_S30, N40_S30.

## 3. The rule (T123's, unchanged)

* A height passes if the seven meshes (label ALL MESHES) or the four finest, N20_S25 / N20_S30 / N30_S30 / N40_S30 (FOUR FINEST), agree within the band. **Strict band** max(1 % of the N40_S30 value, 0.01 deg), the criterion of record; **engineering band** 0.05 deg, always labelled. Profile verdict = the worst height.
* Both spreads are reported at every height. A height where a mesh has no value is NOT EVALUABLE.
* T119's family verdicts at 0.6 / 0.8 / 0.95 R: chordwise N15 / N20 / N30 / N40 at S30, spanwise S15 / S20 / S25 / S30 at N20, with its band and its estimate of the remaining error.

**Headline: the unbroken range.** On the 0.5 m grid, from z 85 m outward, the last height before the first that fails; for each read x load x operator, both bands, once for the four finest and once for the seven meshes. A later stretch that passes again is not part of it. The same range with the 12 strip heights included is printed beside it; where it is shorter, the shorter one is the one quoted in the plain statement. The as-built meshes (T123's stored fields) go through the same functions and stand beside it.

**Pair difference** N30_S30 - N20_S20 (the coupled-run sizings) at 0.6 / 0.8 / 0.95 R per read, load, operator.

## 4. What the outcomes mean, fixed now

* "Converged" is always written with band, read, load, operator, height range and mesh set. If the seven-mesh range is shorter than the four-finest one, both are stated.
* A twist number at a radius **can be reported with a mesh uncertainty** iff that radius passes and lies inside the unbroken range of its read x load under BOTH operators. The uncertainty is the four-finest spread there, with the seven-mesh spread beside it. It covers the meshes tested only: no spanwise size below c / 30 exists (quality gate), and a steady chordwise drift means the spread understates the error. T119's estimate of the remaining error is quoted where it exists.
* A radius that fails has no mesh-converged value for that read and load; its spread is a lower bound of the mesh uncertainty.
* A pass is a statement about this static problem at fixed loads. It says nothing about coupled runs or about whether a linear shell is the right model there.

## 5. What stands in the way where it fails

* **Wall.** At every 0.5 m to the web end and at 0.95 R, the flat-cut twist is split exactly into box rotation and the contributions of caps, suction / pressure trailing panel and nose. The part with the largest four-finest spread is named, with its laminate (thickness, foam) and deflection. Beyond the web end no split exists: "no webs" is then all that is said.
* **Mode.** The z 95.3 m panel mode is GONE on a mesh iff none of the computed pairs peaks in the trailing panel at z 94 - 96 m; the highest mu computed is stated, because such a mode could still exist above it. Softest remaining mode = the lowest mu, with height and region.

## 6. Gates (a failure withholds what depends on it)

* Backward error of every solve <= 1e-12.
* Load of every mesh (L0 and L1) against this unit's N30_S30 L0: force <= 1e-9, moment about the hub <= 1e-3, relative.
* **Control.** This unit's `solve`, in an overlay of the repository whose only difference is the pre-fix `gmsh_skin.py` (2280cdc9, ee3b527a...) and with its own mesh cache, on N20_S20 and N30_S30: L0 ring and `box_skin` strip reads against T119's stored ones <= 1e-9 deg, same missing strips.
* This unit's read functions on T123's stored fields of all seven meshes: R0 and R1 against T123's stored profiles, RB against its post hoc box profile (N40_S30, up to its reference value) <= 1e-9 deg.
* This unit's reads on its own fields against the production participant's strip reads (ring and `box_skin`) <= 1e-9 deg.
* T124's stored "after" values on N20_S20 and N30_S30: strip reads and R0 / R1 profiles <= 1e-8 deg, tips <= 1e-8 m.

## 7. Jobs

`scripts/slurm/l5_t125.sbatch`; `--ntasks` only; tool files frozen in a snapshot that the job checks; TMPDIR and mesh caches under `$SCRATCH/tmp/t125/`. Mesh scan and a smoke without factorisation first.
