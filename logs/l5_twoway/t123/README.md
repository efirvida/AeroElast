# L5 T123 PRE-SET (odd/tasks/l5-two-way.md L267): do a flat-cut twist read and a per-area strip load give a mesh-converged STATIC twist over the outboard blade?

Written after the tool `tools/l5tw_t123.py` and its tests (synthetic data only) and BEFORE any number of this unit: no load, solve, read or mode of T123 exists. Hash in `preset_sha256.txt`, time in `preset_time.txt`; the tool and the job scripts refuse to run on a mismatch. Later changes are `README_addendumN.md` with their own hash.

**Boundary.** Static, T119's common load (mean strip loads of the N30 coupled run). No coupled run. No change under `src/` or `crates/`, to the mesher, the quality gate, a band, a default, an estimator or an anchor. No statement about agreement with OpenFAST (L264).

## 1. What has been seen (NOT BLIND)

All of T119 - T122 and the verifier's L266. In particular: `R1 + L0` on all seven meshes at 0.6 / 0.8 / 0.95 R (T122 addendum 3) and, from L266, near z 95 - 96.5 m; `R1 + L1` on N20_S20 / N30_S30 at the three radii and near z 95 m; `R2 + L0` for that pair at 0.8 R (0.064 deg). NOT seen: `L1` on the other five meshes, `R2` on the other five, any read over the whole profile, the web floor with `R1`, `R2` or `L1`, any mode on five of the meshes, buckling under the aero load, any nonlinear solve with this load.
Expected: `R1 + L1` passes the engineering band at 0.6 R and 0.8 R; under K_eff it FAILS near z 95 m and probably at 0.95 R, so the whole-profile verdict is expected to be NOT CONVERGED. The nonlinear solve is expected to stop early (T8 / T9: aero load at about 5 % on a coarse mesh; T56: centrifugal load at about 66 % on N20).

## 2. What is run

**Meshes** (T119's, chord c / N, span c / S, `min_band_elements` 2, quality gate on): N15_S30, N20_S15, N20_S20, N20_S25, N20_S30, N30_S30, N40_S30. Variants: `base` (webs taper to zero, as T119) and, on N20_S20 and N30_S30, `F1` (the mesher's own 1 mm web floor, as the production run meshes).

**Operators:** K (aero load only) and K_eff = K + K_G + K_SP (aero + centrifugal load).

**Loads** (every strip carries the same force and moment in all three):
* `L0` production: minimum-norm, equal weight per node.
* `L1` the same rule with weight = tributary skin area.
* `L2` INFORMATION, two meshes, no verdict: weight = area x sqrt((1 - xi) / xi), xi from the leading edge (thin-airfoil loading; an idealisation, not blade data).

**Reads** (each as increment from its OWN value at eta 0.25):
* `R0` production: the ring of the mesh node nearest the height, skin wall-length weights, production estimator.
* `R1` flat cut: the plane normal to the span at the height, skin only, affine fit weighted by the wall length measured on the cut.
* `R2` the ring nodes of `R0` with their wall lengths projected on the section plane, same estimator.

**Heights, fixed set P (72):** z = 85.0, 85.5, ..., 113.0 m (57 heights; the step is a fifth of the strip spacing and half the half-length of the z 95 m mode), the 12 production strip heights in that range (strips 36 - 47, z 85.96 - 112.22 m), and 0.6 R, 0.8 R, 0.95 R (linear between the two strips around them, as production). z = strip radius - 3.97 m.

## 3. The rule for (A)

At every height and for every read x load x operator, over the seven meshes:
* **ALL MESHES**: the seven values lie within the band. **FOUR FINEST**: N20_S25, N20_S30, N30_S30, N40_S30 lie within the band (this contains both last differences, N40 - N30 at S30 and S30 - S25 at N20). Otherwise **NOT CONVERGED**.
* **Strict band** (the criterion of record): max(1 % of the N40_S30 value, 0.01 deg), T119's.
* **Engineering band** (beside it, always labelled so): 0.05 deg. Reason: 0.05 deg of incidence changes the lift coefficient by 2 pi x 0.00087 = 0.0055, about 0.5 % of a section lift near 1, half of the 1 % the mesh rule allows on a reported quantity. It is a statement about size, not a substitute for the strict band.
* **Profile verdict** = the worst label over P. **Converged part** = the unbroken stretches of the 0.5 m grid whose label is FOUR FINEST or better.
* Reported at every height: seven-mesh spread, four-finest spread, N40 - N30, S30 - S25, N30_S30 - N20_S20 (the coupled-run pair). The worst and the best heights are named. T119's own label (Richardson etc.) is given at 0.6 / 0.8 / 0.95 R as information.
* "Converged" is never written without its band. No height, mesh or cell is dropped after the data.

**What each outcome means for a later `src/` change (engineering band, both operators):**
1. A read x load passes over all of P: evidence for that read and load over the outboard blade.
2. It passes at 0.6 R, 0.8 R and over an unbroken stretch, but not everywhere: evidence for the change on that part only; no claim outside it.
3. It fails at 0.6 R or 0.8 R under either operator: no support.
* `L1` is needed beside `R1` unless `R1 + L0` has the same label at every height and its largest four-finest spread is at most 1.25 times that of `R1 + L1`. `R2` can replace `R1` under the same test with the same load.
* Whatever the outcome, a coupled N20 / N30 pair and the anchors that use the estimator or the projector still have to be re-run before any change; this unit cannot replace them.

## 4. (B) web floor

`F1` minus `base` at every height of P, per read x load x operator, on N20_S20 and N30_S30. NEUTRAL iff the largest |difference| is <= 0.01 deg. The pair difference N30 - N20 is compared with and without the floor: the floor CHANGES THE MESH PICTURE iff it moves that difference by more than 0.02 deg at some height. Number of negative eigenvalues of K_eff with and without the floor (from the lowest pairs).

## 5. (C) the outboard panels

**(i) Where.** At z 94 - 97 m and at 0.95 R the `R1` read is split exactly (it is linear in the displacement) into: rigid rotation of the box (wall between the webs) + what the caps, the trailing panel on the suction side, the trailing panel on the pressure side and the nose add by moving relative to the box. The non-converging part is the one with the largest seven-mesh spread. For it: laminate thickness, foam, width, largest deflection relative to the box per mesh.
**Mode.** Lowest pairs of `K_eff x = mu K x` on all seven meshes (`base`) and on `F1` of the pair: the lowest mode with its peak in the trailing panel at z 94 - 97 m, and the lowest two beyond z 112.3 m. `mu` CONVERGES iff the last chordwise step (N30 -> N40) and the last spanwise step (S25 -> S30) are both <= 2 % and neither is larger than the step before it. Also the mode's own share of the `R1` twist per mesh.
**Buckling under the aero load** (production's K_G leaves the aero stress out): lowest factor lambda on the aero load of `(K + lambda K_G(aero)) x = 0` (parked) and `(K_eff + lambda K_G(aero)) x = 0` (rotating, `F1` only), `L0` and `L1`, on the pair. lambda < 1 means the linear prestressed panel would buckle before the full load.

**(ii) Nonlinear.** `StaticNonlinearSolver` (scheme newton) exactly as it is in `src/`, on N20_S20 `F1`: aero `L0`; aero `L1`; both again with the centrifugal load added as a dead load, all scaled by one factor lambda. 40 load steps, up to 80 attempts, 15 iterations per step, 2.5 h per case. An observer around the assembler only records states. N30_S30 only if N20_S20 reaches full load.
* Reaches lambda = 1: survival = nonlinear / linear (K for aero only, K_eff for the case with rotation) of the panel deflection and of the `R1` twist at z 95 m and 0.95 R; load history; a second run with half the step.
* Stops before: the lambda reached, the failure history, where the residual sits, and the ratio nonlinear / (lambda x linear K) AT the reached lambda. **No extrapolation to full load: the survival at the rated load is then NOT AVAILABLE.** No arc-length, damping or other solver is written here.
* Missing by construction in this solver: the spin-softening part K_SP (the centrifugal load does not follow the displacement); recorded, not worked around.

**(iii) Engineering statement**, from: the share of the strip force on the trailing panel and its deflection under `L0` / `L1` / `L2`; the buckling factors; a plate-strip estimate with stretching (edges that cannot approach: lower bound of the deflection; the linear value: upper bound); the nonlinear run if it says anything. It is labelled as judgement where it is one.

## 6. Gates (a failure withholds what depends on it)

* L0 of this process against T119's `load_<mesh>.npz`, nodes matched by coordinates: node by node, force and moment <= 1e-9 relative.
* `R0` on T119's STORED fields against T119's stored strip reads: <= 1e-9 deg, all strips, same NaN pattern. `R0` on this unit's own `L0` solves: <= 1e-8 deg (T122 measured 2.1e-9 between two factorisations; this is solver round-off, not the read).
* `L1`, `L2`: strip force and moment <= 1e-9; unit weights return the production field to 1e-9.
* `R1` against T122's `cut_twist` on the same field: <= 1e-9 deg. `R1` on this unit's `L1` fields against T122's stored area-load fields (N20_S20, N30_S30): <= 1e-6 deg.
* Backward error of every solve <= 1e-12. Split parts add up to `R1` to 1e-9 deg.

## 7. Jobs

`scripts/slurm/l5_t123.sbatch` (solves, modes) and `scripts/slurm/l5_t123_nl.sbatch` (nonlinear); `--ntasks` only; tool files frozen in a snapshot the job checks. Smoke first (no factorisation).
