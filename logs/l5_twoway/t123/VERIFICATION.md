# T123 independent verification: complete report

Read-only on the repository. Scripts and outputs: `$SCRATCH/tmp/t123_verify/`. All my runs have ended. No SLURM jobs.

**Bottom line**
- The unit's numbers reproduce. Its physical explanation is incomplete.
- **Blade definition:** the reference yaml has no core outboard of eta 0.816 (z 95.5 m). The remaining 2 - 5 mm skins do buckle, in linear theory, at a small fraction of rated load.
- **Model defect:** a trailing-edge strip 55 mm wide and about 1 mm thick is left unfilled by the mesher up to z 95.5 m. It causes about 70 % of the mesh spread at z 95.5 m (K_eff, L1) and none of it at 0.95 R.
- **Wrong attribution:** the "4 % / 1 %" buckling factors belong to z 114.7 m and z 112.2 m, not to the z 95 m panel.

Terms: R0 = production ring read; R1 = flat cut; L0 = production load; L1 = per-area load; K = aero load only; K_eff = with rotation. Twist is the increment from eta 0.25, in deg. "Four finest" = N20_S25, N20_S30, N30_S30, N40_S30.

## Part 1: the unit's numbers

**1. Hashes and order: CONFIRMED.** README `5a36499f...` (16:38:29) and addendum 1 `3b8b0d6b...` (16:51:51) match their files. Addendum 1 (budget, stop rule and linear reference of the nonlinear runs) came after the first nonlinear load step, as it states. The box rotation was not pre-registered; RESULT.md marks it POST HOC and L268 says "added after the data".

**2. Flat-cut spreads: CONFIRMED for R1; R0 not recomputed with my own code.** My own cut matches the stored R1 profiles to 4e-12 deg. Four-finest spread:

| read + load | operator | 0.8 R | 0.95 R | worst height | heights within 0.05 deg |
|---|---|---|---|---|---|
| R1+L0 | K | 0.046 | 0.052 | 0.092 at z 113.0 | 37 / 72 |
| R1+L0 | K_eff | 0.030 | 0.102 | 0.319 at z 95.5 | 38 / 72 |
| R1+L1 | K | 0.012 | 0.053 | 0.078 at z 113.0 | 45 / 72 |
| R1+L1 | K_eff | 0.023 | 0.160 | 0.310 at z 95.5 | 27 / 72 |

R0+L0 (0.109 / 0.069 / 0.228 K; 0.101 / 0.140 / 0.659 K_eff) is therefore NOT CHECKED independently.

"R1+L1 converges to 0.05 deg from z 85 to 93.5 m", tested every 0.1 m:
- Four finest meshes: TRUE at every height (maximum 0.035 K, 0.041 K_eff).
- All seven meshes: FALSE. The band is first exceeded at z 93.2 m (K) and 92.5 m (K_eff), reaching 0.056 and 0.122 deg.

**3. Localisation at z 95.5 m (K_eff, L1, seven meshes): CONFIRMED.** My own split gives the suction trailing panel 0.436 deg (unit 0.439) and the box 0.019 deg (unit 0.019).

**4. Nonlinear runs: the loss of convergence is real; its cause is not shown.**
- No set-up error found. The load scaling is consistent. Steps converge in 4 - 7 iterations, then 11 - 12 next to the barrier; eight step halvings do not pass it. The tolerance is reachable.
- At the last converged state I checked (aero L1, 4.04 % of the load) the tangent stiffness has no negative pivots, so that state is still stable. A limit point is not demonstrated.
- The largest residual is at z 95.23 m, on a node shared by the 1.02 mm strip and the 2.93 mm skin.
- "1.8 - 1.9 times linear" is like for like (same mesh, same load vector); I get 1.81 - 1.87 at z 95.5 m. For the cases with rotation the linear reference is K, not K_eff.

## Part 2: the physical question

### (i) Suction-side trailing panel: yaml against mesh (N30_S30)

By arc fraction from the trailing edge there are three zones:
- **strip** (below 0.01, about 55 mm): gelcoat + trailing-edge reinforcement (glass_uni); no skin
- **one skin** (0.01 - 0.08): gelcoat + outer triax skin + reinforcement or core
- **two skins** (0.08 to the spar cap): gelcoat + outer triax + foam core + inner triax

Total thickness in mm, averaged over the same elements, yaml / mesh. Gelcoat is 1 mm everywhere.

| eta | each triax skin | core (yaml) | reinforcement (yaml) | strip | one skin | two skins |
|---|---|---|---|---|---|---|
| 0.70 | 2.00 | 12.86 | 4.05 | 5.05 / 5.05 | 7.05 / 7.05 | 16.42 / 16.42 |
| 0.75 | 2.00 | 8.93 | 2.32 | 3.32 / 3.32 | 5.32 / 5.32 | 12.50 / 12.50 |
| 0.78 | 2.00 | 6.57 | 0.96 | 1.95 / 1.95 | 3.95 / 3.95 | 10.12 / 10.12 |
| 0.796 | 2.00 | 5.32 | 0.20 | 1.21 / 1.21 | 3.20 / 3.20 | 8.94 / 8.94 |
| 0.805 | 1.96 | 2.95 | 0.11 | 1.11 / 1.11 | 3.26 / 3.26 | 7.79 / 7.79 |
| 0.81 | 1.93 | 1.65 | 0.06 | 1.06 / 1.06 | 3.85 / 3.85 | 6.48 / 6.48 |
| 0.815 | 1.91 | 0.35 | 0.01 | 1.03 / 1.35 | 3.23 / 3.23 | 5.18 / 5.18 |
| 0.82 | 1.86 | 0 | 0 | **1.00 / 2.86** | 2.86 / 2.86 | 4.72 / 4.72 |
| 0.85 | 1.49 | 0 | 0 | 1.00 / 2.49 | 2.49 / 2.49 | 3.97 / 3.97 |
| 0.90 | 1.04 | 0 | 0 | 1.00 / 2.04 | 2.04 / 2.04 | 3.07 / 3.07 |
| 0.95 | 1.00 | 0 | 0 | 1.00 / 2.00 | 2.00 / 2.00 | 3.00 / 3.00 |
| 0.98 | 1.00 | 0 | 0 | 1.00 / 2.00 | 2.00 / 2.00 | 3.00 / 3.00 |

- **Where the core ends:** last non-zero station eta 0.7959 (z 93.1 m), tapering linearly to zero at eta 0.8163 (z 95.5 m). Beyond that only gelcoat and triax remain. Skin and core thicknesses in the mesh equal the yaml.
- **Bending stiffness D11 / D22 used by the elements (N m):**

| location | two skins | one skin | strip |
|---|---|---|---|
| z 92.4 m | 2241 / 1336 (a real sandwich) | 87 / 42 | 7 / 3 |
| z 95.4 m | 280 / 170 | 32 / 21 | 0.3 / 0.3 |

- **Reference surface:** skin nodes are at mid-thickness, laminates are centred on them, and bending-membrane coupling is included. No offset error found.
- **One-skin zone:** the z 95.3 m mode peaks there, near the edge of the inner skin (22 - 26 % of the way from trailing edge to web). RESULT.md does not mention this zone.

### (ii) The strip, 55 mm x 1 mm, z 91 to 95.5 m

**Origin**
- The yaml creates it: `Shell_skin` covers only arc 0.01 - 0.99 outboard of eta 0.3. The last 1 % carries gelcoat and trailing-edge reinforcement, which tapers from 4 mm at eta 0.70 to zero at 0.8163.
- The mesher leaves it unfilled: `fill_te_coating_cells`, `src/aeroelast/models/blade/numad/mesh_gen/gmsh_skin.py:1801`, called at `:2125`, was written to remove exactly this hinge. Its test `coating_only` (`:1819-1821`) requires every layer to be isotropic, so a trace of `glass_uni`, down to 0.003 mm, blocks the fill.
- Hence the jump from about 1.0 mm to 2.86 mm where the reinforcement reaches zero. The existing tests cover only gelcoat-only bands.
- **Not T116.** The gmsh mesh is built from the windIO topology, not from the legacy bands of `keypoints.py:165-169`. Basis: the code and T113's notes; I did not test it separately.

**Counterfactuals** (linear, same loads; the built N20_S20 control equals the stored T123 field bit for bit)
- *filled*: the 52 - 96 affected elements (eta 0.78 - 0.816) take the neighbouring laminate.
- *core kept*: filled, plus 5.3 mm foam held from eta 0.796 to the tip. Hypothetical, not the blade definition.

Flat-cut twist, L1, **K_eff**, built / filled:

| mesh | z 94 | z 95 | z 95.5 | z 96 | z 97 | 0.95 R |
|---|---|---|---|---|---|---|
| N15_S30 | -2.294 / -1.982 | -2.814 / -2.266 | -2.723 / -2.338 | -2.664 / -2.420 | -2.604 / -2.479 | -4.047 / -3.962 |
| N20_S15 | -2.404 / -2.041 | -2.979 / -2.291 | -3.004 / -2.423 | -2.819 / -2.488 | -2.669 / -2.537 | -4.231 / -4.144 |
| N20_S20 | -2.459 / -2.071 | -3.006 / -2.300 | -2.990 / -2.402 | -2.781 / -2.444 | -2.650 / -2.518 | -4.192 / -4.105 |
| N20_S25 | -2.417 / -2.053 | -2.911 / -2.278 | -2.825 / -2.357 | -2.680 / -2.398 | -2.624 / -2.502 | -4.256 / -4.171 |
| N20_S30 | -2.463 / -2.077 | -2.991 / -2.316 | -2.880 / -2.387 | -2.713 / -2.418 | -2.614 / -2.492 | -4.199 / -4.114 |
| N30_S30 | -2.480 / -2.082 | -3.114 / -2.341 | -3.073 / -2.431 | -2.825 / -2.466 | -2.658 / -2.528 | -4.302 / -4.214 |
| N40_S30 | -2.494 / -2.088 | -3.174 / -2.358 | -3.134 / -2.450 | -2.852 / -2.477 | -2.668 / -2.541 | -4.370 / -4.283 |

Flat-cut twist, L1, **K**, built / filled:

| mesh | z 94 | z 95 | z 95.5 | z 96 | z 97 | 0.95 R |
|---|---|---|---|---|---|---|
| N15_S30 | -2.154 / -1.956 | -2.361 / -2.133 | -2.370 / -2.207 | -2.443 / -2.293 | -2.502 / -2.365 | -3.943 / -3.852 |
| N20_S15 | -2.194 / -1.987 | -2.378 / -2.134 | -2.417 / -2.234 | -2.472 / -2.312 | -2.528 / -2.387 | -4.018 / -3.928 |
| N20_S20 | -2.235 / -2.010 | -2.401 / -2.144 | -2.408 / -2.219 | -2.441 / -2.278 | -2.510 / -2.366 | -3.978 / -3.887 |
| N20_S25 | -2.213 / -1.998 | -2.377 / -2.134 | -2.370 / -2.197 | -2.406 / -2.249 | -2.490 / -2.350 | -4.020 / -3.930 |
| N20_S30 | -2.240 / -2.015 | -2.416 / -2.160 | -2.400 / -2.221 | -2.428 / -2.269 | -2.489 / -2.349 | -3.980 / -3.890 |
| N30_S30 | -2.232 / -2.014 | -2.428 / -2.164 | -2.424 / -2.233 | -2.452 / -2.287 | -2.512 / -2.366 | -4.030 / -3.938 |
| N40_S30 | -2.235 / -2.017 | -2.444 / -2.175 | -2.437 / -2.243 | -2.457 / -2.291 | -2.517 / -2.372 | -4.049 / -3.957 |

Mesh spread of the flat-cut twist, L1 (pass count over the 57 heights of the 0.5 m grid, four finest):

| case | meshes | z 94 | z 95 | z 95.5 | z 96 | z 97 | 0.95 R | within 0.05 deg |
|---|---|---|---|---|---|---|---|---|
| K_eff built | four finest | 0.077 | 0.263 | 0.310 | 0.172 | 0.054 | 0.171 | 20 / 57 |
| K_eff filled | four finest | 0.035 | 0.079 | 0.093 | 0.079 | 0.049 | 0.169 | 21 / 57 |
| K_eff core kept | four finest | 0.016 | 0.030 | 0.033 | 0.027 | 0.016 | 0.029 | 55 / 57 |
| K built | four finest | 0.027 | 0.067 | 0.067 | 0.051 | 0.028 | 0.069 | 36 / 57 |
| K filled | four finest | 0.019 | 0.040 | 0.046 | 0.042 | 0.022 | 0.068 | 39 / 57 |
| K core kept | four finest | 0.013 | 0.025 | 0.029 | 0.024 | 0.014 | 0.027 | 56 / 57 |
| K_eff built | all seven | 0.200 | 0.360 | 0.411 | 0.189 | 0.065 | 0.323 | |
| K_eff filled | all seven | 0.106 | 0.092 | 0.112 | 0.089 | 0.062 | 0.320 | |
| K built | all seven | 0.086 | 0.083 | 0.067 | 0.066 | 0.039 | 0.106 | |
| K filled | all seven | 0.061 | 0.042 | 0.046 | 0.063 | 0.038 | 0.105 | |

(0.95 R is cut at the exact height here, so it differs slightly from the unit's interpolation between strips.) With the production load L0 the K_eff picture is the same: 0.319 built, 0.084 filled at z 95.5 m; 0.143 and 0.144 at 0.95 R.

- **Filling is necessary, not sufficient.** The unbroken converged range from z 85 m (L1, 0.05 deg, four finest) grows only from 93.5 to 94.0 m under K_eff and from 94.5 to 98.5 m under K. The worst K_eff height becomes z 112.0 m (0.272 deg).
- **The z 95.3 m mode** (0.31 - 0.42 built) is absent from the 14 - 18 lowest modes on all seven meshes once the strip is filled.
- **Converged values are biased too.** At 0.8 R (N40_S30, K_eff, L1) the twist moves from -1.975 to -1.826 deg. That 0.15 deg is well above the 0.03 deg mesh spread there.
- **Panel deflection** (N40_S30, K_eff, L1): 470 mm built, 260 filled, 95 core kept at z 95.5 m; 304 / 304 / 63 mm at 0.95 R.

**Buckling factors on the aero load** (N20_S20, 1 mm web floor, L1):

| lowest factor | built | filled | core kept |
|---|---|---|---|
| parked, z 114.6 m | 0.042 | 0.042 | 0.113 |
| parked, z 103 m | 0.070 | 0.070 | 0.213 |
| rotating, lowest anywhere | 0.011 (z 112.2) | 0.011 (z 112.2) | 0.086 (z 114.5) |
| rotating, z 95.3 m panel | 0.026 | above 0.053 (not among the modes found) | above 0.19 (not among the modes found) |

### (iii) Buckling hand check, and what 4 % / 1 % is

- **How it was obtained:** a linear eigenproblem, (K + lambda K_G(aero)) x = 0 parked, with K_eff in place of K rotating. The stress state is the linear solution under the aero load; lambda multiplies the whole aero load. The method is sound; I reproduce the N20_S20 factors, parked and rotating.
- **Hand estimate, eta 0.815:** flat strip 1.47 m wide, 5.17 mm thick, D11 / D22 = 227 / 141 N m (coupling removed). Critical compression 3.3 kN/m simply supported, 5.8 kN/m clamped, i.e. 29 / 51 microstrain. The linear solve gives about 1185 microstrain at the cap and 900 beside the web.
- **Result:** 2.5 - 4.3 % of rated for uniform compression. The compression fades to tension across the panel, which roughly doubles this. The panel is almost flat (4 mm rise), so curvature adds little. At eta 0.95 (3.0 mm, 0.95 m wide): 18 / 32 microstrain against 589, i.e. 3 - 5 %.
- **So a few percent is the right order for these laminates.** It is not a units or load-scaling error.
- **Where the figures belong:** 4 % is at z 114.6 - 114.7 m, beyond the webs. 1 % is at z 112.2 m, at the web end, where K_eff is already close to singular. The z 95.3 m panel is above 9 % parked (not among the modes found, N20_S20) and at 2.3 - 2.6 % rotating.
- **Core needed:** by the same flat-strip estimate, about 10 - 15 mm at eta 0.815 to reach rated load, against 0.35 mm in the yaml.

### (iv) Engineering conclusion

- **Property of the blade definition (main cause outboard):** the yaml, byte-identical to the local upstream clone, defines coreless 2 - 5 mm skins outboard of eta 0.816, and the mesh carries them correctly. A built blade would probably have core there; that is my judgement, not sourced. A beam model such as BeamDyn / SONATA uses section stiffnesses and ignores local panel bending, so it never sees this.
- **Model defect (z 91 - 95.5 m):** the fill rule in `gmsh_skin.py`. It dominates the z 94 - 97 m peak and biases the twist at least as far inboard as 0.8 R.
- **Diagnostic:** the buckling analysis is valid; its headline factors were attached to the wrong panel.
- **Mesh convergence:** fixing the strip removes the z 95 m peak's main cause but does not converge the section twist outboard of about z 94 m under K_eff. The remainder is linear bending of very soft skins, which mesh refinement cannot make physical. The choice is the user's: a box-only read, a documented core assumption, or a nonlinear panel model.

## Findings by severity

1. **High:** the fill rule misses the strip at eta 0.78 - 0.816. It probably affects every result from this mesher that reads twist near or outboard of 0.8 R.
2. **High:** the coreless outboard skins make the linear section twist there non-predictive on any mesh.
3. **Medium:** the 4 % / 1 % buckling factors are attributed to the wrong location.
4. **Medium:** "converged to z 93.5 m" was obtained with the strip defect present, and holds for the four finest meshes only.
5. **Low:** the 5.2 - 5.6 mm mean laminate at z 95.5 m includes a sliver of the 33 mm spar cap; without it I get 4.2 - 4.3 mm. The 11.3 against 12.8 mm "equivalent bending thickness" comes from the same calculation and is suspect.

## Overstated in RESULT.md / L268

- "What does not converge outboard is one thing": there are two causes, the strip near z 95 m and the coreless skins further out.
- L268, "linear buckling of these skins starts at about 4 % parked and 1 % rotating": not the z 95 m panel. RESULT.md section 5 does separate the 4 % mode from the nonlinear barrier; L268 does not.
- "Converged from z 85 to 93.5 m": must say four finest meshes, and as built.
- "Beyond the load at which these panels lose stability": not shown by the nonlinear run. RESULT.md section 5 leaves it open; its section 6 does not.
- "The thin panel may be a gap of the reference layup; not checked": now checked. The yaml defines it that way.

## Late corrections and what is not established

- **N15_S30 mode list, now checked:** its z 95.3 m mode (0.419 built) is also gone with the strip filled. An earlier version of this report listed it as unchecked.
- **Softest direction of the last nonlinear state: NOT AVAILABLE.** The run was killed (rc 137) at the login node's 1800 CPU-second limit. Only the "no negative pivots" result stands, so limit load or Newton failure remains undecided.
- **Nonlinear solve with the strip filled: NOT AVAILABLE.** Both attempts were killed (rc 137), consistent with the same limit. Whether the 4 % barrier moves is the most useful next test; it needs a compute node.
- The combined N40_S30 run also ended rc 137, after saving its filled result; the core-kept case was completed in a separate run.
