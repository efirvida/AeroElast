# L5 T40 — an independent arbiter for T39 (S5 S6 S10 S15)

Question (user): T39's central claims (the production twist reads a near-buckling TE panel; N40's K + K_G is indefinite at the web free end, lambda 0.598) rest on our own K_G, and the axial-force
check in z 89-95 m (0.5-1.74) could not be closed. Arbiter: CalculiX S8R on the same shell mesh, a closed-form check of K_G for shear and tension + shear, the web free end read as a mesh question.
No change under `src/` or `crates/`, no commit, no production change. Numbers below are copied from `table.md`, `ccx_<mesh>.json`, `closure_n40.json`, `plate.json`, `webend_*.json`, `yamlweb.json`.

Tool `tools/l5tw_t40_arbiter.py` (stages `ccx`, `closure`, `plate`, `webend`, `webwave`, `yamlweb`, `table`); SLURM `scripts/slurm/l5_t40_run.sbatch`; `cut_force` / `layup_at` / `buckling_sets` /
`te_node_set` are in `tools/l5tw_t39_prestress.py` (the T39 estimator and the yaml reader, refactored to be shared). Jobs: ccx N20 11782839 (+ reuse 11782867, adds the cut-force closure), ccx N30 11782864,
closure N40 11782868, webend N20 11782860, N40 floor 0.001 / 0.005 11782862 / 11782853 (wavelength by `webwave` 11782908 / 11782914), floor 0.002 11782863 (done), ccx N30 re-run with 6 modes 11782943 (COMPLETED 0:31:39, 0:0, MaxRSS 74.1 GB, sequana_cpu; buckling still unusable, below).

## 1. The z 89-95 m section force: T39's mismatch was the estimator, not the blade and not our recovery

T39 summed `N_ss * area / 0.5 m` over the elements whose centroid lies within 0.25 m of the cut. That divides by the slab width, not by the spanwise extent the selected elements cover, so it
fluctuates with the row structure of the mesh (the rows are not planar: the mesh follows twisted, chord-scaled sections). New estimator (`cut_force`): every element the plane z = z_c meets
contributes the segment length x (span . N nu), nu the in-surface normal of the segment (exact for the element-constant resultant). Section force / centrifugal pull of the mass outboard:

| mesh | cut z [m] | slab estimator (T39) ours | cut-force ours | cut-force ccx S8R |
|---|---|---|---|---|
| N20 | 89 / 90 / 91 / 92 / 93 / 94 / 95 / 97 / 99 | 1.727 / 1.740 / 0.956 / 1.011 / 1.210 / 1.711 / 1.008 / 1.013 / 1.004 | 1.0086 / 1.0090 / 1.0096 / 0.9954 / 0.9980 / 1.0096 / 0.9900 / 0.9760 / 0.9753 | 1.0086 / 1.0091 / 1.0096 / 0.9960 / 0.9986 / 1.0095 / 0.9897 / 0.9760 / 0.9752 |
| N30 | same cuts | 0.983 / 0.529 / 1.541 / 0.987 / 0.497 / 0.501 / 0.574 / 0.976 / 0.978 | 0.9856 / 0.9869 / 0.9860 / 0.9849 / 1.0097 / 1.0096 / 0.9859 / 1.0102 / 1.0104 | 0.9856 / 0.9864 / 0.9858 / 0.9847 / 1.0097 / 1.0096 / 0.9857 / 1.0101 / 1.0103 |
| N40 | same cuts | 1.037 / 1.005 / 1.021 / 1.012 / 1.330 / 1.026 / 1.190 / 1.003 / 1.012 | 1.0086 / 1.0089 / 1.0093 / 1.0095 / 1.0098 / 0.9941 / 0.9988 / 1.0015 / 1.0015 | not run |

With the exact cut the section force equals the pull to 0.975-1.010 on every cut of every mesh, for our stresses and for CalculiX's alike (the residual is the element-mean stress). So the statement of L109 (2),
"the caps carry more than the whole pull and the other regions give it back", is withdrawn: it was the estimator. z 89-95 m is a normal centrifugal load path; the prestress recovery is not
the problem there.

## 2. CalculiX S8R, same mesh, `*STATIC` + CENTRIF 7.56 rpm, then `*BUCKLE`

Deck: the run's own coned shell mesh through `write_ccx_mesh(quadratic=True, through_thickness="plane_stress")` (S8R / S6 composite sections, plane-stress law as T10), root clamped, point (0, 0, -3.97) axis +y,
the same CENTRIF card in both steps (the load factor scales the centrifugal load, as `tools/t6_ccx_centrifugal_buckling.py`), ccx 2.20 `ccx_i8_pardiso`, 16 CPUs. Linear throughout (no NLGEOM), no spin softening
(ccx has none in a linear step); ours here is K + lambda K_G with K only (T39's K + K_SP gives the same TE lambda on N20, 1.545).

**Membrane resultants, element by element** (z 88-100 m, per z bin and region; N20 764 / 224 / 292 / 224 elements in z 88-92 te / cap / le / web, 3 x 3 bins in `table.md`): N_ss correlation
>= 0.9995 (N20) / 0.9999 (N30) in every bin, medians within 2.5 % on N30 and within 2.6 % on N20 except z 92-96 le (+1.31 ours / +1.54 ccx kN/m, 18 %); N_sc correlation >= 0.991 / 0.998, medians within 8 % / 5 %
(the worst z 92-96 cap, +2.19 / +2.37 kN/m); N_cc is 100x smaller (-0.04 to -0.22 kN/m, webs -0.9 to -1.3), correlation 0.89-1.00. In the TE panel the two codes give the same tension + shear (z 92-96 m
N20: N_ss +2.44 / +2.44, N_sc +2.12 / +2.12 kN/m). The prestress of T39 (sign, magnitude, shear, no chordwise compression) is confirmed by an independent code on the same mesh; it is not an artefact of our recovery.

**Buckling factors, N20, ccx S8R vs ours (K only, same node sets)**:

| | ccx S8R | ours MITC4 K only | difference |
|---|---|---|---|
| TE band mode, lowest | 1.337 (z of the largest node 95.34 m, energy 1.00 in the TE nodes of z 88-100, energy-weighted chord position 0.32 from the edge to the trailing web) | 1.545 (z 95.3-95.4, position 0.33-0.34) | -13.5 % |
| TE band mode, second | 1.559 (z 95.0, 0.95 in the TE nodes) | 1.957 | -20 % |
| lowest beyond 110 m | 1.059 (largest node z 112.24 m; web-node share not computed) | 1.310 (z 113.1, web energy 0.00) | -19 % |
| modes beyond 110 m, 2nd, 3rd | 1.167, 1.194 | 1.347, 1.532 | -13 %, -22 % |

ccx lists 20 factors: 1.059, 1.167, 1.194 (beyond 110 m), 1.337 (TE panel), 1.363, 1.393 (beyond 110 m), 1.495, 1.498 (z 103, band 0.01-0.03), 1.524, 1.551 (beyond 110 m), 1.559 (TE, z 95.0) ...
Reading: the TE-panel mode is real in an independent code, at the same place (z 95.3 m, the end of the yaml's foam core) and with the same chordwise shape, and its factor is LOWER than ours, not
higher. Ours falls with refinement (N20 / N30 / N40 1.545 / 1.490 / 1.415, T39); ccx S8R on the N20 mesh is already below our N40. The panel is at 1 / 1.337 = 75 % of its linear buckling load (T39: 65-71 %),
amplification 1 / (1 - 1 / lambda_cr) = 3.97 against T39's 2.83 on the same mesh. The earlier precedent (rotating-local-tip-modes L13: ccx 2.29 against ours 0.518, factor 4.4) went the other way and
was a different configuration (rotating tip modes, es 0.25) and an earlier K_G (the file records 3.22 against 2.29 at a later step); here the two codes are within 13-22 % in the same direction as the mesh trend.

**N30 ccx buckling: not usable.** The 20 factors printed are 0.9994-1.0010 (largest nodes at z 112.2-112.5, energy-weighted z from 97.6 to 112.3, energies spread over the band and the tip: a cluster at the load factor of the applied state, not a spectrum); the prestress
of the same run is fine (above). Cause not identified (ccx printed no warning). A re-run asking for 6 modes is job 11782943 (`ccx_n30.json` is that run; the 20-mode result is kept as
`ccx_n30_nev20.json`). 
**Read of 11782943 (6 modes, read 2026-12-12; sacct COMPLETED 0:31:39, 0:0): STILL UNUSABLE.** ccx's six factors are 0.9998814 / 0.9998836 / 0.9998939 / 0.9999532 / 1.0000480 / 1.0000790, all within 1.2e-4 of 1 (the 20-mode run: 0.99937-1.00066, 1.3e-3 spread);
the largest node of every mode is z 112.24 m (20-mode run: 112.23-112.52), energy-weighted z 104.2-105.6 m, energy in the TE nodes of the band 0.25-0.28 and beyond 110 m 0.30-0.44 for all six (no mode is the TE panel, none is localised anywhere); the TE-panel mode
(z 95.34 m on N20) is therefore not located and no lambda_cr of the panel is available on N30 from ccx. ccx's own log (`t40.stdout` of the run) prints `sigma=1.000000,d[0]=0.999881`: the first factor equals the shift of 1.0 to 1e-4, while the N20 run printed `sigma=1.000000,d[0]=1.058909`
(a first factor 5.9 % above the shift) and a spectrum of 1.059 / 1.167 / 1.194 / 1.337 / 1.363 / 1.393. Asking for fewer modes did not change the outcome (a cluster narrower around 1 instead of wider); no ccx warning in `t40.stdout` or in the job output. The prestress of this run is the same as the
20-mode run's to the printed digits (N_ss correlation >= 0.9999, N_sc >= 0.9976, N_cc >= 0.937; cut-force closure 0.9847-1.0103 ccx, 0.9856-1.0104 ours), so the static step is fine; the failure is in the `*BUCKLE` step of this mesh only. Cause NOT identified: a cluster of factors at the shift is compatible with a
K + K_G of the applied state that is singular or near-singular in many directions (a hypothesis, not tested here: no check of the pivots, the drilling DOF or the tip), but that is not shown. Same-mesh comparison on N30: ours K only on `te_nodes_of_band` 1.490 / 1.825 / 2.085 / 2.119 (band 88-100 1.484, global 1.227 / 1.245 / 1.275 / 1.476) against ccx: NOT AVAILABLE.
The only same-mesh ccx-against-ours pair for the TE panel remains N20 (ccx 1.337, ours 1.545, -13.5 %); the N30 pair that was to give a second mesh for S8R was not obtained.

ccx N40: not run — N30 took 1238 s of ccx and a 6.9 GB .frd on 16 CPUs (N20 about 400 s, 3.2 GB), N40 would be ~4x again.

What limits the comparison (element type and section treatment): S8R / S6 quadratic with per-ply integration (ours: MITC4 bilinear, section stiffness from the layup, A55 transverse shear = sum of ply G t, K_G from
the element-mean resultant); the same 39 667 / 85 721 shell elements and the same nodes (S8R adds mid-side nodes), so ccx has the extra interpolation order of a finer mesh; the node surface is the mid surface in both, the
offset / thickness treatment of the ccx section was not compared with the ccx input beyond the writer's defaults; ccx uses the linear prestress state with no K_SP. The 13-22 % cannot be split between "S8R is a
better-converged element" and "MITC4 K_G / transverse-shear input is stiff" with these two meshes; the N40 trend of ours points the first way. T10 / T22 caveat (ccx rotating twist disagrees with ours, L22): it concerns the
rotating twist of the solved response (ccx linear has no spin softening), not the prestress or the buckling; K_SP is x1.00 on the TE residual (T39) and leaves the TE lambda unchanged to 4 digits (N20 1.545), so it does not touch this.

## 3. Closed form for the K_G, shear and tension + shear (none exists in tests/)

Searched first: `tests/validation/element/test_plate_buckling_analytic.py` (T7 i) and `rotating-local-tip-modes.md` L16 cover uniaxial compression only (MITC4 vs the isotropic SS plate, converges from the stiff side, +0.49 %
at 16 x 16, order 2.03); `tests/test_kg_prestress_coupling.py`, `tests/validation/element/test_stress_stiffened_solver.py`, `test_prestress_centrifugal_analytic.py` have no in-plane shear buckling. Script (not a test):
`l5tw_t40_arbiter.py plate` -> `plate.json`. Simply supported square steel plate 1 m x 1 m, h 10 mm (b / h 100), E 210 GPa, nu 0.3, D 19 230.8 N m, prescribed element stress
`[sigma_xx, 0, tau]` with tau = 1 MPa through the production path (`assemble_geometric_stiffness(stress_field=...)`, the Rust `assemble_geometric_k` of the production K_G), reference an independent Galerkin double-sine
series of the Kirchhoff plate (16 / 24 / 32 terms agree to 5 digits; no FE in it):

| case | Galerkin lambda | k_s = tau_cr h b^2 / (pi^2 D) | MITC4 8 x 8 | 16 x 16 | 32 x 32 |
|---|---|---|---|---|---|
| shear only | 176.98 | 9.325 | +14.27 % | +3.20 % | +0.67 % |
| tension 1 x tau + shear | 540.93 | 28.50 | +44.87 % | +8.59 % | +1.81 % |
| tension 4 x tau + shear | 6403.4 | 337.4 | +6134 % | +58.04 % | +9.88 % |

Errors positive (stiff side), observed order 2.2-2.5 between 16 and 32 (log2 of 3.20 / 0.67, 8.59 / 1.81, 58.0 / 9.9); the 4:1 case is not yet asymptotic at 8 x 8 (the mode has many waves). Shear-only k_s 9.325
is within 0.2 % of the 9.34 I recall for the SS square (not looked up here). Result: the production K_G handles in-plane shear and tension + shear on a flat isotropic plate as the theory does, converging
second order from the stiff side; no coupling error between the sigma_xx and tau terms. The TE panel's tension : shear ratio is 0.62 : 0.37 MPa = 1.7 : 1, between the 1 : 1 and 4 : 1 rows (32 x 32 error 1.8 % and 9.9 %);
the error of the K_G for the panel's own mode depends on its wavelength per element, which this flat test does not give.

## 4. The web free end (S15 only: static / eigen, no coupled run)

yaml (`yamlweb.json`, total laminate of the web layers, mm): web 19.60 (z 110), 10.79 (111), 1.98 (112: foam filler 1.880 + two 0.049 skins), 0.00 (112.4); the web arcs 0.40-0.60 / 0.23-0.77. The mesh webs end at
z 112.254 m; `web_min_thickness` 0.001 (T16) acts only where the yaml gives less than 1 mm: by linear interpolation of the 112.0 / 112.4 samples above that is from z ~112.2, so the last ~0.05 m of the web (not read per element). Beyond the web the shell is the 3 mm skin (median over the arcs 3.00 mm, 2.3 % of the arc below 2 mm, minimum 1.0 mm;
`yamlweb.json`), with no web: that is the zone of the "global" modes.

Lowest K_eff modes of the z >= 105 m block (`webend_*.json`; "web energy" = share of the mode's translational energy on web-element nodes):

| mesh, floor | negative pivots K_eff | lambda 1 / 2 / 3 / 4 | z of the largest node | web energy | one-lobe? |
|---|---|---|---|---|---|
| N20, 0.001 | 0 | 1.310 / 1.347 / 1.585 / 1.633 | 113.12 / 112.52 / 114.02 / 113.52 | 0.00 (all four) | 732-824 edges above 5 % of the peak, 47-86 nodes per wavelength across, none along |
| N40, 0.001 | 1 | **0.598 / 1.054** / 1.189 / 1.216 | 112.23 / 112.21 / 112.99 / 112.52 | **1.00 / 1.00** / 0.00 / 0.00 | modes 1-2: 18 / 32 edges, one lobe (mode 1), 21 nodes per wavelength (mode 2); modes 3-4 5044 / 3926 edges, one lobe, 168-245 across |
| N40, 0.005 | 0 | 1.196 / 1.223 / 1.398 / 1.427 | 112.99 / 112.55 / 113.84 / 113.46 | 0.00 (all four) | 3904-5194 edges, one lobe |
| N40, 0.002 | 0 | 1.191 / 1.218 / 1.392 / 1.420 | 112.99 / 112.52 / 113.84 / 113.46 | 0.00 (all four) | 3922-5198 edges, one lobe |

(T39: 1.31 / 1.227 / 0.598 N20 / N30 / N40 was labelled "web free end".) Findings:
1. At N20 and N30 the lowest global mode is NOT on the web: it is a smooth skin mode beyond the web end (z 113.1, web energy 0.00); only at N40 does a mode with 100 % of its energy on the web nodes at the web free end (z 112.23) appear and
   become the lowest: lambda 0.598 (negative pivot) and 1.054. T39's label for N20 / N30 was wrong; for N40 it is right.
2. The skin mode converges: N20 / N30 / N40 1.310 / 1.227 / 1.189 (-6.3 %, -3.1 %), unchanged by the floor (1.189 at 0.001, 1.196 at 0.005); ccx S8R N20 gives 1.059 for the lowest mode beyond 110 m (largest node at z 112.24 m).
3. The web-end mode is a mesh question: absent from the lowest four of N20 (> 1.633), below 1 at N40; with floor 0.002 (0 negative pivots, first mode 1.191) or 0.005 (first mode 1.196) it leaves the lowest four of N40. It is localised (mode 1: 18 edges carry more than 5 % of the
   peak, no sign change, i.e. one lobe a few elements wide; a mesh checkerboard would change the sign on every edge): not a 2-nodes-per-wavelength artefact, but a mode of the thinnest part of the web whose factor keeps falling as
   the mesh resolves the web end — no converged value, and the floor chosen on N20 / N30 (T16) is what decides whether N40's K + K_G is indefinite.

## 5. Verdict

- **T39 lambda_cr of the TE panel**: location and chordwise shape CONFIRMED by CalculiX S8R (z 95.34 m, 100 % of the energy in the TE nodes, 0.32 from the edge); the factor is CORRECTED downward: 1.337 (ccx, N20)
  against 1.545 (ours, same mesh, K only), ours falling with refinement toward that: the panel is at >= 75 % of its linear buckling load, amplification >= 3.0-4.0, converged value unknown (ccx N30 spectrum unusable (11782943 read: still unusable),
  no N40 ccx, no N50 ours).
- **Prestress** (tension + shear in the TE panel, no chordwise compression): CONFIRMED by the same element resultants in ccx (corr >= 0.99, medians within 2-8 %, 18 % on one LE bin).
- **z 89-95 m load path**: physical. The 0.5-1.74 of L109 (2) was the slab-centroid estimator; the cut-force closes to 0.975-1.010 on N20 / N30 / N40, ours and ccx. L109's "NOT SHOWN: estimator or recovery" is closed in favour of the estimator.
- **K_G for shear and tension + shear** on a flat isotropic plate: second order to the closed form from the stiff side; no sign, unit or coupling fault.
- **Web free end**: the N20 / N30 "web end" lambdas 1.31 / 1.23 are a skin mode beyond the web; the N40 lambda 0.598 is a web-end mode (web energy 1.00) that depends on the thinnest part of the web (floor 0.001
  acts on the last ~0.05 m only; floors 0.002 and 0.005 remove it from the lowest four and the negative pivot); it is a mesh-localised mode without a converged value, not a wrinkle of the element size. ccx's lowest
  mode beyond 110 m at N20 (1.059, largest node at the web end z) says that region is at or under lambda ~ 1 in a second code too; whether ccx's mode is on the web was not measured.
- **Implication for the BEM twist input**: the skin-ring read contains a response of the TE panel that exists in the blade as defined (an independent code reproduces mode, place and prestress) and that is amplified
  by >= 3 and not converged; the box read does not contain the panel (T35, T37) and K_G moves it by +0.43 deg at 0.8 R identically on every mesh (T39). So the mesh dependence of the production twist at 0.8 R is the
  panel's, and it is physical in kind, not in value.

NOT shown: a converged lambda_cr (ccx N40 and ours N50 not run, ccx N30 spectrum unusable, also with 6 modes: 11782943 read); why ccx is 13-22 % below ours on the same mesh (element order / transverse shear / A55 / section
offsets not separated); nonlinear pre-buckling (all linear; L16 ~105 deg rotation of thin TE panels at N8 rated); a closed form for a curved, twisted, composite or skewed shell (plate is flat, isotropic, square);
whether ccx's first mode beyond 110 m is on the web (its web-node share not computed); the twist consequence of floor 0.002 / 0.005 (no static twist measured here); the N30 web-end modes; the real blade (the yaml is
the only blade input); coupled numbers.

## Options for the user (none decided; measured consequences)

1. Keep the skin-ring twist as the BEM input (production estimator, S16): it is the physical response of the blade as defined; cost: its 0.8 R value carries the TE-panel amplification (K_G alone x1.99 / 2.06 / 2.31 on the TE residual
   N20 / N30 / N40, T39), 75 % of linear buckling load or more, not converged, so S6's N20-N30 band at 0.8 R (outside it, T22) cannot close by refinement at this mesh sequence.
2. Take the converged lambda_cr before deciding: ccx N30 with 6 modes (11782943) did NOT give a second mesh for S8R (cluster at the shift, above); a different route for ccx N30 (cause of the cluster first) or ccx N40 is needed; ours N50 is not built (N40: case build 7 min, whole stage 24 min on 8 tasks); ccx N40 ~4x the N30 run (>= 2.5 h ccx, ~13 GB .frd).
3. Feed the box twist (no TE panel) as BEM input, production estimator kept for the verdict table (S16): removes the panel's mesh dependence from the input (+0.43 deg K_G shift identical on every mesh); departs from
   the production estimator and from the reference definition of the twist (T35 / T37 read).
4. Settle the web floor (T16) on N40 before any further N40 use: floors 0.002 and 0.005 remove the N40 negative pivot and move the lowest global lambda from 0.598 to 1.191 / 1.196 (skin modes, floor-independent to 0.6 %); the twist effect of a
   floor change is not measured.

## Decision (2026-12-13)

The parent offered the four options above and recommended option 1: "Recomiendo la 1 con la limitación declarada. El efecto sobre las cargas del twist de producción ya está medido dentro de 0.2 pp (T33), así que la no convergencia es local al panel y no mueve los integrales. La 3 cambia qué se llama 'twist' en producción, y eso lo reservaste para decidirlo vos (S8)." The user answered, verbatim: **"2- vamos con tu recomendacion"**. Read as option 1 (the recommendation); the leading "2-" is taken as the question number of the user's multi-question reply, not as option 2. If option 2 was meant, this section and L120 must be revised.

**Chosen: option 1.** The skin-ring twist (the production estimator, `skin_arc` weights, S16) stays the BEM input. No production change; the S8 definition of the twist is not touched.

**Declared limitation (not a pass).** The production twist at 0.8 R is not mesh-converged over N20 / N30 / N40 because it contains the trailing-edge panel response. That response exists in the blade as defined (CalculiX S8R on the same mesh reproduces mode, place z 95.34 m and prestress), is amplified by K_G (K_G alone x1.99 / 2.06 / 2.31 on the TE residual N20 / N30 / N40, T39), and the panel sits at >= 75 % of its linear buckling load (ccx N20 lambda_cr 1.337 = 75 %, ours 1.545 on the same mesh, ours 1.545 / 1.490 / 1.415 N20 / N30 / N40). A converged lambda_cr was not obtained (ccx N30 spectrum unusable, also with 6 modes, 11782943; ccx N40 and ours N50 not run). Measured dependence on the mesh (T35 / L101): TE-panel residual at r/R 0.822 141.8 -> 150.8 -> 181.0 mm; production twist at 0.8 R -2.162 / -2.040 / -2.110 deg (N30 - N40 -3.3 %); N20 - N30 -0.1161 deg (-5.72 %). The S6 N20-N30 band at 0.8 R therefore stays OUTSIDE and cannot be closed by refinement on this mesh sequence: **the 0.8 R twist band is declared open, by decision.**

**Loads consequence, as written in L101 (T33):** "N20 field with the N30 production twist: flex-minus-rigid thrust -10.160 -> -10.216 %, power = torque -2.733 -> -2.779 % (-0.056 / -0.047 pp, inside 0.2)"; "the local 0.8 R band matters 0.01-0.03 pp". The later N30 - N40 loads band (T35 task line, L102) is 0.154 / 0.103 pp, inside 0.2 "but growing"; one mesh step, not shown converged.

**Still NOT shown:** a converged lambda_cr; why ccx is 13-22 % below ours on the same mesh; nonlinear pre-buckling (all linear; L16 ~105 deg rotation of thin TE panels at N8 rated); the twist effect of the web floor (floors 0.002 / 0.005 remove the N40 negative pivot, but no static twist was measured with a floor change); a closed form on a curved, twisted, composite or skewed shell; whether ccx's first mode beyond 110 m is on the web; coupled numbers on N40.

**Options not taken:** 2 (converged lambda_cr first), 3 (box twist as BEM input; changes what production calls "twist", reserved to the user in S8), 4 (settle the web floor on N40). Any can be reopened; nothing was run for this decision.
