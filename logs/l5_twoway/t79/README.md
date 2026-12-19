# L5 T79: section arbiter on the yaml as written (H.2 test 1 of `odd/tasks/l5-causal-study.md`)

Written 2026-12-19, at HEAD `cfd907ae` (clean apart from the untracked T80 / T81 files of other tasks), BEFORE any CLT number, any Euler-Bernoulli number or any ratio of this task was
computed. **This file is the pre-set. It is never edited afterwards**: the result goes to `RESULT.md` (same directory, which records the sha256 of this file), the proposed log entry to
`log_entry_proposed.md`. Parent: T78 (user approval 2026-12-19, "Pruebas 1 a 4 (recomendado)"); binding spec of this unit: `l5-causal-study.md` H.2 test 1 with sections 0 (items 1-2), C.1, C.2, J.
No coupled run, no Rust rebuild, no SLURM job (everything is seconds of numpy on the login node). Nothing under `src/`, no tolerance, band, anchor, registry or pre-set reading of any other
document is touched. Convention of every gap / ratio here: **ratio = numerator / denominator**, the words say which is larger.

## 1. What is computed

Per station eta = 0.20, 0.25, ..., 0.85 (the 14 deck stations of that range; the three stored tables share the 26-station eta grid):

* EI_edge, EI_flap, GJ of the yaml laminate by a thin-wall laminate integral that does not use the shell model, the shell mesh, SONATA, ANBA4 or the deck;
* the same three quantities from each stored table, reduced to the SAME definitions (section 2);
* all pairwise ratios (CLT / shell, CLT / SONATA, CLT / deck, shell / SONATA, shell / deck, SONATA / deck) per station and as band means over eta 0.20-0.85 (14 stations) and 0.25-0.65 (9 stations);
* the Euler-Bernoulli tip predictions of the study (shell vs SONATA under the production strip loads of run 11790528: -8.15 % flap, -4.10 % edge) from a kept script (section 6).

I do NOT choose which model is right. The report is the three ratios and the reading against the pre-set of section 7.

### Inputs (sha256 recorded here so that the reading can be repeated on the same bytes)

| input | path | sha256 |
|---|---|---|
| yaml (only blade input, windIO 2.0 official) | `tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml` | `af51499e4d4b35293f9c6bca7701a9af6df0b3884c532891b1cc133efd420978` |
| shell table | `logs/l3v2/sections/shell.json` | `6332ebc4a26c0915423c50046f2932f9eb4fcd72ff11a2f5f8189b2c489e1e31` |
| SONATA table (yaml, ANBA4) | `logs/l3v2/p7n71/sections/sonata_yaml.json` | `cad5495fe1cffb9f4d54ac899cd9b8c561e910c69a9cf4243d52701f2804fd99` |
| deck table | `logs/l3v2/bd_variants/deck_table.json` | `8d7ca0f7e9d3545fa81d4adfd3a1c98b12f9534c043c719f263ed93c08369a83` |
| production strip loads (run 11790528 means, N20) | `logs/l5_twoway/t64/long/means.npz` (`strips`: r, dr, Np, Tp) | `68a9ba7e51dddeb53b1595272469bc142ae93328cac350ad4ea69dfa85d749b6` |

## 2. What each stored table is, and how the three are made comparable BEFORE any ratio

* **deck** (`deck_table.json`): the 6x6 section matrices of `IEA-15-240-RWT_BeamDyn_blade.dat` (SONATA 2021 / ANBA4, same yaml family: L3 L3-L4 of `l3-outboard-section-stiffness.md`), BeamDyn frame (twist-rotated section
  frame, reference axis at the origin). Indices: 2 = axial, 3 = bending with the chordwise lever (edge: the larger), 4 = bending with the thickness lever (flap), 5 = torsion.
* **SONATA** (`sonata_yaml.json`): SONATA 2026 + ANBA4 on the pinned yaml, mesh 400, SONATA's own TE adhesive, same pipeline and frame as the deck. Station eta 0.55 is a linear interpolation of the neighbours (SONATA did not build it): flagged wherever it enters.
* **shell** (`shell.json`): NOT a raw 6x6 of the shell. By `tools/l3v2_beamdyn.py::shell_table` it is the DECK 6x6 with EA, the principal bending values (lo = EI_flap, hi = EI_edge at the elastic centre, the deck's
  offset and principal angle kept) and GJ about the shear centre replaced by deck x (shell S-1 extraction / deck interpolated at the S-1 stations), then interpolated onto the deck stations. The S-1 extraction is
  the L3 mesh `compute_s1_v2`: mesher gmsh chord-scaled N20 AR 1, `skin=mid`, 38485 nodes / 39648 elements (pre-merge), `V2_BLADE_CHORD_DIVISIONS=20`. Its mesh convergence for EI is the L3 evidence, NOT re-shown here.
  Consequence: shell diagonal entries carry the deck's Steiner term (elastic-centre offset of the deck), not the shell's own.

Three definitions are tabulated for every source (all in the table frame):

1. **EI_edge^ref = K[3][3], EI_flap^ref = K[4][4], GJ^raw = K[5][5]**: the diagonal entries about the reference axis (the definition of `l5-causal-study.md` section J, which gave shell / SONATA 1.096 / 1.095). PRIMARY for the ratios of
   this task, because it is the study's own definition and because BeamDyn consumes these entries.
2. **EI_hi (edge), EI_lo (flap) at the elastic centre on principal axes**: `decompose` of `l3v2_beamdyn.py` (EA = K22, k = K[3:5,2], S = K[3:5,3:5] - k k^T / EA, eigenvalues of S). SECONDARY.
3. **GJ_sc = K55 - c^T Ks^-1 c** (c = K[0:2,5], Ks = K[0:2,0:2]), GJ about the shear centre. The thin-wall integral of section 3 is a shear-centre quantity (free translation), so the CLT GJ is compared with GJ_sc; GJ^raw ratios
   between the three tables are also reported (the study's numbers).

The CLT section matrix is built in the same frame and reduced by the same three definitions (I re-implement the reduction, 10 lines, and test it against `l3v2_beamdyn.decompose` in the kept tests).
**Frame**: section axes aligned with the chord line of the interpolated airfoil (twist-rotated frame), origin at the reference axis, first coordinate = chordwise (LE -> TE), second = thickness (suction side positive).
That the deck frame is this one is checked, not assumed: gate G-F below.

## 3. The independent integral (every idealisation stated, with who shares it)

Code: `tools/l5tw_t79_section.py` (geometry + integral), `tools/l5tw_t79_eb.py` (Euler-Bernoulli reproduction), `tools/l5tw_t79_report.py` (tables). Inputs read with PyYAML + numpy + scipy only. No `aeroelast` import in the integral.
`shapely` appears only in the closed-form gates of section 5 (polygon moments as the reference), never in the blade numbers.

**Geometry (from the yaml, no mesh).** Master airfoils (`airfoils[*].coordinates`, 200 points, suction TE -> LE -> pressure TE) are resampled on a common non-dimensional arclength grid (0 = TE suction, 1 = TE pressure, arc of the closed
outline including the open-TE segment, as the schema states), PCHIP-interpolated along `outer_shape.airfoils[*].spanwise_position` at each station (schema `surface` rule 1), scaled by the chord, shifted so the reference axis is at
`section_offset_y` metres from the LE along the chord (schema rule 3), rotated by the twist (sign fixed by gate G-G, not by a result). Prebend / sweep slope of the reference axis is neglected (cut perpendicular to z; slope < 2 % over the range): shared with SONATA's 2D cut and with the shell's
sectional extraction, which also cut at z = const.

**Layers.** Anchors are read as the tabulated `start_nd_arc` / `end_nd_arc` (and `midpoint`/`width` are NOT used: the yaml tabulates start and end for every layer and web), interpolated linearly in span (sensitivity: PCHIP). A layer
exists at a station and arc where its arc interval contains the arc and its thickness is positive. Thickness / fibre angle grids interpolated linearly in span. All fibre angles are 0 in this yaml.
**Stacking (variant a, true positions)**: from the OML inward, in the yaml list order (UV_protection, Shell_skin, Spar_Cap_SS/PS, LE_reinforcement, TE_reinforcement_SS/PS, the four fillers, Shell_skin_inner), each ply at its own depth
[n_k, n_k + t_k] below the OML. This is the surface the yaml defines (OML, layers grow inward: schema layer description + SONATA `layer.py`/`offset.py`, the convention recorded in `docs/windio2-input.md` S12). Shared with: SONATA (same source), the shell
only through the stack order (its reference surface is the mid-surface, see variant b).
**Area element.** Exact curved-wall element dA = (1 - kappa n) ds dn (kappa = signed curvature of the OML, positive convex), 2-point Gauss in n per ply (exact for the polynomial integrand), trapezoid in s on M = 4000 arc samples (M and 2M must agree to 1e-3, else flagged).
**Wall modulus.** Per ply the effective beam-axis modulus with the hoop stress and the in-plane shear flow free at the wall level: E_k = Q11_k - Q12_k A12 / A22 (A = sum Q_k t_k of the wall stack at that arc, Q the plane-stress reduced stiffness with the reciprocal Poisson ratio); so sum_k E_k t_k = A11 - A12^2/A22.
Hoop-free is what a 2D cross-section solid (SONATA / ANBA4: free in-plane deformation) and a global shell model give; shared with both. Not shared with `laminate_a11` (hoop-constrained A11), which I do not use; sensitivity: hoop-constrained Q11.
Wall self-bending (hoop curvature) coupling B and the wall's own D are NOT added in (a): in (a) the plies are at their true positions so the wall's own-axis contribution sum E t n^2 is already inside the integral.
**TE wedge.** Where the two stacks (suction side, pressure side) would overlap, each stack is truncated at the medial axis (depth <= half the local thickness along the inward normal, ray cast to the opposite side). Primary = truncated; sensitivity = not truncated (overlap counted twice). The yaml defines no TE adhesive layer;
SONATA adds its own (stated in the table provenance); the shell fills nothing either. This wedge is the single largest idealisation of EI_edge (the TE reinforcement carries about half of it): report it as such.
**Webs.** Planar strip along the straight segment between the OML points at the tabulated web `start_nd_arc` and `end_nd_arc`, centred on that line at the core centre (S12 convention: core centred, `skinLE` on the LE side of the core, `skinTE` on the other; if the two skins ever differ in thickness I follow the names), width = web_skin + web_filler + web_skin,
trimmed by the shell stack (a strip point belongs to the web only if its depth to the OML is at least the local shell-stack thickness, so the web material is not counted inside the shell). The yaml defines no flange and no bond line (`flanges` absent; the only web anchor
`webN_shell_attachment` spans the whole web), so none is added. Shared with: SONATA (webs grow from the filler into its faces, `web.py`), the shell (S12 policy, but the shell's web goes to ITS reference surface and counts the overlap, see b).
**Torsion.** Multi-cell Bredt-Batho (three cells: LE, mid, TE), flow lines on the local stack mid-depth of each skin wall and on the web centre line, wall shear stiffness per length sum_k G12_k t_k (all plies 0 degrees, so A66 decouples), twist-rate compatibility per cell, T = 2 sum q_i A_i,
plus the wall's own St-Venant term 4 D66 per unit wall length (about the wall's mid-plane). Warping restraint, shear lag and in-plane section distortion are NOT in the integral (thin-wall limit); the L3 outboard residual (deck above even the OML Bredt by 6-13 % from eta 0.78, `l3-outboard-section-stiffness.md` L5) says this limit matters outboard. The bending part is Euler-Bernoulli
(no shear deformation): the 6x6 diagonal entries of the tables are Timoshenko-type 6x6 entries; their difference to the EB values is not separated here.

**Variant (b): all plies lumped at the shell's mid-surface.** Each wall's stiffness sum E_k t_k (same hoop-free E_k) is placed at the mid-surface line (OML offset inward by T(s)/2 with the local total stack thickness T(s), the geometry `skin_reference="mid"` builds up to the nodal area averaging in `gmsh_blade.inset`, which I do not
replicate), with no through-thickness position and no self-bending term; webs run the full length between the skin mid-surface points at the web arcs (the shell web attaches to its reference surface and counts the overlap). The difference (a) - (b) is the effect of the shell's reference-surface idealisation; I also print (b) + the wall's own bending (the shell's D term) so the two effects are separable.
Not replicated: the nodal averaging of the offset between laminates of different thickness (that needs the mesh; NOT SHOWN).

**Sensitivities (cheap, reported, not variants of the answer):** TE wedge truncated / not truncated; anchors and thicknesses linear / PCHIP; hoop-free / hoop-constrained modulus; web trimmed / full length; M and 2M.

**Tools of L3 not reused:** `laminate_a11`, `laminate_a11_eff` (`run_s1_sectional.py`), `l3xm_t16_ei_diag.py`, `l3xm_t19_sections.py` all integrate over the shell MESH elements at their mid-surface positions, i.e. they share the shell's reference surface and mesh with the shell table and are therefore not an arbiter of it. The deleted `l3_bredt_yaml.py` (v1) is not reused.

## 4. The independent gates on the yaml (pre-set; none is a calibration)

* **G-G geometry**: (i) the interpolated outline's arc at the leading-edge point (minimum chordwise coordinate) equals the tabulated `LE` anchor within 2e-3 nd_arc at every station; (ii) with the twist sign that makes it true, the two end points of each web lie at the root-frame
  offset plane the `plane_intersection` of the yaml states (web0 -0.35 m, web1 +0.35 m from the reference axis) within 5 mm; the sign is chosen by this test and by no other; if neither sign passes, the geometry is not reproduced and no blade number is read; (iii) the maximum thickness / chord of the interpolated outline equals `outer_shape.rthick` within 1 % relative.
* **G-M mass (informational with a pre-set flag)**: mass per length of my layers (sum rho t dA, webs trimmed) against the yaml `elastic_properties.inertia_matrix.mass` and against the mass of the SONATA table (K/M table M11), flag if the mean over 0.25-0.85 differs by more than 3 % or any station by more than 5 %. A flag does not stop the report; it
  says the layup-to-area mapping of this integral is not shown to reproduce the same material as SONATA at that station and every EI there is read with that warning. The yaml mass is data of the yaml, not a stiffness reference.
* **G-F frame / reference axis**: elastic-centre offset of the CLT (chordwise) against deck K[2][3] / K[2][2], and principal angle against the deck's, are PRINTED per station (informational); a systematic sign or magnitude disagreement of the offset larger than 0.1 m flags the frame / reference-axis definition and the diagonal-entry ratios are then NOT read, only the principal values.

## 5. The closed-form gates of the integral itself (before any blade number is read; pre-set tolerances)

Run through the SAME functions as the blade (geometry samples a synthetic closed outline, same stack integration, same Bredt):

| gate | section | reference | tolerance (relative) |
|---|---|---|---|
| T1 | isotropic thin circular tube, R = 1, t = 0.01, E, nu: EA, EI, mass | EI = E pi/4 (Ro^4 - Ri^4) exactly (annulus), EA = E pi (Ro^2 - Ri^2) | 2e-3 |
| T2 | same tube, GJ with the wall's own term | Bredt 2 pi R^3 t G + wall own (2 pi/3) G R t^3 against the exact annulus G pi/2 (Ro^4 - Ri^4) | 2e-3 |
| T3 | two-layer tube (E1 outer half, E2 inner half, same wall) : EI | pi/4 [E1 (Ro^4 - Rm^4) + E2 (Rm^4 - Ri^4)] : tests the TRUE POSITION of the plies | 2e-3 |
| B1 | isotropic rectangular box tube 2 x 1, t = 0.004: EI both axes, EA | exact polygon moments (shapely) of outer minus inner rectangle | 5e-3 |
| B2 | the same box plus one mid web (t = 0.004): EI both axes, trimming of the web | exact polygon moments of the union | 5e-3 |
| B3 | the same box: GJ (Bredt) one cell; two cells with the mid web (hand-solved two-cell Bredt) | Bredt closed form | 5e-3 |

A gate that fails stops the blade reading: the cause is fixed and the gate re-run; the tolerance is not changed.

## 6. Euler-Bernoulli reproduction (study section 0 item 1, section C.1, C.2, J)

Kept script `tools/l5tw_t79_eb.py`, test-first (RED then GREEN reported). Recipe of section J: `M(z) = sum_{s>z} f_s w_s (z_s - z)`, f = Np (flap, K[4][4]) or Tp (edge, K[3][3]) of `means.npz`, w = dr, z = r - 3.97, L = 117 m; tip deflection
`int_0^L (L - z) M(z) / EI(z) dz` with EI interpolated linearly in z from the 26-station tables. Quantities and the study's printed values: shell / SONATA tip flap **-8.15 %**, shell / deck **-4.01 %**, deck / SONATA **-4.31 %** (T76 `report_m5.md`: -8.14 / -4.00 / -4.31 parked) and shell / SONATA tip edge from
the tangential load alone **-4.10 %**. Gate G-E: each within 0.05 pp (the study prints two decimals). A mismatch is a finding, reported as such; the tolerance is not widened. Also printed: the same with the principal EI (T76's `ei_flap_min`) and with the CLT (a) in place of the tables (informational).

## 7. PRE-SET reading (verbatim from `odd/tasks/l5-causal-study.md` H.2, row 1 and its stop rule; copied before any number)

> | 1 | **Section arbiter on the yaml as written**: per-station EI_flap, EI_edge, GJ of the yaml laminate by an independent thin-wall CLT integral (the tools of L3 B3-2, `laminate_a11`, `l3-outboard-section-stiffness.md` L14-L19), compared with `shell.json`, `sonata_yaml.json`, `deck_table.json` at eta 0.25-0.85 | H-A (which of shell / SONATA / deck is right), the L3 D1 input question, Z7 / Z8 | if the shell is right: shell within +-3 % of CLT at eta 0.25-0.65 in both EI, SONATA 8-12 % below in flap (0.88-0.91 of the deck), deck 4-5 % below the shell; if SONATA is right: shell +9 .. +12 % above CLT; if neither: all three spread > 5 % and the arbiter question stays | stored / analytic, hours of reading, no run | report the three ratios; do not choose; the user decides which reference stands |

**Worker's operational notes on this pre-set (written now, before any number; they do not alter the pre-set above):**

1. "CLT" in the pre-set = variant (a), plies at their true positions, section 3. Variant (b) and the sensitivities are diagnostics of the idealisations, not candidates for "the CLT".
2. "EI" = the primary definition 1 of section 2 (diagonal entries about the reference axis) AND, separately, definition 2 (principal at the elastic centre). If the two definitions point to different branches of the pre-set, both are reported and neither is promoted.
3. The pre-set text says SONATA is "0.88-0.91 of the deck". The study's own section 0 item 1 gives SONATA / deck 0.956 and shell / SONATA 1.096 (shell / deck 1.044), i.e. SONATA about 8-9 % below the SHELL and about 4-5 % below the DECK. I read "8-12 % below in flap" as the operative
   statement (SONATA 8-12 % below the shell-equivalent CLT, SONATA / CLT = 0.88-0.92) and report SONATA / CLT and SONATA / deck both, so that the reader can apply either reading. I do not correct the pre-set.
4. Branches are read on the band mean 0.25-0.65 AND per station; a branch is "supported" only when every listed number of that branch lies inside its range for both EI; otherwise the case is "neither / mixed" and I say which numbers fall out. The edges (+-3 %, 9-12 %, > 5 %) are the pre-set's; I add none.
5. GJ has no prediction in the pre-set: it is reported with the same ratios, no branch is read from it.
6. The stop rule is the pre-set's: report the three ratios, do not choose, the user decides which reference stands.

## 8. What is NOT claimed here (written beforehand)

No mesh of the shell is built or run; the shell table's own mesh convergence is not shown. No warping, shear-lag or in-plane distortion model is in the integral (thin-wall limit), so a CLT / SONATA gap in GJ outboard or in EI_edge at the TE is NOT by itself a verdict on SONATA: the integral is a thin-wall EB arbiter,
a 2D / 3D solid is a different (stronger) arbiter (L3 T3 / T4). The geometry gates of section 4 validate my reading of the yaml, not any stiffness. The Timoshenko-vs-EB difference of the 6x6 diagonal entries is not separated.
