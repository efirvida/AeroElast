# T99 pre-set, ADDENDUM 1 — the trailing-edge variants and four mesh-construction facts found while building the mesh (written BEFORE any solve; no solid-2D number exists)

`README.md` (sha256 in `preset_sha256.txt`) is untouched. This addendum is hashed in `addendum1_sha256.txt` before the first solve of any blade station and before the verification cases were run. It changes the README only where it says so. What was observed to write it is geometry only: the mesh builder `tools/l5tw_t99_mesh.py` (27 tests green with the map tests, `tests_green_mesh.out`), run on the four yaml stations at levels m1 and m3, with element counts and areas — no solver was run on any blade mesh.

## A1. Finding: with the yaml's layers taken literally the trailing edge is OPEN at eta 0.25 and 0.40

The yaml's TE reinforcement is two glass_uni blocks, each 30 mm thick, grown inward from the OML (plus 1 mm gelcoat and, where it exists, 2.9 mm skin). Against the blunt trailing edge the airfoil defines (arc/thickness of `Y.station`, flat-back = the outline closed by the chord between its two ends):

| eta | chord m | flat-back gap m | stack at the TE (each side) m | gap - 2 x stack | consequence of the yaml read literally |
|---|---|---|---|---|---|
| 0.25 | 5.678 | 0.0805 | 0.0339 | **+12.7 mm** | a slot of 12.7 mm between the two reinforcement blocks, open to the flat-back over their whole length (0.79 m of arc): the suction-side and the pressure-side halves are NOT connected aft of the aft web |
| 0.40 | 4.700 | 0.0972 | 0.0310 | **+35.2 mm** | the same, 35 mm slot |
| 0.50 | 4.155 | 0.0613 | 0.0310 | -0.7 mm | the blocks overlap by 0.7 mm: T79's nearest-outline rule truncates them along the medial line M and they are bonded there; a 5.7 cm cavity sliver of 0 - 2.7 mm remains ahead of the wedge |
| 0.60 | 3.672 | 0.0345 | 0.0207 | -7.0 mm | overlap: bonded wedge along M, no cavity at the TE |

The README (section 3 item 5) defined variant Y as "layers run to the TE arc, no adhesive; the only closure is the bonded wedge". At 0.25 and 0.40 there is no wedge: that variant is an OPEN trailing edge, which is T97's open-slit case, not "the trailing edge bonded as built" that the task asks for (the user's brief: "with the trailing edge bonded as built (this is the case T97 could not resolve)"). The windIO schema (`turbine_schema.yaml`, `trailing_edge_adhesive`: "fills the void on the inside of the shell at the trailing edge, its location defined by four corner anchors"; the official yaml carries no such block) and SONATA's `converter_WT` (adhesive fill of the cavity aft of `adhesive_extent = min(0.04, 0.04 / chord)`) agree that a built blade has the void filled.

### Redefinition (replaces README section 3 item 5; the decision rule, the resolution, the gates, the quantities, the stations and the levels are unchanged)

* **Y (the PRIMARY geometry for every class of README section 8)** = the yaml's layers to the TE arc, untrimmed, **plus the adhesive fill of the TE cavity aft of the closing line** (the straight line between the outline points at nd = `adhesive_extent` and nd = `1 - adhesive_extent`; adhesive = the yaml's own material, E 4.56 GPa, nu 0.49): the bond. Where the stacks already overlap (0.60) there is no cavity to fill and the wedge bonds itself. Y differs from C only by the trim.
* **C** (converter) = Y's fill + the converter's trim of the TE reinforcement (as in README section 3 item 5). C - Y isolates the effect of the trim (the post hoc explanation of the EI_edge deficit of 0R).
* **O** (the pre-set "literal" Y, now a SENSITIVITY, not the primary) = the yaml's layers and nothing else; open where the stacks leave a gap. O is the solid-2D analogue of T97's `te_open`: it is reported beside Y, it is NOT in `eps_sens` (like C, it is a hypothesis dimension, not a numerical idealisation), and it is the sentence in the result about how much the TE shear closure matters. O is run at the level m2 for the four stations (m3 where time allows).
* **Consequence for the question (ii)** "the shear centre with a bonded trailing edge": the answer is Y's (bonded by the adhesive fill of the schema / the converter); an open trailing edge is O and is stated as such.

My prior [G] for O, written now: at 0.25 and 0.40 the solid O shear centre lies far toward the LE of Y's (>= 0.1 m; T97's thin-wall open slit moved c_sc by -0.59 / -0.40 m); at 0.50 and 0.60 O equals Y within eps (the wedge bonds both).

## A2. Mesh-construction facts not in the README (all geometry-representation choices; none depends on a result)

1. The noding snap grid is **1e-6 m** (README: unspecified). At 1e-7 m the web-foot intersections left triangles with edges of 1e-7 m; at 1e-6 m the smallest triangle of every mesh is >= 9e-13 m^2 and every feature (>= 1 mm) is untouched.
2. Web ply lines and the TE closing line are clipped to the cavity and continued 0.5 mm into the shell, so that they CROSS the inner skin surface (a line ending on a segment is not noded robustly: before this a web ply face and, at ONE of the four levels, the adhesive fill of eta 0.25 were lost).
3. The layer interfaces are continued along the OML tangent until they cross the flat-back line, after dropping the last vertices that fold back (the outline normals turn quickly in the last millimetres: at the level m2 of eta 0.25 the 34 mm interface folded and the pressure-side reinforcement face vanished before this; pinned by `test_te_construction_is_level_independent_at_eta_025`).
4. The wedge polygon is the union of the polygons of EVERY maximal run of suction-side vertices whose stack is cut by the medial radius (the README described one wedge from the TE; at eta 0.50 the run starts one vertex in), the pressure-side interfaces being cut where they cross it.
5. Mesh quality [M, geometry only], variants Y, levels m1 / m2 / m3 / m4 (`mesh_gates.md`): minimum angle 20.0 deg at every mesh of eta 0.40 and 0.60, at 0.25 20.0 / 20.0 / 7.7 / 5.3 deg and at 0.50 1.7 / 1.8 / 2.1 / 2.6 deg (ONE to three triangles below 10 deg, all at the wedge apex or the cavity tip); no inverted triangle at any of the 40 meshes; at most 0.1 % of the sampled triangle centroids classify as cavity (all within a micrometre of a boundary).

## A3. Gate G-M (README section 5) evaluated on the meshes (geometry only; `mesh_gates.md`, `mesh_gates.json`, written by `tools/l5tw_t99_run.py mesh-gates` before this addendum was hashed and before any solve)

Per-material areas of Y and of O against T79's `integrate(...).area_by_name` at the four stations and all levels: every material of >= 1 % share within 0.34 % (largest: glass_uni 1.0033 at 0.25 m4, glass_uni 0.9984 at 0.60, CarbonUD 0.9994 at 0.50); total area of O 1.0000 / 0.9999 / 0.9997 / 0.9999; **G-M: met at every Y and O mesh**. The adhesive fill is the extra area of Y: 2.29e-3 / 2.89e-3 / 6.2e-5 / 0 m^2 at 0.25 / 0.40 / 0.50 / 0.60, identical across the levels to 0.1 %. Variant C is not compared with T79's untrimmed integral (its trim removes glass_uni by construction: 0.8914 / 0.8945 / 0.8943 / 0.9065 of the integral at 0.25 / 0.40 / 0.50 / 0.60 [M, geometry], i.e. the trimmed area is 9-11 % of the glass_uni, the quantity T90 estimated as the size of the EI_edge deficit's origin).
Element counts [M, geometry only], Y at m1 / m2 / m3 / m4: 0.25: 56.6k / 69.7k / 114.4k / 228.9k; 0.40: 50.9k / 67.1k / 106.4k / 193.2k; 0.50: 43.7k / 58.2k / 94.8k / 165.5k; 0.60: 37.5k / 48.5k / 81.8k / 141.2k triangles: the 4e5 shift rule of README section 6 is not triggered and m4 stays in the schedule.

## A4. Runs added to README section 9 by this addendum

Variants Y, C at m1, m2, m3 (m4 if the m3 solve fits in the dev job), as before; **O at m2** for the four stations; S1 (PCHIP) and S2 (orientation swap) for Y at m2, as before. The class of every quantity is read on Y; the C-versus-0R statement and the O-versus-Y statement are reported beside it.
