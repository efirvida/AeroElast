# T124 design note: the trailing-edge fill rule

Written before any change under `src/` (mesher `gmsh_skin.py` sha256 `ee3b527a...`, tree 2280cdc9). Numbers: raw N30_S30 mesh (no solve), nd 1 side, `tools/l5tw_t124.py strip --rules`, full table in `design_strip_N30_S30.md`. D11 = span, D22 = chordwise bending stiffness about mid-thickness.

## What the strip is

Outboard of eta 0.3 `Shell_skin` ends at arc 0.99. The last 1 % of arc carries two layers, in source order from the outside inward: coating (1 mm) and trailing-edge reinforcement (t_r: 30 mm to eta 0.53, 4.3 mm at 0.695, 2.0 at 0.757, 1.0 at 0.78, 0.2 at 0.796, 0 at 0.8163). Its chordwise neighbour carries the same two layers **plus** the outer skin (t_s: 2.0 mm, 1.86 at 0.82). So

    strip thickness = coating + t_r          neighbour = coating + t_s + t_r

The present rule gives the strip the neighbour's stack only when t_r is exactly zero. D22 falls from 25 N m at eta 0.757 to 0.45 at 0.813 and returns to 24 at 0.8175.

## Candidate rules

| rule | what it does | spanwise continuity | elements touched | verdict |
|---|---|---|---|---|
| T threshold | fill when t_r is below some thickness (the verifier's counterfactual: strip under 2 mm) | jump of t_s = 2 mm at the threshold (D22 x 7 - 9 at eta 0.78); a different threshold only moves it | eta 0.78 - 0.8163 | rejected, requirement (b) |
| X extend | add the neighbour's skin to the strip wherever it is missing | continuous | the whole strip, eta 0.3 - 0.8163 | defensible, **option for the user** |
| U top-up | add only the part of the missing skin that the strip's own structural layers do not already make up: s = max(0, 1 - t_own / t_missing) | continuous | t_r < t_s only: eta 0.757 - 0.8163 | **chosen** |

## The chosen rule (U)

1. *Coating*: a layer of isotropic material (as today). *Structural*: any other live layer.
2. An element is **bare** when it has no structural layer (today's coating-only element), or when its outermost structural layer lies *under* another structural layer elsewhere in the mesh, i.e. its outer skin is missing. Source order of skin cells is outside to inside (`windio2_basis.map_stack`).
3. The TE band is the set of bare elements edge-connected to an element with a corner on the seam, as today.
4. Each band element takes as reference the cell of an edge neighbour that is not bare, spread by the same Jacobi passes (lowest index first), as today.
5. Without structural layers: the reference cell itself, the same object as today. Otherwise: its own layers, plus the reference's layers that it lacks, scaled by s, where t_own is its structural thickness and t_missing the structural thickness of the missing layers. With s = 0 the element keeps its own cell object.

Physical reasons:

- The strip is a laminate that lost its skin. The skin and the reinforcement share the job of carrying the edge; where the reinforcement alone is at least as thick as the skin the edge is a real shell, where it tapers out the skin has to take over. The rule makes the strip's structural thickness max(t_r, t_s).
- Both ends are exact limits, not chosen numbers: s -> 0 as t_r -> t_s, s -> 1 as t_r -> 0, where the element becomes the neighbour's stack, which is what the present fill gives just outboard. There is no threshold constant.
- The scaled skin is a modelling interpolation, not a layer in the yaml. So is the present fill.

## Requirements

- **(a) trace strip removed**: over eta 0.757 - 0.8163 the strip is 3.0 - 2.9 mm (before: 3.0 down to 1.0).
- **(b) no jump**: table below; thickness is continuous at both ends, and D22 stays between 24 and 26 N m over the whole transition.

| eta | before: h, D11 / D22 | U: h, D11 / D22 | X: h, D11 / D22 | neighbour D11 / D22 |
|---|---|---|---|---|
| 0.322 | 31.0, 1.04e5 / 4.03e4 | same | 33.0, 1.21e5 / 4.97e4 | 1.21e5 / 4.97e4 |
| 0.608 | 19.1, 2.30e4 / 8.96e3 | same | 21.1, 2.96e4 / 1.25e4 | 2.96e4 / 1.25e4 |
| 0.688 | 5.82, 504 / 206 | same | 7.82, 1230 / 550 | 1230 / 550 |
| 0.729 | 3.99, 146 / 60.9 | same | 5.99, 524 / 232 | 524 / 232 |
| 0.757 | 3.04, 60.0 / 25.5 | same | 5.04, 299 / 132 | 299 / 132 |
| 0.779 | 2.01, 16.8 / 7.18 | 3.00, 56.5 / 24.6 | 4.01, 139 / 63.0 | 139 / 62.9 |
| 0.796 | 1.19, 2.57 / 1.20 | 3.00, 47.8 / 25.9 | 3.19, 57.8 / 31.6 | 57.8 / 31.6 |
| 0.813 | 1.03, 0.66 / 0.45 | 2.92, 40.4 / 24.4 | 2.95, 41.7 / 25.2 | 41.7 / 25.2 |
| 0.8175 | 2.89, 38.4 / 23.8 | same | same | 38.4 / 23.8 |
| 0.903 | 2.03, 13.1 / 8.11 | same | same | 13.1 / 8.11 |

- **(c) gelcoat-only bands unchanged**: step 5 returns the reference cell itself, chosen by the same passes. One intended exception: today a gelcoat-only element could take its stack *from a trace strip element* (lowest index); a bare element is no longer a source. Whether that happens on N20_S20 / N30_S30 is measured (RESULT.md).
- **(d) generic**: layers, isotropy, thickness, source order, edge neighbours. No layer or material names of the blade are written in the rule (names are only compared with each other).
- **(e) inboard, eta 0.3 - 0.757**: left as defined, bit for bit (s = 0). It is softer than its neighbour: D22 ratio 0.81 at eta 0.32, 0.37 at 0.69, 0.26 at 0.73, 0.19 at 0.757. It is not a hinge in the sense of the defect: its D22 is never below 25 N m, the value of the filled strip and of its neighbour just outboard (24 at 0.8175), against 0.45 in the defect. The ratio 0.19 at eta 0.757 is the lowest that remains and is a property of rule U; rule X would remove it.

## Option X, for the user

"The skin reaches the trailing edge": the strip becomes identical to its neighbour at every eta. It is simpler to state and arguably closer to a built blade, but it adds the skin to about 53 m of span where the yaml ends it on purpose or by convention, so it changes every mesh inboard as well (mass and edgewise stiffness). Not implemented, no switch.

## Known limits of rule U

- "Bare" needs the reinforcement to appear under a skin somewhere in the mesh; a blade whose reinforcement never lies under a skin keeps its strip as defined.
- The comparison is by thickness, not stiffness (glass_uni against triax): D22 varies 24 - 26 N m over the transition, D11 60 -> 40, both smooth.
- Nothing is changed in the coreless skins outboard of eta 0.8163.

---

# Addendum 1 (after VERIFICATION.md, before the second code edit)

The text above is unchanged; its hash is in `design_sha256.txt`, the hash with this addendum in `design_addendum1_sha256.txt`.

**User decision (2026-12-24):** rule U stays. Rule X is not implemented; it is recorded in RESULT.md as a model sensitivity.

## Core and inner skin in the neighbour

Step 5 said "t_missing the structural thickness of the missing layers". That is wrong when the neighbour also has an inner skin: both skins were counted, so a 3 mm reinforcement beside a 2 mm outer skin was still topped up. It now reads:

- **Measured against the outer skin only.** The defect is a strip without its outer skin, so t_missing is the thickness of the neighbour's outermost structural layer. Where the reinforcement is as thick as that one skin, nothing changes. Core and inner skin are not counted: they are what makes the neighbour a sandwich, not what the strip lost.
- **Everything the strip lacks is copied, with the same factor s.** That includes core and inner skin. Reason: where the reinforcement reaches zero, the coating-only fill takes the neighbour's whole stack. Copying only the skin would leave a jump of the core plus inner skin at that point. With one factor the strip is continuous at both ends: nothing at s = 0, the whole stack at s = 1.
- Consequence: "structural thickness = max(own, skin)" holds without an inner skin in the neighbour. With one, it rises towards both skins as the reinforcement vanishes.

On the IEA-15 meshes no changed element has an inner skin beside it, so this must not change them. A core sliver (2 - 6 elements per mesh, eta 0.815) was already copied and not counted.

## Two layers with the same name in the strip

Own layers were looked up by name, so the second one was lost. All own layers are now kept, together, at the place of that name in the neighbour's stack.
