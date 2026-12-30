# The state of the trailing edge: open, closed, glued (written 2026-12-30, before any of these runs)

Question: how much of the torsional difference between our shell and the beam reference comes from the trailing-edge adhesive that SONATA adds and the blade file does not place?
Sensitivity study only. The production shell and the official blade file are not changed.

## Three states, three model families
| state | SONATA section (beam) | CalculiX solid section | our shell |
|---|---|---|---|
| A, open | `noadh`: the adhesive cells are deleted after SONATA trimmed the plies there, so the edge is open and the last 4 cm of arc or so lose material (stored) | contact: faces meet only at the tip sliver | trailing-edge nodes duplicated |
| B, closed, soft filler | adhesive E and G x 0.01 | the same | production mesh (one shared line of nodes, no filler) |
| C, glued | SONATA default (stored) | adhesive over 0.08 m of arc | bond added |
| C2, glued, wide | not run | adhesive over 0.16 m | - |

The A cells are therefore NOT the same object in the three families; only B and C are compared directly. The shell column has its own pre-set, written before it runs.
Solid sections at z 58.5 / 81.9 / 93.6 / 105.3 m (70.2 m cannot be built with a filler of 0.08 or 0.16 m, 58.5 m not with 0.16 m), prismatic, 8 chords long, h 0.1 m, C3D20R. Quantity: GJ_eff, middle-third window, area read. Known discretisation error of that
quantity: +0.8 to +1.8 % from 8 to 16 chords (`logs/l3v2/p7p72/report.md`); ratios between states at one station share it. State A may not converge with length (seen at z 55), so it is indicative.

## Seen before writing
SONATA A / C for GJ: 0.774 at 0.5 of the span, 0.788 at 0.6, 0.851 at 0.7, 0.893 at 0.8, 0.940 at 0.9. At z 71-81 m the solid GJ moved by about 1 % when the adhesive modulus was multiplied by 0.01 or 100 (L127), so stiffness of the glue was secondary there.
Published: Maes et al. (2024) removing the bond line raises torsional compliance by 12 to 18 %, 6 to 8 % from a 2.5 %-chord bond; Camarena et al. (2024) width matters, material hardly.

## Predictions
1. B is within 3 % of C in the solid at every station (closure matters, stiffness of the glue does not). 2. SONATA agrees: B within 3 % of C.
3. Doubling the width (C2) adds 2 to 6 %. 4. C exceeds A by 5 to 25 %, more inboard than outboard.

## Reading
If 1 and 2 hold, a shell closed at the edge already has most of what the glue gives, and "adhesive" explains little of the 18 %. If B falls well below C, the glue itself carries the difference and the shell lacks it. Either result is reported. No tolerance or reference changes.
