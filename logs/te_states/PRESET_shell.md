# The shell column of the trailing-edge study (written 2026-12-30, before any of these runs)

`tools/te_states_shell.py`, whole blade, chord-scaled meshes N20 and N30, mid-surface skins. States: open (edge nodes duplicated), base (production mesh, one shared line of nodes), soft / glue / hard
(strip of adhesive shells joining both skins along the first row of nodes, adhesive moduli x 0.01 / 1 / 100). The strip is 0.072 m wide at 0.4 of the span, 0.067 at 0.5, 0.065 at 0.6 and 0.7,
0.056 at 0.8, 0.046 at 0.9, 0.040 at 0.95, equal in both meshes; it starts at 0.2 of the span, and inboard of 0.4 its width depends on the mesh, so nothing is read there.

Quantities: GJ_eff(z) = torque / twist rate, straight-line fit of the skin-weighted ring twist over +-3 m about z 58.5, 70.2, 81.9, 93.6 and 105.3 m under a pure tip torque; parked first torsion frequency.
A ratio counts only where N20 and N30 agree within 1 % on glue / base.

Already seen: solid, soft glue / glue 0.983 at 93.6 m and 0.990 at 105.3 m, open / glue 0.875 and 0.929; SONATA soft / glue 0.84 at half span, 0.985 to 0.992 from 0.8 outward.
Predictions: 1. glue / base between 1.00 and 1.04 from z 81.9 m outward and between 1.01 and 1.10 at 58.5 and 70.2 m. 2. hard / glue below 1.03. 3. open / base below 0.95 everywhere. 4. soft / base within 1 % of 1.
5. First torsion frequency of glue 0 to 3 % above base.
Reading: if glue / base stays below 1.05, the missing bond is a minor part of the 14 % that our shell lacks against SONATA at z 85 to 100 m. If it is above 1.10, the bond is a main cause. In between: partial. No reference or production setting changes.
