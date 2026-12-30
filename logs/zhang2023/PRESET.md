# Does the missing edge reinforcement explain the frequencies of Zhang et al. (2023)? (written 2026-12-30 before the run)

Zhang, Song, Shen, Chen, Ocean Engineering 287 (2023) 115785: shell model of the IEA 15 MW blade in MSC Nastran. Table 4 and figure 7 list gelcoat, foam, carbon, triaxial and biaxial glass. The official blade also has unidirectional
glass (`glass_uni`) at the trailing edge (up to 30.6 mm per side) and leading edge (up to 3 mm); neither the text, table 4 nor figure 7 of the paper mentions it. Their frequencies (table 6, Hz): 1F 0.465, 1E 0.547, 2F 1.452, 2E 1.671, 3F 2.834, 3E 3.554, 1T 4.295, 4F 4.580.

**Runs.** Our shell, parked, same mesher settings, only the material of the three reinforcement layers changed in a copy of the blade file:
`base` (official), `foam` (reinforcement -> medium density foam, the closest to their figure 7, where foam fills everything outside the caps), `void` (reinforcement -> negligible stiffness and mass). Mesh N20 for all, N30 for `foam` (convergence, 1 %).

**Prediction.** 1E falls from 0.685 Hz to within 5 % of 0.547 Hz in `foam`; 2E and 3E fall by similar shares; the flap modes change little; torsion changes little.

**Classes, on 1E, `foam`.** EXPLAINED: within 5 % of 0.547. PARTLY: closes at least half of the gap (0.138 Hz) but not within 5 %. NOT: less than half.
The other modes are reported with their differences and judged by nothing: the paper leaves other inputs open (reference surface, web position 0.35 m from the mid-plane and running to the tip, version of the blade file).
An agreement in all modes would be an independent check against Nastran on the same physics; a disagreement in torsion is reported as such.
