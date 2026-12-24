# T122 ADDENDUM 1 (2026-12-24): one more control, the strip loads spread per unit AREA instead of per NODE

Written after the N20_S20 solves and N20_S20 eigenpairs of this unit were read, BEFORE any N30_S30 twist difference was computed and before any area-weighted field exists. `README.md` is not edited.

**Why.** N20_S20 with `min_band_elements` 2 / 3 / 4 gives a ring twist at 0.8 R of -2.044 / -2.108 / -2.193 deg (K): finer bands do not settle it, they move it, and 0.6 R moves too (-0.275 / -0.299 / -0.317). The stored loads show the reason to test: the production rule gives every NODE the same weight, so extra nodes in the narrow bands draw load (z 89.5 - 94.5 m, share of the strip force on chord 0.6 - 0.8 from the trailing edge 0.215 -> 0.159, on 0.8 - 1.0 0.393 -> 0.460) at the same resultants. The "common load" is common in its strip force and moment, not in its pattern on the skin.

**Run.** Load case `area`: the force and moment of every strip re-spread by the same minimum-norm rule with weights = tributary skin area (T36's `weighted_min_norm`, its variant `d`), on N20_S20 and N30_S30 with `min_band_elements` 2, 3, 4, K and K_eff. Diagnostic load, not a proposal.

**What it means (fixed now, words of README section 3: below half = MAIN CAUSE, 0.5 - 0.75 = PARTLY, above = NOT THE CAUSE):**
* the change of the ring twist from 2 to 4 elements per band at fixed N, `area` against `base`: is the band effect a load-pattern effect?
* the N20_S20 / N30_S30 difference at 2 elements per band, `area` against `base`: is the difference between the two coupled-run sizings a load-pattern effect? Prior evidence (T36 `table.md`, coupled-run meshes, K_eff, 0.8 R): 0.122 -> 0.100 deg, so mostly NOT is expected here.
* Weights by area remove the node count from the pattern but keep the rule's linear shape over the section; they do not make it a real pressure distribution.
