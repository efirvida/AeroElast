# T123 ADDENDUM 1 (2026-12-24): budget, stop rule and linear reference of the nonlinear runs

Written after the smoke job 11799373 and before any twist, mode or panel number of this unit was read. `README.md` is not edited.

**Seen:** in the smoke, N20_S20 `F1` under aero `L1` converged its first load step (lambda 0.025) in 7 iterations and 509 s, about 70 s per iteration. Nothing else was read from that state (its product is moved to `smoke/`).

**Changes, only to section 5 (ii):**
1. Budget per case 5.5 h instead of 2.5 h: 40 steps of 5 - 7 iterations do not fit in 2.5 h.
2. Stop rule: a case also stops when the step has been halved 8 times (step below 0.025 / 256 = 1e-4 of the load). Without it a case that has met a barrier would spend the rest of its budget on ever smaller steps. The product says which of the two stopped it.
3. Each case also stores the linear solution with K of its OWN load vector. The pre-set compares a partly loaded state with "lambda x linear K"; for the cases with centrifugal load no such solution was stored. At lambda = 1 the comparison for those cases stays with K_eff.

Loads, mesh, solver settings, step, iterations per step, the ban on extrapolation and every word of the rule stay as they are.
