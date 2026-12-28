# Dynamic coupled case and nonlinear static of the real blade

Follows the closure of L5 (`l5-two-way.md` L317, L331, L332). L5 stays closed whatever these studies give.

## Specs
- S1 (user, 2026-12-28, verbatim): "haz eso", on the two studies proposed: (1) a dynamic coupled case against OpenFAST; (2) the nonlinear static of the real blade.
- S2 (standing, `l5-two-way.md` S33): the agent decides with its own recommendations while the physics is not degraded; every measurement is checked.

## Tasks
| id | what | state | where |
|---|---|---|---|
| D1 | pre-set, decks, cases, reader (10 tests) | done, 806599dc | `logs/dyn_shear/PRESET.md`, `ADDENDUM_1.md`, `tools/dynshear_*.py` |
| D2 | OpenFAST, 10 runs | job 11802577 | `$SCRATCH/dyn_shear/of` |
| D3 | coupled shear runs N20 / N30 | jobs 11802573 / 11802574 | `$SCRATCH/dyn_shear/n20-*`, `n30-*` |
| D4 | gate G1: rigid BEM azimuth sweep against rigid OpenFAST | not started | |
| D5 | verdict S1 - S3, sensitivities | waits D2 - D4 | |
| N1 | march tool with pseudo-time fallback (4 tests), pre-set | done, b940a02b | `logs/nl_blade/PRESET.md`, `tools/nlblade_march.py` |
| N2 | N20 march, corrected mesh | job 11802578, restartable | `$SCRATCH/nl_blade/n20` |
| N3 | reads N1 - N5 (box, flat_cut, panel, axis) | waits N2 | |
| N4 | N30 | waits N2 | |

## Log
- L1 (2026-12-28) Explorers: our BEM is quasi-steady and evaluated at the instantaneous azimuth; wind and pitch are constant, so shear is the only periodic case with no
  source change. T56 and T123 (nonlinear, stopped at z 95.2 m) predate the mesher fix f7f18809. Smoke of the march on the login node: a backtracking on |R| took tiny
  steps and was removed.
