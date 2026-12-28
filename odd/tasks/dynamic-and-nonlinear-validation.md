# Dynamic coupled case and nonlinear static of the real blade

Follows the closure of L5 (`l5-two-way.md` L317, L331, L332). L5 stays closed whatever these studies give.

## Specs
- S1 (user, 2026-12-28, verbatim): "haz eso", on the two studies proposed: (1) a dynamic coupled case against OpenFAST; (2) the nonlinear static of the real blade.
- S2 (standing, `l5-two-way.md` S33): the agent decides with its own recommendations while the physics is not degraded; every measurement is checked.
- S3 (user, 2026-12-28, verbatim): "cuando este todo dejalo todo bien documentado teniendo en cuenta que es una documentacion para usuarios y desarrolladores no para agentes de IA. La documentacion debe ser tanto tectnica como nivel de usuario, y amena para el lector, completamente en ingles, dejando las opciones con mejores resultados por defecto en el codigo y la documentacion de todas las configuraciones y opciones y especificaciones tecnicas. Debe incluir tambien el informe de las validaciones hechas con sus configuraciones resultados, tablas y graficos, en formato markdown para que quien lo revise en github interesandose por el codigo pueda confiar en el. En lo que se ha hecho para validarlo y en como se usa. siempre usando lenguaje tecnico pero ameno para un usuario lector con conocimiento de los metodos implementados. No usas lenguajes o estructuras hechas para agentes de IA"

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
| M1 | inventory: existing documentation; every option with its default and its production value | running | |
| M2 | defaults in the code = the options with the best validated results (each change with its evidence and test) | waits M1 | |
| M3 | user guide, configuration reference, theory / developer guide, README, in English, for human readers | waits M1, M2 | `docs/` |
| M4 | validation report with configurations, tables and figures, failures included | waits D5, N3 | `docs/` |

## Log
- L1 (2026-12-28) Explorers: our BEM is quasi-steady and evaluated at the instantaneous azimuth; wind and pitch are constant, so shear is the only periodic case with no
  source change. T56 and T123 (nonlinear, stopped at z 95.2 m) predate the mesher fix f7f18809. Smoke of the march on the login node: a backtracking on |R| took tiny
  steps and was removed.
- L2 (2026-12-28) G1 read: rigid 1P increment agrees with quasi-steady AeroDyn (torque +0.66 % / -0.12 deg, thrust +1.61 % / -0.11 deg) and fails in phase against the
  pre-set UA_Mod 3 reference (5.60 / 4.35 deg, limit 2.9). Attribution runs declared in ADDENDUM_2 before any coupled result. G3 passes (0.14 %, 0.12 deg at most).
