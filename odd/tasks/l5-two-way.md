# L5 two-way coupling (thesis plan steps 4+5 merged, one-way as an internal gate)

Opened 2026-12-04 (user L1-L2). The rated, steady, tower-off two-way rotor: deformation feeds back into the built-in BEM;
compared with OpenFAST BeamDyn + AeroDyn and Zhou et al. 2025; the thesis quantity is the flexible-minus-rigid torque/power delta.

## Specs

- S1 (user L1, verbatim): "mientras espermaos vamos a planificar L5, porque one-way? tenemos alguna referencia one-way para comparar? me gustaria ir directo a two-way"
- S2 (user L2, verbatim choice): "Two-way con one-way como gate (Recomendado)": steps 4 and 5 of odd/tasks/thesis-validation-plan.md are merged; the one-way gate (T20 mesh convergence + shell vs BeamDyn under the same loads) closes with the existing material, no separate campaign, before any two-way number is read.
- S3 (user L2, verbatim choice): "OpenFAST con BeamDyn de SONATA + deck (Recomendado)": a BeamDyn blade built from SONATA on the windIO v2 yaml (same input as the shell) is run flexible and rigid in OpenFAST; the existing deck reference (thesis plan L9: power -2.47 %, torque -2.46 %, thrust -11.72 %) is the input sensitivity.
- S4 (user L2, verbatim choice): "Medirlo primero, decidir después (Recomendado)": the deformed flap slope / precurve channel that AeroDyn uses and our BEM does not (l5-one-way S6) is quantified in torque and thrust before deciding implement or declare.
- S5 (thesis plan step 5 acceptance, carried): 5 % on mean torque / power / thrust and tip twist; the flexible-minus-rigid torque and power deltas compared between the two codes; every red with cause and torque/power sensitivity (thesis plan S3).
- S6 (carried decisions, l5-one-way L48/L50): mesh band |q(N) - q(N30)| <= 1 %, deltas <= 0.2 pp; skin wall-length weights for twist; SONATA arbitrates the structural model, deck = OpenFAST input difference; rated 10.59 m/s, 7.56 rpm, tilt -6 / precone -4, tower and wake off, UA_Mod 3 in the OpenFAST decks (thesis plan L9).

## Tasks

- T1 | S2 S6 | parent | running (l5-one-way T20, SLURM 11771335-38) | gate a: one-way mesh convergence on the frozen b43aa73a src
- T2 | S2 S6 | worker | pending (after T1) | gate b: shell vs BeamDyn (SONATA 6x6 and deck) under the same production loads on the converged mesh: tip flap, edge, twist at r/R 0.95 and the r/R <= 0.95 profile; reuse l3-v2 phase 7 tools (l7a_run --bd, l7n_sonata); verdict per quantity
- T3 | S3 | worker | pending | OpenFAST two-way reference with a SONATA-derived BeamDyn blade (flex + rigid, the L9 deck settings), means over the settled revolutions; deck vs SONATA reference deltas side by side
- T4 | S4 | worker | pending | flap slope / precurve feedback channel: its effect on rated torque / power / thrust (OpenFAST with and without it, or our BEM fed the deformed geometry as a diagnostic); then user decision implement vs declare
- T5 | S5 S6 | parent + worker | pending (after T1-T4) | our two-way rated steady run (production, deformed twist and radius on, skin weights) on the converged mesh: means and tip twist vs OpenFAST (SONATA, deck), flexible-minus-rigid deltas vs both; Zhou secondary
- T6 | S5 | parent | pending | verdict rows, sensitivities of every red, thesis plan steps 4+5 closed or declared

## Log

- L1 (2026-12-04, user) "mientras espermaos vamos a planificar L5, porque one-way? tenemos alguna referencia one-way para comparar? me gustaria ir directo a two-way"
- L2 (2026-12-04, parent + user) Parent: one-way separates the error sources (structure, load transfer, feedback). There is no
  published one-way reference; the reference is built (BeamDyn alone under the same loads), and most of it already exists
  (l3-v2 T55/T57/T64/T66: vs linear deck BeamDyn flap -3.5 %, edge +17-18 %, twist -20/-23 %; shell tip twist vs SONATA
  +2.7 %). Two-way risks: the OpenFAST flex reference uses the deck, whose elastic twist is ~20 % below SONATA on the same
  yaml; our BEM gets deformed twist and radius but not the deformed flap slope / precurve that AeroDyn uses. User choices:
  S2, S3, S4.
