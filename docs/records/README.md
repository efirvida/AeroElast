# Project records

Working documents written while the code was developed and compared: investigations, intermediate reports, decisions, drafts. They are kept because the code, the tests
and later documents refer to them, and because they show how a conclusion was reached.

**They are not documentation.** Before you use one, know that

- many describe methods, meshes and input files that no longer exist, and are superseded;
- several are in Spanish;
- the numbers were true for the code of their date. Current numbers are in the [validation report](../validation-report/README.md) and in
  [Known limits](../theory/limits.md);
- they use internal names for tasks and test cases, and some links and file names in them no longer resolve.

## Comparisons and results

| Record | Content | Language | State |
|---|---|---|---|
| [validation_l5_two_way.md](validation_l5_two_way.md) | the coupled IEA 15 MW rotor against OpenFAST and a published study, with everything needed to repeat it | English | current; source of the coupled numbers in the README and in Known limits |
| [validation_closures.md](validation_closures.md) | log of finished comparisons, and what makes each one invalid | Spanish | partly superseded |
| [validation_corotational_rotor_solver.md](validation_corotational_rotor_solver.md) | rotor solver, runs of May 2026 | Spanish | superseded |
| [validation_results_v01_v02_v04.md](validation_results_v01_v02_v04.md) | rotor performance, frequencies, yaw | Spanish | superseded |
| [iea15mw_validation_reference.md](iea15mw_validation_reference.md) | reference values for the IEA 15 MW turbine | Spanish | superseded |
| [vlm-bem-iea15mw-validation.md](vlm-bem-iea15mw-validation.md) | vortex lattice against BEM | English | superseded; the method is not validated |
| [article_draft_wind_energy.md](article_draft_wind_energy.md) | draft of an article | Spanish | superseded |

## Investigations

| Record | Question | Language |
|---|---|---|
| [shell_vs_beam_sectional_validation.md](shell_vs_beam_sectional_validation.md) | Why do section stiffnesses of shell and beam differ? | Spanish |
| [twist_distortion_diagnosis.md](twist_distortion_diagnosis.md) | What is the twist of a section that deforms? | Spanish |
| [blade_input_divergence_utd_vs_official.md](blade_input_divergence_utd_vs_official.md) | How do two published definitions of the blade differ? | Spanish |
| [model_parity_audit.md](model_parity_audit.md) | Do our model and the reference describe the same turbine? | English |
| [blade_mesh_size_rule.md](blade_mesh_size_rule.md) | How fine must a blade mesh be? For users: [Meshes](../user-guide/02-meshes.md) | English |
| [origin_main_integration_2026-09-30.md](origin_main_integration_2026-09-30.md) | What changed when two lines of development were merged? | English |
| [formulations/teoria_formulacion_fsi_rotor.md](formulations/teoria_formulacion_fsi_rotor.md) | Earlier formulation of the rotor solver. Now: [Rotating frame](../theory/rotating-frame.md) | Spanish |

## Replaced guides

| Record | Use instead |
|---|---|
| [cli-reference.md](cli-reference.md), [mesh-cli.md](mesh-cli.md) | [Commands](../reference/command-line.md), [Configuration](../reference/configuration.md) |
| [windio2-input.md](windio2-input.md) | [Meshes](../user-guide/02-meshes.md) |
| [adding-validation-tests.md](adding-validation-tests.md), [validation-workflow.md](validation-workflow.md), [validation-diagnostics.md](validation-diagnostics.md) | [Adding a validation](../developer/adding-validation.md) |
| [validation-environment.md](validation-environment.md) | [Installation](../getting-started/installation.md), [Testing](../developer/testing.md) |
