# Geometrically nonlinear static solve of the rotating IEA-15 blade at rated

Continues l5-two-way T8/T11 (odd/tasks/l5-two-way.md L13-L16, L22-L26, L33, L35). The total-Lagrangian static
Newton stops at lambda 0.04-0.05 of the L5 rated load on the real blade; this document measures, debugs and fixes it.
Worktree ../fem-shell-t8, branch feat/nl-rotating-blade (from feat/windio2-support 8cd79862, after the gmsh-mesh-quality merge).

## Specs

- S1 (user, verbatim): "me preocupa porque el solver no lineal no pasa, tienes alguna teoria? hay que remedirlo,
  debuguearlo y corregirlo". Re-measure: the TL march limit (lambda), the softest K_T mode (shape, location, eigenvalue)
  on the current mesh (merged gmsh-mesh-quality: tip cap, web-aware inset), parked and rotating, N8 and N20.
- S2 (same quote, "debuguearlo"): decide model vs solver with evidence: the linear buckling load factor lambda_cr of
  (K + lambda K_G(sigma_lin)) under the L5 rated load and its mode vs the TL barrier; and which model feature moves the
  barrier (the gelcoat-only TE strip, Engram #179 / gmsh-chord-scaled-mesh T5c option B; near-tip skin thickness; the
  tip region cut by eta_bounds), with the centrifugal pre-stress on and off.
- S3 (same quote, "corregirlo"; user L33 of l5-two-way verbatim: "Desarrollar el solver ahora"): a rated nonlinear
  static solve of the rotating blade that reaches lambda 1 on a mesh converged for the reported quantity; acceptance as
  l5-two-way S8.3: nl - lin tip flap/edge and twist r/R 0.6/0.8/0.95 vs BeamDyn nl - lin (L13: twist -0.38 / -0.68 /
  -0.75 deg, flap -0.65 m rotating) and CalculiX NLGEOM where it converges. If the cause is the model (an unphysical
  local instability), the representation change is a user decision before it becomes production.
- S4 (user, verbatim): "arranca T8 en esta seccion mientras esperamos". Runs alongside the l5-two-way T15 full suite
  (SLURM 11775047 on the live main tree): no edits to the main tree's src/ or tests/ until it ends; work in the worktree.

## Tasks

- T1 | S1 S4 | worker (worktree) | pending | re-measure the TL barrier and the softest K_T modes on the merged mesh, N8 and N20, parked (channel a, L15 load) and rotating (7.56 rpm, K_G + K_SP)
- T2 | S2 | worker (worktree) | pending | linear buckling lambda_cr and mode under the L5 rated load (parked and rotating) vs the T1 barrier; the model-feature perturbations (TE strip fill B, near-tip skin, eta cut) on lambda_cr and, for the decisive one, the TL barrier
- T3 | S3 | pending | the fix chosen from T1-T2: continuation (arc-length / displacement control) in the TL static path and/or the model representation (user decision); RED-first
- T4 | S3 | pending | acceptance: rated rotating nonlinear solve to lambda 1, mesh convergence of the reported quantities, nl - lin vs BeamDyn nl - lin and ccx NLGEOM

## Log

- L1 (2026-12-06, user, verbatim) "me preocupa porque el solver no lineal no pasa, tienes alguna teoria? hay que
  remedirlo, debuguearlo y corregirlo"; then "arranca T8 en esta seccion mientras esperamos".
- L2 (2026-12-06, parent) Theory going in (l5-two-way L13-L26): the TL implementation matches ccx NLGEOM on a
  uniform-thickness proxy to lambda 1 and the Sze benchmarks (L23-L25); ccx NLGEOM also fails on the real layup (L22);
  the barrier mode is a 21-22 node bending patch at z 113.0-114.2 that the tip cap does not remove (L26). Ranked:
  (A) an unphysical local instability of a thin near-tip / gelcoat-only TE panel (model), (B) load-control Newton
  cannot pass a limit/bifurcation point (method), (C) element/mesh pathology (least likely: gate passes, 0 violations).
