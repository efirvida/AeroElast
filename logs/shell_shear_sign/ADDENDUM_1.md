# Addendum 1 to PRESET_shell.md (2026-12-30, before any nonlinear state exists; job 11803628 reached none)

* G1 FAILED as written (3.6e-4 against 1e-6) and stays recorded as failed. Cause: the quadrilateral of the nonlinear path (`assemble_fint(nonlinear)`, `assemble_kt`) is another
  formulation than the linear production element (MITC4+/D); no nonlinear /D form was adopted in the code. At rest the element matrices differ by 7.6e-4 (median), 6.8 % (worst); triangles are identical.
  Consequence: "linear" in the verdict is now K_T(0), so that both sides use the same element. The production K is still reported; its box twist must stay within 1 % of K_T(0) (new G1b).
* G5 (new): the tangent agrees with the central difference of the internal force about a 1 m flap field within 1e-4 for a flap and an edge direction at the best step. If not, no verdict.
* Newton tolerance: the first step (2 % load) stopped at 2.9e-6 of the applied load, flat over 17 iterations. The march accepts a step at 1e-7 of the FULL load; states used in the verdict still need G3 (1e-6 of the applied load).
