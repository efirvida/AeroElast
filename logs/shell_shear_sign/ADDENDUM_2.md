# Addendum 2 to PRESET_shell.md (2026-12-30, still before any nonlinear state exists)

* The nonlinear path of the code (`assemble_fint(nonlinear)`, `assemble_kt`) is NOT used any more. Defect found: a rigid rotation of a curved shell must give no force, and it gives one that grows
  with the square of the rotation (blade mesh of 8 chord divisions: at 0.2 rad, up to 40 deg of false local rotation, 4 - 9 cm at the tip). The director update keeps only the two rotation components
  across the normal and drops the third, which matters at second order when walls face different directions. A flat plate turning in its plane, the only case tested, cannot show it. The linear production element is not affected.
* Replacement: `tools/corotational_shell.py`, element-independent corotational form around the LINEAR PRODUCTION element. Verified before use (`tools/tests/test_corotational_shell.py`, 17 passed):
  rigid rotation up to 2.5 rad, force = gradient of the energy, tangent against differences, elastica (0.1 %), 90 deg twisted beam against CalculiX NLGEOM (0.04 % and 0.95 %).
* Addendum 1 is therefore withdrawn: the original G1 applies again (tangent at rest = production stiffness, 1e-6). G5 is covered by the tests above.
* March tolerance stays 1e-7 of the full load; G3 unchanged. Verdict rule, loads, reads and stations unchanged.

CORRECTION (same day, no nonlinear state read yet): the cause given above is wrong. The false force comes only from the TRIANGLES of the nonlinear path; its quadrilaterals are exact, curved ones included
(`rigid_rotation_elements.txt`). The replacement and every rule stay as written.
