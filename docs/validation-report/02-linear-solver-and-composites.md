# 2. Linear solver and composites

**Question.** When elements are assembled into strips, tubes and boxes, with isotropic walls or laminates, do deflections, stresses
and frequencies agree with theory and with a second code?

A blade is a closed, thin-walled composite section. This chapter works towards it from a flat strip, adding one feature at a time:
a single ply, a full laminate, a closed section, and a closed composite section with a thickness step like the edge of a spar cap.

## Configuration

| | |
|---|---|
| Strips | 1 m long, 0.05 or 0.1 m wide, clamped at one end |
| Laminates | [0], [90], [0/90]s, [0/90], [0/45/-45/90]s and [0/90/45/-45]s, 5 mm thick |
| Isotropic box | 30 m long, 0.6 by 1.0 m, wall 50 mm, aluminium; up to 320 elements along the span |
| Composite tubes | radius 1 m; angle plies, unbalanced plies, a sandwich wall, and a wall with a thickness step of 8 to 1 |
| D-shaped tube | radius 2.25 m, 100 m long, wall 80 mm, steel; 48 by 400 elements |
| Elements | MITC4 and MITC3, with the laminate stiffness from classical lamination theory |
| Second code | CalculiX 2.20 and 2.23: S4 and S8R shells, C3D20R solids with one brick per ply |

The composite tubes are built with the same laminate assembly and wall offset as the blade, so they test that path as well.

## Results

<!-- table: solver_summary -->

| Benchmark | Reference | Comparisons | Worst error, % | Its tolerance, % | Closest approach to a tolerance, % of it | Result |
|---|---|---:|---:|---:|---:|---|
| Isotropic cantilever, four loads | beam theory; CalculiX | 7 | 2.84 | 5.0 | 57 | pass |
| Isotropic cantilever, five modes | CalculiX | 1 | 0.73 | 5.0 | 15 | pass |
| Orthotropic cantilever | beam theory; CalculiX | 2 | 3.65 | 5.0 | 73 | pass |
| Laminate [0/90/45/-45]s, static | lamination theory; CalculiX | 6 | 1.68 | 2.5 | 67 | pass |
| Five laminates, axial load | lamination theory; CalculiX | 10 | 1.50 | 2.5 | 60 | pass |
| Five laminates, bending | lamination theory; CalculiX | 10 | 1.74 | 3.0 | 58 | pass |
| Membrane-bending coupling | lamination theory; CalculiX | 6 | 0.37 | 2.0 | 18 | pass |
| Five laminates, five modes each | CalculiX | 5 | 1.08 | 3.0 | 36 | pass |
| Bend-twist coupling of an unbalanced strip | free-edge lamination theory; Ritz; CalculiX solid | 12 | 2.91 | 5.0 | 58 | pass |
| Outer-fibre and ply stress | beam and lamination theory; CalculiX | 25 | 3.41 | 5.0 | 68 | pass |
| Torsion of closed tubes | Bredt-Batho | 10 | 0.58 | 5.0 | 12 | pass |
| Closed box: mass and stiffness | thin-wall theory | 6 | 0.34 | 0.5 | 68 | pass |
| Closed box: parked modes | Timoshenko beam; torsion wave | 5 | 0.48 | 2.0 | 24 | pass |
| Closed box: stiffening by rotation | rotating beam equation; Wright et al. 1982 | 2 | 0.60 | 3.0 | 20 | pass |
| Closed composite tubes: EA, EI, GJ | thin-wall theory of the laminate | 28 | 1.12 | 2.0 | 56 | pass |
| D-shaped tube under its own weight | beam theory; CalculiX | 3 | 0.97 | 5.0 | 19 | pass |
| Free vibration, time integration | beam theory; exact recursion | 2 | 2.82 | 5.0 | 56 | pass |

<!-- end table -->

![Every comparison, as a fraction of its tolerance](figures/solver_errors.png)

All comparisons pass. The largest error, 3.65 %, is an orthotropic strip bent in its own plane. In-plane bending is the slowest
load for a four-node element to converge, because its edges cannot curve.

**Laminates.** Five layups were loaded along the span and in bending, each compared with both lamination theory and CalculiX. The two
references fail in different ways, so agreement with both is stronger than with either. The [0/90] layup also bends when
pulled. That coupling is reproduced within 0.02 % of theory and 0.37 % of CalculiX.

![Five laminates against theory and CalculiX](figures/solver_laminates.png)

Two bars stand out. The quasi-isotropic laminate in bending is 1.74 % from theory but only 0.19 % from CalculiX: both shells depart
from the strip formula in the same way, so the difference lies in the formula. The [90] laminate under axial load is 1.4 % to 1.5 % from
*both* references, so there the difference belongs to this code on this coarse mesh of 4 by 10 elements.

**Bend-twist coupling.** An unbalanced strip twists when it bends, the mechanism that makes a blade shed load. The twist is
within 2.9 % of a free-edge solution, and within 0.25 % of a CalculiX solid model that resolves every ply.

**Ply stress.** Stress jumps between plies, so an average over the thickness is of no use for strength. The stress of the outer ply
matches lamination theory within 0.03 % under axial load. The largest differences are 3.41 % against CalculiX, on a soft 90-degree
outer ply, and 3.03 % on the small transverse curvature in bending.

**Closed sections.** The torsion of an isotropic tube is within 0.6 % of the Bredt-Batho formula. For the composite tubes, the axial,
bending and torsional stiffness are within 1.2 % of thin-wall theory. This matters in the next chapter: the same extraction, on
the same kind of section with a known answer, does *not* show the torsional difference found on the full blade.

**Rotation.** Spinning a beam stiffens it. The increase of the squared frequency with the squared rotor speed is within 0.6 % of the
rotating-beam equation, flapwise and edgewise.

## Conclusion and limits

The solver reproduces theory and CalculiX for the ingredients of a blade section.

- Free vibration in time is 2.8 % below the beam frequency on its test mesh. The time integration itself adds only 0.006 %;
  the rest is the mesh.
- The D-shaped tube needs a fine mesh along the span: 200 layers give 0.97 % and 400 layers 0.04 %. Long, slender tubes converge
  slowly with low-order elements, so a mesh study is part of any new model.
- Two axial comparisons with CalculiX are left out: at a point load the displacement grows without limit as the mesh is refined, so
  agreement there proves nothing. The average over the loaded edge is used instead.

## Reproduce

```bash
python -m pytest tests/validation/parity -m "not slow" -s                                    # strips, laminates, tubes, ply stress
python -m pytest tests/validation/blade/test_laminate_bend_twist.py -s                       # bend-twist coupling
python -m pytest tests/validation/benchmarks/test_analytic_beam_closed_section.py -s         # closed box, about ten minutes
python -m pytest tests/validation/blade/v2/test_composite_closed_section_abd.py -s           # composite tubes
python -m pytest tests/validation/benchmarks/test_dtube_gravity.py -s                        # D-shaped tube
```

Comparisons with CalculiX are skipped if `ccx` is not installed. The full list is in [`data/solver_all.csv`](data/solver_all.csv).

## References

- R. M. Jones, *Mechanics of Composite Materials*, 2nd ed., Taylor & Francis, 1999.
- J. N. Reddy, *Mechanics of Laminated Composite Plates and Shells*, 2nd ed., CRC Press, 2004.
- A. D. Wright, C. E. Smith, R. W. Thresher, J. L. C. Wang, *Vibration modes of centrifugally stiffened beams*, Journal of Applied
  Mechanics 49, 197-202, 1982. [doi:10.1115/1.3161966](https://doi.org/10.1115/1.3161966)
- N. M. Newmark, *A method of computation for structural dynamics*, Journal of the Engineering Mechanics Division, ASCE 85, 67-94,
  1959.
- CalculiX, <https://www.calculix.de>
