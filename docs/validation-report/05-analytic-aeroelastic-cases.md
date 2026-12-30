# 5. Analytic aeroelastic cases

**Question.** Does the coupled machinery (time integration, rotating frame, load transfer and feedback) find the right answer on
problems whose answer is known exactly?

On a full blade, a difference from another code can come from the model or from the coupling. Here the structure is a plain box beam
and the theory is complete, so only the machinery is left to blame. Three cases add one ingredient at a time.

## Configuration

| | Case 1: time integration | Case 2: rotating beam | Case 3: divergence |
|---|---|---|---|
| Structure | aluminium box, 30 m, 0.6 by 1.0 m, wall 50 mm | same as case 1 | box wing, 30 m, 1.0 by 0.5 m, wall 10 mm |
| Elements | MITC3 | MITC3 | MITC4 |
| Mesh, span by wall | 40 by 2; frequency up to 160 by 8 | 40 by 2 up to 240 by 12 | 160 by 8, with 20 aerodynamic strips |
| Boundary condition | clamped root | clamped root, on the rotation axis | clamped root |
| Load | initial shape; step force | none | lift proportional to the local angle |
| Time integration | Newmark, average acceleration, no damping | the same | static, and in time through the coupling library |
| Reference | exact recursion; Timoshenko beam | rotating-beam equation | closed-form divergence |

All three use the production solver, not a simplified copy.

## Case 1: time integration

A beam released from its first mode must oscillate with a period error that the theory of the Newmark method predicts exactly. A
suddenly applied force must produce a peak of twice the static deflection.

<!-- table: analytic_integrator -->

| Check | Reference | Error, % | Tolerance, % | Result |
|---|---|---:|---:|---|
| Total mass in each direction | exact wall mass | < 0.0001 | 1e-08 | pass |
| Lumped mass of each degree of freedom | row sums of the mass matrix | < 0.0001 | 1e-10 | pass |
| Tip history, 32 steps per period | exact recursion | < 0.0001 | 0.0001 | pass |
| Period error, 32 steps per period | (omega dt)^2 / 12 | 0.26 | 1.0 | pass |
| Tip history, 64 steps per period | exact recursion | < 0.0001 | 0.0001 | pass |
| Period error, 64 steps per period | (omega dt)^2 / 12 | 0.06 | 1.0 | pass |
| Ratio of the two period errors | second-order accuracy | 0.19 | 3.0 | pass |
| First flapwise frequency, 160 x 8 mesh | Timoshenko beam | 1.44 | 2.0 | pass |
| Step load, peak over static deflection | 2, less the share of the higher modes | 2.34 | 3.05 | pass |
| Step load, mean over static deflection | 1 | 0.0025 | 0.018 | pass |

<!-- end table -->

All pass. The first checks look trivial but are the reason this case exists. When it was first run, the solver was integrating with
about 2 % of the beam's mass, a defect in how the mass matrix was condensed. It affected three solvers and had passed every earlier
test. It was corrected, and this test now guards against it. Transient results from before that correction should not be used.

## Case 2: rotating beam

Rotation stiffens a beam through centrifugal tension and, within the rotor plane, softens it because the force follows the
displaced mass. The *stiffening coefficient* is the increase of the squared frequency divided by the squared rotor speed. The rotor
turns at 0.4 times the first flapwise frequency.

<!-- table: analytic_rotation -->

| Direction | Mesh, span x wall | Stiffening coefficient | Reference | With shear and rotary inertia | Error, % | Tolerance, % | Result | Frequency error, % | Tolerance, % | Result |
|---|---:|---:|---|---:|---:|---:|---|---:|---:|---:|
| flapwise | 40 x 2 | 1.18856 | 1.19103 | 1.18809 | -0.21 | 3.0 | pass | 17.00 | 2.0 | **fail** |
| flapwise | 80 x 4 | 1.18902 | 1.19103 | 1.18809 | -0.17 | 3.0 | pass | 4.57 | 2.0 | **fail** |
| flapwise | 160 x 8 | 1.18888 | 1.19103 | 1.18809 | -0.18 | 3.0 | pass | 1.19 | 2.0 | pass |
| flapwise | 240 x 12 | 1.18881 | 1.19103 | 1.18809 | -0.19 | 3.0 | pass | 0.55 | 2.0 | pass |
| edgewise | 40 x 2 | 0.18822 | 0.18847 | 0.18669 | -0.13 | 3.0 | pass | 17.30 | 2.0 | **fail** |
| edgewise | 80 x 4 | 0.18785 | 0.18847 | 0.18669 | -0.33 | 3.0 | pass | 4.67 | 2.0 | **fail** |
| edgewise | 160 x 8 | 0.18749 | 0.18847 | 0.18669 | -0.52 | 3.0 | pass | 1.24 | 2.0 | pass |
| edgewise | 240 x 12 | 0.18738 | 0.18847 | 0.18669 | -0.58 | 3.0 | pass | 0.59 | 2.0 | pass |

<!-- end table -->

![Rotating beam under mesh refinement](figures/analytic_rotation.png)

The tolerance applies to the finest mesh, where both quantities pass. The stiffening is right on every mesh. The frequency itself
needs refinement: 17 % too high on the coarsest mesh, 0.6 % on the finest. The two coarse meshes are marked as failures to show the
trend, not as defects. The lesson for users is that a flat-walled box needs many triangles along its span.

The edgewise coefficient deserves a second look, because its error *grows* with refinement, from 0.13 % to 0.58 %. That usually means a
wrong limit. Here it is the reference that is incomplete: it leaves out shear deformation and rotary inertia, which the shell has. A beam
solution with both, computed for this report, gives the dashed lines. The solver approaches them from above and ends 0.4 % away
edgewise and 0.06 % flapwise.

The coefficients for the two directions must differ by exactly 1; the solver gives 0.9985 and 0.9993 on two meshes.

## Case 3: torsional divergence

When the lift acts ahead of the twist axis, it twists the wing nose-up, which increases the lift, which twists it further. At the
*divergence pressure* the twist grows without bound. Below it, the final twist is known in closed form. This is the simplest problem
with true aeroelastic feedback, and becomes harder as the pressure rises, because feedback amplifies every small error.

The BEM model is replaced by the simple lift law of the theory. Everything else is the production path: loads from strips to
nodes, structural solution, reading of the twist, and feedback.

<!-- table: analytic_divergence -->

| Case | Dynamic pressure over divergence | Amplification | Closed form | Tip twist error, % | Tolerance, % | Result |
|---|---:|---:|---:|---:|---:|---|
| no feedback | 0.4 | - | - | 0.33 | 2.0 | pass |
| with feedback | 0.2 | 1.2606 | 1.2572 | 0.60 | 2.51 | pass |
| with feedback | 0.4 | 1.6983 | 1.6864 | 1.04 | 3.36 | pass |
| with feedback | 0.6 | 2.5848 | 2.5455 | 1.88 | 5.04 | pass |
| with feedback | 0.8 | 5.3312 | 5.1247 | 4.37 | 10.05 | pass |
| with feedback, lift behind the axis | 0.6 | 0.6125 | 0.6152 | -0.11 | 2.0 | pass |

<!-- end table -->

![Amplification of the twist by feedback](figures/analytic_divergence.png)

The error is spread smoothly along the span, with no jump at a strip boundary or at the tip.

The tolerance was fixed beforehand as 2 % without feedback, multiplied by the amplification of errors that the theory predicts. All
cases pass, and all are also below 5 %. When the lift acts behind the axis, the twist reverses and shrinks, as it should.

**Where the error comes from.** It is already present without feedback (0.33 %) and then grows as theory predicts. It corresponds to
a stiffness error of 0.5 to 0.9 %, and comes from how strip loads are spread over the nodes and how the section rotation is read, not
from the coupling. Two further checks support this:

- run as two separate programs exchanging data through preCICE, the case gives the same twist as the direct static solution, to
  about 1 part in 10^8;
- force and moment are conserved between strips and nodes to 1 part in 10^9.

The choice of load spreading matters more than the coupling: the alternative method, which follows the shear flow in the wall,
moves the twist error at 0.6 of the divergence pressure from +1.88 % to -2.14 %.

## Conclusion and limits

The time integrator, the rotating-frame terms and the aeroelastic feedback reproduce theory within their tolerances. A
large error on the real rotor is therefore unlikely to come from these parts. The cases do not cover:

- rotation and feedback *together*: case 3 does not rotate, and case 2 has no aerodynamic load;
- the centrifugal, gravity and spin-up loads, as only the stiffness effects of rotation are tested in case 2;
- bend-twist coupling, since the box is isotropic;
- a real airfoil section with shear webs;
- the start of a coupled run: the first time step of every two-way run reached its limit of 30 iterations, for a
  reason that was not investigated.

## Reproduce

```bash
python -m pytest tests/validation/fsi_analytic -m "not slow" -s                             # about five minutes
python -m pytest tests/validation/fsi_analytic/test_case2_rotating_operator.py -s           # with the mesh series of case 2
```

The runs through preCICE use `tools/ladder_case3_run.py`.

## References

- N. M. Newmark, *A method of computation for structural dynamics*, Journal of the Engineering Mechanics Division, ASCE 85, 67-94,
  1959.
- A. D. Wright, C. E. Smith, R. W. Thresher, J. L. C. Wang, *Vibration modes of centrifugally stiffened beams*, Journal of Applied
  Mechanics 49, 197-202, 1982. [doi:10.1115/1.3161966](https://doi.org/10.1115/1.3161966)
- D. H. Hodges, G. A. Pierce, *Introduction to Structural Dynamics and Aeroelasticity*, Cambridge University Press, 2002. The
  divergence formula was derived again and checked symbolically in the test.
- preCICE, <https://precice.org>
